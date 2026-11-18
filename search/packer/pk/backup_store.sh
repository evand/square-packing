#!/usr/bin/env bash
# Daily store backup (10-15): online-safe sqlite snapshot (.backup works while chain / finisher write), zstd, keep the
# newest KEEP automatic copies.  Hand-made backups (any other name in the directory) are never touched.
# Installed as the systemd user timer pk-store-backup.timer (~/.config/systemd/user/); run by hand: pk/backup_store.sh
# The service sets PK_BACKUP_DIR (11-17: a directory on another disk).  The directory must exist: a missing one usually
# means that disk is not mounted, so the script stops instead of creating it.  It also stops when the snapshot
# disk has less free space than 1.1x the store or the target less than 0.7x (the .zst is about half the store).
set -euo pipefail
STORE=${PK_STORE:-/home/evand/math/square-packing/public/search/packer/runs/store.sqlite}
DIR=${PK_BACKUP_DIR:-$HOME/store-backups}
KEEP=${PK_BACKUP_KEEP:-5}
[ -d "$DIR" ] || { echo "backup: $DIR does not exist (disk not mounted?); nothing written" >&2; exit 1; }
# 11-17: the uncompressed snapshot is taken in PK_SNAPSHOT_DIR, on a fast local disk, and only the .zst is written to
# DIR (one sequential write).  The snapshot runs inside a read transaction: a bare .backup starts over whenever another
# process commits to the store, so on a slow target under a writing pool it never finished (12.5 h on 11-17); inside
# the read transaction it copies one WAL snapshot in a single pass and writers are not blocked.
SNAP=${PK_SNAPSHOT_DIR:-$HOME/store-backups}
mkdir -p "$SNAP"
size=$(stat -c %s "$STORE")
free() { df --output=avail -B1 "$1" | tail -1; }
[ "$(free "$SNAP")" -ge $((size * 11 / 10)) ] || { echo "backup: $SNAP has $(($(free "$SNAP") >> 30)) GiB free, the snapshot needs $((size * 11 / 10 >> 30)); nothing written" >&2; exit 1; }
[ "$(free "$DIR")" -ge $((size * 7 / 10)) ] || { echo "backup: $DIR has $(($(free "$DIR") >> 30)) GiB free, the .zst needs $((size * 7 / 10 >> 30)); nothing written" >&2; exit 1; }
stamp=$(date +%Y-%m-%dT%H%M)
tmp="$SNAP/.store-auto-$stamp.sqlite"
out="$DIR/store-auto-$stamp.sqlite.zst"
part="$DIR/.store-auto-$stamp.sqlite.zst.part"
trap 'rm -f "$tmp" "$tmp-journal" "$part"' EXIT
nice -n 19 sqlite3 "file:$STORE?mode=ro" ".timeout 600000" "BEGIN" "SELECT count(*) FROM sqlite_master" ".backup '$tmp'" "COMMIT" > /dev/null
[ "$(sqlite3 "$tmp" 'PRAGMA quick_check')" = ok ] || { echo "backup: quick_check failed" >&2; exit 1; }
nice -n 19 zstd -q -T2 "$tmp" -o "$part"
mv "$part" "$out"
rows=$(sqlite3 "$tmp" 'SELECT count(*) FROM packing')
echo "backup: $out ($(du -h "$out" | cut -f1), $rows packing rows)"
ls -1t "$DIR"/store-auto-*.sqlite.zst | tail -n +$((KEEP + 1)) | xargs -r rm -f --
