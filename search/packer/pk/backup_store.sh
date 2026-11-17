#!/usr/bin/env bash
# Daily store backup (10-15): online-safe sqlite snapshot (.backup works while chain / finisher write), zstd, keep the
# newest KEEP automatic copies.  Hand-made backups (any other name in the directory) are never touched.
# Installed as the systemd user timer pk-store-backup.timer (~/.config/systemd/user/); run by hand: pk/backup_store.sh
# The service sets PK_BACKUP_DIR (11-17: a directory on another disk).  The directory must exist: a missing one usually
# means that disk is not mounted, so the script stops instead of creating it.  It also stops when the target has less
# free space than 1.6x the store (the uncompressed snapshot plus its .zst, which is about half the store).
set -euo pipefail
STORE=${PK_STORE:-/home/evand/math/square-packing/public/search/packer/runs/store.sqlite}
DIR=${PK_BACKUP_DIR:-$HOME/store-backups}
KEEP=${PK_BACKUP_KEEP:-5}
[ -d "$DIR" ] || { echo "backup: $DIR does not exist (disk not mounted?); nothing written" >&2; exit 1; }
need=$(( $(stat -c %s "$STORE") * 16 / 10 ))
avail=$(df --output=avail -B1 "$DIR" | tail -1)
[ "$avail" -ge "$need" ] || { echo "backup: $DIR has $((avail >> 30)) GiB free, needs $((need >> 30)); nothing written" >&2; exit 1; }
stamp=$(date +%Y-%m-%dT%H%M)
tmp="$DIR/.store-auto-$stamp.sqlite"
out="$DIR/store-auto-$stamp.sqlite.zst"
trap 'rm -f "$tmp"' EXIT
nice -n 19 sqlite3 "file:$STORE?mode=ro" ".timeout 600000" ".backup '$tmp'"
[ "$(sqlite3 "$tmp" 'PRAGMA quick_check')" = ok ] || { echo "backup: quick_check failed" >&2; exit 1; }
nice -n 19 zstd -q -T2 "$tmp" -o "$out"
rows=$(sqlite3 "$tmp" 'SELECT count(*) FROM packing')
echo "backup: $out ($(du -h "$out" | cut -f1), $rows packing rows)"
ls -1t "$DIR"/store-auto-*.sqlite.zst | tail -n +$((KEEP + 1)) | xargs -r rm -f --
