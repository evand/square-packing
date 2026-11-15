# source search/packer/activate.sh     (from anywhere; bash)
# The project's own Python environment (11-10): ~/math/square-packing/venv, built from the repo's requirements.lock
# (exact versions; requirements.txt lists the direct dependencies).  Builds the venv if it is missing.
# Start the pool, jobs and sessions from a shell that sourced this, so every unit runs on the pinned versions.
_PK_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_PK_REPO="$(cd "$_PK_HERE/../.." && pwd)"
_PK_VENV="${PK_VENV:-$(cd "$_PK_REPO/.." && pwd)/venv}"
# NixOS: pip wheels with C extensions (numpy, scipy, highspy) need nix-ld's libstdc++ / zlib.
_NIX_LD_LIB=/run/current-system/sw/share/nix-ld/lib
if [[ -d "$_NIX_LD_LIB" && ":$LD_LIBRARY_PATH:" != *":$_NIX_LD_LIB:"* ]]; then
  export LD_LIBRARY_PATH="$_NIX_LD_LIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
if [[ ! -x "$_PK_VENV/bin/python3" ]]; then
  echo "activate.sh: building $_PK_VENV from requirements.lock" >&2
  /run/current-system/sw/bin/python3 -m venv "$_PK_VENV" && "$_PK_VENV/bin/pip" install -q -r "$_PK_REPO/requirements.lock"
fi
[[ -n "$VIRTUAL_ENV" && "$VIRTUAL_ENV" != "$_PK_VENV" ]] && type deactivate >/dev/null 2>&1 && deactivate
. "$_PK_VENV/bin/activate"
# 11-14: one math-library thread per process by default, as pool units (tasks.py) and jobs.py already run: OpenBLAS
# otherwise starts 32 threads in every Python process that imports numpy (2.0 CPU-s for 0.15 s wall per import,
# measured 11-14).  Only unset variables are set; for a big multi-threaded linear-algebra run, set them on its command
# line (OPENBLAS_NUM_THREADS=16 python3 ...) or use jobs.py start --threads T.  No packer code uses rayon.
for _v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS VECLIB_MAXIMUM_THREADS; do
  [[ -z "${!_v}" ]] && export "$_v=1"
done
unset _v
unset _PK_HERE _PK_REPO _NIX_LD_LIB
