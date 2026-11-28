#!/usr/bin/env bash
# Download CHIRPS v3.0 daily (rnl, 0.25 deg) global GeoTIFFs for a date range.
# Files are later cropped to Sumatra + Kalimantan by src/crop_chirps.py.
#
# Usage: src/download_chirps.sh <out_dir> [start=2012-01-01] [end=2026-10-31] [parallel=8]
# Re-running is safe: files already downloaded are skipped.
set -euo pipefail
OUT="${1:?out_dir required}"; START="${2:-2012-01-01}"; END="${3:-2026-10-31}"; PAR="${4:-8}"
BASE="https://data.chc.ucsb.edu/products/CHIRPS/v3.0/daily/final/rnl/p25"
mkdir -p "$OUT"

python3 - "$START" "$END" <<'EOF' > "$OUT/_dates.txt"
import sys, datetime as dt
d, e = (dt.date.fromisoformat(x) for x in sys.argv[1:3])
while d <= e:
    print(d.strftime("%Y %m %d")); d += dt.timedelta(days=1)
EOF

fetch() {
  local y=$1 m=$2 d=$3 out=$4 base=$5
  local f="chirps-v3.0.rnl.$y.$m.$d.tif"
  [[ -s "$out/$f" ]] && return 0
  curl -fsS --retry 5 --retry-delay 3 --max-time 90 --speed-limit 10000 --speed-time 20 -o "$out/$f.part" "$base/$y/$f" \
    && mv "$out/$f.part" "$out/$f" || { echo "FAILED $f" >&2; rm -f "$out/$f.part"; }
}
export -f fetch
xargs -P "$PAR" -L 1 bash -c 'fetch "$0" "$1" "$2" "'"$OUT"'" "'"$BASE"'"' < "$OUT/_dates.txt"
echo "done: $(ls "$OUT"/*.tif | wc -l) files of $(wc -l < "$OUT/_dates.txt") days"
