#!/bin/bash
# Rebuild the 16 figures of the dark_radiation draft (figures/minimal5_*.pdf) from the scans stored
# in this repository.  No micrOMEGAs run is needed; only Python 3 with numpy, scipy and matplotlib,
# and the micrOMEGAs table of g_*(T), Data/hgEff/DHS.thg.
#
# Usage: minimal5/make_figures.sh [OUT_DIR]          (default OUT_DIR = minimal5/figures)
#   DHS=/path/to/DHS.thg   table of g_*(T); default: the one built by ../setup.sh
#   PY=/path/to/python     default python3; the draft figures were made with matplotlib 3.11.2,
#                          numpy 2.5.4, scipy 1.18.1 (older matplotlib draws the contours slightly differently)
#   then: cp OUT_DIR/minimal5_*.pdf ~/dark_radiation/figures/
set -e
PY=${PY:-python3}
cd "$(dirname "$0")"
M5=$PWD
OUT=$(realpath -m "${1:-$M5/figures}")
DHS=${DHS:-$M5/../build/micromegas_7.1.1/Data/hgEff/DHS.thg}
[ -f "$DHS" ] || { echo "DHS.thg not found at $DHS; run ../setup.sh or set DHS=..." >&2; exit 1; }
mkdir -p "$OUT"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# the scripts read plain out*.txt / scan_*.txt; unpack the stored gzip files
mkdir -p "$TMP/scans" "$TMP/scans2" "$TMP/scans3" "$TMP/res" "$TMP/res2" "$TMP/fi"
for f in scans/*.txt.gz; do gunzip -c "$f" > "$TMP/scans/$(basename "${f%.gz}")"; done
gunzip -c scans2/scan5b_all.txt.gz > "$TMP/scans2/out_all.txt"
gunzip -c scans3/out_dense.txt.gz > "$TMP/scans3/out_dense.txt"

echo "relic, band              (analyze.py)";    "$PY" analyze.py "$TMP/scans" "$DHS" "$TMP/res"
echo "plane, scalar            (analyze2.py)";   "$PY" analyze2.py "$TMP/scans2" "$DHS" "$TMP/res2" "$TMP/scans3"
echo "plane_xi                 (analyze_xi.py)"; "$PY" analyze_xi.py "$TMP/scans2" "$DHS" "$TMP/res2"
echo "m500_chiral, m500_vl     (m500.py)";       "$PY" m500.py m500 "$DHS" "$TMP/res"
echo "vl_relic, vl_id, vl_omega (vl_compare.py)"; "$PY" vl_compare.py "$TMP/res"
echo "dneff_T                  (cosmology/dneff_T.py)"; "$PY" cosmology/dneff_T.py "$DHS" "$OUT/minimal5_dneff_T.pdf"
echo "fi50, fi500              (freezein/fi50h.py)"
(cd freezein
 "$PY" fi50h.py fih.txt fo50.txt fi50.txt "$DHS" "$TMP/fi"
 "$PY" fi50h.py fih500.txt fo500.txt fi500.txt "$DHS" "$TMP/fi"
 echo "subgev                   (freezein/subgev.py)"
 "$PY" subgev.py "$DHS" darkcast "$TMP/fi" > /dev/null
 echo "vl_subgev                (freezein/vl_subgev.py)"
 "$PY" vl_subgev.py "$DHS" darkcast_visible "$TMP/fi" > /dev/null)
echo "thermalization           (../cosmology/thermalization.py)"
"$PY" ../cosmology/thermalization.py --model minimal5 --normalization derived --outdir "$TMP/th" > /dev/null

for f in relic band m500_chiral m500_vl vl_relic vl_id vl_omega; do cp "$TMP/res/$f.pdf" "$OUT/minimal5_$f.pdf"; done
for f in plane scalar plane_xi; do cp "$TMP/res2/$f.pdf" "$OUT/minimal5_$f.pdf"; done
for f in fi50 fi500 subgev vl_subgev; do cp "$TMP/fi/$f.pdf" "$OUT/minimal5_$f.pdf"; done
cp "$TMP/th/fig1_derived_minimal5.pdf" "$OUT/minimal5_thermalization.pdf"
ls "$OUT"/minimal5_*.pdf
