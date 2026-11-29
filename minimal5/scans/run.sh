#!/bin/bash
cd "$(dirname "$0")/.."
for f in scans/grid_*.txt; do o=${f/grid_/scan_}; ./scan5 base.par < $f 2>/dev/null | grep "^[0-9]" > $o & done
wait
