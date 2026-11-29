#!/bin/bash
# 8 parallel jobs of scan5b over the parts of the second scan
cd "$(dirname "$0")/.."
for k in 0 1 2 3 4 5 6 7; do ./scan5b base.par < scans2/rest$k.txt 2>/dev/null | grep "^[0-9]" > scans2/out$k.txt & done
wait
