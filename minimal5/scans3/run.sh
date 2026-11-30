#!/bin/bash
# 6 parallel jobs of scan5b: dense M_A grid of the dark-scalar lines (sin theta = 0.01)
cd "$(dirname "$0")/.."
for k in 0 1 2 3 4 5; do ./scan5b base.par < scans3/in$k.txt 2>/dev/null | grep --line-buffered "^[0-9]" > scans3/out$k.txt & done
wait
