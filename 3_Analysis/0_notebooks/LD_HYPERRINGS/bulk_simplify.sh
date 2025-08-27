#!/bin/bash
set -euo pipefail

program="/data/guglielmo/kdna-maxirings/src/kymoknot-devel/K_simplify_link.x"
cd /data/guglielmo/kdna-maxirings/data/04_Analysis/LD_HYPERRINGS/FourRings

for file in *.dat; do
    filename="${file#./}"
    [[ "$filename" == rect* ]] && continue
    "$program" "$filename" &
done

wait

echo "All simplifications completed."
mkdir -p ../Rect
mv rect* ../Rect
