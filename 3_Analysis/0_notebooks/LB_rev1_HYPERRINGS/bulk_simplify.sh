#!/bin/bash
set -euo pipefail

program="kymoknot-devel/K_simplify_link.x"
cd 3_Analysis/LB_rev1_HYPERRINGS/FourRings

for file in *.dat; do
    filename="${file#./}"
    [[ "$filename" == rect* ]] && continue
    "$program" "$filename" &
done

wait

echo "All simplifications completed."
mkdir -p ../Rect
mv rect* ../Rect
