#!/usr/bin/env bash
# Check the two rendering-guide commands against the paired history.
set -euo pipefail
root=$1
for f in t{0,1,4,8,12,24,96,192}.npz budget.csv volcanism.csv t192.png; do
    cmp "$root/platform/2026/$f" "../runs/world-2026/$f"
    echo "$f identical"
done
uv run --locked python - "$root" <<'PY'
from pathlib import Path
import sys
import numpy as np
from PIL import Image

p = Path(sys.argv[1])
original = np.asarray(Image.open(p/"analysis/2026/platform/t96.png"))
cut = np.asarray(Image.open("../runs/world-2026/t96-cut.png"))
np.testing.assert_array_equal(np.roll(original,(64,-128),(0,1)),cut)
print("Alternate cut exactly matches periodic pixel translation")
PY
