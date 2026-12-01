# Verifying the ℓ₂, ℓ₃₅ coloring

This repository contains the exact periodic coloring of Gary Hu and Yumo Liu
that avoids a red unit-distance pair and a blue 35-point unit-spaced progression.

From the repository root, run with Python 3:

```sh
python3 polygon-coloring/verify_bigint.py polygon-coloring/coloring-35.txt 35
```

The verifier uses only the standard library and exact integer arithmetic.
A successful run reports no red unit pair and confirms that every 35-point
progression meets red, with 717,867 accepted boxes.
