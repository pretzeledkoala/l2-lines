# Verifying the ℓ₂, ℓ₃₂ coloring

Gary Hu and Yumo Liu's periodic coloring of the plane avoids red pairs
at unit distance and blue progressions of 32 points at unit spacing.

Only [the polygon data](polygon-coloring/coloring-32.txt) and
[the verifier](polygon-coloring/verify_bigint.py) are needed.
From the repository root, run the following command with Python 3.

```sh
python3 polygon-coloring/verify_bigint.py polygon-coloring/coloring-32.txt 32
```

The verifier uses integer arithmetic and the Python standard library.
It checks the red condition and verifies that every 32-point progression
meets red, accepting 1,152,439 of 2,304,876 boxes after subdivision.

The data file uses units of 10⁻⁷. Its first line gives the integers
a, b, c for the periods (a, 0) and (b, c), followed by the polygon count.
Each polygon begins with its vertex count and lists the vertices in
counterclockwise order. The closed polygons and all their translates
by the period lattice are red. All other points are blue.

The final two lines give a blue 31-point progression and a radius.
The verifier checks that the closed disks of radius 0.052 around its
terms must stay blue whenever the red set is enlarged without creating
a unit-distance pair.
