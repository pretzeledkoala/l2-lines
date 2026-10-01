# L2 lines

This repository contains the data and code used to verify
$\mathbb E^2\nrightarrow(\ell_2,\ell_{42})$.

On macOS, install the dependencies and run the verifier:

```sh
brew install gmp mpfr xz
./verify_release.sh
```

The verifier checks that the coloring has no red unit-distance pair and no
blue $42$-point unit-spaced line.
