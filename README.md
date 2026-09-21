# L2 lines

Replay-only source and proof data for the computer-assisted theorem

\[
\mathbb E^2\nrightarrow(\ell_2,\ell_{42}).
\]

The checked release contains a periodic coloring, a finite proof of the blue
condition, and an independent C++ verifier. The repository intentionally does
not include the search programs, generated runs, manuscripts, or compiled
binaries.

## Verify the theorem

On macOS, install the native dependencies once:

```sh
brew install gmp mpfr xz
```

Then replay the checked proof:

```sh
./verify_release.sh
```

The replay builds `verification/bin/proof_replay`, checks the exact red
unit-distance inequalities, decompresses and verifies the complete blue proof,
and then checks the recorded source and proof-data hashes. A successful run
reports no red unit-distance pair and no blue `L_42`.

The theorem file is `proof-42/theorem.cert`; the compressed blue proof is
`proof-42/blue.bin.xz`. The remaining JSON files record the coloring data and
the reproduction audit.

## Scope

The verifier is the trust boundary for this release. `proof-42/audit.json`
records the source hashes used by the reproduction check. Search and generator
code are intentionally excluded because they are not needed to verify the
stated theorem.
