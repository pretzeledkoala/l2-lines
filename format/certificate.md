# HEXPROOF wire format, version 2

This document describes the files read by `verifier/`. The mathematical
meaning of the rules is stated in [`PROOF.md`](../PROOF.md); this document adds
the byte and endpoint conventions needed for an independent implementation.
Search diagnostics, JSON evidence, timing data, and audit metadata are not
theorem premises.

## 1. Theorem file

`theorem.cert` is UTF-8/ASCII text with this layout:

```text
HEXPROOF 2
length <N>
period <P>
rho <n>/<d>
reds <count>
<Q_0> <R_0>
...
<Q_{count-1}> <R_{count-1}>
blue <blue-file>
end
```

There are exactly `count` residue rows. All decimal integers are nonnegative,
have no leading zero, and are parsed as arbitrary-size integers. `length` and
`period` are positive. The scale is a reduced rational with positive
denominator and lies in $(0,1/2)$. Each residue lies in
$[0,P)\times[0,P)$, and no residue is repeated.

The blue filename is a basename containing only letters, digits, `.`, `_`, and
`-`; it cannot begin with `.`. The verifier opens it relative to the theorem
file. There is no input coloring file, red stream, or embedded hash in the
theorem path.

The theorem file is the sole small description of the geometric coloring and
the progression length. The verifier does not parse search data.

## 2. Integer and rational encodings

The blue stream uses shortest-form unsigned base-128 little-endian varints. A
multi-byte varint whose final payload group is zero is rejected. A signed
integer uses ZigZag encoding: $2z$ for $z\ge0$ and $-2z-1$ for $z<0$.

A proof rational is a signed ZigZag numerator followed by a positive unsigned
denominator. The denominator is at most $2^{63}-1$, and numerator and
denominator are coprime. This canonical spelling is a format rule; proof
arithmetic remains arbitrary-precision GMP arithmetic.

## 3. Geometry

Canonical coloring coordinates are `(Q,R)`, with embedding

```text
B(Q,R) = rho * (sqrt(3)*(Q + R/2), 3R/2).
```

The closed cell centered at `(C_Q,C_R)` consists of the points whose axial
coordinates `(u,v)` satisfy

```text
|u + 2v - (C_Q + 2C_R)| <= 1
|2u + v - (2C_Q + C_R)| <= 1
|u - v - (C_Q - C_R)| <= 1.
```

Boundary points satisfy closed inequalities and are red if they belong to a
red cell. The red centers are all listed residues plus period lifts.

For a unit displacement at angle $\theta\in[0,\pi]$,

```text
v_q(theta) = cos(theta)/(sqrt(3)*rho) - sin(theta)/(3*rho)
v_r(theta) = 2*sin(theta)/(3*rho).
```

For a side form `Aq + Br`, its displacement is

```text
A*cos(theta)/(sqrt(3)*rho) + (2B-A)*sin(theta)/(3*rho).
```

The three pairs `(A,B)` are `(1,2)`, `(2,1)`, and `(1,-1)`.

The verifier uses MPFR precision 256 bits and directed rounding. For a
closed rational angle interval `[a,b]` represented as fractions of $\pi$,
the sine and cosine routines return intervals containing every value on that
interval. Each endpoint is converted to a fixed-point integer tick by floor
for a lower endpoint and ceil for an upper endpoint, with
$2^{50}$ ticks per unit. These outward operations are part of the soundness
argument; no rounded midpoint is accepted as evidence.

## 4. Domains and frames

Every proof node represents a closed domain

```text
[theta0,theta1] x [q0,q1] x [r0,r1]
```

where the angle fractions lie in `[0,1]`, meaning `[0,pi]`. Generic pieces
use the identity frame. An axis piece carries an integer matrix

```text
[ Q ]   [ qu qh ] [ q ]
[ R ] = [ ru rh ] [ r ].
```

Its determinant must be `+1` or `-1`. The verifier derives the inverse from
the four supplied entries; it does not trust a supplied inverse. Lowercase
coordinates are local frame coordinates, uppercase coordinates are canonical
coloring coordinates.

Every top-level piece has spatial root `[0,P] x [0,P]`. Its angle interval
starts at the previous piece's endpoint. The first angle is `0`, and the final
angle is `1`. Roots therefore cover one spatial period and partition the full
unoriented angle domain.

## 5. Red separation

Red separation has no separate input stream. Let

\[
T=(1+2\rho)^2.
\]

The verifier chooses the least integer $B\ge1$ satisfying

\[
3\rho^2\frac{(PB+1)^2}{2}>T.
\]

For every ordered pair of listed residues and every $(s,t)\in[-B,B]^2$, it
forms

\[
(Q,R)=(Q_i-Q_j+Ps,R_i-R_j+Pt).
\]

The zero displacement is skipped only when the residue pair and lift are both
zero. Every other displacement must satisfy

\[
3\rho^2(Q^2+QR+R^2)>T.
\]

For a lift outside the square, one coordinate has absolute value at least
$PB+1$, and $Q^2+QR+R^2\ge\max(Q^2,R^2)/2$, so the finite check covers all
period lifts. This is Lemma 1 of [`PROOF.md`](../PROOF.md).

## 6. Blue proof stream

The blue stream begins with

```text
"HXB1" | uvar(version=2) | uvar(piece_count)
```

Each piece then contains four signed frame integers, six rationals for its
root domain, and one preorder proof tree.

Node opcodes are one byte:

```text
0  Hit
1  SplitTheta
2  SplitQ
3  SplitR
4  Cover
```

### SplitTheta, SplitQ, and SplitR

The encoding is

```text
opcode | rational(cut) | left | right
```

The cut is strictly inside the selected closed interval. The left child ends
at the cut and the right child begins at the same cut; all other bounds are
copied from the parent. The verifier checks both children are inside the
parent and that their union has no gap.

### Hit

The encoding is

```text
0 | svar(k) | svar(red_Q) | svar(red_R)
```

The index satisfies $0\le k<N$. The center is a red residue modulo `P`.
For each of the three side forms, the verifier computes the exact rational
minimum and maximum over the spatial box after applying the frame. It adds the
outward interval for $k$ times the side displacement and subtracts the red
center form. The terminal is accepted only when the resulting closed interval
lies in `[-1,1]` for all three forms. This is Lemma 3 (`Hit`) of
[`PROOF.md`](../PROOF.md).

### Cover

The encoding is

```text
4 | uvar(witness_count) | witness...
```

Each witness is

```text
u8(segment) | svar(k) | uvar(red_index) | svar(row_lift)
```

`segment` is `0` or `1`; `red_index` selects a residue in the theorem file;
`row_lift` specifies the integer period lift of its local `r` coordinate.
`Cover` requires the local `q` interval to be the complete period `[0,P]`.

For each witness, the verifier:

1. reconstructs its local red center;
2. computes the closed admissible interval in local `q` from all three outward-rounded inequalities over the complete local `r` interval and angle interval;
3. projects that interval modulo `P` into one or two period segments;
4. sorts the projected intervals and requires their union to cover `[0,P]`.

The `segment` field identifies the first or second part when an interval wraps
around the period boundary. The derived intervals and their union are not
stored. This is Lemma 5 (`Cover`) of [`PROOF.md`](../PROOF.md).

## 7. Parser and resource policy

The following bounds are safety policy, not mathematical claims:

- theorem text: at most $2^{24}$ bytes;
- decoded blue stream: at most $2^{30}$ bytes;
- at most 4096 angle pieces;
- at most 150,000,000 proof nodes and depth 512;
- at most $2^{20}$ `Cover` witnesses and red residues;
- at most 4096 bytes in one varint;
- rational denominators at most $2^{63}-1$.

An implementation may choose smaller limits for a deployment, but a released
verifier must state its limits separately from the propositions proved by
`Hit`, `Cover`, and the split rules.

## 8. Verification and audit

The theorem replay performs:

```text
parse theorem
verify red separation
verify blue coverage
```

It does not load search data or cryptographic digests. `proof-50/audit.json` is
an independent provenance record. It hashes the source and theorem bundle, but
those hashes are not assumptions in the mathematical argument.
