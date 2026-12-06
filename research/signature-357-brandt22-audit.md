# Independent (3,5,7) Brandt check at level (2,2)

This is a computational audit of the smallest quaternionic level in
[Chocian §6.2](https://arxiv.org/html/2609.26996v1#S6.SS2), not a Lean
formalization of the modular method or an audit of the other three levels.

`scripts/signature_357_brandt22_audit.py` rebuilds all 20 integer Hecke
matrices and the mod-7 intersection from the pinned companion. The archive
supplies literals for quaternion candidates, filter polynomials and a
comparison log; no code from it runs. The local filter polynomials were
checked separately in [the arithmetic audit](signature-357-local-filter-audit.md).

## Checking completeness of the input ideals

Over K = Q(w), w² = w+1, use the quaternion basis 1,i,j,ij with
i² = j² = −1. The script verifies that its explicit O_K-basis contains
1,i,j,ij, is closed under multiplication and conjugation, and has reduced
trace-pairing determinant −1. It consequently gives a maximal order of
unit discriminant. It also enumerates exactly 120 norm-one units: the
coordinates of a norm-one element and their conjugates all have absolute
value at most 1, giving the finite enumeration of doubled coordinates in
the script. These match the 60 supplied projective representatives up
to sign. A totally positive unit of O_K is a power of w²: any such unit
strictly above 1 has integer trace at least 3, hence is at least w², and
multiplication by a suitable power of w² reduces to the interval [1,w²).
Every order unit can therefore be rescaled by a central unit to norm one.

For context, the class-number-one inference uses the standard
[Eichler mass formula, Kirschmer–Voight §5](https://arxiv.org/abs/0808.3833):
the quadratic field has class number one by the Minkowski bound √5/2;
ζ_K(−1)=1/30 from ζ(−1)=−1/12 and L(−1,χ₅)=−2/5. The latter follows
from the quadratic character values 1,−1,−1,1 and the degree-two
generalized Bernoulli sum. With no finite ramification and maximal level,
the mass is 1/60, already exhausted by the checked projective unit group.
These standard number-theoretic implications are not part of the executable
certificate.

For each of 20 primes the program checks every supplied generator g:
it and its conjugate lie in the order, and its norm generates the
selected prime P. In particular the right ideal gO contains PO and can
be compared by its image in O/PO. A faithful right action on one
two-dimensional image identifies the opposite algebra with the full
2×2 matrix algebra over the residue field, including at 2. Each image
has dimension two; row reduction verifies they are distinct. There are
exactly N(P)+1 such right ideals in a 2×2 matrix algebra, so the count
certifies completeness, not just distinctness of a sampled list. The
total is **1,801** ideals, and the script prints the root of w²−w−1
identifying each selected split prime.

## Matrix reconstruction and packet check

- The independently normalized projective charts have sizes 90 and 30.
  Their product has 46 unit orbits: 44 of size 60 and two of size 30.
- Each transposed right correspondence descends on **every** point of
  each orbit. Every matrix passes its degree and weighted adjointness
  checks; all 190 pairs commute as integer matrices.
- Both original and repaired filters have successive full dimensions
  33,33,33,24,17,13,13,9 and then stay at 9. The repaired intersection
  contains no additional generalized vectors at any filter. Taking the
  orbit-mass kernel leaves the same 8-dimensional subspace in both runs.
- Simultaneous splitting gives four blocks: two quadratic multiplicity-one
  blocks and two rational blocks of multiplicities one and three. The
  script verifies the scalar/minimal-polynomial identities on those blocks
  and matches the companion's per-operator signatures on all 20 matrices.
  This compares polynomial profiles, not a chosen common embedding of
  the two quadratic coefficient fields.
- The T₂=−1 condition leaves one rational block, with T₂₉ annihilator X.
  The T₂=0 condition leaves both quadratic blocks, each with T₂₉ profile
  X². On the latter blocks T₂₉ itself acts as zero. These statements are
  about the computed level, conditional on the geometric need for the
  two T₂ conditions; no new local geometric result is claimed here.

The computation relies on the standard class-number-one Brandt model to
interpret the verified data as Hilbert Hecke operators. It does not audit
Jacquet–Langlands, the Frey-to-Hecke or prime-2 bridge, or the exceptional
field classification. The generator/completeness checks can be reused
unchanged when moving to levels (2,3), (3,2), and (3,3).

Replay with Python 3, NumPy and SymPy:

```sh
OPENBLAS_NUM_THREADS=1 python scripts/signature_357_brandt22_audit.py COMPANION.zip
```
