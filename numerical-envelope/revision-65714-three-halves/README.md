# The 65,714 three-halves criterion

This supplement accompanies the revision of *A piecewise numerical abc bound implying Beal’s conjecture* by Akram Younso. The new corollary assumes that every positive coprime sum satisfies c ≤ 65,714 rad(abc)^(3/2). It does not prove that premise or unconditional Beal. The revised coefficient was obtained with the AI research assistant Gamma. The original paper’s pointwise envelope and its [v5 supplement](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/numerical-envelope-53000-9-7-v1.0.0) are unchanged.

## What the programs certify

- `audit-3-2.py` separately checks height comparisons for the new corollary and coverage of the residual signed signatures by the finite manifest, using integer powers and certified upward rounding.
- `audit-34.py` tests all signed bases through 4096 for exponent 23 and through 256 for each prime from 29 to 139. These short intervals follow directly from |w|^(p−12) ≤ 65714^8. In particular no larger uniform output-bound theorem and no twelfth-power kernel exhaustion are needed for these signatures. In `check-gamma-3423-bases.py`, the revision invokes the trace-table helper through `audit-34.py` and `check-gamma-65714-small.py`.
- `research/check-gamma-65714-small.py` verifies the sign-sensitive trace sieves for exponents 17 and 19. It also reproduces the shorter 13 window from Gamma’s original computation; the new corollary uses the cited specialization at 13 instead.
- The C++ verifiers perform the signed finite searches. The slower high runs are the (4,5,7) interval through 2^140 and the (3,5,13) interval through 2^185. The Python direct check replays the two small controls independently of the CRT joins. The general job manifest also includes some intervals larger than the three-halves result alone needs.

These calculations use Freitas–Naskrecki–Stoll’s seven-curve comparison (Lemma 2.3, Proposition 2.4, Tables 1–3). For an auxiliary prime away from 6 and the exponent, a nonzero output residue is compared by enumerating the good Frey traces by twelfth-power coset, including the two axes. A zero residue is retained only if the multiplicative trace matches. The same comparator and twist are used at every prime. Its multiplicative trace sign at a good auxiliary characteristic follows from a double root r with u² = −r³, giving the squareclass of 3r equal to that of −3. The displayed filters at 2 and 3 are necessary conditions from the stated tables. All other cited input theorems, including the earlier finite (3,5,11) and (3,4,13) inputs, are listed in the paper. Neither the old general height census nor either announced abc proof enters this verification.

## Replay

Python 3.10+ and NumPy; C++17 with Boost headers; OpenMP is optional. Run without disabling assertions.

```sh
set -e
python3 audit-3-2.py
python3 audit-34.py
python3 research/check-gamma-65714-small.py
python3 research/check-gamma-65714-direct.py
for t in 457 3513 65714; do
  g++ -O3 -std=c++17 -fopenmp research/check-gamma-$t.cpp -o gamma$t
done
./gamma457 70
./gamma3513 82
./gamma457 140
./gamma3513 185
python3 research/check-gamma-65714.py | ./gamma65714
```

Manuscript and original supplemental material: CC BY-SA 4.0. Project direction and correspondence: Akram Younso, AkramYounso@protonmail.com.

[PDF](beal-65714-revision.pdf) · [TeX source](beal-65714-tex.zip) · [Replay bundle](beal-65714-replay.zip) · [SHA-256 manifest](SHA256SUMS.txt)
