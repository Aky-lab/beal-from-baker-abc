# Exact local fingerprints of the two mod-11 line covers

**Scope.** These are invariants of the compact genus-two curves in
[the reducible-sector reduction](signature-3511-line-cover.md).
They distinguish the two conjugate Jacobians over \(K=\mathbf Q(\sqrt5)\)
and give exact tests for a proposed curve model. They do not exclude the
reducible sector and do not bound the heights of its points.

Let \(q\) be a rational prime in the table. Fix the place of \(K\)
at which \(\alpha=\sqrt5\) reduces to the displayed \(R\in\mathbf F_q\).
The next two columns use the places above 11 for the RM
embedding in which \(\alpha\) acts as \(1-2E\), where \(E\)
is the correspondence endomorphism below. In other words,
their labels are the residues 4 and 7 of \(1-2E\).
Here \(E\) has eigenvalue \((1-\alpha)/2\) on \(dz/u\).
If instead one chooses the embedding \(\alpha\mapsto2E-1\),
the names of the two columns are swapped, with no change
to either pair of geometric covers.

| \(q\) | \(R\) | \(\#D_4(\mathbf F_q)\) | \(\#D_7(\mathbf F_q)\) |
|---:|---:|---:|---:|
| 19 | 9 | 22 | 24 |
| 29 | 11 | 34 | 32 |
| 41 | 13 | 50 | 44 |
| 61 | 26 | 68 | 62 |
| 79 | 20 | 62 | 82 |
| 109 | 21 | 98 | 114 |
| 131 | 23 | 114 | 126 |

In particular, neither Jacobian descends to \(\mathbf Q\) even up
to \(K\)-isogeny: its point-count trace differs at the two primes
above 19 because conjugation exchanges \(D_4,D_7\). Also, the two
Jacobians are not \(K\)-isogenous to each other. This does not assert
anything about isogeny over \(\overline K\).

## Arithmetic and compactification

Over the ring where 2, 3, 5 and 11 are invertible, the smooth Frey
family on \(\mathbf P^1\setminus\{0,1,\infty\}\) gives the
finite étale mod-11 local systems. Real multiplication and the two
idempotents extend on the abelian scheme. To see the required good
reduction of the compact line covers at the listed places, pass to
a strict henselization on the base and take a prime-to-\(q\) cyclic-root
cover of the local parameter at each of the three disjoint sections.
The splitting cover on the complement has group of order dividing
\(\lvert\mathrm{GL}_2(\mathbf F_{11})\rvert=13200\), prime to \(q\).
Tame base change and purity make the pulled-back splitting cover étale
across the section. Descent in the local parameter then normalizes each
branch by a tame root of that parameter, giving a smooth compactification
over the strict henselian base with the same inertia orbits. This is the
tame specialization setting of
[SGA 1, Exposé XIII, §2](https://grothendiecksga.com/read/sga1/en/XIII-2.html).
In particular, the geometric points above a section are the inertia
orbits and their rational points correspond to Frobenius-fixed orbits.

On a smooth fibre the Frobenius determinant on either rank-two
summand is \(q\) modulo 11. All listed \(q\) are nonsquares
modulo 11, so for trace \(a\), the discriminant
\(a^2-4q\) cannot vanish. The number of Frobenius-fixed lines is
2 when this discriminant is a square, 0 otherwise. This avoids
having to decide whether a repeated-eigenvalue Frobenius is scalar.

At a boundary with inertia generator \(I\) the Frobenius satisfies
\(G I G^{-1}=I^q\), with \(\det G=q\pmod {11}\).
The [fingerprint replay](../scripts/signature_3511_fingerprint.py)
exhausts every such \(G\) in \(\mathrm{GL}_2(\mathbf F_{11})\)
and counts fixed \(I\)-orbits on \(\mathbf P^1(\mathbf F_{11})\).
The answer is 2 at 0 (for either order-five trace), 2 at 1,
and 2 at infinity for \(q\equiv-1\pmod3\), zero otherwise.
These contributions are independent of the choice of \(G\).

## Distinguishing the two rank-two traces

In [Jaswal, Proposition 2.2](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf),
the Frey fibre is put into the Kumar–Mukamel family using
\(z=-6/(5u_{\rm Frey})\) and \(Q=(-6/5)^3/t\).
Write the specialized family as
\(u^2=f(z)=z^6+10Qz^3+10Q^2z+5Q^2\).
Set \(\lambda=(1-\alpha)/2,\ \mu=(1+\alpha)/2\).
For source \((z,u)\) and target \((x,y)\), specialize
[Kumar–Mukamel, Theorem 14 and the eigenforms of §6](https://arxiv.org/abs/1602.01924)
to \(P=0\). The equation for \(x\) is
\[
 F=A_2 x^2+(B_0+u B_1)x+C_0+u C_1=0,
\]
where
\[
 A_2=8z^2,\quad B_0=(2\alpha-6)z^3+(2\alpha+10)Q,\quad
 B_1=-2(\alpha+1),\quad
 C_0=(2\alpha-2)z^4+(6\alpha+10)Qz,\quad C_1=2(\alpha-1)z.
\]
The target sign is essential. Solving the two trace-of-differentials
equations for the two branches gives
\[
 y=N/D,\qquad N=-u F_z-\tfrac12f'(z)F_u,\qquad
 D=A_2\mu z+\lambda(A_2 x+B_0+u B_1).
\]
Indeed the first two weighted sums of \(dx_i/y_i\) are
\(\lambda dz/u\) and \(\mu z\,dz/u\); in their solution
\(F_x(x_i)=A_2(x_i-x_j)\) cancels the difference of the roots.
The [symbolic check](../scripts/signature_3511_correspondence_identity.py)
verifies \(N^2=f(x)D^2\) on the correspondence and the degree of
the two projections. From the source the degree is 2. For the
projection to the target, eliminating \(u\) gives degree 7 in \(z\)
with one fixed factor \(z\); it is degree 6 over the coordinate
\(x\), so the degree to \((x,y)\) is 3. Conjugating \(\alpha\)
replaces the induced endomorphism \(E\) by \(1-E\).

Intersect the correspondence with the graph of the \(q\)-power
Frobenius, substituting \(x=z^q,\ y=u f(z)^{(q-1)/2}\).
In this substitution write \(F=A+uB,\ yD-N=V_0+uV_1\).
Off \(z=0\) the affine intersection length is
\[
 \deg\gcd(A^2-fB^2,V_0B-V_1A)
\]
after stripping the factors \(z\). The code rejects that
orientation for a fibre if \(B\) or \(D\) vanishes at a root
of the remaining gcd; with \(B,D\) units, eliminating \(u\)
preserves the full local length. If only one orientation passes,
the other is obtained by subtracting the first from the ordinary
trace. The code requires at least one orientation to pass at every
smooth fibre.

The omitted contributions to the intersection length are exactly
three. At \(z=0,u=-\alpha Q\) the finite branch meets \(x=0,y=u\)
transversally (the total \(z\)-derivative of \(F\) there is
\(8\alpha Q\)). Its other target branch is infinite. At
\(z=0,u=+\alpha Q\), dividing by the fixed source factor \(z\)
shows that the finite target has \(x=2\); again the other is
infinite. At the source infinity with \(u/z^3=+1\) the two target
branches have ratios \(r=x/z\) satisfying
\(r^2-r+(\alpha-1)/2=0\) and both have \(y/x^3=+1\).
These give two transverse intersections; the discriminant of
this quadratic has norm \(-11\) and the ratios are nonzero.
At the other source infinity the nonzero target ratio is
\(\lambda\) and has \(y/x^3=+1\), so it is not a Frobenius
coincidence; the other target branch has finite \(x\).

The correspondence trace formula, with degrees 2 and 3, now gives
\(L=\operatorname{Tr}(E\operatorname{Frob}_q)
=3+2q-(3+\deg\gcd)=2q-\deg\gcd\).
Writing \(S\) for the ordinary genus-two trace, the rank-two trace
on the \(\lambda\)-eigenspace is
\[
 a=S/2+\alpha(S/2-L)/5.
\]
As independent checks, direct counts of the original Frey sextic over
\(\mathbf F_q,\mathbf F_{q^2}\) give both \(S\) and the product
of the two rank-two traces, which must equal
\((5S^2-(S-2L)^2)/20\). The comparison is exact for all 455 smooth
fibres in the table. The independent counts alone would determine
the unordered pair, not its orientation.

## Replay

From the repository root, using PARI/GP, a C++17 compiler and Python
(with SymPy only for the separate symbolic check):

```sh
work=$(mktemp -d)
g++ -O2 -std=c++17 scripts/signature_3511_curve_counts.cpp -o "$work/counts"
"$work/counts" > "$work/raw"
gp -fq scripts/signature_3511_oriented_trace.gp > "$work/oriented"
python scripts/signature_3511_fingerprint.py "$work/raw" "$work/oriented"
python scripts/signature_3511_correspondence_identity.py
```

The next goal is a model over \(K\), or another route that controls the
\(K\)-rational points above the admissible Frey parameters.
