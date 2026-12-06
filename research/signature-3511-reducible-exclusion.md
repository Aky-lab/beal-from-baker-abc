# An all-size exclusion of the reducible (3,5,11) sector

Under the same Frey inputs as [Jaswal, Proposition 6.4](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf), a coprime nonzero triple
\(X^5+Y^3=Z^{11}\) cannot give a reducible mod-11 Frey
representation. Together with the previous
[irreducible even-output exclusion](signature-3511-evenz-hecke.md),
this rules out **all even \(Z\)**, at every size. The odd-output
irreducible case is treated further in the
[twisted-level calculation](signature-3511-output-coprime30.md),
which leaves only \(Z\) coprime to 30. The proof does not enumerate
solution heights or assume a list of all points on a curve.

## The place 19 forces the canonical cusp

Write \(K=\mathbf Q(\sqrt5)\). Proposition 6.4 gives \(30\mid Z\)
and semisimplification \(\theta\oplus\theta\chi\),
where \(\chi\) is mod-11 cyclotomic and \(\theta=\theta_{15}\).
Conjugation exchanges the two RM factors of the rational Frey
Jacobian, so this holds for both factors. In the reducible case
there is an actual subline of character \(\theta\chi\):
this is the orientation proved in the
[extension calculation](signature-3511-reducible-at-eleven.md).
In particular it follows already from nontrivial projective
inertia at 5 there. An extension with the opposite orientation
has coefficients \(\mathbf F_{11}(-1)\); tame inertia
at 5 would require \(5=5^{-1}\pmod {11}\), which is false.

At the two places over 19, \(\phi=(1+\sqrt5)/2\) reduces to 5
or 15, and \(3(\phi+2)\) is a nonsquare in either case.
Thus \(\theta(\operatorname{Frob}_{19})=-1\).
If \(19\nmid Z\), the Frey Jacobian has good reduction and
the two ordinary rank-two traces modulo 11 must both equal
\(-(1+19)=2\). Therefore the first and second Weil coefficients,
written \(U^4-SU^3+A_2 U^2-19SU+19^2\), must have
\[
 (S,A_2)=(4,\,2^2+2\cdot19)=(4,9)\pmod {11}.
\]
The [point-count replay](../scripts/signature_3511_reducible_at_19.py)
checks \(V^2=U^6+10XU^3+12YU+5X^2\) over \(\mathbf F_{19}\)
and \(\mathbf F_{19^2}\) for all 342 pairs \(X,Y\) with
\(X^5+Y^3\not\equiv0\pmod {19}\), including \(X=0\) or \(Y=0\)
individually. It rejects \((4,9)\). Hence \(19\mid Z\),
and \(s=t-1=-Z^{11}/Y^3\) is in \(19\mathbf Z_{19}\).

Let \(P,Q\) be the two cusps above \(t=1\) on the
[exact line cover](signature-3511-line-model.md), with ramification
degrees 11 and 1 respectively. The actual \(\theta\chi\)-line
gives a \(K\)-point \(M\) which reduces to \(Q\) at **both**
places over 19. To verify the choice of cusp, consider also the
cover of **nonzero vectors** in the rank-two mod-11 local system.
It has the same tame compactification construction as the line
cover, since both come from the splitting cover of group order
dividing 13200, prime to 19. The special fibre over the branch
section is described by inertia orbits on the nonzero vectors.

Write \(L\) for the invariant line of the primitive unipotent
at \(t=1\) in the special-fibre cover. The points above \(Q\)
are the ten fixed vectors \(L\setminus\{0\}\); those above \(P\)
are the ten unipotent orbits indexed by the nonzero vectors
of the quotient by \(L\). In each case scalar multiplication
by \(\mathbf F_{11}^{\times}\) acts freely and transitively on
the ten boundary points. The line \(L\) is the corresponding
rank-one part of the toric 11-torsion in the nodal degeneration.
The [semistable Jacobian and Picard–Lefschetz description](https://grothendiecksga.com/read/sga7/en/9-12.html)
identifies its Frobenius character as the cyclotomic character
times the action on the toric lattice. Here the two nodes
are rational over the residue field and at each node Frobenius
exchanges the branches, so its action on both loop generators
of the lattice is \(-1\); this also holds on either RM summand.
Consequently Frobenius acts on the ten points above \(Q\) by
\(-19\pmod {11}\), and on those above \(P\) by \(-1\pmod{11}\)
(using determinant 19 for the latter).

For a nearby rational line \(M\), reduce its nonzero vectors in
the proper vector cover after a finite local extension. Their
reductions form the scalar torsor above the reduction of \(M\):
scalar multiplication commutes with reduction and no nonidentity
scalar fixes a boundary point. Reduction is Frobenius-equivariant.
Thus the Frobenius character on the line specializes to the
scalar action on this torsor. A line of character \(\theta\chi\)
has scalar \(-19\), different from \(-1\) modulo 11, and
therefore cannot reduce to \(P\).

## Paired 19-adic transversality

Use the two embeddings \(K\hookrightarrow\mathbf Q_{19}\)
given by \(\phi\equiv5,15\). Let \(J\) be the Jacobian of the
line cover. Its [certified Mordell–Weil rank](signature-3511-line-rank.md)
is two, with independent classes \(D_1,D_2\) from the two points
in that note. Use the monic odd-degree model \(Y_0^2=f_0(X_0)\)
of that note and differentials \(dX_0/(2Y_0),X_0dX_0/(2Y_0)\).
In the direct product of the two local Jacobians, take the
four coordinates of the logarithm in that order at each place.

Let \(v\) be the tangent vector of the two Abel–Jacobi maps
from the common parameter \(s=t-1\) at \(Q\), using \(Q\)
as base point in each completion. As a check that uses the rational-parameter condition directly,
the replay computes the reductions of \(\log(D_1)/19,\ \log(D_2)/19,\ v\):
\[
 M_{19}=
 \begin{pmatrix}
 4&1&10\\
 12&8&8\\
 2&4&17\\
 18&0&6
 \end{pmatrix}
 \qquad\bmod 19.
\]
It has rank 3. In fact, the replay checks a stronger condition.
The abscissa of \(Q\) on the monic quintic reduces to 16
at both places and its ordinate is a unit. Thus the reductions
of the two **independent** disc tangents are spanned by
\((1,16,0,0)\) and \((0,0,1,16)\). Appending these two columns
to the two log columns gives determinant 14 modulo 19.
This is a split-prime
[Chabauty calculation over a number field](https://arxiv.org/abs/1010.2603).

For the log calculation at a place with \(N=\#J(\mathbf F_{19})\),
multiply \(D_i\) by \(N\). Add a fixed auxiliary degree-two
divisor represented by points \(R_1,R_2\) with distinct finite
abscissas \(a_1,a_2\) and nonzero ordinates \(b_1,b_2\) modulo 19.
The translated divisor of \([N]D_i\) has two points in the same
individual disks, with abscissas \(a'_1,a'_2\) and the matching
ordinate signs. Then the log modulo \(19^2\) is
\[
 \log([N]D_i)\equiv
 \sum_{j=1}^{2}\frac{a'_j-a_j}{2b_j}(1,a_j)\pmod {19^2}.
\]
This is integration of the two regular differentials locally,
or the first derivative of the Abel–Jacobi map. The replay
uses exact \(19\)-adic precision tracking; every quadratic
CRT inverse and leading coefficient used for Cantor reduction
is certified nonzero, and the necessary output precision and
the disk/sign matches are checked. Divide by \(19N\) to obtain
the two generator columns. The tangent is obtained directly
from the Belyi formula: in its original chart \(x=c\),
\(ds/dx=1/(2A(c))\). The two local computations verify that
the chart and this derivative are units where needed.

Let \(V\subset\mathbf Q_{19}^4\) be the span of the two log
columns before reduction. Since the first two columns are
independent modulo 19 after division by 19,
\(V\cap\mathbf Z_{19}^4\) has exactly their \(\mathbf Z_{19}\)-span.
Any \(M\in D_4(K)\) as above must have the paired
\(\log([M-Q])\) in \(V\), by the rank certificate;
torsion vanishes under this logarithm.
In the two \(Q\)-disks, \(s\) is a regular integral parameter
but may be taken independently for this argument. If \(M\ne Q\),
let \(m\ge1\) be the smaller of the two valuations of the local
parameter displacements. Divide the paired log by \(19^m\).
The result is integral and reduces to a **nonzero** vector in the
two-disc tangent plane: at least one displacement divided by
\(19^m\) is a unit, each tangent is nonzero in its own block,
and all integrated higher terms vanish modulo 19 since
\(n-\operatorname{ord}_{19}(n+1)>0\) for \(n\ge1\).
The resulting vector must also reduce into the log plane.
The determinant check makes their intersection zero, a
contradiction. Hence \(M=Q\), giving \(t=1\) and \(Z=0\),
which is excluded. Conjugating the model gives the same
argument for \(D_7\).

## Rejecting replay

With Python and PARI/GP, from the repository root:

```sh
python scripts/signature_3511_reducible_at_19.py
python scripts/signature_3511_model_torsion.py
gp -fq scripts/signature_3511_model_rank.gp
gp -fq scripts/signature_3511_cusp_log.gp
```

The exact model, monodromy and level-lowering inputs have their
separate replays in the linked notes.
