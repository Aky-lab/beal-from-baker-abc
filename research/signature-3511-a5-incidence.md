# An incidence correspondence forces even rank

The Jacobian of the [index-eleven matching quotient](signature-3511-nonsplit-a5.md)
has **positive even Mordell–Weil rank** over
\(k=K(\sqrt{-11})\), \(K=\mathbf Q(\sqrt5)\).
Thus a rank-one approach on this quotient cannot work. This
does not rule out a comparison across all four places over 181.

Write \(C_A,C_B\) for the covers attached to the two conjugate
matching orbits. The diagonal \(\mathrm{PSL}_2(11)\)-action on
their product of generic fibres has two orbits, of sizes 55 and 66.
The 55-pair orbit is an incidence relation with matrix \(M\).
The [finite group replay](../scripts/signature_3511_a5_incidence.py)
checks that both \(MM^{\mathsf T}\) and \(M^{\mathsf T}M\) equal
\(3I+2\mathbf1\), where \(\mathbf1\) is the all-ones matrix.
It also checks that every nonsquare-determinant element takes
the incidence relation to its transpose when it interchanges
the two matching sets.

Take the closure of the 55-pair relation in the fibre product over
\(H\). Over \(k\) it induces maps \(T:J_A\longrightarrow J_B\)
and \(T^{\mathsf T}:J_B\longrightarrow J_A\). Both
compositions equal multiplication by 3: the matrix formula
holds as a correspondence on the generic fibre and hence on
the closed correspondences; the all-pairs relation acts
through \(\operatorname{Pic}^0(\mathbf P^1)=0\).
Thus the two Jacobians are isogenous. The arithmetic involution
of \(k/K\) swaps the Jacobians and interchanges \(T\) with
\(T^{\mathsf T}\). Consequently
\[
\begin{pmatrix}0&T^{\mathsf T}\\T&0\end{pmatrix}
\]
descends to a \(K\)-endomorphism of
\(\operatorname{Res}_{k/K} J_A\), and its square is \([3]\).
It gives a \(\mathbf Q(\sqrt3)\)-action on
\(J_A(k)\otimes_{\mathbf Z}\mathbf Q\), proving even rank.
The rational cusp difference is nontorsion by the
[good-reduction and torsion check](signature-3511-a5-at-181.md),
so the rank is at least two.

## On the nonsplit CM divisors

In either matching orbit let \(D_n\), \(n=2,3,6\), be the
divisor belonging to the corresponding normalizer orbit in a
nonsplit-CM fibre and let \(P\) be the totally ramified point
above \(H=\infty\). Put \(\delta_n=[D_n-nP]\) and use primes for
the other cover. The incidence relation satisfies
\[
T(D_2)=2D'_2+D'_6,\quad T(D_3)=D'_3+2D'_6,\quad
T(D_6)=3D'_2+4D'_3+2D'_6.
\]
These are exact orbit counts, and the transpose has the same
three formulas with the covers interchanged. Since \(T(P)=5P'\)
and the full fibre is linearly equivalent to \(11P'\), this gives
\[
T(\delta_2)=\delta'_2-\delta'_3,\qquad
T(\delta_3)=-2\delta'_2-\delta'_3.
\]
These identities relate the divisor classes available from the
same candidate parameter. They do not provide a global
exclusion. A multi-place logarithm calculation needs to use the
even-rank Mordell–Weil structure, rather than assume a
single generator.
