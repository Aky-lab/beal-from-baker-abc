# Neither direct ghost is excluded by independent local tests

For each direct ghost packet in signature \((3,5,11)\), at
**every** rational place there is a local primitive triple
satisfying \(X^5+Y^3=Z^{11}\) and the direct residual congruence
on decomposition groups over \(K=\mathbf Q(\sqrt5)\).
The triples are chosen independently. This does not produce
one rational primitive triple or a global Galois congruence.
It explains why a stronger local-only test cannot finish these
packets, even if it uses full decomposition groups rather
than traces or conductors.

## The local witnesses except at 3

Choose the relevant ghost model \((X_0,Y_0)=(1,2)\) or
\((-3,6)\), and put \(m=X_0^5+Y_0^3\), so \(m=9\) or \(-27\).
Take \(d=m^{-3}\). Then
\[
(X,Y,Z)=(d^3X_0,d^5Y_0,m^{-4})
\]
satisfies the original equation exactly, with both \(X,Z\)
units at every finite prime other than 3. Its Frey surface
is the ghost surface itself, since the weighted scaling
preserves \(t\) and induces the curve isomorphism
\((U,V)\mapsto(dU,d^3V)\), compatible with the real
multiplication. These triples work at the real place too.
They are not integral at 3, which is the one place requiring
a different witness.

## The full local comparison at 3

Write \(Y=3^kY_0\), \(k\ge1\), with \(X,Y_0\) units at 3.
For \(t=-X^5/Y^3\) the elliptic companion of
[Jaswal, §5.5](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf)
has model \(y^2+a x y+u y=x^3\), where
\(a=3^{k+1}\) and \(u=-X^5/Y_0^3\).
Its 2-division polynomial is
\[
F(x)=4x^3+a^2x^2+2aux+u^2.
\]
If \(\alpha^3=-u^2/4\), then \(F(\alpha+3v)/9\) has integral
coefficients over \(\mathbf Q_3(\alpha)\) and reduces to a
linear polynomial with derivative \(4\alpha^2\ne0\).
Indeed \(9\mid a\), and the terms beyond the linear term
are divisible by 3. Hensel gives a root within valuation
at least 1 of \(\alpha\); the distances between distinct
pure cubic roots have valuation \(1/2\).
Applying this at all three roots and using Krasner gives
identical splitting fields for \(F\) and \(x^3+u^2/4\).

The unit cubeclasses of \(\mathbf Q_3\) are determined mod 9.
For \(X\equiv\pm1,\pm2\pmod9\), \(-u^2/4\) has respectively
the nonzero cubeclass of 2 or 4. Thus the 2-division
splitting field is always \(\mathbf Q_3(\sqrt[3]2,\zeta_3)\).
For comparison, the exact 2-division cubic for each ghost
has a nonrational root in \(\mathbf Q(\sqrt[3]2)\), independently
checked in the replay. The normal closure at 3 is totally
ramified with group \(S_3\): translating the cubic for
\(\sqrt[3]2\) by \(-1\) makes it Eisenstein, and
\(\mathbf Q_3(\zeta_3)\) is ramified quadratic.

Here is why this calculation implies a direct congruence,
not just equality of conductor exponents. The companions
are potentially good; the inertia action on 2-torsion is
the quotient of the characteristic-three dicyclic
automorphism group \(\mathrm{Dic}_3\) by its scalar center.
For the model \(y^2=x^3-x\), this is the action on the
three abscissas \(0,\pm1\). Since the quotient is all of
\(S_3\), inertia has image \(\mathrm{Dic}_3\) (there is no
subgroup \(S_3\) in that group). The same projective
inertia quotient occurs on the companions' 5-torsion:
noncentral elements cannot reduce to scalars, by their
eigenvalues of prime-to-5 order. Jaswal Lemma 5.17
identifies the projectivized \(J_t[\sqrt5]\) with that
companion 5-torsion. In Jaswal's stable reductions at 3
(Proposition 5.8 and Lemma 5.9), the Jacobians both have
diagonal action on \(E_0\times E_0\), commuting with
the same matrix for \(\phi-1\). Thus their projective
inertia kernels agree.

After an inner conjugation aligning the two \(S_3\)
actions, the two dicyclic actions can differ only by a
central quadratic character of inertia. Any such
nontrivial character is the unique tame quadratic one,
namely the sign of the common \(S_3\) action. It is
trivial on the common projective kernel. The full
inertia kernels therefore agree as well. The action on
the invariant differentials is inverted between the
candidate and the ghosts (Proposition 5.8, Lemma 5.9).
The argument of Jaswal Proposition 5.10 now constructs
an inertia intertwiner \(\psi=\operatorname{diag}(hF_0,hF_0)\)
of the stable fibres, with \(\psi^\dagger\psi=3\) and
respecting the real multiplication.

It remains to include Frobenius at the place of \(K\).
For rational Frobenius \(\mathrm{Fr}\), the conjugate
\(\psi'=\mathrm{Fr}_s^{-1}\psi\mathrm{Fr}_t\) is again an
inertia and RM intertwiner with the same multiplier.
The commutant of the diagonal dicyclic action is
\(M_2(\mathbf Q)\), since it spans \(\operatorname{End}^0(E_0)\);
intersecting with the RM commutant gives \(K\).
So \(\psi^{-1}\psi'\in K\), and the Rosati condition
gives its square equal to 1. This is the same stable-fibre
calculation as in Jaswal's proof of Theorem 5.3, before
its restriction to an inert coefficient prime matters.
It gives \(\mathrm{Fr}_s^{-2}\psi\mathrm{Fr}_t^2=\psi\).
Since 3 is inert in \(K\), \(\mathrm{Fr}^2\) is the
Frobenius for \(K_3\). The degree-nine intertwiner
induces the direct isomorphism of the mod-11 RM
planes on the full decomposition group.

In particular take \(X=1,Y=3\) over \(\mathbf Z_3\).
The sum is 28, which has an 11th root in
\(\mathbf Z_3^\times\) by Hensel. This primitive local
triple meets the direct congruence for **both** ghosts.

The [two direct cases](signature-3511-ghost-orientation.md)
still require a global argument.

```sh
gp -fq scripts/signature_3511_ghost_local.gp
```
