# The two opposite ghost orientations are impossible at 19

**Later status.** [§6.230](../proof/detailed-proof.md#6230-the-terminal-signature-and-beal-under-bakers-explicit-abc-conjecture) excludes the two direct packets below the certified Baker bound. This note describes the preceding all-height reduction; it does not by itself exclude the direct packets without a height bound.

After the [nonsplit-CM exclusion](signature-3511-nonsplit-exclusion.md), the two direct ghost congruences are the only open packets for this signature under the stated reduction.
The [independent local tests are simultaneously viable at the level of each place](signature-3511-ghost-local.md); this is not a global congruence.

For a primitive solution of \(X^5+Y^3=Z^{11}\), assume the
[Frey reduction and exact-level classification](signature-3511-cm-split-exclusion.md).
For \(s=-1/8,9/8\), a congruence with \(J_s\) can only use
the **same** coefficient prime on both sides. The congruences
with the opposite RM prime are excluded at every size.
The two direct ghost congruences are **not** excluded.

Fix the place over 19 with \(\sqrt5\equiv9\bmod19\).
Order the two RM residual traces by the coefficient primes where
\(\sqrt5\) reduces to \(4,7\bmod11\), in the convention of the
[correspondence trace calculation](signature-3511-cover-fingerprint.md).
Using the algebraic \(S=a+b\) and \(B=ab\) before reduction,
the two exact profiles are:

| Ghost \(s\) | Smooth model \((X,Y)\) | \(S,B\) | Ordered trace pair mod 11 |
|---|---|---|---|
| \(-1/8\) | \((1,2)\) | \(4,-1\) | \((9,6)\) |
| \(9/8\) | \((-3,6)\) | \(-6,4\) | \((4,1)\) |

The models are the smooth reductions of the ghost surfaces by
[Jaswal's identification of the weighted family](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf), Lemma 2.1.
Conjugating the coefficient prime swaps the two trace positions.
An isomorphism of one RM plane forces the trace at each of the
two primes over 19; the traces at the other place are exchanged
because the two RM actions are conjugated by rational Galois.
Thus we need the ordered pair even if the congruence is stated
for just one coefficient prime.

If \(19\mid Z\), the nodal model has two equal residual traces and
cannot match either ghost. Otherwise, the [exact replay](../scripts/signature_3511_ghost_at_19.py)
counts the smooth model over both \(\mathbf F_{19}\) and
\(\mathbf F_{19^2}\) for every admissible residue pair. For
each ghost, there are exactly 18 pairs matching its unordered
profile, all in the single weighted scaling orbit
\((X,Y)\mapsto(d^3X,d^5Y)\) of its displayed model. For the
Frey model \(V^2=U^6+10XU^3+12YU+5X^2\),
\((U,V)\mapsto(dU,d^3V)\) realizes this scaling and respects RM
by the same-family identification. Equivalently the parameter
\(t=-X^5/Y^3\) is constant in the orbit. All 18 pairs therefore
have the **displayed** ordered pair, not its reverse.
In particular \(19\nmid XYZ\) and \(t\equiv s\bmod19\)
in the corresponding direct ghost branch.

The conclusion is unchanged if the RM convention swaps the two
coefficient-prime names throughout. This is the exact small-prime
version of the size-sensitive trace comparison in Jaswal
Proposition 4.16; the residual trace congruence here is checked
against every actual residue model rather than lifted using a
large-coefficient-prime inequality.

## The remaining branches

Together with Jaswal Theorem 3.6(a) and Proposition 4.15(c),
the direct orientation restricts \(t\bmod25\) to \(3,8\)
for \(s=-1/8\) and to \(13,23\) for \(s=9/8\).
In both cases \(X\equiv2Y^3\bmod5\), hence
\(Z\equiv2Y\bmod5\) by the original equation and the
bijectivity of cubing modulo 5. These local restrictions
do not by themselves close a direct branch.

Both ghost projective representations have image
\(\mathrm{PGL}_2(\mathbf F_{11})\). For the first RM
plane, the replay observes projective Frobenius orders
\(10,12\) at the chosen places of \(19,131\) for the
negative ghost and \(41,101\) for the positive ghost.
For each pair of distinct-root characteristic polynomials,
it verifies that the two companion matrices generate the
full group for **every** relative conjugation. This finite
group check requires no classification of maximal subgroups.
Conjugation on \(K\) gives the corresponding conclusion for
the other RM plane. In particular the action on the twelve
lines is transitive, with no invariant partition into blocks
of size six, because the full projective group is doubly
transitive. The degree-six divisor argument used
for [the nonsplit-CM model](signature-3511-nonsplit-frontier.md)
cannot be used here.

There is still a degree-twelve reduction. For the first
RM plane, let \(F_s/K\) be the field of one line of the
ghost. Its checked defining polynomial is the degree-12
polynomial \(P_H\) of the [line model](signature-3511-line-model.md)
at \(H=1/9\) or \(9\), respectively. The
[specialization replay](../scripts/signature_3511_ghost_line_fields.gp)
checks squarefreeness, irreducibility, and nonvanishing of
\(B(x)(x-c)\) at each root, so the corresponding
\(y=(H(x-c)-A(x))/B(x)\) is determined there.
A direct congruence identifies the candidate and ghost fibres
as \(G_K\)-sets. Consequently it would supply a point on the
line model over this specific \(F_s\), with \(t\in\mathbf Q\)
and the full ghost orbit. The known ghost point already
has these properties, so an arithmetic exclusion must
distinguish other points from that known one, not merely
prove that \(F_s\)-points exist.

## Replay

From the repository root, with PARI/GP:

```sh
python scripts/signature_3511_ghost_at_19.py
gp -fq scripts/signature_3511_ghost_line_fields.gp
```
