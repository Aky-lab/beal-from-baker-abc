# Beal’s conjecture from the numerical bound \(c\le3300\operatorname{rad}(abc)^{4/3}\)

**Akram Younso · 8 December 2026**  
Project direction and correspondence: [Akram Younso](mailto:AkramYounso@protonmail.com).

## Stronger headline: four thirds at the same constant

**Theorem.** Under the same published-classification inputs, the exact computation now proves that every primitive positive sum of three nontrivial powers with exponents at least three has
\[
 c>3300R^{4/3}.
\]
Thus \(c\le3300R^{4/3}\) is sufficient for Beal; at any \(R>1\) this upper bound is \(R^{1/21}\) times Yao's \(3300R^{9/7}\), strictly larger and therefore a weaker sufficient assumption. The proof does not start from either the \(13/10\) statement below or Yao's conclusion.

Use the same initial exclusions and reciprocal bound. The global cutoff from \(1-(4/3)(71/105)=31/315\) and \(3300^{25}<10^{88}\) is \(M<10^{36}\), so every reduced exponent is at most 119. After the exclusions there are 4,896 sorted signatures. In the exact cutoff formula below replace \(13,10\) by \(4,3\) respectively. The largest cutoff is \(24\,124\,534\,585\,398\,028\,565\,904\,829\,331\,659\,135\) at \((3,5,7)\). The resulting 107 nonempty pair boxes have 931,621,291,774 unsieved pairs. The largest outer base limits are 266,064,111 and 108,879, so the signed C++ loop indices fit safely. The exact manifest SHA-256 is `12ed3a728aec4d21d123a3b69e1352c30e3a83e98e64230b644608598a62b0c0`.

Each of two verifier builds tested all six residue shards \(z=2+j\bmod 6,\ 0\le j<6\), covering every \(2\le z\le\lfloor B^{1/k}\rfloor\) exactly once. They use different primary residue wheels and different exact-root routines, and share the manifest and CRT construction. Both recorded all 107 rows on all six shards and **zero primitive hits**. The different nonprimitive diagnostic counts, \((27,1,10,6,4,4)\) and \((15,0,9,6,1,4)\), reflect intentional different coprimality skipping before the final test and are not compared as counts of all nonprimitive solutions. Unlike the 13/10 replay, no unsieved plain full rectangle replay is claimed for four thirds.

```sh
set -eu
python3 numerical-envelope/numerical-envelope-rows.py 4 3 3300 > /tmp/rows-4-3
c++ -O3 -std=c++17 numerical-envelope/numerical-envelope-sharded.cc -o /tmp/wheel-A
c++ -O3 -DBISECT -std=c++17 numerical-envelope/numerical-envelope-sharded.cc -o /tmp/wheel-B
for exe in /tmp/wheel-A /tmp/wheel-B; do
  pids=''
  for j in 0 1 2 3 4 5; do
    "$exe" "$j" 6 < /tmp/rows-4-3 > "$exe.$j.log" &
    pids="$pids $!"
  done
  for pid in $pids; do wait "$pid"; done
  for j in 0 1 2 3 4 5; do
    test "$(wc -l < "$exe.$j.log")" -eq 108
    grep -Eq '^COMPLETE 107 rows; [0-9]+ filtered nonprimitive hits; 0 primitive hits (using the published classifications listed below and exact computation).**
Every primitive positive sum \(a+b=c\) of three nontrivial integer powers of exponents at least three has
\[
 c>3300\operatorname{rad}(abc)^{13/10}.
\]
Consequently the universal numerical assumption \(c\le3300R^{13/10}\) implies Beal. This is a strictly weaker assumption than \(c\le3300R^{9/7}\): the ratio of upper envelopes is \(R^{1/70}>1\). This comparison orders the numerical envelopes, not their equivalence to classical abc, Baker's inequality, or Alpöge's announced explicit statement. It does not assert this assumption is true or prove ordinary abc implies Beal.

## Classical steps and credit

We use the numerical-envelope strategy and **classical classification list** presented in [Yiran Yao, §§1–2](https://hexagonmath.org/pdf/2612.00786v1), building on the earlier numerical implication in [Younso v2](https://hexagonmath.org/2612.00605v2). We do **not** use Yao's theorem, computation, or bound \(3300R^{9/7}\) as a premise. The classification inputs are: Fermat's Last Theorem (diagonal); the signed Chen–Siksek theorem through \(10^9\) (two cubes); classical signed \((3,4,4)\); signed Siksek–Stoll \((3,4,5)\); Poonen–Schaefer–Stoll \((2,3,7)\) (none of the nonunit square-term bases is a square, removing \((3,4,7)\)); Poonen with modularity for signed \((3,5,5)\); and Bruin's signed \((2,4,5)\) equations specialized to a square base, excluding \((4,4,5)\). See Yao §2.1 for exact primary references. Their proofs are not part of this finite replay. No unrefereed generalized Fermat exclusions are used. Unit bases are dealt with by Catalan–Mihăilescu; all nonzero powers under consideration then have bases at least two.

Reduce each exponent to four or an odd prime dividing it. Write the reduced exponents as \(i\le j\le k\), \(M=c\), and \(s=1/i+1/j+1/k\). Before globally bounding \(k\), the classification inputs imply \(s\le71/105\): if the two smallest are both 3, only \(k<105\) needs exclusion to establish this reciprocal bound. Otherwise enumerate the small pairs \((3,4),(3,5),(4,4)\); the remaining pairs immediately satisfy the bound. If \(M\le3300R^{13/10}\), then \(R<M^s\), hence \(M^{1-13s/10}<3300\). With \(3300^{25}<10^{88}\), the exact global round-up in the generator is \(M<10^{30}\) and \(k\le99\). Only now does one use Chen–Siksek to drop all the remaining two-cube rows. There are 2,871 sorted signatures after the exclusions.

For the exponents \(u,v\) in the two input positions and \(t=a/M\), keep the factor \(t^{1/u}(1-t)^{1/v}\) in \(R\le xyz\). Its maximum occurs at \(t=v/(u+v)\) and is increasing in \(u\) and \(v\), so use \((u,v)=(j,k)\) in every orientation. If \(L=\mathrm{lcm}(i,j,k)\), then
\[
 M^{10L-13(L/i+L/j+L/k)}
 \le \frac{3300^{10L}k^{13L/j}j^{13L/k}}{(j+k)^{13L/j+13L/k}} .
\]
The right side is rounded down before the integer root; this is exact because the left side is an integer. The generator also discards rows early using the rigorously rounded-up \(10^{(88/25)/(1-13s/10)}\) bound, before the exact tighter calculation. A row is empty if it does not admit two ordered nonunit bases within the allowed cutoffs. The nonempty row count is **103**, and the total size of their unsieved pair boxes is **6,957,753,364**.

## Exact terminal and evidence

For each row, enumerate \(2\le y\le\lfloor B^{1/j}\rfloor,\ 2\le z\le\lfloor B^{1/k}\rfloor\), using \(y<z\) when \(j=k\). Test both \(y^j+z^k\le B\) and \(|y^j-z^k|\) for an exact \(i\)-th power of a base at least two; the former expression is tested only if it meets the cutoff. The signed difference covers either of the other additive positions. A hit is primitive exactly when \(\gcd(y,z)=1\). Our implementation uses CRT to enumerate only candidate residues that pass necessary power-residue and coprimality tests. That changes traversal, not the domain of possible primitive hits. Two compiled versions use different wheels and exact-root methods (bisection in the second), and both give zero primitive hits in all 103 rows. They share the exact manifest and CRT code, so these two versions are not described as fully independent proofs. Filtered nonprimitive-hit counts differ by design and are not claimed as invariant. A separate [plain rectangular enumerator](check-yao-envelope-replay.cc), with no CRT wheel or coprimality skipping before the exact hit test, independently traversed all 6,957,753,364 pairs, found 48 nonprimitive power hits and zero primitive hits.

```sh
python3 numerical-envelope/numerical-envelope-rows.py 13 10 3300 > /tmp/rows-13-10
c++ -O3 -std=c++17 numerical-envelope/numerical-envelope-wheel.cc -o /tmp/beal-wheel
c++ -O3 -DBISECT -std=c++17 numerical-envelope/numerical-envelope-wheel.cc -o /tmp/beal-wheel2
/tmp/beal-wheel < /tmp/rows-13-10
/tmp/beal-wheel2 < /tmp/rows-13-10
```

Manifest SHA-256: `5efd1b063ed76c156a149f500875834356bb340c69e1c312ae8481250b55b5b6`. No claims of unconditional Beal, proof of the new radical inequality, or external review.
 "$exe.$j.log"
  done
done
```

This does not prove that the numerical radical assumption holds, nor does it rely on any announced or merely conjectured proof of that assumption.

## Earlier thirteen-tenths envelope

**Theorem (using the published classifications listed below and exact computation).**
Every primitive positive sum \(a+b=c\) of three nontrivial integer powers of exponents at least three has
\[
 c>3300\operatorname{rad}(abc)^{13/10}.
\]
Consequently the universal numerical assumption \(c\le3300R^{13/10}\) implies Beal. This is a strictly weaker assumption than \(c\le3300R^{9/7}\): the ratio of upper envelopes is \(R^{1/70}>1\). This comparison orders the numerical envelopes, not their equivalence to classical abc, Baker's inequality, or Alpöge's announced explicit statement. It does not assert this assumption is true or prove ordinary abc implies Beal.

## Classical steps and credit

We use the numerical-envelope strategy and **classical classification list** presented in [Yiran Yao, §§1–2](https://hexagonmath.org/pdf/2612.00786v1), building on the earlier numerical implication in [Younso v2](https://hexagonmath.org/2612.00605v2). We do **not** use Yao's theorem, computation, or bound \(3300R^{9/7}\) as a premise. The classification inputs are: Fermat's Last Theorem (diagonal); the signed Chen–Siksek theorem through \(10^9\) (two cubes); classical signed \((3,4,4)\); signed Siksek–Stoll \((3,4,5)\); Poonen–Schaefer–Stoll \((2,3,7)\) (none of the nonunit square-term bases is a square, removing \((3,4,7)\)); Poonen with modularity for signed \((3,5,5)\); and Bruin's signed \((2,4,5)\) equations specialized to a square base, excluding \((4,4,5)\). See Yao §2.1 for exact primary references. Their proofs are not part of this finite replay. No unrefereed generalized Fermat exclusions are used. Unit bases are dealt with by Catalan–Mihăilescu; all nonzero powers under consideration then have bases at least two.

Reduce each exponent to four or an odd prime dividing it. Write the reduced exponents as \(i\le j\le k\), \(M=c\), and \(s=1/i+1/j+1/k\). Before globally bounding \(k\), the classification inputs imply \(s\le71/105\): if the two smallest are both 3, only \(k<105\) needs exclusion to establish this reciprocal bound. Otherwise enumerate the small pairs \((3,4),(3,5),(4,4)\); the remaining pairs immediately satisfy the bound. If \(M\le3300R^{13/10}\), then \(R<M^s\), hence \(M^{1-13s/10}<3300\). With \(3300^{25}<10^{88}\), the exact global round-up in the generator is \(M<10^{30}\) and \(k\le99\). Only now does one use Chen–Siksek to drop all the remaining two-cube rows. There are 2,871 sorted signatures after the exclusions.

For the exponents \(u,v\) in the two input positions and \(t=a/M\), keep the factor \(t^{1/u}(1-t)^{1/v}\) in \(R\le xyz\). Its maximum occurs at \(t=v/(u+v)\) and is increasing in \(u\) and \(v\), so use \((u,v)=(j,k)\) in every orientation. If \(L=\mathrm{lcm}(i,j,k)\), then
\[
 M^{10L-13(L/i+L/j+L/k)}
 \le \frac{3300^{10L}k^{13L/j}j^{13L/k}}{(j+k)^{13L/j+13L/k}} .
\]
The right side is rounded down before the integer root; this is exact because the left side is an integer. The generator also discards rows early using the rigorously rounded-up \(10^{(88/25)/(1-13s/10)}\) bound, before the exact tighter calculation. A row is empty if it does not admit two ordered nonunit bases within the allowed cutoffs. The nonempty row count is **103**, and the total size of their unsieved pair boxes is **6,957,753,364**.

## Exact terminal and evidence

For each row, enumerate \(2\le y\le\lfloor B^{1/j}\rfloor,\ 2\le z\le\lfloor B^{1/k}\rfloor\), using \(y<z\) when \(j=k\). Test both \(y^j+z^k\le B\) and \(|y^j-z^k|\) for an exact \(i\)-th power of a base at least two; the former expression is tested only if it meets the cutoff. The signed difference covers either of the other additive positions. A hit is primitive exactly when \(\gcd(y,z)=1\). Our implementation uses CRT to enumerate only candidate residues that pass necessary power-residue and coprimality tests. That changes traversal, not the domain of possible primitive hits. Two compiled versions use different wheels and exact-root methods (bisection in the second), and both give zero primitive hits in all 103 rows. They share the exact manifest and CRT code, so these two versions are not described as fully independent proofs. Filtered nonprimitive-hit counts differ by design and are not claimed as invariant. A separate [plain rectangular enumerator](check-yao-envelope-replay.cc), with no CRT wheel or coprimality skipping before the exact hit test, independently traversed all 6,957,753,364 pairs, found 48 nonprimitive power hits and zero primitive hits.

```sh
python3 numerical-envelope/numerical-envelope-rows.py 13 10 3300 > /tmp/rows-13-10
c++ -O3 -std=c++17 numerical-envelope/numerical-envelope-wheel.cc -o /tmp/beal-wheel
c++ -O3 -DBISECT -std=c++17 numerical-envelope/numerical-envelope-wheel.cc -o /tmp/beal-wheel2
/tmp/beal-wheel < /tmp/rows-13-10
/tmp/beal-wheel2 < /tmp/rows-13-10
```

Manifest SHA-256: `5efd1b063ed76c156a149f500875834356bb340c69e1c312ae8481250b55b5b6`. No claims of unconditional Beal, proof of the new radical inequality, or external review.


## Attribution, disclosure, and license

This standalone numerical implication is separate from the Baker-conditional theorem. We credit Yiran Yao’s numerical-envelope proof and classical input list; neither his finite theorem nor his replay is an input. Computation and drafting were primarily AI-assisted; exact replays are not independent human refereeing or Lean formalization. Manuscript and original accompanying files: [CC BY-SA 4.0](../LICENSE).
