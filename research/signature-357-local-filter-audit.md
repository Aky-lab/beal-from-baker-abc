# Independent audit of the (3,5,7) local Hecke filters

This audit checks the **finite local-filter arithmetic** used in the
irreducible exceptional-field argument of [Chocian §6.2](https://arxiv.org/html/2609.26996v1#S6.SS2).
It uses the curve and local trace formulas in
[Pacetti–Villagra Torcomian §7.4](https://arxiv.org/html/2512.17845#S7.SS4)
as mathematical inputs. It does not prove those formulas or construct
the Brandt matrices from their defining lattices.

## Independent arithmetic

- For all 1,264 ordinary parameters at the 18 filter primes, a standalone
  C++ program counts the stated genus-two curve over the prime and
  quadratic fields. It uses just integer arithmetic and explicit
  quadratic field coordinates, not hypergeometric trace recognition.
  The trace polynomials agree over the integers with the upstream
  table as multisets at each prime. At the two inert primes the chosen
  rational trace is checked against the exact ordinary entries using
  half the genus-two trace over the norm field.
- For the two degenerate cases it independently evaluates the Jacobi
  sums modulo 7. It constructs the finite fields containing the
  required character, including degree four at 13 and 17, and tabulates
  the character exponents for each nonzero field element. It evaluates
  the sums in F7[Z]/Φ15(Z) and checks that the 82 resulting distinct
  modular values, counted per local branch and prime, match the supplied
  allowed roots after passage to both cyclotomic components and conjugation.
- It constructs each allowed set of traces directly in F49, including
  the two stated level-lowering values and the relative-degree-two
  relation a ↦ a²−2N where required. Seventeen archived filters
  agree exactly on F49. At 131 the old filter misses 1 and instead
  permits 4. Replacing it with X⁴⁹−X admits all 49 possible values and
  therefore cannot exclude the allowed trace. The inert filters at
  13 and 17 each allow the seven prime-field scalars, which already
  cover all independently replayed inputs and their boundary preimages.

The 37-prime upstream table is only used as an authenticated comparison
input; none of its source values or programs is redistributed. The
repaired filters passing this audit is not a full proof check. The
next exceptional-branch question is independent construction of the
Hecke operators and their filtered simultaneous decomposition. The
six pure-field cases and global field-classification input are also
outside this audit.

## Reproduce

Use the [September companion release](https://github.com/bbpcho/primitive-357/releases/tag/replay-companion-2026-09-23.1)
and [pinned upstream data](https://github.com/lucasvillagra/GFE-5p3/blob/e88f914c577ab6cf9a45e5cdd82c1993477fb423/Outputs/Data.txt).
The script verifies both input hashes. No downloaded program is executed.

```sh
c++ -std=c++17 -O2 scripts/signature_357_ordinary_counts.cpp -o ordinary_counts
./ordinary_counts > ordinary.tsv
python3 scripts/signature_357_filter_audit.py \
  --pvt-data Data.txt --ordinary-counts ordinary.tsv --companion-zip COMPANION.zip
```
