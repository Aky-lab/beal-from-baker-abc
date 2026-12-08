# Beal from the numerical envelope `c ≤ 3300 rad(abc)^(27/20)`

This revision strengthens the sufficient envelope in the four-thirds preprint and replaces its citation for the signed (3,4,4) exclusion with Henri Cohen, *Number Theory*, vol. II, Proposition 14.6.6. It does not prove the numerical premise.

- [Manuscript PDF](beal-27-20.pdf) and [TeX source](main.tex)
- [Exact integer manifest](rows) and [shard totals](replay-results.txt)

For the terminal verification, install Python 3, a C++17 compiler and GMP development headers. Run in this directory:

```sh
python3 gen.py 27 20 3300 > generated.tsv
cmp generated.tsv rows
python3 audit.py 27 20 3300 rows 136
g++ -O3 -std=c++17 wide.cc -lgmpxx -lgmp -o wideA
g++ -O3 -std=c++17 -DBISECT wide.cc -lgmpxx -lgmp -o wideB
bash run-shards.sh wideA 8 passA
bash run-shards.sh wideB 8 passB
```

Each of the eight shards visits a distinct residue class of the second base modulo eight. Both builds completed all 110 nonempty rows with zero primitive hits. The builds use distinct residue wheels and different exact-root routines but share CRT enumeration. The separate integer audit checks the included roots and the omitted signatures without root extraction. The manifest contains 28,650,306,911,496 unsieved base pairs, not the number of arithmetic root tests performed.

To replay only the largest box, put the `3 5 7` line from `rows` on standard input to each binary. The height bound on that line is 645155151704630720746407063333156083658, with base caps 57800664 and 350136. Run all eight shards to cover it. The source and outputs are supplied for independent review, not represented as a Lean proof.

The manuscript and original verification materials are CC BY-SA 4.0.
