# Per-class ledger

Totals recomputed from the raw outputs by scripts/ledger.py.

The 741 enumerated systems of mixed sign form 371 isomorphism classes:
370 pairs under simultaneous source/target coordinate permutation, and
the self-paired f0740. No class is uncovered, and no collision
certificate of any system returned NONUNIT.

1. **Gröbner certificates: 365 classes, 730 systems.** Both members of
   every class hold a certificate. 653 systems hold only the monolithic
   certificate (results/fNNNN.out) and 73 only a decomposed one
   (hardfamily/aNNNN.out by minAssGTZ, bNNNN.out by facstd); f0632,
   f0641, f0648 and f0671 hold both, the monolithic one at the 7200 s
   budget.

2. **Theorems of PROOFS.md: 6 classes, 11 systems.**

   | Class | Weight | Proof |
   |---|---|---|
   | {740} | (0,1,−1) | Theorem 1.3 |
   | {738,739} | (0,1,−2) | Theorem 1.4 |
   | {720,723}, {721,722}, {728,729} | (3,−1,−1), (3,−2,−2), (4,−1,−1) | Theorem 2.1 |
   | {734,735} | (1,−1,−1) | Theorem 3.1 |

   One member of each pair has the listed weight; the other has it after
   a permutation and a sign change (Lemma 4.1).

The 123 enumerated systems not of mixed sign are labelled by
scripts/enumerate.py PROPER 113, WANG 2, LINEAR 1 (weights of one sign),
PLANAR-SPLIT 6 (one zero weight) and AXIS 1 (two zero weights).

A computation that did not finish is undecided and is counted nowhere
above. The negative control and the limitations are in CLASSIFICATION.md.
