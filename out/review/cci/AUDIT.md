# Audit of `out/independent/v2/Cci.java`, second part (26 December 2026)

First part: `out/review/cci_v2_review.md` (25 December): lemmas followed, all code read, no error found. It left two gaps in the program: the rounding estimates of the float part were only read, and three heuristic functions were only skimmed. This part closes both. Reviewer: Claude (Skeptic). The author of the program is also Claude. Neon has reviewed it independently (`out/neon/cci_review.md`, section 4 below). No person has read the program.

## 1. Rounding of the float part, recounted

u = 2^-24. "Needed" is my own count, always rounded up. "Measured" is the largest error found by `Round.java` for n = 5 to 10 (3.7 million boxes, 553 million inner nodes; half of the boxes are reached by random paths of the search itself).

| Place (line) | Needed | Available | Measured |
|---|---|---|---|
| disc, root (125) | 4 * 2^-21 = 2^-19 | 2^-17 | box never too small |
| disc, sides (127) | 2^-22 | 2^-18 | same |
| lower end of R (129) | 9.1u + 2^-22 = 13.1u | 64u | same |
| centre of mass (139) | 11 * 2^-20 | 32 * 2^-20 | same |
| differences (147, 203) | 2 * 2^-22 | 4 * 2^-22 | same |
| back to the coordinates (163) | 2 * 2^-22, see note 1 | 4 * 2^-22 | same |
| distance cut (150, 154) | 3 * 2^-25 | 64 * 2^-25 | same |
| corner inside the circle (168) | 4u | 64u | same |
| force range `fhi` (109) | 11u, other branch 6u | together with the sum: | |
| sum of 9 forces (169 to 181) | 20.1u (1 + sum) | 64u (1 + sum) | same |
| half-width (203) | 2 * 2^-23 | 4 * 2^-23 | in "test" |
| circle on an edge (238) | 1.5u + 2u | 8u | 0.9u |
| inner node, position (195) | 221u | 512u for D, products and slopes together | 9.1u |
| inner node, force (195) | 55u / r_n^2 | 205u / r_n^2, all alpha parts need 63u | 6.7u |
| end node, force (189) | 17u / r^2 | 205u / r_n^2 | in "test" |
| products of a node (263) | 4u (...) | in the two lines above | in "sum" |
| arc, value (276) | 43u size | 256u size | in "test" |
| arc, direction (275) | 2^-10, see note 5 | 2^-8 | in "test" |
| \|alpha\| (265) | 4u | 16u | in "sum" |
| S, lambda part (332) | 61u | 128u | 4.3u for |
| S, pairs (332) | 50u | 128u | all sums |
| S, h\|g\| (332) | 44u | 128u | together |
| S, beta part (332) | 330u | 512u | |
| cuts, slope (341) | 9u ga | 32u ga | cut never too large |
| cuts, quotient (341) | 3u | 16u + 2^-20 | same |

All margins of S together: at most 1.5% is used in 3.7 million boxes. My count agrees with the section "Rounding" of `NOTES.md`; one number differs (one component of the node force is 39u instead of 38u, without consequence).

Notes.
1. For the way back to the coordinates the notes say "each at most 2^-22". The sum can be as large as 9.6, where one operation loses 2^-21 and the margin would only just be enough. That case has no effect: a new end matters only if it lies inside the old interval, so its size is at most 3.2.
2. Overflow: lambda is at most 10^6, so |alpha| <= 2.9 * 10^6, and 45 pairs with the remainder 10^30 give 1.3 * 10^38 < 3.4 * 10^38. No infinity, no NaN in S. A NaN would not discard a box anyway (`Sv > 0` is false) and gives no cut (`mn`, `mx` ignore it).
3. S = 0 exactly gives a cut to width 2^-20. That is right: the true S is then positive (margin 10^-6), so the box holds no solution.
4. A box that is still alive can have a pair rectangle with y0 > y1 (the last step of the first stage may produce it). Such a box holds no solution, so any answer is right; the values stay finite.

5. (Found by Neon, not by me.) The direction of gamma is divided by |gamma| + 10^-20. For |gamma| < 10^-16 it can be so wrong that an arc is left out. Then all multipliers of the pair are below 2 * 10^-13, and the missing value is below 10^-11, far less than the constant 10^-6 in S.

## 2. Heuristic functions

List of all arrays that each function writes (made by a script from the source): `factor` writes A, id, x; `update` writes lam, bet, lamG, betG, dL, dB, slope, gain; `score` writes sc. None of them touches a box (lo, hi, nlo, nhi), its centre and half-widths, the rectangles, nodes, remainders or reference forces. Lemma 12 holds for every choice of the multipliers, and `update` clips them to [-10^6, 10^6] (a NaN becomes -10^6). So an error in these three functions can only make the search slower.

## 3. The measuring program

`Round.java` computes everything again in double from the formulas of the lemmas, without margins. It takes from `Cci` only the float inputs: box, multipliers, reference forces, break points on the edges (these may be chosen freely) and the decision "piece too long".

`planted.py`: 12 errors planted in copies of `Cci.java` (a margin or a bound changed), all 12 noticed; the unchanged program is clean.

A false alarm on the way: the first run for n = 10 flagged 48 nodes. They belonged to discarded boxes that my program had tested anyway (note 4). Such boxes are now skipped and counted (50 lanes in 133,277 rounds).

Repeat: `bash run.sh n seconds seed` and `python planted.py 14`. Results: `round_n5.log` to `round_n10.log`.

## 4. Neon's review, checked

Neon read the proofs and the code without looking at `out/review/`, and found no way to lose a solution. Its rounding table agrees with section 1 (some of its counts are finer, none is above the available margin). Points it raised, and what I did with each:

| Point | My check | Result |
|---|---|---|
| `Fin.finish`, line 608, "wrong": the two halves of a slanted box only touch, rounding opens a gap | True. Measured gap 3e-16. `clip` (line 615) adds 1e-12 to every T before a half is used; the only comparison before it has a margin of 1e-13. Test `Halves.java`: 268,075 boxes centred exactly at a known solution, none lost | program right, first notes wrong, corrected in `notes/cci_proof.md` |
| `evaluate`: arc missed for tiny multipliers | True, see note 5 | program right, sentence added |
| `tighten`: a doubtful sign of g is only harmless because of the constant 10^-6 | True, see note 3 | program right, sentence added |
| Lemma 16: case w = w' = 0, and pieces that are too long; Lemma 17: h_v >= c_v - lo_v | True, missing steps in the text | added |
| `clip`: 1.2e-15 per centre should be 2.1e-15 | True for sides up to 0.1; 361 * 2.1e-15 = 7.6e-13 < 1e-12 | number corrected |
| `run`: a ledger with Windows line ends or a damaged line is not noticed by the program itself | True, `check.py` notices both | no change |
| `check_ledger.py`, "wrong": passes after 20 random pieces, accepts a changed environment | True. It was never meant as the official check | the draft of the official check (`out/verify_draft10/verify/check.py`) starts `javac` and `java` itself without Java options from the environment, demands the audited settings, and compares the number of mirror-symmetric shapes with `--symmetric n`. PASS and exit 0 only if every piece was computed in that run |

Its two derivative formulas (Lemmas 16 and 18) are now in the proof text; I checked both exactly.

**Second review by Neon** (`out/neon/check10_review.md`: the draft of the official check and the corrected proofs). A false PASS from a ledger or a claim file is not possible. Three points, all right and all closed: `javac` took code from `CLASSPATH` (now `-cp`; `out/verify_draft10/classpath.py` shows that a planted processor ran before and does not run now); "all numbers stay finite" for an empty pair rectangle was wrong (they can be NaN, without effect on other boxes); the gap between two halves is up to 2.1e-15 on each side, not in total.

## 5. More tests

* Start boxes (`roots.py`): for n = 3 to 10 exactly one for every non-decreasing sequence of strips (715 for n = 10), covering the whole range, with the right order flags. Exact fractions.
* Vector instructions (`plain.py`, `plain.log`): 133 random pieces of the 10-body ledger computed without them (Java then does the 8 boxes one by one), 332 pieces with array checks switched on (1.24 million boxes): the same lines as in the ledger. Also the whole search for n = 5 and 33 pieces for n = 6.

## Result

No error found. Not covered: errors of the Java machine beyond the tests in section 5 (the first program does not use vector instructions, and the graphics card programs are two more implementations with the same result), and no review by a person.
