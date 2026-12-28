# Planar central configurations of equal masses

Code and data by Nijat Ahmadov.

**Results.** Up to translation, scaling, rotation, reflection and renumbering there are

* exactly **42** planar central configurations of **nine** equal point masses, 39 of them with a mirror axis,
* exactly **67** planar central configurations of **ten** equal point masses, 55 of them with a mirror axis.

All of them were known from numerical work. New are the computer-assisted proofs that there are no others.

**How sure is this?**

* The complete check for nine bodies passed on 25 December 2026 with the first program and on 28 December 2026 with the second one. The complete check for ten bodies passed on 27 December 2026.
* For nine bodies two separately written programs made the complete search on an ordinary processor, and both give the same list. They share some lemmas and the final comparison of the solutions.
* For ten bodies only the second program made the complete search on an ordinary processor. The first program found the same 67 configurations in three searches on a graphics card, but only a small part of these was computed again on the processor. That exactly 55 of the 67 have a mirror axis is also proved by a separate search. So what rests on the second program alone is that there are not more than twelve without a mirror axis.
* No expert in the field has reviewed the proofs yet. The lemmas, the programs and the texts were largely written by AI systems (Claude, GPT and Gemini), which also reviewed each other's work.

**Paper.** [`paper/nine_and_ten_bodies.pdf`](paper/nine_and_ten_bodies.pdf) contains both proofs. It replaces the paper on nine bodies alone, which is in version v1.0 of this repository.

## Repeat the check

Needed: Python 3.12 (standard library only) and a JDK 17 with `java` and `javac` on the path. Everything was run on Windows 11; other systems were not tried. The environment variables `CLASSPATH`, `JAVA_TOOL_OPTIONS` and `JDK_JAVA_OPTIONS` should not be set.

`python verify/check.py` checks the claim in `out/candidate.json`. The folder `out/claims/` has three claims. Copy one of them to `out/candidate.json`:

| claim | search | complete check on a Ryzen 5 3600 |
|---|---|---|
| `nine.json` (this is `out/candidate.json` now) | nine bodies, first program | about ten hours with ten threads |
| `nine_second_program.json` | nine bodies, second program | 47 minutes with 8 threads |
| `ten.json` | ten bodies, second program | about 12 hours with 12 threads |

| command | what it does |
|---|---|
| `python verify/check.py --self-test` | solved cases with few bodies and damaged inputs, a few minutes |
| `python verify/check.py` | spot check of the claim. It ends with exit code 2, "NOT PROVED", because only a part is computed again |
| `python verify/check.py` with the environment variable `REPLAY_SECONDS=1e9` | the complete check. Every box is computed on the processor. Exit code 0 means that the list is proved |

In PowerShell, for ten bodies:

```powershell
Copy-Item out/claims/ten.json out/candidate.json; $env:REPLAY_SECONDS = "1e9"; python verify/check.py
```

`THREADS` sets the number of threads. The graphics card is not needed. For `nine.json` its files only say how the search is divided into parts, and all their numbers are compared with the new computation.

The logs show longer times, because the runs were paused: 25 hours for nine bodies, 14 hours for ten.

## The second program by itself

`out/independent/` has the same program with a separate checking script and its tests. It needs Git Bash and works only on Windows, because it sets the process priority the Windows way.

```
cd out/independent
python check_ledger.py ledgers/n9.ledger replay=20      # check the finished search, compute 20 random pieces again
bash run.sh Cci run 9 threads=4 depth=9 file=new9.ledger # search again from the start, 70 minutes with threads=12
```

The ledgers contain a hash of the compiled classes. With another compiler version the hash can differ. `check_ledger.py` then rejects the ledger. `verify/check.py` does not compare this hash, because it computes the pieces again.

## Files

| path | content |
|---|---|
| `paper/` | the paper, its source, and `make_tables.py`, which makes Tables 3 and 4 and both figures (needs numpy) |
| `verify/` | the checker. `check.py` is the main program, `core.inc` and `shell.java` are the search of the first program in single precision, `CC.java` finishes its small boxes in double precision, `Cci.java` is the second program |
| `problem.md`, `notes/` | working notes with the lemmas and the rounding analysis, in the numbering that the code uses |
| `out/candidate.json`, `out/claims/` | the claims that `check.py` checks |
| `out/gpu/list_n9.json`, `list_n10.json` | coordinates of the 42 and the 67 configurations |
| `out/gpu/verify_n9_complete.log` | log of the complete check for nine bodies, first program |
| `out/independent/verify_n10_complete.log` | log of the complete check for ten bodies, second program |
| `out/independent/verify_n9_complete.log` | log of the complete check for nine bodies, second program, run from a fresh download of this repository |
| `out/independent/second_run_n10.log` | log of a second run of the 17,756 pieces for ten bodies that had been computed only once, with the array bounds checks switched on. All lines are the same as in `ledgers/n10.ledger` |
| `out/independent/ledgers/` | the searches of the second program for five to ten bodies |
| `out/gpu/runs/n9_kernel2/` | the two searches on the graphics card that the check for nine bodies starts from |
| `out/gpu/verify_n8.log`, `out/gpu/tree_n5_n7.log` | the first program for five to eight bodies |
| `out/gpu/check_n10.log` | the first program for ten bodies: two searches on the graphics card compared, and a small part computed again on the processor |
| `src/gpu2/` | the search on the graphics card (needs CUDA and cupy). `src/gpu/` is the earlier version with a weaker test |
| `out/fast/` | a version of the second program for the graphics card, about 29 times faster. It is not part of the proof and has not been reviewed. For ten bodies it gives the same solutions in all 360,261 pieces: `python cmp_solutions.py ../independent/ledgers/n10.ledger ledgers/n10.ledger` |
| `out/review/rounding/`, `out/review/cci/` | measured rounding errors of the first and of the second program |
| `out/skeptic_run10/gpu2/` | tests that try to break the bounds of the first program, and the planted errors |
| `out/referee/` | numerical search from random starting points (`T4.java`) and from points near the known configurations (`T5.java`), with the list `list9.txt` they compare with. The output of the million runs was not kept. In this folder, `javac T4.java` and `java T4 9 15 1 list9.txt` repeat a part of them in 15 seconds |
| `out/cc/` | the separate searches with a mirror axis, and smaller numerical searches |

The raw data of the other complete searches on the graphics card are not included because of their size. Their logs are in `out/gpu/runs/seven_strips/` (nine and ten bodies) and `out/gpu/runs/n9_kernel1/`. The log in `n9_kernel1` ends with a crash: the computer was shut down during the extra check on the processor. The two searches themselves were finished and agree.

## Numbering of the lemmas

| paper | code and notes |
|---|---|
| Lemma 2 | text before Lemma 1a in `problem.md` |
| Lemma 3 | Lemma 2(ii) |
| Corollary 4 | Lemma 2 and Lemma 8 |
| Lemma 5 | Lemma 9 |
| Lemma 6 | Lemma 10 |
| Lemma 7 | Lemma 3 and Lemma 3' |
| Lemma 8 | Lemma 12, for halves of a box Lemma 13. A simpler form is Lemma 5 |
| Lemma 9 | Lemma 11 |
| Lemma 10 | text after Lemma 11 |
| Lemma 11 | Lemma 6 |
| Lemma 12 | Lemma 7 |
| Lemmas 13, 14, 15 | Lemmas 16, 17, 18 in `notes/cci_proof.md` (second program) |
| Appendix A | `notes/gpu2_proof.md` |
| Appendix B | `notes/cci_proof.md` |

Names in the notes such as Astra, Neon, Skeptic or Referee are the AI systems and the roles they had.

## Licence

Code, notes and data are under the MIT licence (`LICENSE`). The paper itself (the `.tex` and `.pdf` files in `paper/`) is not covered by it.

If you use this work, please cite the paper.
