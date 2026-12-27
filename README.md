# Planar central configurations of equal masses

Code and data for the paper "The planar central configurations of nine equal masses" by Nijat Ahmadov: [`paper/nine_bodies.pdf`](paper/nine_bodies.pdf).

**Result.** Up to translation, scaling, rotation, reflection and renumbering, nine equal point masses in the plane have exactly 42 central configurations. 39 of them have a mirror axis. All 42 were known from numerical work. New is the computer-assisted proof that there are no others.

**Status.** The complete check passed on 25 December 2026. No expert in the field has reviewed the proof yet. The lemmas, the programs and the text were largely written by AI systems (Claude, GPT and Gemini), which also reviewed each other's work.

## Repeat the check

Needed: Python 3.12 (standard library only) and a JDK 17 with `java` and `javac` on the path. Everything was run on Windows 11; other systems were not tried.

| command | what it does |
|---|---|
| `python verify/check.py --self-test` | solved cases with few bodies and damaged inputs, a few minutes |
| `python verify/check.py` | spot check of the claim in `out/candidate.json`. It ends with exit code 2, "NOT PROVED", because only a part is computed again |
| `python verify/check.py` with the environment variable `REPLAY_SECONDS=1e9` | the complete check. Every box is computed on the processor. Exit code 0 means that the list is proved |

The complete check took about ten hours with ten threads on a Ryzen 5 3600. The log covers 25 hours, because the run was paused several times and the computer slept for a night. `THREADS` sets the number of threads. The graphics card is not needed: its files only say how the search is divided into parts, and all their numbers are compared with the new computation.

In PowerShell:

```powershell
$env:REPLAY_SECONDS = "1e9"; python verify/check.py
```

## The second program

It needs Git Bash and works only on Windows, because it sets the process priority the Windows way.

```
cd out/independent
python check_ledger.py ledgers/n9.ledger replay=20      # check the finished search, compute 20 random pieces again
bash run.sh Cci run 9 threads=4 depth=9 file=new9.ledger # search again from the start, 70 minutes with threads=12
```

The ledgers contain a hash of the compiled classes. With another compiler version the hash can differ. `check_ledger.py` then rejects the ledger, and the search has to be repeated.

## Files

| path | content |
|---|---|
| `paper/` | the paper, its source, and `make_tables.py`, which makes Table 2 and Figure 1 (needs numpy) |
| `verify/` | the first program. `check.py` is the main program, `core.inc` and `shell.java` are the search in single precision, `CC.java` finishes small boxes in double precision |
| `problem.md`, `notes/` | working notes with the lemmas and the rounding analysis, in the numbering that the code uses |
| `out/candidate.json` | the claim that `check.py` checks |
| `out/gpu/list_n9.json` | coordinates of the 42 configurations |
| `out/gpu/runs/n9_kernel2/` | the two searches on the graphics card that the check starts from |
| `out/gpu/verify_n9_complete.log` | log of the complete check for nine bodies |
| `out/gpu/verify_n8.log`, `out/gpu/tree_n5_n7.log` | the same program for five to eight bodies |
| `out/independent/` | the second program with its results for five to nine bodies (`ledgers/`, with the log of the run for nine bodies). Lemmas and rounding: `notes/cci_proof.md` |
| `src/gpu2/` | the search on the graphics card (needs CUDA and cupy). `src/gpu/` is the earlier version with a weaker test |
| `out/review/rounding/` | measured rounding errors (Appendix A) |
| `out/skeptic_run10/gpu2/` | tests that try to break the bounds, and the planted errors |
| `out/referee/` | numerical search from random starting points (`T4.java`) and from points near the known configurations (`T5.java`), with the list `list9.txt` they compare with. The output of the million runs was not kept. In this folder, `javac T4.java` and `java T4 9 15 1 list9.txt` repeat a part of them in 15 seconds |
| `out/cc/` | the separate search with a mirror axis, and a smaller numerical search |

The raw data of the two other complete searches on the graphics card (Section 7, "Other searches") are not included because of their size. Their logs are in `out/gpu/runs/seven_strips/` and `out/gpu/runs/n9_kernel1/`. The second log ends with a crash: the computer was shut down during the extra check on the processor. The two searches themselves were finished and agree.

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

Names in the notes such as Astra, Neon, Skeptic or Referee are the AI systems and the roles they had.

## Licence

Code, notes and data are under the MIT licence (`LICENSE`). The paper itself (`nine_bodies.tex`, `nine_bodies.pdf`, `table.tex` and `shapes.tex` in `paper/`) is not covered by it.

If you use this work, please cite the paper.
