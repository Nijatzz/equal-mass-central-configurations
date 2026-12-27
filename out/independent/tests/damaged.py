"""Does check_ledger.py notice damaged ledgers, and does an interrupted run continue correctly?   python tests/damaged.py   (needs ledgers/n5.ledger; exit code 0 = all right)"""
import os, re, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, HERE)
from check_ledger import BASH
good = open(os.path.join(HERE, "ledgers", "n5.ledger")).read(); lines = good.splitlines(); k = next(i for i, s in enumerate(lines) if "|" in s); e = next(i for i, s in enumerate(lines) if i and "|" not in s)
def put(i, s): return "\n".join(lines[:i] + s + lines[i + 1:]) + "\n"
CASES = [("unchanged", good, "LEDGER OK"), ("a piece is missing", put(e, []), "missing"), ("a piece is there twice", put(e, [lines[e]] * 2), "twice"), ("line cut off", good[:-9] + "\n", "bad or undecided"),
         ("no end of the last line", good[:-1], "unfinished"), ("undecided box", put(k, [lines[k].replace(" |", " UNDECIDED", 1)]), "bad or undecided"), ("one digit of a box number changed", put(e, [re.sub(r"^(P \d+ \S+ )(\d+)", lambda g: g[1] + str(int(g[2]) + 1), lines[e])]), "another result"),
         ("a solution is left out", put(k, [re.sub(r" \|[^|]*? \.$", " .", lines[k])]), "another result"), ("box of another piece", put(e, [re.sub(r"[0-9a-f]{8}", "0123abcd", lines[e], count=1)]), "another box"),
         ("other setting in the header", good.replace("small=0.03", "small=0.02", 1), "another result"), ("other program", re.sub("program=..", "program=zz", good, count=1), "another program")]
ok = True
with tempfile.TemporaryDirectory(dir=HERE, prefix="damaged_") as tmp:
    f = os.path.join(tmp, "x.ledger")
    for name, text, want in CASES:
        open(f, "w", newline="\n").write(text); p = subprocess.run([sys.executable, os.path.join(HERE, "check_ledger.py"), f, "replay=100000"], capture_output=True, text=True, creationflags=0x40)
        fine = want in p.stdout and (p.returncode == 0) == (name == "unchanged"); ok &= fine; print("ok     " if fine else "WRONG  ", name + ":", p.stdout.strip().splitlines()[-1][:150], flush=True)
    # a run that was killed in the middle of a line goes on and ends with the same ledger, line by line; a ledger with a hole in the middle is refused
    def run(): return subprocess.run([BASH, "run.sh", "Cci", "run", "5", "threads=1", "depth=3", "file=" + os.path.relpath(f, HERE).replace("\\", "/")], cwd=HERE, env=dict(os.environ, NOBUILD="1"), capture_output=True, text=True, creationflags=0x40)
    open(f, "w", newline="\n").write(good[:len(good) // 2]); p = run(); fine = p.returncode == 0 and sorted(open(f).read().splitlines()) == sorted(lines); ok &= fine; print("ok     " if fine else "WRONG  ", "interrupted run goes on:", p.stdout.strip().splitlines()[-1][:150])
    open(f, "w", newline="\n").write(put(e, [lines[e][:-4]])); p = run(); fine = p.returncode != 0 and "damaged" in p.stdout; ok &= fine; print("ok     " if fine else "WRONG  ", "damaged ledger refused by the program")
print("PASS" if ok else "FAIL"); sys.exit(not ok)
