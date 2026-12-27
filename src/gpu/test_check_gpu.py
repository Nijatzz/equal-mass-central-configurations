"""Does check_gpu.py notice a fault that both GPU runs share? Uses two small runs of the second kernel for n = 6 (out/gpu/test_n6). About 40 seconds.
The intact runs must pass. With one cell reported two boxes short in both runs, everything agrees except the recomputation on the CPU, so it must fail there."""
import os, shutil, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent; DATA = HERE.parent.parent / "out" / "gpu" / "test_n6"
rows = lambda f: [list(map(int, s.split())) for s in open(f)]


def start(folder):
    return subprocess.Popen([sys.executable, str(HERE / "check_gpu.py"), "6", "2000", f"{folder}/a6", f"{folder}/b6", "100", "0"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env={**os.environ, "KERNEL": str(HERE.parent / "gpu2"), "THREADS": "3"})


with tempfile.TemporaryDirectory() as t:
    good, bad = Path(t, "good"), Path(t, "bad"); shutil.copytree(DATA, good); shutil.copytree(DATA, bad)
    A, B, k = rows(DATA / "a6.counts"), rows(DATA / "b6.counts"), 0
    for top, (c, *_) in zip(A, rows(DATA / "b6.cells.map")):
        part = [r for r in B[k:k + c] if r[2] == 0 and r[0] > 50]; k += c
        if part: break
    for r in (top, part[0]): r[0] -= 2; r[1] = (r[1] - 12345) % 2 ** 64
    for f, T in (("a6.counts", A), ("b6.counts", B)): (bad / f).write_text("".join(" ".join(map(str, r)) + "\n" for r in T))
    p, q = start(good), start(bad); x, y = p.communicate()[0], q.communicate()[0]
    assert p.returncode == 0 and "GPU SEARCH OK: 9 " in x, x
    assert q.returncode == 1 and "agrees in every one of them" in y and "FAIL: a cell does not repeat on the CPU" in y, y
print("ok: the intact runs pass, the shared fault is found")
