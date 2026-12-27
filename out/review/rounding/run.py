"""Rounding errors of verify/core.inc (single precision) measured against the same formulas in double precision, in units of 2^-24 (Appendix A of the paper).
python run.py [number of random inputs] [seconds for boxes of the real search]"""
import shutil, subprocess, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode = True; HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]; sys.path.insert(0, str(ROOT / "verify")); import check
with tempfile.TemporaryDirectory() as t:
    check.fast_kernel(9, t, ROOT / "verify"); shutil.copy(HERE / "R.java", t); subprocess.run(["javac", "-cp", t, "-d", t, str(Path(t, "R.java"))], check=True)
    out = subprocess.run(["java", "-Dn=9", "-Djava.util.concurrent.ForkJoinPool.common.parallelism=3", "-cp", t, "R", *(sys.argv[1:] or ["48000000", "120"])], capture_output=True, text=True, check=True).stdout
print(out, end=""); (HERE / "result.txt").write_text(out)
