"""Does Round notice errors?  Each line takes one margin or bound away from a copy of Cci.java; Round must then find something wrong.   python planted.py [seconds per error]"""
import os, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); I = os.path.join(here, "..", "..", "independent"); src = open(os.path.join(I, "Cci.java"), encoding="utf-8").read(); sec = sys.argv[1] if len(sys.argv) > 1 else "25"
E = [("nothing", "", ""),
     ("no pad for the disc", "sq(mx(zero, qx)).add(PAD), ly = sq(mx(zero, qy)).add(PAD)", "sq(mx(zero, qx)).sub(PAD), ly = sq(mx(zero, qy)).sub(PAD)"),
     ("centre of mass without its margin", "a.sub(sl).add(0x1p-15f)", "a.sub(sl).sub(0x1p-15f)"),
     ("distance cut without its margin", ".sub(0x1p-19f);\n                VectorMask<Float> cut", ".add(0x1p-16f);\n                VectorMask<Float> cut"),
     ("force sums without their margin", "ld(FM, w).mul(PAD).add(PAD)", "ld(FM, w).mul(-PAD)"),
     ("peak of the force range missed", "sq(s0.mul(0.5f))", "sq(s0.mul(0.55f))"),
     ("circle on an edge too large", "sub(Y.mul(Y)).sub(0x1p-21f)", "sub(Y.mul(Y)).add(0x1p-20f)"),
     ("remainder 1% too small", "0.02606f", "0.0258f"),
     ("inner node slightly wrong", "one.sub(a.mul(s)).mul(Y)", "one.sub(a.mul(s)).mul(Y).mul(1.00005f)"),
     ("sums: margin for rounding missing", "sub(mag.mul(E)).sub(1e-6f)", "add(mag.mul(4 * E))"),
     ("half-width too small", "z.sub(a)).add(0x1p-21f)", "z.sub(a)).sub(0x1p-12f)"),
     ("|alpha| too small", "mul(1 + 0x1p-20f), ab", "mul(1 - 0x1p-8f), ab"),
     ("arc of the circle ignored", "in = in.or(gl.compare(LE, size.mul(0x1p-11f)));", "in = in.and(gl.compare(LE, size.mul(0x1p-11f)));")]
F = ["--add-modules", "jdk.incubator.vector"]
def one(e):
    name, a, b = e; d = tempfile.mkdtemp(prefix="cci_")
    try:
        assert not a or src.count(a) == 1, name + ": place found %d times" % src.count(a)
        open(os.path.join(d, "Cci.java"), "w", encoding="utf-8").write(src.replace(a, b) if a else src)
        c = subprocess.run(["javac", "-nowarn", "-d", d, *F, "--add-exports", "java.base/jdk.internal.vm.annotation=ALL-UNNAMED", os.path.join(d, "Cci.java"), os.path.join(I, "tests", "Attack.java"), os.path.join(here, "Round.java")], capture_output=True, text=True); assert c.returncode == 0, c.stderr
        r = subprocess.run([sys.executable, os.path.join(I, "low.py"), "java", *F, "-Xbootclasspath/a:" + d, "-XX:+UseSerialGC", "Round", "7", sec, "5"], capture_output=True, text=True)
        w = [l.strip() for l in r.stdout.splitlines() if "WRONG" in l]; ok = (r.returncode == 0) == (not a)
        return ok, "%-36s %-10s %s" % (name, "clean" if r.returncode == 0 else "noticed", w[0][:110] if w else "")
    finally: shutil.rmtree(d, ignore_errors=True)
with ThreadPoolExecutor(5) as ex: R = list(ex.map(one, E))
for ok, t in R: print("  " if ok else "! ", t)
print("all as expected" if all(ok for ok, _ in R) else "NOT as expected"); sys.exit(not all(ok for ok, _ in R))
