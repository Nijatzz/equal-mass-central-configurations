"""Skeptic: run.py            -> arbitrary multipliers on the unchanged node(), n = 6, 10
           run.py mutants    -> planted defects in node()/stage A/halves; which attack finds them (n = 6)"""
import re, subprocess, sys
from pathlib import Path
G = Path(__file__).resolve().parent; H = G.parent; R = H.parents[2]; K = R / 'src' / 'gpu2'
core0 = (K / 'core.inc').read_text(); shell0 = (K / 'shell.java').read_text()


def one(s, a, b): assert s.count(a) == 1, (s.count(a), a); return s.replace(a, b)


def build(d, core, shell):
    d.mkdir(parents=True, exist_ok=True); j = shell.replace('//CORE', core.replace('FN ', 'static ').replace('IARR ', 'int[] ').replace('ARR ', 'float[] ').replace('UNROLL ', ''))
    x = re.sub(r'\bFC\b', 'FCX', j); x = one(x, 'slopes(z, i, j);\n', 'slopes(z, i, j); if (hook != null) hook.accept(this);\n'); x = one(x, 'slack = val-T-G; if', 'slack = val-T-G; mrx = mr; if')
    x = one(x, '!(half(val, T+sum(e0), G, g[c], z[O_RAD+c], (h == 0 ? z[O_LO+c] : mid)-z[O_CEN+c], (h == 0 ? mid : z[O_HI+c])-z[O_CEN+c]) > 2.0f*mr)', '!((hx[h] = half(val, T+sum(e0), G, g[c], z[O_RAD+c], (h == 0 ? z[O_LO+c] : mid)-z[O_CEN+c], (h == 0 ? mid : z[O_HI+c])-z[O_CEN+c])) > 2.0f*mr)')
    x = one(x, 'public final class FCX {', 'public final class FCX { java.util.function.Consumer<FCX> hook; float mrx; float[] hx = new float[2];'); (d / 'FC.java').write_text(j); (d / 'FCX.java').write_text(x)
    subprocess.run(['javac', '-d', str(d), str(R / 'verify' / 'CC.java'), str(d / 'FC.java'), str(d / 'FCX.java'), str(H / 'Sup.java'), str(H / 'BoxAttack.java'), str(G / 'HookAttack.java')], check=True)


def java(d, n, *a, lat=False): return subprocess.run(['java', '-XX:+UseSerialGC', '-XX:ActiveProcessorCount=2', f'-Dn={n}', *(['-Dlat=-1'] if lat else []), '-cp', str(d), *map(str, a)], capture_output=True, text=True).stdout


if len(sys.argv) < 2:
    build(G / 'cls', core0, shell0)
    for n in (6, 10): print(java(G / 'cls', n, 'HookAttack', H / f'sols_n{n}.txt', 15, 2, 3, lat=True).strip(), flush=True)
else:
    pr = 'if (i > l) x -= z[o+q]; else x += z[o+q]; } g[r] = x; a[r]'
    M = [('gradient of Lemma 12 with the wrong sign', 's', pr, 'if (i > l) x += z[o+q]; else x -= z[o+q]; } g[r] = x; a[r]'),
         ('beta.pi left out', 's', 'return h+shift(z, i, j);', 'return h;'),
         ('Lemma 13: max instead of min', 'c', '-mn(g*a, g*b))', '-mx(g*a, g*b))'),
         ('half rectangle: partner ends exchanged', 'c', 'x0 = i > j ? a-u : l-b, x1 = i > j ? b-l : u-a', 'x0 = i > j ? a-l : u-b, x1 = i > j ? b-u : l-a'),
         ('halves exchanged', 's', 'alive |= 1<<h;', 'alive |= 1<<(1-h);'),
         ('m 2% too large', 'c', 'z[o+7] = m;', 'z[o+7] = m*1.02f;'),
         ('radii 0.1% too small', 'c', 'mx(b-m, m-a)*(1.0f+E)+1e-30f', 'mx(b-m, m-a)*0.999f+1e-30f'),
         ('tidal bound: 1/4 instead of 1/2', 'c', 'float k = 0.5f, x0', 'float k = 0.25f, x0'),
         ('reflection rule with the lower end', 'c', 'if (z[O_LO+2*a0_+1] < -z[O_HI+2*N-1]) z[O_LO+2*a0_+1] = -z[O_HI+2*N-1];', 'if (z[O_LO+2*a0_+1] < -z[O_LO+2*N-1]) z[O_LO+2*a0_+1] = -z[O_LO+2*N-1];'),
         ('strip mask one place off', 'c', 'return ((m>>j)&b) == b ? 1 : 0;', 'return ((m>>(j-1))&b) == b && j > 0 ? 1 : 0;')]
    for i, (name, w, a, b) in enumerate(M):
        d = G / 'mut' / str(i); build(d, one(core0, a, b) if w == 'c' else core0, one(shell0, a, b) if w == 's' else shell0); s = H / 'sols_n6.txt'
        x = java(d, 6, 'BoxAttack', 'attack', s, 3, 1, 1); y = java(d, 6, 'HookAttack', s, 3, 1, 1, lat=True); z = java(d, 6, 'BoxAttack', 'descend', s)
        print(f"{name:42s} awkward boxes: {re.search(r'FAILURES=(\d+)', x)[1]:>6s}   arbitrary multipliers: {re.search(r'VIOLATIONS=(\d+)', y)[1]:>6s}   descent: {re.search(r'FAILURES=(\d+)', z)[1]:>4s}", flush=True)
