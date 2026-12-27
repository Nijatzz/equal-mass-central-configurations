"""Skeptic: planted defects in copies of core.inc; each must be found by PairAttack. mutants.py seconds"""
import re, subprocess, sys
from pathlib import Path
H = Path(__file__).resolve().parent; R = H.parents[2]; K = R / 'src' / 'gpu2'; core0 = (K / 'core.inc').read_text(); shell = (K / 'shell.java').read_text()
M = {'curvature constant 1% too small': ('k3 = 0.375f*H', 'k3 = 0.37125f*H'),
     'curvature: smaller end for v': ('(1.0f+mx(pu, u))', '(1.0f+mn(pu, u))'),
     'curvature: farther end for 1/r^4': (': mx(ps, s), e = fmaf', ': mn(ps, s), e = fmaf'),
     'zero crossing not seen': ('t = px*x <= 0.0f ? s0 : mx(ps, s)', 't = mx(ps, s)'),
     'crossing 3e-5 too far out': ('k*rs(k)*(1.0f-2.0f*E)', 'k*rs(k)*(1.0f+4.0f*E)'),
     'second interval forgotten': ('two = l*r;', 'two = 0; if (l*r != 0) r = 0;'),
     'piece before the second interval counted wrong': ('i != GE/2+1 || two == 0', 'i != GE/2+2 || two == 0'),
     'no circle': ('float hc = circle(x0, x1, y0, y1, al, be, B, C, m)', 'float hc = -1e30f'),
     'circle: only the rectangle corner nearest 0': ('mx(a*x0, a*x1)+mx(b*y0, b*y1)', 'mn(a*x0, a*x1)+mn(b*y0, b*y1)'),
     'circle skipped too early': ('*(1.0f-E) >= m) return -1e30f', '*(1.0f+4.0f*E) >= m) return -1e30f'),
     'no rounding allowance on edges': ('return h+(H*mx(top, ff*2.0f > m ? s0 : 0.0f)+ab(B)*mx(ab(a), ab(b)))*E;', 'return h;'),
     'no rounding allowance on the circle': ('return mn(u, v)+(e+u)*E;', 'return mn(u, v);'),
     'no allowance for the constant': ('-c+ab(c)*E, hc)', '-c, hc)'),
     'sign of the constant': ('c = (k < 2 ? C : B)*fix', 'c = -(k < 2 ? C : B)*fix')}
for i, (name, (a, b)) in enumerate(M.items()):
    assert core0.count(a) == 1, name
    d = H / 'mut' / str(i); d.mkdir(parents=True, exist_ok=True)
    core = core0.replace(a, b).replace('FN ', 'static ').replace('IARR ', 'int[] ').replace('ARR ', 'float[] ').replace('UNROLL ', '')
    (d / 'FC.java').write_text(shell.replace('//CORE', core)); subprocess.run(['javac', '-d', str(d), str(R / 'verify' / 'CC.java'), str(d / 'FC.java'), str(H / 'Sup.java'), str(H / 'PairAttack.java')], check=True)
    out = subprocess.run(['java', '-XX:+UseSerialGC', '-XX:ActiveProcessorCount=2', '-Dn=10', '-cp', str(d), 'PairAttack', sys.argv[1], '1', '5'], capture_output=True, text=True).stdout
    w = min(float(x) for l in out.splitlines() if '|' in l for x in l.split('|')[0][18:].split() if re.fullmatch(r'-?[\d.]+', x) and float(x) < 1e98) if '|' in out else None
    print(f"{name:50s} {re.search(r'cases=(\d+)', out)[1]:>9s} cases, violations {re.search(r'VIOLATIONS=(\d+)', out)[1]:>8s}, worst margin {w}", flush=True)
