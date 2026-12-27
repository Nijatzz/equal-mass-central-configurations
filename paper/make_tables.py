"""Writes shapes.tex (Figure 1) and table.tex (Table 2) from out/gpu/list_n9.json.
Rotations and mirror axes: the comparison of verify/check.py in 50 digits. Index: floating point. All of it must agree with the check of the second program."""
import json, math, re, sys
from decimal import Decimal
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent; sys.dont_write_bytecode = True; sys.path.insert(0, str(ROOT / "verify")); import check
shapes = json.loads((ROOT / "out/gpu/list_n9.json").read_text()); n = 9
other = [re.search(r"sum 1/r = (\S+)  R = (\S+)  index (\d+)  rotations (\d+)  (.*)", s).groups()
         for s in (ROOT / "out/independent/ledgers/n9.check").read_text().splitlines() if "sum 1/r" in s]
assert len(shapes) == len(other) == 42


def facts(points):
    p = [tuple(map(Decimal, q)) for q in points]; z = np.array(p, float); d = z[:, None] - z[None]; r = np.sqrt((d ** 2).sum(2)); np.fill_diagonal(r, np.inf)
    H = np.eye(2 * n)                                       # second derivative of |x|^2/2 + sum 1/r
    for i in range(n):
        for j in range(n):
            if i != j:
                B = 3 * np.outer(d[i, j], d[i, j]) / r[i, j] ** 5 - np.eye(2) / r[i, j] ** 3
                H[2*i:2*i+2, 2*i:2*i+2] += B; H[2*i:2*i+2, 2*j:2*j+2] -= B
    w = np.linalg.eigvalsh(H); assert (abs(w) < 1e-9).sum() == 1 and np.sort(abs(w))[1] > 1e-3   # only the rotation is degenerate
    turns, mirrors = ([check.matches(p, v, check.SAME) for v in check.views(p, check.SAME, (f,))] for f in (False, True))  # one entry per furthest body
    R = np.hypot(*z.T); far = [i for i in range(n) if R[i] > R.max() - 1e-9]; assert len(far) == len(turns) and far[0] == 0
    return (1 / r).sum() / 2, R.max(), int((w < -1e-9).sum()), sum(turns), [math.atan2(z[i][1], z[i][0]) / 2 for i, m in zip(far, mirrors) if m]  # the reflection that takes body 0 to body i


fig, rows, signed = [], [], 0
for k, (c, o) in enumerate(zip(shapes, other)):
    z = np.array(c["points"], float); U, R, index, rot, axes = facts(c["points"])
    assert abs(U - float(o[0])) < 1e-9 and abs(R - float(o[1])) < 1e-9 and (index, rot) == (int(o[2]), int(o[3])) and bool(axes) == c["mirror_axis"] == (o[4] == "mirror axis") and len(axes) in (0, rot)
    signed += (-1) ** index * math.factorial(n) // rot * (1 if axes else 2)
    rows.append(f"{k+1} & {o[0]} & {o[1]} & {index} & ${'D_{%d}' % rot if axes else 'C_1'}$")
    t = math.pi / 2 - min(axes, key=lambda a: abs(math.cos(a))) if axes else 0.0                 # one axis upright
    if k == 41: t = -math.atan2(z[0][1], z[0][0])                                                 # the line lies flat
    s = 0.40; h = s * R + 0.13; w = s * z @ np.array([[math.cos(t), math.sin(t)], [-math.sin(t), math.cos(t)]]); X, Y = 2.6 * (k % 6), -2.75 * (k // 6)
    fig += [f"\\draw[axis] ({X-h*math.cos(a+t):.3f},{Y-h*math.sin(a+t):.3f})--({X+h*math.cos(a+t):.3f},{Y+h*math.sin(a+t):.3f});" for a in axes]
    fig += [f"\\filldraw[{'body' if axes else 'open'}] ({X+x:.3f},{Y+y:.3f}) circle (0.055);" for x, y in w] + [f"\\node at ({X:.2f},{Y-1.4:.2f}) {{\\scriptsize {k+1}}};"]
assert signed == -math.factorial(7), signed
(HERE / "shapes.tex").write_text("\\begin{tikzpicture}[axis/.style={gray!55,densely dashed,line width=0.3pt},body/.style={fill=black,draw=black,line width=0.4pt},open/.style={fill=white,draw=black,line width=0.6pt}]\n" + "\n".join(fig) + "\n\\end{tikzpicture}\n")
head = " & \\multicolumn1c{$U$} & \\multicolumn1c{$R$} & index & sym."
(HERE / "table.tex").write_text("\\begin{tabular}{rllcl@{\\qquad}rllcl}\n\\toprule\n" + head + " &" + head + "\\\\\n\\midrule\n"
    + "".join(f"{a} & {b} \\\\\n" for a, b in zip(rows[:21], rows[21:])) + "\\bottomrule\n\\end{tabular}\n")
print("42 shapes agree with the second program, signed count", signed)
