"""Makes Cci.java (the reference of the GPU program) from the frozen ../independent/Cci.java.  Every change is listed here; the text on the left must occur exactly once.
Lemmas, margins, first stage, node formulas, the sum S, cuts and the end of the search are untouched.  See NOTES.md, "The new tree"."""
import hashlib, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
b = open("../independent/Cci.java", "rb").read(); assert hashlib.sha256(b).hexdigest() == "e9b42a5f391e82b08d51cb19224b996f8894f9f46a8a438b94ff3789b73fb541"
s = b.decode("utf-8").replace("\r\n", "\n")
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)

rep("    static int STRIPS, MAXIT", "    static int WIDTH = 8;                     // Tree2: boxes side by side, 1 to 8, no influence on the result\n    static int STRIPS, MAXIT")
rep("static float STOP,", "static int CAND; static float DAMP, SCO2, POW2, FLAT2, STOP,")
rep(' + " small=" + SMALL', ' + " damp=" + DAMP + " cand=" + CAND + " sco2=" + SCO2 + " pow2=" + POW2 + " flat2=" + FLAT2 + " small=" + SMALL')
rep("        STRIPS = (int) o(\"strips\", 5);", "        DAMP = (float) o(\"damp\", 2.5); CAND = (int) o(\"cand\", 16);      // Tree2: longest Newton step (in its own norm); most sides that are compared before a box is halved\n        SCO2 = (float) o(\"sco2\", 0.2); POW2 = (float) o(\"pow2\", 0.15); FLAT2 = (float) o(\"flat2\", 0.25);      // sco, pow, flat of Tree2; the list of pieces is made with the others\n        WIDTH = (int) o(\"width\", 8);\n        STRIPS = (int) o(\"strips\", 5);")
# --- Kern: "alone" = the 8 boxes side by side do not influence each other
rep("    static final class Kern {\n", "    static class Kern {\n        boolean alone;                                              // true: no box depends on the other 7 (Tree2); false: as in the frozen program (used for the list of pieces)\n")
rep("        final float[] nd = v(P * W4), bp", "        float[] nd = v(P * W4); final float[] acc = v(17), bp")
rep("                if (cut.or(cu2).anyTrue()) {\n                    st(mx(xli, xlj.add(x0).sub(PAD1)), lo, i); st(mn(xhi, xhj.add(x1).add(PAD1)), hi, i); st(mx(xlj, xli.sub(x1).sub(PAD1)), lo, j); st(mn(xhj, xhi.sub(x0).add(PAD1)), hi, j);\n                    st(mx(yli, ylj.add(y0).sub(PAD1)), lo, i + 1); st(mn(yhi, yhj.add(y1).add(PAD1)), hi, i + 1); st(mx(ylj, yli.sub(y1).sub(PAD1)), lo, j + 1); st(mn(yhj, yhi.sub(y0).add(PAD1)), hi, j + 1);\n",
    "                VectorMask<Float> wr = cut.or(cu2);\n                if (wr.anyTrue()) {\n                    if (!alone) wr = S.maskAll(true);\n"
    "                    st(xli.blend(mx(xli, xlj.add(x0).sub(PAD1)), wr), lo, i); st(xhi.blend(mn(xhi, xhj.add(x1).add(PAD1)), wr), hi, i); st(xlj.blend(mx(xlj, xli.sub(x1).sub(PAD1)), wr), lo, j); st(xhj.blend(mn(xhj, xhi.sub(x0).add(PAD1)), wr), hi, j);\n"
    "                    st(yli.blend(mx(yli, ylj.add(y0).sub(PAD1)), wr), lo, i + 1); st(yhi.blend(mn(yhi, yhj.add(y1).add(PAD1)), wr), hi, i + 1); st(ylj.blend(mx(ylj, yli.sub(y1).sub(PAD1)), wr), lo, j + 1); st(yhj.blend(mn(yhj, yhi.sub(y0).add(PAD1)), wr), hi, j + 1);\n")
rep("                arc[p] = !n2.compare(GT, m.mul(1.001f)).allTrue();\n                if (arc[p]) near(p); else { FloatVector lim = n2.mul(n2).mul(n2).mul(KAPPA), w4 = w2.mul(w2); far(p, w4.compare(LT, lim).allTrue() ? 1 : w4.compare(LT, lim.mul(16f)).allTrue() ? 2 : 4); }\n",
    "                VectorMask<Float> isFar = n2.compare(GT, m.mul(1.001f)); FloatVector lim = n2.mul(n2).mul(n2).mul(KAPPA), w4 = w2.mul(w2);\n                arc[p] = !isFar.allTrue();\n"
    "                if (alone) { st(ld(rho, p), acc, 0); kinds(p, isFar.toLong(), w4.compare(LT, lim).toLong(), w4.compare(LT, lim.mul(16f)).toLong()); }\n"
    "                else if (arc[p]) near(p); else far(p, w4.compare(LT, lim).allTrue() ? 1 : w4.compare(LT, lim.mul(16f)).allTrue() ? 2 : 4);\n")
rep("        /** rectangle outside the circle: 4 corners and 2k inner nodes per edge */\n",
    "        /** alone: every box gets the nodes that it needs itself. kind 0, 1, 2 = far with 1, 2, 4 pieces per edge, 3 = near; each kind has its own node array; mask[4p+k] = boxes of kind k */\n"
    "        float[][] nds; int[] mask;\n"
    "        void kinds(int p, long far, long one, long two) {\n"
    "            if (nds == null) { nds = new float[4][]; for (int k = 0; k < 4; k++) nds[k] = v(P * W4); mask = new int[4 * P]; }\n"
    "            mask[4 * p] = (int) (far & one); mask[4 * p + 1] = (int) (far & ~one & two); mask[4 * p + 2] = (int) (far & ~one & ~two); mask[4 * p + 3] = (int) (~far & 255);\n"
    "            for (int k = 0; k < 4; k++) if (mask[4 * p + k] != 0) { nd = nds[k]; st(ld(acc, 0), rho, p); if (k == 3) near(p); else far(p, 1 << k); st(ld(acc, 1).blend(ld(rho, p), VectorMask.fromLong(S, mask[4 * p + k])), acc, 1); }\n"
    "            st(ld(acc, 1), rho, p);\n"
    "        }\n"
    "        /** rectangle outside the circle: 4 corners and 2k inner nodes per edge */\n")
rep("boolean gap = cross.anyTrue();", "boolean gap = alone || cross.anyTrue();")

# --- evaluate: everything that runs over the nodes of a pair goes to sums(); its results come back in acc
a = s.index("                FloatVector top = k(-BIG);\n"); e = s.index("                FloatVector iw = one.div(w);"); part = s[a:e]
i = part.index("                FloatVector rh = ld(rho, p), ra"); j = part.index("                FloatVector w = zero, dx = zero"); mid = part[i:j]
k = part.index("                pr = pr.mul(w.mul(1f / cn));\n"); nodes = part[:i] + part[j:k]; tail = part[k:]
s = s[:a] + ("                if (!alone) sums(p, nd, cn, arc[p], 255); else for (int k = 0; k < 4; k++) if (mask[4 * p + k] != 0) sums(p, nds[k], k == 3 ? 48 : 4 + (8 << k), k == 3, mask[4 * p + k]);\n"
    "                FloatVector al = sq(ax.fma(ax, ay.mul(ay))).mul(1 + 0x1p-20f), ab = bx.abs().add(by.abs()), top = ld(acc, 0);\n" + mid +
    "                FloatVector w = ld(acc, 1), dx = ld(acc, 2), dy = ld(acc, 3), fx = ld(acc, 4), fy = ld(acc, 5), xx = ld(acc, 6), xy = ld(acc, 7), yy = ld(acc, 8), ux = ld(acc, 9), uy = ld(acc, 10), vx = ld(acc, 11), vy = ld(acc, 12), uu = ld(acc, 13), uv = ld(acc, 14), vv = ld(acc, 15);\n"
    "                pr = pr.mul(ld(acc, 16));\n" + tail[len("                pr = pr.mul(w.mul(1f / cn));\n"):]) + s[e:]
nodes = nodes.replace("int a = o + 4 * cn++;", "int a = o + 4 * cn++;")
old = "                int ns = 0; for (int q = 0; q < cn; q++) { sel[ns] = q; ns += top.sub(ld(ph, q)).compare(LT, cutoff).anyTrue() ? 1 : 0; }      // nodes with a weight above e^-20\n"
assert nodes.count(old) == 1 and nodes.count("FloatVector e = ex(top.sub(ld(ph, q)))") == 1
nodes = nodes.replace(old, old.replace("sel[ns] = q; ns += top", "sel[ns] = q; ns += alone || top")).replace("FloatVector e = ex(top.sub(ld(ph, q)))", "FloatVector e = top.sub(ld(ph, q)); if (alone) e = mn(e, k(64f)); e = ex(e); FloatVector dummy = e")
nodes = nodes.replace("; FloatVector dummy = e, X", "; FloatVector X")
rep("        // -------------------------------------------------------------- the test (Lemma 12): value S",
    "        /** all sums over the nodes of pair p, for the boxes in the mask \"who\": acc = top, w, dx, dy, fx, fy, xx, xy, yy, ux, uy, vx, vy, uu, uv, vv, w / number of nodes */\n"
    "        void sums(int p, float[] nd, int cn, boolean arcs, int who) {\n"
    "            final float[] ph = this.ph, rec = this.rec, ref = this.ref, acc = this.acc; final int[] sel = this.sel; final FloatVector zero = k(0f), cutoff = k(20f); final int i = 2 * I[p], j = 2 * J[p], o = p * W4;\n"
    "            final FloatVector ax = ld(lam, i).sub(ld(lam, j)), ay = ld(lam, i + 1).sub(ld(lam, j + 1)), bx = ld(bet, 2 * p), by = ld(bet, 2 * p + 1), nx = bx.neg(), ny = by.neg();\n"
    + nodes.replace("if (arc[p]) {", "if (arcs) {").replace("\n    ", "\n").replace("                FloatVector top = k(-BIG);", "            FloatVector top = k(-BIG);", 1) +
    "            VectorMask<Float> m = VectorMask.fromLong(S, who);\n"
    "            st(ld(acc, 0).blend(top, m), acc, 0); st(ld(acc, 1).blend(w, m), acc, 1); st(ld(acc, 2).blend(dx, m), acc, 2); st(ld(acc, 3).blend(dy, m), acc, 3); st(ld(acc, 4).blend(fx, m), acc, 4); st(ld(acc, 5).blend(fy, m), acc, 5); st(ld(acc, 6).blend(xx, m), acc, 6); st(ld(acc, 7).blend(xy, m), acc, 7); st(ld(acc, 8).blend(yy, m), acc, 8); st(ld(acc, 9).blend(ux, m), acc, 9); st(ld(acc, 10).blend(uy, m), acc, 10); st(ld(acc, 11).blend(vx, m), acc, 11); st(ld(acc, 12).blend(vy, m), acc, 12); st(ld(acc, 13).blend(uu, m), acc, 13); st(ld(acc, 14).blend(uv, m), acc, 14); st(ld(acc, 15).blend(vv, m), acc, 15); st(ld(acc, 16).blend(w.mul(1f / cn), m), acc, 16);\n"
    "        }\n\n"
    "        // -------------------------------------------------------------- the test (Lemma 12): value S")
s = s.replace("cn = cnt[p];\n                FloatVector ax", "cn = alone ? 0 : cnt[p];\n                FloatVector ax", 1)

# --- alone: sums of evaluate() in the order of the GPU: the three rounding terms of a pair are added first; the logarithm of the product of the weights as a sum of logarithms; ex() is only asked up to 64
rep("mag = mag.add(top.abs()).add(ra).add(ab.mul(4f));", "if (alone) mag = mag.add(top.abs().add(ra).add(ab.mul(4f))); else mag = mag.add(top.abs()).add(ra).add(ab.mul(4f));")
# numbers that only serve the search direction and the branching are rounded to 16 bits (sign, exponent, 7 bits), as the GPU stores them
i = s.index("                FloatVector a0 = fx.sub(b00"); j = s.index("\n", i) + 1; line = s[i:j]; s = s[:i] + s[j:]
rep("                FloatVector s0 = a.mul(dx)", "                FloatVector sgv = mx(zero, ax.mul(ax).mul(e00).add(ax.mul(ay).mul(e01).mul(2f)).add(ay.mul(ay).mul(e11))), wxv = xx.div(xx.add(yy));\n"
    "                if (alone) { b00 = r16(b00); b01 = r16(b01); b10 = r16(b10); b11 = r16(b11); a = r16(a); b = r16(b); d = r16(d); dx = r16(dx); dy = r16(dy); fx = r16(fx); fy = r16(fy); e00 = r16(e00); e01 = r16(e01); e11 = r16(e11); sgv = r16(sgv); wxv = r16(wxv); }\n" + line +
    "                FloatVector s0 = a.mul(dx)")
rep("st(mx(zero, ax.mul(ax).mul(e00).add(ax.mul(ay).mul(e01).mul(2f)).add(ay.mul(ay).mul(e11))), sg, p); st(xx.div(xx.add(yy)), wx, p);", "st(sgv, sg, p); st(wxv, wx, p);")
rep("a2 = al.fma(al, a2);", "if (alone) a2 = a2.add(r16(al.mul(al))); else a2 = al.fma(al, a2);")
rep("        /** all sums over the nodes", "        @ForceInline static FloatVector r16(FloatVector x) { return x.reinterpretAsInts().add(0x8000).and(0xffff0000).reinterpretAsFloats(); }\n        /** all sums over the nodes")
rep("                pr = pr.mul(ld(acc, 16));\n", "                st(ld(acc, 16), pw, p); pr = pr.mul(ld(acc, 16));\n")
rep("e = ex(aa.mul(2f)), i1", "e = ex(mn(aa.mul(2f), k(alone ? 64f : BIG))), i1")
rep("pr = pr.mul(e.add(1f).mul(0.5f));", "st(e.add(1f).mul(0.5f), pw, P + w); pr = pr.mul(e.add(1f).mul(0.5f));")
rep("            pr.intoArray(ln3, 0);", "            if (alone) for (int l = 0; l < L; l++) { float t = 0; for (int p = 0; p < P + N; p++) t += Tree2.lg(pw[p * L + l]); lns[l] = t; }\n            pr.intoArray(ln3, 0);")
rep("final float[] acc = v(17), bp", "final float[] acc = v(17), pw = v(P + N), lns = new float[L], bp")

# --- factor, update, score: only multipliers and the branching come out of them, so their arithmetic is free
rep("            final float[] A = this.A, id = this.id; final int C = Cci.C, N = Cci.N, R = C + 1;\n", "            if (alone) { ldl(); return; }\n            final float[] A = this.A, id = this.id; final int C = Cci.C, N = Cci.N, R = C + 1;\n")
rep("        /** column q of 8 rows from offset a */\n",
    "        /** alone: A = W D U^T, all products fused; W (= entries after the division by the pivot) below the diagonal, U (before it) above.  Back substitution in blocks of 4;\n"
    "         *  row C - 8s - r belongs to thread r of the GPU, and every thread has its own partial sums z */\n"
    "        final float[] zz = v(8 * C), ur = v(C);\n"
    "        void ldl() {\n"
    "            final float[] z = zz, u = ur, A = this.A, x = this.x; final int C = Cci.C, N = Cci.N;\n"
    "            for (int q = 0; q < C; q++) {\n"
    "                for (int t = 0; t < q; t++) { FloatVector w = ld(A, t * C + q); st(q >= N && t < N ? w : w.neg(), u, t); }\n"
    "                FloatVector d = ld(A, q * C + q); for (int t = 0; t < q; t++) d = ld(u, t).fma(ld(A, q * C + t), d); d = k(1f).div(d);\n"
    "                for (int i = q + 1; i <= C; i++) { int a = i * C; FloatVector s = ld(A, a + q); for (int t = 0; t < q; t++) s = ld(u, t).fma(ld(A, a + t), s); st(s.mul(d), A, a + q); if (i < C) st(s, A, q * C + i); }\n"
    "            }\n"
    "            Arrays.fill(z, 0); System.arraycopy(A, C * C * L, z, 0, C * L);\n"
    "            for (int q = C - 4; q >= 0; q -= 4) {\n"
    "                for (int e = 3; e >= 0; e--) { FloatVector s = k(0f); for (int j = 0; j < 8; j++) s = s.add(ld(z, j * C + q + e)); for (int f = 3; f > e; f--) s = ld(x, q + f).neg().fma(ld(A, (q + f) * C + q + e), s); st(s, x, q + e); }\n"
    "                for (int e = 0; e < 4; e++) { int r = (C - q - e) % 8 * C, a = (q + e) * C; FloatVector m = ld(x, q + e).neg(); for (int w = 0; w < q; w++) st(m.fma(ld(A, a + w), ld(z, r + w)), z, r + w); }\n"
    "            }\n"
    "        }\n"
    "        /** column q of 8 rows from offset a */\n")
rep("            t = t.blend(k(1f), nw); sG.mul(t).blend(gn, nw).intoArray(slope, 0);", "            FloatVector dt = alone ? mn(k(DAMP).mul(k(1f).div(sq(mx(gn, k(1e-20f))))), k(1f)) : k(1f); t = t.blend(dt, nw); sG.mul(t).blend(gn.mul(dt), nw).intoArray(slope, 0);")
rep("FloatVector s = sq(av.fma(ld(tr, p), ld(sg, p))), t", "FloatVector s = av.fma(ld(tr, p), ld(sg, p)); if (alone) s = mx(s, k(1e-30f)); s = sq(s); FloatVector t")

# --- the tree below one box
rep("        final Kern K = new Kern(); final Fin fin", "        final Kern K = new Kern(), Q = new Kern(); final Fin fin")
rep("        final Kern Q = new Kern(); final float[] vol", "        final float[] vol")
rep("        double part(int q) { return Q.alive[q] == 0 ? 0 : StrictMath.pow(vol[q], VOL); }\n    }\n", "        double part(int q) { return Q.alive[q] == 0 ? 0 : StrictMath.pow(vol[q], VOL); }\n    }\n" + open("tree2.java").read())

# --- pieces: made by the frozen rules (same list, same CRC); searched by Tree2
rep("for (String s : opt.get(\"ids\").split(\",\")) System.out.println(work(w, Integer.parseInt(s))); break;", "for (String s : opt.get(\"ids\").split(\",\")) System.out.println(work(w, Integer.parseInt(s))); break;\n            case \"dump\": dump(depth, opt.get(\"file\")); break;\n            case \"serve\": serve(depth, opt.get(\"file\"), threads); break;")
rep("        above = w.boxes;\n", "        above = w.boxes; SCO = SCO2; POW = POW2; FLAT = FLAT2;      // from here on for Tree2\n")
rep("makePieces(depth); Tree w = new Tree(); for", "makePieces(depth); Tree w = new Tree2(); for")
rep("Tree w = T[t] = new Tree();", "Tree w = T[t] = new Tree2();")
rep('System.out.println(work(w, Integer.parseInt(s))); break;', 'System.out.println(work(w, Integer.parseInt(s)) + (o("chk", 0) == 1 ? " " + ((Tree2) w).chk : "")); break;')
rep('new String[]{"Cci", "Cci$Kern", "Cci$Tree", "Cci$Fin", "Cci$Piece"}', 'new String[]{"Cci", "Cci$Kern", "Cci$Tree", "Cci$Tree2", "Cci$Fin", "Cci$Piece"}')
rep("        w.run(p.lo, p.hi, sameStrip(s), firstOfLast(s));\n        StringBuilder q", "        w.run(p.lo, p.hi, sameStrip(s), firstOfLast(s)); return line(w, id, p, b, a, t, h);\n    }\n    static String line(Tree w, int id, Piece p, long b, long a, long t, long h) {\n        StringBuilder q")
rep("    // ------------------------------------------------------------------ commands\n", open("serve.java").read() + "\n    // ------------------------------------------------------------------ commands\n")
open("Cci.java", "w", encoding="utf-8", newline="\n").write(s)
