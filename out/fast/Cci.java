import jdk.incubator.vector.*;
import jdk.internal.vm.annotation.ForceInline;           // honoured because the program is started with -Xbootclasspath/a (run.sh)
import java.io.*;
import java.math.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.concurrent.atomic.*;
import static jdk.incubator.vector.VectorOperators.*;

/** All planar central configurations of n equal masses: x_i = sum_j f(x_i - x_j), f(d) = d/|d|^3.
 *  Independent search program, written only from problem.md and the proofs in notes/. Mathematics, rounding argument and usage: NOTES.md. */
public final class Cci {
    // ------------------------------------------------------------------ the problem
    static int n, N, P, C;                    // bodies, coordinates 2n, pairs, size 2N of the linear system
    static int[] I, J;                        // pair p = (I[p], J[p]), I > J
    static float Rlo, Rhi, M;                 // range of R, lower bound of all squared distances
    static double[] line;                     // comparison vector of Lemma 2(ii)

    // search settings: any values are correct, they only change the tree
    static int WIDTH = 8;                     // Tree2: boxes side by side, 1 to 8, no influence on the result
    static int STRIPS, MAXIT, LEFT, FIRST; static int CAND; static float DAMP, SCO2, POW2, FLAT2, STOP, STOPG, STOPR, KAPPA, REG, SMALL, CAP, CUT, REL, FLAT, POW, VOL, SCO;
    static final Map<String, String> opt = new TreeMap<>();
    static double o(String k, double d) { return opt.containsKey(k) ? Double.parseDouble(opt.get(k)) : d; }
    static void settings() {
        DAMP = (float) o("damp", 2.5); CAND = (int) o("cand", 16);      // Tree2: longest Newton step (in its own norm); most sides that are compared before a box is halved
        SCO2 = (float) o("sco2", 0.2); POW2 = (float) o("pow2", 0.15); FLAT2 = (float) o("flat2", 0.25);      // sco, pow, flat of Tree2; the list of pieces is made with the others
        WIDTH = (int) o("width", 8);
        STRIPS = (int) o("strips", 5);        // strips of x for the start boxes
        MAXIT = (int) o("maxit", 10);         // most Newton steps for one box
        STOP = (float) o("stop", 1);          // give up if a step raised Psi by less than this
        STOPG = (float) o("stopg", 0.3);      // give up if the next step promises less than this
        STOPR = (float) o("stopr", 0.2);        // give up if the next step promises less than this part of what is missing (-S)
        FIRST = (int) o("first", 0);          // at least this many Newton steps before a box is given up for lack of progress
        LEFT = (int) o("left", 3);            // if at most this many boxes of a batch are unfinished, they wait for another batch
        KAPPA = (float) o("kappa", 0.03);     // w^4 <= KAPPA r^6 for the pieces of an edge
        REG = (float) o("reg", 1e-5); CAP = (float) o("cap", 1e-6);      // regularisation of the Newton system
        FLAT = (float) o("flat", 0.5);        // weight of the part of the branching score that does not depend on the multipliers
        VOL = (float) o("vol", 0.4); SCO = (float) o("sco", 0.1); POW = (float) o("pow", 0.3);      // which side is halved, see choose()
        REL = (float) o("rel", 0.25);         // only sides of at least this part of the longest one are halved
        CUT = (float) o("cut", 0.49);         // where a side is divided; not at 0.5, because solutions with a mirror axis would lie exactly between boxes
        SMALL = (float) o("small", 0.03);     // boxes with all sides below this go to double precision
        if (!(SMALL <= 0.1f)) throw new IllegalArgumentException("the rounding argument of Fin is made for small <= 0.1");
    }

    static final int L = 8, NODES = 49, W4 = NODES * 4;       // lanes, most nodes per pair, floats per pair and lane
    static final VectorSpecies<Float> S = FloatVector.SPECIES_256;
    static final float PAD = 0x1p-18f, PAD1 = 0x1p-20f, E = 0x1p-17f, BIG = 1e30f;

    static void init(int nn) {
        n = nn; N = 2 * n; C = 2 * N; P = n * (n - 1) / 2; I = new int[P]; J = new int[P];
        if (n < 3 || n > 10) throw new IllegalArgumentException("the rounding argument is made for 3 <= n <= 10");
        for (int i = 1, p = 0; i < n; i++) for (int j = 0; j < i; j++) { I[p] = i; J[p++] = j; }
        line = straight(n);
        for (int i = 0; i < n; i++) line[i] *= 1 + 1e-6;
        for (int i = 0; i < n / 2; i++) line[n - 1 - i] = -line[i];
        if (n % 2 == 1) line[n / 2] = 0;
        // Lemma 2(ii) in exact arithmetic (doubles are exact BigDecimals; quotients rounded up)
        MathContext up = new MathContext(60, RoundingMode.CEILING);
        BigDecimal[] z = new BigDecimal[n]; for (int i = 0; i < n; i++) z[i] = new BigDecimal(line[i]);
        BigDecimal Z = BigDecimal.ZERO, half = null;
        for (int k = 1; k < n; k++) {
            Z = Z.add(z[k - 1]); if (k == n / 2) half = Z;
            BigDecimal b = BigDecimal.ZERO;
            for (int i = 0; i < k; i++) for (int j = k; j < n; j++) { BigDecimal d = z[i].subtract(z[j]); if (d.signum() <= 0) throw new IllegalStateException("order"); b = b.add(BigDecimal.ONE.divide(d.multiply(d), up)); }
            if (Z.compareTo(b) <= 0) throw new IllegalStateException("Lemma 2(ii) not satisfied");
        }
        Rhi = Math.nextUp((float) line[0]); if (new BigDecimal(Rhi).compareTo(z[0]) < 0 || Rhi > 3.2f) throw new IllegalStateException();
        M = (float) (1 / half.doubleValue());                 // Lemma 8: every r^2 > 1/P, P = Z_{n/2}
        while (new BigDecimal(M).multiply(half).compareTo(BigDecimal.ONE) >= 0) M = Math.nextDown(M);
        Rlo = (float) Math.pow(Math.pow(n - 1, 3) / (8.0 * n), 1 / 6.0);      // Lemma 2(i): R^6 >= (n-1)^3/(8n)
        while (new BigDecimal(Rlo).pow(6).multiply(BigDecimal.valueOf(8L * n)).compareTo(BigDecimal.valueOf((long) (n - 1) * (n - 1) * (n - 1))) >= 0) Rlo = Math.nextDown(Rlo);
    }
    /** straight-line configuration: minimum of a convex function, Newton with step control */
    static double[] straight(int n) {
        double[] z = new double[n]; for (int i = 0; i < n; i++) z[i] = (n - 1 - 2 * i) * 0.6;
        for (int it = 0; it < 500; it++) {
            double[][] A = new double[n][n]; double[] b = new double[n], s = new double[n]; double t = 1, big = 0;
            for (int i = 0; i < n; i++) { A[i][i] = 1; b[i] = -z[i]; for (int j = 0; j < n; j++) if (j != i) { double d = z[i] - z[j], q = 1 / (d * d); b[i] += Math.signum(d) * q; q *= 2 / Math.abs(d); A[i][i] += q; A[i][j] -= q; } }
            double[][] Y = Fin.inverse(A);
            for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) s[i] += Y[i][j] * b[j]; big = Math.max(big, Math.abs(s[i])); }
            for (int i = 0; i + 1 < n; i++) if (s[i] < s[i + 1]) t = Math.min(t, 0.5 * (z[i] - z[i + 1]) / (s[i + 1] - s[i]));
            for (int i = 0; i < n; i++) z[i] += t * s[i];
            if (big < 1e-13) break;
        }
        return z;
    }

    // ------------------------------------------------------------------ small vector helpers; arrays hold groups of 8 floats, one per box
    @ForceInline static FloatVector ld(float[] a, int k) { return FloatVector.fromArray(S, a, k << 3); }
    @ForceInline static void st(FloatVector v, float[] a, int k) { v.intoArray(a, k << 3); }
    @ForceInline static FloatVector k(float x) { return FloatVector.broadcast(S, x); }
    @ForceInline static FloatVector mx(FloatVector a, FloatVector b) { return a.blend(b, b.compare(GT, a)); }      // a NaN in b is ignored, a NaN in a stays
    @ForceInline static FloatVector mn(FloatVector a, FloatVector b) { return a.blend(b, b.compare(LT, a)); }
    @ForceInline static FloatVector sq(FloatVector a) { return a.lanewise(SQRT); }
    /** about exp(-t) for t >= 0 (2% too large at t = 4, 17% at t = 8, more beyond) */
    @ForceInline static FloatVector ex(FloatVector t) { FloatVector z = t.mul(0.125f), q = z.fma(k(1f / 6), k(0.5f)).fma(z, k(1f)).fma(z, k(1f)); q = q.mul(q); q = q.mul(q); return k(1f).div(q.mul(q)); }
    static float[] v(int k) { return new float[k * L]; }
    static void copyLane(float[] a, int from, float[] b, int to) { for (int i = 0; i < a.length; i += L) b[i + to] = a[i + from]; }

    /** Workspace for 8 boxes side by side. */
    static class Kern {
        boolean alone;                                              // true: no box depends on the other 7 (Tree2); false: as in the frozen program (used for the list of pieces)
        final float[] lo = v(N), hi = v(N), nlo = v(N), nhi = v(N), lam = v(N), bet = v(2 * P), lamG = v(N), betG = v(2 * P), dL = v(N), dB = v(2 * P);     // boxes, cut boxes, multipliers, last good multipliers, steps
        final float[] c = v(N), h = v(N), r0 = v(N), ma = v(N), g = v(N), ga = v(N), r = v(N), dbar = v(N), sv = v(N), sc = v(N), FL = v(N), FH = v(N), FM = v(N);
        float[] nd = v(P * W4); final float[] acc = v(17), pw = v(P + N), lns = new float[L], bp = v(18), rec = v(P * 8), ref = v(2 * P), rho = v(P), reg = v(P), bound = v(P), pd = v(P * 9), sg = v(P), wx = v(P), tr = v(P), ph = v(NODES), tmp = v(2);
        final float[] A = v((C + 1) * C), id = v(C), x = v(C), dM = v(3 * n), dJ = v(4 * n), dE = v(3 * n);
        final int[] cnt = new int[P], sel = new int[NODES + 1]; final boolean[] arc = new boolean[P];
        final float[] alive = new float[L], Sv = new float[L], raw = new float[L], ln1 = new float[L], ln2 = new float[L], ln3 = new float[L], newt = new float[L], gain = new float[L], slope = new float[L], drop = new float[L], size2 = new float[L];
        boolean[] same = new boolean[n]; int first;                 // strips: body i shares the strip of body i-1; first body of the last strip
        /** first body of the strip that body i is in */
        int group(int i) { while (i > 1 && same[i]) i--; return i; }

        /** x/r^3 from above on x in [x0,x1], y^2 in [s0,s1], r^2 >= M (Lemma 3', both cases) */
        @ForceInline static FloatVector fhi(FloatVector x0, FloatVector x1, FloatVector s0, FloatVector s1) {
            FloatVector m = k(M), zero = k(0f);
            FloatVector a = mx(mx(zero, x0), sq(mx(zero, m.sub(s0))));
            FloatVector t = mn(x1, mx(a, sq(s0.mul(0.5f)))), q = mx(m, t.fma(t, s0)), pos = t.div(q.mul(sq(q)));
            FloatVector q0 = x0.fma(x0, s1), q1 = x1.fma(x1, s1), neg = mx(x0.div(q0.mul(sq(q0))), x1.div(q1.mul(sq(q1))));
            return neg.blend(pos, x1.compare(GE, zero));
        }

        /** Cuts the boxes down with necessary conditions; alive[l] = 0 if box l holds no solution. */
        void contract() {
            final float[] lo = this.lo, hi = this.hi, FL = this.FL, FH = this.FH, FM = this.FM;
            FloatVector zero = k(0f), R = ld(hi, 0), R2 = R.mul(R), l0 = ld(lo, 0), bad = zero, one = k(1f);
            for (int i = 1; i < n; i++) {                             // |x_i| <= R
                FloatVector xl = ld(lo, 2 * i), xh = ld(hi, 2 * i), yl = ld(lo, 2 * i + 1), yh = ld(hi, 2 * i + 1);
                FloatVector ax = mx(mx(zero, xl), xh.neg()), ay = mx(mx(zero, yl), yh.neg()), ax2 = ax.mul(ax), ay2 = ay.mul(ay);
                FloatVector qx = R2.sub(ay2).add(0x1p-17f), qy = R2.sub(ax2).add(0x1p-17f);
                bad = bad.blend(one, qx.compare(LT, zero)); bad = bad.blend(one, qy.compare(LT, zero));
                FloatVector lx = sq(mx(zero, qx)).add(PAD), ly = sq(mx(zero, qy)).add(PAD);
                st(mx(xl, lx.neg()), lo, 2 * i); st(mn(xh, lx), hi, 2 * i); st(mx(yl, ly.neg()), lo, 2 * i + 1); st(mn(yh, ly), hi, 2 * i + 1);
                l0 = mx(l0, sq(ax2.add(ay2)).sub(PAD));
            }
            st(l0, lo, 0);
            for (int i = 2; i < n; i++) if (same[i]) st(mx(ld(lo, 2 * i + 1), ld(lo, 2 * i - 1)), lo, 2 * i + 1);
            for (int i = n - 1; i > 1; i--) if (same[i]) st(mn(ld(hi, 2 * i - 1), ld(hi, 2 * i + 1)), hi, 2 * i - 1);
            int ya = 2 * first + 1, ye = N - 1;                       // y_a + y_{n-1} >= 0 and y_a <= y_{n-1}
            st(mx(mx(ld(lo, ye), zero), ld(hi, ya).neg()), lo, ye); st(mx(ld(lo, ya), ld(hi, ye).neg()), lo, ya);
            for (int q = 0; q < 2; q++) {                             // centre of mass
                FloatVector sl = zero, sh = zero;
                for (int i = 0; i < n; i++) { sl = sl.add(ld(lo, 2 * i + q)); sh = sh.add(ld(hi, 2 * i + q)); }
                for (int i = q; i < n; i++) { int w = 2 * i + q; FloatVector a = ld(lo, w), b = ld(hi, w); st(mx(a, b.sub(sh).sub(0x1p-15f)), lo, w); st(mn(b, a.sub(sl).add(0x1p-15f)), hi, w); }
            }
            Arrays.fill(FL, 0); Arrays.fill(FH, 0); Arrays.fill(FM, 0);
            FloatVector m = k(M);
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p];
                FloatVector xli = ld(lo, i), xhi = ld(hi, i), xlj = ld(lo, j), xhj = ld(hi, j), yli = ld(lo, i + 1), yhi = ld(hi, i + 1), ylj = ld(lo, j + 1), yhj = ld(hi, j + 1);
                FloatVector x0 = xli.sub(xhj).sub(PAD1), x1 = xhi.sub(xlj).add(PAD1), y0 = yli.sub(yhj).sub(PAD1), y1 = yhi.sub(ylj).add(PAD1);
                if (J[p] >= group(I[p])) y0 = mx(y0, zero);
                // if |y| is so small that r^2 >= m forces |x| >= g, one sign of x may drop out (and the same with x, y exchanged)
                FloatVector gx = m.sub(mx(y0.mul(y0), y1.mul(y1))).sub(0x1p-19f);
                VectorMask<Float> cut = gx.compare(GT, zero); FloatVector gg = sq(mx(zero, gx)).sub(PAD), gn = gg.neg();
                FloatVector nx1 = x1.blend(mn(x1, gn), cut.and(x1.compare(LT, gg))), nx0 = x0.blend(mx(x0, gg), cut.and(x0.compare(GT, gn)));
                x0 = nx0; x1 = nx1;
                FloatVector gy = m.sub(mx(x0.mul(x0), x1.mul(x1))).sub(0x1p-19f);
                VectorMask<Float> cu2 = gy.compare(GT, zero); gg = sq(mx(zero, gy)).sub(PAD); gn = gg.neg();
                FloatVector ny1 = y1.blend(mn(y1, gn), cu2.and(y1.compare(LT, gg))), ny0 = y0.blend(mx(y0, gg), cu2.and(y0.compare(GT, gn)));
                y0 = ny0; y1 = ny1;
                bad = bad.blend(one, x0.compare(GT, x1)); bad = bad.blend(one, y0.compare(GT, y1));
                VectorMask<Float> wr = cut.or(cu2);
                if (wr.anyTrue()) {
                    if (!alone) wr = S.maskAll(true);
                    st(xli.blend(mx(xli, xlj.add(x0).sub(PAD1)), wr), lo, i); st(xhi.blend(mn(xhi, xhj.add(x1).add(PAD1)), wr), hi, i); st(xlj.blend(mx(xlj, xli.sub(x1).sub(PAD1)), wr), lo, j); st(xhj.blend(mn(xhj, xhi.sub(x0).add(PAD1)), wr), hi, j);
                    st(yli.blend(mx(yli, ylj.add(y0).sub(PAD1)), wr), lo, i + 1); st(yhi.blend(mn(yhi, yhj.add(y1).add(PAD1)), wr), hi, i + 1); st(ylj.blend(mx(ylj, yli.sub(y1).sub(PAD1)), wr), lo, j + 1); st(yhj.blend(mn(yhj, yhi.sub(y0).add(PAD1)), wr), hi, j + 1);
                }
                FloatVector xx0 = x0.mul(x0), xx1 = x1.mul(x1), yy0 = y0.mul(y0), yy1 = y1.mul(y1), sx1 = mx(xx0, xx1), sy1 = mx(yy0, yy1);
                FloatVector ox = mx(mx(zero, x0), x1.neg()), oy = mx(mx(zero, y0), y1.neg()), sx0 = ox.mul(ox), sy0 = oy.mul(oy);
                bad = bad.blend(one, sx1.add(sy1).compare(LT, m.mul(1 - 0x1p-18f)));
                FloatVector fxh = fhi(x0, x1, sy0, sy1), fxl = fhi(x1.neg(), x0.neg(), sy0, sy1).neg(), fyh = fhi(y0, y1, sx0, sx1), fyl = fhi(y1.neg(), y0.neg(), sx0, sx1).neg();
                st(ld(FL, i).add(fxl), FL, i); st(ld(FH, i).add(fxh), FH, i); st(ld(FL, j).sub(fxh), FL, j); st(ld(FH, j).sub(fxl), FH, j);
                st(ld(FL, i + 1).add(fyl), FL, i + 1); st(ld(FH, i + 1).add(fyh), FH, i + 1); st(ld(FL, j + 1).sub(fyh), FL, j + 1); st(ld(FH, j + 1).sub(fyl), FH, j + 1);
                FloatVector mgx = mx(fxh.abs(), fxl.abs()), mgy = mx(fyh.abs(), fyl.abs());
                st(ld(FM, i).add(mgx), FM, i); st(ld(FM, j).add(mgx), FM, j); st(ld(FM, i + 1).add(mgy), FM, i + 1); st(ld(FM, j + 1).add(mgy), FM, j + 1);
            }
            for (int w = 0; w < N; w++) {                             // x_i = sum of the forces on i
                FloatVector pad = ld(FM, w).mul(PAD).add(PAD), a = mx(ld(lo, w), ld(FL, w).sub(pad)), b = mn(ld(hi, w), ld(FH, w).add(pad));
                st(a, lo, w); st(b, hi, w); bad = bad.blend(one, a.compare(GT, b));
            }
            one.sub(bad).intoArray(alive, 0);
        }

        // -------------------------------------------------------------- virtual nodes of all pairs (Lemma 16)
        // rec of a pair: 0-3 rectangle x0 x1 y0 y1, 4-5 centre, 6-7 corner farthest from the origin.   Edges: y = y0, y = y1, x = x0, x = x1
        static final int[] RA = {0, 0, 2, 2}, RB = {1, 1, 3, 3}, RY = {2, 3, 0, 1};      // from, to, across
        /** node: position relative to the centre, force relative to the reference force; "along" is x for the first two edges and y for the others (ver = 1) */
        @ForceInline void put(int o, int ver, FloatVector t, FloatVector a, FloatVector u, FloatVector w) { final float[] nd = this.nd; st(t, nd, o + ver); st(a, nd, o + 1 - ver); st(u, nd, o + 2 + ver); st(w, nd, o + 3 - ver); }
        /** break point i of an edge: position, r^2, 1/r */
        @ForceInline void brk(int i, FloatVector t, FloatVector YY) { FloatVector r = t.fma(t, YY); st(t, bp, 3 * i); st(r, bp, 3 * i + 1); st(k(1f).div(sq(r)), bp, 3 * i + 2); }
        /** a point between break points i and j, nearer to the one that is closer to the origin */
        @ForceInline FloatVector mid(int i, int j) { FloatVector s = ld(bp, 3 * i), t = ld(bp, 3 * j), a = ld(bp, 3 * i + 2), b = ld(bp, 3 * j + 2); return t.sub(s).fma(b.div(a.add(b)).fma(k(0.5f), k(0.25f)), s); }
        /** the node at break point i itself */
        @ForceInline void end(int o, int ver, int i, FloatVector Y, FloatVector cA, FloatVector Yc, FloatVector fA, FloatVector fY) {
            FloatVector t = ld(bp, 3 * i), q = ld(bp, 3 * i + 2); q = q.mul(q).mul(q); put(o, ver, t.sub(cA), Yc, t.mul(q).sub(fA), Y.mul(q).sub(fY));
        }
        /** the two inner virtual nodes of the piece between break points i and i+1; returns the larger of rem and (10/384) w^4/r_min^6 (BIG if the piece is longer than r_min) */
        @ForceInline FloatVector inner(int o, int ver, int i, FloatVector Y, FloatVector YY, FloatVector cA, FloatVector Yc, FloatVector fA, FloatVector fY, FloatVector rem) {
            FloatVector s = ld(bp, 3 * i), rs = ld(bp, 3 * i + 1), is = ld(bp, 3 * i + 2), t = ld(bp, 3 * i + 3), rt = ld(bp, 3 * i + 4), it = ld(bp, 3 * i + 5), one = k(1f);
            FloatVector w = t.sub(s), ww = w.mul(w), cl = mx(mx(k(0f), s), t.neg()), rn = cl.fma(cl, YY); VectorMask<Float> no = ww.compare(GT, rn);
            FloatVector w3 = w.mul(1f / 3), i1 = one.div(w3.mul(s).fma(k(2f), rs).blend(rs, no)), i2 = one.div(w3.mul(t).fma(k(-2f), rt).blend(rt, no)), a = w3.mul(is).mul(is), b = w3.mul(it).mul(it), g1 = is.mul(i1), g2 = it.mul(i2);
            put(o, ver, w3.mul(rs).fma(i1, s).sub(cA), Yc, a.fma(YY, s).mul(g1).sub(fA), one.sub(a.mul(s)).mul(Y).mul(g1).sub(fY));
            put(o + 4, ver, t.sub(w3.mul(rt).mul(i2)).sub(cA), Yc, t.sub(b.mul(YY)).mul(g2).sub(fA), b.fma(t, one).mul(Y).mul(g2).sub(fY));
            FloatVector q = one.div(rn), z = ww.mul(q); z = z.mul(z).mul(q).mul(0.02606f);
            return mx(rem, z.blend(k(BIG), no));
        }
        void geometry() {
            final float[] lo = this.lo, hi = this.hi, c = this.c, h = this.h, rec = this.rec, r0 = this.r0, ma = this.ma, ref = this.ref; final FloatVector zero = k(0f), one = k(1f), m = k(M);
            for (int w = 0; w < N; w++) {
                FloatVector a = ld(lo, w), b = ld(hi, w), z = a.add(b).mul(0.5f), hw = mx(b.sub(z), z.sub(a)).add(0x1p-21f); if (w == 1) hw = zero;
                st(z, c, w); st(hw, h, w); st(z, r0, w); st(z.abs().add(hw), ma, w);
            }
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p], q = 8 * p;
                FloatVector x0 = ld(lo, i).sub(ld(hi, j)).sub(PAD1), x1 = ld(hi, i).sub(ld(lo, j)).add(PAD1), y0 = ld(lo, i + 1).sub(ld(hi, j + 1)).sub(PAD1), y1 = ld(hi, i + 1).sub(ld(lo, j + 1)).add(PAD1);
                if (J[p] >= group(I[p])) y0 = mx(y0, zero);
                FloatVector px = ld(c, i).sub(ld(c, j)), py = ld(c, i + 1).sub(ld(c, j + 1)), pp = mx(m, px.fma(px, py.mul(py))), ip = one.div(pp), i3 = ip.mul(sq(ip)), fx = px.mul(i3), fy = py.mul(i3);
                st(x0, rec, q); st(x1, rec, q + 1); st(y0, rec, q + 2); st(y1, rec, q + 3); st(px, rec, q + 4); st(py, rec, q + 5); st(fx, ref, 2 * p); st(fy, ref, 2 * p + 1);
                st(x0.blend(x1, x1.abs().compare(GT, x0.abs())), rec, q + 6); st(y0.blend(y1, y1.abs().compare(GT, y0.abs())), rec, q + 7);
                st(ld(r0, i).sub(fx), r0, i); st(ld(r0, i + 1).sub(fy), r0, i + 1); st(ld(r0, j).add(fx), r0, j); st(ld(r0, j + 1).add(fy), r0, j + 1);
                FloatVector ax = fx.abs(), ay = fy.abs(); st(ld(ma, i).add(ax), ma, i); st(ld(ma, i + 1).add(ay), ma, i + 1); st(ld(ma, j).add(ax), ma, j); st(ld(ma, j + 1).add(ay), ma, j + 1);
                FloatVector ox = mx(mx(zero, x0), x1.neg()), oy = mx(mx(zero, y0), y1.neg()), n2 = ox.fma(ox, oy.mul(oy)), wx = x1.sub(x0), wy = y1.sub(y0), wx2 = wx.mul(wx), wy2 = wy.mul(wy), w2 = mx(wx2, wy2);
                st(wx2.add(wy2).fma(k(REG), k(1e-10f)), reg, p); st(ip.mul(0x1p-17f), rho, p);
                VectorMask<Float> isFar = n2.compare(GT, m.mul(1.001f)); FloatVector lim = n2.mul(n2).mul(n2).mul(KAPPA), w4 = w2.mul(w2);
                arc[p] = !isFar.allTrue();
                if (alone) { st(ld(rho, p), acc, 0); kinds(p, isFar.toLong(), w4.compare(LT, lim).toLong(), w4.compare(LT, lim.mul(16f)).toLong()); }
                else if (arc[p]) near(p); else far(p, w4.compare(LT, lim).allTrue() ? 1 : w4.compare(LT, lim.mul(16f)).allTrue() ? 2 : 4);
            }
        }
        /** alone: every box gets the nodes that it needs itself. kind 0, 1, 2 = far with 1, 2, 4 pieces per edge, 3 = near; each kind has its own node array; mask[4p+k] = boxes of kind k */
        float[][] nds; int[] mask;
        void kinds(int p, long far, long one, long two) {
            if (nds == null) { nds = new float[4][]; for (int k = 0; k < 4; k++) nds[k] = v(P * W4); mask = new int[4 * P]; }
            mask[4 * p] = (int) (far & one); mask[4 * p + 1] = (int) (far & ~one & two); mask[4 * p + 2] = (int) (far & ~one & ~two); mask[4 * p + 3] = (int) (~far & 255);
            for (int k = 0; k < 4; k++) if (mask[4 * p + k] != 0) { nd = nds[k]; st(ld(acc, 0), rho, p); if (k == 3) near(p); else far(p, 1 << k); st(ld(acc, 1).blend(ld(rho, p), VectorMask.fromLong(S, mask[4 * p + k])), acc, 1); }
            st(ld(acc, 1), rho, p);
        }
        /** rectangle outside the circle: 4 corners and 2k inner nodes per edge */
        void far(int p, int kk) {
            final float[] rec = this.rec, bp = this.bp, ref = this.ref; int q = 8 * p, o = p * W4 + 16; Arrays.fill(tmp, 0);
            for (int e = 0; e < 4; e++) {
                int ver = e >> 1; FloatVector Y = ld(rec, q + RY[e]), YY = Y.mul(Y), cA = ld(rec, q + 4 + ver), Yc = Y.sub(ld(rec, q + 5 - ver)), fA = ld(ref, 2 * p + ver), fY = ld(ref, 2 * p + 1 - ver);
                brk(0, ld(rec, q + RA[e]), YY); brk(kk, ld(rec, q + RB[e]), YY); if (kk > 1) brk(kk / 2, mid(0, kk), YY); if (kk > 2) { brk(1, mid(0, 2), YY); brk(3, mid(2, 4), YY); }
                if (ver == 0) { end(p * W4 + 8 * e, 0, 0, Y, cA, Yc, fA, fY); end(p * W4 + 8 * e + 4, 0, kk, Y, cA, Yc, fA, fY); }
                for (int i = 0; i < kk; i++, o += 8) { st(inner(o, ver, i, Y, YY, cA, Yc, fA, fY, ld(tmp, 0)), tmp, 0); st(mx(ld(tmp, 1), mx(ld(bp, 3 * i + 2), ld(bp, 3 * i + 5))), tmp, 1); }
            }
            cnt[p] = 4 + 8 * kk; FloatVector rem = ld(tmp, 0), near = ld(tmp, 1); st(near.mul(near).mul(0x1p-16f).add(rem).add(ld(rho, p)), rho, p);
        }
        /** general case: the parts of each edge outside the circle, 4 pieces; an edge inside the circle is replaced by the corner farthest away */
        void near(int p) {
            final float[] rec = this.rec, ref = this.ref; int q = 8 * p, o = p * W4; FloatVector zero = k(0f), rem = zero;
            for (int e = 0; e < 4; e++) {
                int ver = e >> 1; FloatVector a = ld(rec, q + RA[e]), b = ld(rec, q + RB[e]), Y = ld(rec, q + RY[e]), d = k(M).sub(Y.mul(Y)).sub(0x1p-21f), g = sq(mx(zero, d)), gn = g.neg(), farA = ld(rec, q + 6 + ver);
                VectorMask<Float> has = d.compare(GT, zero); FloatVector a1 = a.blend(mx(a, g), has.and(a.compare(GT, gn))), b1 = b.blend(mn(b, gn), has.and(b.compare(LT, g)));
                VectorMask<Float> vd = a1.compare(GT, b1), cross = has.and(a1.compare(LE, gn)).and(b1.compare(GE, g)); boolean gap = alone || cross.anyTrue();
                a1 = a1.blend(farA, vd); b1 = b1.blend(farA, vd); Y = Y.blend(ld(rec, q + 7 - ver), vd);
                FloatVector YY = Y.mul(Y), cA = ld(rec, q + 4 + ver), Yc = Y.sub(ld(rec, q + 5 - ver)), fA = ld(ref, 2 * p + ver), fY = ld(ref, 2 * p + 1 - ver);
                // break points 0 1 2 | 3 4 5, where 2 = 3 unless the edge crosses the circle
                brk(0, a1, YY); brk(5, b1, YY); FloatVector mi = mid(0, 5); brk(2, mi.blend(gn, cross), YY); brk(3, mi.blend(g, cross), YY); brk(1, mid(0, 2), YY); brk(4, mid(3, 5), YY);
                end(o, ver, 0, Y, cA, Yc, fA, fY); end(o + 4, ver, 5, Y, cA, Yc, fA, fY); o += 8;
                if (gap) { end(o, ver, 2, Y, cA, Yc, fA, fY); end(o + 4, ver, 3, Y, cA, Yc, fA, fY); o += 8; }
                rem = inner(o, ver, 0, Y, YY, cA, Yc, fA, fY, rem); rem = inner(o + 8, ver, 1, Y, YY, cA, Yc, fA, fY, rem); rem = inner(o + 16, ver, 3, Y, YY, cA, Yc, fA, fY, rem); rem = inner(o + 24, ver, 4, Y, YY, cA, Yc, fA, fY, rem); o += 32;
            }
            cnt[p] = (o - p * W4) / 4; st(k(0x1p-16f / M).add(rem).add(ld(rho, p)), rho, p);
        }

        @ForceInline static FloatVector r16(FloatVector x) { return x.reinterpretAsInts().add(0x8000).and(0xffff0000).reinterpretAsFloats(); }
        /** all sums over the nodes of pair p, for the boxes in the mask "who": acc = top, w, dx, dy, fx, fy, xx, xy, yy, ux, uy, vx, vy, uu, uv, vv, w / number of nodes */
        void sums(int p, float[] nd, int cn, boolean arcs, int who) {
            final float[] ph = this.ph, rec = this.rec, ref = this.ref, acc = this.acc; final int[] sel = this.sel; final FloatVector zero = k(0f), cutoff = k(20f); final int i = 2 * I[p], j = 2 * J[p], o = p * W4;
            final FloatVector ax = ld(lam, i).sub(ld(lam, j)), ay = ld(lam, i + 1).sub(ld(lam, j + 1)), bx = ld(bet, 2 * p), by = ld(bet, 2 * p + 1), nx = bx.neg(), ny = by.neg();
            FloatVector top = k(-BIG);
            for (int q = 0, a = o; q < cn; q++, a += 4) { FloatVector f = ax.fma(ld(nd, a + 2), ay.fma(ld(nd, a + 3), nx.fma(ld(nd, a), ny.mul(ld(nd, a + 1))))); st(f, ph, q); top = mx(top, f); }
            FloatVector al = sq(ax.fma(ax, ay.mul(ay))).mul(1 + 0x1p-20f), ab = bx.abs().add(by.abs());
            if (arcs) {
                // arcs of the circle r^2 = M: the function is linear, gam.d; its maximum is at gam*sqrt(M)/|gam| if that point is in the rectangle, else at an arc end on an edge
                float rm = (float) Math.sqrt(M), i3 = 1 / (M * rm); FloatVector px = ld(rec, 8 * p + 4), py = ld(rec, 8 * p + 5), fx = ld(ref, 2 * p), fy = ld(ref, 2 * p + 1);
                FloatVector gx = ax.fma(k(i3), nx), gy = ay.fma(k(i3), ny), gl = sq(gx.fma(gx, gy.mul(gy))), f = k(rm).div(gl.add(1e-20f)), qx = gx.mul(f), qy = gy.mul(f), size = al.mul(i3).add(ab), et = k(0x1p-8f);
                VectorMask<Float> in = qx.compare(GE, ld(rec, 8 * p).sub(et)).and(qx.compare(LE, ld(rec, 8 * p + 1).add(et))).and(qy.compare(GE, ld(rec, 8 * p + 2).sub(et))).and(qy.compare(LE, ld(rec, 8 * p + 3).add(et)));
                in = in.or(gl.compare(LE, size.mul(0x1p-11f)));
                FloatVector val = k(-BIG).blend(gl.fma(k(rm), bx.fma(px, by.mul(py)).sub(ax.fma(fx, ay.mul(fy)))).add(size.mul(0x1p-16f)), in);
                top = mx(top, val); st(val, ph, cn); int a = o + 4 * cn++;
                st(qx.sub(px), nd, a); st(qy.sub(py), nd, a + 1); st(qx.mul(i3).sub(fx), nd, a + 2); st(qy.mul(i3).sub(fy), nd, a + 3);
            }
            FloatVector w = zero, dx = zero, dy = zero, fx = zero, fy = zero, xx = zero, xy = zero, yy = zero, ux = zero, uy = zero, vx = zero, vy = zero, uu = zero, uv = zero, vv = zero;
            int ns = 0; for (int q = 0; q < cn; q++) { sel[ns] = q; ns += alone || top.sub(ld(ph, q)).compare(LT, cutoff).anyTrue() ? 1 : 0; }      // nodes with a weight above e^-20
            for (int s = 0; s < ns; s++) {
                int q = sel[s], a = o + 4 * q; FloatVector e = top.sub(ld(ph, q)); if (alone) e = mn(e, k(64f)); e = ex(e); FloatVector X = ld(nd, a), Y = ld(nd, a + 1), U = ld(nd, a + 2), V = ld(nd, a + 3), eX = e.mul(X), eY = e.mul(Y), eU = e.mul(U), eV = e.mul(V);
                w = w.add(e); dx = dx.add(eX); dy = dy.add(eY); fx = fx.add(eU); fy = fy.add(eV);
                xx = eX.fma(X, xx); xy = eX.fma(Y, xy); yy = eY.fma(Y, yy); ux = eU.fma(X, ux); uy = eU.fma(Y, uy); vx = eV.fma(X, vx); vy = eV.fma(Y, vy); uu = eU.fma(U, uu); uv = eU.fma(V, uv); vv = eV.fma(V, vv);
            }
            VectorMask<Float> m = VectorMask.fromLong(S, who);
            st(ld(acc, 0).blend(top, m), acc, 0); st(ld(acc, 1).blend(w, m), acc, 1); st(ld(acc, 2).blend(dx, m), acc, 2); st(ld(acc, 3).blend(dy, m), acc, 3); st(ld(acc, 4).blend(fx, m), acc, 4); st(ld(acc, 5).blend(fy, m), acc, 5); st(ld(acc, 6).blend(xx, m), acc, 6); st(ld(acc, 7).blend(xy, m), acc, 7); st(ld(acc, 8).blend(yy, m), acc, 8); st(ld(acc, 9).blend(ux, m), acc, 9); st(ld(acc, 10).blend(uy, m), acc, 10); st(ld(acc, 11).blend(vx, m), acc, 11); st(ld(acc, 12).blend(vy, m), acc, 12); st(ld(acc, 13).blend(uu, m), acc, 13); st(ld(acc, 14).blend(uv, m), acc, 14); st(ld(acc, 15).blend(vv, m), acc, 15); st(ld(acc, 16).blend(w.mul(1f / cn), m), acc, 16);
        }

        // -------------------------------------------------------------- the test (Lemma 12): value S of (lam, bet), and all sums for the next Newton step
        void evaluate() {
            final float[] nd = this.nd, ph = this.ph, lam = this.lam, bet = this.bet, g = this.g, h = this.h, r0 = this.r0, A = this.A, dM = this.dM, dJ = this.dJ, dE = this.dE, r = this.r, sv = this.sv, pd = this.pd, rec = this.rec, ref = this.ref; final int[] sel = this.sel;
            final int C = Cci.C, N = Cci.N; final FloatVector zero = k(0f), one = k(1f), cutoff = k(20f);
            Arrays.fill(dM, 0); Arrays.fill(dJ, 0); Arrays.fill(dE, 0); Arrays.fill(sv, 0);
            System.arraycopy(lam, 0, g, 0, g.length); System.arraycopy(r0, 0, r, 0, r.length); System.arraycopy(r0, 0, A, (2 * N * C + N) * L, r.length);     // last row, right part: residual at the centre of the linear model
            FloatVector sum = zero, sum2 = zero, mag = zero, pr = one, a2 = zero;
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p], o = p * W4, cn = alone ? 0 : cnt[p];
                FloatVector ax = ld(lam, i).sub(ld(lam, j)), ay = ld(lam, i + 1).sub(ld(lam, j + 1)), bx = ld(bet, 2 * p), by = ld(bet, 2 * p + 1), nx = bx.neg(), ny = by.neg();
                st(ld(g, i).sub(bx), g, i); st(ld(g, j).add(bx), g, j); st(ld(g, i + 1).sub(by), g, i + 1); st(ld(g, j + 1).add(by), g, j + 1);
                if (!alone) sums(p, nd, cn, arc[p], 255); else for (int k = 0; k < 4; k++) if (mask[4 * p + k] != 0) sums(p, nds[k], k == 3 ? 48 : 4 + (8 << k), k == 3, mask[4 * p + k]);
                FloatVector al = sq(ax.fma(ax, ay.mul(ay))).mul(1 + 0x1p-20f), ab = bx.abs().add(by.abs()), top = ld(acc, 0);
                FloatVector rh = ld(rho, p), ra = rh.mul(al), bd = top.add(ra); st(bd, bound, p);
                sum = sum.add(bd); sum2 = mn(rh, k(0.02f)).fma(al, top).add(sum2); if (alone) mag = mag.add(top.abs().add(ra).add(ab.mul(4f))); else mag = mag.add(top.abs()).add(ra).add(ab.mul(4f));
                FloatVector w = ld(acc, 1), dx = ld(acc, 2), dy = ld(acc, 3), fx = ld(acc, 4), fy = ld(acc, 5), xx = ld(acc, 6), xy = ld(acc, 7), yy = ld(acc, 8), ux = ld(acc, 9), uy = ld(acc, 10), vx = ld(acc, 11), vy = ld(acc, 12), uu = ld(acc, 13), uv = ld(acc, 14), vv = ld(acc, 15);
                st(ld(acc, 16), pw, p); pr = pr.mul(ld(acc, 16));
                if (p % 16 == 15) { pr.intoArray(p == 15 ? ln1 : ln2, 0); pr = one; }
                FloatVector iw = one.div(w); dx = dx.mul(iw); dy = dy.mul(iw); fx = fx.mul(iw); fy = fy.mul(iw);
                FloatVector rg = ld(reg, p); xx = xx.mul(iw).sub(dx.mul(dx)).add(rg); yy = yy.mul(iw).sub(dy.mul(dy)).add(rg); xy = xy.mul(iw).sub(dx.mul(dy));
                ux = ux.mul(iw).sub(fx.mul(dx)); uy = uy.mul(iw).sub(fx.mul(dy)); vx = vx.mul(iw).sub(fy.mul(dx)); vy = vy.mul(iw).sub(fy.mul(dy));
                uu = uu.mul(iw).sub(fx.mul(fx)); uv = uv.mul(iw).sub(fx.mul(fy)); vv = vv.mul(iw).sub(fy.mul(fy));
                FloatVector det = one.div(mx(rg.mul(rg), xx.mul(yy).sub(xy.mul(xy)))), a = yy.mul(det), b = xy.mul(det).neg(), d = xx.mul(det);      // inverse covariance of the differences
                FloatVector b00 = ux.mul(a).add(uy.mul(b)), b01 = ux.mul(b).add(uy.mul(d)), b10 = vx.mul(a).add(vy.mul(b)), b11 = vx.mul(b).add(vy.mul(d));
                FloatVector e00 = mx(zero, uu.sub(b00.mul(ux)).sub(b01.mul(uy))), e01 = uv.sub(b00.mul(vx)).sub(b01.mul(vy)), e11 = mx(zero, vv.sub(b10.mul(vx)).sub(b11.mul(vy)));
                FloatVector sgv = mx(zero, ax.mul(ax).mul(e00).add(ax.mul(ay).mul(e01).mul(2f)).add(ay.mul(ay).mul(e11))), wxv = xx.div(xx.add(yy));
                if (alone) { b00 = r16(b00); b01 = r16(b01); b10 = r16(b10); b11 = r16(b11); a = r16(a); b = r16(b); d = r16(d); dx = r16(dx); dy = r16(dy); fx = r16(fx); fy = r16(fy); e00 = r16(e00); e01 = r16(e01); e11 = r16(e11); sgv = r16(sgv); wxv = r16(wxv); }
                FloatVector a0 = fx.sub(b00.mul(dx)).sub(b01.mul(dy)), a1 = fy.sub(b10.mul(dx)).sub(b11.mul(dy));
                FloatVector s0 = a.mul(dx).add(b.mul(dy)), s1 = b.mul(dx).add(d.mul(dy));
                int k9 = 9 * p; st(b00, pd, k9); st(b01, pd, k9 + 1); st(b10, pd, k9 + 2); st(b11, pd, k9 + 3); st(a, pd, k9 + 4); st(b, pd, k9 + 5); st(d, pd, k9 + 6); st(dx, pd, k9 + 7); st(dy, pd, k9 + 8);
                st(sgv, sg, p); st(wxv, wx, p); st(e00.add(e11), tr, p); if (alone) a2 = a2.add(r16(al.mul(al))); else a2 = al.fma(al, a2);
                // residual, right-hand sides
                st(ld(r, i).sub(fx), r, i); st(ld(r, j).add(fx), r, j); st(ld(r, i + 1).sub(fy), r, i + 1); st(ld(r, j + 1).add(fy), r, j + 1);
                int z = 2 * N * C + N; st(ld(A, z + i).sub(a0), A, z + i); st(ld(A, z + j).add(a0), A, z + j); st(ld(A, z + i + 1).sub(a1), A, z + i + 1); st(ld(A, z + j + 1).add(a1), A, z + j + 1);
                st(ld(sv, i).add(s0), sv, i); st(ld(sv, j).sub(s0), sv, j); st(ld(sv, i + 1).add(s1), sv, i + 1); st(ld(sv, j + 1).sub(s1), sv, j + 1);
                // blocks of the matrix [[M, J^T],[J, -L_E]], columns of the first half scaled with h
                FloatVector hix = ld(h, i), hiy = ld(h, i + 1), hjx = ld(h, j), hjy = ld(h, j + 1);
                int t = i * C + j; st(a.mul(hix).mul(hjx).neg(), A, t); st(b.mul(hix).mul(hjy).neg(), A, t + 1); st(b.mul(hiy).mul(hjx).neg(), A, t + C); st(d.mul(hiy).mul(hjy).neg(), A, t + C + 1);
                t = (N + i) * C + j; st(b00.mul(hjx), A, t); st(b01.mul(hjy), A, t + 1); st(b10.mul(hjx), A, t + C); st(b11.mul(hjy), A, t + C + 1);
                t = (N + j) * C + i; st(b00.mul(hix), A, t); st(b01.mul(hiy), A, t + 1); st(b10.mul(hix), A, t + C); st(b11.mul(hiy), A, t + C + 1);
                t = (N + i) * C + N + j; st(e00.neg(), A, t); st(e01.neg(), A, t + 1); st(e01.neg(), A, t + C); st(e11.neg(), A, t + C + 1);
                for (int s = 0; s < 2; s++) {
                    int u = s == 0 ? I[p] : J[p];
                    st(ld(dM, 3 * u).add(a), dM, 3 * u); st(ld(dM, 3 * u + 1).add(b), dM, 3 * u + 1); st(ld(dM, 3 * u + 2).add(d), dM, 3 * u + 2);
                    st(ld(dE, 3 * u).add(e00), dE, 3 * u); st(ld(dE, 3 * u + 1).add(e01), dE, 3 * u + 1); st(ld(dE, 3 * u + 2).add(e11), dE, 3 * u + 2);
                    st(ld(dJ, 4 * u).sub(b00), dJ, 4 * u); st(ld(dJ, 4 * u + 1).sub(b01), dJ, 4 * u + 1); st(ld(dJ, 4 * u + 2).sub(b10), dJ, 4 * u + 2); st(ld(dJ, 4 * u + 3).sub(b11), dJ, 4 * u + 3);
                }
            }
            for (int p = P / 16; p < 2; p++) Arrays.fill(p == 0 ? ln1 : ln2, 1f);
            FloatVector val = zero;
            for (int w = 0; w < N; w++) {
                FloatVector gw = ld(g, w), hw = ld(h, w), lw = ld(lam, w), a = hw.mul(gw), aa = a.abs(), e = ex(mn(aa.mul(2f), k(alone ? 64f : BIG))), i1 = one.div(e.add(1f)), th = one.sub(e).mul(i1), db = th.neg().blend(th, a.compare(LT, zero));
                FloatVector ch = one.div(mx(k(CAP), e.mul(4f).mul(i1).mul(i1)));                    // cosh^2, bounded
                val = lw.fma(ld(r0, w), val).sub(aa); st(e.add(1f).mul(0.5f), pw, P + w); pr = pr.mul(e.add(1f).mul(0.5f)); mag = lw.abs().fma(ld(ma, w), mag).add(aa);
                st(db.mul(hw), dbar, w); st(ld(r, w).add(db.mul(hw)), r, w);
                st(hw.mul(ld(sv, w)).add(db.mul(ch)), A, 2 * N * C + w);
                int u = w >> 1, y = w & 1;                      // diagonal blocks
                st(ld(dM, 3 * u + 2 * y).mul(hw).mul(hw).add(ch), A, w * C + w);
                st(ld(dJ, 4 * u + 3 * y).add(1f).mul(hw), A, (N + w) * C + w);
                st(ld(dE, 3 * u + 2 * y).mul(1.000001f).add(1e-10f), A, (N + w) * C + N + w);
                if (y == 1) {
                    FloatVector hx = ld(h, w - 1); st(ld(dM, 3 * u + 1).mul(hx).mul(hw), A, w * C + w - 1);
                    st(ld(dJ, 4 * u + 1).mul(hw), A, (N + w - 1) * C + w); st(ld(dJ, 4 * u + 2).mul(hx), A, (N + w) * C + w - 1);
                    st(ld(dE, 3 * u + 1), A, (N + w) * C + N + w - 1);
                }
            }
            if (alone) for (int l = 0; l < L; l++) { float t = 0; for (int p = 0; p < P + N; p++) t += Tree2.lg(pw[p * L + l]); lns[l] = t; }
            pr.intoArray(ln3, 0); a2.intoArray(size2, 0); val.sub(sum).sub(mag.mul(E)).sub(1e-6f).intoArray(Sv, 0); val.sub(sum2).intoArray(raw, 0);
        }

        /** Lemma 17: with S <= 0 a solution x in the box still satisfies g_v (x_v - c_v) <= -h_v |g_v| - S for every v, so x_v lies within -S/|g_v| of one end of its interval.
         *  The cuts of all iterations are collected in nlo, nhi.  ga * 2^-19 is more than the rounding error of g. */
        void tighten() {
            final float[] ga = this.ga, bet = this.bet, lam = this.lam;
            for (int w = 0; w < N; w++) st(ld(lam, w).abs(), ga, w);
            for (int p = 0; p < P; p++) { int i = 2 * I[p], j = 2 * J[p]; FloatVector bx = ld(bet, 2 * p).abs(), by = ld(bet, 2 * p + 1).abs(); st(ld(ga, i).add(bx), ga, i); st(ld(ga, j).add(bx), ga, j); st(ld(ga, i + 1).add(by), ga, i + 1); st(ld(ga, j + 1).add(by), ga, j + 1); }
            FloatVector sig = FloatVector.fromArray(S, Sv, 0).neg(), zero = k(0f);
            for (int w = 0; w < N; w++) {
                FloatVector gw = ld(g, w), lim = sig.div(mx(k(1e-20f), gw.abs().sub(ld(ga, w).mul(0x1p-19f)))).mul(1 + 0x1p-20f).add(PAD1), a = ld(nlo, w), b = ld(nhi, w);
                st(b.blend(mn(b, ld(lo, w).add(lim)), gw.compare(GT, zero)), nhi, w); st(a.blend(mx(a, ld(hi, w).sub(lim)), gw.compare(LT, zero)), nlo, w);
            }
        }

        /** left-looking factorisation of the 2N+1 rows; the last row is the right-hand side */
        void factor() {
            if (alone) { ldl(); return; }
            final float[] A = this.A, id = this.id; final int C = Cci.C, N = Cci.N, R = C + 1;
            for (int q = 0; q < C; q++) {
                int rq = q * C, plus = q < N ? 0 : N; FloatVector d = ld(A, rq + q);              // columns below "plus" are added, the others subtracted
                for (int t = 0; t < plus; t++) { FloatVector u = ld(A, rq + t); d = u.fma(u, d); }
                for (int t = plus; t < q; t++) { FloatVector u = ld(A, rq + t); d = d.sub(u.mul(u)); }
                d = k(1f).div(sq(d)); st(d, id, q);
                int i = q + 1;
                for (; i + 7 < R; i += 8) rows8(A, i * C, rq, q, C, plus, d);
                for (; i < R; i++) {
                    int a = i * C; FloatVector s = ld(A, a + q);
                    for (int t = 0; t < plus; t++) s = ld(A, rq + t).fma(ld(A, a + t), s);
                    for (int t = plus; t < q; t++) s = s.sub(ld(A, rq + t).mul(ld(A, a + t)));
                    st(s.mul(d), A, a + q);
                }
            }
            // back substitution: x[N..2N) = step of lambda, x[0..N) = new centre deviation / h
            final float[] x = this.x; System.arraycopy(A, C * C * L, x, 0, C * L);
            for (int q = C - 1; q >= 0; q--) { FloatVector t = ld(x, q).mul(ld(id, q)), s = t.neg(); st(t, x, q); for (int w = 0, rq = q * C; w < q; w++) st(s.fma(ld(A, rq + w), ld(x, w)), x, w); }
        }
        /** alone: A = W D U^T, all products fused; W (= entries after the division by the pivot) below the diagonal, U (before it) above.  Back substitution in blocks of 4;
         *  row C - 8s - r belongs to thread r of the GPU, and every thread has its own partial sums z */
        final float[] zz = v(8 * C), ur = v(C);
        void ldl() {
            final float[] z = zz, u = ur, A = this.A, x = this.x; final int C = Cci.C, N = Cci.N;
            for (int q = 0; q < C; q++) {
                for (int t = 0; t < q; t++) { FloatVector w = ld(A, t * C + q); st(q >= N && t < N ? w : w.neg(), u, t); }
                FloatVector d = ld(A, q * C + q); for (int t = 0; t < q; t++) d = ld(u, t).fma(ld(A, q * C + t), d); d = k(1f).div(d);
                for (int i = q + 1; i <= C; i++) { int a = i * C; FloatVector s = ld(A, a + q); for (int t = 0; t < q; t++) s = ld(u, t).fma(ld(A, a + t), s); st(s.mul(d), A, a + q); if (i < C) st(s, A, q * C + i); }
            }
            Arrays.fill(z, 0); System.arraycopy(A, C * C * L, z, 0, C * L);
            for (int q = C - 4; q >= 0; q -= 4) {
                for (int e = 3; e >= 0; e--) { FloatVector s = k(0f); for (int j = 0; j < 8; j++) s = s.add(ld(z, j * C + q + e)); for (int f = 3; f > e; f--) s = ld(x, q + f).neg().fma(ld(A, (q + f) * C + q + e), s); st(s, x, q + e); }
                for (int e = 0; e < 4; e++) { int r = (C - q - e) % 8 * C, a = (q + e) * C; FloatVector m = ld(x, q + e).neg(); for (int w = 0; w < q; w++) st(m.fma(ld(A, a + w), ld(z, r + w)), z, r + w); }
            }
        }
        /** column q of 8 rows from offset a */
        @ForceInline static void rows8(float[] A, int a, int rq, int q, int C, int plus, FloatVector d) {
            int b = a + C, c = b + C, e = c + C, f = e + C, g = f + C, h = g + C, i = h + C;
            FloatVector s0 = ld(A, a + q), s1 = ld(A, b + q), s2 = ld(A, c + q), s3 = ld(A, e + q), s4 = ld(A, f + q), s5 = ld(A, g + q), s6 = ld(A, h + q), s7 = ld(A, i + q);
            for (int t = 0; t < plus; t++) { FloatVector u = ld(A, rq + t); s0 = u.fma(ld(A, a + t), s0); s1 = u.fma(ld(A, b + t), s1); s2 = u.fma(ld(A, c + t), s2); s3 = u.fma(ld(A, e + t), s3); s4 = u.fma(ld(A, f + t), s4); s5 = u.fma(ld(A, g + t), s5); s6 = u.fma(ld(A, h + t), s6); s7 = u.fma(ld(A, i + t), s7); }
            for (int t = plus; t < q; t++) { FloatVector u = ld(A, rq + t).neg(); s0 = u.fma(ld(A, a + t), s0); s1 = u.fma(ld(A, b + t), s1); s2 = u.fma(ld(A, c + t), s2); s3 = u.fma(ld(A, e + t), s3); s4 = u.fma(ld(A, f + t), s4); s5 = u.fma(ld(A, g + t), s5); s6 = u.fma(ld(A, h + t), s6); s7 = u.fma(ld(A, i + t), s7); }
            st(s0.mul(d), A, a + q); st(s1.mul(d), A, b + q); st(s2.mul(d), A, c + q); st(s3.mul(d), A, e + q); st(s4.mul(d), A, f + q); st(s5.mul(d), A, g + q); st(s6.mul(d), A, h + q); st(s7.mul(d), A, i + q);
        }

        /** Lanes with newt > 0: the point is good, store it and make a Newton step.  Others: go back towards the last good point G, to where the tangents at G and at the
         *  present point T meet (Psi is concave): t = (Psi_T - s_T - Psi_G)/(s_G - s_T), s = slopes in the direction T - G.  All multipliers end up in [-1e6, 1e6], also from a NaN. */
        void update() {
            final float[] x = this.x, lam = this.lam, bet = this.bet, lamG = this.lamG, betG = this.betG, pd = this.pd, h = this.h, dbar = this.dbar; final int N = Cci.N;
            FloatVector zero = k(0f), gn = zero, sT = zero, cl = k(1e6f), cm = k(-1e6f); VectorMask<Float> nw = FloatVector.fromArray(S, newt, 0).compare(GT, zero), bad = nw.not();
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p], q = 9 * p;
                FloatVector ax = ld(x, N + i).sub(ld(x, N + j)), ay = ld(x, N + i + 1).sub(ld(x, N + j + 1)), dx = ld(pd, q + 7), dy = ld(pd, q + 8);
                FloatVector ex = dx.sub(ld(x, i).mul(ld(h, i)).sub(ld(x, j).mul(ld(h, j)))), ey = dy.sub(ld(x, i + 1).mul(ld(h, i + 1)).sub(ld(x, j + 1).mul(ld(h, j + 1))));
                FloatVector a = ld(pd, q + 4), b = ld(pd, q + 5), d = ld(pd, q + 6);
                FloatVector ux = ld(pd, q).mul(ax).add(ld(pd, q + 2).mul(ay)).add(a.mul(ex)).add(b.mul(ey)), uy = ld(pd, q + 1).mul(ax).add(ld(pd, q + 3).mul(ay)).add(b.mul(ex)).add(d.mul(ey));
                FloatVector gx = dx.sub(ld(dbar, i).sub(ld(dbar, j))), gy = dy.sub(ld(dbar, i + 1).sub(ld(dbar, j + 1))), ox = ld(bet, 2 * p), oy = ld(bet, 2 * p + 1), hx = ld(betG, 2 * p), hy = ld(betG, 2 * p + 1);
                gn = ux.fma(gx, uy.fma(gy, gn)); sT = ox.sub(hx).fma(gx, oy.sub(hy).fma(gy, sT));
                st(hx.blend(ox, nw), betG, 2 * p); st(hy.blend(oy, nw), betG, 2 * p + 1); st(ux.blend(ox.sub(hx), bad), dB, 2 * p); st(uy.blend(oy.sub(hy), bad), dB, 2 * p + 1);
            }
            for (int w = 0; w < N; w++) {
                FloatVector o = ld(lam, w), go = ld(lamG, w), d = ld(x, N + w), rw = ld(r, w); gn = d.fma(rw, gn); sT = o.sub(go).fma(rw, sT);
                st(go.blend(o, nw), lamG, w); st(d.blend(o.sub(go), bad), dL, w);
            }
            FloatVector sG = FloatVector.fromArray(S, slope, 0), dP = FloatVector.fromArray(S, drop, 0), t = mx(k(0.02f), mn(dP.sub(sT).div(mx(k(1e-20f), sG.sub(sT))), k(0.6f)));      // drop = Psi_T - Psi_G
            FloatVector dt = alone ? mn(k(DAMP).mul(k(1f).div(sq(mx(gn, k(1e-20f))))), k(1f)) : k(1f); t = t.blend(dt, nw); sG.mul(t).blend(gn.mul(dt), nw).intoArray(slope, 0); gn.mul(0.5f).intoArray(gain, 0);
            for (int w = 0; w < N; w++) st(mn(mx(cm, ld(dL, w).fma(t, ld(lamG, w))), cl), lam, w);
            for (int w = 0; w < 2 * P; w++) st(mn(mx(cm, ld(dB, w).fma(t, ld(betG, w))), cl), bet, w);
        }

        /** cheap branching score: spread of the pair functions that their linear parts do not explain, shared out to the coordinates; to alpha a part of the same average size and of any direction is added */
        void score() {
            Arrays.fill(sc, 0); final float[] sc = this.sc, h = this.h; FloatVector av = FloatVector.fromArray(S, size2, 0).mul(FLAT * FLAT / P).add(1e-12f);
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p]; FloatVector s = av.fma(ld(tr, p), ld(sg, p)); if (alone) s = mx(s, k(1e-30f)); s = sq(s); FloatVector t = ld(wx, p), sx = s.mul(t), sy = s.sub(sx), a = ld(h, i), b = ld(h, j), f = sx.div(a.add(b).add(1e-20f));
                st(a.fma(f, ld(sc, i)), sc, i); st(b.fma(f, ld(sc, j)), sc, j);
                a = ld(h, i + 1); b = ld(h, j + 1); f = sy.div(a.add(b).add(1e-20f)); st(a.fma(f, ld(sc, i + 1)), sc, i + 1); st(b.fma(f, ld(sc, j + 1)), sc, j + 1);
            }
        }
    }

    // ------------------------------------------------------------------ the tree below one box
    static class Tree {
        final Kern K = new Kern(), Q = new Kern(); final Fin fin = new Fin(); final int RS = 3 * N + 2 * P + 2;                  // stack record: lo, hi, lam, bet, iterations used, depth
        float[] st = new float[RS * 4096]; int sp;
        long boxes, exclA, exclB, hand, evals, batchIts, limit = Long.MAX_VALUE;                                 // limit: for tests only, stops an incomplete search
        ArrayList<float[]> front; int depth;                                                                     // if front is not null, open boxes of this depth and small boxes are put there instead of being searched
        final float[] pla = v(N), pbe = v(2 * P), psiG = new float[L]; final int[] it = new int[L], bt = new int[L], var = new int[L], dep = new int[L]; final boolean[] act = new boolean[L], split = new boolean[L]; boolean scored;

        /** put lane l on the stack */
        void push(int l, float[] lo, float[] hi, float[] lam, float[] bet, int used, int depth) {
            if ((sp + 1) * RS > st.length) st = Arrays.copyOf(st, st.length * 2);
            int o = sp++ * RS; for (int v = 0; v < N; v++) { st[o + v] = lo[v * L + l]; st[o + N + v] = hi[v * L + l]; st[o + 2 * N + v] = lam[v * L + l]; } for (int v = 0; v < 2 * P; v++) st[o + 3 * N + v] = bet[v * L + l]; st[o + RS - 2] = used; st[o + RS - 1] = depth;
        }
        void pop(int l) {
            int o = --sp * RS; for (int v = 0; v < N; v++) { K.lo[v * L + l] = st[o + v]; K.hi[v * L + l] = st[o + N + v]; K.lam[v * L + l] = st[o + 2 * N + v]; } for (int v = 0; v < 2 * P; v++) K.bet[v * L + l] = st[o + 3 * N + v]; it[l] = (int) st[o + RS - 2]; dep[l] = (int) st[o + RS - 1];
        }
        /** the cuts of Lemma 17 left nothing of box l */
        boolean empty(int l) { for (int v = 0; v < N; v++) if (K.nlo[v * L + l] > K.nhi[v * L + l]) return true; return false; }
        /** lane l is to be halved; good: its present multipliers are the best ones, otherwise the last good ones are */
        void giveUp(int l, boolean good) {
            act[l] = false; if (empty(l)) { exclB++; return; }
            if (!scored) { K.score(); scored = true; }
            split[l] = true; var[l] = choose(l); copyLane(good ? K.lam : K.lamG, l, pla, l); copyLane(good ? K.bet : K.betG, l, pbe, l);
        }

        /** Search everything below one box. */
        void run(float[] lo0, float[] hi0, boolean[] same, int first) {
            K.same = same; K.first = first; sp = 0; Arrays.fill(pla, 0); Arrays.fill(pbe, 0);
            for (int v = 0; v < N; v++) for (int l = 0; l < L; l++) { K.lo[v * L + l] = lo0[v]; K.hi[v * L + l] = hi0[v]; }
            boxes++; K.contract(); if (K.alive[0] == 0) { exclA++; return; }
            push(0, K.lo, K.hi, pla, pbe, 0, 0);
            while (sp > 0 && boxes < limit) {
                int m = Math.min(sp, L); for (int l = 0; l < m; l++) pop(l);
                for (int l = 0; l < L; l++) { act[l] = l < m; split[l] = false; bt[l] = 0; psiG[l] = 0; if (l >= m) { copyLane(K.lo, 0, K.lo, l); copyLane(K.hi, 0, K.hi, l); copyLane(K.lam, 0, K.lam, l); copyLane(K.bet, 0, K.bet, l); it[l] = it[0]; } }
                Arrays.fill(K.lamG, 0); Arrays.fill(K.betG, 0); Arrays.fill(K.slope, 0); Arrays.fill(K.newt, 0); Arrays.fill(K.drop, 0);      // nothing left over from earlier batches: the tree of a box is always the same
                System.arraycopy(K.lo, 0, K.nlo, 0, K.lo.length); System.arraycopy(K.hi, 0, K.nhi, 0, K.hi.length);
                K.geometry();
                for (int left = m; left > 0; ) {
                    K.evaluate(); K.tighten(); batchIts++; evals += left; scored = false;
                    for (int l = 0; l < L; l++) if (act[l]) {
                        if (K.Sv[l] > 0) { act[l] = false; exclB++; continue; }                                  // the test (Lemma 12) discards box l
                        float psi = (float) (K.raw[l] - StrictMath.log((double) K.ln1[l] * K.ln2[l] * K.ln3[l])), d = psi - psiG[l]; boolean good = d >= 0; K.newt[l] = good ? 1 : 0; K.drop[l] = d;
                        if (good) { psiG[l] = psi; bt[l] = 0; } else bt[l]++;
                        if (good && it[l] > 0 && d < STOP || bt[l] > 4 || it[l] >= MAXIT) giveUp(l, good);
                    }
                    if ((left = active()) == 0) break;
                    K.factor(); K.update();
                    for (int l = 0; l < L; l++) if (act[l]) { it[l]++; if (K.newt[l] > 0 && it[l] > FIRST && !(K.gain[l] >= Math.max(STOPG, -STOPR * K.Sv[l]))) giveUp(l, false); }
                    if ((left = active()) <= LEFT && sp >= L) { for (int l = 0; l < L; l++) if (act[l]) { act[l] = false; if (empty(l)) exclB++; else push(l, K.nlo, K.nhi, K.lam, K.bet, it[l], dep[l]); } break; }      // stragglers go on in another batch
                }
                int any = -1;
                for (int l = 0; l < L; l++) if (split[l]) { if (empty(l)) { split[l] = false; exclB++; } else if (var[l] >= 0) any = l; else { split[l] = false; hand++; small(l); } }
                if (any >= 0) for (int s = 0; s < 2; s++) {
                    for (int l = 0; l < L; l++) { int from = split[l] ? l : any, x = var[from] * L + l; copyLane(K.nlo, from, K.lo, l); copyLane(K.nhi, from, K.hi, l); float mid = (1 - CUT) * K.lo[x] + CUT * K.hi[x]; if (s == 0) K.hi[x] = mid; else K.lo[x] = mid; }
                    K.contract();
                    for (int l = 0; l < L; l++) if (split[l]) { boxes++; if (K.alive[l] == 0) exclA++; else if (front != null && dep[l] + 1 >= depth) front.add(lane(K.lo, K.hi, l)); else push(l, K.lo, K.hi, pla, pbe, 0, dep[l] + 1); }
                }
            }
        }
        int active() { int k = 0; for (boolean b : act) if (b) k++; return k; }
        static float[] lane(float[] lo, float[] hi, int l) { float[] f = new float[2 * N]; for (int v = 0; v < N; v++) { f[v] = lo[v * L + l]; f[N + v] = hi[v * L + l]; } return f; }
        void small(int l) {
            float[] f = lane(K.nlo, K.nhi, l); if (front != null) { front.add(f); return; }
            double[] a = new double[N], b = new double[N]; for (int v = 0; v < N; v++) { a[v] = f[v]; b[v] = f[N + v]; } fin.finish(a, b);
        }
        final float[] vol = new float[L]; final int[] cand = new int[N]; final double[] cost = new double[N];
        /** variable to halve, or -1 if the box is small everywhere: the one whose halves have the smallest sum of volume^VOL after the first stage, weighted with the branching score */
        int choose(int l) {
            float wide = 0, top = 0; for (int v = 0; v < N; v++) { wide = Math.max(wide, K.nhi[v * L + l] - K.nlo[v * L + l]); top = Math.max(top, K.sc[v * L + l]); }
            if (wide < SMALL) return -1;
            int m = 0; for (int v = 0; v < N; v++) if (K.nhi[v * L + l] - K.nlo[v * L + l] >= REL * wide) cand[m++] = v;
            Q.same = K.same; Q.first = K.first;
            for (int k = 0; k < m; k += L / 2) {
                for (int v = 0; v < N; v++) for (int q = 0; q < L; q++) { Q.lo[v * L + q] = K.nlo[v * L + l]; Q.hi[v * L + q] = K.nhi[v * L + l]; }
                for (int q = 0; q < L / 2; q++) { int v = cand[Math.min(m - 1, k + q)] * L; float mid = (1 - CUT) * Q.lo[v] + CUT * Q.hi[v]; Q.hi[v + 2 * q] = mid; Q.lo[v + 2 * q + 1] = mid; }
                Q.contract(); FloatVector p = k(1f); for (int v = 0; v < N; v++) if (v != 1) p = p.mul(ld(Q.hi, v).sub(ld(Q.lo, v)).mul(1 / Math.max(1e-9f, K.nhi[v * L + l] - K.nlo[v * L + l]))); p.intoArray(vol, 0);
                for (int q = 0; q < L / 2 && k + q < m; q++) cost[k + q] = part(2 * q) + part(2 * q + 1);
            }
            int best = 0; for (int k = 0; k < m; k++) { int v = cand[k]; cost[k] *= StrictMath.pow(Math.max(1e-3, K.sc[v * L + l] / (top + 1e-30f)), -SCO) * StrictMath.pow((K.nhi[v * L + l] - K.nlo[v * L + l]) / wide, -POW); if (cost[k] < cost[best]) best = k; }
            return cand[best];
        }
        double part(int q) { return Q.alive[q] == 0 ? 0 : StrictMath.pow(vol[q], VOL); }
    }
    // ------------------------------------------------------------------ the same tree search with boxes that do not depend on each other: any order, any number side by side, always the same tree
    static final class Tree2 extends Tree {
        final ArrayList<float[]> ends = new ArrayList<>(); int chk;      // chk: sum of the bits of all values S and of all boxes put on the stack, for the comparison with the GPU

        Tree2() { K.alone = Q.alone = true; }
        /** log2 and 2^y in plain float operations (only for the choice of the tree) */
        static float lg(float x) { int b = Float.floatToRawIntBits(x), k = (b - 0x3f400000) >> 23; float m = Float.intBitsToFloat(b - (k << 23)), s = (m - 1) / (m + 1), z = s * s; return Math.fma(Math.fma(Math.fma(Math.fma(1f / 7, z, 0.2f), z, 1f / 3), z, 1f) * s, 2.8853900f, (float) k); }
        static float two(float y) { y = Math.max(-120f, Math.min(120f, y)); float k = (float) Math.rint(y), f = y - k, q = Math.fma(Math.fma(Math.fma(Math.fma(Math.fma(1.3333558e-3f, f, 9.6181291e-3f), f, 5.5504109e-2f), f, 0.24022651f), f, 0.69314718f), f, 1f); return Float.intBitsToFloat(Float.floatToRawIntBits(q) + ((int) k << 23)); }
        // --- choice of the side: the CAND sides with the largest scores; every half gets an estimate of what the first stage would leave of it, for which only the forces of the halved body are computed again
        final float[] bl = new float[N], bh = new float[N], side = new float[N], tot = new float[2 * N], own = new float[4], sum = new float[4], hc = new float[2], X0, X1, Y0, Y1, F; final int[] ord = new int[N + 1];
        { int m = P + 2 * N * (n - 1) + L; X0 = new float[m]; X1 = new float[m]; Y0 = new float[m]; Y1 = new float[m]; F = new float[4 * m]; }
        void rect(int m, int i, int j) { X0[m] = bl[2 * i] - bh[2 * j] - PAD1; X1[m] = bh[2 * i] - bl[2 * j] + PAD1; float y = bl[2 * i + 1] - bh[2 * j + 1] - PAD1; Y0[m] = j >= K.group(i) ? Math.max(y, 0f) : y; Y1[m] = bh[2 * i + 1] - bl[2 * j + 1] + PAD1; }
        /** bounds of the forces for the rectangles from..to: F[4m..] = x low, x high, y low, y high */
        void pull(int from, int to) {
            FloatVector z = k(0f); float[] t = new float[L]; for (int m = from; m < to; m += L) {
                FloatVector x0 = FloatVector.fromArray(S, X0, m), x1 = FloatVector.fromArray(S, X1, m), y0 = FloatVector.fromArray(S, Y0, m), y1 = FloatVector.fromArray(S, Y1, m), ox = mx(mx(z, x0), x1.neg()), oy = mx(mx(z, y0), y1.neg()), sx = mx(x0.mul(x0), x1.mul(x1)), sy = mx(y0.mul(y0), y1.mul(y1)); ox = ox.mul(ox); oy = oy.mul(oy);
                FloatVector[] f = {Kern.fhi(x1.neg(), x0.neg(), oy, sy).neg(), Kern.fhi(x0, x1, oy, sy), Kern.fhi(y1.neg(), y0.neg(), ox, sx).neg(), Kern.fhi(y0, y1, ox, sx)};
                for (int e = 0; e < 4; e++) { f[e].intoArray(t, 0); for (int q = 0; q < L && m + q < to; q++) F[4 * (m + q) + e] = t[q]; }
            }
        }
        /** what is left of a side [a, b] if the solution must lie in [c, d] too and the sum of all bodies is 0 (sl, sh: sums of the ends) */
        static float left(float a, float b, float c, float d, float sl, float sh) { return Math.max(0f, Math.min(Math.min(b, d), a - sl) - Math.max(Math.max(a, c), b - sh)); }
        static int pr(int a, int b) { return a > b ? a * (a - 1) / 2 + b : b * (b - 1) / 2 + a; }
        static float inv(float x) { return 1 / Math.max(1e-9f, x); }
        @Override int choose(int l) {
            float wide = 0, top = 0; Arrays.fill(sum, 0); for (int v = 0; v < N; v++) { bl[v] = K.nlo[v * L + l]; bh[v] = K.nhi[v * L + l]; side[v] = bh[v] - bl[v]; wide = Math.max(wide, side[v]); top = Math.max(top, K.sc[v * L + l]); sum[2 * (v & 1)] += bl[v]; sum[2 * (v & 1) + 1] += bh[v]; }
            if (wide < SMALL) return -1;
            int m = 0; for (int v = 0; v < N; v++) if (side[v] >= REL * wide) { int k = m++; for (; k > 0 && K.sc[ord[k - 1] * L + l] < K.sc[v * L + l]; k--) ord[k] = ord[k - 1]; ord[k] = v; }
            m = Math.min(m, CAND); for (int p = 0; p < P; p++) rect(p, I[p], J[p]); int at = P;
            for (int k = 0; k < m; k++) for (int s = 0; s < 2; s++) { int v = ord[k], u = v >> 1; float a = bl[v], b = bh[v], mid = (1 - CUT) * a + CUT * b; if (s == 0) bh[v] = mid; else bl[v] = mid; for (int q = 0; q < n; q++) if (q != u) rect(at++, Math.max(u, q), Math.min(u, q)); bl[v] = a; bh[v] = b; }
            pull(0, at); Arrays.fill(tot, 0); for (int u = 0; u < n; u++) for (int q = 0; q < n; q++) if (q != u) add(tot, 4 * u, 4 * pr(u, q), q < u);
            int best = 0; float least = 0; at = P;
            for (int k = 0; k < m; k++) {
                int v = ord[k], u = v >> 1, y = v & 1; float a = bl[v], b = bh[v], mid = (1 - CUT) * a + CUT * b;
                for (int s = 0; s < 2; s++) {
                    float keep = sum[2 * y + 1 - s]; if (s == 0) { sum[2 * y + 1] += mid - b; bh[v] = mid; } else { sum[2 * y] += mid - a; bl[v] = mid; }
                    float p = 1; Arrays.fill(own, 0);
                    for (int q = 0; q < n; q++) if (q != u) {
                        int e = 4 * at++, f = 4 * pr(u, q), d = 4 * q; add(own, 0, e, q < u);
                        float z0, z1, z2, z3; if (u > q) { z0 = tot[d] + F[f + 1] - F[e + 1]; z1 = tot[d + 1] + F[f] - F[e]; z2 = tot[d + 2] + F[f + 3] - F[e + 3]; z3 = tot[d + 3] + F[f + 2] - F[e + 2]; } else { z0 = tot[d] - F[f] + F[e]; z1 = tot[d + 1] - F[f + 1] + F[e + 1]; z2 = tot[d + 2] - F[f + 2] + F[e + 2]; z3 = tot[d + 3] - F[f + 3] + F[e + 3]; }
                        p *= left(bl[2 * q], bh[2 * q], z0, z1, sum[0], sum[1]) * inv(side[2 * q]); if (q > 0) p *= left(bl[2 * q + 1], bh[2 * q + 1], z2, z3, sum[2], sum[3]) * inv(side[2 * q + 1]);
                    }
                    p *= left(bl[2 * u], bh[2 * u], own[0], own[1], sum[0], sum[1]) * inv(side[2 * u]); if (u > 0) p *= left(bl[2 * u + 1], bh[2 * u + 1], own[2], own[3], sum[2], sum[3]) * inv(side[2 * u + 1]);
                    hc[s] = p > 1e-30f ? two(VOL * lg(p)) : 0; sum[2 * y + 1 - s] = keep; bl[v] = a; bh[v] = b;
                }
                float c = (hc[0] + hc[1]) * two(-SCO * lg(Math.max(1e-3f, K.sc[v * L + l] / (top + 1e-30f))) - POW * lg(side[v] / wide)); if (k == 0 || c < least) { best = k; least = c; }
            }
            return ord[best];
        }
        /** adds the force of the pair at F[f..] to the sums at t[o..], as the force on the body with the larger number or on the other one */
        void add(float[] t, int o, int f, boolean larger) { if (larger) for (int e = 0; e < 4; e++) t[o + e] += F[f + e]; else for (int e = 0; e < 4; e++) t[o + e] -= F[f + (e ^ 1)]; }
        @Override void run(float[] lo0, float[] hi0, boolean[] same, int first) {
            K.same = Q.same = same; K.first = Q.first = first; sp = 0; chk = 0; ends.clear(); Arrays.fill(pla, 0); Arrays.fill(pbe, 0); Arrays.fill(act, false); Arrays.fill(split, false);
            for (int v = 0; v < N; v++) for (int l = 0; l < L; l++) { K.lo[v * L + l] = lo0[v]; K.hi[v * L + l] = hi0[v]; }
            boxes++; K.contract(); if (K.alive[0] == 0) { exclA++; return; }
            push(0, K.lo, K.hi, pla, pbe, 0, 0); int width = WIDTH;
            while (boxes < limit) {
                int left = active();
                if (sp > 0 && left <= width / 2) {                                      // new boxes for the free lanes; geometry() gives the others the same numbers again
                    for (int l = 0; l < width; l++) if (!act[l] && sp > 0) { pop(l); act[l] = true; bt[l] = 0; psiG[l] = -BIG; K.slope[l] = K.newt[l] = K.drop[l] = 0; for (int v = 0; v < N; v++) { int x = v * L + l; K.nlo[x] = K.lo[x]; K.nhi[x] = K.hi[x]; } }
                    K.geometry(); left = active();
                }
                if (left == 0) break;
                K.evaluate(); K.tighten(); batchIts++; evals += left; scored = false; for (int l = 0; l < L; l++) if (act[l]) chk += Float.floatToRawIntBits(K.Sv[l]);
                for (int l = 0; l < L; l++) if (act[l]) {
                    if (K.Sv[l] > 0) { act[l] = false; exclB++; continue; }                              // the test (Lemma 12) discards box l
                    float psi = Math.fma(-0.69314718f, K.lns[l], K.raw[l]), d = psi - psiG[l]; boolean good = d >= 0; K.newt[l] = good ? 1 : 0; K.drop[l] = d;
                    if (good) { psiG[l] = psi; bt[l] = 0; } else bt[l]++;
                    if (good && it[l] > 0 && d < STOP || bt[l] > 4 || it[l] >= MAXIT) giveUp(l, good);
                }
                if (active() > 0) {
                    K.factor(); K.update();
                    for (int l = 0; l < L; l++) if (act[l]) { it[l]++; if (K.newt[l] > 0 && it[l] > FIRST && !(K.gain[l] >= Math.max(STOPG, -STOPR * K.Sv[l]))) giveUp(l, false); }
                }
                int any = -1; for (int l = 0; l < L; l++) if (split[l]) { if (var[l] >= 0) any = l; else { split[l] = false; hand++; ends.add(lane(K.nlo, K.nhi, l)); } }
                if (any >= 0) for (int s = 0; s < 2; s++) {
                    for (int l = 0; l < L; l++) { int from = split[l] ? l : any, x = var[from] * L + l; copyLane(K.nlo, from, Q.lo, l); copyLane(K.nhi, from, Q.hi, l); float mid = (1 - CUT) * Q.lo[x] + CUT * Q.hi[x]; if (s == 0) Q.hi[x] = mid; else Q.lo[x] = mid; }
                    Q.contract();
                    for (int l = 0; l < L; l++) if (split[l]) { boxes++; if (Q.alive[l] == 0) exclA++; else { for (int v = 0; v < N; v++) chk += Float.floatToRawIntBits(Q.lo[v * L + l]) * (2 * v + 1) + Float.floatToRawIntBits(Q.hi[v * L + l]) * (2 * v + 101); push(l, Q.lo, Q.hi, pla, pbe, 0, dep[l] + 1); } }
                }
                Arrays.fill(split, false);
            }
            if (sp == 0 && active() == 0) finishAll();
        }
        /** the small boxes go to double precision in the order of their coordinates, so the result does not depend on the order of the search */
        void finishAll() {
            ends.sort((f, g) -> { for (int k = 0; k < f.length; k++) { int c = Float.compare(f[k], g[k]); if (c != 0) return c; } return 0; });
            for (float[] f : ends) { double[] a = new double[N], b = new double[N]; for (int v = 0; v < N; v++) { a[v] = f[v]; b[v] = f[N + v]; } fin.finish(a, b); }
        }
    }

    // ------------------------------------------------------------------ the end of the search, in double precision
    /** Takes a small box and returns every solution in it, each inside a cube of radius RHO that holds exactly one zero (Lemma 7), or proves that there is none.
     *  Unknowns u = (R, x_1, y_1, ..., x_{n-1}, y_{n-1}): unknown k is coordinate co(k), and equation k belongs to the same coordinate; the equation of y_0 is left out (Lemma 1a). */
    static class Fin {
        static final double RHO = 1e-7, W = 0x1p-46;                                  // W = 128 units of roundoff, for all rounding errors
        final int m = N - 1; final ArrayList<double[]> sol = new ArrayList<>(), undecided = new ArrayList<>(); long steps, most = 1000000;      // more steps than "most" for one box: UNDECIDED
        final double[] c = new double[N], F = new double[m], eF = new double[m]; final double[][] Je = new double[m][m]; double[][] Y; double eJ;
        static int co(int k) { return k == 0 ? 0 : k + 1; }
        static int eq(int w) { return w == 0 ? 0 : w - 1; }                           // inverse of co; not for w = 1

        /** equations (without F_{0,y}) at c with bounds eF of their rounding errors, and the Jacobian with a bound eJ for the error of an entry */
        void system(double[] c) {
            for (int k = 0; k < m; k++) { F[k] = c[co(k)]; eF[k] = Math.abs(F[k]); Arrays.fill(Je[k], 0); Je[k][k] = 1; }
            double[] s3 = new double[n];
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p]; double x = c[i] - c[j], y = c[i + 1] - c[j + 1], r2 = x * x + y * y, i3 = 1 / (r2 * Math.sqrt(r2)), t = 3 / r2; double[] f = {x * i3, y * i3};
                double[][] D = {{i3 * (1 - t * x * x), -i3 * t * x * y}, {-i3 * t * x * y, i3 * (1 - t * y * y)}}; s3[I[p]] += 4 * i3; s3[J[p]] += 4 * i3;
                for (int s = 0; s < 2; s++) for (int q = 0; q < 2; q++) {
                    int w = (s == 0 ? i : j) + q; if (w == 1) continue; double z = s == 0 ? 1 : -1; int row = eq(w); F[row] -= z * f[q]; eF[row] += Math.abs(f[q]);
                    for (int e = 0; e < 2; e++) { Je[row][eq(i + e)] -= z * D[q][e]; if (j + e != 1) Je[row][eq(j + e)] += z * D[q][e]; }
                }
            }
            eJ = 1; for (double q : s3) eJ = Math.max(eJ, 1 + q); eJ *= W; for (int k = 0; k < m; k++) eF[k] *= W;
        }
        /** approximate inverse (any matrix will do for the proofs), or null */
        static double[][] inverse(double[][] J) {
            int m = J.length; double[][] A = new double[m][2 * m]; for (int i = 0; i < m; i++) { System.arraycopy(J[i], 0, A[i], 0, m); A[i][m + i] = 1; }
            for (int k = 0; k < m; k++) {
                int p = k; for (int r = k + 1; r < m; r++) if (Math.abs(A[r][k]) > Math.abs(A[p][k])) p = r;
                if (!(Math.abs(A[p][k]) > 1e-12)) return null;
                double[] t = A[k]; A[k] = A[p]; A[p] = t; double d = 1 / A[k][k]; for (int j = k; j < 2 * m; j++) A[k][j] *= d;
                for (int r = 0; r < m; r++) if (r != k && A[r][k] != 0) { double f = A[r][k]; for (int j = k; j < 2 * m; j++) A[r][j] -= f * A[k][j]; }
            }
            double[][] R = new double[m][]; for (int i = 0; i < m; i++) R[i] = Arrays.copyOfRange(A[i], m, 2 * m); return R;
        }
        /** Columns of A are made orthogonal by rotations, which are collected in V: old A * V = new A (one-sided Jacobi method, gives the singular values) */
        static void orthogonal(double[][] A, double[][] V) {
            boolean more = true; for (int sweep = 0; more && sweep < 40; sweep++) {
                more = false; for (int p = 0; p < A.length; p++) for (int q = p + 1; q < A.length; q++) {
                    double a = 0, b = 0, c = 0; for (double[] r : A) { a += r[p] * r[p]; b += r[q] * r[q]; c += r[p] * r[q]; } if (!(Math.abs(c) > 1e-13 * Math.sqrt(a * b))) continue;
                    more = true; double z = (b - a) / (2 * c), t = (z < 0 ? -1 : 1) / (Math.abs(z) + Math.sqrt(1 + z * z)), cs = 1 / Math.sqrt(1 + t * t), sn = cs * t;
                    for (double[][] X : new double[][][]{A, V}) for (double[] r : X) { double x = r[p], y = r[q]; r[p] = cs * x - sn * y; r[q] = sn * x + cs * y; }
                }
            }
        }
        static double[][] copy(double[][] B) { double[][] A = new double[B.length][]; for (int i = 0; i < A.length; i++) A[i] = B[i].clone(); return A; }
        static double[][] one(int m) { double[][] A = new double[m][m]; for (int i = 0; i < m; i++) A[i][i] = 1; return A; }
        /** sum over k of |(1 - Y J)_{vk}| w_k from above; eJ bounds the error of every entry of J */
        static double defect(double[] y, double[][] J, double eJ, int v, double[] w) {
            double s = 0, ab = 0; for (double q : y) ab += Math.abs(q);
            for (int k = 0; k < w.length; k++) { double t = v == k ? -1 : 0, a = 1; for (int r = 0; r < y.length; r++) { double z = y[r] * J[r][k]; t += z; a += Math.abs(z); } s += (Math.abs(t) + a * W + ab * eJ) * w[k]; } return s * (1 + W);
        }
        /** Lemma 7: exactly one zero within RHO of u */
        boolean unique(double[] u) {
            system(u); Y = inverse(Je); if (Y == null) return false; double[] q = new double[m], w = new double[m]; Arrays.fill(w, RHO);
            for (int p = 0; p < P; p++) {
                double x = u[2 * I[p]] - u[2 * J[p]], y = u[2 * I[p] + 1] - u[2 * J[p] + 1], r = Math.sqrt(x * x + y * y) * (1 - W) - 4 * RHO; if (!(r > 0)) return false;
                double t = 100 * RHO * RHO / (r * r * r * r) * (1 + W); for (int b : new int[]{2 * I[p], 2 * J[p]}) { q[eq(b)] += t; if (b > 0) q[eq(b + 1)] += t; }
            }
            for (int v = 0; v < m; v++) { double t = 0, e = 0; for (int r = 0; r < m; r++) { double z = Y[v][r] * F[r]; t += z; e += Math.abs(z) * W + Math.abs(Y[v][r]) * (eF[r] + q[r]) * (1 + W); } if (!(Math.abs(t) + e * (1 + W) + defect(Y[v], Je, eJ, v, w) < RHO * (1 - W))) return false; }
            return true;
        }
        /** One Newton step with a second order remainder (Lemma 18) for the slanted box {c + Q t, |t_k| <= T_k}; c and T are replaced. -1: no solution, 0: little progress, 1: good progress.
         *  Done three times: with the inverse of J, and with the weakest and the two weakest singular values left out, which keeps the other directions sharp where J is nearly singular. */
        int step(double[] c, double[] T, double[][] Q, double[] bl, double[] bh) {
            system(c); double[][] G = new double[m][m]; for (int r = 0; r < m; r++) for (int j = 0; j < m; j++) { double z = Je[r][j]; if (z != 0) for (int k = 0; k < m; k++) G[r][k] += z * Q[j][k]; }
            double[][] A = copy(G), V = copy(Q); orthogonal(A, V); double[] s2 = new double[m], lo = new double[m], hi = new double[m]; int weak = 0, weak2 = 1;      // singular values and vectors of J, started from the axes Q
            for (int k = 0; k < m; k++) { for (int r = 0; r < m; r++) s2[k] += A[r][k] * A[r][k]; if (s2[k] < s2[weak]) weak = k; lo[k] = -T[k]; hi[k] = T[k]; } if (weak == 1) weak2 = 0; for (int k = 0; k < m; k++) if (k != weak && s2[k] < s2[weak2]) weak2 = k;
            double[][] pr = new double[P][], quad = new double[m][m * m], B = new double[2][m];      // quad: second derivative of the pair terms of each equation, as a form in t
            for (int p = 0; p < P; p++) {
                int i = 2 * I[p], j = 2 * J[p]; double x = c[i] - c[j], y = c[i + 1] - c[j + 1], a = 0, b = 0, r2 = x * x + y * y, r = Math.sqrt(r2);
                for (int k = 0; k < m; k++) { B[0][k] = Q[eq(i)][k] - Q[eq(j)][k]; B[1][k] = Q[eq(i + 1)][k] - (j == 0 ? 0 : Q[eq(j + 1)][k]); a += Math.abs(B[0][k]) * T[k]; b += Math.abs(B[1][k]) * T[k]; } double all = (a * a + b * b) * 40 * W / (r2 * r2);
                a = Math.min(a, W * 8 + Math.max(bh[i] - bl[j] - x, x - bl[i] + bh[j])) * (1 + W); b = Math.min(b, W * 8 + Math.max(bh[i + 1] - bl[j + 1] - y, y - bl[i + 1] + bh[j + 1])) * (1 + W);
                double eh = Math.sqrt(a * a + b * b) * (1 + W), rn = r * (1 - W) - eh, rx = r * (1 + W) + eh, i7 = 1 / (r2 * r2 * r2 * r); if (rx * rx * (1 + W) < M) return -1; if (!(rn > 0.5 * r)) return 0;     // Lemma 8: r^2 > M for every solution
                pr[p] = new double[]{a, b, x * (6 * x * x - 9 * y * y) * i7, y * (12 * x * x - 3 * y * y) * i7, x * (12 * y * y - 3 * x * x) * i7, y * (6 * y * y - 9 * x * x) * i7, (4 * eh / (rn * rn * rn * rn * rn) + W * 40 / (r2 * r2)) * eh * eh * (1 + W), all};
                for (int e = 0; e < 2; e++) for (int k = 0; k < m; k++) { double[] q = pr[p]; double u = q[2 + e] * B[0][k] + q[3 + e] * B[1][k], w = q[3 + e] * B[0][k] + q[4 + e] * B[1][k]; for (int l = 0; l < m; l++) { double z = u * B[0][l] + w * B[1][l]; quad[eq(i + e)][k * m + l] += z; if (j + e != 1) quad[eq(j + e)][k * m + l] -= z; } }
            }
            double[] row = new double[m], form = new double[m * m];
            for (int skip = 0; skip < 3; skip++) for (int v = 0; v < m; v++) {
                Arrays.fill(row, 0); for (int k = 0; k < m; k++) if ((skip == 0 || k != weak) && (skip < 2 || k != weak2)) { double z = 0; for (int j = 0; j < m; j++) z += Q[j][v] * V[j][k]; z /= s2[k]; for (int r = 0; r < m; r++) row[r] += z * A[r][k]; }
                double t = 0, e = 0; for (int r = 0; r < m; r++) { double z = row[r] * F[r]; t += z; e += Math.abs(z) * W + Math.abs(row[r]) * eF[r] * (1 + W); } e = (e + defect(row, G, 2 * eJ, v, T)) * (1 + W); double dl = -t - e, dh = -t + e, sl = dl, sh = dh;      // dl, dh: second order terms bounded pair by pair; sl, sh: as one quadratic form in t, where they can cancel
                for (int p = 0; p < P; p++) {
                    int i = 2 * I[p], j = 2 * J[p]; double[] q = pr[p]; double ax = row[eq(i)] - row[eq(j)], ay = row[eq(i + 1)] - (j == 0 ? 0 : row[eq(j + 1)]), hxx = ax * q[2] + ay * q[3], hxy = ax * q[3] + ay * q[4], hyy = ax * q[4] + ay * q[5], z = Math.abs(hxy) * q[0] * q[1] + (Math.abs(ax) + Math.abs(ay)) * q[6];
                    dh += (0.5 * (Math.max(0, hxx) * q[0] * q[0] + Math.max(0, hyy) * q[1] * q[1]) + z) * (1 + W); dl -= (0.5 * (Math.max(0, -hxx) * q[0] * q[0] + Math.max(0, -hyy) * q[1] * q[1]) + z) * (1 + W);
                    z = (Math.abs(ax) + Math.abs(ay)) * q[6] + (Math.abs(row[eq(i)]) + Math.abs(row[eq(j)]) + Math.abs(row[eq(i + 1)]) + (j == 0 ? 0 : Math.abs(row[eq(j + 1)]))) * q[7]; sh += z * (1 + W); sl -= z * (1 + W);
                }
                Arrays.fill(form, 0); for (int r = 0; r < m; r++) { double w = row[r]; double[] q = quad[r]; for (int k = 0; k < form.length; k++) form[k] += w * q[k]; }
                for (int k = 0; k < m; k++) { double off = 0, d = 0.5 * form[k * m + k] * T[k] * T[k]; for (int l = 0; l < k; l++) off += Math.abs(form[k * m + l]) * T[l]; off *= T[k]; sh += (Math.max(0, d) + off) * (1 + W); sl -= (Math.max(0, -d) + off) * (1 + W); }
                dl = Math.max(dl, sl); dh = Math.min(dh, sh); double pad = W * (Math.abs(dl) + Math.abs(dh) + Math.abs(t)); if (dl - pad > lo[v]) lo[v] = dl - pad; if (dh + pad < hi[v]) hi[v] = dh + pad; if (lo[v] > hi[v]) return -1;      // a NaN changes nothing
            }
            double best = 1; for (int k = 0; k < m; k++) { double t = 0.5 * (lo[k] + hi[k]), w = Math.max(hi[k] - t, t - lo[k]) * (1 + W) + 1e-12; if (T[k] > RHO / 100) best = Math.min(best, w / T[k]); T[k] = w; for (int j = 0; j < m; j++) c[co(j)] += Q[j][k] * t; }
            return best < 0.6 ? 1 : 0;
        }
        /** all solutions of one box */
        void finish(double[] lo, double[] hi) {
            double[] c = new double[N], h = new double[N], T = new double[m]; for (int v = 0; v < N; v++) { c[v] = 0.5 * (lo[v] + hi[v]); h[v] = Math.max(hi[v] - c[v], c[v] - lo[v]) * (1 + W); }
            system(c); double[][] Q = one(m); orthogonal(copy(Je), Q);                  // axes of the slanted boxes: singular vectors of J at the centre
            for (int k = 0; k < m; k++) { for (int l = 0; l < m; l++) { double t = k == l ? -1 : 0; for (int j = 0; j < m; j++) t += Q[j][k] * Q[j][l]; if (!(Math.abs(t) < 1e-13)) throw new ArithmeticException("axes not orthogonal"); } for (int j = 0; j < m; j++) T[k] += Math.abs(Q[j][k]) * h[co(j)]; T[k] = T[k] * (1 + W) + 1e-12; }
            ArrayDeque<double[][]> todo = new ArrayDeque<>(); todo.push(new double[][]{c, T}); long end = steps + most;
            next: while (!todo.isEmpty()) {
                double[][] b = todo.pop(); c = b[0]; T = b[1];
                while (true) {
                    if (steps++ > end) { undecided.add(c); return; } for (double[] s : sol) if (inside(c, T, Q, s)) continue next;
                    if (!clip(c, T, Q, lo, hi)) continue next; int z = step(c, T, Q, lo, hi); if (z < 0) continue next;
                    int far = 0; double wide = 0; for (int k = 0; k < m; k++) if (T[k] > T[far]) far = k; for (int j = 0; j < m; j++) wide = Math.max(wide, reach(T, Q, j));
                    if (wide < RHO / 4) {
                        for (double[] s : sol) if (inside(c, T, Q, s)) continue next;
                        double[] u = c.clone(); for (int it = 0; it < 4; it++) { system(u); Y = inverse(Je); if (Y == null) break; for (int k = 0; k < m; k++) { double t = 0; for (int r = 0; r < m; r++) t += Y[k][r] * F[r]; u[co(k)] -= t; } }
                        if (inside(c, T, Q, u) && unique(u)) sol.add(u); else undecided.add(c); continue next;
                    }
                    if (z > 0) continue;
                    double[] c2 = c.clone(), T2; T[far] *= 0.5; for (int k = 0; k < m; k++) T[k] = T[k] * (1 + W) + 1e-12; T2 = T.clone(); for (int j = 0; j < m; j++) { c[co(j)] -= Q[j][far] * T[far]; c2[co(j)] += Q[j][far] * T[far]; } todo.push(new double[][]{c2, T2});
                }
            }
        }
        /** cuts the slanted box {c + Q t, |t_k| <= T_k} down to the part that can lie in the original box [bl, bh]; false: nothing is left.
         *  Every new centre is rounded, which moves all t by up to 1.2e-15; there are at most m^2 <= 361 new centres: 1e-12 at the start covers them. */
        boolean clip(double[] c, double[] T, double[][] Q, double[] bl, double[] bh) {
            for (int k = 0; k < m; k++) T[k] += 1e-12;
            for (int j = 0; j < m; j++) for (int k = 0; k < m; k++) {
                double q = Q[j][k], all = reach(T, Q, j), a = bl[co(j)] - c[co(j)] - all - 1e-14, b = bh[co(j)] - c[co(j)] + all + 1e-14; if (a > 0 || b < 0) return false; if (Math.abs(q) < 0.05) continue;
                a += Math.abs(q) * T[k]; b -= Math.abs(q) * T[k]; double l = Math.max(-T[k], Math.min(a / q, b / q) - 1e-12), h = Math.min(T[k], Math.max(a / q, b / q) + 1e-12); if (l > h) return false; if (h - l > 1.8 * T[k]) continue;
                double t = 0.5 * (l + h); T[k] = Math.max(h - t, t - l) * (1 + W) + 1e-12; for (int i = 0; i < m; i++) c[co(i)] += Q[i][k] * t;
            }
            return true;
        }
        /** how far the slanted box reaches from its centre in unknown j */
        double reach(double[] T, double[][] Q, int j) { double s = 0; for (int k = 0; k < m; k++) s += Math.abs(Q[j][k]) * T[k]; return s * (1 + W); }
        /** the box lies in the cube of radius RHO (and a bit less) around u */
        boolean inside(double[] c, double[] T, double[][] Q, double[] u) { for (int j = 0; j < m; j++) if (!(Math.abs(c[co(j)] - u[co(j)]) + reach(T, Q, j) < RHO * (1 - 1e-6))) return false; return true; }
    }

    // ------------------------------------------------------------------ start boxes: strip sequences (Lemma 10), and pieces of work
    static ArrayList<int[]> sequences() { ArrayList<int[]> out = new ArrayList<>(); rec(new int[n], 1, 0, out); return out; }
    static void rec(int[] s, int i, int from, ArrayList<int[]> out) { if (i == n) { out.add(s.clone()); return; } for (int k = from; k < STRIPS; k++) { s[i] = k; rec(s, i + 1, k, out); } }
    static float cutAt(int k) { return k == 0 ? -Rhi : k == STRIPS ? Rhi : -Rhi + 2 * Rhi * k / STRIPS; }
    static void startBox(int[] s, float[] lo, float[] hi) {
        lo[0] = Rlo; hi[0] = Rhi; lo[1] = hi[1] = 0;
        for (int i = 1; i < n; i++) { lo[2 * i] = cutAt(s[i]); hi[2 * i] = cutAt(s[i] + 1); lo[2 * i + 1] = -Rhi; hi[2 * i + 1] = Rhi; }
    }
    static boolean[] sameStrip(int[] s) { boolean[] b = new boolean[n]; for (int i = 2; i < n; i++) b[i] = s[i] == s[i - 1]; return b; }
    static int firstOfLast(int[] s) { int a = n - 1; while (a > 1 && s[a - 1] == s[n - 1]) a--; return a; }

    /** a piece of the work: an open box of the shallow search below start box number start */
    static final class Piece {
        int start; float[] lo, hi;
        String crc() { java.util.zip.CRC32 c = new java.util.zip.CRC32(); java.nio.ByteBuffer b = java.nio.ByteBuffer.allocate(4 + 8 * N); b.putInt(start); for (float x : lo) b.putFloat(x); for (float x : hi) b.putFloat(x); c.update(b.array()); return String.format("%08x", c.getValue()); }
    }
    static ArrayList<int[]> seq; static ArrayList<Piece> pieces; static long above;
    /** all start boxes searched down to the given depth; the open boxes there, in a fixed order */
    static void makePieces(int depth) {
        pieces = new ArrayList<>(); seq = sequences(); Tree w = new Tree(); w.front = new ArrayList<>(); w.depth = depth; float[] lo = new float[N], hi = new float[N];
        for (int k = 0; k < seq.size(); k++) { int[] s = seq.get(k); startBox(s, lo, hi); w.front.clear(); w.run(lo, hi, sameStrip(s), firstOfLast(s)); for (float[] f : w.front) { Piece p = new Piece(); p.start = k; p.lo = Arrays.copyOf(f, N); p.hi = Arrays.copyOfRange(f, N, 2 * N); pieces.add(p); } }
        above = w.boxes; SCO = SCO2; POW = POW2; FLAT = FLAT2;      // from here on for Tree2
    }
    /** searches piece id completely; the result line of the ledger: id, box, boxes, discarded by first stage, by the test, small boxes, | solution | solution ... */
    static String work(Tree w, int id) {
        Piece p = pieces.get(id); int[] s = seq.get(p.start); long b = w.boxes, a = w.exclA, t = w.exclB, h = w.hand; w.fin.sol.clear(); w.fin.undecided.clear();
        w.run(p.lo, p.hi, sameStrip(s), firstOfLast(s)); return line(w, id, p, b, a, t, h);
    }
    static String line(Tree w, int id, Piece p, long b, long a, long t, long h) {
        StringBuilder q = new StringBuilder("P " + id + " " + p.crc() + " " + (w.boxes - b) + " " + (w.exclA - a) + " " + (w.exclB - t) + " " + (w.hand - h));
        for (double[] u : w.fin.sol) { q.append(" |"); for (int k = 0; k < N - 1; k++) q.append(' ').append(u[Fin.co(k)]); }
        for (double[] u : w.fin.undecided) { q.append(" UNDECIDED"); for (double x : u) q.append(' ').append(x); }
        return q.append(" .").toString();
    }

    /** all pieces for the GPU program: a text line (header), then for each piece start number of its strip sequence, first body of the last strip, bits "same strip as the body before", box (little endian) */
    static void dump(int depth, String file) throws Exception {
        String head = header(depth); makePieces(depth); java.nio.ByteBuffer b = java.nio.ByteBuffer.allocate(pieces.size() * (12 + 8 * N)).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        for (Piece p : pieces) { int[] s = seq.get(p.start); boolean[] e = sameStrip(s); int m = 0; for (int i = 0; i < n; i++) if (e[i]) m |= 1 << i; b.putInt(p.start); b.putInt(firstOfLast(s)); b.putInt(m); for (float x : p.lo) b.putFloat(x); for (float x : p.hi) b.putFloat(x); }
        try (FileOutputStream o = new FileOutputStream(file)) { o.write((head + "\nM=" + Float.floatToRawIntBits(M) + " above=" + above + "\n").getBytes(StandardCharsets.US_ASCII)); o.write(b.array()); }
        System.out.print(pieces.size() + " pieces, " + above + " boxes above them, Rlo " + Rlo + " Rhi " + Rhi + " M " + M + "\n"); System.out.flush();
    }
    /** the end of the search for the GPU program: standard input = for each finished piece five ints (number, boxes, discarded by first stage, by the test, small boxes) and the small boxes (lo, hi); output = its line of the ledger */
    static void serve(int depth, String file, int threads) throws Exception {
        dump(depth, file); DataInputStream in = new DataInputStream(new BufferedInputStream(System.in, 1 << 16)); java.util.concurrent.ExecutorService pool = java.util.concurrent.Executors.newFixedThreadPool(threads); ThreadLocal<Tree2> tree = ThreadLocal.withInitial(Tree2::new);
        while (true) {
            byte[] h = new byte[20]; try { in.readFully(h); } catch (EOFException e) { break; }
            java.nio.ByteBuffer b = java.nio.ByteBuffer.wrap(h).order(java.nio.ByteOrder.LITTLE_ENDIAN); int id = b.getInt(), boxes = b.getInt(), first = b.getInt(), test = b.getInt(), small = b.getInt(); byte[] d = new byte[small * 8 * N]; in.readFully(d);
            java.nio.FloatBuffer f = java.nio.ByteBuffer.wrap(d).order(java.nio.ByteOrder.LITTLE_ENDIAN).asFloatBuffer(); float[][] box = new float[small][2 * N]; for (float[] x : box) f.get(x);
            pool.execute(() -> { Tree2 w = tree.get(); w.boxes = boxes; w.exclA = first; w.exclB = test; w.hand = small; w.fin.sol.clear(); w.fin.undecided.clear(); w.ends.clear(); w.ends.addAll(Arrays.asList(box)); w.finishAll(); String s = line(w, id, pieces.get(id), 0, 0, 0, 0) + "\n"; synchronized (tree) { System.out.print(s); System.out.flush(); } });
        }
        pool.shutdown(); pool.awaitTermination(9, java.util.concurrent.TimeUnit.DAYS);
    }

    // ------------------------------------------------------------------ commands
    public static void main(String[] arg) throws Exception {
        for (String s : arg) if (s.contains("=")) opt.put(s.substring(0, s.indexOf('=')), s.substring(s.indexOf('=') + 1));
        settings(); init(Integer.parseInt(arg[1])); int threads = (int) o("threads", 3), depth = (int) o("depth", n);
        switch (arg[0]) {
            case "pieces": System.out.println(header(depth)); System.out.println("Rlo " + new BigDecimal(Rlo) + "\nRhi " + new BigDecimal(Rhi) + "\nM " + new BigDecimal(M)); for (double z : line) System.out.println("z " + new BigDecimal(z)); for (int k = 0; k <= STRIPS; k++) System.out.println("cut " + new BigDecimal(cutAt(k)));
                makePieces(depth); System.out.println("above " + above); for (int i = 0; i < pieces.size(); i++) System.out.println("p " + i + " " + pieces.get(i).crc()); break;
            case "sample": sample(threads, depth, (int) o("count", 300), (long) o("seed", 1)); break;
            case "run": run(threads, depth, opt.get("file"), o("seconds", 1e18), (int) o("part", 0), (int) o("parts", 1)); break;
            case "replay": makePieces(depth); Tree w = new Tree2(); for (String s : opt.get("ids").split(",")) System.out.println(work(w, Integer.parseInt(s)) + (o("chk", 0) == 1 ? " " + ((Tree2) w).chk : "")); break;
            case "dump": dump(depth, opt.get("file")); break;
            case "serve": serve(depth, opt.get("file"), threads); break;
            default: throw new IllegalArgumentException(arg[0]);
        }
    }
    /** everything that determines the tree: problem, settings, and the program itself (hash of its class files) */
    static String header(int depth) throws Exception {
        java.security.MessageDigest md = java.security.MessageDigest.getInstance("SHA-256"); for (String s : new String[]{"Cci", "Cci$Kern", "Cci$Tree", "Cci$Tree2", "Cci$Fin", "Cci$Piece"}) try (InputStream in = ClassLoader.getSystemResourceAsStream(s + ".class")) { md.update(in.readAllBytes()); }
        StringBuilder q = new StringBuilder("H n=" + n + " depth=" + depth + " strips=" + STRIPS + " maxit=" + MAXIT + " stop=" + STOP + " stopg=" + STOPG + " stopr=" + STOPR + " first=" + FIRST + " left=" + LEFT + " kappa=" + KAPPA + " reg=" + REG + " cap=" + CAP + " flat=" + FLAT + " vol=" + VOL + " sco=" + SCO + " pow=" + POW + " rel=" + REL + " cut=" + CUT + " damp=" + DAMP + " cand=" + CAND + " sco2=" + SCO2 + " pow2=" + POW2 + " flat2=" + FLAT2 + " small=" + SMALL + " program="); for (byte b : md.digest()) q.append(String.format("%02x", b)); return q.toString();
    }
    static Tree[] parallel(int threads, java.util.function.Consumer<Tree> job) throws Exception {
        Thread[] th = new Thread[threads]; Tree[] T = new Tree[threads]; AtomicReference<Throwable> err = new AtomicReference<>();
        for (int t = 0; t < threads; t++) { Tree w = T[t] = new Tree2(); (th[t] = new Thread(() -> { try { job.accept(w); } catch (Throwable e) { err.set(e); e.printStackTrace(System.out); } })).start(); }
        for (Thread x : th) x.join(); if (err.get() != null) throw new Exception("a worker failed", err.get()); return T;
    }
    static long cpu() { return java.lang.management.ManagementFactory.getThreadMXBean().getCurrentThreadCpuTime(); }
    /** size of the whole tree and processor time for it, from a systematic random sample of the pieces (all of them if count is large) */
    static void sample(int threads, int depth, int count, long seed) throws Exception {
        makePieces(depth); int F = pieces.size(), m = Math.min(count, F); double[] bx = new double[m], tm = new double[m]; Random r = new Random(seed); double off = 0.001 + 0.998 * r.nextDouble();
        ArrayList<Integer> order = new ArrayList<>(); for (int i = 0; i < m; i++) order.add(i); Collections.shuffle(order, r);
        AtomicInteger next = new AtomicInteger(); long t0 = System.nanoTime(); TreeMap<String, Integer> found = new TreeMap<>();
        Tree[] T = parallel(threads, w -> { for (int k; (k = next.getAndIncrement()) < m; ) {
            int i = order.get(k); long b0 = w.boxes, n0 = cpu(); work(w, (int) ((i + off) / m * F)); bx[i] = w.boxes - b0; tm[i] = (cpu() - n0) / 1e9;
            synchronized (found) { for (double[] u : w.fin.sol) { double q = 0; for (int p = 0; p < P; p++) q += 1 / Math.hypot(u[2 * I[p]] - u[2 * J[p]], u[2 * I[p] + 1] - u[2 * J[p] + 1]); found.merge(String.format("%.7f", q), 1, Integer::sum); } if (!w.fin.undecided.isEmpty()) found.merge("UNDECIDED", 1, Integer::sum); }
        } });
        double mb = 0, vb = 0, mt = 0, vt = 0, top = 0; for (int i = 0; i < m; i++) { mb += bx[i] / m; mt += tm[i] / m; top = Math.max(top, bx[i]); } for (int i = 0; i < m; i++) { vb += (bx[i] - mb) * (bx[i] - mb); vt += (tm[i] - mt) * (tm[i] - mt); }
        double sb = Math.sqrt(vb / m / Math.max(1, m - 1)), st = Math.sqrt(vt / m / Math.max(1, m - 1)); long ev = 0, bi = 0, b = 0, hd = 0, a = 0, x = 0; for (Tree w : T) { ev += w.evals; bi += w.batchIts; b += w.boxes; hd += w.hand; a += w.exclA; x += w.exclB; }
        System.out.printf("n=%d %s | %d pieces (%d boxes above them), %d sampled in %.1f s | whole tree %.7g +- %.2g boxes, %.4g +- %.2g thread hours | %.0f boxes/s/thread, %.2f evaluations/box, lanes %.0f%%, first stage %.1f%%, test %.1f%%, largest %.0f, small %d%n",
            n, opt, F, above, m, (System.nanoTime() - t0) / 1e9, above + mb * F, sb * F, mt * F / 3600, st * F / 3600, mb / mt, ev / (double) b, 100.0 * ev / (8.0 * bi), 100.0 * a / b, 100.0 * x / b, top, hd);
        System.out.println("   " + found.size() + " values of sum 1/r (and how many cubes): " + found);
    }
    /** computes all pieces that the ledger does not contain yet, in a random order (so that the progress is even) */
    static void run(int threads, int depth, String file, double seconds, int part, int parts) throws Exception {
        String head = header(depth); makePieces(depth); int F = pieces.size(); boolean[] done = new boolean[F]; int have = 0; long good = 0; File f = new File(file);
        if (f.exists()) try (BufferedReader r = new BufferedReader(new InputStreamReader(new FileInputStream(f), StandardCharsets.US_ASCII))) {
            // a last line without its final " ." was cut off by a crash and is removed; everything else must be in order
            String s = r.readLine(); if (s != null) { if (!s.equals(head)) throw new IOException("the ledger belongs to another program or other settings:\n" + s + "\n" + head); good = s.length() + 1; }
            while ((s = r.readLine()) != null) { if (!s.endsWith(" .")) { if (r.readLine() != null) throw new IOException("damaged ledger"); break; } int id = Integer.parseInt(s.split(" ")[1]); if (done[id]) throw new IOException("piece " + id + " twice"); done[id] = true; have++; good += s.length() + 1; }
        }
        ArrayList<Integer> todo = new ArrayList<>(); for (int i = 0; i < F; i++) if (!done[i] && i % parts == part) todo.add(i); Collections.shuffle(todo, new Random(1)); int all = have + todo.size();
        try (RandomAccessFile out = new RandomAccessFile(f, "rw")) {
            if (good == 0) { out.setLength(0); out.write((head + "\n").getBytes(StandardCharsets.US_ASCII)); } else { out.setLength(good); out.seek(good - 1); out.write('\n'); }
            System.out.println(new Date() + "  " + F + " pieces, " + all + " in this part, " + have + " already done"); AtomicInteger next = new AtomicInteger(), ready = new AtomicInteger(have); long t0 = System.nanoTime(); long[] tick = {t0, 0};
            parallel(threads, w -> { for (int k; (System.nanoTime() - t0) / 1e9 < seconds && (k = next.getAndIncrement()) < todo.size(); ) {
                long b0 = w.boxes; byte[] s = (work(w, todo.get(k)) + "\n").getBytes(StandardCharsets.US_ASCII);
                synchronized (out) {
                    try { out.write(s); } catch (IOException e) { throw new UncheckedIOException(e); }
                    ready.incrementAndGet(); tick[1] += w.boxes - b0; long t = System.nanoTime(); if (t - tick[0] > 60e9) { tick[0] = t; System.out.printf("%s  %d of %d pieces, %d boxes in this run, %.0f per second%n", new Date(), ready.get(), all, tick[1], tick[1] / ((t - t0) / 1e9)); }
                }
            } });
            System.out.printf("%s  %d of %d pieces done; this run: %d boxes in %.1f s with %d threads%n", new Date(), ready.get(), all, tick[1], (System.nanoTime() - t0) / 1e9, threads);
        }
    }
}
