import java.util.*;

/** How much of the safety margins of the float part of Cci is really used?   bash run.sh n seconds [seed]
 *  Everything that Cci computes in float is computed again here in double from the same formulas (Lemmas 3', 8, 10, 12, 16, 17), without any margin.
 *  Own code, written from the lemmas; it takes from Cci only the float inputs (box, multipliers, reference forces) and the break points on the edges, which may be chosen freely.
 *    first stage   the box after contract() must contain the box that the exact rules leave
 *    circle        the crossing g of an edge must lie inside the circle:       share of the margin 2^-21 that is used
 *    node pos/force  error of the inner nodes, in units u = 2^-24              (force: times r_n^2)
 *    sum           error of S, computed from the stored floats, in units of u * mag                        (128 are available)
 *    test          S(float) <= S(exact formula):                               share of all margins of S that is used
 *    cuts          the box after tighten() must contain the box that Lemma 17 leaves */
public class Round {
    static final int L = 8; static final double u = 0x1p-24; static int n, N, P; static double M; static long bad, empty;
    static final TreeMap<String, double[]> top = new TreeMap<>();
    /** largest value so far; it must not exceed lim */
    static void max(String k, double v, double lim) { double[] t = top.computeIfAbsent(k, z -> new double[]{-1e300, 0, lim}); t[1]++; if (v > t[0]) t[0] = v; if (!(v <= lim) && bad++ < 5) System.out.println("  WRONG " + k + ": " + v + " > " + lim); }
    static double at(float[] a, int k, int l) { return a[k * L + l]; }
    static double cube(double r2) { return r2 * Math.sqrt(r2); }

    public static void main(String[] a) {
        n = Integer.parseInt(a[0]); Cci.settings(); Cci.init(n); N = 2 * n; P = Cci.P; M = Cci.M; Random r = new Random(a.length > 2 ? Long.parseLong(a[2]) : 1); double sec = Double.parseDouble(a[1]);
        Attack.r = r; Attack.n = n; Attack.N = N; Attack.P = P; Attack.m = M; Cci.Kern K = new Cci.Kern(); ArrayList<int[]> seq = Cci.sequences(); long t0 = System.nanoTime(), rounds = 0;
        while ((System.nanoTime() - t0) / 1e9 < sec) {
            if (rounds++ % 2 == 0) {                                            // boxes of every size around random configurations
                boolean[] same = new boolean[n]; for (int i = 2; i < n; i++) same[i] = r.nextInt(3) == 0; K.same = same; int f = n - 1; while (f > 1 && same[f]) f--; K.first = f;
                for (int l = 0; l < L; l++) Attack.box(Attack.config(same), -3, 0.6, K.lo, K.hi, l);
                first(K, r.nextBoolean());
            } else {                                                            // boxes of the search: from a start box down a random path
                int[] s = seq.get(r.nextInt(seq.size())); K.same = Cci.sameStrip(s); K.first = Cci.firstOfLast(s); float[] lo = new float[N], hi = new float[N]; Cci.startBox(s, lo, hi); for (int v = 0; v < N; v++) for (int l = 0; l < L; l++) { K.lo[v * L + l] = lo[v]; K.hi[v * L + l] = hi[v]; }
                for (int d = 10 + r.nextInt(120); d >= 0; d--) {
                    first(K, true); int good = -1; for (int l = 0; l < L; l++) if (K.alive[l] != 0) good = l; if (good < 0) break;
                    for (int l = 0; l < L; l++) {
                        int from = K.alive[l] != 0 ? l : good; if (from != l) { Cci.copyLane(K.lo, from, K.lo, l); Cci.copyLane(K.hi, from, K.hi, l); } if (d == 0) continue;
                        int w = 0; for (int t = 0; t < 3; t++) { int v = r.nextInt(N); if (K.hi[v * L + l] - K.lo[v * L + l] > K.hi[w * L + l] - K.lo[w * L + l]) w = v; }
                        float mid = 0.51f * K.lo[w * L + l] + 0.49f * K.hi[w * L + l]; if (r.nextBoolean()) K.hi[w * L + l] = mid; else K.lo[w * L + l] = mid;
                    }
                }
            }
            test(K, r);
        }
        System.out.println("n=" + n + ": " + rounds + " rounds of 8 boxes, " + empty + " boxes with an empty rectangle skipped"); for (String k : top.keySet()) { double[] t = top.get(k); System.out.printf("  %-34s %,14.0f cases, largest %.4g, allowed %.4g%n", k, t[1], t[0], t[2]); }
        System.out.println(bad == 0 ? "all right" : bad + " WRONG"); System.exit(bad == 0 ? 0 : 1);
    }

    // ---------------------------------------------------------------- first stage
    static double up(double x0, double x1, double s0, double s1) {
        if (x1 < 0) return Math.max(x0 / cube(x0 * x0 + s1), x1 / cube(x1 * x1 + s1));
        double t = Math.min(x1, Math.max(Math.max(Math.max(0, x0), Math.sqrt(Math.max(0, M - s0))), Math.sqrt(s0 / 2))); return t / cube(Math.max(M, t * t + s0));
    }
    /** the rules of the first stage in double, without margins; false: no solution */
    static boolean exact(double[] lo, double[] hi, boolean[] same, int first) {
        double R = hi[0];
        for (int i = 1; i < n; i++) {
            int x = 2 * i, y = x + 1; double ax = Math.max(0, Math.max(lo[x], -hi[x])), ay = Math.max(0, Math.max(lo[y], -hi[y])), qx = R * R - ay * ay, qy = R * R - ax * ax; if (qx < 0 || qy < 0) return false;
            qx = Math.sqrt(qx); qy = Math.sqrt(qy); lo[x] = Math.max(lo[x], -qx); hi[x] = Math.min(hi[x], qx); lo[y] = Math.max(lo[y], -qy); hi[y] = Math.min(hi[y], qy); lo[0] = Math.max(lo[0], Math.sqrt(ax * ax + ay * ay));
        }
        for (int i = 2; i < n; i++) if (same[i]) lo[2 * i + 1] = Math.max(lo[2 * i + 1], lo[2 * i - 1]);
        for (int i = n - 1; i > 1; i--) if (same[i]) hi[2 * i - 1] = Math.min(hi[2 * i - 1], hi[2 * i + 1]);
        int a = 2 * first + 1, e = N - 1; lo[e] = Math.max(Math.max(lo[e], 0), -hi[a]); lo[a] = Math.max(lo[a], -hi[e]);
        for (int q = 0; q < 2; q++) { double sl = 0, sh = 0; for (int i = 0; i < n; i++) { sl += lo[2 * i + q]; sh += hi[2 * i + q]; } for (int i = q; i < n; i++) { int w = 2 * i + q; double l = lo[w], h = hi[w]; lo[w] = Math.max(l, h - sh); hi[w] = Math.min(h, l - sl); } }
        double[] FL = new double[N], FH = new double[N];
        for (int p = 0; p < P; p++) {
            int i = Cci.I[p], j = Cci.J[p]; double[] d0 = new double[2], d1 = new double[2]; for (int q = 0; q < 2; q++) { d0[q] = lo[2 * i + q] - hi[2 * j + q]; d1[q] = hi[2 * i + q] - lo[2 * j + q]; }
            boolean strip = j >= 1; for (int k = j + 1; k <= i; k++) strip &= same[k]; if (strip) d0[1] = Math.max(d0[1], 0);
            for (int q = 0; q < 2; q++) { double g = M - Math.max(d0[1 - q] * d0[1 - q], d1[1 - q] * d1[1 - q]); if (g > 0) { g = Math.sqrt(g); boolean neg = d1[q] < g, pos = d0[q] > -g; if (neg) d1[q] = Math.min(d1[q], -g); if (pos) d0[q] = Math.max(d0[q], g); } }
            if (d0[0] > d1[0] || d0[1] > d1[1]) return false;
            for (int q = 0; q < 2; q++) { int x = 2 * i + q, y = 2 * j + q; double li = lo[x], hx = hi[x], lj = lo[y], hj = hi[y]; lo[x] = Math.max(li, lj + d0[q]); hi[x] = Math.min(hx, hj + d1[q]); lo[y] = Math.max(lj, li - d1[q]); hi[y] = Math.min(hj, hx - d0[q]); }
            double[] s0 = new double[2], s1 = new double[2]; for (int q = 0; q < 2; q++) { double o = Math.max(0, Math.max(d0[q], -d1[q])); s0[q] = o * o; s1[q] = Math.max(d0[q] * d0[q], d1[q] * d1[q]); } if (s1[0] + s1[1] < M) return false;
            for (int q = 0; q < 2; q++) { double h = up(d0[q], d1[q], s0[1 - q], s1[1 - q]), l = -up(-d1[q], -d0[q], s0[1 - q], s1[1 - q]); FL[2 * i + q] += l; FH[2 * i + q] += h; FL[2 * j + q] -= h; FH[2 * j + q] -= l; }
        }
        for (int w = 0; w < N; w++) { lo[w] = Math.max(lo[w], FL[w]); hi[w] = Math.min(hi[w], FH[w]); if (lo[w] > hi[w]) return false; }
        return true;
    }
    static void first(Cci.Kern K, boolean keep) {
        float[] lo = K.lo.clone(), hi = K.hi.clone(); K.contract();
        for (int l = 0; l < L; l++) {
            double[] a = new double[N], b = new double[N]; for (int v = 0; v < N; v++) { a[v] = lo[v * L + l]; b[v] = hi[v * L + l]; } if (!exact(a, b, K.same, K.first)) continue;
            max("first stage: solution box lost", K.alive[l] == 0 ? 1 : 0, 0); double w = -1; for (int v = 0; v < N; v++) if (v != 1) w = Math.max(w, Math.max(K.lo[v * L + l] - a[v], b[v] - K.hi[v * L + l])); max("first stage: sticks out by", w, 0);
        }
        for (int l = 0; l < L; l++) if (!keep || K.alive[l] == 0) { Cci.copyLane(lo, l, K.lo, l); Cci.copyLane(hi, l, K.hi, l); }      // a discarded box has no meaningful sides
    }

    // ---------------------------------------------------------------- the test
    static float mid(float s, float t, float YY) { float a = inv(s, YY), b = inv(t, YY); return Math.fma(t - s, Math.fma(b / (a + b), 0.5f, 0.25f), s); }      // the same floats as in Cci: break points
    static float inv(float t, float YY) { return 1f / (float) Math.sqrt(Math.fma(t, t, YY)); }

    static void test(Cci.Kern K, Random r) {
        K.geometry(); Arrays.fill(K.lam, 0); Arrays.fill(K.bet, 0); Arrays.fill(K.lamG, 0); Arrays.fill(K.betG, 0); Arrays.fill(K.newt, 1); Arrays.fill(K.slope, 0); Arrays.fill(K.drop, 0);
        for (int l = 0; l < L; l += 2) { double s = Math.pow(10, 3 * r.nextDouble() - 1); for (int v = 0; v < N; v++) K.lam[v * L + l] = (float) (s * r.nextGaussian()); for (int p = 0; p < P; p++) { double[] q = Attack.slope(K, p, l); for (int e = 0; e < 2; e++) K.bet[(2 * p + e) * L + l] = (float) (q[e] * (0.7 + 0.6 * r.nextDouble())); } }
        for (int it = 0; it < 5; it++) {
            K.evaluate(); System.arraycopy(K.lo, 0, K.nlo, 0, K.lo.length); System.arraycopy(K.hi, 0, K.nhi, 0, K.hi.length); K.tighten();
            for (int l = 0; l < L; l++) lane(K, l, it == 0);
            K.factor(); K.update();
        }
    }
    static void lane(Cci.Kern K, int l, boolean nodes) {
        for (int p = 0; p < P; p++) if (at(K.rec, 8 * p, l) > at(K.rec, 8 * p + 1, l) || at(K.rec, 8 * p + 2, l) > at(K.rec, 8 * p + 3, l)) { empty++; return; }      // no solution in this box: every answer is right
        double S = 0, sum = 0, mag = 0, extra = 0; double[] g = new double[N], lam = new double[N]; for (int v = 0; v < N; v++) { g[v] = lam[v] = at(K.lam, v, l); S += lam[v] * at(K.c, v, l); }
        double stored = 0; for (int v = 0; v < N; v++) { stored += lam[v] * at(K.r0, v, l); mag += Math.abs(lam[v]) * at(K.ma, v, l); }
        boolean huge = false;
        for (int p = 0; p < P; p++) {
            int i = Cci.I[p], j = Cci.J[p]; double[] al = {lam[2 * i] - lam[2 * j], lam[2 * i + 1] - lam[2 * j + 1]}, be = {at(K.bet, 2 * p, l), at(K.bet, 2 * p + 1, l)}, pi = {at(K.c, 2 * i, l) - at(K.c, 2 * j, l), at(K.c, 2 * i + 1, l) - at(K.c, 2 * j + 1, l)};
            for (int q = 0; q < 2; q++) { g[2 * i + q] -= be[q]; g[2 * j + q] += be[q]; } double A = Math.hypot(al[0], al[1]), B = Math.abs(be[0]) + Math.abs(be[1]);
            // sums from the stored floats
            double t = -1e30; for (int q = 0; q < K.cnt[p]; q++) { int o = p * Cci.W4 + 4 * q; t = Math.max(t, al[0] * at(K.nd, o + 2, l) + al[1] * at(K.nd, o + 3, l) - be[0] * at(K.nd, o, l) - be[1] * at(K.nd, o + 1, l)); }
            double c = al[0] * at(K.ref, 2 * p, l) + al[1] * at(K.ref, 2 * p + 1, l), pst = be[0] * at(K.rec, 8 * p + 4, l) + be[1] * at(K.rec, 8 * p + 5, l), rho = at(K.rho, p, l), bnd = at(K.bound, p, l);
            if (K.arc[p]) t = Math.max(t, bnd - rho * A * (1 + 16 * u));         // the value for the circle is checked by "test" below, not here
            sum += t + rho * A; mag += Math.abs(t) + rho * A + 4 * B;
            // the exact formula
            double[] w = pair(K, p, l, al, be, nodes); S -= w[0] + be[0] * pi[0] + be[1] * pi[1]; extra += w[1]; huge |= rho * A > 1e20;
        }
        if (huge) return; double hg = 0; for (int v = 0; v < N; v++) if (v != 1) hg += at(K.h, v, l) * Math.abs(g[v]); mag += hg; double Sv = K.Sv[l], all = mag * 128 * u + 1e-6;
        max("sum: units of u*mag", Math.abs(Sv + all - (stored - hg - sum)) / (mag * u + 1e-300) - (mag < 1 ? 1e-6 / (mag * u + 1e-300) : 0), 128);
        double Sx = S; for (int v = 0; v < N; v++) if (v != 1) Sx -= Math.max(at(K.hi, v, l) - at(K.c, v, l), at(K.c, v, l) - at(K.lo, v, l)) * Math.abs(g[v]);
        max("test: share of the margin", 1 - (Sx - Sv) / (all + extra), 1);
        if (Sx > 0) return;                                                     // no solution in the box, any cut is right
        for (int v = 0; v < N; v++) if (v != 1 && g[v] != 0) { double lo = at(K.lo, v, l), hi = at(K.hi, v, l), d = -Sx / Math.abs(g[v]); max("cuts: stick out by", g[v] > 0 ? Math.min(hi, lo + d) - at(K.nhi, v, l) : at(K.nlo, v, l) - Math.max(lo, hi - d), 0); }
    }
    /** exact value of the bound of Lemma 16 for one pair: { max over the needed nodes + remainder, the part of rho*|alpha| that is only there for rounding } */
    static double[] pair(Cci.Kern K, int p, int l, double[] al, double[] be, boolean nodes) {
        int q8 = 8 * p, base = p * Cci.W4; double A = Math.hypot(al[0], al[1]), best = -1e300, rem = 0; float[] rec = new float[4]; for (int e = 0; e < 4; e++) rec[e] = K.rec[(q8 + e) * L + l]; float Mf = Cci.M; int kk = K.arc[p] ? 0 : (K.cnt[p] - 4) / 8;
        double[] fr = {at(K.ref, 2 * p, l), at(K.ref, 2 * p + 1, l)}, ps = {at(K.rec, q8 + 4, l), at(K.rec, q8 + 5, l)}; int o = base + 16;
        boolean[] gap = new boolean[4]; if (K.arc[p]) for (int e = 0; e < 4; e++) for (int m = 0; m < L; m++) { float[] c = cross(K, q8, e, m); gap[e] |= c != null && c.length == 4; }
        if (K.arc[p]) o = base;
        for (int e = 0; e < 4; e++) {
            int ver = e >> 1; float Y = rec[Cci.Kern.RY[e]], YY = Y * Y; float[] b; int[][] piece;
            if (!K.arc[p]) {
                b = new float[kk + 1]; b[0] = rec[Cci.Kern.RA[e]]; b[kk] = rec[Cci.Kern.RB[e]]; if (kk > 1) b[kk / 2] = mid(b[0], b[kk], YY); if (kk > 2) { b[1] = mid(b[0], b[2], YY); b[3] = mid(b[2], b[4], YY); }
                piece = new int[kk][]; for (int k = 0; k < kk; k++) piece[k] = new int[]{k, k + 1, o + 8 * k}; o += 8 * kk;
            } else {
                float[] c = cross(K, q8, e, l); int at = o + (gap[e] ? 16 : 8); o = at + 32; if (c == null) continue; b = new float[6]; b[0] = c[0]; b[5] = c[c.length - 1]; float m = mid(b[0], b[5], YY); b[2] = c.length == 4 ? c[1] : m; b[3] = c.length == 4 ? c[2] : m; b[1] = mid(b[0], b[2], YY); b[4] = mid(b[3], b[5], YY);
                piece = new int[][]{{0, 1, at}, {1, 2, at + 8}, {3, 4, at + 16}, {4, 5, at + 24}};
                if (c.length == 4 || b[0] < 0 && c.length == 3 || b[5] > 0 && c.length == 3) { double d = M - (double) Y * Y, x = c[1]; max("circle: share of 2^-21 used", 1 - (d - x * x) * 0x1p21, 1); }
            }
            for (float x : b) best = Math.max(best, value(al, be, x, Y, ver, 1 / cube((double) x * x + (double) Y * Y)));
            for (int[] z : piece) {
                double s = b[z[0]], t = b[z[1]], y = Y, w = t - s, rs = s * s + y * y, rt = t * t + y * y, cl = Math.max(0, Math.max(s, -t)), rn = cl * cl + y * y; float wf = b[z[1]] - b[z[0]], cf = Math.max(0, Math.max(b[z[0]], -b[z[1]])); boolean no = wf * wf > Math.fma(cf, cf, YY);      // the same float decision as in Cci: piece too long, remainder 10^30
                if (no) { if (A > 0) return new double[]{1e30, 0}; continue; } max("piece in use: w^2/r_n^2 - 1 in u", (w * w / rn - 1) / u, 16);
                double W1 = rs + 2 * w * s / 3, W2 = rt - 2 * w * t / 3, x1 = s + w / 3 * rs / W1, x2 = t - w / 3 * rt / W2, qs = Math.sqrt(rs), qt = Math.sqrt(rt), E1a = (s / qs + w / 3 * y * y / (rs * qs)) / W1, E1b = (y / qs - w / 3 * s * y / (rs * qs)) / W1, E2a = (t / qt - w / 3 * y * y / (rt * qt)) / W2, E2b = (y / qt + w / 3 * t * y / (rt * qt)) / W2;
                best = Math.max(best, Math.max(al[ver] * E1a + al[1 - ver] * E1b - be[ver] * x1 - be[1 - ver] * y, al[ver] * E2a + al[1 - ver] * E2b - be[ver] * x2 - be[1 - ver] * y)); rem = Math.max(rem, 10 / 384.0 * w * w * w * w / (rn * rn * rn));
                if (nodes) for (int k = 0; k < 2; k++) {
                    int f = z[2] + 4 * k; double x = k == 0 ? x1 : x2, Ea = k == 0 ? E1a : E2a, Eb = k == 0 ? E1b : E2b;
                    max("node position: units of u", Math.max(Math.abs(at(K.nd, f + ver, l) - (x - ps[ver])), Math.abs(at(K.nd, f + 1 - ver, l) - (y - ps[1 - ver]))) / u, 512 - 51 - 58);
                    max("node force * r_n^2: units of u", Math.hypot(at(K.nd, f + 2 + ver, l) - (Ea - fr[ver]), at(K.nd, f + 3 - ver, l) - (Eb - fr[1 - ver])) / (1 / rn + 1 / Math.max(M, ps[0] * ps[0] + ps[1] * ps[1])) / u, 128);
                }
            }
        }
        if (K.arc[p]) { double rm = Math.sqrt(M), gx = al[0] / (M * rm) - be[0], gy = al[1] / (M * rm) - be[1], gl = Math.hypot(gx, gy), x = gx * rm / gl, y = gy * rm / gl; if (gl > 0 && x >= rec[0] && x <= rec[1] && y >= rec[2] && y <= rec[3]) best = Math.max(best, rm * gl); }
        return new double[]{best + rem * A, Math.max(0, at(K.rho, p, l) - rem) * A};
    }
    static double value(double[] al, double[] be, double x, double y, int ver, double i3) { return al[ver] * x * i3 + al[1 - ver] * y * i3 - be[ver] * x - be[1 - ver] * y; }
    /** parts of edge e outside the circle, with the floats of Cci: {a, b}, or {a, -g, b} / {a, g, b} if one end is the circle, or {a, -g, g, b}; null if nothing is outside */
    static float[] cross(Cci.Kern K, int q8, int e, int l) {
        float a = K.rec[(q8 + Cci.Kern.RA[e]) * L + l], b = K.rec[(q8 + Cci.Kern.RB[e]) * L + l], Y = K.rec[(q8 + Cci.Kern.RY[e]) * L + l], d = Cci.M - Y * Y - 0x1p-21f; if (!(d > 0)) return new float[]{a, b}; float g = (float) Math.sqrt(d);
        if (a <= -g && b >= g) return new float[]{a, -g, g, b}; float a1 = a > -g ? Math.max(a, g) : a, b1 = b < g ? Math.min(b, -g) : b; if (a1 > b1) return null;
        return a1 == g || b1 == -g ? new float[]{a1, a1 == g ? g : -g, b1} : new float[]{a1, b1};
    }
}
