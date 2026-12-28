import java.util.*;
import jdk.incubator.vector.FloatVector;

/** Tests of the bounds in Cci against points computed in double precision (exit code 1 if anything is wrong).
 *  Attack points n seconds [seed=..]: random boxes, random and optimised multipliers.
 *     pairs   bound of every pair against the largest value found on its region K_p
 *     remainder  the remainder of Lemma 16 for edges with one piece, against its formula
 *     test    S (Lemma 12) against lambda.F(x) at points x of the box, found by descent
 *     cuts    Lemma 17 against points of the box with lambda.F(x) <= 0 (the proof covers all of them, not only solutions)
 *     forces  force range x/r^3 of the first stage (Lemma 3') against the largest value found on the rectangle
 *     end     the two operations of the end of the search (cut with the original box, Newton step of Lemma 18): any point x becomes a solution if F(x) is subtracted from F, and it must not get lost
 *  Attack keep n seconds [seed=..]: known solutions (found here by Newton's method from random starts) in random boxes.
 *     first stage, test and cuts must keep the solution, and the complete search of a box must find it. */
public class Attack {
    static final int L = 8; static Random r; static int n, N, P; static double m;
    static final TreeMap<String, long[]> count = new TreeMap<>(); static final TreeMap<String, Double> sharp = new TreeMap<>(); static int shown;
    /** one comparison: true value v must be <= bound b; scale only for the statistics of how sharp the test is */
    static void check(String what, double v, double b, double scale) {
        long[] c = count.computeIfAbsent(what, z -> new long[2]); c[0]++; double gap = (b - v) / scale; sharp.merge(what, gap, Math::min);
        if (!(v <= b)) { c[1]++; if (shown++ < 5) System.out.println("  WRONG " + what + ": value " + v + " bound " + b); }
    }
    static double U(double a, double b) { return a + (b - a) * r.nextDouble(); }

    public static void main(String[] a) {
        for (String s : a) if (s.contains("=")) Cci.opt.put(s.substring(0, s.indexOf('=')), s.substring(s.indexOf('=') + 1));
        Cci.settings(); Cci.init(n = Integer.parseInt(a[1])); N = 2 * n; P = Cci.P; m = Cci.M; r = new Random((long) Cci.o("seed", 1)); double sec = Double.parseDouble(a[2]);
        long t0 = System.nanoTime(); int rounds = 0; Cci.Tree T = new Cci.Tree2(); Shifted E = new Shifted(); ArrayList<double[]> sol = a[0].equals("keep") ? solutions((int) Cci.o("tries", 3000)) : null;
        while ((System.nanoTime() - t0) / 1e9 < sec) { if (sol == null) { points(T.K); for (int k = 0; k < 10; k++) end(E); } else keep(T, sol.get(r.nextInt(sol.size())), rounds % 8 == 0); rounds++; }
        long bad = 0; System.out.println("Attack " + a[0] + " n=" + n + ": " + rounds + " rounds"); for (String k : count.keySet()) { long[] c = count.get(k); bad += c[1]; System.out.printf("  %-14s %,12d comparisons, %d wrong, smallest relative gap %.2g%n", k, c[0], c[1], sharp.get(k)); }
        System.out.println(bad == 0 ? "  all right" : "  FAILED"); System.exit(bad == 0 ? 0 : 1);
    }

    /** random configuration with all distances at least sqrt(M) and, inside a strip, y in order */
    static double[] config(boolean[] same) {
        while (true) {
            double[] z = new double[N]; z[0] = U(1, 0.95 * Cci.Rhi);
            for (int i = 1; i < n; i++) for (int t = 0; t < 200; t++) {
                double q = U(0, 6.3), w = 0.9 * Cci.Rhi * Math.sqrt(r.nextDouble()); z[2 * i] = w * Math.cos(q); z[2 * i + 1] = w * Math.sin(q);
                if (r.nextInt(3) == 0) { int j = r.nextInt(i); w = Math.sqrt(m) * U(1, 1.2); z[2 * i] = z[2 * j] + w * Math.cos(q); z[2 * i + 1] = z[2 * j + 1] + w * Math.sin(q); }      // some pairs close to the circle
                boolean ok = Math.max(Math.abs(z[2 * i]), Math.abs(z[2 * i + 1])) < Cci.Rhi; for (int j = 0; j < i; j++) ok &= d2(z, i, j) >= m; if (ok) break; if (t == 199) z[1] = 1;
            }
            if (z[1] != 0) continue;
            for (int i = 1; i < n; i = i + 1) for (int k = i + 1; k < n && same[k]; k++) for (int q = k; q > i && z[2 * q + 1] < z[2 * q - 1]; q--) for (int e = 0; e < 2; e++) { double t = z[2 * q + e]; z[2 * q + e] = z[2 * q - 2 + e]; z[2 * q - 2 + e] = t; }
            if (feasible(z, same)) return z;
        }
    }
    static double d2(double[] z, int i, int j) { double x = z[2 * i] - z[2 * j], y = z[2 * i + 1] - z[2 * j + 1]; return x * x + y * y; }
    static boolean feasible(double[] z, boolean[] same) { for (int i = 1; i < n; i++) for (int j = 0; j < i; j++) if (d2(z, i, j) < m) return false; for (int i = 2; i < n; i++) if (same[i] && z[2 * i + 1] < z[2 * i - 1]) return false; return true; }
    static float down(double x) { float f = (float) x; return f > x ? Math.nextDown(f) : f; }
    static float up(double x) { float f = (float) x; return f < x ? Math.nextUp(f) : f; }
    static double[] F(double[] z) { double[] f = z.clone(); for (int p = 0; p < P; p++) { int i = 2 * Cci.I[p], j = 2 * Cci.J[p]; double x = z[i] - z[j], y = z[i + 1] - z[j + 1], r2 = x * x + y * y, i3 = 1 / (r2 * Math.sqrt(r2)); f[i] -= x * i3; f[j] += x * i3; f[i + 1] -= y * i3; f[j + 1] += y * i3; } return f; }
    static double dot(double[] a, double[] b) { double s = 0; for (int i = 0; i < a.length; i++) s += a[i] * b[i]; return s; }

    /** a box around z: overall size 10^(e0..e1), every side a random part of it, z anywhere in it, sometimes exactly on a side */
    static void box(double[] z, double e0, double e1, float[] lo, float[] hi, int l) {
        double s = Math.pow(10, U(e0, e1)); boolean cube = r.nextBoolean();
        for (int v = 0; v < N; v++) {
            double w = cube ? s : s * r.nextDouble() * r.nextDouble(), t = r.nextInt(6) == 0 ? r.nextInt(2) : r.nextDouble();
            lo[v * L + l] = v == 1 ? 0 : down(Math.max(-Cci.Rhi, z[v] - w * t)); hi[v * L + l] = v == 1 ? 0 : up(Math.min(Cci.Rhi, z[v] + w * (1 - t)));
        }
    }

    static void points(Cci.Kern K) {
        boolean[] same = new boolean[n]; for (int i = 2; i < n; i++) same[i] = r.nextInt(3) == 0; K.same = same; K.first = n - 1; double[][] z = new double[L][];
        for (int l = 0; l < L; l++) { z[l] = config(same); box(z[l], -3, 0.6, K.lo, K.hi, l); }
        float[] lo = K.lo.clone(), hi = K.hi.clone(); for (int t = 0; t < 20; t++) forces();
        K.geometry(); Arrays.fill(K.lam, 0); Arrays.fill(K.bet, 0); Arrays.fill(K.lamG, 0); Arrays.fill(K.betG, 0); Arrays.fill(K.newt, 1); Arrays.fill(K.slope, 0); Arrays.fill(K.drop, 0);
        for (int l = 0; l < L; l += 2) {                                  // half of the lanes start with random multipliers, slopes near those of the pair function
            double s = Math.pow(10, U(-1, 2.5)); for (int v = 0; v < N; v++) K.lam[v * L + l] = (float) (s * r.nextGaussian());
            for (int p = 0; p < P; p++) { double[] q = slope(K, p, l); for (int e = 0; e < 2; e++) K.bet[(2 * p + e) * L + l] = (float) (q[e] * U(0.7, 1.3)); }
        }
        for (int it = 0; it < 6; it++) {
            K.evaluate(); System.arraycopy(lo, 0, K.nlo, 0, lo.length); System.arraycopy(hi, 0, K.nhi, 0, hi.length); K.tighten();
            for (int l = 0; l < L; l++) {
                double[] lam = new double[N]; for (int v = 0; v < N; v++) lam[v] = K.lam[v * L + l];
                for (int p = r.nextInt(3); p < P; p += 3) pair(K, p, l, lam, same);
                whole(K, l, lam, z[l], same);
            }
            K.factor(); K.update();
        }
    }
    static class Shifted extends Cci.Fin { double[] f0; @Override void system(double[] c) { super.system(c); if (f0 != null) for (int k = 0; k < m; k++) F[k] -= f0[k]; } }
    static void end(Shifted f) {
        int m = f.m; double[] c = config(new boolean[n]), T = new double[m], t = new double[m], x = c.clone(), lo = new double[N], hi = new double[N]; f.f0 = null; f.system(c); double[][] Q = Cci.Fin.one(m); Cci.Fin.orthogonal(Cci.Fin.copy(f.Je), Q); double s = Math.pow(10, U(-4, -1)), w = Math.pow(10, U(-4, -0.5));
        for (int k = 0; k < m; k++) { T[k] = s * (r.nextBoolean() ? 1 : r.nextDouble()); t[k] = T[k] * (r.nextInt(3) == 0 ? 1 - 2 * r.nextInt(2) : U(-1, 1)); for (int j = 0; j < m; j++) x[Cci.Fin.co(j)] += Q[j][k] * t[k]; } if (!feasible(x, new boolean[n])) return;
        for (int v = 0; v < N; v++) { lo[v] = x[v] - w * (r.nextInt(4) == 0 ? 0 : r.nextDouble()); hi[v] = x[v] + w * (r.nextInt(4) == 0 ? 0 : r.nextDouble()); if (v == 1) lo[v] = hi[v] = 0; } f.system(x); double[] f0 = f.F.clone(); f.f0 = f0;
        for (int it = 0; it < 4; it++) {
            boolean ok = f.clip(c, T, Q, lo, hi); check("end: cut", ok ? out(c, T, Q, x) : 1, 1e-14, 1); if (!ok) return;
            int z = f.step(c, T, Q, lo, hi); check("end: step", z < 0 ? 1 : out(c, T, Q, x), 1e-14, 1); if (z < 0) return;
        }
    }
    /** how far x lies outside of the slanted box (negative: inside) */
    static double out(double[] c, double[] T, double[][] Q, double[] x) { double w = -1; for (int k = 0; k < T.length; k++) { double t = 0; for (int j = 0; j < T.length; j++) t += Q[j][k] * (x[Cci.Fin.co(j)] - c[Cci.Fin.co(j)]); w = Math.max(w, Math.abs(t) - T[k]); } return w; }
    static void forces() {
        float[][] a = new float[4][L]; double[][] y = new double[L][2];
        for (int l = 0; l < L; l++) {
            double q = U(0, 6.2832), w = r.nextBoolean() ? U(0, 6) : Math.sqrt(m) * U(0.5, 1.5), s = Math.pow(10, U(-4, 0.7)), y0 = w * Math.sin(q) - s * r.nextDouble(), y1 = w * Math.sin(q) + s * r.nextDouble(), d = Math.max(0, Math.max(y0, -y1)), e = Math.max(-y0, y1);
            a[0][l] = (float) (w * Math.cos(q) - s * r.nextDouble()); a[1][l] = Math.max(a[0][l], (float) (w * Math.cos(q) + s * r.nextDouble())); a[2][l] = (float) d * (float) d; a[3][l] = (float) e * (float) e; y[l][0] = (float) d; y[l][1] = (float) e;
        }
        FloatVector v = Cci.Kern.fhi(FloatVector.fromArray(Cci.S, a[0], 0), FloatVector.fromArray(Cci.S, a[1], 0), FloatVector.fromArray(Cci.S, a[2], 0), FloatVector.fromArray(Cci.S, a[3], 0));
        for (int l = 0; l < L; l++) {
            double best = -1e300; for (int t = 0; t < 200; t++) {
                double x = a[0][l] + (t < 4 ? t & 1 : r.nextDouble()) * ((double) a[1][l] - a[0][l]), h = t < 100 ? y[l][t >> 1 & 1] : U(y[l][0], y[l][1]); if (t >= 150) { double g = m - x * x; h = g > 0 ? Math.sqrt(g) * (1 + 1e-15) : 0; if (h < y[l][0] || h > y[l][1]) continue; }
                double r2 = x * x + h * h; if (r2 >= m) best = Math.max(best, x / (r2 * Math.sqrt(r2)));
            }
            if (best > -1e299) check("forces", best, v.lane(l) + (Math.abs(v.lane(l)) + 1) * 0x1p-18, 1);
        }
    }
    /** gradient of alpha.f at a random point of the rectangle, not too close to the origin */
    static double[] slope(Cci.Kern K, int p, int l) {
        double ax = K.lam[2 * Cci.I[p] * L + l] - K.lam[2 * Cci.J[p] * L + l], ay = K.lam[(2 * Cci.I[p] + 1) * L + l] - K.lam[(2 * Cci.J[p] + 1) * L + l], t = r.nextDouble(), s = r.nextDouble(); int q = 8 * p * L + l;
        double x = K.rec[q] * t + K.rec[q + L] * (1 - t), y = K.rec[q + 2 * L] * s + K.rec[q + 3 * L] * (1 - s), r2 = Math.max(m, x * x + y * y), i3 = Math.pow(r2, -1.5), c = 3 * (ax * x + ay * y) / r2;
        return new double[]{i3 * (ax - c * x), i3 * (ay - c * y)};
    }

    /** bound of one pair against its region: edges, circle, inside; then the best point is improved */
    static void pair(Cci.Kern K, int p, int l, double[] lam, boolean[] same) {
        int i = Cci.I[p], j = Cci.J[p]; double[] R = new double[4]; for (int e = 0; e < 2; e++) { R[2 * e] = (double) K.lo[(2 * i + e) * L + l] - K.hi[(2 * j + e) * L + l]; R[2 * e + 1] = (double) K.hi[(2 * i + e) * L + l] - K.lo[(2 * j + e) * L + l]; }
        if (j >= K.group(i)) R[2] = Math.max(0, R[2]);
        double ax = lam[2 * i] - lam[2 * j], ay = lam[2 * i + 1] - lam[2 * j + 1], bx = K.bet[2 * p * L + l], by = K.bet[(2 * p + 1) * L + l], fx = K.ref[2 * p * L + l], fy = K.ref[(2 * p + 1) * L + l];
        double px = (double) K.c[2 * i * L + l] - K.c[2 * j * L + l], py = (double) K.c[(2 * i + 1) * L + l] - K.c[(2 * j + 1) * L + l], best = -1e300, X = 0, Y = 0;
        double[] g = {ax, ay, bx, by, bx * px + by * py - ax * fx - ay * fy};
        for (int t = 0; t < 190; t++) {
            double x, y; if (t < 120) { double u = t < 8 ? t & 1 : r.nextDouble(); if (t % 4 < 2) { x = R[0] + u * (R[1] - R[0]); y = R[2 + t % 4]; } else { y = R[2] + u * (R[3] - R[2]); x = R[t % 4 - 2]; } }
            else if (t < 160) { double u = 2 * Math.PI * (t - 120 + r.nextDouble()) / 40, w = Math.sqrt(m) * (1 + 1e-15); x = w * Math.cos(u); y = w * Math.sin(u); if (x < R[0] || x > R[1] || y < R[2] || y > R[3]) continue; }
            else { x = U(R[0], R[1]); y = U(R[2], R[3]); }
            double f = val(g, x, y); if (f > best) { best = f; X = x; Y = y; }
        }
        if ((K.mask[4 * p] >> l & 1) == 1) for (int e = 0; e < 4; e++) {    // one piece per edge: the remainder itself, because the comparisons above never need it (the node values always seem to be large enough)
            double A = R[e < 2 ? 0 : 2], B = R[e < 2 ? 1 : 3], Y2 = R[e < 2 ? 2 + e : e - 2], cl = Math.max(0, Math.max(A, -B)), rn = cl * cl + Y2 * Y2; check("remainder", 10 / 384.0 * Math.pow(B - A, 4) / (rn * rn * rn), K.rho[p * L + l], 1 / m);
        }
        if (best == -1e300) return;                                       // no point of the region found
        double s = 0.03 * Math.max(R[1] - R[0], R[3] - R[2]);
        for (int t = 0; t < 120; t++) {
            double u = U(0, 6.2832), x = Math.min(R[1], Math.max(R[0], X + s * Math.cos(u))), y = Math.min(R[3], Math.max(R[2], Y + s * Math.sin(u))), r2 = x * x + y * y;
            if (r2 < m) { double w = Math.sqrt(m / r2) * (1 + 1e-15); x *= w; y *= w; if (x < R[0] || x > R[1] || y < R[2] || y > R[3]) { s *= 0.93; continue; } }
            double f = val(g, x, y); if (f > best) { best = f; X = x; Y = y; } else s *= 0.93;
        }
        double al = Math.hypot(ax, ay), ab = Math.abs(bx) + Math.abs(by), bd = K.bound[p * L + l], ra = K.rho[p * L + l] * al; if (ra > 1e25) return;
        check("pairs", best, bd + 0x1p-17 * (Math.abs(bd) + 2 * ra + 4 * ab), al / Math.max(m, px * px + py * py) + ab * (R[1] - R[0] + R[3] - R[2]) + 1e-30);
    }
    static double val(double[] g, double x, double y) { double r2 = x * x + y * y; if (r2 < m) return -1e300; double i3 = 1 / (r2 * Math.sqrt(r2)); return (g[0] * x + g[1] * y) * i3 - g[2] * x - g[3] * y + g[4]; }

    /** S and the cuts of one lane against points x of the box */
    static void whole(Cci.Kern K, int l, double[] lam, double[] z, boolean[] same) {
        double[] a = new double[N], b = new double[N], x = z.clone(); for (int v = 0; v < N; v++) { a[v] = K.lo[v * L + l]; b[v] = K.hi[v * L + l]; }
        double T = dot(lam, F(x)), s = K.Sv[l], size = 1e-30; for (int v = 0; v < N; v++) size += Math.abs(lam[v]); if (s < -1e25) return;
        for (int t = 0; t < 4 * N; t++) { int v = r.nextInt(N); if (v == 1) continue; double old = x[v]; x[v] = t < 2 * N ? (r.nextBoolean() ? a[v] : b[v]) : a[v] + r.nextDouble() * (b[v] - a[v]); double q = feasible(x, same) ? dot(lam, F(x)) : 1e300; if (q < T) T = q; else x[v] = old; }
        check("test", s, T, size); if (s > 0 || T > 0) return;
        for (int t = 0; t < 6; t++) {                                     // go as far as possible in one variable while lambda.F <= 0
            int v = r.nextInt(N); if (v == 1) continue; double old = x[v];
            for (double end : new double[]{a[v], b[v]}) { double in = old, out = end; for (int k = 0; k < 40; k++) { double mid = k == 0 ? end : 0.5 * (in + out); x[v] = mid; if (feasible(x, same) && dot(lam, F(x)) <= 0) { in = mid; if (k == 0) break; } else out = mid; } x[v] = in; check("cuts", K.nlo[v * L + l], x[v], b[v] - a[v] + 1e-30); check("cuts", x[v], K.nhi[v * L + l], b[v] - a[v] + 1e-30); }
            x[v] = old;
        }
    }

    // ------------------------------------------------------------------ known solutions
    /** solutions in the normal form of Lemma 10, as coordinates followed by the strips of the bodies; Newton's method from random starts */
    static ArrayList<double[]> solutions(int tries) {
        ArrayList<double[]> out = new ArrayList<>(); TreeSet<Long> shapes = new TreeSet<>(); Cci.Fin f = new Cci.Fin(); int weak = 0;
        for (int t = 0; t < tries; t++) {
            double[] u = new double[N]; for (int v = 0; v < N; v++) u[v] = 1.2 * r.nextGaussian(); u[0] = U(1, 2.5); u[1] = 0; double big = 1;
            for (int it = 0; it < 60 && big > 1e-14; it++) {
                f.system(u); double[][] Y = Cci.Fin.inverse(f.Je); if (Y == null) { big = 1; break; } double[] d = new double[N]; big = 0;
                for (int k = 0; k < N - 1; k++) { for (int q = 0; q < N - 1; q++) d[Cci.Fin.co(k)] -= Y[k][q] * f.F[q]; big = Math.max(big, Math.abs(d[Cci.Fin.co(k)])); }
                double w = Math.min(1, 0.3 / big); for (int v = 0; v < N; v++) u[v] += w * d[v];
            }
            if (!(big < 1e-12) || !(Math.abs(u[0]) > 0.1)) continue; if (!f.unique(u)) { weak++; continue; }
            double q = 0; for (int p = 0; p < P; p++) q += 1 / Math.sqrt(d2(u, Cci.I[p], Cci.J[p])); shapes.add(Math.round(q * 1e8)); normal(u, out);
        }
        System.out.println(shapes.size() + " different shapes found from " + tries + " random starts, " + out.size() + " normal forms; " + weak + " times Lemma 7 failed at a solution"); return out;
    }
    static void normal(double[] u, ArrayList<double[]> out) {
        double R = 0; for (int i = 0; i < n; i++) R = Math.max(R, Math.hypot(u[2 * i], u[2 * i + 1]));
        for (int b = 0; b < n; b++) {
            double w = Math.hypot(u[2 * b], u[2 * b + 1]); if (w < R - 1e-9) continue; double c = u[2 * b] / w, s = u[2 * b + 1] / w; Integer[] id = new Integer[n - 1]; double[][] q = new double[n][]; int k = 0;
            for (int i = 0; i < n; i++) { double x = u[2 * i] * c + u[2 * i + 1] * s, y = u[2 * i + 1] * c - u[2 * i] * s; int st = Cci.STRIPS - 1; while (st > 0 && x < Cci.cutAt(st)) st--; q[i] = new double[]{x, y, st}; if (i != b) id[k++] = i; }
            for (int rep = 0; rep < 2; rep++) {
                Arrays.sort(id, (i, j) -> q[i][2] != q[j][2] ? Double.compare(q[i][2], q[j][2]) : Double.compare(q[i][1], q[j][1]));
                int a = n - 2; while (a > 0 && q[id[a - 1]][2] == q[id[n - 2]][2]) a--; if (q[id[a]][1] + q[id[n - 2]][1] >= 0) break; for (double[] z : q) z[1] = -z[1];
            }
            double[] z = new double[N + n]; z[0] = w; for (int i = 1; i < n; i++) { z[2 * i] = q[id[i - 1]][0]; z[2 * i + 1] = q[id[i - 1]][1]; z[N + i] = q[id[i - 1]][2]; } out.add(z);
        }
    }
    static void holds(String what, float[] lo, float[] hi, int l, double[] z) { for (int v = 0; v < N; v++) { check(what, lo[v * L + l], z[v] + 1e-12, 1); check(what, z[v], hi[v * L + l] + 1e-12, 1); } }

    static void keep(Cci.Tree T, double[] z, boolean search) {
        Cci.Kern K = T.K; int[] s = new int[n]; for (int i = 1; i < n; i++) s[i] = (int) z[N + i]; boolean[] same = Cci.sameStrip(s); int first = Cci.firstOfLast(s); float[] a = new float[N], b = new float[N]; Cci.startBox(s, a, b);
        if (search) {                                                     // the complete search of one box
            float[] lo = new float[N * L], hi = new float[N * L], p = new float[N], q = new float[N]; box(z, -3, -0.6, lo, hi, 0); for (int v = 0; v < N; v++) { p[v] = Math.max(a[v], lo[v * L]); q[v] = Math.min(b[v], hi[v * L]); }
            T.fin.sol.clear(); T.fin.undecided.clear(); T.run(p, q, same, first); double best = 1; for (double[] u : T.fin.sol) { double d = 0; for (int v = 0; v < N; v++) d = Math.max(d, Math.abs(u[v] - z[v])); best = Math.min(best, d); }
            check("search", best, 1e-9, 1); check("undecided", T.fin.undecided.size(), 0, 1); return;
        }
        K.same = same; K.first = first; for (int l = 0; l < L; l++) box(z, -4, 0.7, K.lo, K.hi, l); for (int v = 0; v < N; v++) for (int l = 0; l < L; l++) { K.lo[v * L + l] = Math.max(a[v], K.lo[v * L + l]); K.hi[v * L + l] = Math.min(b[v], K.hi[v * L + l]); }
        for (int t = 0; t < 3; t++) { K.contract(); for (int l = 0; l < L; l++) { check("first stage", 1 - K.alive[l], 0, 1); holds("first stage", K.lo, K.hi, l, z); } }
        K.geometry(); Arrays.fill(K.lam, 0); Arrays.fill(K.bet, 0); Arrays.fill(K.lamG, 0); Arrays.fill(K.betG, 0); Arrays.fill(K.newt, 1); Arrays.fill(K.slope, 0); Arrays.fill(K.drop, 0); System.arraycopy(K.lo, 0, K.nlo, 0, K.lo.length); System.arraycopy(K.hi, 0, K.nhi, 0, K.hi.length);
        for (int it = 0; it < 8; it++) { K.evaluate(); K.tighten(); for (int l = 0; l < L; l++) { check("test S <= 0", K.Sv[l], 0, 1); holds("cuts", K.nlo, K.nhi, l, z); } K.factor(); K.update(); }
    }
}
