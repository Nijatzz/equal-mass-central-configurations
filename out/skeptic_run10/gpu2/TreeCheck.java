import java.math.*; import java.util.*;
/** Skeptic: nodes of the real search tree; every decision of FC.node() is proved again in double precision by code of its own, written from the
 *  lemmas: strips and reflection, Lemma 8/9 distance bounds, true force ranges and true suprema (Sup) instead of the kernel's estimates.
 *  In exact arithmetic these are at least as strong, so whatever the kernel excludes must be excluded here too.  TreeCheck seconds threads seed solutions */
public final class TreeCheck {
  static final int N = FC.N, NC = 2*N; static final double E = 0x1p-17, M0 = FC.RMIN2;
  final FC f = new FC(); final Sup S = new Sup(); double m; final double[] d = new double[4];
  static double sq(double a, double b) { return a <= 0 && b >= 0 ? 0 : Math.min(a*a, b*b); }
  static double near(double[] d) { return sq(d[0], d[1])+sq(d[2], d[3]); }
  static double far(double[] d) { return Math.max(d[0]*d[0], d[1]*d[1])+Math.max(d[2]*d[2], d[3]*d[3]); }
  static boolean cut(double[] d, double m) { for (int a = 0; a < 4; a += 2) { int b = 2-a; double k = m-Math.max(d[b]*d[b], d[b+1]*d[b+1]); if (k > 0) { double g = Math.sqrt(k); boolean up = d[a+1] >= g, dn = d[a] <= -g; if (!up && !dn) return false; if (!dn) d[a] = Math.max(d[a], g); if (!up) d[a+1] = Math.min(d[a+1], -g); } } return true; }
  /** Lemma 9: lower bound for r_ij^2, valid for any cap */
  static double tidal(double[] lo, double[] hi, int i, int j, double cap) {
    double k = .5, x0 = Math.min(lo[2*i], lo[2*j]), x1 = Math.max(hi[2*i], hi[2*j]), y0 = Math.min(lo[2*i+1], lo[2*j+1]), y1 = Math.max(hi[2*i+1], hi[2*j+1]), base = Math.max(0, M0-cap/4);
    for (int l = 0; l < N; l++) if (l != i && l != j) { double s = Math.max(base, sq(x0-hi[2*l], x1-lo[2*l])+sq(y0-hi[2*l+1], y1-lo[2*l+1])); if (s < .0099) return 0; k += Math.pow(s, -1.5); } return Math.min(cap, Math.pow(k, -2/3.));
  }
  /** rectangle d of x_i - x_j (i > j) and the bound m <= r^2; false if no place is left */
  boolean place(double[] lo, double[] hi, int mask, int i, int j) {
    for (int q = 0; q < 2; q++) { d[2*q] = lo[2*i+q]-hi[2*j+q]; d[2*q+1] = hi[2*i+q]-lo[2*j+q]; } boolean same = true; for (int k = j; k < i; k++) if (((mask>>k)&1) == 0) same = false; if (same) d[2] = Math.max(d[2], 0); if (d[2] > d[3] || !cut(d, M0)) return false;
    m = Math.max(near(d), M0); if (m < .6001) { double t = tidal(lo, hi, i, j, Math.min(far(d)*(1+3*E), (double)FC.TCAP)); if (t > m) { m = t; if (!cut(d, m)) return false; m = Math.max(m, near(d)); } } return cut(d, m);
  }
  boolean stageA(double[] lo, double[] hi, int mask) {
    for (int q = 0; q < 2; q++) { double s0 = 0, s1 = 0; for (int i = 0; i < N; i++) { s0 += lo[2*i+q]; s1 += hi[2*i+q]; } if (s0 > 0 || s1 < 0) return false; for (int i = 0; i < N; i++) { int c = 2*i+q; if (c == 1) continue; double a = hi[c]-s1, b = lo[c]-s0; lo[c] = Math.max(lo[c], a); hi[c] = Math.min(hi[c], b); } }
    for (int i = 1; i < N-1; i++) if (((mask>>i)&1) != 0) lo[2*i+3] = Math.max(lo[2*i+3], lo[2*i+1]); for (int i = N-2; i > 0; i--) if (((mask>>i)&1) != 0) hi[2*i+1] = Math.min(hi[2*i+1], hi[2*i+3]);
    int a = N-1; while (a > 1 && ((mask>>(a-1))&1) != 0) a--; lo[2*a+1] = Math.max(lo[2*a+1], -hi[NC-1]); lo[NC-1] = Math.max(lo[NC-1], -hi[2*a+1]);
    double R = hi[0], w = 0; for (int i = 1; i < N; i++) { int X = 2*i, Y = X+1; double x2 = sq(lo[X], hi[X]), y2 = sq(lo[Y], hi[Y]), x = Math.sqrt(Math.max(0, R*R-y2)), y = Math.sqrt(Math.max(0, R*R-x2)); w = Math.max(w, x2+y2); lo[X] = Math.max(lo[X], -x); hi[X] = Math.min(hi[X], x); lo[Y] = Math.max(lo[Y], -y); hi[Y] = Math.min(hi[Y], y); }
    if (w > R*R) return false; lo[0] = Math.max(lo[0], Math.sqrt(w)); for (int c = 0; c < NC; c++) if (lo[c] > hi[c]) return false;
    double[] L = new double[NC], H = new double[NC];
    for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) { if (!place(lo, hi, mask, i, j)) return false; for (int q = 0; q < 2; q++) { double h = S.sup(d[0], d[1], d[2], d[3], 1-q, q, 0, 0, m), l = -S.sup(d[0], d[1], d[2], d[3], q-1, -q, 0, 0, m); if (h == Double.NEGATIVE_INFINITY) return false; L[2*i+q] += l; H[2*i+q] += h; L[2*j+q] -= h; H[2*j+q] -= l; } }
    for (int c = 0; c < NC; c++) { if (L[c] > hi[c] || H[c] < lo[c]) return false; if (c != 1) { lo[c] = Math.max(lo[c], L[c]); hi[c] = Math.min(hi[c], H[c]); } } return true;
  }
  /** Lemma 12 (c < 0) or 13 (variable c restricted to [a, b]) with true suprema, for the multipliers and slopes that the kernel left in z. > 0: no solution */
  double slack(float[] z, double[] lo, double[] hi, int mask, int c, double a, double b) {
    double t = 0; double[] g = new double[NC]; for (int v = 0; v < NC; v++) { g[v] = z[FC.O_LAM+v]; t += g[v]*z[FC.O_CEN+v]; }
    for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) { if (!place(lo, hi, mask, i, j)) return 1e300; int o = FC.O_M+8*(i*(i-1)/2+j); double B = z[o], C = z[o+1]; worstM = Math.max(worstM, z[o+7]/m-1);
      if (c >= 0 && (c/2 == i || c/2 == j)) { int q = c%2; double x0 = c/2 == i ? a-hi[2*j+q] : lo[2*i+q]-b, x1 = c/2 == i ? b-lo[2*j+q] : hi[2*i+q]-a; d[2*q] = Math.max(d[2*q], x0); d[2*q+1] = Math.min(d[2*q+1], x1); if (d[2*q] > d[2*q+1]) return 1e300; }
      double s = S.sup(d[0], d[1], d[2], d[3], (double)z[FC.O_LAM+2*i]-z[FC.O_LAM+2*j], (double)z[FC.O_LAM+2*i+1]-z[FC.O_LAM+2*j+1], B, C, m); if (s == Double.NEGATIVE_INFINITY) return 1e300;
      t -= s+B*((double)z[FC.O_CEN+2*i]-z[FC.O_CEN+2*j])+C*((double)z[FC.O_CEN+2*i+1]-z[FC.O_CEN+2*j+1]); g[2*i] -= B; g[2*i+1] -= C; g[2*j] += B; g[2*j+1] += C; }
    for (int v = 0; v < NC; v++) { double x = v == c ? a : lo[v], y = v == c ? b : hi[v], e = z[FC.O_CEN+v]; t += Math.min(g[v]*(x-e), g[v]*(y-e)); } return t;
  }
  void marg(double x) { if (x == 0) copies++; else minA = Math.min(minA, x); }
  long aDone, copies, nodes, bad, moved, aOut, mOut, bOut, wOut, hOut, both, tests, hand; double worstM = -1e9, minW = 1e300, minH = 1e300, excess = -1e300, minA = 1e300; int deep;
  void no(String s) { if (bad++ < 4) System.out.println("NOT CONFIRMED: "+s); }
  int check(float[] b) {
    int mask = (int)b[2*NC]; double[] lo = new double[NC], hi = new double[NC]; for (int c = 0; c < NC; c++) { lo[c] = b[c]; hi[c] = b[NC+c]; } long[] w = f.why.clone(); f.load(b); int r = f.node(); nodes++; float[] z = f.z; boolean outA = r == 0 && f.why[0] > w[0], doA = outA || nodes%3 == 0, left = doA && stageA(lo, hi, mask); if (doA) aDone++;
    if (outA) { aOut++; if (left) no("stage A on "+Arrays.toString(b)); return r; }
    if (left) for (int c = 0; c < NC; c++) { if (z[c] != b[c]) { moved++; marg(lo[c]-z[c]); } if (z[NC+c] != b[NC+c]) { moved++; marg(z[NC+c]-hi[c]); } if (z[c] > lo[c]+1e-14 || z[NC+c] < hi[c]-1e-14) { no("shrinking of coordinate "+c+" in "+Arrays.toString(b)); break; } }
    for (int c = 0; c < NC; c++) { lo[c] = z[c]; hi[c] = z[NC+c]; }
    if (r == 0 && (f.why[1] > w[1] || f.why[4] > w[4])) { if (f.why[1] > w[1]) mOut++; else bOut++; boolean empty = false; for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) if (!place(lo, hi, mask, i, j)) empty = true; if (!empty) no("empty rectangle in "+Arrays.toString(b)); return r; }
    if (r == 2) hand++; if (f.slack == 0) return r; tests++; double mr = BoxAttack.mr(z), x = slack(z, lo, hi, mask, -1, 0, 0); if (x < 1e299) excess = Math.max(excess, (f.slack-x)/mr);
    if (r == 0 && f.why[5] > w[5]) { wOut++; if (!(x > 0)) no("multiplier test, exact slack "+x+" kernel "+f.slack+" in "+Arrays.toString(b)); minW = Math.min(minW, x/mr); return r; }
    if (r == 0 || r == 1 && f.alive != 3) { int c = f.split; double mid = (z[c]+z[NC+c])*.5f; if (!(mid >= z[c] && mid <= z[NC+c])) no("middle outside"); if (r == 0) both++; for (int h = 0; h < 2; h++) if (((f.alive>>h)&1) == 0) { hOut++; double y = slack(z, lo, hi, mask, c, h == 0 ? lo[c] : mid, h == 0 ? mid : hi[c]); if (!(y > 0)) no("half "+h+" of variable "+c+", exact slack "+y+" in "+Arrays.toString(b)); if (y < 1e299) minH = Math.min(minH, y/mr); } }
    if (r == 1) { List<float[]> ks = f.kids(); int k = 0; float mid = (z[f.split]+z[NC+f.split])*.5f; for (int h = 0; h < 2; h++) if (((f.alive>>h)&1) != 0) { float[] y = ks.get(k++); for (int c = 0; c < 2*NC; c++) if (y[c] != (c == (h == 0 ? NC+f.split : f.split) ? mid : z[c])) no("child differs"); if ((int)y[2*NC] != mask) no("mask"); } if (k != ks.size() || k == 0) no("number of children"); }
    return r;
  }
  public static void main(String[] g) throws Exception {
    double sec = Double.parseDouble(g[0]); int th = Integer.parseInt(g[1]); long seed = Long.parseLong(g[2]), t0 = System.nanoTime(); float[][] roots = FC.roots(); List<String> names = new ArrayList<>(); List<BoxAttack.Lab> L = new ArrayList<>(); List<BigDecimal[][]> W = BoxAttack.read(g[3], names); for (int k = 0; k < W.size(); k++) BoxAttack.forms(W.get(k), names.get(k), L);
    TreeCheck[] T = new TreeCheck[th]; List<Thread> ts = new ArrayList<>();
    for (int q = 0; q < th; q++) { int Q = q; Thread t = new Thread(() -> { TreeCheck A = T[Q] = new TreeCheck(); SplittableRandom r = new SplittableRandom(seed*31+Q); while ((System.nanoTime()-t0)/1e9 < sec) { float[] b; int depth = 0, r0;
        if (r.nextBoolean()) b = roots[r.nextInt(roots.length)].clone(); else { BoxAttack.Lab l = L.get(r.nextInt(L.size())); b = new float[2*NC+1]; System.arraycopy(l.rlo, 0, b, 0, NC); System.arraycopy(l.rhi, 0, b, NC, NC); b[2*NC] = l.mask; for (int s = r.nextInt(90); s > 0; s--) { A.f.load(b); if (A.f.node() != 1) break; List<float[]> k = A.f.kids(); float[] c = null; for (float[] x : k) if (BoxAttack.inside(x, l)) c = x; if (c == null) { A.no("solution lost"); break; } b = s == 1 && k.size() == 2 ? (k.get(0) == c ? k.get(1) : k.get(0)) : c; depth++; } }
        for (;;) { r0 = A.check(b); A.deep = Math.max(A.deep, depth++); if (r0 != 1) break; List<float[]> k = A.f.kids(); b = k.get(r.nextInt(k.size())); } } }); t.start(); ts.add(t); }
    for (Thread t : ts) t.join(); long[] s = new long[13]; double wm = -1e9, mw = 1e300, mh = 1e300, ex = -1e300, ma = 1e300; int dp = 0; for (TreeCheck A : T) { long[] x = {A.nodes, A.bad, A.moved, A.aOut, A.mOut, A.bOut, A.wOut, A.hOut, A.both, A.tests, A.hand, A.aDone, A.copies}; for (int i = 0; i < 13; i++) s[i] += x[i]; wm = Math.max(wm, A.worstM); mw = Math.min(mw, A.minW); mh = Math.min(mh, A.minH); ex = Math.max(ex, A.excess); ma = Math.min(ma, A.minA); dp = Math.max(dp, A.deep); }
    System.out.printf(Locale.US, "TREECHECK n=%d nodes=%d (depth to %d) NOT CONFIRMED=%d | boxes discarded: stage A %d, no place for a pair %d+%d, multiplier test %d, both halves %d; halves discarded %d; handover %d | stage A repeated on %d nodes, bounds moved %d (%d exact copies), smallest margin of the others %.2e | multiplier tests %d: largest (kernel slack - exact slack)/mr %.3f, smallest exact slack/mr of a discarded box %.3f, of a half %.3f | largest m/exact bound - 1 = %.2e | %.0fs%n", N, s[0], dp, s[1], s[3], s[4], s[5], s[6], s[8], s[7], s[10], s[11], s[2], s[12], ma, s[9], ex, mw, mh, wm, (System.nanoTime()-t0)/1e9);
  }
}
