import java.util.*;
/** Skeptic: tries to make max_k FC.side(k, ..) smaller than the true supremum (Sup.java). Structured random starts + hill climbing on
 *  margin = (bound - true sup) / (E(|al,be|/r^2 + |B x| + |C y|) at the true maximiser; on an arc E((|al|m^-1.5 + |B|)|x| + (|be|m^-1.5 + |C|)|y| + |value|)). margin < 0 would be a hole; the text claims that less than 20u of E = 128u is used up, so margin >= .84.
 *  PairAttack seconds threads seed */
public final class PairAttack {
  static final double E = 0x1p-17; static final int KINDS = 9; static final double[] WMIN = {0, 1e-6, 1e-3, .03, .3, 1};
  static final class S implements Cloneable { float x0, x1, y0, y1, al, be, B, C, m; double wx, wy; public S clone() { try { return (S)super.clone(); } catch (Exception e) { throw new RuntimeException(e); } }
    public String toString() { return String.format(Locale.US, "x[%s,%s] y[%s,%s] al %s be %s B %s C %s m %s", Float.toHexString(x0), Float.toHexString(x1), Float.toHexString(y0), Float.toHexString(y1), Float.toHexString(al), Float.toHexString(be), Float.toHexString(B), Float.toHexString(C), Float.toHexString(m)); } }
  static double bound, sup, scale;
  static final class Eval { double h, s, sc, mar; final Sup S = new Sup(); }
  static boolean ok(S s) {
    return s.x0 <= s.x1 && s.y0 <= s.y1 && Math.abs(s.x0) <= 7 && Math.abs(s.x1) <= 7 && Math.abs(s.y0) <= 7 && Math.abs(s.y1) <= 7 && s.m >= .06f && s.m <= 90 && Math.abs(s.al) <= 2 && Math.abs(s.be) <= 2 && Math.abs(s.B) <= 1e6f && Math.abs(s.C) <= 1e6f
        && (double)s.x1-s.x0 >= s.wx && (double)s.y1-s.y0 >= s.wy;
  }
  static void eval(S s, Eval e) {
    e.s = e.S.sup(s.x0, s.x1, s.y0, s.y1, s.al, s.be, s.B, s.C, s.m); if (e.s == Double.NEGATIVE_INFINITY) { e.mar = Double.NaN; return; }
    float h = -1e30f; for (int k = 0; k < 4; k++) h = FC.mx(h, FC.side(k, s.x0, s.x1, s.y0, s.y1, s.al, s.be, s.B, s.C, s.m)); e.h = h;
    double r2 = Math.max(s.m, e.S.bx*e.S.bx+e.S.by*e.S.by);
    double x = e.S.bx, y = e.S.by, ax = Math.abs(x), ay = Math.abs(y), c = 1/(s.m*Math.sqrt(s.m)); boolean on = x == s.x0 || x == s.x1 || y == s.y0 || y == s.y1; e.sc = on ? Math.hypot(s.al, s.be)/r2+Math.abs(s.B)*ax+Math.abs(s.C)*ay : 1e300;
    if (Math.abs(x*x+y*y-s.m) < 1e-9*s.m) e.sc = Math.min(e.sc, (Math.abs(s.al)*c+Math.abs(s.B))*ax+(Math.abs(s.be)*c+Math.abs(s.C))*ay+Math.abs(e.s)); e.sc = E*e.sc+1e-24; e.mar = (e.h-e.s)/e.sc; if (Float.isNaN(h)) e.mar = -1e9;
  }
  static float ulps(float x, int k) { for (int i = 0; i < Math.abs(k); i++) x = k > 0 ? Math.nextUp(x) : Math.nextDown(x); return x; }
  static double lg(SplittableRandom r, double a, double b) { return Math.pow(10, a+(b-a)*r.nextDouble()); }
  static double sg(SplittableRandom r) { return r.nextBoolean() ? 1 : -1; }
  static void corner(S s, SplittableRandom r) { float x = r.nextBoolean() ? s.x0 : s.x1, y = r.nextBoolean() ? s.y0 : s.y1; if (r.nextInt(4) == 0) x = 0; else if (r.nextInt(4) == 0) y = 0; double v = (double)x*x+(double)y*y; s.m = r.nextInt(3) == 0 ? (float)(v*(1+sg(r)*lg(r, -7, -2))) : ulps((float)v, r.nextInt(-300, 301)); }
  static void cancel(S s, SplittableRandom r) { double c = 1/(s.m*Math.sqrt(s.m)); int k = r.nextInt(4); double d = r.nextInt(3) == 0 ? 0 : sg(r)*lg(r, -8, -1); if (k != 1) s.B = (float)(s.al*c*(1+d)); if (k != 2) s.C = (float)(s.be*c*(1+(r.nextBoolean() ? d : -d))); }
  static S start(int kind, int cls, SplittableRandom r) {
    S s = new S(); double wx = WMIN[cls], wy = WMIN[r.nextInt(cls+1)]; if (r.nextBoolean()) { double t = wx; wx = wy; wy = t; } s.wx = wx; s.wy = wy;
    double L = lg(r, -1, .8), a = sg(r)*L*r.nextDouble(), b = sg(r)*L*r.nextDouble(), W = Math.max(wx*1.001, lg(r, -8, .8)), H = Math.max(wy*1.001, lg(r, -8, .8)); if (r.nextInt(6) == 0) W = wx*1.001; if (r.nextInt(6) == 0) H = wy*1.001;
    double u = r.nextInt(5) == 0 ? .5 : r.nextDouble(), v = r.nextInt(5) == 0 ? .5 : r.nextDouble(); s.x0 = (float)(a-u*W); s.x1 = (float)(a+(1-u)*W); s.y0 = (float)(b-v*H); s.y1 = (float)(b+(1-v)*H);
    s.m = (float)lg(r, -1.2, 1.2); s.al = (float)(sg(r)*Math.min(2, lg(r, -6, .4))); s.be = (float)(sg(r)*Math.min(2, lg(r, -6, .4))); s.B = (float)(sg(r)*lg(r, -4, 1.5)); s.C = (float)(sg(r)*lg(r, -4, 1.5)); if (r.nextInt(5) == 0) s.B = 0; if (r.nextInt(5) == 0) s.C = 0;
    switch (kind) {
      case 1 -> { if (r.nextBoolean()) s.x1 = ulps(s.x0, r.nextInt(8)); else s.y1 = ulps(s.y0, r.nextInt(8)); if (wx > 0 || wy > 0) { s.x1 = Math.max(s.x1, (float)(s.x0+wx*1.001)); s.y1 = Math.max(s.y1, (float)(s.y0+wy*1.001)); } }
      case 2 -> corner(s, r);
      case 3 -> { double p = lg(r, -.6, .8), q = lg(r, -6, 0); s.x0 = (float)(-p*(r.nextBoolean() ? 1 : r.nextDouble())); s.x1 = (float)p; s.y0 = (float)(-q*r.nextDouble()); s.y1 = (float)(q*r.nextDouble()); s.m = (float)Math.max(.06, p*p*lg(r, -2, 0)); if (r.nextBoolean()) { float t = s.x0; s.x0 = s.y0; s.y0 = t; t = s.x1; s.x1 = s.y1; s.y1 = t; } }
      case 4 -> { if (r.nextBoolean()) corner(s, r); cancel(s, r); }
      case 5 -> { s.B = (float)(sg(r)*lg(r, 2, 6)); s.C = (float)(sg(r)*lg(r, 2, 6)); if (r.nextInt(3) == 0) s.C = 0; if (r.nextBoolean()) corner(s, r); }
      case 6 -> { int k = r.nextInt(3); if (k != 1) s.al = 0; if (k != 2) s.be = 0; if (r.nextBoolean()) corner(s, r); }
      case 7 -> { double y = sg(r)*lg(r, -.5, .8), w = Math.max(lg(r, -4, .5), wx); s.x0 = (float)-w; s.x1 = (float)w; s.y0 = (float)y; s.y1 = (float)(y+Math.max(wy*1.001, r.nextInt(2)*lg(r, -6, 0))); s.be = (float)(Math.signum(y)*Math.min(2, lg(r, -2, .4))); s.al = (float)(sg(r)*lg(r, -8, -1)); s.B = r.nextBoolean() ? 0 : s.B; s.C = r.nextBoolean() ? 0 : s.C; s.m = (float)Math.min(s.m, y*y*lg(r, -.5, .01)); }
      case 8 -> { double y = r.nextInt(4) < 2 ? s.y0 : s.x0; s.m = ulps((float)(y*y), r.nextInt(-600, 601)); if (r.nextBoolean()) cancel(s, r); }
      default -> { }
    }
    return s;
  }
  static S mutate(S o, SplittableRandom r) {
    S s = o.clone(); int n = 1+r.nextInt(3);
    for (int t = 0; t < n; t++) {
      int k = r.nextInt(14); double d = sg(r)*lg(r, -8, -.3);
      switch (k) {
        case 0 -> s.x0 = move(s.x0, r, d); case 1 -> s.x1 = move(s.x1, r, d); case 2 -> s.y0 = move(s.y0, r, d); case 3 -> s.y1 = move(s.y1, r, d);
        case 4 -> s.al = move(s.al, r, d); case 5 -> s.be = move(s.be, r, d); case 6 -> s.B = move(s.B, r, d); case 7 -> s.C = move(s.C, r, d); case 8 -> s.m = move(s.m, r, d);
        case 9 -> corner(s, r); case 10 -> cancel(s, r);
        case 11 -> { float a = (float)(d*3); s.x0 += a; s.x1 += a; } case 12 -> { float a = (float)(d*3); s.y0 += a; s.y1 += a; }
        default -> { if (r.nextBoolean()) { float c = (s.x0+s.x1)*.5f; s.x0 += (c-s.x0)*(float)Math.abs(d); s.x1 += (c-s.x1)*(float)Math.abs(d); } else { float c = (s.y0+s.y1)*.5f; s.y0 += (c-s.y0)*(float)Math.abs(d); s.y1 += (c-s.y1)*(float)Math.abs(d); } }
      }
    }
    return s;
  }
  static float move(float x, SplittableRandom r, double d) { int k = r.nextInt(8); return k < 3 ? ulps(x, r.nextInt(-9, 10)) : k == 3 && r.nextInt(4) == 0 ? 0 : k == 4 && r.nextInt(6) == 0 ? -x : (float)(x*(1+d)); }
  public static void main(String[] g) throws Exception {
    double sec = Double.parseDouble(g[0]); int th = Integer.parseInt(g[1]); long seed = Long.parseLong(g[2]); long t0 = System.nanoTime(); int steps = g.length > 3 ? Integer.parseInt(g[3]) : 1500;
    double[][] worst = new double[KINDS][WMIN.length], ratio = new double[KINDS][WMIN.length]; String[] arg = new String[KINDS]; double[] wk = new double[KINDS]; for (double[] a : worst) Arrays.fill(a, 1e99); Arrays.fill(wk, 1e99); long[] tot = new long[4]; Object lock = new Object(); List<Thread> ts = new ArrayList<>();
    for (int q = 0; q < th; q++) { final int Q = q; Thread t = new Thread(() -> { SplittableRandom r = new SplittableRandom(seed*1000+Q); Eval e = new Eval(); long n = 0, bad = 0, emp = 0, climbs = 0; double[][] w = new double[KINDS][WMIN.length], ra = new double[KINDS][WMIN.length]; for (double[] a : w) Arrays.fill(a, 1e99); double[] lw = new double[KINDS]; Arrays.fill(lw, 1e99); String[] la = new String[KINDS];
      while ((System.nanoTime()-t0)/1e9 < sec) {
        int kind = r.nextInt(KINDS), cls = r.nextInt(WMIN.length); S best = null; double bm = 1e99;
        for (int i = 0; i < 40; i++) { S s = start(kind, cls, r); if (!ok(s)) continue; eval(s, e); n++; if (Double.isNaN(e.mar)) { emp++; continue; } if (e.mar < bm) { bm = e.mar; best = s; } if (e.mar < 0) bad++; note(ra, kind, cls, s, e); }
        if (best == null) continue; climbs++; int fail = 0;
        for (int i = 0; i < steps && fail < 500; i++) { S s = mutate(best, r); if (!ok(s)) continue; eval(s, e); n++; if (Double.isNaN(e.mar)) { emp++; continue; } note(ra, kind, cls, s, e); if (e.mar < 0) { if (bad++ < 2) System.out.println("VIOLATION margin "+e.mar+" bound "+e.h+" sup "+e.s+"  "+s); } if (e.mar <= bm) { if (e.mar == bm) fail++; else fail = 0; bm = e.mar; best = s; } else fail++; }
        if (bm < w[kind][cls]) w[kind][cls] = bm; if (bm < lw[kind]) { lw[kind] = bm; eval(best, e); la[kind] = String.format(Locale.US, "margin %.4f bound %.9g sup %.9g  %s", bm, e.h, e.s, best); }
      }
      synchronized (lock) { tot[0] += n; tot[1] += bad; tot[2] += emp; tot[3] += climbs; for (int k = 0; k < KINDS; k++) { for (int c = 0; c < WMIN.length; c++) { worst[k][c] = Math.min(worst[k][c], w[k][c]); ratio[k][c] = Math.max(ratio[k][c], ra[k][c]); } if (lw[k] < wk[k]) { wk[k] = lw[k]; arg[k] = la[k]; } } } }); t.start(); ts.add(t); }
    for (Thread t : ts) t.join();
    System.out.printf(Locale.US, "PAIRATTACK cases=%d climbs=%d empty sets=%d VIOLATIONS=%d %.0fs%n", tot[0], tot[3], tot[2], tot[1], (System.nanoTime()-t0)/1e9);
    String[] nm = {"general", "thin", "corner on circle", "origin/two cuts", "cancelling slopes", "slopes to 1e6", "al or be = 0", "max inside piece", "edge tangent"};
    System.out.println("smallest margin (bound-sup)/allowance by minimal width "+Arrays.toString(WMIN)+"; then largest sup/bound"); for (int k = 0; k < KINDS; k++) { StringBuilder b = new StringBuilder(String.format("%-18s", nm[k])); for (double x : worst[k]) b.append(String.format(Locale.US, " %9.4f", x)); b.append("  |"); for (double x : ratio[k]) b.append(String.format(Locale.US, " %.7f", x)); System.out.println(b); }
    for (int k = 0; k < KINDS; k++) System.out.println(nm[k]+": "+arg[k]);
  }
  /** largest quotient sup/bound where both are positive and not small against the terms */
  static void note(double[][] ra, int k, int c, S s, Eval e) { if (e.s > 0 && e.h > 0 && e.s*E > e.sc*.3) ra[k][c] = Math.max(ra[k][c], e.s/e.h); }
}
