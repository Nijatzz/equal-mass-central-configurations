import java.util.*;
/** Skeptic: maxima in the middle of coarse edge pieces. For one edge (y = fix, x in [a,b], r^2 >= m) maximise q = (true sup - best node value)/(FC.edge - best node value).
 *  q > 1 would be a hole. Slope B is chosen so that phi' = 0 at a chosen point inside a piece; classes by piece width / r.  CurveAttack seconds threads seed */
public final class CurveAttack {
  static final int GE = FC.GE; static final double[] CL = {0, .1, .3, .6, 1, 1.6, 2.5};
  static final class S implements Cloneable { float fix, a, b, al, be, B, m; public S clone() { try { return (S)super.clone(); } catch (Exception e) { throw new RuntimeException(e); } } public String toString() { return "fix "+fix+" a "+a+" b "+b+" al "+al+" be "+be+" B "+B+" m "+m; } }
  double q, wr; final Sup P = new Sup();
  static double lg(SplittableRandom r, double a, double b) { return Math.pow(10, a+(b-a)*r.nextDouble()); }
  static boolean ok(S s) { return s.a <= s.b && Math.abs(s.a) <= 7 && Math.abs(s.b) <= 7 && Math.abs(s.fix) <= 7 && s.m >= .06f && s.m <= 60 && Math.abs(s.al) <= 2 && Math.abs(s.be) <= 2 && Math.abs(s.B) <= 1e6; }
  /** nodes as in the text: GE+1 equal pieces, or GE/2 on each of the two intervals */
  static double[][] nodes(S s) { double k = (double)s.m-(double)s.fix*s.fix, g = k > 0 ? Math.sqrt(k) : 0, a = s.a, b = s.b; if (g > 0) { boolean l = a <= -g, r = b >= g; if (!l && !r) return null; if (l && r) return new double[][]{even(a, -g, GE/2), even(g, b, GE/2)}; if (l) b = Math.min(b, -g); else a = Math.max(a, g); } return new double[][]{even(a, b, GE+1)}; }
  static double[] even(double a, double b, int n) { double[] x = new double[n+1]; for (int i = 0; i <= n; i++) x[i] = i == n ? b : a+(b-a)*i/n; return x; }
  boolean eval(S s) {
    double[][] ns = nodes(s); if (ns == null) return false; double f = s.fix, L = -1e300, H = -1e300; wr = 0; for (double[] x : ns) { for (double t : x) L = Math.max(L, Sup.ph(t, f, s.al, s.be, s.B)); }
    double at = 0; for (double[] x : ns) for (int i = 0; i+1 < x.length; i++) { double h = one(x[i], x[i+1], s); if (h > H) { H = h; double near = x[i] <= 0 && x[i+1] >= 0 ? 0 : Math.min(Math.abs(x[i]), Math.abs(x[i+1])); wr = (x[i+1]-x[i])/Math.sqrt(f*f+near*near); } }
    float e = FC.edge(s.fix, s.a, s.b, s.al, s.be, s.B, s.m); q = (H-L)/(e-L); if (Float.isNaN(e) || e < H) q = Math.max(q, 1+(H-e)); return true;
  }
  /** exact supremum on [u,v] of the edge function (the interval is admissible, so m = 0 plays no role) */
  double one(double u, double v, S s) { double b = Double.NEGATIVE_INFINITY; if (!(v > u)) return Sup.ph(u, s.fix, s.al, s.be, s.B); P.sup(u, v, s.fix, s.fix, s.al, s.be, s.B, 0, 1e-9); return P.best; }
  static void slope(S s, SplittableRandom r) { double[][] ns = nodes(s); if (ns == null) return; double[] x = ns[r.nextInt(ns.length)]; int i = r.nextInt(x.length-1); double t = r.nextInt(3) == 0 ? .5 : r.nextDouble(); double p = x[i]+t*(x[i+1]-x[i]); s.B = (float)Sup.d1(p, s.fix, s.al, s.be, 0); }
  static S start(SplittableRandom r) { S s = new S(); s.fix = (float)((r.nextBoolean() ? 1 : -1)*lg(r, -1.5, .8)); s.m = (float)Math.max(.06, r.nextInt(3) == 0 ? s.fix*s.fix*(1-lg(r, -6, -1)) : lg(r, -1.2, 1)); double w = lg(r, -1, .84), c = r.nextInt(3) == 0 ? 0 : (r.nextDouble()-.5)*8; s.a = (float)Math.max(-7, c-w*(r.nextBoolean() ? 1 : r.nextDouble())); s.b = (float)Math.min(7, c+w); double t = r.nextDouble()*2*Math.PI; s.al = (float)Math.cos(t); s.be = (float)Math.sin(t); if (r.nextInt(5) == 0) s.al = 0; if (r.nextInt(5) == 0) s.be = 0; slope(s, r); return s; }
  static S mutate(S o, SplittableRandom r) { S s = o.clone(); double d = (r.nextBoolean() ? 1 : -1)*lg(r, -6, -.3); switch (r.nextInt(8)) { case 0 -> s.fix *= 1+d; case 1 -> s.a += d; case 2 -> s.b += d; case 3 -> { double t = Math.atan2(s.be, s.al)+d; s.al = (float)Math.cos(t); s.be = (float)Math.sin(t); } case 4 -> s.B += (float)(d*(Math.abs(s.B)+.1)); case 5 -> s.m *= 1+d; case 6 -> slope(s, r); default -> { s.a += d; s.b -= d; } } return s; }
  public static void main(String[] g) throws Exception {
    double sec = Double.parseDouble(g[0]); int th = Integer.parseInt(g[1]); long seed = Long.parseLong(g[2]), t0 = System.nanoTime(); double[] best = new double[CL.length]; String[] arg = new String[CL.length]; long[] tot = new long[3]; List<Thread> ts = new ArrayList<>();
    for (int k = 0; k < th; k++) { int K = k; Thread t = new Thread(() -> { SplittableRandom r = new SplittableRandom(seed*77+K); CurveAttack A = new CurveAttack(); long n = 0, bad = 0, cl = 0; double[] w = new double[CL.length]; String[] a = new String[CL.length];
      while ((System.nanoTime()-t0)/1e9 < sec) { int c = r.nextInt(CL.length); S s = null; double cur = -1; for (int i = 0; i < 60; i++) { S x = start(r); if (!ok(x) || !A.eval(x)) continue; n++; if (A.q > 1) bad++; if (A.wr >= CL[c] && A.q > cur) { cur = A.q; s = x; } } if (s == null) continue; cl++;
        for (int i = 0; i < 1200; i++) { S x = mutate(s, r); if (!ok(x) || !A.eval(x)) continue; n++; if (A.q > 1 && bad++ < 2) System.out.println("VIOLATION q "+A.q+" "+x); if (A.wr >= CL[c] && A.q >= cur) { cur = A.q; s = x; } } if (cur > w[c]) { w[c] = cur; a[c] = s.toString(); } }
      synchronized (tot) { tot[0] += n; tot[1] += bad; tot[2] += cl; for (int c = 0; c < CL.length; c++) if (w[c] > best[c]) { best[c] = w[c]; arg[c] = a[c]; } } }); t.start(); ts.add(t); }
    for (Thread t : ts) t.join(); System.out.printf(Locale.US, "CURVEATTACK cases=%d climbs=%d VIOLATIONS=%d %.0fs%nlargest (sup-node value)/(bound-node value) by piece width/r >= class:", tot[0], tot[2], tot[1], (System.nanoTime()-t0)/1e9); for (int c = 0; c < CL.length; c++) System.out.printf(Locale.US, "  %.1f: %.5f", CL[c], best[c]); System.out.println(); if (g.length > 3) for (String a : arg) System.out.println("  "+a);
  }
}
