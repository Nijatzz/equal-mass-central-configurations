import java.math.*; import java.util.*;
/** Skeptic: Lemmas 12 and 13 "for arbitrary multipliers". FCX = FC with one line added after slopes(): a hook that overwrites lambda and beta. The box has the solution in the
 *  corner where g = lambda^T DF makes the test as nearly successful as possible; it must never succeed. HookAttack solutions seconds threads seed (run with -Dlat=-1: always test) */
public final class HookAttack {
  static final int N = FCX.N, NC = 2*N; final FCX f = new FCX(); final double[] lam = new double[NC], g = new double[NC]; double[][] beta = new double[N*N][2]; long boxes, tests, bad, halves; double best = -1e99, bestHalf = -1e99;
  HookAttack() { f.hook = k -> { for (int v = 0; v < NC; v++) k.z[FCX.O_LAM+v] = (float)lam[v]; for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) for (int q = 0; q < 2; q++) k.z[FCX.O_M+8*(i*(i-1)/2+j)+q] = (float)beta[i*N+j][q]; }; }
  void slopes(double[] t, SplittableRandom r, double noise) {
    for (int v = 0; v < NC; v++) g[v] = lam[v];
    for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) { double x = t[2*i]-t[2*j], y = t[2*i+1]-t[2*j+1], s = x*x+y*y, k = 1/(s*Math.sqrt(s)), a = lam[2*i]-lam[2*j], b = lam[2*i+1]-lam[2*j+1], c = 3*(a*x+b*y)/s; double[] e = beta[i*N+j]; e[0] = k*(a-c*x); e[1] = k*(b-c*y); if (noise > 0) { e[0] += noise*(r.nextDouble()-.5); e[1] += noise*(r.nextDouble()-.5); }
      g[2*i] -= e[0]; g[2*i+1] -= e[1]; g[2*j] += e[0]; g[2*j+1] += e[1]; }
  }
  double test(BoxAttack.Lab L, double[] p, double[] w) {
    float[] b = BoxAttack.box(L, p, w); boxes++; f.load(b); int r = f.node(); if (r == 0) { if (bad++ < 2) System.out.println("VIOLATION: box with a solution called empty, slack/mr "+f.slack/f.mrx+" "+L.name); return f.slack/f.mrx; }
    if (f.slack == 0) return -1e9; tests++; double q = f.slack/f.mrx; best = Math.max(best, q);
    if (r == 1) { int c = f.split; float mid = (f.z[c]+f.z[NC+c])*.5f; double t = L.t[c]; boolean ex = L.lo[c] == L.hi[c]; for (int h = 0; h < 2; h++) if (h == 0 ? t < mid-1e-14 || ex && L.lo[c] <= mid : t > mid+1e-14 || ex && L.lo[c] >= mid) { halves++; if (((f.alive>>h)&1) == 0 && bad++ < 2) System.out.println("VIOLATION: half with a solution closed "+L.name); if (f.hx[h] > -1e29) bestHalf = Math.max(bestHalf, f.hx[h]/(2*f.mrx)); q = Math.max(q, f.hx[h]/(2*f.mrx)); } } return q;
  }
  static double lg(SplittableRandom r, double a, double b) { return Math.pow(10, a+(b-a)*r.nextDouble()); }
  public static void main(String[] a) throws Exception {
    List<String> names = new ArrayList<>(); List<BigDecimal[][]> W = BoxAttack.read(a[0], names); double sec = Double.parseDouble(a[1]); int th = Integer.parseInt(a[2]); long seed = Long.parseLong(a[3]), t0 = System.nanoTime(); HookAttack[] T = new HookAttack[th]; List<Thread> ts = new ArrayList<>(); List<BoxAttack.Lab> all = new ArrayList<>(); for (int k = 0; k < W.size(); k++) BoxAttack.forms(W.get(k), names.get(k), all);
    for (int q = 0; q < th; q++) { int Q = q; Thread t = new Thread(() -> { HookAttack A = T[Q] = new HookAttack(); SplittableRandom r = new SplittableRandom(seed*13+Q); double[] p = new double[NC], w = new double[NC];
      while ((System.nanoTime()-t0)/1e9 < sec) { int k = r.nextInt(W.size()); BoxAttack.Lab L = r.nextBoolean() ? all.get(r.nextInt(all.size())) : BoxAttack.any(W.get(k), r, names.get(k)); if (L == null) continue; double cur = -1e99, sc = lg(r, -5, -.3), no = r.nextInt(3) == 0 ? lg(r, -4, 1) : 0; double[] bl = new double[NC], bw = new double[NC]; int kind = r.nextInt(3);
        for (int v = 0; v < NC; v++) { bl[v] = kind == 0 ? 2*r.nextDouble()-1 : kind == 1 ? (r.nextInt(5) == 0 ? 2*r.nextDouble()-1 : 0) : (v%2 == 0 ? 1 : .3)*(1+.1*r.nextDouble()); bw[v] = sc*lg(r, -1, 0); }
        for (int s = 0; s < 60; s++) { double[] l = bl.clone(), x = bw.clone(); if (s > 0) for (int m = 1+r.nextInt(3); m > 0; m--) { int v = r.nextInt(NC); if (r.nextBoolean()) l[v] = r.nextInt(4) == 0 ? 0 : Math.max(-1, Math.min(1, l[v]+(r.nextDouble()-.5)*lg(r, -2, .3))); else x[v] = r.nextInt(6) == 0 ? 0 : Math.min(3, x[v]*lg(r, -1, 1)); }
          System.arraycopy(l, 0, A.lam, 0, NC); A.slopes(L.t, r, no); for (int v = 0; v < NC; v++) p[v] = r.nextInt(40) == 0 ? r.nextDouble() : A.g[v] > 0 ? 0 : 1; double y = A.test(L, p, x); if (y >= cur) { cur = y; bl = l; bw = x; } } } }); t.start(); ts.add(t); }
    for (Thread t : ts) t.join(); long[] s = new long[4]; double b = -1e99, h = -1e99; for (HookAttack A : T) { s[0] += A.boxes; s[1] += A.tests; s[2] += A.bad; s[3] += A.halves; b = Math.max(b, A.best); h = Math.max(h, A.bestHalf); }
    System.out.printf(Locale.US, "HOOKATTACK n=%d boxes=%d tests=%d halves with the solution=%d VIOLATIONS=%d largest slack/mr=%.4f, half slack/(2mr)=%.4f %.0fs%n", N, s[0], s[1], s[3], s[2], b, h, (System.nanoTime()-t0)/1e9);
  }
}
