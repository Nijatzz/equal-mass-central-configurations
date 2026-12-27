import java.util.*; import java.util.stream.*;
/** How much of each rounding margin is really used, in units of u times the size of the terms: float result of verify/core.inc against the same formula in double. */
public class R {
  static final double U = 0x1p-24, E = 128*U;
  static double g(double x, double s) { double t = x*x+s; return x/(t*Math.sqrt(t)); }
  static synchronized void up(double[] w, int k, double v) { if (v > w[k]) w[k] = v; }
  static float rnd(SplittableRandom r, double size) { return (float)((r.nextDouble()*2-1)*size*Math.pow(2, -r.nextInt(12)*r.nextInt(2))); }
  public static void main(String[] a) throws Exception {
    double[] w = new double[12]; int T = 64; long N = Long.parseLong(a[0]);
    IntStream.range(0, T).parallel().forEach(th -> { SplittableRandom r = new SplittableRandom(7+th); double[] v = new double[12];
      for (long q = 0; q < N/T; q++) {
        // Lemma 7: fhi. exact squares of the ends of the other coordinate
        float x0 = rnd(r, 5), x1 = rnd(r, 5), y0 = rnd(r, 5), y1 = rnd(r, 5), m = (float)(.1565+r.nextDouble()*r.nextDouble()*4); if (x0 > x1) { float t = x0; x0 = x1; x1 = t; } if (y0 > y1) { float t = y0; y0 = y1; y1 = t; }
        float s0 = FC.sqlo(y0, y1), s1 = FC.sqhi(y0, y1); double S0 = y0 <= 0 && y1 >= 0 ? 0 : Math.min((double)y0*y0, (double)y1*y1), S1 = Math.max((double)y0*y0, (double)y1*y1);
        if (Math.max((double)x0*x0, (double)x1*x1)+S1 > m*1.01) {
          double Q = Math.sqrt(Math.max(0, m-S0)), h; if (x1 >= 0) { double l = Math.max(Math.max(x0, 0), Q); h = x1 <= Q ? x1*Math.pow(m, -1.5) : g(Math.min(Math.max(Math.sqrt(S0/2), l), x1), S0); } else h = -Math.min(g(-x1, S1), g(-x0, S1));
          boolean ok = x1 >= 0 || (double)x1*x1+S1 >= .1; if (h != 0 && ok) v[0] = Math.max(v[0], 128-(FC.fhi(x0, x1, s0, s1, m)-h)/(U*Math.abs(h)));
        }
        // nodes and curvature on one edge: exact alpha, float alpha
        float l1 = rnd(r, 1), l2 = rnd(r, 1), l3 = rnd(r, 1), l4 = rnd(r, 1), al = l1-l2, be = l3-l4, B = rnd(r, 8), C = rnd(r, 8), fix = y0; double Al = (double)l1-l2, Be = (double)l3-l4;
        float e = FC.edge(fix, x0, x1, al, be, B, m); double H = Math.hypot(Al, Be); if (e > -1e29f && H > 1e-6) {
          // exact value of the same formula with the nodes the program uses
          float ff = fix*fix, k = m-ff*(1+FC.E), gg = k > 1e-30f ? k*FC.rs(k)*(1-2*FC.E) : 0, A = x0, D = x1; int two = 0; if (gg > 0) { int L = A <= -gg ? 1 : 0, Rr = D >= gg ? 1 : 0; two = L*Rr; if (two == 0) { if (L != 0) D = Math.min(D, -gg); else A = Math.max(A, gg); } if (gg*(double)gg+(double)fix*fix >= m) up(w, 11, 1); }
          int GE = FC.GE; float d1 = two != 0 ? (-gg-A)*(2f/GE) : (D-A)*(1f/(GE+1)), p2 = two != 0 ? gg : A+(float)(GE/2+1)*d1, d2 = two != 0 ? (D-gg)*(2f/GE) : d1; double best = -1e300, top = 0, pv = 0, pu = 0, ps = 0, curv = 0, node = -1e300; float px = 0;
          for (int i = 0; i <= GE+1; i++) { float x = i <= GE/2 ? A+(float)i*d1 : p2+(float)(i-GE/2-1)*d2; if (i == GE/2 && two != 0) x = -gg; if (i == GE+1) x = D;
            double rr = (double)x*x+(double)fix*fix, s = 1/rr, f = (Al*x+Be*fix)*s*Math.sqrt(s)-(double)B*x, u = (double)x*x*s; top = Math.max(top, s);
            if (i > 0 && (i != GE/2+1 || two == 0)) { double wd = (double)x-px, t = px*(double)x <= 0 ? 1/((double)fix*fix) : Math.max(ps, s), cu = .375*H*wd*wd*(1+Math.max(pu, u))*t*t; if (Math.max(pv, f)+cu > best) { best = Math.max(pv, f)+cu; curv = cu; } }
            pv = f; ps = s; pu = u; px = x; }
          double scale = H*top+Math.abs(B)*Math.max(Math.abs(A), Math.abs(D)), lost = (E*(curv+scale)-(e-best))/U;     // roundings that the two margins had to pay for
          v[1] = Math.max(v[1], lost/(scale+curv));     // relative to the sum of both terms, because both margins are E times these
        }
        // circle: true maximum of the linear function over the arcs inside the rectangle (points where the maximum can be: gradient direction, crossings with the edges)
        float ci = FC.circle(x0, x1, y0, y1, al, be, B, C, m); if (ci > -1e29f && H > 1e-6) { double c = Math.pow(m, -1.5), ga = Al*c-B, gb = Be*c-C, X = Math.max(Math.abs(x0), Math.abs(x1)), Y = Math.max(Math.abs(y0), Math.abs(y1)), rm = Math.sqrt(m), S = -1e300, gn = Math.hypot(ga, gb);
          double px = rm*ga/gn, py = rm*gb/gn; if (px >= x0 && px <= x1 && py >= y0 && py <= y1) S = gn*rm;
          for (int k = 0; k < 4; k++) { double f = k == 0 ? y0 : k == 1 ? y1 : k == 2 ? x0 : x1, o = (double)m-f*f; if (o < 0) continue; o = Math.sqrt(o); for (int sg = -1; sg <= 1; sg += 2) { double qx = k < 2 ? sg*o : f, qy = k < 2 ? f : sg*o; if (qx >= x0 && qx <= x1 && qy >= y0 && qy <= y1) S = Math.max(S, ga*qx+gb*qy); } }
          double ee = (Math.abs(Al)*c+Math.abs(B))*X+(Math.abs(Be)*c+Math.abs(C))*Y, uu = gn*rm; if (S > -1e299) { v[3] = Math.max(v[3], 128-(ci-S)/(U*(ee+uu))); v[4]++; } }
      }
      for (int k = 0; k < 4; k++) up(w, k, v[k]); synchronized (R.class) { w[4] += v[4]; } });
    System.out.printf("circle: %.0f cases%n", w[4]); System.out.printf(Locale.US, "largest error in units of u: forces (Lemma 7) %.2f, edges %.2f (without the constant), circle %.2f (against the exact maximum on the arcs in the rectangle); crossing point too large: %s%n", w[0], w[1], w[3], w[11] > 0);
    // the test (5) and its halves: the float sums against the same sums in double, on boxes of the real search
    double[] z = new double[4]; long[] cnt = new long[2]; List<float[]> roots = Arrays.asList(FC.roots());
    IntStream.range(0, 48).parallel().forEach(th -> { SplittableRandom r = new SplittableRandom(99+th); FC f = new FC(); long end = System.nanoTime()+(long)(Double.parseDouble(a[1])*1e9/8); double worst = 0; long k = 0;
      while (System.nanoTime() < end) { float[] b = roots.get(r.nextInt(roots.size())); for (int d = 0; d < 80; d++) { f.load(b); f.slack = 0; int o = f.node();
          if (f.slack != 0) { double val = 0, G = 0, M = 0, S = 0; double[] ge = new double[FC.NC]; for (int c = 0; c < FC.NC; c++) { double l = f.z[FC.O_LAM+c]; val += l*f.z[FC.O_CEN+c]; ge[c] = l; M += Math.abs(l)*(Math.abs((double)f.z[FC.O_CEN+c])+f.z[FC.O_RAD+c]); }
            for (int i = 1; i < FC.N; i++) for (int j = 0; j < i; j++) { int p = FC.pr(i, j); double u = f.z[FC.O_UP+p]; S += u; M += Math.abs(u); for (int q = 0; q < 2; q++) { double be = f.z[FC.O_M+8*p+q]; ge[2*i+q] -= be; ge[2*j+q] += be; M += Math.abs(be)*(Math.abs((double)f.z[FC.O_CEN+2*i+q]-f.z[FC.O_CEN+2*j+q])+f.z[FC.O_RAD+2*i+q]+f.z[FC.O_RAD+2*j+q]); } }
            for (int c = 0; c < FC.NC; c++) G += Math.abs(ge[c])*f.z[FC.O_RAD+c]; worst = Math.max(worst, Math.abs(f.slack-(val-S-G))/(U*M)); k++; }
          if (o != 1) break; List<float[]> ks = f.kids(); b = ks.get(r.nextInt(ks.size())); } }
      up(z, 0, worst); synchronized (cnt) { cnt[0] += k; } });
    System.out.printf(Locale.US, "test (5) without the pair bounds: largest error %.2f u M in %d boxes%n", z[0], cnt[0]);
  }
}
