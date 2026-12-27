import java.nio.file.*; import java.util.*; import java.util.concurrent.*;
// Test 4 (no proof): Newton / Levenberg-Marquardt from random starting points. Are there configurations that are not in the list? usage: n seconds seed listfile
public class T4 {
  static int n, m; static double[] known; static boolean[] sym;
  static double energy(double[] x) { double u = 0; for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) u += 1/Math.hypot(x[2*i]-x[2*j], x[2*i+1]-x[2*j+1]); return u; }
  static double sys(double[] x, double[] F, double[][] J) {
    for (int r = 0; r < m; r++) { F[r] = x[r]; Arrays.fill(J[r], 0); J[r][r] = 1; }
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) { double dx = x[2*i]-x[2*j], dy = x[2*i+1]-x[2*j+1], s = dx*dx+dy*dy, i3 = 1/(s*Math.sqrt(s)), fx = dx*i3, fy = dy*i3; F[2*i] -= fx; F[2*i+1] -= fy; F[2*j] += fx; F[2*j+1] += fy;
      double a = i3-3*dx*dx*i3/s, b = -3*dx*dy*i3/s, c = i3-3*dy*dy*i3/s; double[][] k = {{a, b}, {b, c}}; for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) { J[2*i+p][2*i+q] -= k[p][q]; J[2*i+p][2*j+q] += k[p][q]; J[2*j+p][2*j+q] -= k[p][q]; J[2*j+p][2*i+q] += k[p][q]; } }
    double t = 0; for (double f : F) t += f*f; return t;
  }
  static boolean solve(double[][] A, double[] b) { int k = b.length; for (int c = 0; c < k; c++) { int p = c; for (int r = c+1; r < k; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r; if (Math.abs(A[p][c]) < 1e-14) return false; double[] t = A[p]; A[p] = A[c]; A[c] = t; double y = b[p]; b[p] = b[c]; b[c] = y; for (int r = c+1; r < k; r++) { double f = A[r][c]/A[c][c]; if (f != 0) { for (int q = c; q < k; q++) A[r][q] -= f*A[c][q]; b[r] -= f*b[c]; } } } for (int c = k-1; c >= 0; c--) { for (int q = c+1; q < k; q++) b[c] -= A[c][q]*b[q]; b[c] /= A[c][c]; } return true; }
  public static void main(String[] a) throws Exception {
    n = Integer.parseInt(a[0]); m = 2*n; double sec = Double.parseDouble(a[1]); List<String> L = Files.readAllLines(Path.of(a[3])); known = new double[L.size()]; for (int k = 0; k < known.length; k++) known[k] = energy(Arrays.stream(L.get(k).split(" ")).mapToDouble(Double::parseDouble).toArray());
    long[] hits = new long[known.length], st = new long[3]; TreeMap<Double, double[]> fresh = new TreeMap<>(); long t0 = System.nanoTime(); Thread[] ts = new Thread[2];
    for (int w = 0; w < 2; w++) { final long seed = Long.parseLong(a[2])*2+w; ts[w] = new Thread(() -> { SplittableRandom r = new SplittableRandom(seed); double[] F = new double[m], G = new double[m]; double[][] J = new double[m][m], K = new double[m][m];
      while ((System.nanoTime()-t0)/1e9 < sec) { double[] x = new double[m]; double sc = .7+1.3*r.nextDouble(), sq = r.nextInt(3) == 0 ? .3+.7*r.nextDouble() : 1; for (int i = 0; i < n; i++) { double q = sc*Math.sqrt(r.nextDouble()), t = 2*Math.PI*r.nextDouble(); x[2*i] = q*Math.cos(t); x[2*i+1] = q*Math.sin(t)*sq; }
        double e = sys(x, F, J), mu = r.nextInt(2) == 0 ? 1e-3 : 1e-1; boolean plain = r.nextInt(2) == 0, ok = false; 
        for (int it = 0; it < 150; it++) { double[][] A = new double[m][m]; double[] b = new double[m]; if (plain) { for (int p = 0; p < m; p++) { for (int q = 0; q < m; q++) A[p][q] = J[p][q]; b[p] = -F[p]; } for (int p = 0; p < n; p++) for (int q = 0; q < n; q++) { A[2*p][2*q] += -x[2*p+1]*-x[2*q+1]; A[2*p][2*q+1] += -x[2*p+1]*x[2*q]; A[2*p+1][2*q] += x[2*p]*-x[2*q+1]; A[2*p+1][2*q+1] += x[2*p]*x[2*q]; } } else for (int p = 0; p < m; p++) { for (int q = 0; q < m; q++) { double s = 0; for (int k = 0; k < m; k++) s += J[k][p]*J[k][q]; A[p][q] = s; } A[p][p] += mu; double s = 0; for (int k = 0; k < m; k++) s -= J[k][p]*F[k]; b[p] = s; }
          if (!solve(A, b)) break; double nm = 0; for (double v : b) nm = Math.max(nm, Math.abs(v)); double cut = plain ? Math.min(1, .25/nm) : 1; double[] y = x.clone(); for (int k = 0; k < m; k++) y[k] += cut*b[k]; double e2 = sys(y, G, K); if (!(e2 < 1e300)) break;
          if (plain || e2 < e) { x = y; e = e2; double[] t = F; F = G; G = t; double[][] T = J; J = K; K = T; mu = Math.max(mu*.2, 1e-14); } else mu *= 5; if (e < 1e-24) { ok = true; break; } if (mu > 1e6) break; }
        synchronized (hits) { st[0]++; if (ok) { st[1]++; double u = energy(x); int k = 0; while (k < known.length && Math.abs(known[k]-u) > 1e-8) k++; if (k < known.length) hits[k]++; else { st[2]++; boolean in = false; for (double q : fresh.keySet()) if (Math.abs(q-u) < 1e-8) in = true; if (!in && fresh.size() < 50) fresh.put(u, x.clone()); } } }
      } }); ts[w].start(); } for (Thread t : ts) t.join();
    int seen = 0; long mn = Long.MAX_VALUE; for (long h : hits) { if (h > 0) seen++; mn = Math.min(mn, h); } System.out.printf("n=%d: %d starts, %d converged, known shapes found %d of %d (rarest %d times), solutions NOT in the list %d%n", n, st[0], st[1], seen, known.length, mn, st[2]); System.out.println("hits "+Arrays.toString(hits)); for (var q : fresh.entrySet()) System.out.println("NEW "+q.getKey()+" "+Arrays.toString(q.getValue()));
  }
}
