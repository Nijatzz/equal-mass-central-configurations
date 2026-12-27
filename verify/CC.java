import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.stream.*;

/**
 * Exhaustive, rounding-safe search for the planar central configurations of n equal masses:
 *     F_i(x) = x_i - sum_{j != i} f(x_i - x_j) = 0,   f(d) = d/|d|^3.
 * problem.md has the reduction and Lemmas 1-7, which the comments below refer to.
 *
 * Rounding. Java 17 arithmetic is strict IEEE-754 double, round to nearest, unit roundoff u = 2^-53, and Math.sqrt is
 * correctly rounded. No nonzero quantity here leaves [1e-250, 1e250] (box ends below 1e-30 are flushed outwards in
 * simple()), so every operation has relative error at most u. A bound computed with fewer than about 60 operations is made
 * safe by moving it outwards by E = 2^-46 = 128u times the sum of the magnitudes that went into it.
 */
public final class CC {
  static final double E = 0x1p-46, CLOSE = 1e-3, RHO = 1e-7;
  static final int EMPTY = 0, SPLIT = 1, SOLVED = 2;
  // Search settings. They change the size of the tree, never the validity of a step.
  static int PASSES = 2, GRID = 6; static double WNOISE = 2, WWIDTH = .1, WFAR = .1;

  // ---- The problem. Coordinate c = 2*body+q (q = 0: x, 1: y) equals sv[c]*u[vi[c]], or 0 if vi[c] < 0.
  // Equation c is multiplied by sr[c]*lambda[ri[c]], or left out if ri[c] < 0.
  final int n, a, m, nr, np; final boolean full; final int[] vi, ri, pi, pj, ord; final double[] sv, sr; final boolean[] rep;
  final double Rmin, Rmax; final double[] lo0, hi0;

  /** a < 0: all configurations (Lemma 1a). Otherwise a bodies on the mirror axis and (n-a)/2 mirror pairs (Lemma 1b). */
  CC(int n, int a) {
    this.n = n; this.a = a; full = a < 0; m = full ? 2*n-1 : n; nr = full ? 2*n : n; np = n*(n-1)/2;
    vi = new int[2*n]; ri = new int[2*n]; sv = new double[2*n]; sr = new double[2*n]; rep = new boolean[n];
    Arrays.fill(vi, -1); Arrays.fill(ri, -1); Arrays.fill(sv, 1); Arrays.fill(sr, 1); Arrays.fill(rep, true);
    Rmin = Math.sqrt((n-1)/(2*StrictMath.cbrt(n)))*(1-1e-9); Rmax = line(n)[0];                // Lemma 2; check.py verifies both in exact arithmetic
    List<Integer> o = new ArrayList<>(); lo0 = new double[m]; hi0 = new double[m]; Arrays.fill(lo0, -Rmax); Arrays.fill(hi0, Rmax);
    if (full) {                                             // u = (R, x1, y1, ..., x_{n-1}, y_{n-1}), body 0 = (R, 0)
      vi[0] = 0; for (int c = 2; c < 2*n; c++) vi[c] = c-1; for (int c = 0; c < 2*n; c++) ri[c] = c;
      for (int i = 1; i < n-1; i++) { o.add(vi[2*i]); o.add(vi[2*i+2]); } lo0[0] = Rmin; lo0[m-1] = 0;
    } else {                                                // u = (axis x's, then x, y of the upper body of each pair)
      for (int i = 0; i < a; i++) { vi[2*i] = ri[2*i] = i; if (i > 0) { o.add(i-1); o.add(i); } }
      for (int i = a; i < n; i += 2) {
        vi[2*i] = ri[2*i] = vi[2*i+2] = ri[2*i+2] = i; vi[2*i+1] = ri[2*i+1] = vi[2*i+3] = ri[2*i+3] = i+1; sv[2*i+3] = sr[2*i+3] = -1; rep[i+1] = false; lo0[i+1] = 0;
        if (i > a) { o.add(i-2); o.add(i); }
      }
    }
    ord = o.stream().mapToInt(x -> x).toArray(); pi = new int[np]; pj = new int[np]; int t = 0; for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) { pi[t] = i; pj[t++] = j; }
    L = new double[2*n]; H = new double[2*n]; D = new double[np][6]; A = new double[np][4]; near = new boolean[np]; comp = new int[n];
    cen = new double[m]; cn = new double[m]; rad = new double[m]; G = new double[m]; w = new double[m]; bb = new double[nr]; eps = new double[nr]; lam = new double[nr]; keep = new double[nr]; M = new double[nr][m]; S = new double[nr][m];
    ep = new double[np][2]; Q = new double[nr][nr]; Q0 = new double[nr][nr];
  }
  /** The comparison vector of Lemma 2: the configuration on a straight line, stretched by 1e-6, exactly antisymmetric. */
  static double[] line(int n) {
    double[] z = new double[n], s = new double[n]; for (int i = 0; i < n; i++) z[i] = (n-1-2*i)/2.;
    for (int k = 0; k < 4000; k++) { double[] f = z.clone(); for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) { double d = z[j]-z[i]; f[j] -= 1/(d*d); f[i] += 1/(d*d); } for (int i = 0; i < n; i++) z[i] -= .02*f[i]; }
    for (int i = 0; i < n; i++) s[i] = (z[i]-z[n-1-i])/2*(1+1e-6); return s;
  }

  // ---- Workspace, one CC object per thread
  final double[] L, H, cen, cn, rad, G, w, bb, eps, lam, keep; final double[][] D, A, M, S, ep, Q, Q0; final boolean[] near; final int[] comp; int split; double val, tot;
  static double sqlo(double a, double b) { return a <= 0 && b >= 0 ? 0 : Math.min(a*a, b*b); }
  static double sqhi(double a, double b) { return Math.max(a*a, b*b); }

  /**
   * EMPTY: no solution in the box. SPLIT: lo, hi were shrunk without losing a solution; bisect variable `split`.
   * SOLVED: the cube of radius RHO around the box centre contains the box and exactly one zero of the square system.
   */
  int step(double[] lo, double[] hi) {
    double before = width(lo, hi); boolean close;
    for (;;) {
      if (!simple(lo, hi)) return EMPTY;
      close = pairs(); if (!bodies(lo, hi, close)) return EMPTY;
      if (!close) { model(lo, hi); if (!multipliers(lo, hi)) return EMPTY; }
      double now = width(lo, hi), mx = 0; for (int v = 0; v < m; v++) mx = Math.max(mx, hi[v]-lo[v]);
      if (!close && mx < RHO && certify(centre(lo, hi))) return SOLVED;
      if (now > .8*before) break; before = now;
    }
    // which variable to bisect: the one that contributes most to the slack of the last multiplier test, or, while pairs may be close, a wide one, first of all of a close pair
    double sum = 0, best = -1; for (int v = 0; v < m; v++) w[v] = close ? 0 : Math.abs(G[v]);
    if (!close) for (int p = 0; p < np; p++) for (int q = 0; q < 2; q++) {
      double c = WNOISE*noise(p, q)*ep[p][q], t = 0; int[] cs = {2*pi[p], 2*pi[p]+1, 2*pj[p], 2*pj[p]+1}; for (int e : cs) if (vi[e] >= 0) t += rad[vi[e]]; if (t > 0) for (int e : cs) if (vi[e] >= 0) w[vi[e]] += c*rad[vi[e]]/t;
    }
    for (double x : w) sum += x;
    for (int v = 0; v < m; v++) { double x = hi[v]-lo[v], s = sum == 0 ? x : w[v]/sum+WWIDTH*x; if (close && !touched(v)) s *= WFAR; if (x < 1e-12) s = 0; if (s > best) { best = s; split = v; } }
    return SPLIT;
  }
  boolean touched(int v) { for (int p = 0; p < np; p++) if (near[p]) for (int q = 0; q < 2; q++) if (vi[2*pi[p]+q] == v || vi[2*pj[p]+q] == v) return true; return false; }
  static double width(double[] lo, double[] hi) { double s = 0; for (int v = 0; v < lo.length; v++) s += hi[v]-lo[v]; return s; }
  static double[] centre(double[] lo, double[] hi) { double[] c = new double[lo.length]; for (int v = 0; v < c.length; v++) c[v] = (lo[v]+hi[v])/2; return c; }

  /** Centre of mass at 0, the order of the bodies, and nobody further out than R. Also fills L, H, the coordinate ranges. */
  boolean simple(double[] lo, double[] hi) {
    for (int q = 0; q < (full ? 2 : 1); q++) {
      double s0 = 0, s1 = 0, s = 0; for (int i = 0; i < n; i++) { int v = vi[2*i+q]; if (v >= 0) { s0 += lo[v]; s1 += hi[v]; s += Math.max(Math.abs(lo[v]), Math.abs(hi[v])); } }
      s *= E; if (s0 > s || s1 < -s) return false;
      for (int i = 0; i < n; i++) { int v = vi[2*i+q]; if (v < 0 || !rep[i]) continue; double k = full || i < a ? 1 : 2, x = -(s1-k*hi[v])/k-2*s, y = -(s0-k*lo[v])/k+2*s; if (x > lo[v]) lo[v] = x; if (y < hi[v]) hi[v] = y; }
    }
    for (int t = 0; t < ord.length; t += 2) { int i = ord[t], j = ord[t+1]; if (lo[j] < lo[i]) lo[j] = lo[i]; if (hi[i] > hi[j]) hi[i] = hi[j]; }
    double R = full ? hi[0] : Rmax, far = 0;
    for (int i = full ? 1 : 0; i < n; i++) if (rep[i]) {
      int X = vi[2*i], Y = vi[2*i+1]; double x2 = sqlo(lo[X], hi[X]), y2 = Y < 0 ? 0 : sqlo(lo[Y], hi[Y]); far = Math.max(far, x2+y2);
      double x = Math.sqrt(Math.max(0, R*R*(1+E)-y2))*(1+E); if (hi[X] > x) hi[X] = x; if (lo[X] < -x) lo[X] = -x;
      if (Y >= 0) { double y = Math.sqrt(Math.max(0, R*R*(1+E)-x2))*(1+E); if (hi[Y] > y) hi[Y] = y; if (lo[Y] < -y) lo[Y] = -y; }
    }
    far = Math.sqrt(far)*(1-E); if (far > R) return false; if (full && far > lo[0]) lo[0] = far;
    for (int v = 0; v < m; v++) {
      if (lo[v] > hi[v]) return false;
      if (Math.abs(lo[v]) < 1e-30) lo[v] = lo[v] < 0 ? -1e-30 : 0; if (Math.abs(hi[v]) < 1e-30) hi[v] = hi[v] > 0 ? 1e-30 : 0;
      cen[v] = (lo[v]+hi[v])/2;
    }
    for (int c = 0; c < 2*n; c++) { int v = vi[c]; if (v < 0) L[c] = H[c] = 0; else if (sv[c] > 0) { L[c] = lo[v]; H[c] = hi[v]; } else { L[c] = -hi[v]; H[c] = -lo[v]; } }
    return true;
  }

  /** D[p] = {ranges of dx, dy, lower and upper bound of |d|^2}, A[p] = {ranges of f_x, f_y}. Returns true if some pair may be close. */
  boolean pairs() {
    boolean close = false;
    for (int p = 0; p < np; p++) {
      double[] d = D[p];
      for (int q = 0; q < 2; q++) {
        int c = 2*pi[p]+q, e = 2*pj[p]+q;
        if (vi[c] == vi[e]) { boolean same = vi[c] < 0 || sv[c] == sv[e]; d[2*q] = same ? 0 : 2*L[c]; d[2*q+1] = same ? 0 : 2*H[c]; }      // same variable: exact
        else { double x = L[c]-H[e], y = H[c]-L[e]; d[2*q] = x-Math.abs(x)*E; d[2*q+1] = y+Math.abs(y)*E; }
      }
      double x0 = sqlo(d[0], d[1]), x1 = sqhi(d[0], d[1]), y0 = sqlo(d[2], d[3]), y1 = sqhi(d[2], d[3]); d[4] = (x0+y0)*(1-E); d[5] = (x1+y1)*(1+E);
      near[p] = d[4] < CLOSE; if (near[p]) close = true; else { range(d[0], d[1], y0, y1, A[p], 0); range(d[2], d[3], x0, x1, A[p], 2); }
    }
    return close;
  }
  static double g(double x, double s) { double t = x*x+s; return x/(t*Math.sqrt(t)); }
  /**
   * Lemma 3: range of g(x,s) = x/(x^2+s)^1.5 for x in [x0,x1], s in [s0,s1]. For x >= 0, g falls with s and, in x, rises up to
   * sqrt(s/2) and then falls; g is odd in x. (A maximiser off by a rounding error changes the maximum only to second order.)
   */
  static void range(double x0, double x1, double s0, double s1, double[] out, int k) {
    double h = x1 >= 0 ? top(Math.max(x0, 0), x1, s0) : -Math.min(g(-x1, s1), g(-x0, s1)), l = x0 <= 0 ? -top(Math.max(-x1, 0), -x0, s0) : Math.min(g(x0, s1), g(x1, s1));
    out[k] = l-Math.abs(l)*E; out[k+1] = h+Math.abs(h)*E;
  }
  static double top(double a, double b, double s0) { return g(Math.min(Math.max(Math.sqrt(s0/2), a), b), s0); }

  /**
   * Bodies joined by chains of close pairs form a group C. A body on its own must lie in the range of the force sum.
   * A group must satisfy Lemma 4: sum_{i in C} (x_i-x_c).(x_i-e_i) = sum over pairs in C of 1/r, e_i = force from outside C.
   */
  boolean bodies(double[] lo, double[] hi, boolean close) {
    for (int i = 0; i < n; i++) comp[i] = i;
    for (boolean more = close; more; ) { more = false; for (int p = 0; p < np; p++) if (near[p] && comp[pi[p]] != comp[pj[p]]) { comp[pi[p]] = comp[pj[p]] = Math.min(comp[pi[p]], comp[pj[p]]); more = true; } }
    for (int c = 0; c < n; c++) {
      int k = 0; for (int i = 0; i < n; i++) if (comp[i] == c) k++;
      if (k == 0 || k == 1 && !rep[c]) continue;
      double upper = 0, inv = 0;
      for (int i = 0; i < n; i++) if (comp[i] == c) for (int q = 0; q < 2; q++) {
        double el = 0, eh = 0, ab = 0;
        for (int p = 0; p < np; p++) if (comp[pi[p]] != comp[pj[p]]) {
          double l = A[p][2*q], h = A[p][2*q+1]; if (pi[p] == i) { el += l; eh += h; } else if (pj[p] == i) { el -= h; eh -= l; } else continue; ab += Math.max(Math.abs(l), Math.abs(h));
        }
        el -= ab*E; eh += ab*E; int x = 2*i+q, y = 2*c+q, v = vi[x];
        if (k == 1) { if (el > H[x] || eh < L[x]) return false; if (v >= 0) { lo[v] = Math.max(lo[v], el); hi[v] = Math.min(hi[v], eh); if (lo[v] > hi[v]) return false; } continue; }
        if (i == c || v == vi[y] && (v < 0 || sv[x] == sv[y])) continue;                     // x_i - x_c = 0 in this coordinate
        double d0 = L[x]-H[y], d1 = H[x]-L[y], g0 = L[x]-eh, g1 = H[x]-el;
        upper += Math.max(Math.max(d0*g0, d0*g1), Math.max(d1*g0, d1*g1))+E*(Math.abs(d0)+Math.abs(d1))*(Math.abs(L[x])+Math.abs(H[x])+ab);
      }
      if (k == 1) continue;
      for (int p = 0; p < np; p++) if (comp[pi[p]] == c && comp[pj[p]] == c) inv += 1/Math.sqrt(D[p][5]);
      if (upper < inv*(1-E)) return false;                                                     // the E-terms in upper cover its products and its (at most 18) additions
    }
    return true;
  }

  /**
   * Lemma 5: linear model of the equations on the current box, in t = (u-cn)/rad in [-1,1]^m. For every lambda and every u in the box
   *   sum_c sr[c] lambda[ri[c]] F_c(u) = lambda.bb + lambda^T S t + N,
   *   |N| <= sum over pairs p, q of noise(p,q)*ep[p][q] + sum_r |lambda_r| eps_r.
   * The error ep of a pair enters with the difference of the multipliers of its two bodies, because +f and -f occur in their equations.
   */
  void model(double[] lo, double[] hi) {
    for (int r = 0; r < nr; r++) { bb[r] = eps[r] = 0; Arrays.fill(M[r], 0); }
    for (int c = 0; c < 2*n; c++) if (ri[c] >= 0 && vi[c] >= 0) { double k = sr[c]*sv[c]; bb[ri[c]] += k*cen[vi[c]]; M[ri[c]][vi[c]] += k; eps[ri[c]] += Math.abs(L[c])+Math.abs(H[c]); }
    for (int p = 0; p < np; p++) enclose(p);
    for (int v = 0; v < m; v++) { cn[v] = (lo[v]+hi[v])/2; rad[v] = Math.max(hi[v]-cn[v], cn[v]-lo[v])*(1+E)+1e-40; }
    for (int r = 0; r < nr; r++) {                           // move the centre from cen (box of the force bounds) to cn (box after shrinking)
      double z = bb[r], mag = Math.abs(z)+eps[r]; for (int v = 0; v < m; v++) { double x = cn[v]-cen[v]; z += M[r][v]*x; S[r][v] = M[r][v]*rad[v]; mag += Math.abs(M[r][v])*(Math.abs(x)+rad[v]); }
      bb[r] = z; eps[r] = 8*E*mag;
    }
  }
  final double[] nx = new double[10], ny = new double[10]; final double[][] F = new double[2][100];
  /**
   * Lemma 6: f_q(d) = al + bx (dx-px) + by (dy-py) +- ep on the difference box. The error is read off a grid: on each cell a function
   * differs from its bilinear interpolant by at most (cell width)^2/8 times its second derivative, in each direction.
   */
  void enclose(int p) {
    double[] d = D[p]; int I = 2*pi[p], J = 2*pj[p]; double px = pos(I)-pos(J), py = pos(I+1)-pos(J+1), w1 = d[1]-d[0], w2 = d[3]-d[2], ir2 = 1/d[4], ir = Math.sqrt(ir2), t = Math.max(w1, w2)*ir;
    int g = Math.min(GRID, t < .1 ? 2 : t < .25 ? 3 : t < .6 ? 4 : 6), gx = w1 == 0 ? 0 : g, gy = w2 == 0 ? 0 : g, N = gy+1; double e1 = 0, e2 = 0;
    for (int i = 0; i <= gx; i++) { nx[i] = i == 0 ? d[0] : i == gx ? d[1] : Math.min(d[0]+w1*i/gx, d[1]); if (i > 0) e1 = Math.max(e1, nx[i]-nx[i-1]); }
    for (int j = 0; j <= gy; j++) { ny[j] = j == 0 ? d[2] : j == gy ? d[3] : Math.min(d[2]+w2*j/gy, d[3]); if (j > 0) e2 = Math.max(e2, ny[j]-ny[j-1]); }
    e1 = e1*e1/8; e2 = e2*e2/8;
    for (int i = 0; i <= gx; i++) for (int j = 0; j <= gy; j++) { double x = nx[i], y = ny[j], s = 1/(x*x+y*y), c = s*Math.sqrt(s); F[0][i*N+j] = x*c; F[1][i*N+j] = y*c; }
    double x0 = sqlo(d[0], d[1]), x1 = sqhi(d[0], d[1]), y0 = sqlo(d[2], d[3]), y1 = sqhi(d[2], d[3]), k1 = ir2*ir2*ir2*ir, c4 = ir2*ir2;
    for (int q = 0; q < 2; q++) {
      double sx = 0, sy = 0, l = 1e300, h = -1e300; double[] f = F[q];
      if (gx > 0) { for (int j = 0; j <= gy; j++) sx += f[gx*N+j]-f[j]; sx /= w1*N; } if (gy > 0) { for (int i = 0; i <= gx; i++) sy += f[i*N+gy]-f[i*N]; sy /= w2*(gx+1); }
      for (int i = 0; i <= gx; i++) for (int j = 0; j <= gy; j++) { double z = f[i*N+j]-sx*(nx[i]-px)-sy*(ny[j]-py); if (z < l) l = z; if (z > h) h = z; }
      // f_x: second derivatives x(6x^2-9y^2)/r^7 and x(12y^2-3x^2)/r^7, at most 6/r^4 and 4.132/r^4 in size; f_y the same with x, y swapped
      double a0 = q == 0 ? d[0] : d[2], a1 = q == 0 ? d[1] : d[3], u0 = q == 0 ? x0 : y0, u1 = q == 0 ? x1 : y1, v0 = q == 0 ? y0 : x0, v1 = q == 0 ? y1 : x1, ea = q == 0 ? e1 : e2, eb = q == 0 ? e2 : e1;
      l -= (ea*up(a0, a1, 6*u0-9*v1, 6*u1-9*v0, 6*u1+9*v1, k1, 6*c4)+eb*up(a0, a1, 12*v0-3*u1, 12*v1-3*u0, 12*v1+3*u1, k1, 4.132*c4))*(1+16*E);
      h += (ea*up(-a1, -a0, 6*u0-9*v1, 6*u1-9*v0, 6*u1+9*v1, k1, 6*c4)+eb*up(-a1, -a0, 12*v0-3*u1, 12*v1-3*u0, 12*v1+3*u1, k1, 4.132*c4))*(1+16*E);
      double mag = ir2+Math.abs(sx)*(Math.abs(d[0])+Math.abs(d[1]))+Math.abs(sy)*(Math.abs(d[2])+Math.abs(d[3])), al = (l+h)/2, e = (h-l)/2, half = (A[p][2*q+1]-A[p][2*q])/2;
      if (half <= e) { al = (A[p][2*q]+A[p][2*q+1])/2; e = half; sx = sy = 0; }              // the plain range is better; otherwise h-l < 2 ir2, so |l|, |h| and their rounding are of size mag
      ep[p][q] = e+4*E*mag; row(I+q, -1, al, sx, sy, I, J, mag); row(J+q, 1, al, sx, sy, I, J, mag);
    }
  }
  /** max(0, upper bound of z c r^-7) for z in [a,b], c in [c0,c1] (computed with rounding error at most E*cm), r^-7 <= k1, clipped at cap */
  static double up(double a, double b, double c0, double c1, double cm, double k1, double cap) {
    c0 -= E*cm; c1 += E*cm; double z = Math.max(Math.max(a*c0, a*c1), Math.max(b*c0, b*c1)); return z <= 0 ? 0 : Math.min(z*k1, cap)*(1+16*E);
  }
  double pos(int c) { return vi[c] < 0 ? 0 : sv[c]*cen[vi[c]]; }
  void row(int c, double s, double al, double sx, double sy, int I, int J, double mag) {
    int r = ri[c]; if (r < 0) return; s *= sr[c]; bb[r] += s*al; eps[r] += mag; sx *= s; sy *= s; double[] z = M[r];
    if (vi[I] >= 0) z[vi[I]] += sx*sv[I]; if (vi[I+1] >= 0) z[vi[I+1]] += sy*sv[I+1]; if (vi[J] >= 0) z[vi[J]] -= sx*sv[J]; if (vi[J+1] >= 0) z[vi[J+1]] -= sy*sv[J+1];
  }
  double noise(int p, int q) { int c = 2*pi[p]+q, e = 2*pj[p]+q; return Math.abs((ri[c] < 0 ? 0 : sr[c]*lam[ri[c]])-(ri[e] < 0 ? 0 : sr[e]*lam[ri[e]])); }

  /** For the current lam: val = lambda.bb, G = lambda^T S, tot >= |N| including the rounding of val and G. After an overflow tot = infinity, so nothing is excluded. */
  void combine() {
    double z = 0, t = 0; Arrays.fill(G, 0); for (int r = 0; r < nr; r++) { double x = lam[r]; z += x*bb[r]; t += Math.abs(x)*eps[r]; double[] s = S[r]; for (int v = 0; v < m; v++) G[v] += x*s[v]; }
    for (int p = 0; p < np; p++) t += noise(p, 0)*ep[p][0]+noise(p, 1)*ep[p][1]; val = z; tot = Math.abs(z) < 1e200 && t < 1e200 ? t*(1+E)+1e-200 : Double.POSITIVE_INFINITY;
  }
  /** At a solution 0 = val + G.t + N. Any multipliers may be used, so how lam is found needs no proof. */
  boolean multipliers(double[] lo, double[] hi) {
    Arrays.fill(w, 1); double t = 1;
    for (int k = 0; k <= PASSES; k++) {                      // least squares first, then reweighted towards the best possible test
      gram(Q, k > 0, t); if (k == 0) for (int r = 0; r < nr; r++) System.arraycopy(Q[r], 0, Q0[r], 0, nr);
      if (!cholesky(Q)) break; System.arraycopy(bb, 0, lam, 0, nr); solve(Q); combine(); t = tot; for (double x : G) t += Math.abs(x);
      if (Math.abs(val) > t*(1+E)) return false;
      if (Math.abs(val) < .3*t || t == 0) break; for (int v = 0; v < m; v++) w[v] = 1/(Math.abs(G[v])/t+.01);
    }
    System.arraycopy(lam, 0, keep, 0, nr); double[] g0 = G.clone();
    if (cholesky(Q0)) for (int k = 0; k < m; k++) {          // shrink variable k: G_k t_k = -val - (the other terms)
      for (int r = 0; r < nr; r++) lam[r] = S[r][k]; solve(Q0); combine(); double gk = G[k]; if (!(gk > 1e-9)) continue; t = tot; for (int v = 0; v < m; v++) if (v != k) t += Math.abs(G[v]); t *= 1+E;
      double x = rad[k]*((-val-t)/gk), y = rad[k]*((-val+t)/gk), e = E*(Math.abs(cn[k])+Math.abs(x)+Math.abs(y)); x = cn[k]+x-e; y = cn[k]+y+e;
      if (x > lo[k]) lo[k] = x; if (y < hi[k]) hi[k] = y; if (lo[k] > hi[k]) return false;
    }
    System.arraycopy(keep, 0, lam, 0, nr); System.arraycopy(g0, 0, G, 0, m); return true;
  }
  void gram(double[][] Q, boolean weighted, double t) {
    for (int r = 0; r < nr; r++) for (int s = 0; s <= r; s++) { double z = 0; double[] x = S[r], y = S[s]; for (int v = 0; v < m; v++) z += x[v]*y[v]*w[v]; Q[r][s] = z; }
    for (int p = 0; p < np; p++) for (int q = 0; q < 2; q++) {
      double e = ep[p][q], k = weighted ? e*e/(noise(p, q)*e/t+.01) : e*e; int c = 2*pi[p]+q, d = 2*pj[p]+q, i = ri[c], j = ri[d];
      if (i >= 0) Q[i][i] += k; if (j >= 0) Q[j][j] += k; if (i >= 0 && j >= 0) { double z = -k*sr[c]*sr[d]; if (i == j) Q[i][i] += 2*z; else Q[Math.max(i, j)][Math.min(i, j)] += z; }
    }
    for (int r = 0; r < nr; r++) Q[r][r] += eps[r]*eps[r]+1e-14*Q[r][r]+1e-100;
  }
  boolean cholesky(double[][] Q) {
    for (int i = 0; i < nr; i++) for (int j = 0; j <= i; j++) { double z = Q[i][j]; double[] x = Q[i], y = Q[j]; for (int k = 0; k < j; k++) z -= x[k]*y[k]; if (i == j) { if (!(z > 0)) return false; x[i] = Math.sqrt(z); } else x[j] = z/y[j]; }
    return true;
  }
  void solve(double[][] Q) {
    for (int i = 0; i < nr; i++) { double z = lam[i]; for (int k = 0; k < i; k++) z -= Q[i][k]*lam[k]; lam[i] = z/Q[i][i]; }
    for (int i = nr-1; i >= 0; i--) { double z = lam[i]; for (int k = i+1; k < nr; k++) z -= Q[k][i]*lam[k]; lam[i] = z/Q[i][i]; }
  }

  /** Lemma 7 (Krawczyk): true proves that the cube of radius RHO around c holds exactly one zero of the square system (full mode: without F_0y). */
  double[] newton;                                           // Newton step at c, used by fuzz() only
  boolean certify(double[] c) {
    newton = new double[m];
    double[] f = new double[m], err = new double[m]; double[][] J = new double[m][2*m];
    for (int i = 0; i < n; i++) if (rep[i]) for (int q = 0; q < 2; q++) {
      int C = 2*i+q; if (ri[C] < 0 || full && C == 1) continue; int r = full && C > 1 ? C-1 : ri[C]; if (vi[C] >= 0) { f[r] += c[vi[C]]; J[r][vi[C]] += 1; err[r] += 8*E*(1+Math.abs(c[vi[C]])); }
      for (int j = 0; j < n; j++) if (j != i) {
        double[] d = new double[2]; for (int e = 0; e < 2; e++) d[e] = (vi[2*i+e] < 0 ? 0 : sv[2*i+e]*c[vi[2*i+e]])-(vi[2*j+e] < 0 ? 0 : sv[2*j+e]*c[vi[2*j+e]]);
        double r2 = d[0]*d[0]+d[1]*d[1], R = Math.sqrt(r2), i3 = 1/(r2*R), rm = R*(1-E)-4*RHO; if (!(rm > .01)) return false; f[r] -= d[q]*i3;
        for (int e = 0; e < 2; e++) { double k = (e == q ? i3 : 0)-3*d[q]*d[e]*i3/r2; if (vi[2*i+e] >= 0) J[r][vi[2*i+e]] -= k*sv[2*i+e]; if (vi[2*j+e] >= 0) J[r][vi[2*j+e]] += k*sv[2*j+e]; }
        err[r] += 100*RHO*RHO/(rm*rm*rm*rm)+16*E*(i3*R+i3*RHO);                               // second derivatives of f are at most 6/r^4; d moves by at most 2 RHO per coordinate
      }
    }
    double[][] W = new double[m][]; for (int r = 0; r < m; r++) { J[r][m+r] = 1; W[r] = J[r].clone(); }
    for (int k = 0; k < m; k++) {                            // approximate inverse Y (any Y is allowed)
      int b = k; for (int r = k+1; r < m; r++) if (Math.abs(W[r][k]) > Math.abs(W[b][k])) b = r; double[] x = W[b]; W[b] = W[k]; W[k] = x; double z = x[k]; if (Math.abs(z) < 1e-12) return false;
      for (int j = 0; j < 2*m; j++) x[j] /= z; for (int r = 0; r < m; r++) if (r != k) { double y = W[r][k]; if (y != 0) for (int j = 0; j < 2*m; j++) W[r][j] -= y*x[j]; }
    }
    for (int v = 0; v < m; v++) for (int r = 0; r < m; r++) newton[v] += W[v][m+r]*f[r];
    for (int v = 0; v < m; v++) {
      double z = 0, t = 0; for (int r = 0; r < m; r++) { double y = W[v][m+r], s = 0; for (int k = 0; k < m; k++) s += Math.abs(J[r][k]); z += y*f[r]; t += Math.abs(y)*(err[r]+E*(Math.abs(f[r])+RHO*s)); }
      for (int k = 0; k < m; k++) { double e = v == k ? 1 : 0; for (int r = 0; r < m; r++) e -= W[v][m+r]*J[r][k]; t += Math.abs(e)*RHO; }
      if (!((Math.abs(z)+t)*(1+E)+2*E*RHO < RHO)) return false;
    }
    return true;
  }

  // ---- The tree. A node is named by its path: '0' = lower half, '1' = upper half of the split variable of its parent.
  static final class Entry { String path, next = "-"; long boxes; List<double[]> sols = new ArrayList<>(); String undecided = ""; }
  double[][] boxOf(String path) {
    double[][] b = {lo0.clone(), hi0.clone()};
    for (char ch : path.toCharArray()) { if (step(b[0], b[1]) != SPLIT) throw new IllegalArgumentException("no such node: "+path); half(b, split, ch); }
    return b;
  }
  static void half(double[][] b, int v, char ch) { double z = (b[0][v]+b[1][v])/2; if (ch == '0') b[1][v] = z; else b[0][v] = z; }
  /** Depth first, lower half first, at most cap nodes. next = path of the first node not yet processed; the '1' siblings of its '0' steps below `path` are open too. */
  Entry run(String path, long cap) {
    Entry e = new Entry(); e.path = path; ArrayDeque<Object[]> st = new ArrayDeque<>(); st.push(new Object[]{boxOf(path), path});
    while (!st.isEmpty()) {
      Object[] o = st.peek(); if (e.boxes == cap) { e.next = (String)o[1]; break; } st.pop(); double[][] b = (double[][])o[0]; String s = (String)o[1]; e.boxes++; int r = step(b[0], b[1]);
      if (r == EMPTY) continue; if (r == SOLVED) { e.sols.add(centre(b[0], b[1])); continue; }
      int v = split; if (b[1][v]-b[0][v] < 1e-11) { e.undecided += " "+s; continue; }
      double[][] c = {b[0].clone(), b[1].clone()}; half(b, v, '1'); half(c, v, '0'); st.push(new Object[]{b, s+"1"}); st.push(new Object[]{c, s+"0"});
    }
    return e;
  }
  static String line(Entry e) {
    StringBuilder s = new StringBuilder("E \""+e.path+"\" "+e.boxes+" \""+e.next+"\""+(e.undecided.isEmpty() ? "" : " UNDECIDED"+e.undecided));
    for (double[] u : e.sols) { s.append(" |"); for (double x : u) s.append(' ').append(x); } return s.toString();
  }
  static List<String> open(String path, String next) {
    List<String> o = new ArrayList<>(); if (next.equals("-")) return o; o.add(next); for (int k = path.length(); k < next.length(); k++) if (next.charAt(k) == '0') o.add(next.substring(0, k)+"1"); return o;
  }

  /** Work through a ledger: one line per entry, resumable. Stops handing out work after `seconds`. */
  static void ledger(int n, int a, long cap, int threads, double seconds, Path file, boolean quiet) throws Exception {
    Map<String,String> done = new HashMap<>(); String head = "H "+n+" "+a+" "+cap; long t0 = System.nanoTime(); long[] boxes = {0, 0};
    if (Files.exists(file)) { String s = Files.readString(file); int k = s.lastIndexOf('\n')+1; if (k < s.length()) Files.writeString(file, s.substring(0, k)); }      // a line cut short by a crash is recomputed
    if (Files.exists(file)) { List<String> ls = Files.readAllLines(file); if (ls.isEmpty() || !ls.get(0).equals(head)) throw new IllegalStateException("ledger header is not "+head); for (String s : ls) if (s.startsWith("E ")) { String[] p = s.split("\"", -1); done.put(p[1], p[3]); boxes[0] += Long.parseLong(p[2].trim()); } }
    PriorityQueue<String> todo = new PriorityQueue<>(Comparator.comparingInt(String::length)); Deque<String> scan = new ArrayDeque<>(List.of("")); while (!scan.isEmpty()) { String s = scan.pop(); if (done.containsKey(s)) scan.addAll(open(s, done.get(s))); else todo.add(s); }
    try (PrintWriter w = new PrintWriter(new BufferedWriter(new FileWriter(file.toFile(), true)))) {
      if (done.isEmpty() && Files.size(file) == 0) w.println(head); w.flush(); int[] busy = {0}; List<Thread> ts = new ArrayList<>(); Object lock = new Object(); Throwable[] bad = {null};
      for (int k = 0; k < threads; k++) { Thread th = new Thread(() -> {
        CC c = new CC(n, a);
        for (;;) {
          String s; synchronized (lock) { while (todo.isEmpty() && busy[0] > 0 && bad[0] == null) try { lock.wait(); } catch (InterruptedException x) { return; } if (todo.isEmpty() || bad[0] != null || (System.nanoTime()-t0)/1e9 > seconds) return; s = todo.poll(); busy[0]++; }
          Entry e = null; Throwable err = null; try { e = c.run(s, cap); } catch (Throwable x) { err = x; }
          synchronized (lock) { busy[0]--; if (err != null) bad[0] = err; else { w.println(line(e)); w.flush(); todo.addAll(open(s, e.next)); boxes[0] += e.boxes; boxes[1] += e.boxes; } lock.notifyAll(); }
        } }); th.start(); ts.add(th); }
      long next = 60; for (Thread th : ts) while (th.isAlive()) { th.join(1000); double s = (System.nanoTime()-t0)/1e9; if (!quiet && s > next) { next += 60; synchronized (lock) { System.out.printf(Locale.US, "[%5.0fs] boxes %.4g (%.3g per s), open cells %d%n", s, (double)boxes[0], boxes[1]/s, todo.size()+busy[0]); } } }
      if (bad[0] != null) throw new RuntimeException(bad[0]);
    }
    System.out.printf(Locale.US, "LEDGER n=%d family=%d boxes=%d open=%d wall=%.1fs%n", n, a, boxes[0], todo.size(), (System.nanoTime()-t0)/1e9);
  }

  // ---- Tools that are not part of the proof
  /** Unbiased estimate of the tree size: level by level, keeping at most K random nodes per level. Returns {nodes, nodes visited, seconds}. */
  double[] estimate(int K, long seed) {
    SplittableRandom rnd = new SplittableRandom(seed); List<double[][]> X = new ArrayList<>(); X.add(new double[][]{lo0.clone(), hi0.clone()}); double wt = 1, nodes = 0; long seen = 0, t0 = System.nanoTime();
    while (!X.isEmpty()) {
      int c = X.size(); if (c > K) { for (int i = 0; i < K; i++) Collections.swap(X, i, i+rnd.nextInt(c-i)); wt *= (double)c/K; X = X.subList(0, K); }
      nodes += wt*X.size(); seen += X.size(); List<double[][]> Y = new ArrayList<>();
      for (double[][] b : X) if (step(b[0], b[1]) == SPLIT && b[1][split]-b[0][split] > 1e-11) { double[][] d = {b[0].clone(), b[1].clone()}; half(b, split, '1'); half(d, split, '0'); Y.add(b); Y.add(d); }
      X = Y;
    }
    return new double[]{nodes, seen, (System.nanoTime()-t0)/1e9};
  }
  /** Random boxes around a known solution u: step() must never answer EMPTY. Returns the number of failures. */
  long fuzz(double[] u, int reps, long seed) {
    SplittableRandom r = new SplittableRandom(seed); long bad = 0; u = u.clone(); double far = 0; for (int k = 0; k < 4; k++) { certify(u); for (int v = 0; v < m; v++) { u[v] -= newton[v]; if (k == 0) far = Math.max(far, Math.abs(newton[v])); } }
    if (far > RHO) return reps;                              // the listed point is not within RHO of a solution
    for (int k = 0; k < reps; k++) {
      double s = Math.pow(10, -7*r.nextDouble()+.3); double[][] b = {new double[m], new double[m]}; for (int v = 0; v < m; v++) { double h = s*Math.pow(10, -1.5*r.nextDouble()); if (r.nextInt(8) == 0) h = 0; double x = r.nextDouble(); if (r.nextInt(6) == 0) x = r.nextInt(2); b[0][v] = Math.max(lo0[v], u[v]-x*h-1e-13); b[1][v] = Math.min(hi0[v], u[v]+(1-x)*h+1e-13); }
      if (step(b[0], b[1]) == EMPTY) bad++; else for (int v = 0; v < m; v++) if (b[0][v] > u[v]+1e-13 || b[1][v] < u[v]-1e-13) { bad++; break; }
    }
    return bad;
  }

  public static void main(String[] g) throws Exception {
    if (Runtime.version().feature() < 17) throw new IllegalStateException("Java 17 or later is needed for strict floating point");
    int n = Integer.parseInt(g[1]), a = Integer.parseInt(g[2]); long t0 = System.nanoTime();
    switch (g[0]) {
      case "ledger": ledger(n, a, Long.parseLong(g[3]), Integer.parseInt(g[4]), Double.parseDouble(g[5]), Path.of(g[6]), g.length > 7); break;
      case "replay": {                                       // replay n a cap threads seconds file: recompute randomly chosen entries, compare them character by character
        List<String> ls = new ArrayList<>(Files.readAllLines(Path.of(g[6]))); ls.removeIf(s -> !s.startsWith("E ")); Collections.shuffle(ls, new Random()); long cap = Long.parseLong(g[3]); double sec = Double.parseDouble(g[5]); long[] k = {0, 0};
        ExecutorService ex = Executors.newFixedThreadPool(Integer.parseInt(g[4])); ThreadLocal<CC> cc = ThreadLocal.withInitial(() -> new CC(n, a));
        for (String s : ls) ex.submit(() -> { if ((System.nanoTime()-t0)/1e9 > sec) return; boolean ok; try { ok = line(cc.get().run(s.split("\"", -1)[1], cap)).equals(s); } catch (Exception x) { ok = false; } synchronized (k) { k[0]++; if (!ok) { k[1]++; System.out.println("MISMATCH "+s.split("\"", -1)[1]); } } });
        ex.shutdown(); ex.awaitTermination(1, TimeUnit.DAYS); System.out.println("REPLAY entries="+ls.size()+" recomputed="+k[0]+" mismatches="+k[1]); break;
      }
      case "estimate": {                                     // estimate n a K reps threads
        int K = Integer.parseInt(g[3]), reps = Integer.parseInt(g[4]); ForkJoinPool pool = new ForkJoinPool(Integer.parseInt(g[5])); double[][] r = pool.submit(() -> IntStream.range(0, reps).parallel().mapToObj(s -> new CC(n, a).estimate(K, s+t0)).toArray(double[][]::new)).get();
        double mu = 0, sd = 0, us = 0; for (double[] x : r) { mu += x[0]/reps; us += x[2]/x[1]/reps*1e6; } for (double[] x : r) sd += (x[0]-mu)*(x[0]-mu); System.out.printf(Locale.US, "ESTIMATE n=%d family=%d boxes=%.3g +- %.2g, %.1f us per box, %.3g cpu-hours%n", n, a, mu, Math.sqrt(sd/Math.max(1, reps-1)/reps), us, mu*us/3.6e9); break;
      }
      case "fuzz": {                                         // fuzz n a reps file: random boxes around every solution listed in a ledger
        List<double[]> us = new ArrayList<>(); for (String s : Files.readAllLines(Path.of(g[4]))) if (s.startsWith("E ")) { String[] p = s.split("\\|"); for (int k = 1; k < p.length; k++) us.add(Arrays.stream(p[k].trim().split(" ")).mapToDouble(Double::parseDouble).toArray()); }
        long bad = IntStream.range(0, us.size()).parallel().mapToLong(k -> new CC(n, a).fuzz(us.get(k), Integer.parseInt(g[3]), k)).sum(); System.out.println("FUZZ solutions="+us.size()+" boxes="+us.size()*Long.parseLong(g[3])+" failures="+bad); break;
      }
      case "bounds": { CC c = new CC(n, a); System.out.print("BOUNDS "+c.Rmin+" "+c.Rmax); for (double z : line(n)) System.out.print(" "+z); System.out.println(); break; }
      default: throw new IllegalArgumentException(g[0]);
    }
  }
}
