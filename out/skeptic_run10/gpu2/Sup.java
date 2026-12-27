/** Skeptic: supremum of phi(x,y) = (p x + q y)/r^3 - B x - C y over [x0,x1]x[y0,y1] without the open disc r^2 < m, in double precision.
 *  Own derivation: on an edge phi'' has at most three sign changes (a cubic), between them phi' is monotone, so every critical point is
 *  bracketed and bisected; on the circle phi is linear. Nothing is sampled. -Infinity if the set is empty. (bx, by) = a maximiser. */
public final class Sup {
  double bx, by, best; private double t; private final double[] c = new double[8], in = new double[8];
  static double at(double x, double y, double p, double q, double B, double C) { double s = x*x+y*y; return (p*x+q*y)/(s*Math.sqrt(s))-B*x-C*y; }
  /** derivative along the running coordinate t of (p t + q f)/(t^2+f^2)^1.5 - B t */
  static double d1(double t, double f, double p, double q, double B) { double s = t*t+f*f, r = Math.sqrt(s); return (p*s-3*t*(p*t+q*f))/(s*s*r)-B; }
  /** sign of the second derivative: 6p t^3 + 12 q f t^2 - 9 p f^2 t - 3 q f^3 */
  static double cub(double t, double f, double p, double q) { return ((6*p*t+12*q*f)*t-9*p*f*f)*t-3*q*f*f*f; }
  static double ph(double t, double f, double p, double q, double B) { double s = t*t+f*f; return (p*t+q*f)/(s*Math.sqrt(s))-B*t; }
  private double piece(double a, double b, double f, double p, double q, double B) {
    double pa = ph(a, f, p, q, B), pb = ph(b, f, p, q, B), h = Math.max(pa, pb); t = pa > pb ? a : b; if (!(b > a)) return h;
    int k = 0; c[k++] = a; double u = 18*p, v = 24*q*f, w = -9*p*f*f, e1 = Double.NaN, e2 = Double.NaN;             // turning points of the cubic
    if (u != 0) { double D = Math.sqrt(Math.max(0, v*v-4*u*w)), z = -.5*(v+(v < 0 ? -D : D)); e1 = z/u; e2 = z != 0 ? w/z : Double.NaN; } else if (v != 0) e1 = -w/v;
    if (e1 > e2) { double x = e1; e1 = e2; e2 = x; } if (e1 > a && e1 < b) c[k++] = e1; if (e2 > a && e2 < b) c[k++] = e2; c[k++] = b;
    int m = 0; in[m++] = a;
    for (int j = 0; j+1 < k; j++) { double l = c[j], r = c[j+1], fl = cub(l, f, p, q), fr = cub(r, f, p, q); if (fl < 0 && fr > 0 || fl > 0 && fr < 0) { for (int n = 0; n < 60 && r-l > 1e-15*(Math.abs(l)+Math.abs(r)); n++) { double x = (l+r)/2, fh = cub(x, f, p, q); if (fh > 0 == fl > 0) l = x; else r = x; } in[m++] = (l+r)/2; } else if (j > 0) in[m++] = c[j]; }
    in[m++] = b;
    for (int j = 0; j+1 < m; j++) { double l = in[j], r = in[j+1]; if (d1(l, f, p, q, B) > 0 && d1(r, f, p, q, B) < 0) { for (int n = 0; n < 50; n++) { double x = (l+r)/2; if (d1(x, f, p, q, B) > 0) l = x; else r = x; } double x = (l+r)/2, y = ph(x, f, p, q, B); if (y > h) { h = y; t = x; } } }
    return h;
  }
  private double s0;                                         // running coordinate of the maximum on the edge
  private double edge(double f, double a, double b, double p, double q, double B, double m) {
    double k = m-f*f; if (!(k > 0)) { double h = piece(a, b, f, p, q, B); s0 = t; return h; }
    double g = Math.sqrt(k), h = Double.NEGATIVE_INFINITY; if (a <= -g) { h = piece(a, Math.min(b, -g), f, p, q, B); s0 = t; } if (b >= g) { double y = piece(Math.max(a, g), b, f, p, q, B); if (y > h) { h = y; s0 = t; } } return h;
  }
  double sup(double x0, double x1, double y0, double y1, double p, double q, double B, double C, double m) {
    best = Double.NEGATIVE_INFINITY; bx = by = 0;
    double h = edge(y0, x0, x1, p, q, B, m)-C*y0; if (h > best) { best = h; bx = s0; by = y0; } h = edge(y1, x0, x1, p, q, B, m)-C*y1; if (h > best) { best = h; bx = s0; by = y1; }
    h = edge(x0, y0, y1, q, p, C, m)-B*x0; if (h > best) { best = h; bx = x0; by = s0; } h = edge(x1, y0, y1, q, p, C, m)-B*x1; if (h > best) { best = h; bx = x1; by = s0; }
    double r = Math.sqrt(m), k = 1/(m*r), a = p*k-B, b = q*k-C, n = Math.hypot(a, b); if (n > 0) { double x = r*a/n, y = r*b/n; if (x >= x0 && x <= x1 && y >= y0 && y <= y1) { h = a*x+b*y; if (h > best) { best = h; bx = x; by = y; } } }
    return best;
  }
}
