import java.util.*;
/** Skeptic: take one input apart. Look x0 x1 y0 y1 al be B C m (hex floats) */
public final class Look {
  public static void main(String[] g) {
    float[] v = new float[9]; for (int i = 0; i < 9; i++) v[i] = Float.parseFloat(g[i]); float x0 = v[0], x1 = v[1], y0 = v[2], y1 = v[3], al = v[4], be = v[5], B = v[6], C = v[7], m = v[8]; double E = 0x1p-17, u = 0x1p-24;
    Sup S = new Sup(); double s = S.sup(x0, x1, y0, y1, al, be, B, C, m); double r2 = S.bx*S.bx+S.by*S.by; System.out.printf("sup %.12g at (%.9g, %.9g), r^2 %.9g, r^2-m %.3g; sqrt m %.9g%n", s, S.bx, S.by, r2, r2-m, Math.sqrt(m));
    double sc = E*(Math.hypot(al, be)/r2+Math.abs(B*S.bx)+Math.abs(C*S.by));
    for (int k = 0; k < 4; k++) { float h = FC.side(k, x0, x1, y0, y1, al, be, B, C, m); System.out.printf("side %d: %.12g  (bound-sup)/allowance %.4f%n", k, (double)h, (h-s)/sc); }
    float c = FC.circle(x0, x1, y0, y1, al, be, B, C, m); System.out.printf("circle %.12g  %.4f%n", (double)c, (c-s)/sc);
    double k = 1/(m*Math.sqrt(m)), a = al*k-B, b = be*k-C; System.out.printf("gradient on the circle: %.9g %.9g, norm*sqrt m %.12g, over the rectangle %.12g%n", a, b, Math.hypot(a, b)*Math.sqrt(m), Math.max(a*x0, a*x1)+Math.max(b*y0, b*y1));
    float fix = y0; float ff = fix*fix, kk = m-ff*(1.0f+FC.E), gg = kk > 1e-30f ? kk*FC.rs(kk)*(1.0f-2.0f*FC.E) : 0; double ex = Math.sqrt((double)m-(double)fix*fix); System.out.printf("edge y0: g %.9g, exact crossing %.9g, (exact-g)/exact %.4g E, x0 %.9g x1 %.9g%n", (double)gg, ex, (ex-gg)/ex/E, (double)x0, (double)x1);
    fix = y1; ff = fix*fix; kk = m-ff*(1.0f+FC.E); gg = kk > 1e-30f ? kk*FC.rs(kk)*(1.0f-2.0f*FC.E) : 0; ex = Math.sqrt((double)m-(double)fix*fix); System.out.printf("edge y1: g %.9g, exact crossing %.9g, (exact-g)/exact %.4g E%n", (double)gg, ex, (ex-gg)/ex/E);
  }
}
