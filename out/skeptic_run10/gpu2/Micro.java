import java.util.*;
/** Skeptic: direct checks of the small functions, against double precision (all inputs are floats, so sums, differences and products of two of them are exact or good to 2^-53). */
public final class Micro {
  static float rnd(SplittableRandom r) { float x = (float)((r.nextDouble()-.5)*2*Math.pow(10, r.nextInt(4) == 0 ? .8 : .8-6*r.nextDouble())); return r.nextInt(12) == 0 ? 0 : x; }
  public static void main(String[] g) {
    double w = 0; for (int b = Float.floatToRawIntBits(1f); b < Float.floatToRawIntBits(4f); b++) { double q = Float.intBitsToFloat(b); w = Math.max(w, Math.abs(FC.rs((float)q)*Math.sqrt(q)-1)); } System.out.printf(Locale.US, "rs on every float of [1,4): largest relative error %.4f u%n", w*0x1p24);
    SplittableRandom r = new SplittableRandom(4); double w2 = 0; for (int i = 0; i < 20000000; i++) { double q = Float.intBitsToFloat((r.nextInt(27, 137)<<23)|r.nextInt(1<<23)); w2 = Math.max(w2, Math.abs(FC.rs((float)q)*Math.sqrt(q)-1)); } System.out.printf(Locale.US, "rs on 2e7 floats of [2^-100, 2^10): %.4f u%n", w2*0x1p24);
    long bad = 0, n = 0; double ic = 0; float[] z = new float[FC.NZ];
    for (int i = 0; i < 8000000; i++) { float a = rnd(r), b = rnd(r); if (a > b) { float t = a; a = b; b = t; } if (r.nextInt(5) == 0) b = a; if (r.nextInt(5) == 0) { b = a; for (int k = r.nextInt(6); k > 0; k--) b = Math.nextUp(b); } int c = r.nextBoolean() ? 0 : 2+r.nextInt(FC.NC-2); z[FC.O_LO+c] = a; z[FC.O_HI+c] = b; FC.prep(z, c); double m = z[FC.O_CEN+c], h = z[FC.O_RAD+c]; if (!(m >= a && m <= b && (double)b-m <= h && m-(double)a <= h)) bad++; float mid = (a+b)*.5f; if (!(mid >= a && mid <= b)) bad++; n++;
      float e = rnd(r), f = rnd(r); if (e > f) { float t = e; e = f; f = t; } z[0] = a; z[FC.O_HI] = b; z[2] = e; z[FC.O_HI+2] = f; if (FC.dlo(z, 0, 2) > (double)a-f || FC.dhi(z, 0, 2) < (double)b-e) bad++;
      float M = (float)Math.pow(10, -1+2*r.nextDouble()), t = r.nextInt(3) == 0 ? (float)Math.sqrt(M*(1-Math.pow(10, -7*r.nextDouble()))) : Math.abs(rnd(r)); double k = (double)M-(double)t*t; float q = FC.gap(FC.sqhi(-t, t), M); if (q > 0 && !(k > 0 && q <= Math.sqrt(k))) bad++;
      float K = (float)(.5+Math.pow(10, 3.9*r.nextDouble()-.01)); if (K < 8002) ic = Math.max(ic, FC.icbrt(K)*Math.cbrt(K)); }
    System.out.printf(Locale.US, "prep, middle, dlo, dhi, gap: %d random inputs each, %d wrong; icbrt(k) k^(1/3) <= %.6f%n", n, bad, ic);
    double mx = 0; for (int i = 0; i < 3000000; i++) { double v = r.nextDouble(); double ph = Math.abs(1)*Math.sqrt(45*v*v-18*v+9)/(3*(1+v)); mx = Math.max(mx, ph); } System.out.printf(Locale.US, "sqrt(45v^2-18v+9)/(3(1+v)) on [0,1]: largest %.9f%n", mx);
  }
}
