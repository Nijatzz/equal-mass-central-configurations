import java.math.BigDecimal;
/** Prints the start boxes of Cci exactly: strips, lo, hi, which bodies share the strip of the one before, first body of the last strip */
public class Roots { public static void main(String[] a) { for (String q : a) { Cci.settings(); Cci.init(Integer.parseInt(q)); StringBuilder s = new StringBuilder("n " + q + " " + new BigDecimal(Cci.Rlo) + " " + new BigDecimal(Cci.Rhi) + "\n"); float[] lo = new float[Cci.N], hi = new float[Cci.N];
    for (int[] t : Cci.sequences()) { Cci.startBox(t, lo, hi); for (int i = 1; i < Cci.n; i++) s.append(t[i]).append(i < Cci.n - 1 ? "," : " "); for (float x : lo) s.append(new BigDecimal(x)).append(' '); for (float x : hi) s.append(new BigDecimal(x)).append(' '); for (boolean b : Cci.sameStrip(t)) s.append(b ? 1 : 0); s.append(' ').append(Cci.firstOfLast(t)).append('\n'); }
    System.out.print(s); } } }
