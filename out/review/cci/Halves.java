import java.io.*; import java.util.*;

/** The end of the search (Fin) with a known solution exactly on the plane where the slanted box is halved: the box is centred at the solution.   Halves n ledger seconds
 *  Every such box must give a cube that holds the solution.  Counts how often a box was halved with the solution within 1e-14 of the plane, and the gap between the halves before clip() widens them. */
public class Halves {
    static double worst = -1; static long planes;
    public static void main(String[] a) throws Exception {
        Cci.settings(); Cci.init(Integer.parseInt(a[0])); int N = Cci.N; ArrayList<double[]> sol = new ArrayList<>(); Random r = new Random(3);
        for (String s : new String(new FileInputStream(a[1]).readAllBytes()).split("\n")) if (s.startsWith("P ")) for (String q : s.replace(" .", "").split(" \\| ")) if (!q.startsWith("P ")) { String[] t = q.trim().split(" "); double[] z = new double[N]; for (int k = 0; k < N - 1; k++) z[Cci.Fin.co(k)] = Double.parseDouble(t[k]); sol.add(z); }
        long t0 = System.nanoTime(); int boxes = 0, lost = 0, many = 0; long steps = 0;
        while ((System.nanoTime() - t0) / 1e9 < Double.parseDouble(a[2])) {
            double[] z = sol.get(r.nextInt(sol.size())), lo = new double[N], hi = new double[N]; double w = 0.015 * Math.pow(0.1, r.nextDouble());      // sides up to 0.03, as in the search
            for (int v = 0; v < N; v++) if (v != 1) { double h = w * (r.nextInt(3) == 0 ? 1 : r.nextDouble()); lo[v] = z[v] - h; hi[v] = z[v] + h; }
            Cci.Fin f = new Cci.Fin(); f.finish(lo, hi); boxes++; steps += f.steps; many += f.steps > 12 ? 1 : 0; boolean ok = false; for (double[] u : f.sol) { double d = 0; for (int v = 0; v < N; v++) d = Math.max(d, Math.abs(u[v] - z[v])); ok |= d < 1e-9; }
            if (!ok || !f.undecided.isEmpty()) { lost++; System.out.println("  LOST: width " + w + ", undecided " + f.undecided.size()); }
        }
        // the gap itself: the same operations as line 608 of Cci.java, for random slanted boxes
        for (int it = 0; it < 200000; it++) {
            double[] z = sol.get(r.nextInt(sol.size())); int m = N - 1; double T = 0.05 * r.nextDouble(), n2 = 0; double[] q = new double[m]; for (int j = 0; j < m; j++) { q[j] = r.nextGaussian(); n2 += q[j] * q[j]; } for (int j = 0; j < m; j++) q[j] /= Math.sqrt(n2);
            double half = (T * 0.5) * (1 + 0x1p-46) + 1e-12, g1 = 0, g2 = 0; for (int j = 0; j < m; j++) { double c = z[Cci.Fin.co(j)], c1 = c - q[j] * half, c2 = c + q[j] * half; g1 += q[j] * ((c1 - c) + q[j] * half); g2 += q[j] * ((c2 - c) - q[j] * half); }      // how far each centre is moved along the axis by rounding
            worst = Math.max(worst, Math.max(-g1, g2)); planes++;
        }
        System.out.printf("n=%d: %d solutions, %d boxes centred at one of them, %.1f Newton steps each (%d boxes with more than 12, so they were halved), %d lost; largest gap at the plane %.2g on each side, clip() adds 1e-12%n", Cci.n, sol.size(), boxes, steps / (double) boxes, many, lost, worst); System.exit(lost == 0 ? 0 : 1);
    }
}
