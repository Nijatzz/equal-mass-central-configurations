import java.math.*; import java.nio.file.*; import java.util.*;
/** Skeptic, whole boxes: no box that contains a true solution may be called empty, stage A may not cut the solution off, and every closed
 *  half that contains it must stay open.  descend: from every root box down the real tree.  attack: awkward boxes and hill climbing.
 *  BoxAttack descend file | BoxAttack attack file seconds threads seed */
public final class BoxAttack {
  static final int N = FC.N, NC = 2*N; static final double E = 0x1p-17; static final BigDecimal TINY = new BigDecimal("1e-35");
  /** a labelled solution: t = coordinates, lo <= t <= hi the neighbouring floats (equal if t is a float), rlo..rhi = root box */
  static final class Lab { float[] lo = new float[NC], hi = new float[NC], rlo, rhi; double[] t = new double[NC]; int mask; String name; }
  static float fl(BigDecimal t) { float f = t.floatValue(); return new BigDecimal((double)f).compareTo(t) > 0 ? Math.nextDown(f) : f; }
  static float ce(BigDecimal t) { float f = t.floatValue(); return new BigDecimal((double)f).compareTo(t) < 0 ? Math.nextUp(f) : f; }
  static Lab lab(BigDecimal[][] W, int[] o, int mask, float[] rlo, float[] rhi, String name) { Lab L = new Lab(); L.mask = mask; L.rlo = rlo; L.rhi = rhi; L.name = name; for (int i = 0; i < N; i++) for (int q = 0; q < 2; q++) { BigDecimal t = W[o[i]][q]; L.lo[2*i+q] = fl(t); L.hi[2*i+q] = ce(t); L.t[2*i+q] = t.doubleValue(); } return L; }
  static List<BigDecimal[][]> read(String file, List<String> names) throws Exception { List<BigDecimal[][]> o = new ArrayList<>(); for (String s : Files.readAllLines(Path.of(file))) { String[] p = s.trim().split(" "); BigDecimal[][] W = new BigDecimal[N][2]; for (int c = 0; c < NC; c++) W[c/2][c%2] = new BigDecimal(p[3+c]); o.add(W); names.add("shape "+p[0]+" body "+p[1]+" mirror "+p[2]); } return o; }
  static final Map<String,float[]> ROOT = new HashMap<>(); static float[] cut; static float RLO, RHI;
  static { TreeSet<Float> c = new TreeSet<>(); for (float[] b : FC.roots()) { ROOT.put(Arrays.toString(Arrays.copyOfRange(b, 0, NC)), b); c.add(b[2]); RLO = b[0]; RHI = b[NC]; } cut = new float[c.size()+1]; int k = 0; for (float x : c) cut[k++] = x; cut[k] = RHI; }
  static boolean bit(int m, int i) { return ((m>>i)&1) != 0; }
  static boolean mirrorOk(BigDecimal[][] W, int[] o, int mask) { int a = N-1; while (a > 1 && bit(mask, a-1)) a--; return W[o[a]][1].add(W[o[N-1]][1]).compareTo(TINY.negate()) >= 0; }
  /** all labellings that Lemma 10 allows: every admissible strip for a body on a boundary, every order of bodies with equal height */
  static void forms(BigDecimal[][] W, String name, List<Lab> out) { strips(W, name, out, new int[N], 1); }
  static void strips(BigDecimal[][] W, String name, List<Lab> out, int[] s, int i) {
    if (i == N) { order(W, name, out, s, new int[N], new boolean[N], 1); return; }
    for (int k = 0; k+1 < cut.length; k++) if (new BigDecimal((double)cut[k]).compareTo(W[i][0]) <= 0 && new BigDecimal((double)cut[k+1]).compareTo(W[i][0]) >= 0) { s[i] = k; strips(W, name, out, s, i+1); }
  }
  static void order(BigDecimal[][] W, String name, List<Lab> out, int[] s, int[] o, boolean[] used, int at) {
    if (at == N) { int mask = 0; for (int i = 1; i < N-1; i++) if (s[o[i]] == s[o[i+1]]) mask |= 1<<i; if (!mirrorOk(W, o, mask)) return; float[] l = new float[NC]; l[0] = RLO; for (int i = 1; i < N; i++) { l[2*i] = cut[s[o[i]]]; l[2*i+1] = -RHI; } l[NC-1] = 0; float[] b = ROOT.get(Arrays.toString(l)); if (b == null || (int)b[2*NC] != mask) throw new IllegalStateException("no root box for "+name); out.add(lab(W, o.clone(), mask, Arrays.copyOfRange(b, 0, NC), Arrays.copyOfRange(b, NC, 2*NC), name)); return; }
    int best = -1; for (int i = 1; i < N; i++) if (!used[i] && (best < 0 || s[i] < s[best] || s[i] == s[best] && W[i][1].compareTo(W[best][1]) < 0)) best = i;
    for (int i = 1; i < N; i++) if (!used[i] && s[i] == s[best] && W[i][1].subtract(W[best][1]).abs().compareTo(TINY) < 0) { used[i] = true; o[at] = i; order(W, name, out, s, o, used, at+1); used[i] = false; }
  }
  /** a random labelling with a random mask, as long as the order and the reflection rule of the mask hold: the kernel may assume no more than that */
  static Lab any(BigDecimal[][] W, SplittableRandom r, String name) {
    for (int tries = 0; tries < 200; tries++) { int[] o = new int[N]; for (int i = 1; i < N; i++) { int k = 1+r.nextInt(i); o[i] = o[k]; o[k] = i; } double p = r.nextDouble(); int mask = 0; for (int i = 1; i < N-1; i++) if (r.nextDouble() < p) mask |= 1<<i;
      for (int i = 1; i < N; ) { int e = i; while (e < N-1 && bit(mask, e)) e++; Integer[] g = new Integer[e-i+1]; for (int k = i; k <= e; k++) g[k-i] = o[k]; Arrays.sort(g, Comparator.comparing(k -> W[k][1])); for (int k = i; k <= e; k++) o[k] = g[k-i]; i = e+1; }
      if (!mirrorOk(W, o, mask)) continue; float[] a = new float[NC], b = new float[NC]; Arrays.fill(a, -RHI); Arrays.fill(b, RHI); a[0] = RLO; a[1] = b[1] = 0; a[NC-1] = 0; return lab(W, o, mask, a, b, name+" any"); }
    return null;
  }
  static float[] box(Lab L, double[] p, double[] w) {
    float[] b = new float[2*NC+1]; b[2*NC] = L.mask; for (int v = 0; v < NC; v++) if (v != 1) { float l = L.lo[v], h = L.hi[v]; double x = p[v]*w[v], y = (1-p[v])*w[v]; if (x > 0) l = Math.min(l, Math.nextDown((float)(L.t[v]-x))); if (y > 0) h = Math.max(h, Math.nextUp((float)(L.t[v]+y))); b[v] = Math.max(l, L.rlo[v]); b[NC+v] = Math.min(h, L.rhi[v]); } return b;
  }
  /** rounding allowance mr of the node just processed, recomputed in double from the formula of the text */
  static double mr(float[] z) { double s = 0; for (int v = 0; v < NC; v++) s += Math.abs(z[FC.O_LAM+v])*((double)Math.abs(z[FC.O_CEN+v])+z[FC.O_RAD+v]);
    for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) { int p = i*(i-1)/2+j, o = FC.O_M+8*p; s += Math.abs(z[FC.O_UP+p]); for (int q = 0; q < 2; q++) s += Math.abs(z[o+q])*(Math.abs((double)z[FC.O_CEN+2*i+q]-z[FC.O_CEN+2*j+q])+z[FC.O_RAD+2*i+q]+z[FC.O_RAD+2*j+q]); } return s*E; }
  static double[] grad(float[] z) { double[] g = new double[NC]; for (int v = 0; v < NC; v++) g[v] = z[FC.O_LAM+v]; for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) for (int q = 0; q < 2; q++) { double b = z[FC.O_M+8*(i*(i-1)/2+j)+q]; g[2*i+q] -= b; g[2*j+q] += b; } return g; }
  final FC f = new FC(); long boxes, tests, fails, splits, hands, mids, cuts; double best = -1e99, rel = -1e99; String arg = "";
  static boolean inside(float[] z, Lab L) { for (int v = 0; v < NC; v++) if (z[v] > L.t[v]+1e-14 || z[NC+v] < L.t[v]-1e-14) return false; return true; }
  void fail(String why, Lab L, float[] b) { if (fails++ < 3) System.out.println("FAILURE "+why+" "+L.name+" mask "+L.mask+" box "+Arrays.toString(b)); }
  /** returns slack/mr of the multiplier test, or -1e9 if it was not made */
  double test(Lab L, float[] b) {
    boxes++; f.load(b); float[] z = f.z; int r = f.node(); if (r == 0) { fail("called empty (why "+Arrays.toString(f.why)+", slack "+f.slack+")", L, b); return 1e9; }
    if (!inside(z, L)) fail("solution cut off by stage A", L, b); for (int v = 0; v < NC; v++) if (z[v] != b[v] || z[NC+v] != b[NC+v]) { cuts++; break; }
    if (r == 2) hands++; else { splits++; int c = f.split; float mid = (z[c]+z[NC+c])*.5f; double t = L.t[c]; boolean exact = L.lo[c] == L.hi[c], lower = t < mid-1e-14 || exact && L.lo[c] <= mid, upper = t > mid+1e-14 || exact && L.lo[c] >= mid; if (lower && upper) mids++; if (lower && (f.alive&1) == 0 || upper && (f.alive&2) == 0) fail("half with the solution closed, split "+c, L, b); boolean in = false; for (float[] k : f.kids()) in |= inside(k, L); if (!in) fail("solution in no child", L, b); }
    if (f.slack == 0) return -1e9; tests++; double m = mr(z), q = f.slack/m; if (q > best) { best = q; arg = L.name+" slack "+f.slack+" mr "+m; } double val = 0; for (int v = 0; v < NC; v++) val += (double)z[FC.O_LAM+v]*z[FC.O_CEN+v]; if (val > 0) rel = Math.max(rel, f.slack/val); return q;
  }
  static double lg(SplittableRandom r, double a, double b) { return Math.pow(10, a+(b-a)*r.nextDouble()); }
  static void style(SplittableRandom r, double[] p, double[] w) {
    int st = r.nextInt(6); double sc = lg(r, -6, .6); for (int v = 0; v < NC; v++) { p[v] = r.nextInt(3) == 0 ? r.nextInt(2) : r.nextDouble(); w[v] = sc*lg(r, -3, 0); }
    if (st == 1) for (int v = 0; v < NC; v++) { p[v] = r.nextInt(2); w[v] = sc; }
    if (st == 2) for (int v = 0; v < NC; v++) w[v] = r.nextInt(8) == 0 ? lg(r, -1, .8) : lg(r, -8, -3);
    if (st == 3) for (int v = 0; v < NC; v++) w[v] = r.nextInt(8) == 0 ? lg(r, -8, -3) : lg(r, -1, .8);
    if (st == 4) for (int v = 0; v < NC; v++) if (r.nextBoolean()) p[v] = .5;
    if (st == 5) for (int v = 0; v < NC; v++) w[v] = r.nextInt(3) == 0 ? 0 : sc;
  }
  void climb(Lab L, SplittableRandom r, int steps) {
    double[] p = new double[NC], w = new double[NC]; double cur = -1e9; boolean useRel = r.nextBoolean(); for (int k = 0; k < 12 && cur < -1e8; k++) { style(r, p, w); cur = test(L, box(L, p, w)); } if (cur < -1e8) return;
    for (int k = 0; k < steps; k++) { double[] p2 = p.clone(), w2 = w.clone(); int m = r.nextInt(6);
      if (m == 0 && f.slack != 0) { double[] g = grad(f.z); for (int v = 0; v < NC; v++) p2[v] = g[v] > 0 ? 0 : 1; } else if (m == 1) { double s = lg(r, -.5, .3); for (int v = 0; v < NC; v++) w2[v] *= s; } else for (int t = 1+r.nextInt(3); t > 0; t--) { int v = r.nextInt(NC); if (r.nextBoolean()) p2[v] = r.nextInt(3) == 0 ? r.nextDouble() : r.nextInt(2); else w2[v] = r.nextInt(8) == 0 ? 0 : Math.min(6, w2[v]*lg(r, -1, 1)+1e-9); }
      double q = test(L, box(L, p2, w2)); if (q >= cur) { cur = q; p = p2; w = w2; } }
  }
  public static void main(String[] g) throws Exception {
    long t0 = System.nanoTime(); List<String> names = new ArrayList<>(); List<BigDecimal[][]> Ws = read(g[1], names); List<Lab> all = new ArrayList<>(); int[] per = new int[Ws.size()]; for (int k = 0; k < Ws.size(); k++) { int s = all.size(); forms(Ws.get(k), names.get(k), all); per[k] = all.size()-s; }
    Set<String> none = new TreeSet<>(), some = new TreeSet<>(); for (int k = 0; k < per.length; k++) { String s = names.get(k).replaceAll(" mirror.*", ""); (per[k] > 0 ? some : none).add(s); } none.removeAll(some); if (!none.isEmpty()) System.out.println("NO NORMAL FORM: "+none);
    if (g[0].equals("descend")) {
      BoxAttack A = new BoxAttack(); long ends = 0; int deep = 0; for (Lab L : all) { ArrayDeque<float[]> st = new ArrayDeque<>(); ArrayDeque<Integer> dp = new ArrayDeque<>(); float[] b = new float[2*NC+1]; System.arraycopy(L.rlo, 0, b, 0, NC); System.arraycopy(L.rhi, 0, b, NC, NC); b[2*NC] = L.mask; st.push(b); dp.push(0); while (!st.isEmpty()) { b = st.pop(); int d = dp.pop(); deep = Math.max(deep, d); long f0 = A.fails, h0 = A.hands; A.test(L, b); if (A.fails > f0) continue; if (A.hands > h0) { ends++; continue; } for (float[] k : A.f.kids()) if (inside(k, L)) { st.push(k); dp.push(d+1); } } }
      System.out.printf(Locale.US, "DESCEND n=%d strips=%d normal forms=%d nodes=%d reach a handover box=%d deepest=%d with multiplier test=%d FAILURES=%d largest slack/mr=%.3f %.1fs%n", N, cut.length-1, all.size(), A.boxes, ends, deep, A.tests, A.fails, A.best, (System.nanoTime()-t0)/1e9); return;
    }
    double sec = Double.parseDouble(g[2]); int th = Integer.parseInt(g[3]); long seed = Long.parseLong(g[4]); BoxAttack[] As = new BoxAttack[th]; List<Thread> ts = new ArrayList<>();
    for (int q = 0; q < th; q++) { int Q = q; Thread t = new Thread(() -> { BoxAttack A = As[Q] = new BoxAttack(); SplittableRandom r = new SplittableRandom(seed*100+Q); double[] p = new double[NC], w = new double[NC]; while ((System.nanoTime()-t0)/1e9 < sec) { int k = r.nextInt(Ws.size()); Lab L = r.nextBoolean() ? all.get(r.nextInt(all.size())) : any(Ws.get(k), r, names.get(k)); if (L == null) continue; for (int i = 0; i < 60; i++) { style(r, p, w); A.test(L, box(L, p, w)); } A.climb(L, r, 150); } }); t.start(); ts.add(t); }
    for (Thread t : ts) t.join(); long[] s = new long[7]; double b = -1e99, rl = -1e99; String a = ""; for (BoxAttack A : As) { s[0] += A.boxes; s[1] += A.tests; s[2] += A.fails; s[3] += A.splits; s[4] += A.hands; s[5] += A.mids; s[6] += A.cuts; if (A.best > b) { b = A.best; a = A.arg; } rl = Math.max(rl, A.rel); }
    System.out.printf(Locale.US, "ATTACK n=%d labellings=%d boxes=%d (shrunk by stage A %d) with multiplier test=%d split=%d (solution on the middle plane %d) handover=%d FAILURES=%d largest slack/mr=%.4f, slack/value=%.2e %.0fs | %s%n", N, all.size(), s[0], s[6], s[1], s[3], s[5], s[4], s[2], b, rl, (System.nanoTime()-t0)/1e9, a);
  }
}
