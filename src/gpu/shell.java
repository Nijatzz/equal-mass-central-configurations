import java.io.*; import java.nio.file.*; import java.util.*; import java.util.concurrent.*; import java.util.stream.*;
/** Single-precision reference kernel (sequential). The CUDA kernel must give the same bits. */
public final class FC {
  static final int N = Integer.getInteger("n", 9), NC = 2*N, NP = N*(N-1)/2, NT = NC*(NC+1)/2, GRID = Integer.getInteger("grid", 4), TIE = Integer.getInteger("tie", 0), PASSES = Integer.getInteger("passes", 2), TIDE = Integer.getInteger("tide", 1), BMAX = Integer.getInteger("bmax", 0), AREP = Integer.getInteger("arep", 1);
  static float prop(String k, float d) { return Float.parseFloat(System.getProperty(k, ""+d)); }
  static final float U = 0x1p-24f, E = 128*U, EM = prop("em", 64)*U, EB = prop("eb", 48)*U, NEAR = prop("near", .04f), TNEAR = prop("tnear", .6f), TCAP = prop("tcap", .6f), RMIN2 = rmin2(), TINY = 1e-10f, BIG = 1e30f, HUGE_ = 1e30f, RIDGE = 1e-6f, KNEAR = prop("knear", 1e4f), KCAP = 1e8f, WNOISE = prop("wnoise", 2f), WWIDTH = prop("wwidth", .1f), WFAR = prop("wfar", .1f), WHAND = prop("whand", .004f), WMIN = prop("wmin", 1e-4f), AGAIN = prop("again", .8f);
  static final int O_LO = 0, O_HI = NC, O_EL = 2*NC, O_EH = 3*NC, O_AB = 4*NC, O_CEN = 2*NC, O_RAD = 3*NC, O_W = 4*NC, O_BB = 5*NC, O_EPS = 6*NC, O_LAM = 7*NC, O_G = 8*NC, O_EP = 9*NC, O_S = O_EP+2*NP, O_X = O_S+NC*NC, O_L = O_X+Math.max(8*NP, NC*NC), O_L0 = O_L+NT, NZ = O_L0+NT;
  /** Astra's lemma: r_ij^2 > 1/Z_{n/2}; a dyadic lower bound */
  static float rmin2() { double[] z = CC.line(N); double p = 0; for (int i = 0; i < N/2; i++) p = Math.nextUp(p+z[i]); return Integer.getInteger("sep", 1) == 0 ? 1e-3f : (float)(Math.floor(Math.nextDown(1/p)*0x1p20)*0x1p-20); }
  static float sqrtf(float x) { return (float)Math.sqrt(x); }
  static float fmaf(float a, float b, float c) { return Math.fma(a, b, c); }
//CORE
  static final int EMPTY = 0, OPEN = 1;
  final float[] z = new float[NZ], dd = new float[4]; final int[] y = new int[2*N+1]; long nA, nB, nClose; long[] why = new long[8];
  int shrunk;
  int stageB() {
    shrunk = 0; for (int c = 0; c < NC; c++) prep(z, c); for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) if (encl(z, y[N], i, j, dd) == 0) { why[7]++; return 0; } for (int r = 0; r < NC; r++) rowS(z, r);
    float t = 1; boolean good = false;
    for (int k = 0; k <= PASSES; k++) {
      int ot = k == 0 ? O_S : O_X, ol = k == 0 ? O_L0 : O_L;
      if (k > 0) for (int v = 0; v < NC; v++) { float w = sqrtf(1.0f/(ab(z[O_G+v])/t+0.01f)); for (int r = 0; r < NC; r++) z[O_X+NC*r+v] = z[O_S+NC*r+v]*w; }
      for (int r = 0; r < NC; r++) for (int s = 0; s <= r; s++) z[ol+tri(r, s)] = gram(z, ot, r, s, k, t);
      boolean bad = false; for (int j = 0; j < NC; j++) for (int i = j; i < NC; i++) { z[ol+tri(i, j)] = cholE(z, ol, i, j); if (i == j && z[ol+tri(j, j)] < 0) bad = true; }
      if (bad) break; if (k == 0) good = true;
      System.arraycopy(z, O_BB, z, O_LAM, NC); solve(z, ol, O_LAM);
      for (int v = 0; v < NC; v++) z[O_G+v] = combG(z, O_LAM, v); float val = ab(combV(z, O_LAM)); t = combN(z, O_LAM); for (int v = 0; v < NC; v++) t += ab(z[O_G+v]);
      if (val > t*(1.0f+E)) { why[2+k]++; return 0; }
      if (!(val >= 0.3f*t) || !(t > 0.0f)) break;
    }
    if (!good) { why[5]++; return 1; }
    shrunk = 1; int ok = 1; for (int k = 0; k < NC; k++) if (k != 1) ok &= shrink(z, k); if (ok == 0) { why[6]++; return 0; }
    for (int c = 0; c < NC; c++) z[O_W+c] = score(z, c); return 1;
  }
  /** One node: EMPTY, or OPEN with the variable to split in y[2N], or -1 if the box shrank by more than 20% (then the same box is the only child), or 2 = hand over to double precision. */
  int node() {
    float before = width(z); nA++; int r = stageA(z, y, dd); if (r == 0) { why[0]++; return EMPTY; }
    for (int k = 1; k < AREP; k++) { float w = width(z); if (w > AGAIN*before) break; before = w; nA++; r = stageA(z, y, dd); if (r == 0) { why[1]++; return EMPTY; } }
    int close = r-1; if (close != 0) nClose++; int sc = close <= BMAX ? 1 : 0; if (sc != 0) { nB++; if (stageB() == 0) return EMPTY; }
    float w = 0; for (int c = 0; c < NC; c++) w = mx(w, z[O_HI+c]-z[O_LO+c]); if (w < WHAND) return 2;
    if (!(width(z) > AGAIN*before)) return -1; float d = choose(z, y, sc); return d < WMIN ? 2 : OPEN;
  }
  /** All ways to put bodies 1..N-1 into K closed strips of x; within a strip they are ordered by y. b[2NC] = mask of "same strip as the next body". */
  static final int K = Integer.getInteger("k", 8);
  static float[][] roots() {
    double Rmin = Math.sqrt((N-1)/(2*StrictMath.cbrt(N)))*(1-1e-6), Rmax = CC.line(N)[0]*(1+1e-6); float R = (float)Rmax; float[] cut = new float[K+1]; for (int k = 0; k <= K; k++) cut[k] = k == 0 ? -R : k == K ? R : (float)(R*(2.*k/K-1));
    List<float[]> out = new ArrayList<>(); int[] s = new int[N];
    for (;;) {
      float[] b = new float[2*NC+1]; int mask = 0; b[0] = (float)Rmin; b[NC] = R; for (int i = 1; i < N; i++) { b[2*i] = cut[s[i]]; b[NC+2*i] = cut[s[i]+1]; b[2*i+1] = -R; b[NC+2*i+1] = R; if (i < N-1 && s[i] == s[i+1]) mask |= 1<<i; } b[NC-1] = 0; b[2*NC] = mask; out.add(b);
      int i = N-1; while (i > 0 && s[i] == K-1) i--; if (i == 0) break; int v = s[i]+1; for (; i < N; i++) s[i] = v;
    }
    return out.toArray(new float[0][]);
  }
  void load(float[] b) { System.arraycopy(b, 0, z, 0, 2*NC); y[N] = (int)b[2*NC]; }
  float[] save() { float[] b = Arrays.copyOf(z, 2*NC+1); b[2*NC] = y[N]; return b; }
  static float[][] kids(float[] b, int v) { float m = (b[v]+b[NC+v])*0.5f; float[] c = b.clone(); b[v] = m; c[NC+v] = m; return new float[][]{c, b}; }
  /** Unbiased estimate of the tree: {nodes, stage A, stage B, handovers, seconds, visited} */
  double[] estimate(int K, long seed) {
    SplittableRandom rnd = new SplittableRandom(seed); List<float[]> X = new ArrayList<>(); X.addAll(Arrays.asList(roots())); double wt = 1, nodes = 0, a = 0, b = 0, h = 0, seen = 0; long t0 = System.nanoTime();
    while (!X.isEmpty()) {
      int c = X.size(); if (c > K) { for (int i = 0; i < K; i++) Collections.swap(X, i, i+rnd.nextInt(c-i)); wt *= (double)c/K; X = X.subList(0, K); }
      nodes += wt*X.size(); seen += X.size(); long a0 = nA, b0 = nB; List<float[]> Y = new ArrayList<>();
      for (float[] s : X) { load(s); int r = node(); if (r == 0) continue; if (r == 2) { h += wt; continue; } float[] q = save(); if (r == -1) Y.add(q); else Collections.addAll(Y, kids(q, y[2*N])); }
      a += wt*(nA-a0); b += wt*(nB-b0); X = Y;
    }
    return new double[]{nodes, a, b, h, (System.nanoTime()-t0)/1e9, seen};
  }
  static int mix(float[] z, int kind) { int h = 0x9E3779B9*(kind+1); for (int c = 0; c < 2*NC; c++) { h ^= Float.floatToRawIntBits(z[c]); h *= 0x01000193; h ^= h>>>15; } return h; }
  /** The complete tree below one cell, as the GPU does it: {nodes, sum of node hashes, handovers} */
  long[] cell(float[] root, List<float[]> hand) {
    long m = 0, h = 0, k = 0; ArrayDeque<float[]> st = new ArrayDeque<>(); st.push(root);
    while (!st.isEmpty()) { load(st.pop()); m++; int r = node(); h += mix(z, r == -1 ? 3 : r) & 0xffffffffL; if (r == 0) continue; float[] q = save(); if (r == 2) { k++; if (hand != null) hand.add(q); } else if (r == -1) st.push(q); else for (float[] x : kids(q, y[2*N])) st.push(x); }
    return new long[]{m, h, k};
  }
  /** Top of the tree, level by level, until at least `want` nodes are open: the cells. */
  static List<float[]> cells(int want, List<float[]> hand, long[] top) {
    List<float[]> front = new ArrayList<>(Arrays.asList(roots())); ThreadLocal<FC> tl = ThreadLocal.withInitial(FC::new);
    while (!front.isEmpty() && front.size() < want) { top[0] += front.size(); List<float[]> now = front; front = IntStream.range(0, now.size()).parallel().mapToObj(i -> { FC f = tl.get(); f.load(now.get(i)); int r = f.node(); List<float[]> o = new ArrayList<>(); if (r == 0) return o; float[] q = f.save(); if (r == 2) synchronized (hand) { hand.add(q); } else if (r == -1) o.add(q); else Collections.addAll(o, kids(q, f.y[2*N])); return o; }).flatMap(List::stream).collect(Collectors.toList()); }
    return front;
  }
  /** One job per number, in this order; an exception in any of them ends the program with an error. */
  static void all(List<Integer> ix, int threads, java.util.function.IntConsumer job) throws Exception { ExecutorService ex = Executors.newFixedThreadPool(threads); List<Future<?>> fs = new ArrayList<>(); for (int i : ix) fs.add(ex.submit(() -> job.accept(i))); try { for (Future<?> f : fs) f.get(); } finally { ex.shutdownNow(); } }
  static void write(String file, List<float[]> bs) throws IOException { java.nio.ByteBuffer b = java.nio.ByteBuffer.allocate(4*(2*NC+1)).order(java.nio.ByteOrder.LITTLE_ENDIAN); try (OutputStream o = new BufferedOutputStream(new FileOutputStream(file), 1<<20)) { for (float[] x : bs) { b.clear(); for (float v : x) b.putFloat(v); o.write(b.array()); } } }
  static List<float[]> read(String file) throws IOException { List<float[]> o = new ArrayList<>(); try (InputStream s = new BufferedInputStream(new FileInputStream(file), 1<<20)) { byte[] c; while ((c = s.readNBytes(4*(2*NC+1))).length > 0) { float[] x = new float[2*NC+1]; java.nio.ByteBuffer.wrap(c).order(java.nio.ByteOrder.LITTLE_ENDIAN).asFloatBuffer().get(x); o.add(x); } } return o; }
  public static void main(String[] g) throws Exception {
    long t0 = System.nanoTime();
    switch (g[0]) {
      case "estimate": {                                     // estimate K reps threads
        int K = Integer.parseInt(g[1]), reps = Integer.parseInt(g[2]); long seed = Long.getLong("seed", t0); ForkJoinPool pool = new ForkJoinPool(Integer.parseInt(g[3])); double[][] r = pool.submit(() -> IntStream.range(0, reps).parallel().mapToObj(s -> new FC().estimate(K, seed+s)).toArray(double[][]::new)).get();
        double[] mu = new double[6]; for (double[] x : r) for (int k = 0; k < 6; k++) mu[k] += x[k]/reps; double sd = 0; for (double[] x : r) sd += (x[0]-mu[0])*(x[0]-mu[0]);
        System.out.printf(Locale.US, "n=%d nodes=%.3g +- %.2g  A=%.3g B=%.3g handover=%.3g  %.1f us per node%n", N, mu[0], Math.sqrt(sd/Math.max(1, reps-1)/reps), mu[1], mu[2], mu[3], mu[4]/mu[5]*1e6); break;
      }
      case "tree": {                                         // tree threads file: the complete tree, handover boxes to a file
        int threads = Integer.parseInt(g[1]); ConcurrentLinkedDeque<float[]> st = new ConcurrentLinkedDeque<>(); List<float[]> front = new ArrayList<>(Arrays.asList(roots())); List<float[]> hand = Collections.synchronizedList(new ArrayList<>()); long[] cnt = new long[16]; FC f = new FC();
        while (!front.isEmpty() && front.size() < 20000) { List<float[]> Y = new ArrayList<>(); for (float[] s : front) { f.load(s); cnt[0]++; int r = f.node(); if (r == 0) continue; float[] q = f.save(); if (r == 2) hand.add(q); else if (r == -1) Y.add(q); else Collections.addAll(Y, kids(q, f.y[2*N])); } front = Y; }
        st.addAll(front); List<FC> fs = Collections.synchronizedList(new ArrayList<>(List.of(f)));
        all(IntStream.range(0, threads).boxed().collect(Collectors.toList()), threads, k -> { FC c = new FC(); fs.add(c); long m = 0; float[] s; ArrayDeque<float[]> own = new ArrayDeque<>(); while ((s = st.poll()) != null) { own.push(s); while (!own.isEmpty()) { c.load(own.pop()); m++; int r = c.node(); if (r == 0) continue; float[] q = c.save(); if (r == 2) hand.add(q); else if (r == -1) own.push(q); else for (float[] x : kids(q, c.y[2*N])) own.push(x); } } synchronized (cnt) { cnt[0] += m; } });
        long a = 0, b = 0, cl = 0; long[] w = new long[8]; for (FC c : fs) { a += c.nA; b += c.nB; cl += c.nClose; for (int k = 0; k < 8; k++) w[k] += c.why[k]; }
        System.out.printf(Locale.US, "TREE n=%d nodes=%d A=%d B=%d close=%d handover=%d why=%s %.1fs%n", N, cnt[0], a, b, cl, hand.size(), Arrays.toString(w), (System.nanoTime()-t0)/1e9);
        // hand over to double precision
        double[][] sols = hand.parallelStream().map(h -> finish(h)).flatMap(List::stream).toArray(double[][]::new); long dn = done.sum();
        try (PrintWriter p = new PrintWriter(g[2])) { for (double[] u : sols) p.println(Arrays.toString(u).replaceAll("[\\[\\],]", "")); } System.out.printf(Locale.US, "HANDOVER boxes=%d nodes in double precision=%d cubes=%d %.1fs%n", hand.size(), dn, sols.length, (System.nanoTime()-t0)/1e9); break;
      }
      case "defs": {                                         // constants for the CUDA source
        StringBuilder s = new StringBuilder(); for (java.lang.reflect.Field f : FC.class.getDeclaredFields()) if (java.lang.reflect.Modifier.isStatic(f.getModifiers())) { if (f.getType() == int.class && !f.getName().equals("EMPTY") && !f.getName().equals("OPEN")) s.append("#define "+f.getName()+" "+f.getInt(null)+"\n"); if (f.getType() == float.class && !f.getName().equals("U")) s.append("#define "+f.getName()+" "+Float.toHexString(f.getFloat(null))+"f\n"); }
        System.out.print(s); break;
      }
      case "roots": { write(g[1], Arrays.asList(roots())); System.out.println("ROOTS "+roots().length); break; }
      case "cells": { List<float[]> hand = new ArrayList<>(); long[] top = {0}; List<float[]> c = cells(Integer.parseInt(g[1]), hand, top); write(g[2], c); write(g[2]+".hand", hand); System.out.println("CELLS "+c.size()+" top nodes "+top[0]+" handover "+hand.size()); break; }
      case "recount": {                                      // recount cellfile resultfile(count hash hand per line) seconds maxnodes seed threads: recompute random cells and compare
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); if (cs.size() != ls.size()) throw new IllegalStateException("sizes differ"); double sec = Double.parseDouble(g[3]); long max = Long.parseLong(g[4]); List<Integer> ix = new ArrayList<>(); for (int i = 0; i < cs.size(); i++) ix.add(i); Collections.shuffle(ix, new Random(Long.parseLong(g[5]))); long[] k = new long[4]; ThreadLocal<FC> tl = ThreadLocal.withInitial(FC::new);
        all(ix, Integer.parseInt(g[6]), i -> { if ((System.nanoTime()-t0)/1e9 > sec) return; String[] p = ls.get(i).split(" "); if (Long.parseLong(p[0]) > max) { synchronized (k) { k[3]++; } return; } long[] r = tl.get().cell(cs.get(i), null); boolean ok = r[0] == Long.parseLong(p[0]) && r[1] == Long.parseUnsignedLong(p[1]) && r[2] == Long.parseLong(p[2]); synchronized (k) { k[0]++; k[1] += r[0]; if (!ok) { k[2]++; if (k[2] < 6) System.out.println("MISMATCH cell "+i+": "+Arrays.toString(r)+" recorded "+ls.get(i)); } } });
        System.out.printf(Locale.US, "RECOUNT cells=%d nodes=%d mismatches=%d skipped as too large=%d of %d, %.1fs%n", k[0], k[1], k[2], k[3], cs.size(), (System.nanoTime()-t0)/1e9); break;
      }
      case "finish": {                                       // finish out file...: handover boxes to double precision
        List<float[]> hs = new ArrayList<>(); for (int i = 2; i < g.length; i++) hs.addAll(read(g[i])); double[][] sols = hs.parallelStream().map(h -> finish(h)).flatMap(List::stream).toArray(double[][]::new); try (PrintWriter p = new PrintWriter(g[1])) { for (double[] u : sols) p.println(Arrays.toString(u).replaceAll("[\\[\\],]", "")); } System.out.printf(Locale.US, "HANDOVER boxes=%d nodes in double precision=%d cubes=%d %.1fs%n", hs.size(), done.sum(), sols.length, (System.nanoTime()-t0)/1e9); break;
      }
      case "cross": {                                        // cross cellfile seconds maxboxes seed threads: search random cells with the double kernel verify/CC.java, which knows none of the new lemmas, and compare the solutions
        List<float[]> cs = read(g[1]); double sec = Double.parseDouble(g[2]); long max = Long.parseLong(g[3]); List<Integer> ix = new ArrayList<>(); for (int i = 0; i < cs.size(); i++) ix.add(i); Collections.shuffle(ix, new Random(Long.parseLong(g[4]))); long[] k = new long[6];
        all(ix, Integer.parseInt(g[5]), i -> { if ((System.nanoTime()-t0)/1e9 > sec) return; List<float[]> h = new ArrayList<>(); long[] m = new FC().cell(cs.get(i), h); long[] n = {0}; List<double[]> A = search(cs.get(i), true, max, n), B = new ArrayList<>(); for (float[] x : h) B.addAll(finish(x)); if (A == null) { synchronized (k) { k[4]++; } return; }
          int lost = 0; float[] c = cs.get(i); for (double[] u : A) { boolean in = true, hit = false; for (int v = 0; v < u.length; v++) { int e = v == 0 ? 0 : v+1; if (u[v] < c[e]+2e-7 && c[e] != c[NC+e] || u[v] > c[NC+e]-2e-7 && c[e] != c[NC+e]) in = false; } for (double[] w : B) { double d = 0; for (int v = 0; v < u.length; v++) d = Math.max(d, Math.abs(u[v]-w[v])); if (d < 3e-7) hit = true; } if (in && !hit) lost++; }
          synchronized (k) { k[0]++; k[1] += m[0]; k[2] += n[0]; k[3] += A.isEmpty() ? 0 : 1; k[5] += lost; } });
        System.out.printf(Locale.US, "CROSS cells=%d boxes here=%d, in the double kernel=%d, cells with solutions=%d, solutions missing here=%d, given up=%d %.1fs%n", k[0], k[1], k[2], k[3], k[5], k[4], (System.nanoTime()-t0)/1e9); break;
      }
      case "refine": {                                       // refine cells counts size out: replace every cell of more than size nodes by the open nodes a few levels further down, about nodes/size of them. out.map has one line per old cell: new cells, and what lies above them (nodes, hash sum, handovers)
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); double size = Double.parseDouble(g[3]); List<List<float[]>> sub = new ArrayList<>(), hd = new ArrayList<>(); String[] map = new String[cs.size()]; for (int i = 0; i < cs.size(); i++) { sub.add(null); hd.add(new ArrayList<>()); }
        IntStream.range(0, cs.size()).parallel().forEach(i -> { double c = Double.parseDouble(ls.get(i).split(" ")[0]); long m = 0, h = 0, k = 0; List<float[]> X = List.of(cs.get(i)); FC f = c > size ? new FC() : null; while (f != null && !X.isEmpty() && X.size() < Math.min(c/size, 100000)) { List<float[]> Y = new ArrayList<>(); for (float[] x : X) { f.load(x); m++; int r = f.node(); h += mix(f.z, r == -1 ? 3 : r) & 0xffffffffL; if (r == 0) continue; float[] q = f.save(); if (r == 2) { k++; hd.get(i).add(q); } else if (r == -1) Y.add(q); else Collections.addAll(Y, kids(q, f.y[2*N])); } X = Y; } sub.set(i, X); map[i] = X.size()+" "+m+" "+Long.toUnsignedString(h)+" "+k; });
        write(g[4], sub.stream().flatMap(List::stream).collect(Collectors.toList())); write(g[4]+".hand", hd.stream().flatMap(List::stream).collect(Collectors.toList())); Files.write(Path.of(g[4]+".map"), Arrays.asList(map)); System.out.printf(Locale.US, "REFINE %d cells -> %d, %.1fs%n", cs.size(), sub.stream().mapToInt(List::size).sum(), (System.nanoTime()-t0)/1e9); break;
      }
      case "some": {                                        // some cells counts lo hi number seed threads: nodes of this kernel on chosen cells
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); double lo = Double.parseDouble(g[3]), hi = Double.parseDouble(g[4]); List<Integer> ix = new ArrayList<>(); for (int i = 0; i < ls.size(); i++) { double c = Double.parseDouble(ls.get(i).split(" ")[0]); if (c >= lo && c <= hi) ix.add(i); } Collections.shuffle(ix, new Random(Long.parseLong(g[6]))); List<Integer> iy = ix.subList(0, Math.min(ix.size(), Integer.parseInt(g[5])));
        long[] r = new ForkJoinPool(Integer.parseInt(g[7])).submit(() -> iy.parallelStream().map(i -> { FC f = new FC(); long[] c = f.cell(cs.get(i), null); return new long[]{c[0], f.nB, Long.parseLong(ls.get(i).split(" ")[0])}; }).reduce(new long[3], (p, q) -> new long[]{p[0]+q[0], p[1]+q[1], p[2]+q[2]})).get(); double t = (System.nanoTime()-t0)/1e9;
        System.out.printf(Locale.US, "SOME %d cells: nodes %d (recorded %d, ratio %.3f), stage B %d, %.1fs%n", iy.size(), r[0], r[2], r[0]/(double)r[2], r[1], t); break;
      }
      case "hands": {                                        // hands cellfile resultfile threads handfile...: recompute every cell with a handover; the boxes must be the same bit for bit
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); List<float[]> want = new ArrayList<>(), got = Collections.synchronizedList(new ArrayList<>()); for (int i = 4; i < g.length; i++) want.addAll(read(g[i])); int[] ix = IntStream.range(0, cs.size()).filter(i -> !ls.get(i).endsWith(" 0")).toArray();
        long[] r = new ForkJoinPool(Integer.parseInt(g[3])).submit(() -> Arrays.stream(ix).parallel().mapToObj(i -> { long[] c = new FC().cell(cs.get(i), got); return new long[]{c[0], ls.get(i).equals(c[0]+" "+Long.toUnsignedString(c[1])+" "+c[2]) ? 0 : 1}; }).reduce(new long[2], (p, q) -> new long[]{p[0]+q[0], p[1]+q[1]})).get();
        String[] A = want.stream().map(Arrays::toString).sorted().toArray(String[]::new), B = got.stream().map(Arrays::toString).sorted().toArray(String[]::new);
        System.out.printf(Locale.US, "HANDS cells=%d nodes=%d mismatches=%d boxes=%d %s %.1fs%n", ix.length, r[0], r[1], B.length, Arrays.equals(A, B) ? "identical" : "DIFFERENT", (System.nanoTime()-t0)/1e9); break;
      }
      case "model": {                                        // model boxes points threads (use -Dtide=0: the tidal bound holds only at solutions): the linear model must hold at every admissible point of every box
        int reps = Integer.parseInt(g[1]), pts = Integer.parseInt(g[2]); double[] r = new ForkJoinPool(Integer.parseInt(g[3])).submit(() -> IntStream.range(0, reps).parallel().mapToObj(s -> new FC().model(s, pts)).reduce(new double[4], (p, q) -> new double[]{Math.max(p[0], q[0]), p[1]+q[1], p[2]+q[2], Math.max(p[3], q[3])})).get();
        System.out.printf(Locale.US, "MODEL n=%d tests=%.0f (with rounding dominant %.0f) largest error/bound=%.4f, rounding part %.4f%n", N, r[1], r[2], r[0], r[3]); break;
      }
      case "fuzz": {                                         // fuzz reps file(solutions, one per line)
        List<double[]> us = new ArrayList<>(); for (String s : Files.readAllLines(Path.of(g[2]))) us.add(Arrays.stream(s.trim().split(" ")).mapToDouble(Double::parseDouble).toArray()); int reps = Integer.parseInt(g[1]);
        long[] r = IntStream.range(0, us.size()).parallel().mapToObj(k -> new FC().fuzz(us.get(k), reps, k)).reduce(new long[3], (p, q) -> new long[]{p[0]+q[0], p[1]+q[1], p[2]+q[2]}); System.out.println("FUZZ solutions="+us.size()+" boxes="+r[2]+" failures="+r[0]+" (stage B reached "+r[1]+")"); break;
      }
    }
  }
  static final java.util.concurrent.atomic.LongAdder done = new java.util.concurrent.atomic.LongAdder();
  /** Finish one box in double precision with the trusted kernel; returns the centres of its SOLVED cubes. */
  static List<double[]> finish(float[] h) { long[] k = {0}; List<double[]> r = search(h, false, 2000000, k); if (r == null) throw new IllegalStateException("box too hard"); done.add(k[0]); return r; }
  /** One box searched by verify/CC.java, with the order inside the strips or without any order; null if it takes more than max boxes. */
  static List<double[]> search(float[] h, boolean order, long max, long[] k) {
    CC c = new CC(N, -1); Arrays.fill(c.ord, 1); c.lo0[c.m-1] = c.lo0[1]; if (order) for (int i = 1, t = 0; i < N-1; i++) if ((((int)h[2*NC]>>i)&1) != 0) { c.ord[t++] = 2*i; c.ord[t++] = 2*i+2; }
    List<double[]> out = new ArrayList<>(); ArrayDeque<double[][]> st = new ArrayDeque<>(); double[][] b = new double[2][2*N-1]; for (int v = 0; v < 2*N-1; v++) { int e = v == 0 ? 0 : v+1; b[0][v] = h[e]; b[1][v] = h[NC+e]; } st.push(b);
    while (!st.isEmpty()) { b = st.pop(); if (++k[0] > max) return null; int r = c.step(b[0], b[1]); if (r == CC.EMPTY) continue; if (r == CC.SOLVED) { out.add(CC.centre(b[0], b[1])); continue; } if (b[1][c.split]-b[0][c.split] < 1e-11) throw new IllegalStateException("undecided"); double[][] d = {b[0].clone(), b[1].clone()}; CC.half(b, c.split, '1'); CC.half(d, c.split, '0'); st.push(b); st.push(d); }
    return out;
  }
  /** Random boxes of every size around random arrangements (not solutions): stage B alone, then sum lambda_r F_r (in double) at random admissible points against the float model, for every multiplier vector the kernel used. */
  double[] model(long seed, int pts) {
    SplittableRandom rnd = new SplittableRandom(seed*7919+1); double[] out = new double[4]; float R = roots()[0][NC]; double[][] P = new double[N][2];
    for (;;) { P[0][0] = R*(.6+.4*rnd.nextDouble()); for (int i = 1; i < N; i++) for (int q = 0; q < 2; q++) P[i][q] = P[0][0]*(2*rnd.nextDouble()-1); double m = 9; for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) m = Math.min(m, Math.hypot(P[i][0]-P[j][0], P[i][1]-P[j][1])); if (m*m > RMIN2*1.02) break; }
    double sc = Math.pow(10, -5.5*rnd.nextDouble()-.3); float[] b = new float[2*NC+1]; for (int i = 0; i < N; i++) for (int q = 0; q < 2; q++) if (2*i+q != 1) { double h = rnd.nextInt(8) == 0 ? 0 : sc*Math.pow(10, -rnd.nextDouble()), x = rnd.nextDouble(); b[2*i+q] = (float)(P[i][q]-x*h); b[NC+2*i+q] = (float)(P[i][q]+(1-x)*h); if (b[2*i+q] > b[NC+2*i+q]) return out; }
    load(b); float[] lo = b.clone(); if (stageB() == 0 && !(ab(z[O_LAM]) < 1e20f)) return out;
    for (int rep = 0; rep < pts; rep++) {
      double[] t = new double[NC], x = new double[NC], F = new double[NC]; int mode = rnd.nextInt(3); for (int c = 0; c < NC; c++) { double v = mode == 0 ? rnd.nextDouble() : mode == 1 ? rnd.nextInt(2) : rnd.nextInt(3)*.5; x[c] = c == 1 ? 0 : (1-v)*lo[c]+v*(double)lo[NC+c]; t[c] = c == 1 ? 0 : (x[c]-z[O_CEN+c])/z[O_RAD+c]; if (Math.abs(t[c]) > 1) throw new IllegalStateException("point outside the box"); }
      boolean ok = true; for (int i = 1; i < N && ok; i++) for (int j = 0; j < i; j++) { double dx = x[2*i]-x[2*j], dy = x[2*i+1]-x[2*j+1], r2 = dx*dx+dy*dy; if (r2 < RMIN2) { ok = false; break; } double c = 1/(r2*Math.sqrt(r2)); F[2*i] -= dx*c; F[2*i+1] -= dy*c; F[2*j] += dx*c; F[2*j+1] += dy*c; }
      if (!ok) continue; for (int c = 0; c < NC; c++) F[c] += x[c];
      for (int m = -1; m < NC; m++) { int o = m < 0 ? O_LAM : O_X+NC*m; if (m == 1 || m >= 0 && shrunk == 0) continue; double e = -(double)combV(z, o), n0 = combN(z, o), ro = 0; if (!(n0 < 1e20)) continue; for (int c = 0; c < NC; c++) { e += z[o+c]*F[c]; e -= combG(z, o, c)*t[c]; ro += ab(z[o+c])*(double)z[O_EPS+c]; } double q = Math.abs(e)/n0; out[0] = Math.max(out[0], q); out[1]++; if (ro > .5*n0) { out[2]++; out[3] = Math.max(out[3], q); } }
    }
    return out;
  }
  /** Random boxes around a solution u (double, normal form of CC): for every furthest body and both reflections relabel by strips; node() must never answer EMPTY nor cut the solution off. */
  long[] fuzz(double[] u, int reps, long seed) {
    SplittableRandom r = new SplittableRandom(seed); long bad = 0, b0 = nB, tot = 0; CC cc = new CC(N, -1); u = u.clone(); for (int k = 0; k < 4; k++) { cc.certify(u); for (int v = 0; v < u.length; v++) u[v] -= cc.newton[v]; }
    float[][] rt = roots(); double[][] P = new double[N][2]; P[0][0] = u[0]; for (int i = 1; i < N; i++) { P[i][0] = u[2*i-1]; P[i][1] = u[2*i]; } double rad = 0; for (double[] p : P) rad = Math.max(rad, Math.hypot(p[0], p[1]));
    for (int f = 0; f < N; f++) if (Math.hypot(P[f][0], P[f][1]) > rad-1e-9) { int hits = 0; for (int mir = 0; mir < 2; mir++) {
      double c = P[f][0]/Math.hypot(P[f][0], P[f][1]), s = P[f][1]/Math.hypot(P[f][0], P[f][1]); double[][] W = new double[N][]; int t = 1; W[0] = new double[]{Math.hypot(P[f][0], P[f][1]), 0}; for (int i = 0; i < N; i++) if (i != f) W[t++] = new double[]{P[i][0]*c+P[i][1]*s, (P[i][1]*c-P[i][0]*s)*(mir == 0 ? 1 : -1)};
      for (float[] q : rt) {                                 // a root (strip assignment) that contains a labelling of W: sort by strip, then y
        int mask = (int)q[2*NC]; double[][] V = new double[N][]; V[0] = W[0]; boolean[] used = new boolean[N]; boolean ok = true;
        for (int i = 1; i < N && ok; ) { int e = i; while (e < N-1 && ((mask>>e)&1) != 0) e++; List<double[]> in = new ArrayList<>(); for (int k = 1; k < N && in.size() < e-i+1; k++) if (!used[k] && W[k][0] >= q[2*i]-1e-12 && W[k][0] <= q[NC+2*i]+1e-12) { used[k] = true; in.add(W[k]); } if (in.size() < e-i+1) { ok = false; break; } in.sort(Comparator.comparingDouble(x -> x[1])); for (int k = i; k <= e; k++) V[k] = in.get(k-i); i = e+1; }
        int a = N-1; while (a > 1 && ((mask>>(a-1))&1) != 0) a--; if (!ok || V[a][1]+V[N-1][1] < -1e-12) continue; hits++;
        for (int k = 0; k < reps; k++) {
          double sc = Math.pow(10, -5*r.nextDouble()+.3); float[] b = q.clone();
          for (int i = 0; i < N; i++) for (int e = 0; e < 2; e++) { int v = 2*i+e; if (v == 1) continue; double h = sc*Math.pow(10, -1.5*r.nextDouble()); if (r.nextInt(8) == 0) h = 0; double x = r.nextDouble(); if (r.nextInt(6) == 0) x = r.nextInt(2); b[v] = Math.max(q[v], Math.nextDown((float)(V[i][e]-x*h-1e-12))); b[NC+v] = Math.min(q[NC+v], Math.nextUp((float)(V[i][e]+(1-x)*h+1e-12))); }
          load(b); int g = node(); boolean no = g == 0; if (!no) for (int i = 0; i < N; i++) for (int e = 0; e < 2; e++) { int v = 2*i+e; if (z[v] > V[i][e]+1e-11 || z[NC+v] < V[i][e]-1e-11) no = true; } if (no) bad++; tot++;
        }
      }
    }
      if (hits == 0) { System.out.println("no strip assignment contains this configuration turned onto body "+f); bad += 1000000; } }
    return new long[]{bad, nB-b0, tot};
  }
}
