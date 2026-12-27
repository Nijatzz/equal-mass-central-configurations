import java.io.*; import java.nio.file.*; import java.util.*; import java.util.concurrent.*; import java.util.stream.*;
/** Single-precision reference kernel (sequential). The CUDA kernel must give the same bits. */
public final class FC {
  static final int N = Integer.getInteger("n", 9), NC = 2*N, NP = N*(N-1)/2, NT = NC*(NC+1)/2, NS = (NC+3)/4*4, PASSES = Integer.getInteger("passes", 2), GE = Integer.getInteger("ge", 8), QS = Integer.getInteger("qs", 4), LA = Integer.getInteger("la", 1);
  static float prop(String k, float d) { return Float.parseFloat(System.getProperty(k, ""+d)); }
  static final float U = 0x1p-24f, E = 128*U, EM = 64*U, TNEAR = .6f, TCAP = .6f, RMIN2 = rmin2(), TINY = 1e-10f, HUGE_ = 1e30f, RIDGE = 1e-6f, KCAP = 1e8f, WHAND = prop("whand", .03f), WNOISE = prop("wnoise", 3f), WWIDTH = prop("wwidth", .02f), RW = prop("rw", 2f), FLN = prop("fln", .003f), FLG = prop("flg", .01f), LAT = prop("lat", .3f), WC = prop("wc", 1/3f), WE = 1-2*WC;
  // places in the workspace: box, stage A, stage B; the rectangles and pair bounds take the place of the matrix S when the solves are done
  static final int O_LO = 0, O_HI = NC, O_EL = 2*NC, O_EH = 3*NC, O_AB = 4*NC, O_CEN = 2*NC, O_RAD = 3*NC, O_LAM = 4*NC, O_DE = 4*NC+NS, O_M = 4*NC+2*NS, O_S = O_M+8*NP, O_R = O_S, O_UP = O_R+4*NP, O_P = O_S+NC*NS, NZ = O_P+NT;
  static float rmin2() { double[] z = CC.line(N); double p = 0; for (int i = 0; i < N/2; i++) p = Math.nextUp(p+z[i]); return Integer.getInteger("sep", 1) == 0 ? 1e-3f : (float)(Math.floor(Math.nextDown(1/p)*0x1p20)*0x1p-20); }
  static float sqrtf(float x) { return (float)Math.sqrt(x); }
  static float fmaf(float a, float b, float c) { return Math.fma(a, b, c); }
  static int asi(float x) { return Float.floatToRawIntBits(x); }
  static float asf(int x) { return Float.intBitsToFloat(x); }
//CORE
  static final long[] tot = new long[8];
  final float[] z = new float[NZ], d = new float[4]; int mask, split, alive; float slack; long nB; final long[] why = new long[8];
  // sums and maxima over the 32 lanes of a warp, in the order of the shuffles
  static float sum(float[] a) { float[] b = a.clone(); for (int e = 1; e < 32; e *= 2) { float[] c = new float[32]; for (int l = 0; l < 32; l++) c[l] = b[l]+b[l^e]; b = c; } return b[0]; }
  static float max(float[] a) { float[] b = a.clone(); for (int e = 1; e < 32; e *= 2) { float[] c = new float[32]; for (int l = 0; l < 32; l++) c[l] = mx(b[l], b[l^e]); b = c; } return b[0]; }
  final float[] g = new float[32], w = new float[32], bb = new float[NC], di = new float[NC], pe = new float[N]; final float[][] A = new float[NC][NC], Q = new float[NC][NC];
  /** One node: 0 = no solution in the box, 1 = split variable `split`, open halves in `alive`, 2 = hand over to double precision. */
  int node() {
    alive = 3; slack = 0; if (stageA(z, mask, d) == 0) { why[0]++; return 0; } nB++;
    for (int c = 0; c < NC; c++) prep(z, c); for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) if (model(z, mask, i, j, d) == 0) { why[1]++; return 0; }
    for (int r = 0; r < NC; r++) bb[r] = rowS(z, r);
    float it = 0; boolean good = false; Arrays.fill(g, 0); Arrays.fill(w, 0);
    for (int k = 0; k <= PASSES; k++) {
      for (int v = 0; v < NC; v++) z[O_DE+v] = k == 0 ? 1 : inv(ab(g[v])*it+FLG);
      for (int r = 0; r < NC; r++) {                         // lane r: half of the products, row r with rows r..r+N
        int i = r/2, q = r%2; float dg = 0; for (int f = 1; f < N; f++) { pe[f] = pen(z, i, (i+f)%N, q, it); dg += pe[f]; }
        for (int e = 0; e <= N; e++) { int s = (r+e)%NC; float x = 0; for (int v = 0; v < NC; v++) x = fmaf(z[O_S+NS*r+v]*z[O_DE+v], z[O_S+NS*s+v], x); if (e == 0) { x += dg; x += RIDGE*x+1e-30f; } else if (e%2 == 0) x -= pe[e/2]; if (e < N || r < N) z[O_P+tri(Math.max(r, s), Math.min(r, s))] = x; }
      }
      for (int r = 0; r < NC; r++) { for (int s = 0; s < NC; s++) A[r][s] = z[O_P+tri(Math.max(r, s), Math.min(r, s))]; w[r] = bb[r]; }
      boolean bad = false; for (int j = 0; j < NC; j++) { float p = A[j][j], ip = inv(p); if (!(p > 0)) bad = true; for (int r = 0; r < NC; r++) if (r != j) { float f = -(A[r][j]*ip); for (int c = j+1; c < NC; c++) A[r][c] = fmaf(f, A[j][c], A[r][c]); w[r] = fmaf(f, w[j], w[r]); } di[j] = ip; }
      if (bad) { why[2]++; break; }
      float[] o = new float[32], gn = new float[32], old = Arrays.copyOfRange(z, O_LAM, O_LAM+NC); for (int r = 0; r < NC; r++) z[O_LAM+r] = w[r]*di[r];
      for (int v = 0; v < NC; v++) { float x = 0, y = 0; for (int r = 0; r < NC; r++) x = fmaf(z[O_LAM+r], z[O_S+NS*r+v], x); gn[v] = x; int i = v/2, q = v%2; for (int l = 0; l < N; l++) if (l != i) y += ab(z[O_LAM+v]-z[O_LAM+2*l+q])*z[O_M+8*pr(i, l)+2+q]; o[v] = ab(x)+0.5f*y; }
      float t = sum(o); if (!(t > 1e-20f) || !(t < 1e20f)) { why[3]++; System.arraycopy(old, 0, z, O_LAM, NC); break; } it = inv(t); System.arraycopy(gn, 0, g, 0, 32); good = true;
    }
    float is = 0; Arrays.fill(w, 0); if (good) { for (int c = 0; c < NC; c++) w[c] = score(z, c, g[c]); float s = sum(w); if (s > 0 && s < HUGE_) is = inv(s); }
    float[] a = new float[32], b = new float[32], e0 = new float[32]; boolean test = false; float val = 0, T = 0, G = 0, mr = 0; int[] pi = new int[4*NP];
    if (good) {
      for (int r = 0; r < NC; r++) { a[r] = z[O_LAM+r]*bb[r]; b[r] = ab(z[O_LAM+r]); } float V = sum(a), ml = max(b); test = ab(V)*it > LAT && ml > 1e-20f && ml < 1e20f;
      if (test) {
        float sg = V < 0 ? -inv(ml) : inv(ml); for (int r = 0; r < NC; r++) z[O_LAM+r] = clip(z[O_LAM+r]*sg, 1);
        for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) if (bend(z, mask, i, j, d) == 0) { why[4]++; return 0; }
        // point in the box where the concave parts take the bound: 4 rounds of coordinate descent
        for (int r = 0; r < NC; r++) { int i = r/2, q = r%2; float x = z[O_LAM+r], s0 = 0, s1 = 0; for (int l = 0; l < N; l++) if (l != i) { int o = O_M+8*pr(i, l); if (i > l) x -= z[o+q]; else x += z[o+q]; Q[r][2*l] = z[o+2+q]; Q[r][2*l+1] = z[o+3+q]; s0 -= z[o+2+q]; s1 -= z[o+3+q]; } Q[r][2*i] = s0; Q[r][2*i+1] = s1; g[r] = x; di[r] = Q[r][r] > 1e-20f ? inv(Q[r][r]) : 0; z[O_DE+r] = 0; }
        for (int s = 0; s < QS; s++) for (int v = 0; v < NC; v++) if (v != 1) { float h = z[O_RAD+v], x = di[v] > 0 ? fmaf(-g[v], di[v], z[O_DE+v]) : g[v] > 0 ? -h : h; x = clip(x, h); float D = x-z[O_DE+v]; for (int u = 0; u < NC; u++) g[u] = fmaf(Q[u][v], D, g[u]); z[O_DE+v] = x; }
        for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) slopes(z, i, j);
        // the proof: 0 = sum of lam F over any solution >= val-T-G
        Arrays.fill(a, 0); Arrays.fill(b, 0); float[] c = new float[32], u4 = new float[4]; for (int r = 0; r < NC; r++) { int i = r/2, q = r%2; float x = z[O_LAM+r]; for (int l = 0; l < N; l++) if (l != i) { int o = O_M+8*pr(i, l); if (i > l) x -= z[o+q]; else x += z[o+q]; } g[r] = x; a[r] = z[O_LAM+r]*z[O_CEN+r]; b[r] = ab(x)*z[O_RAD+r]; c[r] = ab(z[O_LAM+r])*(ab(z[O_CEN+r])+z[O_RAD+r]); }
        for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) { int p = pr(i, j), l = 4*p%32; float u = pairUp(i, j, z[O_R+4*p], z[O_R+4*p+1], z[O_R+4*p+2], z[O_R+4*p+3]); z[O_UP+p] = u; e0[l] += u; c[l] += size(z, i, j, u); }
        val = sum(a); G = sum(b); T = sum(e0); mr = sum(c)*E; slack = val-T-G; if (slack > mr) { why[5]++; return 0; }
      }
    }
    float[] x = new float[32]; for (int c = 0; c < NC; c++) x[c] = z[O_HI+c]-z[O_LO+c]; if (max(x) < WHAND) return 2;
    split = 0; float best = -1; for (int c = 0; c < NC; c++) { float s = c == 1 ? -1 : (w[c]*is+WWIDTH*x[c])*(c == 0 ? RW : 1); if (x[c] < 1e-4f) s = -1; if (s > best) { best = s; split = c; } }
    if (test && LA != 0) {
      int c = split, i = c/2; float mid = (z[O_LO+c]+z[O_HI+c])*0.5f; alive = 0;
      for (int h = 0; h < 2; h++) {
        boolean empty = false; Arrays.fill(e0, 0); for (int f = 0; f < N-1; f++) { int j = f < i ? f : f+1, l = 4*(h*(N-1)+f)%32, p = pr(i, j); if (halfrect(z, c, j, h, mid, d) == 0) { empty = true; continue; } float u = pairUp(Math.max(i, j), Math.min(i, j), d[0], d[1], d[2], d[3]); e0[l] += mn(u, z[O_UP+p])-z[O_UP+p]; }
        if (!empty && !(half(val, T+sum(e0), G, g[c], z[O_RAD+c], (h == 0 ? z[O_LO+c] : mid)-z[O_CEN+c], (h == 0 ? mid : z[O_HI+c])-z[O_CEN+c]) > 2.0f*mr)) alive |= 1<<h;
      }
      if (alive == 0) { why[6]++; return 0; }
    }
    return 1;
  }
  /** Upper end of al f_x + be f_y - B (dx-px) - C (dy-py) for the pair i > j on a rectangle. */
  float pairUp(int i, int j, float x0, float x1, float y0, float y1) { int p = pr(i, j), o = O_M+8*p; float al = z[O_LAM+2*i]-z[O_LAM+2*j], be = z[O_LAM+2*i+1]-z[O_LAM+2*j+1], h = -1e30f; for (int k = 0; k < 4; k++) h = mx(h, side(k, x0, x1, y0, y1, al, be, z[o], z[o+1], z[o+7])); return h+shift(z, i, j); }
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
  void load(float[] b) { System.arraycopy(b, 0, z, 0, 2*NC); mask = (int)b[2*NC]; }
  float[] save() { float[] b = Arrays.copyOf(z, 2*NC+1); b[2*NC] = mask; return b; }
  /** The open halves of the box just split. */
  List<float[]> kids() { float m = (z[split]+z[NC+split])*0.5f; List<float[]> o = new ArrayList<>(2); for (int h = 0; h < 2; h++) if ((alive>>h&1) != 0) { float[] b = save(); b[h == 0 ? NC+split : split] = m; o.add(b); } return o; }
  /** Unbiased estimate of the tree: {nodes, stage A, stage B, handovers, seconds, visited} */
  double[] estimate(int K, long seed) {
    SplittableRandom rnd = new SplittableRandom(seed); List<float[]> X = new ArrayList<>(); X.addAll(Arrays.asList(roots())); double wt = 1, nodes = 0, b = 0, h = 0, seen = 0; long t0 = System.nanoTime();
    while (!X.isEmpty()) {
      int c = X.size(); if (c > K) { for (int i = 0; i < K; i++) Collections.swap(X, i, i+rnd.nextInt(c-i)); wt *= (double)c/K; X = X.subList(0, K); }
      nodes += wt*X.size(); seen += X.size(); long b0 = nB; List<float[]> Y = new ArrayList<>();
      for (float[] s : X) { load(s); int r = node(); if (r == 2) h += wt; else if (r == 1) Y.addAll(kids()); }
      b += wt*(nB-b0); X = Y;
    }
    return new double[]{nodes, nodes, b, h, (System.nanoTime()-t0)/1e9, seen};
  }
  static int mix(float[] z, int kind, float slack) { int h = 0x9E3779B9*(kind+1)^asi(slack); for (int c = 0; c < 2*NC; c++) { h ^= asi(z[c]); h *= 0x01000193; h ^= h>>>15; } return h; }
  /** hash of the node just processed with outcome r */
  long hash(int r) { return mix(z, r == 1 ? alive : 2*r, slack) & 0xffffffffL; }
  /** The complete tree below one cell, as the GPU does it: {nodes, sum of node hashes, handovers} */
  long[] cell(float[] root, List<float[]> hand) {
    long m = 0, h = 0, k = 0; ArrayDeque<float[]> st = new ArrayDeque<>(); st.push(root);
    while (!st.isEmpty()) { load(st.pop()); m++; int r = node(); h += hash(r); if (r == 1) for (float[] q : kids()) st.push(q); else if (r == 2) { k++; if (hand != null) hand.add(save()); } }
    return new long[]{m, h, k};
  }
  /** Top of the tree, level by level, until at least `want` nodes are open: the cells. */
  static List<float[]> cells(int want, List<float[]> hand, long[] top) {
    List<float[]> front = new ArrayList<>(Arrays.asList(roots())); ThreadLocal<FC> tl = ThreadLocal.withInitial(FC::new);
    while (!front.isEmpty() && front.size() < want) { top[0] += front.size(); List<float[]> now = front; front = IntStream.range(0, now.size()).parallel().mapToObj(i -> { FC f = tl.get(); f.load(now.get(i)); int r = f.node(); if (r == 2) synchronized (hand) { hand.add(f.save()); } return r == 1 ? f.kids() : new ArrayList<float[]>(); }).flatMap(List::stream).collect(Collectors.toList()); }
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
        while (!front.isEmpty() && front.size() < 20000) { List<float[]> Y = new ArrayList<>(); for (float[] s : front) { f.load(s); cnt[0]++; int r = f.node(); if (r == 2) hand.add(f.save()); else if (r == 1) Y.addAll(f.kids()); } front = Y; }
        st.addAll(front); List<FC> fs = Collections.synchronizedList(new ArrayList<>(List.of(f)));
        all(IntStream.range(0, threads).boxed().collect(Collectors.toList()), threads, k -> { FC c = new FC(); fs.add(c); long m = 0; float[] s; ArrayDeque<float[]> own = new ArrayDeque<>(); while ((s = st.poll()) != null) { own.push(s); while (!own.isEmpty()) { c.load(own.pop()); m++; int r = c.node(); if (r == 2) hand.add(c.save()); else if (r == 1) for (float[] q : c.kids()) own.push(q); } } synchronized (cnt) { cnt[0] += m; } });
        long b = 0; long[] w = new long[8]; for (FC c : fs) { b += c.nB; for (int k = 0; k < 8; k++) w[k] += c.why[k]; }
        System.out.printf(Locale.US, "TREE n=%d nodes=%d B=%d handover=%d why=%s %.1fs%n", N, cnt[0], b, hand.size(), Arrays.toString(w), (System.nanoTime()-t0)/1e9);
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
      case "refine": {                                       // refine cells counts size out: replace every cell of more than size nodes by the open nodes a few levels further down, about nodes/size of them (ten times as many where boxes were handed over, because those cells are all recomputed). out.map has one line per old cell: new cells, and what lies above them (nodes, hash sum, handovers)
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); double size = Double.parseDouble(g[3]); List<List<float[]>> sub = new ArrayList<>(), hd = new ArrayList<>(); String[] map = new String[cs.size()]; for (int i = 0; i < cs.size(); i++) { sub.add(null); hd.add(new ArrayList<>()); }
        IntStream.range(0, cs.size()).parallel().forEach(i -> { String[] q = ls.get(i).split(" "); double c = Double.parseDouble(q[0])*(q[2].equals("0") ? 1 : 10); long m = 0, h = 0, k = 0; List<float[]> X = List.of(cs.get(i)); FC f = c > size ? new FC() : null; while (f != null && !X.isEmpty() && X.size() < Math.min(c/size, 100000)) { List<float[]> Y = new ArrayList<>(); for (float[] x : X) { f.load(x); m++; int r = f.node(); h += f.hash(r); if (r == 2) { k++; hd.get(i).add(f.save()); } else if (r == 1) Y.addAll(f.kids()); } X = Y; } sub.set(i, X); map[i] = X.size()+" "+m+" "+Long.toUnsignedString(h)+" "+k; });
        write(g[4], sub.stream().flatMap(List::stream).collect(Collectors.toList())); write(g[4]+".hand", hd.stream().flatMap(List::stream).collect(Collectors.toList())); Files.write(Path.of(g[4]+".map"), Arrays.asList(map)); System.out.printf(Locale.US, "REFINE %d cells -> %d, %.1fs%n", cs.size(), sub.stream().mapToInt(List::size).sum(), (System.nanoTime()-t0)/1e9); break;
      }
      case "some": {                                        // some cells counts lo hi number seed threads: nodes of this kernel on chosen cells
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); double lo = Double.parseDouble(g[3]), hi = Double.parseDouble(g[4]); List<Integer> ix = new ArrayList<>(); for (int i = 0; i < ls.size(); i++) { double c = Double.parseDouble(ls.get(i).split(" ")[0]); if (c >= lo && c <= hi) ix.add(i); } Collections.shuffle(ix, new Random(Long.parseLong(g[6]))); List<Integer> iy = ix.subList(0, Math.min(ix.size(), Integer.parseInt(g[5])));
        long[] r = new ForkJoinPool(Integer.parseInt(g[7])).submit(() -> iy.parallelStream().map(i -> { FC f = new FC(); long[] c = f.cell(cs.get(i), null); synchronized (tot) { for (int q = 0; q < 8; q++) tot[q] += f.why[q]; } return new long[]{c[0], f.nB, Long.parseLong(ls.get(i).split(" ")[0])}; }).reduce(new long[3], (p, q) -> new long[]{p[0]+q[0], p[1]+q[1], p[2]+q[2]})).get(); double t = (System.nanoTime()-t0)/1e9;
        System.out.printf(Locale.US, "nodes %d ratio %.3f, stage B %d, why %s, %.1fs%n", r[0], r[0]/(double)r[2], r[1], Arrays.toString(tot), t); break;
      }
      case "hands": {                                        // hands cellfile resultfile threads handfile...: recompute every cell with a handover; the boxes must be the same bit for bit
        List<float[]> cs = read(g[1]); List<String> ls = Files.readAllLines(Path.of(g[2])); List<float[]> want = new ArrayList<>(), got = Collections.synchronizedList(new ArrayList<>()); for (int i = 4; i < g.length; i++) want.addAll(read(g[i])); int[] ix = IntStream.range(0, cs.size()).filter(i -> !ls.get(i).endsWith(" 0")).toArray();
        long[] r = new ForkJoinPool(Integer.parseInt(g[3])).submit(() -> Arrays.stream(ix).parallel().mapToObj(i -> { long[] c = new FC().cell(cs.get(i), got); return new long[]{c[0], ls.get(i).equals(c[0]+" "+Long.toUnsignedString(c[1])+" "+c[2]) ? 0 : 1}; }).reduce(new long[2], (p, q) -> new long[]{p[0]+q[0], p[1]+q[1]})).get();
        String[] A = want.stream().map(Arrays::toString).sorted().toArray(String[]::new), B = got.stream().map(Arrays::toString).sorted().toArray(String[]::new);
        System.out.printf(Locale.US, "HANDS cells=%d nodes=%d mismatches=%d boxes=%d %s %.1fs%n", ix.length, r[0], r[1], B.length, Arrays.equals(A, B) ? "identical" : "DIFFERENT", (System.nanoTime()-t0)/1e9); break;
      }
      case "pairs": {                                        // pairs number seed: the bound of side() against the largest value of al f_x + be f_y - B x - C y found by sampling, in double precision
        long num = Long.parseLong(g[1]); long[] bad = {0, 0}; double[] w = {0, 0};
        IntStream.range(0, 64).parallel().forEach(k -> { SplittableRandom r = new SplittableRandom(Long.parseLong(g[2])*64+k); long b = 0, none = 0; double loose = 0, cnt = 0; for (long q = 0; q < num/64; q++) {
          double L = Math.pow(10, 1-4*r.nextDouble()), cx = (r.nextDouble()-.5)*Math.pow(10, .9-3*r.nextDouble()), cy = (r.nextDouble()-.5)*Math.pow(10, .9-3*r.nextDouble()); float x0 = (float)(cx-L*r.nextDouble()), x1 = (float)(cx+L*r.nextDouble()), y0 = (float)(cy-L*Math.pow(r.nextDouble(), 3)), y1 = (float)(cy+L*Math.pow(r.nextDouble(), 3)); if (r.nextInt(6) == 0) x0 = 0; if (r.nextInt(6) == 0) y0 = 0; if (r.nextInt(20) == 0) x1 = x0; if (r.nextInt(20) == 0) y1 = y0; if (x1 < x0 || y1 < y0) continue;
          float m = r.nextInt(3) == 0 ? mx((sqlo(x0, x1)+sqlo(y0, y1))*(1-E), .1f) : (float)Math.pow(10, -1+2*r.nextDouble()), al = (float)(2*r.nextDouble()-1), be = (float)(2*r.nextDouble()-1), B = (float)((2*r.nextDouble()-1)*Math.pow(10, 1-4*r.nextDouble())), C = (float)((2*r.nextDouble()-1)*Math.pow(10, 1-4*r.nextDouble())); if (r.nextInt(3) == 0) { float c = cub(x0, y1, m); B = al*c; C = be*c; }
          float h = -1e30f; for (int e = 0; e < 4; e++) h = mx(h, side(e, x0, x1, y0, y1, al, be, B, C, m)); double best = -1e300, sc = 0;
          for (int a = 0; a <= 40; a++) for (int c = 0; c <= 40; c++) { double x = a == 40 ? x1 : x0+((double)x1-x0)*a/40, y = c == 40 ? y1 : y0+((double)y1-y0)*c/40; for (int e = 0; e < 3; e++) { double X = x, Y = y; if (e == 1) { double z = m-y*y; if (z < 0) continue; X = x < (x0+x1)/2 ? -Math.sqrt(z) : Math.sqrt(z); } if (e == 2) { double z = m-x*x; if (z < 0) continue; Y = y < (y0+y1)/2 ? -Math.sqrt(z) : Math.sqrt(z); } if (X < x0 || X > x1 || Y < y0 || Y > y1) continue; double s = X*X+Y*Y; if (s < m*(1-1e-15)) continue; double v = (al*X+be*Y)/(s*Math.sqrt(s))-B*X-C*Y; if (v > best) best = v; } }
          if (best < -1e299) { none++; continue; } if (h < best) { b++; if (b < 3) System.out.println("BOUND TOO SMALL "+h+" < "+best+" rect "+x0+" "+x1+" "+y0+" "+y1+" al "+al+" be "+be+" B "+B+" C "+C+" m "+m); } double r2 = Math.max(m, sqlo(x0, x1)+sqlo(y0, y1)); loose += (h-best)*r2/Math.hypot(al, be); cnt++; }
          synchronized (bad) { bad[0] += b; bad[1] += none; w[0] += loose; w[1] += cnt; } });
        System.out.printf(Locale.US, "PAIRS %.0f bounds, %d too small, mean excess %.4f of the largest force, %d rectangles without a point, %.1fs%n", w[1], bad[0], w[0]/w[1], bad[1], (System.nanoTime()-t0)/1e9); break;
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
          load(b); int g = node(); List<float[]> o = g == 1 ? kids() : g == 2 ? List.of(save()) : List.of(); boolean yes = false; for (float[] x : o) { boolean in = true; for (int i = 0; i < N; i++) for (int e = 0; e < 2; e++) { int v = 2*i+e; if (x[v] > V[i][e]+1e-11 || x[NC+v] < V[i][e]-1e-11) in = false; } yes |= in; } if (!yes) bad++; tot++;
        }
      }
    }
      if (hits == 0) { System.out.println("no strip assignment contains this configuration turned onto body "+f); bad += 1000000; } }
    return new long[]{bad, nB-b0, tot};
  }
}
