    // ------------------------------------------------------------------ the same tree search with boxes that do not depend on each other: any order, any number side by side, always the same tree
    static final class Tree2 extends Tree {
        final ArrayList<float[]> ends = new ArrayList<>(); int chk;      // chk: sum of the bits of all values S and of all boxes put on the stack, for the comparison with the GPU

        Tree2() { K.alone = Q.alone = true; }
        /** log2 and 2^y in plain float operations (only for the choice of the tree) */
        static float lg(float x) { int b = Float.floatToRawIntBits(x), k = (b - 0x3f400000) >> 23; float m = Float.intBitsToFloat(b - (k << 23)), s = (m - 1) / (m + 1), z = s * s; return Math.fma(Math.fma(Math.fma(Math.fma(1f / 7, z, 0.2f), z, 1f / 3), z, 1f) * s, 2.8853900f, (float) k); }
        static float two(float y) { y = Math.max(-120f, Math.min(120f, y)); float k = (float) Math.rint(y), f = y - k, q = Math.fma(Math.fma(Math.fma(Math.fma(Math.fma(1.3333558e-3f, f, 9.6181291e-3f), f, 5.5504109e-2f), f, 0.24022651f), f, 0.69314718f), f, 1f); return Float.intBitsToFloat(Float.floatToRawIntBits(q) + ((int) k << 23)); }
        // --- choice of the side: the CAND sides with the largest scores; every half gets an estimate of what the first stage would leave of it, for which only the forces of the halved body are computed again
        final float[] bl = new float[N], bh = new float[N], side = new float[N], tot = new float[2 * N], own = new float[4], sum = new float[4], hc = new float[2], X0, X1, Y0, Y1, F; final int[] ord = new int[N + 1];
        { int m = P + 2 * N * (n - 1) + L; X0 = new float[m]; X1 = new float[m]; Y0 = new float[m]; Y1 = new float[m]; F = new float[4 * m]; }
        void rect(int m, int i, int j) { X0[m] = bl[2 * i] - bh[2 * j] - PAD1; X1[m] = bh[2 * i] - bl[2 * j] + PAD1; float y = bl[2 * i + 1] - bh[2 * j + 1] - PAD1; Y0[m] = j >= K.group(i) ? Math.max(y, 0f) : y; Y1[m] = bh[2 * i + 1] - bl[2 * j + 1] + PAD1; }
        /** bounds of the forces for the rectangles from..to: F[4m..] = x low, x high, y low, y high */
        void pull(int from, int to) {
            FloatVector z = k(0f); float[] t = new float[L]; for (int m = from; m < to; m += L) {
                FloatVector x0 = FloatVector.fromArray(S, X0, m), x1 = FloatVector.fromArray(S, X1, m), y0 = FloatVector.fromArray(S, Y0, m), y1 = FloatVector.fromArray(S, Y1, m), ox = mx(mx(z, x0), x1.neg()), oy = mx(mx(z, y0), y1.neg()), sx = mx(x0.mul(x0), x1.mul(x1)), sy = mx(y0.mul(y0), y1.mul(y1)); ox = ox.mul(ox); oy = oy.mul(oy);
                FloatVector[] f = {Kern.fhi(x1.neg(), x0.neg(), oy, sy).neg(), Kern.fhi(x0, x1, oy, sy), Kern.fhi(y1.neg(), y0.neg(), ox, sx).neg(), Kern.fhi(y0, y1, ox, sx)};
                for (int e = 0; e < 4; e++) { f[e].intoArray(t, 0); for (int q = 0; q < L && m + q < to; q++) F[4 * (m + q) + e] = t[q]; }
            }
        }
        /** what is left of a side [a, b] if the solution must lie in [c, d] too and the sum of all bodies is 0 (sl, sh: sums of the ends) */
        static float left(float a, float b, float c, float d, float sl, float sh) { return Math.max(0f, Math.min(Math.min(b, d), a - sl) - Math.max(Math.max(a, c), b - sh)); }
        static int pr(int a, int b) { return a > b ? a * (a - 1) / 2 + b : b * (b - 1) / 2 + a; }
        static float inv(float x) { return 1 / Math.max(1e-9f, x); }
        @Override int choose(int l) {
            float wide = 0, top = 0; Arrays.fill(sum, 0); for (int v = 0; v < N; v++) { bl[v] = K.nlo[v * L + l]; bh[v] = K.nhi[v * L + l]; side[v] = bh[v] - bl[v]; wide = Math.max(wide, side[v]); top = Math.max(top, K.sc[v * L + l]); sum[2 * (v & 1)] += bl[v]; sum[2 * (v & 1) + 1] += bh[v]; }
            if (wide < SMALL) return -1;
            int m = 0; for (int v = 0; v < N; v++) if (side[v] >= REL * wide) { int k = m++; for (; k > 0 && K.sc[ord[k - 1] * L + l] < K.sc[v * L + l]; k--) ord[k] = ord[k - 1]; ord[k] = v; }
            m = Math.min(m, CAND); for (int p = 0; p < P; p++) rect(p, I[p], J[p]); int at = P;
            for (int k = 0; k < m; k++) for (int s = 0; s < 2; s++) { int v = ord[k], u = v >> 1; float a = bl[v], b = bh[v], mid = (1 - CUT) * a + CUT * b; if (s == 0) bh[v] = mid; else bl[v] = mid; for (int q = 0; q < n; q++) if (q != u) rect(at++, Math.max(u, q), Math.min(u, q)); bl[v] = a; bh[v] = b; }
            pull(0, at); Arrays.fill(tot, 0); for (int u = 0; u < n; u++) for (int q = 0; q < n; q++) if (q != u) add(tot, 4 * u, 4 * pr(u, q), q < u);
            int best = 0; float least = 0; at = P;
            for (int k = 0; k < m; k++) {
                int v = ord[k], u = v >> 1, y = v & 1; float a = bl[v], b = bh[v], mid = (1 - CUT) * a + CUT * b;
                for (int s = 0; s < 2; s++) {
                    float keep = sum[2 * y + 1 - s]; if (s == 0) { sum[2 * y + 1] += mid - b; bh[v] = mid; } else { sum[2 * y] += mid - a; bl[v] = mid; }
                    float p = 1; Arrays.fill(own, 0);
                    for (int q = 0; q < n; q++) if (q != u) {
                        int e = 4 * at++, f = 4 * pr(u, q), d = 4 * q; add(own, 0, e, q < u);
                        float z0, z1, z2, z3; if (u > q) { z0 = tot[d] + F[f + 1] - F[e + 1]; z1 = tot[d + 1] + F[f] - F[e]; z2 = tot[d + 2] + F[f + 3] - F[e + 3]; z3 = tot[d + 3] + F[f + 2] - F[e + 2]; } else { z0 = tot[d] - F[f] + F[e]; z1 = tot[d + 1] - F[f + 1] + F[e + 1]; z2 = tot[d + 2] - F[f + 2] + F[e + 2]; z3 = tot[d + 3] - F[f + 3] + F[e + 3]; }
                        p *= left(bl[2 * q], bh[2 * q], z0, z1, sum[0], sum[1]) * inv(side[2 * q]); if (q > 0) p *= left(bl[2 * q + 1], bh[2 * q + 1], z2, z3, sum[2], sum[3]) * inv(side[2 * q + 1]);
                    }
                    p *= left(bl[2 * u], bh[2 * u], own[0], own[1], sum[0], sum[1]) * inv(side[2 * u]); if (u > 0) p *= left(bl[2 * u + 1], bh[2 * u + 1], own[2], own[3], sum[2], sum[3]) * inv(side[2 * u + 1]);
                    hc[s] = p > 1e-30f ? two(VOL * lg(p)) : 0; sum[2 * y + 1 - s] = keep; bl[v] = a; bh[v] = b;
                }
                float c = (hc[0] + hc[1]) * two(-SCO * lg(Math.max(1e-3f, K.sc[v * L + l] / (top + 1e-30f))) - POW * lg(side[v] / wide)); if (k == 0 || c < least) { best = k; least = c; }
            }
            return ord[best];
        }
        /** adds the force of the pair at F[f..] to the sums at t[o..], as the force on the body with the larger number or on the other one */
        void add(float[] t, int o, int f, boolean larger) { if (larger) for (int e = 0; e < 4; e++) t[o + e] += F[f + e]; else for (int e = 0; e < 4; e++) t[o + e] -= F[f + (e ^ 1)]; }
        @Override void run(float[] lo0, float[] hi0, boolean[] same, int first) {
            K.same = Q.same = same; K.first = Q.first = first; sp = 0; chk = 0; ends.clear(); Arrays.fill(pla, 0); Arrays.fill(pbe, 0); Arrays.fill(act, false); Arrays.fill(split, false);
            for (int v = 0; v < N; v++) for (int l = 0; l < L; l++) { K.lo[v * L + l] = lo0[v]; K.hi[v * L + l] = hi0[v]; }
            boxes++; K.contract(); if (K.alive[0] == 0) { exclA++; return; }
            push(0, K.lo, K.hi, pla, pbe, 0, 0); int width = WIDTH;
            while (boxes < limit) {
                int left = active();
                if (sp > 0 && left <= width / 2) {                                      // new boxes for the free lanes; geometry() gives the others the same numbers again
                    for (int l = 0; l < width; l++) if (!act[l] && sp > 0) { pop(l); act[l] = true; bt[l] = 0; psiG[l] = -BIG; K.slope[l] = K.newt[l] = K.drop[l] = 0; for (int v = 0; v < N; v++) { int x = v * L + l; K.nlo[x] = K.lo[x]; K.nhi[x] = K.hi[x]; } }
                    K.geometry(); left = active();
                }
                if (left == 0) break;
                K.evaluate(); K.tighten(); batchIts++; evals += left; scored = false; for (int l = 0; l < L; l++) if (act[l]) chk += Float.floatToRawIntBits(K.Sv[l]);
                for (int l = 0; l < L; l++) if (act[l]) {
                    if (K.Sv[l] > 0) { act[l] = false; exclB++; continue; }                              // the test (Lemma 12) discards box l
                    float psi = Math.fma(-0.69314718f, K.lns[l], K.raw[l]), d = psi - psiG[l]; boolean good = d >= 0; K.newt[l] = good ? 1 : 0; K.drop[l] = d;
                    if (good) { psiG[l] = psi; bt[l] = 0; } else bt[l]++;
                    if (good && it[l] > 0 && d < STOP || bt[l] > 4 || it[l] >= MAXIT) giveUp(l, good);
                }
                if (active() > 0) {
                    K.factor(); K.update();
                    for (int l = 0; l < L; l++) if (act[l]) { it[l]++; if (K.newt[l] > 0 && it[l] > FIRST && !(K.gain[l] >= Math.max(STOPG, -STOPR * K.Sv[l]))) giveUp(l, false); }
                }
                int any = -1; for (int l = 0; l < L; l++) if (split[l]) { if (var[l] >= 0) any = l; else { split[l] = false; hand++; ends.add(lane(K.nlo, K.nhi, l)); } }
                if (any >= 0) for (int s = 0; s < 2; s++) {
                    for (int l = 0; l < L; l++) { int from = split[l] ? l : any, x = var[from] * L + l; copyLane(K.nlo, from, Q.lo, l); copyLane(K.nhi, from, Q.hi, l); float mid = (1 - CUT) * Q.lo[x] + CUT * Q.hi[x]; if (s == 0) Q.hi[x] = mid; else Q.lo[x] = mid; }
                    Q.contract();
                    for (int l = 0; l < L; l++) if (split[l]) { boxes++; if (Q.alive[l] == 0) exclA++; else { for (int v = 0; v < N; v++) chk += Float.floatToRawIntBits(Q.lo[v * L + l]) * (2 * v + 1) + Float.floatToRawIntBits(Q.hi[v * L + l]) * (2 * v + 101); push(l, Q.lo, Q.hi, pla, pbe, 0, dep[l] + 1); } }
                }
                Arrays.fill(split, false);
            }
            if (sp == 0 && active() == 0) finishAll();
        }
        /** the small boxes go to double precision in the order of their coordinates, so the result does not depend on the order of the search */
        void finishAll() {
            ends.sort((f, g) -> { for (int k = 0; k < f.length; k++) { int c = Float.compare(f[k], g[k]); if (c != 0) return c; } return 0; });
            for (float[] f : ends) { double[] a = new double[N], b = new double[N]; for (int v = 0; v < N; v++) { a[v] = f[v]; b[v] = f[N + v]; } fin.finish(a, b); }
        }
    }
