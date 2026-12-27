#define FN static __device__ __forceinline__
#define ARR float*
#define UNROLL _Pragma("unroll")
//DEFS
#define asi __float_as_int
#define asf __int_as_float
//TABLES
//CORE
typedef unsigned long long u64;
FN unsigned mix(const float* z, int kind, float slack) { unsigned h = (0x9E3779B9u*(unsigned)(kind+1))^(unsigned)asi(slack); for (int c = 0; c < 2*NC; c++) { h ^= (unsigned)asi(z[c]); h *= 0x01000193u; h ^= h>>15; } return h; }
// stage A, one thread per box: the survivors go to q
extern "C" __global__ void kA(const float* S, const int* C, long long cap, long long base, int n, const int* M, float* q, int* qc, long long qcap, unsigned* cnt, u64* cn, u64* ch) {
  int id = blockIdx.x*blockDim.x+threadIdx.x; if (id >= n) return; float z[5*NC], d[4]; long long at = base+id; int cell = C[at];
  for (int c = 0; c < 2*NC; c++) z[c] = S[c*cap+at];
  if (stageA(z, M[cell], d) != 0) { unsigned k = atomicAdd(&cnt[0], 1u); for (int c = 0; c < 2*NC; c++) q[c*qcap+k] = z[c]; qc[k] = cell; }
  else { atomicAdd(&cn[cell], (u64)1); atomicAdd(&ch[cell], (u64)mix(z, 0, 0.0f)); }
}
#define WSYNC __syncwarp()
#define ALL 0xffffffffu
#define SHFL(x, l) __shfl_sync(ALL, x, l)
FN float sum(float x) { UNROLL for (int e = 1; e < 32; e *= 2) x = x+__shfl_xor_sync(ALL, x, e); return x; }
FN float most(float x) { UNROLL for (int e = 1; e < 32; e *= 2) x = mx(x, __shfl_xor_sync(ALL, x, e)); return x; }
FN float top4(float x) { x = mx(x, __shfl_xor_sync(ALL, x, 1)); return mx(x, __shfl_xor_sync(ALL, x, 2)); }
// lam_t and the pair terms o, o+1 of all other bodies: lam_t - sum of +-z[o+q]
FN float rest(const float* z, int i, int q, float x) { UNROLL for (int l = 0; l < N; l++) if (l != i) { float v = z[O_M+8*pr(i, l)+q]; x = i > l ? x-v : x+v; } return x; }
// Stage B, one warp per box; the lanes do what the loops over r, v or c do in FC.node(). Returns 0 = empty, 1 = split, 2 = hand over
FN int nodeB(float* z, int t, int mask, int& split, int& alive, float& slack) {
  const int i = t < NC ? t>>1 : 0, q = t&1; const bool on = t < NC; const int r = on ? t : 0; float d[4]; bool bad;
  if (on) prep(z, t); WSYNC;
  bad = false; for (int e = t; e < NP; e += 32) if (model(z, mask, PI_[e], PJ_[e], d) == 0) bad = true; if (__any_sync(ALL, bad)) return 0;
  WSYNC; float bb = on ? rowS(z, t) : 0.0f; WSYNC;
  float it = 0.0f, g = 0.0f, lam = 0.0f, A[NC], Sr[NC]; bool good = false; UNROLL for (int v = 0; v < NC; v++) Sr[v] = z[O_S+NS*r+v];
  for (int k = 0; k <= PASSES; k++) {
    if (on) z[O_DE+t] = k == 0 ? 1.0f : inv(ab(g)*it+FLG); WSYNC;
    UNROLL for (int v = 0; v < NC; v++) A[v] = Sr[v]*z[O_DE+v];
    if (on) {
      float dg = 0.0f, pe[N]; UNROLL for (int f = 1; f < N; f++) { int l = i+f; if (l >= N) l -= N; pe[f] = pen(z, i, l, q, it); dg += pe[f]; }
      UNROLL for (int e = 0; e <= N; e++) if (e < N || t < N) {
        int s = t+e; if (s >= NC) s -= NC; const float* b = z+O_S+NS*s; float x = 0.0f; UNROLL for (int v = 0; v < NC; v++) x = fmaf(A[v], b[v], x);
        if (e == 0) { x += dg; x += RIDGE*x+1e-30f; } else if (e%2 == 0) x -= pe[e/2]; z[O_P+(s > t ? tri(s, t) : tri(t, s))] = x;
      }
    }
    WSYNC; UNROLL for (int s = 0; s < NC; s++) A[s] = z[O_P+(s > r ? tri(s, r) : tri(r, s))];
    float w = bb, di = 0.0f; bad = false;
    UNROLL for (int j = 0; j < NC; j++) {                    // Gauss-Jordan, lane t owns row t
      float p = SHFL(A[j], j), ip = inv(p); if (!(p > 0.0f)) bad = true; float f = -(A[j]*ip); if (t == j) { f = 0.0f; di = ip; }
      UNROLL for (int c = j+1; c < NC; c++) { float x = SHFL(A[c], j); if (t != j) A[c] = fmaf(f, x, A[c]); } float x = SHFL(w, j); if (t != j) w = fmaf(f, x, w);
    }
    if (bad) break;
    float ln = on ? w*di : 0.0f, L[NC], x = 0.0f, y = 0.0f; UNROLL for (int s = 0; s < NC; s++) L[s] = SHFL(ln, s);
    UNROLL for (int s = 0; s < NC; s++) x = fmaf(L[s], z[O_S+NS*s+r], x);
    UNROLL for (int l = 0; l < N; l++) if (l != i) y += ab(ln-(q == 0 ? L[2*l] : L[2*l+1]))*z[O_M+8*pr(i, l)+2+q];
    float s = sum(on ? ab(x)+0.5f*y : 0.0f); if (!(s > 1e-20f) || !(s < 1e20f)) break;
    it = inv(s); g = x; lam = ln; good = true; if (on) z[O_LAM+t] = ln; WSYNC;
  }
  float is = 0.0f, w = 0.0f, val = 0.0f, T = 0.0f, G = 0.0f, mr = 0.0f; bool test = false; if (good) { if (on) w = score(z, t, g); float s = sum(w); if (s > 0.0f && s < HUGE_) is = inv(s); }
  if (good) {
    float V = sum(on ? lam*bb : 0.0f), ml = most(ab(lam)); test = ab(V)*it > LAT && ml > 1e-20f && ml < 1e20f;
    if (test) {
      WSYNC; lam = clip(lam*(V < 0.0f ? -inv(ml) : inv(ml)), 1.0f); if (on) z[O_LAM+t] = lam; WSYNC;
      bad = false; for (int e = t; e < NP; e += 32) if (bend(z, mask, PI_[e], PJ_[e], d) == 0) bad = true; if (__any_sync(ALL, bad)) return 0; WSYNC;
      float h = on ? z[O_RAD+t] : 0.0f, de = 0.0f; g = rest(z, i, q, lam);
      { float Q[NC], s0 = 0.0f, s1 = 0.0f; UNROLL for (int l = 0; l < N; l++) { float a = 0.0f, b = 0.0f; if (l != i) { int o = O_M+8*pr(i, l); a = z[o+2+q]; b = z[o+3+q]; } Q[2*l] = a; Q[2*l+1] = b; s0 -= a; s1 -= b; }
        UNROLL for (int l = 0; l < N; l++) if (l == i) { Q[2*l] = s0; Q[2*l+1] = s1; } float dq = q == 0 ? s0 : s1, iq = dq > 1e-20f ? inv(dq) : 0.0f;
        for (int s = 0; s < QS; s++) UNROLL for (int v = 0; v < NC; v++) if (v != 1) { float x = iq > 0.0f ? fmaf(-g, iq, de) : g > 0.0f ? -h : h; x = clip(x, h); float D = SHFL(x-de, v); g = fmaf(Q[v], D, g); if (t == v) de = x; } }
      if (on) z[O_DE+t] = de; WSYNC;
      for (int e = t; e < NP; e += 32) slopes(z, PI_[e], PJ_[e]); WSYNC;
      // the proof: 0 = sum of lam F over any solution >= val-T-G
      g = rest(z, i, q, lam); float c = on ? z[O_CEN+t] : 0.0f, ms = ab(lam)*(ab(c)+h);
      for (int e = t; e < (4*NP+31)/32*32; e += 32) {        // full rounds: every lane has to take part in the shuffles
        int p = e>>2, a = p < NP ? PI_[p] : 1, b = p < NP ? PJ_[p] : 0, o = O_M+8*p, rr = O_R+4*p; float u = -1e30f; if (p < NP) u = side(e&3, z[rr], z[rr+1], z[rr+2], z[rr+3], z[O_LAM+2*a]-z[O_LAM+2*b], z[O_LAM+2*a+1]-z[O_LAM+2*b+1], z[o], z[o+1], z[o+7]); u = top4(u);
        if ((e&3) == 0 && p < NP) { u += shift(z, a, b); z[O_UP+p] = u; T += u; ms += size(z, a, b, u); }
      }
      val = sum(lam*c); G = sum(ab(g)*h); T = sum(T); mr = sum(ms)*E; slack = val-T-G; if (slack > mr) return 0; WSYNC;
    }
  }
  float x = on ? z[O_HI+t]-z[O_LO+t] : 0.0f; if (most(x) < WHAND) return 2;
  float sc = !on || t == 1 || x < 1e-4f ? -1.0f : (w*is+WWIDTH*x)*(t == 0 ? RW : 1.0f); split = __ffs(__ballot_sync(ALL, sc == most(sc)))-1;
  if (test && LA != 0) {
    int c = split, ic = c>>1; float mid = (z[O_LO+c]+z[O_HI+c])*0.5f, D0 = 0.0f, D1 = 0.0f, gc = SHFL(g, c); bool e0 = false, e1 = false;
    for (int e = t; e < (8*(N-1)+31)/32*32; e += 32) {
      int f = e>>2, hh = f < N-1 ? 0 : 1; bool real = f < 2*(N-1); if (!real) f = 0; if (hh != 0 && real) f -= N-1; int j = f < ic ? f : f+1, a = ic > j ? ic : j, b = ic > j ? j : ic, p = pr(a, b), o = O_M+8*p; float u = -1e30f; bool ok = real && halfrect(z, c, j, hh, mid, d) != 0;
      if (!real) ; else if (ok) u = side(e&3, d[0], d[1], d[2], d[3], z[O_LAM+2*a]-z[O_LAM+2*b], z[O_LAM+2*a+1]-z[O_LAM+2*b+1], z[o], z[o+1], z[o+7]); else if (hh == 0) e0 = true; else e1 = true;
      u = top4(u); if ((e&3) == 0 && ok) { float v = z[O_UP+p]; v = mn(u+shift(z, a, b), v)-v; if (hh == 0) D0 += v; else D1 += v; }
    }
    float rc = z[O_RAD+c], cc = z[O_CEN+c], lo = z[O_LO+c]-cc, hi = z[O_HI+c]-cc, mi = mid-cc; e0 = __any_sync(ALL, e0); e1 = __any_sync(ALL, e1);
    alive = (e0 || half(val, T+sum(D0), G, gc, rc, lo, mi) > 2.0f*mr ? 0 : 1)|(e1 || half(val, T+sum(D1), G, gc, rc, mi, hi) > 2.0f*mr ? 0 : 2); if (alive == 0) return 0;
  }
  return 1;
}
extern "C" __global__ void kB(const float* q, const int* qc, long long qcap, const int* M, float* os, int* oc, long long ocap, float* hs, int* hc, int hcap, unsigned* cnt, u64* cn, u64* ch, u64* ck, int n) {
  __shared__ float ZZ[NB*((NZ+3)/4*4)]; int t = threadIdx.x&31, w = threadIdx.x>>5; float* z = ZZ+w*((NZ+3)/4*4);
  for (;;) {
    int id = 0; if (t == 0) id = (int)atomicAdd(&cnt[3], 1u); id = SHFL(id, 0); if (id >= n) return; WSYNC;   // a shuffle is no memory barrier: other lanes may still read the last box (Astra)
    for (int c = t; c < 2*NC; c += 32) z[c] = q[c*qcap+id]; int cell = qc[id], split = 0, alive = 3; float slack = 0.0f; WSYNC;
    int kind = nodeB(z, t, M[cell], split, alive, slack), k = 0, m = kind == 2 ? 1 : kind == 0 ? 0 : (alive&1)+(alive>>1); WSYNC;
    if (t == 0) { atomicAdd(&cn[cell], (u64)1); atomicAdd(&ch[cell], (u64)mix(z, kind == 1 ? alive : 2*kind, slack)); if (kind == 2) atomicAdd(&ck[cell], (u64)1); if (m > 0) k = (int)atomicAdd(&cnt[kind], (unsigned)m); }
    if (m == 0) continue; k = SHFL(k, 0);
    if (kind == 2) { if (k < hcap) { if (t == 0) hc[k] = cell; for (int c = t; c < 2*NC; c += 32) hs[c*(long long)hcap+k] = z[c]; } continue; }
    float mid = (z[split]+z[NC+split])*0.5f;
    for (int h = 0; h < 2; h++) if ((alive>>h&1) != 0) { if (t == 0) oc[k] = cell; for (int c = t; c < 2*NC; c += 32) os[c*ocap+k] = c == (h == 0 ? NC+split : split) ? mid : z[c]; k++; }
  }
}
// append the children to the stack
extern "C" __global__ void kC(const float* os, const int* oc, long long ocap, float* S, int* C, long long cap, long long base, int n) { int id = blockIdx.x*blockDim.x+threadIdx.x; if (id >= n) return; for (int c = 0; c < 2*NC; c++) S[c*cap+base+id] = os[c*ocap+id]; C[base+id] = oc[id]; }
