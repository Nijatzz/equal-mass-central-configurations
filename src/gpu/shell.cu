#define FN static __device__ __forceinline__
#define ARR float*
#define IARR int*
//DEFS
#define TH 32
#define SYNC __syncthreads()
//TABLES
//CORE
FN unsigned mix(ARR z, int kind) { unsigned h = 0x9E3779B9u*(unsigned)(kind+1); for (int c = 0; c < 2*NC; c++) { h ^= (unsigned)__float_as_int(z[c]); h *= 0x01000193u; h ^= h>>15; } return h; }
// 0 empty, 1 split, 2 hand over to double precision, 3 same box again
FN int verdict(ARR z, IARR y, int scored, float before) {
  float w = 0.0f; for (int c = 0; c < NC; c++) w = mx(w, z[O_HI+c]-z[O_LO+c]); if (w < WHAND) return 2;
  if (!(width(z) > AGAIN*before)) return 3; return choose(z, y, scored) < WMIN ? 2 : 1;
}
typedef unsigned long long u64;
extern "C" __global__ void kA(const float* S, const int* C, long long cap, long long base, int n, const int* M, float* q, int* qc, long long qcap, float* os, int* oc, long long ocap, float* hs, int* hc, int hcap, unsigned* cnt, u64* cn, u64* ch, u64* ck) {
  int id = blockIdx.x*blockDim.x+threadIdx.x; if (id >= n) return; float z[5*NC], d[4]; int y[2*N+1]; long long at = base+id; int cell = C[at];
  for (int c = 0; c < 2*NC; c++) z[c] = S[c*cap+at];
  y[N] = M[cell]; float before = width(z); int r = stageA(z, y, d);
  if (r != 0 && r-1 <= BMAX) { unsigned k = atomicAdd(&cnt[0], 1u); for (int c = 0; c < 2*NC; c++) q[c*qcap+k] = z[c]; q[2*NC*qcap+k] = before; qc[k] = cell; return; }
  int kind = r == 0 ? 0 : verdict(z, y, 0, before); atomicAdd(&cn[cell], (u64)1); atomicAdd(&ch[cell], (u64)mix(z, kind)); if (kind == 0) return;
  if (kind == 2) { atomicAdd(&ck[cell], (u64)1); unsigned k = atomicAdd(&cnt[2], 1u); if (k < (unsigned)hcap) { for (int c = 0; c < 2*NC; c++) hs[c*(long long)hcap+k] = z[c]; hc[k] = cell; } return; }
  int m = kind == 1 ? 2 : 1; long long k = atomicAdd(&cnt[1], (unsigned)m); int v = kind == 1 ? y[2*N] : 0; float mid = kind == 1 ? (z[O_LO+v]+z[O_HI+v])*0.5f : 0.0f;
  for (int e = 0; e < m; e++) { for (int c = 0; c < 2*NC; c++) os[c*ocap+k+e] = m == 2 && ((e == 0 && c == O_LO+v) || (e == 1 && c == O_HI+v)) ? mid : z[c]; oc[k+e] = cell; }
}
extern "C" __global__ void kB(const float* q, const int* qc, long long qcap, const int* M, float* os, int* oc, long long ocap, float* hs, int* hc, int hcap, unsigned* cnt, u64* cn, u64* ch, u64* ck) {
  __shared__ float z[NZ]; __shared__ int F, KK, VV; __shared__ float TT, V1, V2; int t = threadIdx.x, id = blockIdx.x, cell = qc[id], mask = M[cell]; float d[4];
  for (int c = t; c < 2*NC; c += TH) z[c] = q[c*qcap+id]; if (t == 0) { F = 1; TT = 1.0f; } SYNC;
  if (t < NC) prep(z, t); SYNC;
  for (int p = t; p < NP; p += TH) if (encl(z, mask, PI_[p], PJ_[p], d) == 0) F = 0; SYNC;
  bool good = false;
  if (F != 0) {
    if (t < NC) rowS(z, t); SYNC;
    for (int k = 0; k <= PASSES; k++) {
      int ot = k == 0 ? O_S : O_X, ol = k == 0 ? O_L0 : O_L; float tt = TT;
      if (k > 0) { if (t < NC) { float w = sqrtf(1.0f/(ab(z[O_G+t])/tt+0.01f)); for (int r = 0; r < NC; r++) z[O_X+NC*r+t] = z[O_S+NC*r+t]*w; } SYNC; }
      for (int e = t; e < NT; e += TH) z[ol+e] = gram(z, ot, TR_[e], TS_[e], k, tt); SYNC;
      for (int j = 0; j < NC; j++) {
        int i = j+t; float v = 0.0f; if (i < NC) { v = z[ol+tri(i, j)]; for (int l = 0; l < j; l++) v = fmaf(-z[ol+tri(i, l)], z[ol+tri(j, l)], v); if (t == 0) z[ol+tri(j, j)] = v > 0.0f ? sqrtf(v) : -1.0f; }
        SYNC; if (t > 0 && i < NC) z[ol+tri(i, j)] = v/z[ol+tri(j, j)]; SYNC;
      }
      bool bad = false; for (int j = 0; j < NC; j++) if (z[ol+tri(j, j)] < 0.0f) bad = true; if (bad) break; if (k == 0) good = true;
      float x = t < NC ? z[O_BB+t] : 0.0f; SYNC;
      for (int l = 0; l < NC; l++) { if (t == l) { x = x/z[ol+tri(l, l)]; z[O_LAM+l] = x; } SYNC; if (t < NC && t > l) x = fmaf(-z[ol+tri(t, l)], z[O_LAM+l], x); }
      SYNC;
      for (int l = NC-1; l >= 0; l--) { if (t == l) { x = x/z[ol+tri(l, l)]; z[O_LAM+l] = x; } SYNC; if (t < l) x = fmaf(-z[ol+tri(l, t)], z[O_LAM+l], x); }
      SYNC;
      if (t < NC) z[O_G+t] = combG(z, O_LAM, t); if (t == NC) V1 = ab(combV(z, O_LAM)); if (t == NC+1) V2 = combN(z, O_LAM); SYNC;
      if (t == 0) { float val = V1, s = V2; for (int v = 0; v < NC; v++) s += ab(z[O_G+v]); TT = s; F = val > s*(1.0f+E) ? 0 : (!(val >= 0.3f*s) || !(s > 0.0f)) ? 1 : 2; } SYNC;
      if (F != 2) break;
    }
    if (F != 0 && good) { bool gone = t < NC && t != 1 && shrink(z, t) == 0; SYNC; if (gone) F = 0; SYNC; if (F != 0 && t < NC) z[O_W+t] = score(z, t); SYNC; }
  }
  if (t == 0) {
    int y[2*N+1]; int kind = 0; if (F != 0) kind = verdict(z, y, 1, q[2*NC*qcap+id]); atomicAdd(&cn[cell], (u64)1); atomicAdd(&ch[cell], (u64)mix(z, kind)); F = kind; if (kind == 1) VV = y[2*N];
    if (kind == 2) { atomicAdd(&ck[cell], (u64)1); KK = (int)atomicAdd(&cnt[2], 1u); } else if (kind != 0) KK = (int)atomicAdd(&cnt[1], kind == 1 ? 2u : 1u);
  }
  SYNC; int kind = F; if (kind == 0) return; int k = KK;
  if (kind == 2) { if (k < hcap) { for (int c = t; c < 2*NC; c += TH) hs[c*(long long)hcap+k] = z[c]; if (t == 0) hc[k] = cell; } return; }
  int m = kind == 1 ? 2 : 1, v = kind == 1 ? VV : 0; float mid = (z[O_LO+v]+z[O_HI+v])*0.5f;
  for (int e = 0; e < m; e++) { for (int c = t; c < 2*NC; c += TH) os[c*ocap+k+e] = m == 2 && ((e == 0 && c == O_LO+v) || (e == 1 && c == O_HI+v)) ? mid : z[c]; if (t == 0) oc[k+e] = cell; }
}
// append the children to the stack
extern "C" __global__ void kC(const float* os, const int* oc, long long ocap, float* S, int* C, long long cap, long long base, int n) { int id = blockIdx.x*blockDim.x+threadIdx.x; if (id >= n) return; for (int c = 0; c < 2*NC; c++) S[c*cap+base+id] = os[c*ocap+id]; C[base+id] = oc[id]; }
