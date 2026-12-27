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
// combN() and shrink() of core.inc with the multipliers in registers
FN float lamN(ARR z, const float* x) {
  float t = 0.0f; _Pragma("unroll") for (int r = 0; r < NC; r++) t += ab(x[r])*z[O_EPS+r];
  _Pragma("unroll") for (int i = 1; i < N; i++) _Pragma("unroll") for (int j = 0; j < i; j++) { int p = i*(i-1)/2+j; t += ab(x[2*i]-x[2*j])*z[O_EP+2*p]; t += ab(x[2*i+1]-x[2*j+1])*z[O_EP+2*p+1]; }
  return t < HUGE_ ? t*(1.0f+E)+1e-30f : 1e38f*10.0f;
}
FN int shrinkR(ARR z, int k) {
  float x[NC]; const float *L = z+O_L0, *S = z+O_S;
  _Pragma("unroll") for (int r = 0; r < NC; r++) x[r] = S[NC*r+k];
  _Pragma("unroll") for (int i = 0; i < NC; i++) { float v = x[i]; _Pragma("unroll") for (int l = 0; l < i; l++) v = fmaf(-L[i*(i+1)/2+l], x[l], v); x[i] = v/L[i*(i+1)/2+i]; }
  _Pragma("unroll") for (int i = NC-1; i >= 0; i--) { float v = x[i]; _Pragma("unroll") for (int l = NC-1; l > i; l--) v = fmaf(-L[l*(l+1)/2+i], x[l], v); x[i] = v/L[i*(i+1)/2+i]; }
  float val = 0.0f; _Pragma("unroll") for (int r = 0; r < NC; r++) val = fmaf(x[r], z[O_BB+r], val);
  float t = lamN(z, x), gk = 0.0f; _Pragma("unroll") for (int v = 0; v < NC; v++) { float g = 0.0f; _Pragma("unroll") for (int r = 0; r < NC; r++) g = fmaf(x[r], S[NC*r+v], g); if (v == k) gk = g; else t += ab(g); } t *= 1.0f+E;
  if (!(gk > 1e-6f) || !(gk < HUGE_) || !(ab(val) < HUGE_)) return 1;
  float c = z[O_CEN+k], a = z[O_RAD+k]*((-val-t)/gk), b = z[O_RAD+k]*((-val+t)/gk), e = E*(ab(c)+ab(a)+ab(b)); a = c+a-e; b = c+b+e;
  if (a > z[O_LO+k]) z[O_LO+k] = a; if (b < z[O_HI+k]) z[O_HI+k] = b; return z[O_LO+k] > z[O_HI+k] ? 0 : 1;
}
// Stage B. One warp per box, NB boxes and WB warps per block; the extra warps only help with the pairs. Same operations in the same order as stageB() in shell.java.
#ifndef NB
#define NB (N <= 9 ? 8 : 7)
#endif
#ifdef WBX
#define WB WBX
#else
#define WB 8
#endif
#define WSYNC __syncwarp()
#define UNROLL _Pragma("unroll")
extern "C" __global__ void kB(const float* q, const int* qc, long long qcap, const int* M, float* os, int* oc, long long ocap, float* hs, int* hc, int hcap, unsigned* cnt, u64* cn, u64* ch, u64* ck, int n) {
  __shared__ float Z[NB*NZ]; __shared__ float PEN[NB*2*NP]; __shared__ int FF[NB]; int w = threadIdx.x>>5, t = threadIdx.x&31, id = blockIdx.x*NB+w; float* z = Z+w*NZ; bool mine = w < NB && id < n;
  if (mine) { if (t < NC) { z[O_LO+t] = q[t*qcap+id]; z[O_HI+t] = q[(NC+t)*qcap+id]; prep(z, t); } if (t == 0) FF[w] = 1; } __syncthreads();
  // several lanes may store the same 0 in FF[b]; one of the equal stores always succeeds
  for (int e = threadIdx.x; e < NB*NP; e += 32*WB) { int b = e/NP, p = e-b*NP, ib = blockIdx.x*NB+b; if (ib < n) { float d[4]; if (encl(Z+b*NZ, M[qc[ib]], PI_[p], PJ_[p], d) == 0) FF[b] = 0; } } __syncthreads();
  if (!mine) return;
  int cell = qc[id], F = FF[w]; bool good = false; float TT = 1.0f; const unsigned ALL = 0xffffffffu;
  if (F != 0) {
    if (t < NC) rowS(z, t); WSYNC;
    for (int k = 0; k <= PASSES; k++) {
      int ot = k == 0 ? O_S : O_X, ol = k == 0 ? O_L0 : O_L;
      if (k > 0 && t < NC) { float ww = sqrtf(1.0f/(ab(z[O_G+t])/TT+0.01f)); UNROLL for (int r = 0; r < NC; r++) z[O_X+NC*r+t] = z[O_S+NC*r+t]*ww; }
      WSYNC;
      for (int e = t; e < 2*NP; e += 32) PEN[w*2*NP+e] = pen(z, PI_[e>>1], PJ_[e>>1], e&1, k, TT);
      WSYNC;
      for (int e = t; e < NT; e += 32) {
        int r = TR_[e], s = TS_[e]; const float *a = z+ot+NC*r, *b = z+ot+NC*s; float v = a[0]*b[0]; v = fmaf(a[0], b[0], 0.0f); UNROLL for (int c = 2; c < NC; c++) v = fmaf(a[c], b[c], v);
        int i = r>>1, j = s>>1, g = r&1; const float* pp = PEN+w*2*NP+g;
        if (r == s) { for (int l = 0; l < i; l++) v += pp[2*(i*(i-1)/2+l)]; for (int l = i+1; l < N; l++) v += pp[2*(l*(l-1)/2+i)]; v += z[O_EPS+r]*z[O_EPS+r]+RIDGE*v+1e-30f; } else if (g == (s&1)) v -= pp[2*(i*(i-1)/2+j)];
        z[ol+e] = v;
      }
      WSYNC;
      // Cholesky; lane t owns row t, lane NC the right-hand side, which gives the forward substitution on the way
      float own[NC], dg = 1.0f, x = 0.0f; const float* Lz = z+ol; int rt = t*(t+1)/2;
      UNROLL for (int j = 0; j < NC; j++) {
        const float* pj = Lz+j*(j+1)/2; float v = 0.0f; if (t >= j && t <= NC) { v = t < NC ? z[ol+rt+j] : z[O_BB+j]; UNROLL for (int l = 0; l < j; l++) v = fmaf(-own[l], pj[l], v); }
        if (t == j) { dg = v > 0.0f ? sqrtf(v) : -1.0f; }
        float piv = __shfl_sync(ALL, dg, j); if (t > j && t <= NC) { v = v/piv; own[j] = v; if (t < NC) z[ol+rt+j] = v; else z[O_LAM+j] = v; } else if (t == j) z[ol+rt+j] = dg;
        WSYNC;
      }
      if (__any_sync(ALL, t < NC && dg < 0.0f)) break; if (k == 0) good = true;
      if (t < NC) x = z[O_LAM+t]; float lam[NC];
      UNROLL for (int l = NC-1; l >= 0; l--) { if (t == l) x = x/dg; float xl = __shfl_sync(ALL, x, l); lam[l] = xl; if (t < l) x = fmaf(-Lz[l*(l+1)/2+t], xl, x); }
      WSYNC; if (t < NC) z[O_LAM+t] = x;
      float g = 0.0f; { const float* a = t < NC ? z+O_S+t : z+O_BB; int st = t < NC ? NC : 1; if (t <= NC) { UNROLL for (int r = 0; r < NC; r++) g = fmaf(lam[r], a[st*r], g); } } if (t < NC) z[O_G+t] = g;
      WSYNC; float val = ab(__shfl_sync(ALL, g, NC)), s = 0.0f; s = lamN(z, lam); UNROLL for (int v = 0; v < NC; v++) s += ab(z[O_G+v]);
      TT = s; F = val > s*(1.0f+E) ? 0 : (!(val >= 0.3f*s) || !(s > 0.0f)) ? 1 : 2; if (F != 2) break;
    }
    if (F != 0 && good) {
      bool gone = false; if (t < NC && t != 1) gone = shrinkR(z, t) == 0; gone = __any_sync(ALL, gone); WSYNC; if (gone) F = 0; else if (t < NC) z[O_W+t] = score(z, t); WSYNC;
    }
  }
  int kind = 0, k = 0, v = 0;
  if (t == 0) {
    int y[2*N+1]; if (F != 0) kind = verdict(z, y, 1, q[2*NC*qcap+id]); atomicAdd(&cn[cell], (u64)1); atomicAdd(&ch[cell], (u64)mix(z, kind)); if (kind == 1) v = y[2*N];
    if (kind == 2) { atomicAdd(&ck[cell], (u64)1); k = (int)atomicAdd(&cnt[2], 1u); } else if (kind != 0) k = (int)atomicAdd(&cnt[1], kind == 1 ? 2u : 1u);
  }
  kind = __shfl_sync(ALL, kind, 0); if (kind == 0) return; k = __shfl_sync(ALL, k, 0); v = __shfl_sync(ALL, v, 0); if (t == 0 && (kind != 2 || k < hcap)) { if (kind == 2) hc[k] = cell; else { oc[k] = cell; if (kind == 1) oc[k+1] = cell; } }
  if (kind == 2) { if (k < hcap) for (int c = t; c < 2*NC; c += 32) hs[c*(long long)hcap+k] = z[c]; return; }
  int m = kind == 1 ? 2 : 1; float mid = (z[O_LO+v]+z[O_HI+v])*0.5f;
  for (int e = 0; e < m; e++) for (int c = t; c < 2*NC; c += 32) os[c*ocap+k+e] = m == 2 && ((e == 0 && c == O_LO+v) || (e == 1 && c == O_HI+v)) ? mid : z[c];
}
// append the children to the stack
extern "C" __global__ void kC(const float* os, const int* oc, long long ocap, float* S, int* C, long long cap, long long base, int n) { int id = blockIdx.x*blockDim.x+threadIdx.x; if (id >= n) return; for (int c = 0; c < 2*NC; c++) S[c*cap+base+id] = os[c*ocap+id]; C[base+id] = oc[id]; }
