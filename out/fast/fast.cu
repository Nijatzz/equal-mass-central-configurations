// The search of Cci.java (class Tree2) on the graphics card: same boxes, same bits.  Names as there; layout and reasons: NOTES.md.  fast.py puts the settings in front and compiles.
//DEFS
//ARITH
#define N2 (2*NB)
#define NX (NB+NP)                                           // multipliers of a box: lambda (NB), beta (NP)
#define NC (4*NB)
#define NP (NB*(NB-1)/2)
#define UNROLL _Pragma("unroll")
#define CUR (1<<30)
#define AT_(i) ((i)&LIM[1]-1)                                  // place in the ring; its size LIM[1] is a power of 2
#define PAIRS                                                // UNROLL: all 45 pairs of the first stage in a row (276 KB of code, more than the instruction cache holds)
#define PAD 0x1p-18f
#define PAD1 0x1p-20f
#define E_ 0x1p-17f
#define BIG 1e30f
#define ALL 0xffffffffu
struct Meta { float psiG, slope, size2; int it, bt, piece, same, cur; };   // cur: which of the two sets of multipliers is the present one, the other one is the best before it
struct Cnt { int sp, nfree, nact, nnext, nload, base, nfeed, fed, nsplit, nhand, err, wave; int ne[4], bot, unused[3]; int q[16]; int top; };      // the stack is a ring: boxes sp-1 (newest) down to bot, new pieces go in at the bottom, so that older ones are finished first      // q: next free number of every list
struct Glob { float4 *box, *nar; float2* X; float4* r0; uint4* o1; float4* o2; Meta* meta; unsigned char* kind; int *fre, *el, *stat, *split, *pick; float4* sBox; float2* sLam; int2* sMeta;
  float4* pBox; int *pFirst, *pSame; unsigned *pN, *pA, *pB, *pH; int* pOpen; float4* hBox; int* hPiece; unsigned long long* tot; unsigned* pChk; };
__constant__ Glob g; __constant__ int LIM[8];                 // 0 slots, 1 stack, 2 hand-over buffer, 3 pieces, 4 stack below which new pieces are fed, 5 pieces fed at once
FN float mx(float a, float b) { return fmaxf(a, b); }
FN float mn(float a, float b) { return fminf(a, b); }
FN float sq0(float x) { float s = sqr(mx(x, 1e-35f)); return x > 0.0f ? s : 0.0f; }
FN float ex(float t) { t = mn(t, 64.0f); float z = t*0.125f, q = fmaf(fmaf(fmaf(z, 1.0f/6, 0.5f), z, 1.0f), z, 1.0f); q = q*q; q = q*q; return inv(q*q); }
FN float lg(float x) { int b = asi(x), k = (b-0x3f400000)>>23; float m = asf(b-(k<<23)), s = quo(m-1, m+1), z = s*s; return fmaf(fmaf(fmaf(fmaf(1.0f/7, z, 0.2f), z, 1.0f/3), z, 1.0f)*s, 2.8853900f, (float)k); }
FN float two(float y) { y = mx(-120.0f, mn(120.0f, y)); float k = rintf(y), f = y-k, q = fmaf(fmaf(fmaf(fmaf(fmaf(1.3333558e-3f, f, 9.6181291e-3f), f, 5.5504109e-2f), f, 0.24022651f), f, 0.69314718f), f, 1.0f); return asf(asi(q)+((int)k<<23)); }
/** two numbers with 16 bits each (8 of the mantissa): good enough for the search direction, never used in the test itself */
FN unsigned pack(float x, float y) { return ((unsigned)asi(x)+0x8000u&0xffff0000u)|((unsigned)asi(y)+0x8000u>>16); }
FN float2 unp(unsigned u) { return make_float2(asf(u&0xffff0000u), asf(u<<16)); }
FN int tri(int i) { return i*(i-1)/2; }
FN int pr(int a, int b) { return a > b ? tri(a)+b : tri(b)+a; }
FN bool strip(int same, int i, int j) { int m = ((1<<(i-j))-1)<<(j+1); return j >= 1 && (same&m) == m; }      // J[p] >= group(I[p])
#define EACH(id, all) for (int id = 32*(blockIdx.x*(blockDim.x>>5)+(threadIdx.x>>5))+(threadIdx.x&31); (id&~31) < (all); id += 32*gridDim.x*(blockDim.x>>5))      // every thread its share, fixed in advance; a warp gets 32 neighbours
FN int take(int* next, int k) { int b = 0; if ((threadIdx.x&31) == 0) b = atomicAdd(next, k); return __shfl_sync(ALL, b, 0); }
FN void append(int* list, int* cnt, bool on, int v) { unsigned m = __ballot_sync(ALL, on); if (!m) return; int l = threadIdx.x&31, f = __ffs(m)-1, b = 0; if (l == f) b = atomicAdd(cnt, __popc(m)); b = __shfl_sync(ALL, b, f); if (on) list[b+__popc(m&((1u<<l)-1))] = v; }

// ---------------------------------------------------------------- first stage: contract()
FN float fpos(float x0, float x1, float s0, float a0, float t0) { float a = mx(mx(0.0f, x0), a0), t = mn(x1, mx(a, t0)), q = mx(MM, fmaf(t, t, s0)); return quo(t, q*sqr(q)); }
FN float fneg(float x0, float x1, float s1) { float q0 = fmaf(x0, x0, s1), q1 = fmaf(x1, x1, s1); return mx(quo(x0, q0*sqr(q0)), quo(x1, q1*sqr(q1))); }
/** hi = fhi(x0, x1), lo = -fhi(-x1, -x0) */
FN void force(float x0, float x1, float s0, float s1, float& lo, float& hi) {
  bool up = x1 >= 0.0f, both = up && x0 <= 0.0f; float u0 = up ? x0 : -x1, u1 = up ? x1 : -x0, a0 = sq0(mx(0.0f, MM-s0)), t0 = sq0(s0*0.5f);
  float a = fpos(u0, u1, s0, a0, t0), b = both ? fpos(-x1, -x0, s0, a0, t0) : fneg(-u1, -u0, s1); hi = up ? a : b; lo = up ? -b : -a;
}
FN bool contract(float* lo, float* hi, int same, int first) {
  float R = hi[0], R2 = R*R, l0 = lo[0], FL[N2], FH[N2], FM[N2]; bool bad = false;
  UNROLL for (int i = 1; i < NB; i++) {
    float xl = lo[2*i], xh = hi[2*i], yl = lo[2*i+1], yh = hi[2*i+1], ax = mx(mx(0.0f, xl), -xh), ay = mx(mx(0.0f, yl), -yh), ax2 = ax*ax, ay2 = ay*ay, qx = R2-ay2+0x1p-17f, qy = R2-ax2+0x1p-17f;
    bad |= qx < 0.0f; bad |= qy < 0.0f; float lx = sq0(mx(0.0f, qx))+PAD, ly = sq0(mx(0.0f, qy))+PAD;
    lo[2*i] = mx(xl, -lx); hi[2*i] = mn(xh, lx); lo[2*i+1] = mx(yl, -ly); hi[2*i+1] = mn(yh, ly); l0 = mx(l0, sq0(ax2+ay2)-PAD);
  }
  lo[0] = l0;
  UNROLL for (int i = 2; i < NB; i++) if (same>>i&1) lo[2*i+1] = mx(lo[2*i+1], lo[2*i-1]);
  UNROLL for (int i = NB-1; i > 1; i--) if (same>>i&1) hi[2*i-1] = mn(hi[2*i-1], hi[2*i+1]);
  float ha = hi[N2-1]; UNROLL for (int i = 1; i < NB-1; i++) if (i == first) ha = hi[2*i+1];
  lo[N2-1] = mx(mx(lo[N2-1], 0.0f), -ha); UNROLL for (int i = 1; i < NB; i++) if (i == first) lo[2*i+1] = mx(lo[2*i+1], -hi[N2-1]);
  UNROLL for (int q = 0; q < 2; q++) {
    float sl = 0.0f, sh = 0.0f; UNROLL for (int i = 0; i < NB; i++) { sl += lo[2*i+q]; sh += hi[2*i+q]; }
    UNROLL for (int i = q; i < NB; i++) { float a = lo[2*i+q], b = hi[2*i+q]; lo[2*i+q] = mx(a, b-sh-0x1p-15f); hi[2*i+q] = mn(b, a-sl+0x1p-15f); }
  }
  UNROLL for (int w = 0; w < N2; w++) FL[w] = FH[w] = FM[w] = 0.0f;
  PAIRS for (int bi = 1; bi < NB; bi++) {
  const int i = 2*bi; float li = lo[i], hi_ = hi[i], mi = lo[i+1], ni = hi[i+1], f0 = FL[i], f1 = FH[i], f2 = FM[i], f3 = FL[i+1], f4 = FH[i+1], f5 = FM[i+1];      // body i stays in registers
  PAIRS for (int bj = 0; bj < bi; bj++) {
    const int j = 2*bj; const float lj = lo[j], hj = hi[j], mj = lo[j+1], nj = hi[j+1]; float x0 = li-hj-PAD1, x1 = hi_-lj+PAD1, y0 = mi-nj-PAD1, y1 = ni-mj+PAD1; if (strip(same, bi, bj)) y0 = mx(y0, 0.0f);
    float gx = MM-mx(y0*y0, y1*y1)-0x1p-19f; bool cut = false;
    if (gx > 0.0f) { cut = true; float gg = sq0(gx)-PAD, a = x0, b = x1; if (b < gg) x1 = mn(b, -gg); if (a > -gg) x0 = mx(a, gg); }
    float gy = MM-mx(x0*x0, x1*x1)-0x1p-19f;
    if (gy > 0.0f) { cut = true; float gg = sq0(gy)-PAD, a = y0, b = y1; if (b < gg) y1 = mn(b, -gg); if (a > -gg) y0 = mx(a, gg); }
    bad |= x0 > x1; bad |= y0 > y1;
    if (cut) {
      float a = li, b = hi_; li = mx(a, lj+x0-PAD1); hi_ = mn(b, hj+x1+PAD1); lo[j] = mx(lj, a-x1-PAD1); hi[j] = mn(hj, b-x0+PAD1);
      a = mi; b = ni; mi = mx(a, mj+y0-PAD1); ni = mn(b, nj+y1+PAD1); lo[j+1] = mx(mj, a-y1-PAD1); hi[j+1] = mn(nj, b-y0+PAD1);
    }
    float sx1 = mx(x0*x0, x1*x1), sy1 = mx(y0*y0, y1*y1), ox = mx(mx(0.0f, x0), -x1), oy = mx(mx(0.0f, y0), -y1), sx0 = ox*ox, sy0 = oy*oy, xl, xh, yl, yh; bad |= sx1+sy1 < MM*(1-0x1p-18f);
    force(x0, x1, sy0, sy1, xl, xh); force(y0, y1, sx0, sx1, yl, yh);
    f0 += xl; f1 += xh; FL[j] -= xh; FH[j] -= xl; f3 += yl; f4 += yh; FL[j+1] -= yh; FH[j+1] -= yl;
    float mgx = mx(fabsf(xh), fabsf(xl)), mgy = mx(fabsf(yh), fabsf(yl)); f2 += mgx; FM[j] += mgx; f5 += mgy; FM[j+1] += mgy;
  }
  lo[i] = li; hi[i] = hi_; lo[i+1] = mi; hi[i+1] = ni; FL[i] = f0; FH[i] = f1; FM[i] = f2; FL[i+1] = f3; FH[i+1] = f4; FM[i+1] = f5;
  }
  UNROLL for (int w = 0; w < N2; w++) { float pad = FM[w]*PAD+PAD, a = mx(lo[w], FL[w]-pad), b = mn(hi[w], FH[w]+pad); lo[w] = a; hi[w] = b; bad |= a > b; }
  return !bad;
}

// ---------------------------------------------------------------- control: one thread
extern "C" __global__ void kFeed(Cnt* c) { c->nfeed = c->sp-c->bot < LIM[4] ? min(LIM[5], LIM[3]-c->fed) : 0; c->base = c->fed; c->fed += c->nfeed; c->q[0] = 0; }
/** first boxes of new pieces: one thread per piece */
extern "C" __global__ void kRoot(Cnt* c) {
  for (;;) {
    int b = take(&c->q[0], 32), id = b+(threadIdx.x&31); if (b >= c->nfeed) return; if (id >= c->nfeed) continue;
    int p = c->base+id, at; float lo[N2], hi[N2]; UNROLL for (int i = 0; i < NB; i++) { float4 v = g.pBox[(long long)p*NB+i]; lo[2*i] = v.x; hi[2*i] = v.y; lo[2*i+1] = v.z; hi[2*i+1] = v.w; }
    bool ok = contract(lo, hi, g.pSame[p], g.pFirst[p]); g.pN[p] = 1; g.pA[p] = ok ? 0 : 1; g.pOpen[p] = ok ? 1 : 0; if (!ok) continue;
    at = atomicSub(&c->bot, 1)-1; if (c->sp-at > LIM[1]) { c->err = 1; continue; } at = AT_(at); g.sMeta[at] = make_int2(p, 0);
    UNROLL for (int i = 0; i < NB; i++) g.sBox[(long long)at*NB+i] = make_float4(lo[2*i], hi[2*i], lo[2*i+1], hi[2*i+1]); for (int i = 0; i < NX; i++) g.sLam[(long long)at*NX+i] = make_float2(0.0f, 0.0f);
  }
}
extern "C" __global__ void kPlan(Cnt* c) { if (c->sp-c->bot > c->top) c->top = c->sp-c->bot; c->nact = c->nnext; c->nnext = 0; c->nload = min(c->nfree, c->sp-c->bot); c->sp -= c->nload; c->nfree -= c->nload; c->base = c->sp; g.tot[0] += c->nact+c->nload; g.tot[1] += c->nsplit; c->nsplit = 0; for (int k = 0; k < 4; k++) c->ne[k] = 0; for (int k = 0; k < 16; k++) c->q[k] = 0; c->wave++; }
// ---------------------------------------------------------------- geometry(): rectangle R of the differences, centre and force there C, kind of the pair
struct Geo { float4 R, C; float rho0, reg; int kind; };
FN Geo geo(float4 u, float4 v, bool same) {
  Geo G; float x0 = u.x-v.y-PAD1, x1 = u.y-v.x+PAD1, y0 = u.z-v.w-PAD1, y1 = u.w-v.z+PAD1; if (same) y0 = mx(y0, 0.0f);
  float px = (u.x+u.y)*0.5f-(v.x+v.y)*0.5f, py = (u.z+u.w)*0.5f-(v.z+v.w)*0.5f, pp = mx(MM, fmaf(px, px, py*py)), ip = inv(pp), i3 = ip*sqr(ip);
  float ox = mx(mx(0.0f, x0), -x1), oy = mx(mx(0.0f, y0), -y1), n2 = fmaf(ox, ox, oy*oy), wx = x1-x0, wy = y1-y0, wx2 = wx*wx, wy2 = wy*wy, w2 = mx(wx2, wy2), lim = n2*n2*n2*KAPPA, w4 = w2*w2;
  G.kind = !(n2 > MM*1.001f) ? 3 : w4 < lim ? 0 : w4 < lim*16.0f ? 1 : 2; G.R = make_float4(x0, x1, y0, y1); G.C = make_float4(px, py, px*i3, py*i3); G.rho0 = ip*0x1p-17f; G.reg = fmaf(wx2+wy2, REG, 1e-10f); return G;
}
struct Brk { float t, r, i; };
FN Brk brk(float t, float YY) { Brk b; b.t = t; b.r = fmaf(t, t, YY); b.i = irt(b.r); return b; }
FN float midp(Brk s, Brk t) { return fmaf(t.t-s.t, fmaf(quo(t.i, s.i+t.i), 0.5f, 0.25f), s.t); }
FN float remn(Brk s, Brk t, float YY, float rem) { float w = t.t-s.t, ww = w*w, cl = mx(mx(0.0f, s.t), -t.t), rn = fmaf(cl, cl, YY), q = inv(rn), z = ww*q; z = z*z*q*0.02606f; return mx(rem, ww > rn ? BIG : z); }
// ---------------------------------------------------------------- new boxes: from the stack into free slots; kinds of the pairs, residual at the centre and magnitudes (r0, ma).  A block of 128 threads takes 8 boxes
#define BN 8
struct New { float4 box[BN][NB]; float2 F[BN*NP]; int slot[BN], same[BN]; };
extern "C" __global__ void kNew(Cnt* c, int* act) {
  __shared__ New S; const int tid = threadIdx.x, t = tid&31;
  for (int first = blockIdx.x*BN; first < c->nload; first += gridDim.x*BN) {
    const int nb = min(BN, c->nload-first); __syncthreads();
    if (tid < nb) { const int s = g.fre[c->nfree+first+tid]; int2 m = g.sMeta[AT_(c->base+first+tid)]; S.same[tid] = g.pSame[m.x]; Meta M = {-BIG, 0.0f, 0.0f, 0, 0, m.x, S.same[tid], 0}; g.meta[s] = M; act[c->nact+first+tid] = s; S.slot[tid] = s; }
    __syncthreads();
    for (int i = tid; i < nb*NB; i += 128) { const int b = i/NB, u = i%NB, s = S.slot[b]; float4 v = g.sBox[(long long)AT_(c->base+first+b)*NB+u]; S.box[b][u] = v; g.box[s*NB+u] = v; g.nar[s*NB+u] = v; }
    for (int i = tid; i < nb*NX; i += 128) { const int b = i/NX, u = i%NX; g.X[(long long)S.slot[b]*NX+u] = g.sLam[(long long)AT_(c->base+first+b)*NX+u]; }
    __syncthreads();
    for (int e = tid; e < nb*NP; e += 128) { const int bx = e/NP, p = e%NP, i = PI_[p], j = PJ_[p]; Geo G = geo(S.box[bx][i], S.box[bx][j], strip(S.same[bx], i, j)); g.kind[S.slot[bx]*NP+p] = (unsigned char)G.kind; S.F[e] = make_float2(G.C.z, G.C.w); }
    __syncthreads();
    for (int i = tid; i < nb*NB; i += 128) {
      const int b = i/NB, u = i%NB; float4 v = S.box[b][u]; float zx = (v.x+v.y)*0.5f, zy = (v.z+v.w)*0.5f, r0 = zx, r1 = zy, m0 = fabsf(zx)+(mx(v.y-zx, zx-v.x)+0x1p-21f), m1 = fabsf(zy)+(u == 0 ? 0.0f : mx(v.w-zy, zy-v.z)+0x1p-21f);
      for (int q = 0; q < NB-1; q++) { const int l = q+(q >= u); float2 f = S.F[b*NP+pr(u, l)]; if (l < u) { r0 -= f.x; r1 -= f.y; } else { r0 += f.x; r1 += f.y; } m0 += fabsf(f.x); m1 += fabsf(f.y); }
      g.r0[S.slot[b]*NB+u] = make_float4(r0, r1, m0, m1);
    }
  }
}
/** lists of the active pairs by kind; active entries carry the number of the present set of multipliers in bit 30.  128 pairs per step of a counter, because all warps wait for the same counters */
extern "C" __global__ void kList(Cnt* c, const int* act) {
  const int all = (c->nact+c->nload)*NP, t = threadIdx.x&31;
  for (;;) {
    int b = take(&c->q[7], 128); if (b >= all) return; int task[4], kind[4]; unsigned m[4][4];
    UNROLL for (int j = 0; j < 4; j++) { const int id = b+32*j+t; const bool on = id < all; const int a = on ? act[id/NP] : 0; task[j] = (a&CUR-1)*NP+id%NP|(a&CUR); kind[j] = on ? g.kind[task[j]&CUR-1] : -1; }
    UNROLL for (int q = 0; q < 4; q++) { int n = 0; UNROLL for (int j = 0; j < 4; j++) { m[q][j] = __ballot_sync(ALL, kind[j] == q); n += __popc(m[q][j]); } if (!n) continue; int at = 0; if (t == 0) at = atomicAdd(&c->ne[q], n); at = __shfl_sync(ALL, at, 0); int* l = g.el+(long long)q*LIM[0]*NP; UNROLL for (int j = 0; j < 4; j++) { if (kind[j] == q) l[at+__popc(m[q][j]&((1u<<t)-1))] = task[j]; at += __popc(m[q][j]); } }
  }
}
/** after kSolve: what happens to every active box (stat: slot, bit 30, code in bits 28-29) */
extern "C" __global__ void kPack(Cnt* c, int* nxt) {
  const int all = c->nact+c->nload;
  EACH(id, all) { const int a = id < all ? g.stat[id] : 3<<28, st = a>>28&3, v = a&~(3<<28); append(nxt, &c->nnext, st == 0, v); append(g.fre, &c->nfree, st == 1, v&CUR-1); append(g.split, &c->nsplit, st == 2, v); }
}
// ---------------------------------------------------------------- evaluate(), part 1: all nodes of one pair; K = 0, 1, 2: 1, 2, 4 pieces per edge, 3: near the circle
struct Edge { float cA, Yc, fA, fY, Y, YY, c0, sA, sY; int ver; };      // f = sA*T + (al_A*U + al_Y*W) + ...
struct Node { float T, U, W, F; };
template<int K> FN void eval(int task) {
  const int kk = K < 3 ? 1<<K : 4, NK = K < 3 ? 4+8*kk : 49; const int cur = task>>30&1; task &= CUR-1; const int s = task/NP, p = task%NP; const float2* L = g.X+((long long)cur*LIM[0]+s)*NX; const int I_ = PI_[p], J_ = PJ_[p]; const Geo G = geo(g.box[s*NB+I_], g.box[s*NB+J_], strip(g.meta[s].same, I_, J_)); const float4 R = G.R, Q = G.C; float rem = 0.0f, near = 0.0f;
  float2 li = L[I_], lj = L[J_], be = L[NB+p]; const float ax = li.x-lj.x, ay = li.y-lj.y, bx = be.x, by = be.y, nx = -bx, ny = -by, rg = G.reg; float top = -BIG, yc[4]; Node N[NK];
#define VAL(q, ver) { float X = ver ? Yc : N[q].T, Y_ = ver ? N[q].T : Yc, U = ver ? N[q].W : N[q].U, V = ver ? N[q].U : N[q].W; N[q].F = fmaf(ax, U, fmaf(ay, V, fmaf(nx, X, ny*Y_))); top = mx(top, N[q].F); }
#define END(q, b) { float z = b.i*b.i*b.i; N[q].T = b.t-cA; N[q].U = b.t*z-fA; N[q].W = Y*z-fY; VAL(q, ver) }
#define INNER(q, s_, t_) { float w_ = t_.t-s_.t, ww = w_*w_, cl = mx(mx(0.0f, s_.t), -t_.t), rn = fmaf(cl, cl, YY); bool no = ww > rn; float w3 = w_*(1.0f/3), i1 = inv(no ? s_.r : fmaf(w3*s_.t, 2.0f, s_.r)), i2 = inv(no ? t_.r : fmaf(w3*t_.t, -2.0f, t_.r)), a_ = w3*s_.i*s_.i, b_ = w3*t_.i*t_.i, g1 = s_.i*i1, g2 = t_.i*i2; \
    N[q].T = fmaf(w3*s_.r, i1, s_.t)-cA; N[q].U = fmaf(a_, YY, s_.t)*g1-fA; N[q].W = (1.0f-a_*s_.t)*Y*g1-fY; VAL(q, ver) N[q+1].T = t_.t-w3*t_.r*i2-cA; N[q+1].U = (t_.t-b_*YY)*g2-fA; N[q+1].W = fmaf(b_, t_.t, 1.0f)*Y*g2-fY; VAL(q+1, ver) }
  UNROLL for (int e = 0; e < 4; e++) {
    const int ver = e>>1; float cA = ver ? Q.y : Q.x, fA = ver ? Q.w : Q.z, fY = ver ? Q.z : Q.w;
    if (K < 3) {
      float A = ver ? R.z : R.x, B = ver ? R.w : R.y, Y = e == 0 ? R.z : e == 1 ? R.w : e == 2 ? R.x : R.y, YY = Y*Y, Yc = Y-(ver ? Q.x : Q.y); yc[e] = Yc; Brk b[5]; b[0] = brk(A, YY); b[kk] = brk(B, YY); if (kk > 1) b[kk/2] = brk(midp(b[0], b[kk]), YY); if (kk > 2) { b[1] = brk(midp(b[0], b[2]), YY); b[3] = brk(midp(b[2], b[4]), YY); }
      UNROLL for (int i = 0; i < kk; i++) { rem = remn(b[i], b[i+1], YY, rem); near = mx(near, mx(b[i].i, b[i+1].i)); }
      if (e < 2) { END(2*e, b[0]) END(2*e+1, b[kk]) } UNROLL for (int i = 0; i < kk; i++) INNER(4+2*kk*e+2*i, b[i], b[i+1])
    } else {
      float A = ver ? R.z : R.x, B = ver ? R.w : R.y, Y = e == 0 ? R.z : e == 1 ? R.w : e == 2 ? R.x : R.y;
      float d = MM-Y*Y-0x1p-21f, q = sq0(mx(0.0f, d)), qn = -q, far_x = fabsf(R.y) > fabsf(R.x) ? R.y : R.x, far_y = fabsf(R.w) > fabsf(R.z) ? R.w : R.z, farA = ver ? far_y : far_x; bool has = d > 0.0f;
      float a1 = has && A > qn ? mx(A, q) : A, b_1 = has && B < q ? mn(B, qn) : B; bool vd = a1 > b_1, cross = has && a1 <= qn && b_1 >= q; if (vd) { a1 = farA; b_1 = farA; Y = ver ? far_x : far_y; }
      float YY = Y*Y, Yc = Y-(ver ? Q.x : Q.y); yc[e] = Yc; Brk b0 = brk(a1, YY), b5 = brk(b_1, YY); float mi = midp(b0, b5); Brk b2 = brk(cross ? qn : mi, YY), b3 = brk(cross ? q : mi, YY), b1 = brk(midp(b0, b2), YY), b4 = brk(midp(b3, b5), YY);
      rem = remn(b0, b1, YY, rem); rem = remn(b1, b2, YY, rem); rem = remn(b3, b4, YY, rem); rem = remn(b4, b5, YY, rem);
      END(12*e, b0) END(12*e+1, b5) END(12*e+2, b2) END(12*e+3, b3) INNER(12*e+4, b0, b1) INNER(12*e+6, b1, b2) INNER(12*e+8, b3, b4) INNER(12*e+10, b4, b5)
    }
  }
  const float rh = K < 3 ? near*near*0x1p-16f+rem+G.rho0 : 0x1p-16f/MM+rem+G.rho0;
  float al = __fsqrt_rn(fmaf(ax, ax, ay*ay))*(1+0x1p-20f), ab = fabsf(bx)+fabsf(by); float4 arc = make_float4(0, 0, 0, 0); float af = 0.0f;
  if (K == 3) {                                              // arcs of the circle
    float gx = fmaf(ax, MI3, nx), gy = fmaf(ay, MI3, ny), gl = __fsqrt_rn(fmaf(gx, gx, gy*gy)), f = MRM/(gl+1e-20f), qx = gx*f, qy = gy*f, size = al*MI3+ab, et = 0x1p-8f;
    bool in = qx >= R.x-et && qx <= R.y+et && qy >= R.z-et && qy <= R.w+et; in |= gl <= size*0x1p-11f; af = in ? fmaf(gl, MRM, fmaf(bx, Q.x, by*Q.y)-fmaf(ax, Q.z, ay*Q.w))+size*0x1p-16f : -BIG; top = mx(top, af); arc = make_float4(qx-Q.x, qy-Q.y, qx*MI3-Q.z, qy*MI3-Q.w);
  }
  float w = 0, dx = 0, dy = 0, fx = 0, fy = 0, xx = 0, xy = 0, yy = 0, ux = 0, uy = 0, vx = 0, vy = 0, uu = 0, uv = 0, vv = 0;
#define ADD(F, X, Y, U, V) { float e_ = ex(top-(F)), eX = e_*(X), eY = e_*(Y), eU = e_*(U), eV = e_*(V); w += e_; dx += eX; dy += eY; fx += eU; fy += eV; xx = fmaf(eX, X, xx); xy = fmaf(eX, Y, xy); yy = fmaf(eY, Y, yy); ux = fmaf(eU, X, ux); uy = fmaf(eU, Y, uy); vx = fmaf(eV, X, vx); vy = fmaf(eV, Y, vy); uu = fmaf(eU, U, uu); uv = fmaf(eU, V, uv); vv = fmaf(eV, V, vv); }
  UNROLL for (int q = 0; q < (K < 3 ? NK : 48); q++) { const int e = K < 3 ? (q < 4 ? q>>1 : (q-4)/(2*kk)) : q/12; float X = e < 2 ? N[q].T : yc[e], Y = e < 2 ? yc[e] : N[q].T, U = e < 2 ? N[q].U : N[q].W, V = e < 2 ? N[q].W : N[q].U; ADD(N[q].F, X, Y, U, V) }
  if (K == 3) ADD(af, arc.x, arc.y, arc.z, arc.w)
  float pw = w*(1.0f/NK), iw = inv(w); dx *= iw; dy *= iw; fx *= iw; fy *= iw; xx = xx*iw-dx*dx+rg; yy = yy*iw-dy*dy+rg; xy = xy*iw-dx*dy; ux = ux*iw-fx*dx; uy = uy*iw-fx*dy; vx = vx*iw-fy*dx; vy = vy*iw-fy*dy; uu = uu*iw-fx*fx; uv = uv*iw-fx*fy; vv = vv*iw-fy*fy;
  float det = 1.0f/mx(rg*rg, xx*yy-xy*xy), a = yy*det, b = -(xy*det), d = xx*det, b00 = ux*a+uy*b, b01 = ux*b+uy*d, b10 = vx*a+vy*b, b11 = vx*b+vy*d;
  float e00 = mx(0.0f, uu-b00*ux-b01*uy), e01 = uv-b00*vx-b01*vy, e11 = mx(0.0f, vv-b10*vx-b11*vy), ra = rh*al;
  uint4 *o1 = g.o1+(long long)task*2; float4* o2 = g.o2+(long long)task*2;
  o1[0] = make_uint4(pack(b00, b01), pack(b10, b11), pack(a, b), pack(b, d)); o1[1] = make_uint4(pack(dx, dy), pack(fx, fy), pack(e00, e01), pack(e01, e11));      // B, D | differences of the means, E
  o2[0] = make_float4(top+ra, fmaf(mn(rh, 0.02f), al, top), fabsf(top)+ra+ab*4.0f, lg(pw)); *(uint2*)(o2+1) = make_uint2(pack(al*al, mx(0.0f, ax*ax*e00+ax*ay*e01*2.0f+ay*ay*e11)), pack(xx/(xx+yy), 0.0f));      // terms of the long sums | shares
}
#define EVAL(K) extern "C" __global__ void kEval_##K(Cnt* c) { const int all = c->ne[K]; EACH(id, all) if (id < all) eval<K>(g.el[(long long)K*LIM[0]*NP+id]); }
EVAL(0) EVAL(1) EVAL(2) EVAL(3)
// ---------------------------------------------------------------- evaluate(), part 2, tighten(), the decisions of run(), factor(), update().  One warp = 4 boxes, 8 threads each; row NC-8s-r of the matrix is slot s of thread r
struct Box {
  uint4 b[NP]; uint2 v[NP]; __align__(16) float h[N2]; float db[N2], r[N2], res[8], x[NC];      // pairs: B and D | dx dy fx fy
  union { struct { uint2 e[NP]; unsigned a2[NP]; union { __align__(16) float4 sum[NP]; struct { float4 cc[N2]; float rh[NC], DM[NB][4], DJ[NB][4], DE[NB][4], g[N2], ga[N2], lgv[N2]; }; }; } s; struct { float4 P[NC+4+8], D[5], X[8], F[NC/4][2]; } f; struct { float4 ch[NP]; float2 cl[NB]; } u; };
};
#define SYNC __syncwarp()
#define SLOTS (NC/8+1)
#define AT(i, q, k) ((k) >= N2 && (q) < N2 ? (i) : -(i))
#define KP ((NP+7)/8)
#define KX ((NX+7)/8)
#define KB ((NB+7)/8)
extern "C" __global__ void kSolve(Cnt* c, const int* act) {
  __shared__ Box sh[4]; const int t = threadIdx.x&31, bx = t>>3, r = t&7, all = c->nact+c->nload; Box& B = sh[bx];
  for (int base = 4*blockIdx.x; base < all; base += 4*gridDim.x) {
    const bool on = base+bx < all; const int ac = act[on ? base+bx : base], s = ac&CUR-1; const long long at = (long long)s*NX, Q1 = (long long)LIM[0]*NX; const float2 *Xc = g.X+at+(ac>>30&1)*Q1, *Xo = g.X+at+(1-(ac>>30&1))*Q1; Meta M = g.meta[s];
    float2 lam[KB], bb[KB][NB-1]; float4 q0[KB], bo[KB], na[KB];      // everything from the memory of the card at once
    { uint4 a[KP], e[KP]; float4 f[KP]; unsigned a2[KP]; UNROLL for (int k = 0; k < KP; k++) { const long long p = ((long long)s*NP+min(r+8*k, NP-1))*2; a[k] = g.o1[p]; e[k] = g.o1[p+1]; f[k] = g.o2[p]; a2[k] = *(const unsigned*)(g.o2+p+1); }
      UNROLL for (int k = 0; k < KB; k++) { const int u = min(r+8*k, NB-1); lam[k] = Xc[u]; q0[k] = g.r0[s*NB+u]; bo[k] = g.box[s*NB+u]; na[k] = g.nar[s*NB+u]; UNROLL for (int q = 0; q < NB-1; q++) bb[k][q] = Xc[NB+pr(u, q+(q >= u))]; }
      UNROLL for (int k = 0; k < KP; k++) { const int p = min(r+8*k, NP-1); B.b[p] = a[k]; B.v[p] = make_uint2(e[k].x, e[k].y); B.s.sum[p] = f[k]; B.s.e[p] = make_uint2(e[k].z, e[k].w); B.s.a2[p] = a2[k]; } }
    SYNC;
    // long sums, one per thread: 0 sum, 1 sum2, 2 mag, 3 logarithms, 4 |alpha|^2, 5 val; first the part over the pairs
    float x = 0.0f; if (r < 5) for (int p0 = 0; p0 < NP; p0 += 9) { float v[9]; UNROLL for (int e = 0; e < 9; e++) { const int p = min(p0+e, NP-1); v[e] = r < 4 ? ((const float*)B.s.sum)[4*p+r] : asf(B.s.a2[p]&0xffff0000); } UNROLL for (int e = 0; e < 9; e++) if (p0+e < NP) x += v[e]; }
    SYNC;
    // sums over the pairs of a body, then everything that belongs to its two coordinates
    float2 L_ = lam[0], be_[NB-1]; float4 Q_ = q0[0], b_ = bo[0]; UNROLL for (int q = 0; q < NB-1; q++) be_[q] = bb[0][q];
    _Pragma("unroll 1") for (int k = 0; k < KB; k++) { const int u = r+8*k; if (u >= NB) break;
      const float2 L = L_; const float4 Q0 = Q_, b0 = b_; float gx = L.x, gy = L.y, rx = Q0.x, ry = Q0.y, Ax = Q0.x, Ay = Q0.y, sx = 0, sy = 0, m0 = 0, m1 = 0, m2 = 0, e0 = 0, e1 = 0, e2 = 0, j0 = 0, j1 = 0, j2 = 0, j3 = 0, gax = fabsf(L.x), gay = fabsf(L.y);
      uint4 bd[NB-1]; uint2 ep[NB-1], vv[NB-1]; UNROLL for (int q = 0; q < NB-1; q++) { const int p = pr(u, q+(q >= u)); bd[q] = B.b[p]; ep[q] = B.s.e[p]; vv[q] = B.v[p]; }
      UNROLL for (int q = 0; q < NB-1; q++) {
        const float2 b0_ = unp(bd[q].x), b1_ = unp(bd[q].y), d0_ = unp(bd[q].z), d1_ = unp(bd[q].w), e0_ = unp(ep[q].x), e1_ = unp(ep[q].y), v0_ = unp(vv[q].x), v1_ = unp(vv[q].y), be = be_[q]; const float4 v = make_float4(v0_.x, v0_.y, v1_.x, v1_.y); const float sg = q < u ? -1.0f : 1.0f;
        float a0 = v.z-b0_.x*v.x-b0_.y*v.y, a1 = v.w-b1_.x*v.x-b1_.y*v.y, s0 = d0_.x*v.x+d0_.y*v.y, s1 = d0_.y*v.x+d1_.y*v.y;
        gx += sg*be.x; gy += sg*be.y; rx += sg*v.z; ry += sg*v.w; Ax += sg*a0; Ay += sg*a1; sx -= sg*s0; sy -= sg*s1; gax += fabsf(be.x); gay += fabsf(be.y);
        m0 += d0_.x; m1 += d0_.y; m2 += d1_.y; e0 += e0_.x; e1 += e0_.y; e2 += e1_.y; j0 -= b0_.x; j1 -= b0_.y; j2 -= b1_.x; j3 -= b1_.y;
      }
      float hx = 0.0f; UNROLL for (int y = 0; y < 2; y++) {
        const int w = 2*u+y; float lo = y ? b0.z : b0.x, hi = y ? b0.w : b0.y, z = (lo+hi)*0.5f, hw = w == 1 ? 0.0f : mx(hi-z, z-lo)+0x1p-21f, gw = y ? gy : gx, lw = y ? L.y : L.x, a = hw*gw, aa = fabsf(a), e = ex(aa*2.0f), i1 = inv(e+1.0f), th = (1.0f-e)*i1, db = a < 0.0f ? th : -th, ch = inv(mx(CAP, e*4.0f*i1*i1));
        B.h[w] = hw; B.s.g[w] = gw; B.s.ga[w] = y ? gay : gax; B.db[w] = db*hw; B.r[w] = (y ? ry : rx)+db*hw; B.s.rh[w] = hw*(y ? sy : sx)+db*ch; B.s.rh[N2+w] = y ? Ay : Ax; B.s.cc[w] = make_float4(lw, y ? Q0.y : Q0.x, y ? Q0.w : Q0.z, aa); B.s.lgv[w] = lg((e+1.0f)*0.5f);
        if (y == 0) { hx = hw; B.s.DM[u][0] = m0*hw*hw+ch; B.s.DM[u][1] = 0.0f; B.s.DJ[u][0] = (j0+1.0f)*hw; B.s.DE[u][0] = e0*1.000001f+1e-10f; B.s.DE[u][1] = 0.0f; }
        else { B.s.DM[u][2] = m1*hx*hw; B.s.DM[u][3] = m2*hw*hw+ch; B.s.DJ[u][1] = j1*hw; B.s.DJ[u][2] = j2*hx; B.s.DJ[u][3] = (j3+1.0f)*hw; B.s.DE[u][2] = e1; B.s.DE[u][3] = e2*1.000001f+1e-10f; }
      }
      L_ = lam[KB-1]; Q_ = q0[KB-1]; b_ = bo[KB-1]; UNROLL for (int q = 0; q < NB-1; q++) be_[q] = bb[KB-1][q];      // at most two rounds: n <= 16
    }
    SYNC;
    for (int w0 = 0; w0 < N2; w0 += 5) { float4 a[5]; float l[5]; UNROLL for (int e = 0; e < 5; e++) { const int w = min(w0+e, N2-1); a[e] = B.s.cc[w]; l[e] = B.s.lgv[w]; } UNROLL for (int e = 0; e < 5; e++) if (w0+e < N2) { float4 v = a[e]; float P = r == 2 ? fabsf(v.x) : v.x, Q = r == 2 ? v.z : v.y, A = r == 2 ? v.w : -v.w; if (r == 2 || r == 5) x = fmaf(P, Q, x)+A; else if (r == 3) x += l[e]; } }
    B.res[r] = x; SYNC;
    const float val = B.res[5], S = val-B.res[0]-B.res[2]*E_-1e-6f, raw = val-B.res[1]; int st = 0; bool good = false, nw = false; float drop = 0.0f;      // st: 0 goes on, 1 discarded, 2 halve
    if (S > 0.0f) st = 1;
    else { float psi = fmaf(-0.69314718f, B.res[3], raw), d = psi-M.psiG; good = d >= 0.0f; nw = good; drop = d; if (good) { M.psiG = psi; M.bt = 0; } else M.bt++; if ((good && M.it > 0 && d < STOP) || M.bt > 4 || M.it >= MAXIT) st = 2; }
    M.size2 = B.res[4]; bool none = false;
    if (on && st != 1) UNROLL for (int k = 0; k < KB; k++) { const int u = r+8*k; if (u >= NB) continue;      // tighten
      const float4 a = bo[k]; float4 b = na[k]; const float gx = B.s.g[2*u], gy = B.s.g[2*u+1], lx = quo(-S, mx(1e-20f, fabsf(gx)-B.s.ga[2*u]*0x1p-19f))*(1+0x1p-20f)+PAD1, ly = quo(-S, mx(1e-20f, fabsf(gy)-B.s.ga[2*u+1]*0x1p-19f))*(1+0x1p-20f)+PAD1;
      if (gx > 0.0f) b.y = mn(b.y, a.x+lx); if (gx < 0.0f) b.x = mx(b.x, a.y-lx); if (gy > 0.0f) b.w = mn(b.w, a.z+ly); if (gy < 0.0f) b.z = mx(b.z, a.w-ly); g.nar[s*NB+u] = b; none |= b.x > b.y || b.z > b.w; }
    none = (__ballot_sync(ALL, none)>>(8*bx)&255) != 0; bool keep = st == 2 ? good : false;
    if (__any_sync(ALL, on && st == 0)) {
      // ---- the matrix [[M, J^T], [J, -L]] row by row; last row = right-hand side
      float A[SLOTS][NC], z[NC];
      UNROLL for (int sl = 0; sl < SLOTS; sl++) {
        const int i = NC-8*sl-r, cols = min(NC, NC-8*sl+1); const bool rhs = i == NC, no = rhs || i < 0, low = i >= N2 && !rhs; const int w = low ? i-N2 : i, u = no ? 0 : w>>1, q = no ? 0 : w&1; const float f1 = low || no ? 1.0f : -B.h[w];
        const unsigned* mm = (const unsigned*)B.b+(low ? 0 : 2)+q; const float2 *dd = (const float2*)(low ? B.s.DJ[u] : B.s.DM[u])+q, *de = (const float2*)B.s.DE[u]+q; const float2 d0 = *dd, d1 = *de;
        UNROLL for (int v = 0; 2*v < cols; v++) {
          float2 m; const int v1 = v < NB ? v : v-NB, p = pr(u, v1 == u ? (u ? 0 : 1) : v1);
          if (v < NB) { const float2 hh = *(const float2*)&B.h[2*v]; m = unp(mm[4*p]); m.x = v == u ? d0.x : m.x*f1*hh.x; m.y = v == u ? d0.y : m.y*f1*hh.y; }
          else { m = unp(((const unsigned*)B.s.e)[2*p+q]); m.x = v1 == u ? d1.x : -m.x; m.y = v1 == u ? d1.y : -m.y; }
          if (sl == 0) { const float2 rr = *(const float2*)&B.s.rh[2*v]; if (rhs) m = rr; }
          A[sl][2*v] = m.x; if (2*v+1 < cols) A[sl][2*v+1] = m.y;
        }
      }
      SYNC;
      // ---- factor: 4 columns at a time
      UNROLL for (int q = 0; q < NC; q += 4) {
        UNROLL for (int sl = (NC-q-3)/8; sl <= (NC-q)/8; sl++) { const int i = NC-8*sl-r-q; B.f.D[(unsigned)i < 4u ? i : 4] = make_float4(A[sl][q], q+1 < NC-8*sl+1 ? A[sl][q+1] : 0.0f, q+2 < NC-8*sl+1 ? A[sl][q+2] : 0.0f, q+3 < NC-8*sl+1 ? A[sl][q+3] : 0.0f); }
        SYNC; const float4 a0 = B.f.D[0], a1 = B.f.D[1], a2 = B.f.D[2], a3 = B.f.D[3];      // u = entries before the division by the pivot, w = after it; all rows keep w and publish u
        const float d0 = inv(a0.x), w10 = a1.x*d0, w20 = a2.x*d0, w30 = a3.x*d0, u10 = AT(a1.x, q, q+1), u20 = AT(a2.x, q, q+2), u30 = AT(a3.x, q, q+3);
        const float p2 = fmaf(u10, w20, a2.y), p3 = fmaf(u10, w30, a3.y), d1 = inv(fmaf(u10, w10, a1.y)), w21 = p2*d1, w31 = p3*d1, u21 = AT(p2, q+1, q+2), u31 = AT(p3, q+1, q+3);
        const float t3 = fmaf(u21, w31, fmaf(u20, w30, a3.z)), d2 = inv(fmaf(u21, w21, fmaf(u20, w20, a2.z))), w32 = t3*d2, u32 = AT(t3, q+2, q+3), d3 = inv(fmaf(u32, w32, fmaf(u31, w31, fmaf(u30, w30, a3.w))));
        B.f.F[q/4][0] = make_float4(w10, w20, w30, w21); B.f.F[q/4][1] = make_float4(w31, w32, 0, 0);
        UNROLL for (int sl = 0; sl <= (NC-q)/8; sl++) { const int cols = min(NC, NC-8*sl+1); float x0 = A[sl][q], w0 = x0*d0, x1 = 0, x2 = 0, x3 = 0, w1 = 0, w2 = 0; A[sl][q] = w0; if (q+1 < cols) { x1 = fmaf(u10, w0, A[sl][q+1]); w1 = x1*d1; A[sl][q+1] = w1; } if (q+2 < cols) { x2 = fmaf(u21, w1, fmaf(u20, w0, A[sl][q+2])); w2 = x2*d2; A[sl][q+2] = w2; } if (q+3 < cols) { x3 = fmaf(u32, w2, fmaf(u31, w1, fmaf(u30, w0, A[sl][q+3]))); A[sl][q+3] = x3*d3; } B.f.P[max(NC-8*sl-r, -8)+8] = make_float4(x0, x1, x2, x3); }
        SYNC;
        UNROLL for (int k0 = q+4; k0 < NC; k0 += 4) { float4 f[4]; UNROLL for (int e = 0; e < 4; e++) f[e] = B.f.P[k0+e+8];
          UNROLL for (int e = 0; e < 4; e++) { const int k = k0+e; const float f0 = AT(f[e].x, q, k), f1 = AT(f[e].y, q+1, k), f2 = AT(f[e].z, q+2, k), f3 = AT(f[e].w, q+3, k); UNROLL for (int sl = 0; sl <= (NC-k)/8; sl++) A[sl][k] = fmaf(f3, A[sl][q+3], fmaf(f2, A[sl][q+2], fmaf(f1, A[sl][q+1], fmaf(f0, A[sl][q], A[sl][k])))); } }
        SYNC;
      }
      // ---- back substitution
      UNROLL for (int w = 0; w < NC; w++) z[w] = r == 0 ? A[0][w] : 0.0f;
      UNROLL for (int q = NC-4; q >= 0; q -= 4) {
        B.f.X[r] = make_float4(z[q], z[q+1], z[q+2], z[q+3]); SYNC; float4 v[8], a = make_float4(0, 0, 0, 0); UNROLL for (int j = 0; j < 8; j++) v[j] = B.f.X[j]; const float4 l = B.f.F[q/4][0], m = B.f.F[q/4][1]; SYNC;
        UNROLL for (int j = 0; j < 8; j++) { a.x += v[j].x; a.y += v[j].y; a.z += v[j].z; a.w += v[j].w; }
        const float x3 = a.w, x2 = fmaf(-x3, m.y, a.z), x1 = fmaf(-x2, l.w, fmaf(-x3, m.x, a.y)), x0 = fmaf(-x1, l.x, fmaf(-x2, l.y, fmaf(-x3, l.z, a.x))); if (r < 4) B.x[q+r] = r == 0 ? x0 : r == 1 ? x1 : r == 2 ? x2 : x3;
        UNROLL for (int sl = (NC-q-3)/8; sl <= (NC-q)/8; sl++) { const int i = NC-8*sl-r-q; if ((unsigned)i < 4u) { const float xi = -(i == 0 ? x0 : i == 1 ? x1 : i == 2 ? x2 : x3); UNROLL for (int w = 0; w < q; w++) z[w] = fmaf(xi, A[sl][w], z[w]); } }
      }
      SYNC;
      // ---- update: direction D (first lambda, then beta), its slope cs, step tt
      float2 D[KX], O[KX], G[KX]; UNROLL for (int k = 0; k < KX; k++) { const int i = min(r+8*k, NX-1); O[k] = Xc[i]; G[k] = Xo[i]; }
      UNROLL for (int k = 0; k < KX; k++) {
        const int n = r+8*k; if (n >= NX) continue; const float2 o = O[k], q = G[k];
        if (n < NB) { D[k] = nw ? *(const float2*)&B.x[N2+2*n] : make_float2(o.x-q.x, o.y-q.y); B.u.cl[n] = D[k]; }
        else {
          const int p = n-NB, i = 2*PI_[p], j = 2*PJ_[p]; const uint4 bd = B.b[p]; const float2 b0_ = unp(bd.x), b1_ = unp(bd.y), d0_ = unp(bd.z), d1_ = unp(bd.w), v0_ = unp(B.v[p].x), v1_ = unp(B.v[p].y); const float4 v = make_float4(v0_.x, v0_.y, v1_.x, v1_.y);
          const float2 xi = *(const float2*)&B.x[i], xj = *(const float2*)&B.x[j], yi = *(const float2*)&B.x[N2+i], yj = *(const float2*)&B.x[N2+j], hi = *(const float2*)&B.h[i], hj = *(const float2*)&B.h[j], di = *(const float2*)&B.db[i], dj = *(const float2*)&B.db[j];
          const float ax = yi.x-yj.x, ay = yi.y-yj.y, ex_ = v.x-(xi.x*hi.x-xj.x*hj.x), ey = v.y-(xi.y*hi.y-xj.y*hj.y), ux = b0_.x*ax+b1_.x*ay+d0_.x*ex_+d0_.y*ey, uy = b0_.y*ax+b1_.y*ay+d0_.y*ex_+d1_.y*ey, gx = v.x-(di.x-dj.x), gy = v.y-(di.y-dj.y);
          D[k] = nw ? make_float2(ux, uy) : make_float2(o.x-q.x, o.y-q.y); B.u.ch[p] = make_float4(D[k].x, gx, D[k].y, gy);
        }
      }
      SYNC;
      float cs = 0.0f; if (r == 0) {
        for (int p0 = 0; p0 < NP; p0 += 5) { float4 v[5]; UNROLL for (int e = 0; e < 5; e++) v[e] = B.u.ch[min(p0+e, NP-1)]; UNROLL for (int e = 0; e < 5; e++) if (p0+e < NP) cs = fmaf(v[e].x, v[e].y, fmaf(v[e].z, v[e].w, cs)); }
        for (int u = 0; u < NB; u++) { float2 v = B.u.cl[u]; cs = fmaf(v.x, B.r[2*u], cs); cs = fmaf(v.y, B.r[2*u+1], cs); } B.res[0] = cs; }
      SYNC; cs = B.res[0];
      float tt, gain = cs*0.5f; if (nw) { float q = DAMP*irt(mx(cs, 1e-20f)); tt = q < 1.0f ? q : 1.0f; M.slope = cs*tt; } else { float q = (drop-cs)/mx(1e-20f, M.slope-cs); q = 0.6f < q ? 0.6f : q; tt = q > 0.02f ? q : 0.02f; M.slope = M.slope*tt; }
      if (on && st == 0) {
        float2* W = (float2*)(nw ? Xo : Xc); UNROLL for (int k = 0; k < KX; k++) { const int i = r+8*k; if (i < NX) { const float2 o = nw ? O[k] : G[k]; W[i] = make_float2(mn(mx(-1e6f, fmaf(D[k].x, tt, o.x)), 1e6f), mn(mx(-1e6f, fmaf(D[k].y, tt, o.y)), 1e6f)); } }
        if (nw) M.cur ^= 1; M.it++; if (nw && M.it > FIRST && !(gain >= STOPG && gain >= -STOPR*S)) { st = 2; keep = false; }
      }
    }
    // ---- where the box goes
    if (st == 2 && none) st = 1;
#ifdef CHK
    if (on && r == 0) atomicAdd(&g.pChk[M.piece], (unsigned)asi(S));      // sum of the bits of all values S and of all boxes put on the stack, for the comparison with Java
#endif
    if (on && r == 0) { g.meta[s] = M; g.stat[base+bx] = s|st<<28|((st == 2 && !keep ? 1-M.cur : M.cur)<<30); if (st == 1) { atomicAdd(&g.pB[M.piece], 1u); atomicSub(&g.pOpen[M.piece], 1); } }
    SYNC;
  }
}
// ---------------------------------------------------------------- choice of the side to halve (no influence on the proof): 2*CAND threads per box, one per half of a candidate.
// The candidates are the sides with the largest shares of the unexplained spread.  Every half gets an estimate of what the first stage would leave of it: only the forces of the 9 pairs of the halved body are computed again
#define LB (2*CAND)
/** bounds of the force of a pair (x low, x high, y low, y high) */
FN float4 pull(float4 a, float4 b, bool same) {
  float x0 = a.x-b.y-PAD1, x1 = a.y-b.x+PAD1, y0 = a.z-b.w-PAD1, y1 = a.w-b.z+PAD1; if (same) y0 = mx(y0, 0.0f);
  float ox = mx(mx(0.0f, x0), -x1), oy = mx(mx(0.0f, y0), -y1); float4 f; force(x0, x1, oy*oy, mx(y0*y0, y1*y1), f.x, f.y); force(y0, y1, ox*ox, mx(x0*x0, x1*x1), f.z, f.w); return f;
}
/** what is left of a side [a, b], as a share, if the solution must lie in [c, d] too and the sum of all bodies is 0 (sl, sh: sums of the ends) */
FN float left(float a, float b, float c, float d, float sl, float sh) { return mx(0.0f, mn(mn(b, d), a-sl)-mx(mx(a, c), b-sh)); }
extern "C" __global__ void kPick(Cnt* c) {
  __shared__ float sc[4][N2], pt[4][LB], hh[4][N2], sum[4][4]; __shared__ int order[4][N2+1]; __shared__ float4 bo[4][NB], F[4][NP], T[4][NB]; const int bx = threadIdx.x/LB, ln = threadIdx.x%LB;
  for (int base = 4*blockIdx.x; base < c->nsplit; base += 4*gridDim.x) {
    const bool on = base+bx < c->nsplit; const int en = g.split[on ? base+bx : base], s = en&CUR-1; const Meta M = g.meta[s];
    for (int u = ln; u < NB; u += LB) { float4 a = g.box[s*NB+u]; float z = (a.x+a.y)*0.5f; hh[bx][2*u] = mx(a.y-z, z-a.x)+0x1p-21f; z = (a.z+a.w)*0.5f; hh[bx][2*u+1] = u == 0 ? 0.0f : mx(a.w-z, z-a.z)+0x1p-21f; bo[bx][u] = g.nar[s*NB+u]; } __syncthreads();
    const float av = M.size2*(FLAT*FLAT/NP)+1e-12f;
    for (int u = ln; u < NB; u += LB) {                       // score
      const float hx = hh[bx][2*u], hy = hh[bx][2*u+1]; float sx = 0.0f, sy = 0.0f; uint4 ee[NB-1]; UNROLL for (int q = 0; q < NB-1; q++) { const long long p = ((long long)s*NP+pr(u, q+(q >= u)))*2+1; const uint2 e = *((const uint2*)(g.o1+p)+1), f = *(const uint2*)(g.o2+p); ee[q] = make_uint4(e.x, e.y, f.x, f.y); }
      UNROLL for (int q = 0; q < NB-1; q++) { const int l = q+(q >= u); const uint4 e = ee[q]; float w = sqr(mx(fmaf(av, unp(e.x).x+unp(e.y).y, unp(e.z).y), 1e-30f)), wx = w*unp(e.w).x, wy = w-wx; sx = fmaf(hx, quo(wx, hx+hh[bx][2*l]+1e-20f), sx); sy = fmaf(hy, quo(wy, hy+hh[bx][2*l+1]+1e-20f), sy); }
      sc[bx][2*u] = sx; sc[bx][2*u+1] = sy;
    }
    for (int p = ln; p < NP; p += LB) F[bx][p] = pull(bo[bx][PI_[p]], bo[bx][PJ_[p]], strip(M.same, PI_[p], PJ_[p]));
    __syncthreads();
    for (int u = ln; u < NB; u += LB) { float4 t = make_float4(0, 0, 0, 0); for (int q = 0; q < NB-1; q++) { const int l = q+(q >= u); const float4 f = F[bx][pr(u, l)]; if (l < u) { t.x += f.x; t.y += f.y; t.z += f.z; t.w += f.w; } else { t.x -= f.y; t.y -= f.x; t.z -= f.w; t.w -= f.z; } } T[bx][u] = t; }
    float wide = 0.0f, top = 0.0f, side[N2]; UNROLL for (int u = 0; u < NB; u++) { const float4 a = bo[bx][u]; side[2*u] = a.y-a.x; side[2*u+1] = a.w-a.z; } UNROLL for (int w = 0; w < N2; w++) { wide = mx(wide, side[w]); top = mx(top, sc[bx][w]); }
    const bool small = wide < SMALL; const int k = ln>>1, half = ln&1; int m = 0; UNROLL for (int w = 0; w < N2; w++) m += side[w] >= REL*wide; m = min(m, CAND);
    for (int w = ln; w < N2; w += LB) { float me = sc[bx][w]; const float4 a = bo[bx][w>>1]; int rank = 0; UNROLL for (int x = 0; x < N2; x++) { const float o = sc[bx][x]; rank += side[x] >= REL*wide && (o > me || o == me && x < w); } order[bx][(w&1 ? a.w-a.z : a.y-a.x) >= REL*wide ? rank : N2] = w; }      // sides in the order of their shares
    if (ln < 4) { float t = 0.0f; UNROLL for (int u = 0; u < NB; u++) t += ((const float*)&bo[bx][u])[ln]; sum[bx][ln] = t; }
    __syncthreads(); const int v = k < m ? order[bx][k] : -1; float cost = 0.0f;
    if (v >= 0) {
      const int u = v>>1, y = v&1; float4 a = bo[bx][u], S = *(const float4*)sum[bx], t = make_float4(0, 0, 0, 0); const float lo = y ? a.z : a.x, hi = y ? a.w : a.y, mid = (1-CUT)*lo+CUT*hi;
      if (y == 0) { if (half) { S.x += mid-lo; a.x = mid; } else { S.y += mid-hi; a.y = mid; } } else { if (half) { S.z += mid-lo; a.z = mid; } else { S.w += mid-hi; a.w = mid; } }
      float p = 1.0f; for (int q = 0; q < NB-1; q++) {
        const int l = q+(q >= u), n = pr(u, l); const float4 b = bo[bx][l], f = F[bx][n], d = T[bx][l]; const bool up = u > l; const float4 e = pull(up ? a : b, up ? b : a, up ? strip(M.same, u, l) : strip(M.same, l, u)); float4 z;
        if (up) { t.x += e.x; t.y += e.y; t.z += e.z; t.w += e.w; z = make_float4(d.x+f.y-e.y, d.y+f.x-e.x, d.z+f.w-e.w, d.w+f.z-e.z); }
        else { t.x -= e.y; t.y -= e.x; t.z -= e.w; t.w -= e.z; z = make_float4(d.x-f.x+e.x, d.y-f.y+e.y, d.z-f.z+e.z, d.w-f.w+e.w); }
        p *= left(b.x, b.y, z.x, z.y, S.x, S.y)*inv(mx(1e-9f, b.y-b.x)); if (l > 0) p *= left(b.z, b.w, z.z, z.w, S.z, S.w)*inv(mx(1e-9f, b.w-b.z));
      }
      const float4 b = bo[bx][u]; p *= left(a.x, a.y, t.x, t.y, S.x, S.y)*inv(mx(1e-9f, b.y-b.x)); if (u > 0) p *= left(a.z, a.w, t.z, t.w, S.z, S.w)*inv(mx(1e-9f, b.w-b.z));
      cost = p > 1e-30f ? two(VOL*lg(p)) : 0.0f;
    }
    pt[bx][ln] = cost; __syncthreads();
    if (half == 0 && v >= 0) { const float4 a = bo[bx][v>>1]; pt[bx][ln] = (cost+pt[bx][ln+1])*two(-SCO*lg(mx(1e-3f, sc[bx][v]/(top+1e-30f)))-POW*lg((v&1 ? a.w-a.z : a.y-a.x)/wide)); } __syncthreads();
    if (ln == 0 && on) {
      int best = 0; for (int q = 1; q < m; q++) if (pt[bx][2*q] < pt[bx][2*best]) best = q;
      g.pick[base+bx] = small ? -1 : order[bx][best]; g.fre[atomicAdd(&c->nfree, 1)] = s;
      if (small) { int h = atomicAdd(&c->nhand, 1); if (h >= LIM[2]) c->err = 2; else { g.hPiece[h] = M.piece; for (int i = 0; i < NB; i++) g.hBox[(long long)h*NB+i] = bo[bx][i]; } atomicAdd(&g.pH[M.piece], 1u); atomicSub(&g.pOpen[M.piece], 1); }
      else { atomicAdd(&g.pN[M.piece], 2u); atomicAdd(&g.pOpen[M.piece], 1); }
    }
    __syncthreads();
  }
}
/** the two halves of every box: first stage, then on the stack with the multipliers of the box; one thread per half */
extern "C" __global__ void kHalves(Cnt* c) {
  const int all = 2*c->nsplit;
  EACH(id, all) {
    bool ok = id < all; int v = -1, s = 0, en = 0; float lo[N2], hi[N2]; if (ok) { v = g.pick[id>>1]; en = g.split[id>>1]; s = en&CUR-1; ok = v >= 0; } const Meta M = g.meta[s];
    if (ok) { UNROLL for (int i = 0; i < NB; i++) { float4 a = g.nar[s*NB+i]; lo[2*i] = a.x; hi[2*i] = a.y; lo[2*i+1] = a.z; hi[2*i+1] = a.w; } const float mid = (1-CUT)*lo[v]+CUT*hi[v]; if (id&1) lo[v] = mid; else hi[v] = mid;
      ok = contract(lo, hi, M.same, g.pFirst[M.piece]); if (!ok) { atomicAdd(&g.pA[M.piece], 1u); atomicSub(&g.pOpen[M.piece], 1); } }
    const unsigned m = __ballot_sync(ALL, ok); if (!m) continue; int at = 0; if ((threadIdx.x&31) == 0) at = atomicAdd(&c->sp, __popc(m)); at = __shfl_sync(ALL, at, 0); if (at+32-c->bot > LIM[1]) { c->err = 1; continue; }
    if (ok) { at = AT_(at+__popc(m&((1u<<(threadIdx.x&31))-1))); g.sMeta[at] = make_int2(M.piece, 0);
#ifdef CHK
      unsigned h = 0; UNROLL for (int v = 0; v < N2; v++) h += (unsigned)asi(lo[v])*(2*v+1)+(unsigned)asi(hi[v])*(2*v+101); atomicAdd(&g.pChk[M.piece], h);
#endif
      UNROLL for (int i = 0; i < NB; i++) g.sBox[(long long)at*NB+i] = make_float4(lo[2*i], hi[2*i], lo[2*i+1], hi[2*i+1]);
      const float2* X = g.X+((long long)(en>>30&1)*LIM[0]+s)*NX; float2* Y = g.sLam+(long long)at*NX; for (int q = 0; q < NX; q += 5) { float2 x[5]; UNROLL for (int e = 0; e < 5; e++) x[e] = X[min(q+e, NX-1)]; UNROLL for (int e = 0; e < 5; e++) Y[min(q+e, NX-1)] = x[e]; } }
  }
}
