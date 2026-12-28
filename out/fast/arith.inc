#define FN static __device__ __forceinline__
#define asi __float_as_int
#define asf __int_as_float
// 1/x, sqrt(x), 1/sqrt(x) (= 1/x of the rounded root), a/b, correctly rounded for normal numbers (test: tests/arith.py)
FN float rcpa(float x) { float r; asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(r) : "f"(x)); return r; }
FN float rsqa(float x) { float r; asm("rsqrt.approx.ftz.f32 %0, %1;" : "=f"(r) : "f"(x)); return r; }
FN float inv(float x) { float r = rcpa(x), e = fmaf(-x, r, 1.0f); return fmaf(r, e, r); }
FN float sqr(float x) { float y = rsqa(x), s = x*y, e = fmaf(-s, s, x); return fmaf(e, 0.5f*y, s); }
FN float irt(float x) { return inv(sqr(x)); }
FN float quo(float a, float b) { float y = inv(b), q = a*y, r = fmaf(-b, q, a); return fmaf(r, y, q); }
