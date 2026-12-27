// Shared by the Java reference and the CUDA kernel. Only float + - * /, sqrtf and fmaf (all correctly rounded), int, and
// comparisons, so both give the same bits. z = float workspace of one box; d = 4 floats, the difference rectangle of a pair.
FN float mn(float a, float b) { return a < b ? a : b; }
FN float mx(float a, float b) { return a > b ? a : b; }
FN float ab(float a) { return a < 0.0f ? -a : a; }
FN float sqlo(float a, float b) { return a <= 0.0f && b >= 0.0f ? 0.0f : mn(a*a, b*b); }
FN float sqhi(float a, float b) { return mx(a*a, b*b); }
FN int pr(int i, int j) { return i > j ? i*(i-1)/2+j : j*(j-1)/2+i; }
FN int tri(int r, int s) { return r*(r+1)/2+s; }
// strip mask: 1 if bodies i > j lie in the same strip (then y_i >= y_j)
FN int same(int m, int i, int j) { int b = (1<<(i-j))-1; return ((m>>j)&b) == b ? 1 : 0; }
FN float g3(float x, float s) { float t = x*x+s; return x/(t*sqrtf(t)); }
// Lemma 3 with a minimum distance: upper end of the range of x/r^3, r^2 = x^2+s, on x in [x0,x1], s in [s0,s1], r^2 >= m; the lower end is -fhi(-x1,-x0,..)
FN float fhi(float x0, float x1, float s0, float s1, float m) {
  float h;
  if (x1 >= 0.0f) {
    float a = mx(x0, 0.0f), k = m-s0, q = k > 0.0f ? sqrtf(k) : 0.0f;
    if (x1 <= q) h = x1/(m*sqrtf(m)); else h = g3(mn(mx(sqrtf(s0*0.5f), mx(a, q)), x1), s0);
  } else h = -mn(g3(-x1, s1), g3(-x0, s1));
  return h+ab(h)*E;
}
FN float dlo(ARR z, int c, int e) { float t = z[O_LO+c]-z[O_HI+e]; return t-ab(t)*E; }
FN float dhi(ARR z, int c, int e) { float t = z[O_HI+c]-z[O_LO+e]; return t+ab(t)*E; }
// if one coordinate of a difference is at most sqrt(u) in size and r^2 >= m, the other is at least the returned value in size
FN float gap(float u, float m) { float k = m-u*(1.0f+E); return k > 0.0f ? sqrtf(k*(1.0f-E))*(1.0f-E) : 0.0f; }
// rectangle of x_i - x_j, cut down by r^2 >= m. Returns 0 if nothing is left
FN int rect(ARR z, int mask, int i, int j, ARR d, float m) {
  d[0] = dlo(z, 2*i, 2*j); d[1] = dhi(z, 2*i, 2*j); d[2] = dlo(z, 2*i+1, 2*j+1); d[3] = dhi(z, 2*i+1, 2*j+1); if (same(mask, i, j) != 0) { if (d[3] < 0.0f) return 0; d[2] = mx(d[2], 0.0f); }
  for (int q = 0; q < 2; q++) {
    int a = 2*q, b = 2-a; float g = gap(sqhi(d[b], d[b+1]), m);
    if (g > 0.0f) { int up = d[a+1] >= g ? 1 : 0, dn = d[a] <= -g ? 1 : 0; if (up+dn == 0) return 0; if (dn == 0) d[a] = mx(d[a], g); if (up == 0) d[a+1] = mn(d[a+1], -g); }
  }
  return 1;
}
FN float rlo(ARR d) { return (sqlo(d[0], d[1])+sqlo(d[2], d[3]))*(1.0f-E); }
FN float rhi(ARR d) { return (sqhi(d[0], d[1])+sqhi(d[2], d[3]))*(1.0f+E); }
// 1/sqrt[3](k) from below, relative error < 1e-3 on [0.4, 1e6]
FN float icbrt(float k) { float a = sqrtf(sqrtf(k)), b = sqrtf(sqrtf(a)), y = 1.0f/(a*b*sqrtf(sqrtf(b))); for (int i = 0; i < 3; i++) y = y*(4.0f-k*y*y*y)*0.33333334f; return y*(1.0f-0.0005f); }
// Tidal bound: r_ij^-3 <= 1/2 + sum over the others of rho^-3, rho = distance from x_l to the segment x_i x_j. Returns a lower bound for r_ij^2 (at most the cap), given r^2 >= m for all pairs
FN float tidal(ARR z, int i, int j, float cap, float m) {
  float k = 0.5f, x0 = mn(z[O_LO+2*i], z[O_LO+2*j]), x1 = mx(z[O_HI+2*i], z[O_HI+2*j]), y0 = mn(z[O_LO+2*i+1], z[O_LO+2*j+1]), y1 = mx(z[O_HI+2*i+1], z[O_HI+2*j+1]), base = m-0.25f*cap*(1.0f+E); if (base < 0.0f) base = 0.0f;
  for (int l = 0; l < N; l++) if (l != i && l != j) {
    float a = x0-z[O_HI+2*l], b = x1-z[O_LO+2*l], c = y0-z[O_HI+2*l+1], e = y1-z[O_LO+2*l+1]; a -= ab(a)*E; b += ab(b)*E; c -= ab(c)*E; e += ab(e)*E;
    float s = mx((sqlo(a, b)+sqlo(c, e))*(1.0f-E), base*(1.0f-E)); if (s < 0.01f) return 0.0f; k += 1.0f/(s*sqrtf(s));
  }
  float y = icbrt(k*(1.0f+E)); return mn(y*y*(1.0f-E), cap);
}
// Stage A: centre of mass, order, nobody further out than R, force ranges. Shrinks the box; 0 = no solution in it
FN int stageA(ARR z, int mask, ARR d) {
  for (int q = 0; q < 2; q++) {
    float s0 = 0.0f, s1 = 0.0f, s = 0.0f; for (int i = 0; i < N; i++) { int c = 2*i+q; s0 += z[O_LO+c]; s1 += z[O_HI+c]; s += mx(ab(z[O_LO+c]), ab(z[O_HI+c])); }
    s *= E; if (s0 > s || s1 < -s) return 0;
    for (int i = 0; i < N; i++) { int c = 2*i+q; if (c == 1) continue; float a = -(s1-z[O_HI+c])-2.0f*s, b = -(s0-z[O_LO+c])+2.0f*s; if (a > z[O_LO+c]) z[O_LO+c] = a; if (b < z[O_HI+c]) z[O_HI+c] = b; }
  }
  int a0_ = N-1; while (a0_ > 1 && ((mask>>(a0_-1))&1) != 0) a0_--;                 // a0_ = first body of the last strip in use; after a reflection y[a0_]+y[N-1] >= 0
  for (int i = 1; i < N-1; i++) if (((mask>>i)&1) != 0 && z[O_LO+2*i+3] < z[O_LO+2*i+1]) z[O_LO+2*i+3] = z[O_LO+2*i+1];
  for (int i = N-2; i > 0; i--) if (((mask>>i)&1) != 0 && z[O_HI+2*i+1] > z[O_HI+2*i+3]) z[O_HI+2*i+1] = z[O_HI+2*i+3];
  if (z[O_LO+2*a0_+1] < -z[O_HI+2*N-1]) z[O_LO+2*a0_+1] = -z[O_HI+2*N-1]; if (z[O_LO+2*N-1] < -z[O_HI+2*a0_+1]) z[O_LO+2*N-1] = -z[O_HI+2*a0_+1];
  float R = z[O_HI], R2 = R*R*(1.0f+E), far = 0.0f;
  for (int i = 1; i < N; i++) {
    int X = 2*i, Y = 2*i+1; float x2 = sqlo(z[O_LO+X], z[O_HI+X]), y2 = sqlo(z[O_LO+Y], z[O_HI+Y]); far = mx(far, x2+y2);
    float a = sqrtf(mx(0.0f, R2-y2))*(1.0f+E), b = sqrtf(mx(0.0f, R2-x2))*(1.0f+E);
    if (z[O_HI+X] > a) z[O_HI+X] = a; if (z[O_LO+X] < -a) z[O_LO+X] = -a; if (z[O_HI+Y] > b) z[O_HI+Y] = b; if (z[O_LO+Y] < -b) z[O_LO+Y] = -b;
  }
  far = sqrtf(far)*(1.0f-E); if (far > R) return 0; if (far > z[O_LO]) z[O_LO] = far;
  for (int c = 0; c < NC; c++) {
    float a = z[O_LO+c], b = z[O_HI+c]; if (a > b) return 0;
    if (ab(a) < TINY) z[O_LO+c] = a < 0.0f ? -TINY : 0.0f; if (ab(b) < TINY) z[O_HI+c] = b > 0.0f ? TINY : 0.0f;
  }
  for (int c = 0; c < NC; c++) { z[O_EL+c] = 0.0f; z[O_EH+c] = 0.0f; z[O_AB+c] = 0.0f; }
  for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) {
    if (rect(z, mask, i, j, d, RMIN2) == 0) return 0; float m = mx(rlo(d), RMIN2);
    if (m < TNEAR) { float r = rhi(d), t = tidal(z, i, j, mn(r, TCAP), RMIN2); if (t > m) { if (r*(1.0f+E) < t) return 0; m = t; if (rect(z, mask, i, j, d, m) == 0) return 0; m = mx(m, rlo(d)); } }
    float a0 = sqlo(d[0], d[1]), a1 = sqhi(d[0], d[1]), b0 = sqlo(d[2], d[3]), b1 = sqhi(d[2], d[3]);
    for (int q = 0; q < 2; q++) {
      float h = q == 0 ? fhi(d[0], d[1], b0, b1, m) : fhi(d[2], d[3], a0, a1, m), l = q == 0 ? -fhi(-d[1], -d[0], b0, b1, m) : -fhi(-d[3], -d[2], a0, a1, m), t = mx(ab(l), ab(h)); int c = 2*i+q, e = 2*j+q;
      z[O_EL+c] += l; z[O_EH+c] += h; z[O_AB+c] += t; z[O_EL+e] -= h; z[O_EH+e] -= l; z[O_AB+e] += t;
    }
  }
  for (int c = 0; c < NC; c++) {
    float a = z[O_EL+c]-z[O_AB+c]*E, b = z[O_EH+c]+z[O_AB+c]*E; if (a > z[O_HI+c] || b < z[O_LO+c]) return 0;
    if (c != 1) { if (a > z[O_LO+c]) z[O_LO+c] = a; if (b < z[O_HI+c]) z[O_HI+c] = b; }
  }
  return 1;
}
// ---- Stage B. Everything before "the proof" only looks for good multipliers and slopes: any numbers would do
// 1/sqrt(q) up to a relative error of 3u (all floats of [1,4) tried; a factor 4 only shifts the exponent)
FN float rs(float q) { float y = asf(0x5f3759df-(asi(q)>>1)), e = fmaf(-(q*y), y, 1.0f); y = fmaf(y*e, fmaf(e, 0.375f, 0.5f), y); e = fmaf(-(q*y), y, 1.0f); return fmaf(y*0.5f, e, y); }
FN float inv(float x) { float y = rs(x); return y*y; }
FN float clip(float x, float b) { return mx(mn(x, b), -b); }                               // finite whatever x is
FN void prep(ARR z, int c) { float a = z[O_LO+c], b = z[O_HI+c], m = (a+b)*0.5f; z[O_CEN+c] = m; z[O_RAD+c] = c == 1 ? 0.0f : mx(b-m, m-a)*(1.0f+E)+1e-30f; }
// 1/max(r^2, m)^(3/2)
FN float cub(float x, float y, float m) { float s = rs(mx(x*x+y*y, m)); return s*s*s; }
// slopes and residual range of f = d/r^3 (cut off at r^2 = m) from 8 points on the edges of the rectangle: z[O_M+8p..] = al0, al1, ep0, ep1, sxx, sxy, syy, m. m <= r^2 is proved here. Returns 0 if the pair has no place
FN int model(ARR z, int mask, int i, int j, ARR d) {
  int p = pr(i, j), I = 2*i, J = 2*j, o = O_M+8*p; if (rect(z, mask, i, j, d, RMIN2) == 0) return 0;
  float m = mx(rlo(d), RMIN2); if (m < TNEAR) { float t = tidal(z, i, j, mn(rhi(d), TCAP), RMIN2); if (t > m) { m = t; if (rect(z, mask, i, j, d, m) == 0) return 0; m = mx(m, rlo(d)); } }
  float x0 = d[0], x1 = d[1], y0 = d[2], y1 = d[3], w1 = x1-x0, w2 = y1-y0, xm = (x0+x1)*0.5f, ym = (y0+y1)*0.5f, px = z[O_CEN+I]-z[O_CEN+J], py = z[O_CEN+I+1]-z[O_CEN+J+1];
  float a = cub(x0, y0, m), b = cub(xm, y0, m), c = cub(x1, y0, m), e = cub(x0, ym, m), f = cub(x1, ym, m), g = cub(x0, y1, m), h = cub(xm, y1, m), k = cub(x1, y1, m), i1 = w1 > 1e-6f ? inv(w1) : 0.0f, i2 = w2 > 1e-6f ? inv(w2) : 0.0f;
  float sxx = (x1*(WC*(c+k)+WE*f)-x0*(WC*(a+g)+WE*e))*i1, syy = (y1*(WC*(g+k)+WE*h)-y0*(WC*(a+c)+WE*b))*i2, s1 = (x0*(g-a)*WC+x1*(k-c)*WC+xm*(h-b)*WE)*i2, s2 = (y0*(c-a)*WC+y1*(k-g)*WC+ym*(f-e)*WE)*i1, sxy = i1 == 0.0f ? s1 : i2 == 0.0f ? s2 : (s1+s2)*0.5f;
  float lx = 1e30f, hx = -1e30f, ly = 1e30f, hy = -1e30f;
  UNROLL for (int q = 0; q < 8; q++) {
    float X = q == 0 || q == 3 || q == 5 ? x0 : q == 1 || q == 6 ? xm : x1, Y = q < 3 ? y0 : q < 5 ? ym : y1, t = q == 0 ? a : q == 1 ? b : q == 2 ? c : q == 3 ? e : q == 4 ? f : q == 5 ? g : q == 6 ? h : k, u = X*t-sxx*(X-px)-sxy*(Y-py), v = Y*t-sxy*(X-px)-syy*(Y-py);
    lx = mn(lx, u); hx = mx(hx, u); ly = mn(ly, v); hy = mx(hy, v);
  }
  z[o] = (lx+hx)*0.5f; z[o+1] = (ly+hy)*0.5f; z[o+2] = (hx-lx)*0.5f+EM*inv(m); z[o+3] = (hy-ly)*0.5f+EM*inv(m); z[o+4] = sxx; z[o+5] = sxy; z[o+6] = syy; z[o+7] = m;
  return 1;
}
// row r = 2i+q of the linear model: S = Jacobian model * half-widths; returns the value at the centre
FN float rowS(ARR z, int r) {
  int i = r/2, q = r%2; float b = z[O_CEN+r], dx = q == 0 ? 1.0f : 0.0f, dy = 1.0f-dx;
  UNROLL for (int j = 0; j < N; j++) if (j != i) { int o = O_M+8*pr(i, j); float al = z[o+q], sx = z[o+4+q], sy = z[o+5+q]; if (i > j) b -= al; else b += al; dx -= sx; dy -= sy; z[O_S+NS*r+2*j] = sx*z[O_RAD+2*j]; z[O_S+NS*r+2*j+1] = sy*z[O_RAD+2*j+1]; }
  z[O_S+NS*r+2*i] = dx*z[O_RAD+2*i]; z[O_S+NS*r+2*i+1] = dy*z[O_RAD+2*i+1]; return b;
}
// weight of the residual of pair i, j in coordinate q; it = 1/(value of the last bound), 0 in the first pass
FN float pen(ARR z, int i, int j, int q, float it) { float e = z[O_M+8*pr(i, j)+2+q], k = e*e; if (it > 0.0f) k *= inv(ab(z[O_LAM+2*i+q]-z[O_LAM+2*j+q])*e*it+FLN); return mn(k, KCAP); }
// how much of the last bound is due to coordinate c, for the choice of the split variable
FN float score(ARR z, int c, float g) {
  int i = c/2; float w = ab(g), hc = z[O_RAD+c]*WNOISE, h2 = z[O_RAD+2*i]+z[O_RAD+2*i+1], l0 = z[O_LAM+2*i], l1 = z[O_LAM+2*i+1];
  UNROLL for (int j = 0; j < N; j++) if (j != i) { int o = O_M+8*pr(i, j); w += hc*(ab(l0-z[O_LAM+2*j])*z[o+2]+ab(l1-z[O_LAM+2*j+1])*z[o+3])*inv(h2+z[O_RAD+2*j]+z[O_RAD+2*j+1]); }
  return w;
}
// rectangle d (cut down by r^2 >= m once more), mean slopes (B, C) = S(al, be) and the concave part of the curvature of al f_x + be f_y at the middle: z[O_M+8p..] = B, C, n0, n1, n2, -, -, m; z[O_R+4p..] = d. Returns 0 if the pair has no place
FN int bend(ARR z, int mask, int i, int j, ARR d) {
  int p = pr(i, j), o = O_M+8*p; float M = z[o+7]; if (rect(z, mask, i, j, d, M) == 0) return 0;
  float al = z[O_LAM+2*i]-z[O_LAM+2*j], be = z[O_LAM+2*i+1]-z[O_LAM+2*j+1], x = (d[0]+d[1])*0.5f, y = (d[2]+d[3])*0.5f, xx = x*x, yy = y*y, a = rs(mx(xx+yy, M)), b = a*a, s7 = b*b*b*a, sxx = z[o+4], sxy = z[o+5], syy = z[o+6];
  float hxx = (al*x*(6.0f*xx-9.0f*yy)+be*y*(12.0f*xx-3.0f*yy))*s7, hxy = (al*y*(12.0f*xx-3.0f*yy)+be*x*(12.0f*yy-3.0f*xx))*s7, hyy = (al*x*(12.0f*yy-3.0f*xx)+be*y*(6.0f*yy-9.0f*xx))*s7, h = (hxx+hyy)*0.5f, f = (hxx-hyy)*0.5f, v = f*f+hxy*hxy+1e-20f, u = rs(v), g = v*u, k = mn(h-g, 0.0f)*0.5f*u;
  z[o] = al*sxx+be*sxy; z[o+1] = al*sxy+be*syy; z[o+2] = k*(h+g-hxx); z[o+3] = -k*hxy; z[o+4] = k*(h+g-hyy); z[O_R+4*p] = d[0]; z[O_R+4*p+1] = d[1]; z[O_R+4*p+2] = d[2]; z[O_R+4*p+3] = d[3];
  return 1;
}
// final slopes: mean slopes + concave part * (difference of the critical point)
FN void slopes(ARR z, int i, int j) { int o = O_M+8*pr(i, j); float x = z[O_DE+2*i]-z[O_DE+2*j], y = z[O_DE+2*i+1]-z[O_DE+2*j+1], n1 = z[o+3]; z[o] = clip(z[o]+z[o+2]*x+n1*y, 1e6f); z[o+1] = clip(z[o+1]+n1*x+z[o+4]*y, 1e6f); }
// ---- the proof. Input: a rectangle that contains d = x_i-x_j, a number m <= |d|^2 (> 0), and any finite al, be, B, C.
// Upper end of phi = al f_x + be f_y - B x - C y on the part r^2 >= m of the rectangle. The Hessian of phi is indefinite everywhere, so the maximum is on one of the four edges or on the circle r^2 = m; there phi is linear.
FN float circle(float x0, float x1, float y0, float y1, float al, float be, float B, float C, float m) {
  if ((sqlo(x0, x1)+sqlo(y0, y1))*(1.0f-E) >= m) return -1e30f;
  float s = rs(m), c = s*s*s, a = al*c-B, b = be*c-C, X = mx(ab(x0), ab(x1)), Y = mx(ab(y0), ab(y1)), v = mx(a*x0, a*x1)+mx(b*y0, b*y1), g = (a*a+b*b)*m+1e-30f, u = g*rs(g), e = (ab(al)*c+ab(B))*X+(ab(be)*c+ab(C))*Y; return mn(u, v)+(e+u)*E;
}
// The part r^2 >= m of the edge from (a, fix) to (b, fix), without the constant -C fix: one or two intervals (|x| >= g), cut into GE+1 or 2 GE/2 pieces.
// On a piece of length w phi is at most the larger end value + w^2/8 * bound of |phi''|, and |phi''| <= 3(1+x^2/r^2)|(al, be)|/r^4
FN float edge(float fix, float a, float b, float al, float be, float B, float m) {
  float ff = fix*fix, k = m-ff*(1.0f+E), g = k > 1e-30f ? k*rs(k)*(1.0f-2.0f*E) : 0.0f, h = -1e30f; int two = 0;
  if (g > 0.0f) { int l = a <= -g ? 1 : 0, r = b >= g ? 1 : 0; if (l+r == 0) return h; two = l*r; if (two == 0) { if (l != 0) b = mn(b, -g); else a = mx(a, g); } }
  float bf = be*fix, H2 = al*al+be*be+1e-30f, H = H2*rs(H2), s0 = inv(mx(ff, m*0.5f)), d1 = two != 0 ? (-g-a)*(2.0f/(float)GE) : (b-a)*(1.0f/(float)(GE+1)), p2 = two != 0 ? g : a+(float)(GE/2+1)*d1, d2 = two != 0 ? (b-g)*(2.0f/(float)GE) : d1, k3 = 0.375f*H, pv = 0.0f, ps = 0.0f, pu = 0.0f, px = 0.0f, top = 0.0f;
  UNROLL for (int i = 0; i <= GE+1; i++) {
    float x = i <= GE/2 ? a+(float)i*d1 : p2+(float)(i-GE/2-1)*d2; if (i == GE/2 && two != 0) x = -g; if (i == GE+1) x = b;
    float xx = x*x, y = rs(xx+ff), s = y*y, v = fmaf(-B, x, fmaf(al, x, bf)*(s*y)), u = xx*s; top = mx(top, s);
    if (i > 0) { float w = x-px, t = px*x <= 0.0f ? s0 : mx(ps, s), e = fmaf(k3*(w*w)*(1.0f+mx(pu, u)), t*t*(1.0f+E), mx(pv, v)); if (i != GE/2+1 || two == 0) h = mx(h, e); }
    pv = v; ps = s; pu = u; px = x;
  }
  return h+(H*mx(top, ff*2.0f > m ? s0 : 0.0f)+ab(B)*mx(ab(a), ab(b)))*E;
}
// edge number k = 0..3 of the rectangle, with the constant, or the circle
FN float side(int k, float x0, float x1, float y0, float y1, float al, float be, float B, float C, float m) {
  float hc = circle(x0, x1, y0, y1, al, be, B, C, m), fix = k == 0 ? y0 : k == 1 ? y1 : k == 2 ? x0 : x1, c = (k < 2 ? C : B)*fix; int f = k < 2 ? 1 : 0;
  return mx(edge(fix, f != 0 ? x0 : y0, f != 0 ? x1 : y1, f != 0 ? al : be, f != 0 ? be : al, f != 0 ? B : C, m)-c+ab(c)*E, hc);
}
// pair range of half h of the split variable c = 2i+q (h = 0: [lo, mid], 1: [mid, hi]) for the pair (i, j). Returns 0 if nothing is left
FN int halfrect(ARR z, int c, int j, int h, float mid, ARR d) {
  int i = c/2, q = c%2, r = O_R+4*pr(i, j); float a = h == 0 ? z[O_LO+c] : mid, b = h == 0 ? mid : z[O_HI+c], l = z[O_LO+2*j+q], u = z[O_HI+2*j+q], x0 = i > j ? a-u : l-b, x1 = i > j ? b-l : u-a; x0 -= ab(x0)*E; x1 += ab(x1)*E;
  d[0] = z[r]; d[1] = z[r+1]; d[2] = z[r+2]; d[3] = z[r+3]; if (q == 0) { d[0] = mx(d[0], x0); d[1] = mn(d[1], x1); return d[0] > d[1] ? 0 : 1; } d[2] = mx(d[2], x0); d[3] = mn(d[3], x1); return d[2] > d[3] ? 0 : 1;
}
FN float shift(ARR z, int i, int j) { int o = O_M+8*pr(i, j); return z[o]*(z[O_CEN+2*i]-z[O_CEN+2*j])+z[o+1]*(z[O_CEN+2*i+1]-z[O_CEN+2*j+1]); }
// size of the terms of pair i, j with bound u, for the rounding allowance
FN float size(ARR z, int i, int j, float u) { int o = O_M+8*pr(i, j); return ab(u)+ab(z[o])*(ab(z[O_CEN+2*i]-z[O_CEN+2*j])+z[O_RAD+2*i]+z[O_RAD+2*j])+ab(z[o+1])*(ab(z[O_CEN+2*i+1]-z[O_CEN+2*j+1])+z[O_RAD+2*i+1]+z[O_RAD+2*j+1]); }
// val-T-G for one half of the split variable, whose offset from the centre runs over [a, b]; T already is the sum of the pair bounds of the half
FN float half(float val, float T, float G, float g, float h, float a, float b) { return val-T-((G-ab(g)*h)-mn(g*a, g*b)); }
