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
FN float width(ARR z) { float s = 0.0f; for (int c = 0; c < NC; c++) s += z[O_HI+c]-z[O_LO+c]; return s; }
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
// Stage A: centre of mass, order, nobody further out than R, minimum distance, force ranges. 0 = no solution, else 1 + number of pairs whose rectangle comes nearer than r^2 = NEAR
FN int stageA(ARR z, IARR y, ARR d) {
  for (int q = 0; q < 2; q++) {
    float s0 = 0.0f, s1 = 0.0f, s = 0.0f; for (int i = 0; i < N; i++) { int c = 2*i+q; s0 += z[O_LO+c]; s1 += z[O_HI+c]; s += mx(ab(z[O_LO+c]), ab(z[O_HI+c])); }
    s *= E; if (s0 > s || s1 < -s) return 0;
    for (int i = 0; i < N; i++) { int c = 2*i+q; if (c == 1) continue; float a = -(s1-z[O_HI+c])-2.0f*s, b = -(s0-z[O_LO+c])+2.0f*s; if (a > z[O_LO+c]) z[O_LO+c] = a; if (b < z[O_HI+c]) z[O_HI+c] = b; }
  }
  int mask = y[N], a0_ = N-1; while (a0_ > 1 && ((mask>>(a0_-1))&1) != 0) a0_--;                 // a0_ = first body of the last strip in use; after a reflection y[a0_]+y[N-1] >= 0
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
  // minimum distance: if a pair is certain to be ordered in one coordinate, push the two bodies apart
  for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) for (int q = 0; q < 2; q++) {
    int v = 2*i+q, w = 2*j+q; float g = gap(sqhi(dlo(z, 2*i+1-q, 2*j+1-q), dhi(z, 2*i+1-q, 2*j+1-q)), RMIN2); if (!(g > 0.0f)) continue;
    int up = dhi(z, v, w) >= g ? 1 : 0, dn = dlo(z, v, w) <= -g ? 1 : 0; if (q == 1 && same(mask, i, j) != 0) dn = 0; if (up+dn == 0) return 0; if (up+dn == 2) continue; if (dn == 1) { int t = v; v = w; w = t; }      // now z_v - z_w >= g
    float a = z[O_LO+w]+g, b = z[O_HI+v]-g; a -= (ab(z[O_LO+w])+g)*E; b += (ab(z[O_HI+v])+g)*E; if (v == 1) { if (0.0f < a) return 0; } else if (a > z[O_LO+v]) z[O_LO+v] = a; if (w == 1) { if (b < 0.0f) return 0; } else if (b < z[O_HI+w]) z[O_HI+w] = b;
  }
  for (int c = 0; c < NC; c++) {
    float a = z[O_LO+c], b = z[O_HI+c]; if (a > b) return 0;
    if (ab(a) < TINY) z[O_LO+c] = a < 0.0f ? -TINY : 0.0f; if (ab(b) < TINY) z[O_HI+c] = b > 0.0f ? TINY : 0.0f;
  }
  for (int c = 0; c < NC; c++) { z[O_EL+c] = 0.0f; z[O_EH+c] = 0.0f; z[O_AB+c] = 0.0f; }
  int close = 0; for (int i = 0; i < N; i++) y[i] = 0;
  for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) {
    if (rect(z, mask, i, j, d, RMIN2) == 0) return 0; float m = mx(rlo(d), RMIN2);
    if (TIDE != 0 && m < TNEAR) { float r = rhi(d), t = tidal(z, i, j, mn(r, TCAP), RMIN2); if (t > m) { if (r*(1.0f+E) < t) return 0; m = t; if (rect(z, mask, i, j, d, m) == 0) return 0; m = mx(m, rlo(d)); } }
    if (rlo(d) < NEAR) { close++; y[i]++; y[j]++; }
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
  return close+1;
}
// ---- Stage B: linear model and multipliers (Lemmas 5 and 6)
FN void prep(ARR z, int c) { float a = z[O_LO+c], b = z[O_HI+c], m = (a+b)*0.5f; z[O_CEN+c] = m; z[O_RAD+c] = c == 1 ? 0.0f : mx(b-m, m-a)*(1.0f+E)+1e-30f; z[O_W+c] = 1.0f; }
FN float node(int i, int g, float a, float b, float w) { return i == 0 ? a : i == g ? b : mn(a+w*(float)i/(float)g, b); }
FN float cap7(float a, float b, float c0, float c1, float cm, float k1, float cap) { c0 -= E*cm; c1 += E*cm; float t = mx(mx(a*c0, a*c1), mx(b*c0, b*c1)); return t <= 0.0f ? 0.0f : mn(t*k1, cap)*(1.0f+16.0f*E); }
// f_q(d) = al + sx (dx-px) + sy (dy-py) +- ep on the rectangle of pair (i,j); X[8p+4q..] = al, sx, sy, mag. Returns 0 if the pair has no place
FN int encl(ARR z, int mask, int i, int j, ARR d) {
  int p = pr(i, j), I = 2*i, J = 2*j; if (rect(z, mask, i, j, d, RMIN2) == 0) { z[O_EP+2*p] = 0.0f; z[O_EP+2*p+1] = 0.0f; for (int k = 0; k < 8; k++) z[O_X+8*p+k] = 0.0f; return 0; }
  float m = mx(rlo(d), RMIN2); if (TIDE != 0 && m < TNEAR) { float t = tidal(z, i, j, mn(rhi(d), TCAP), RMIN2); if (t > m) { m = t; if (rect(z, mask, i, j, d, m) == 0) rect(z, mask, i, j, d, RMIN2); m = mx(m, rlo(d)); } }
  float d0 = d[0], d1 = d[1], d2 = d[2], d3 = d[3], x0 = sqlo(d0, d1), x1 = sqhi(d0, d1), y0 = sqlo(d2, d3), y1 = sqhi(d2, d3), r2 = (x0+y0)*(1.0f-E), im = 1.0f/m; int lin = r2 >= NEAR ? 1 : 0;
  float sxx = 0.0f, sxy = 0.0f, syx = 0.0f, syy = 0.0f, e1 = 0.0f, e2 = 0.0f, last = 0.0f, lx = 1e30f, hx = -1e30f, ly = 1e30f, hy = -1e30f, ir2 = im, k1 = 0.0f, c4 = 0.0f, px = z[O_CEN+I]-z[O_CEN+J], py = z[O_CEN+I+1]-z[O_CEN+J+1];
  if (lin != 0) {
    float w1 = d1-d0, w2 = d3-d2; ir2 = 1.0f/r2; float ir = sqrtf(ir2), t = mx(w1, w2)*ir;
    int g = t < 0.1f ? 2 : t < 0.25f ? 3 : 4; if (g < GRID && t >= 0.6f) g = GRID; int gx = w1 == 0.0f ? 0 : g, gy = w2 == 0.0f ? 0 : g;
    if (gx > 0) { for (int k = 0; k <= gy; k++) { float b = node(k, gy, d2, d3, w2), s = 1.0f/(d1*d1+b*b), c = s*sqrtf(s), s2 = 1.0f/(d0*d0+b*b), c2 = s2*sqrtf(s2); sxx += d1*c-d0*c2; syx += b*c-b*c2; } float k = w1*(float)(gy+1); sxx /= k; syx /= k; }
    if (gy > 0) { for (int k = 0; k <= gx; k++) { float a = node(k, gx, d0, d1, w1), s = 1.0f/(a*a+d3*d3), c = s*sqrtf(s), s2 = 1.0f/(a*a+d2*d2), c2 = s2*sqrtf(s2); sxy += a*c-a*c2; syy += d3*c-d2*c2; } float k = w2*(float)(gx+1); sxy /= k; syy /= k; }
    for (int k = 0; k <= gx; k++) {
      float a = node(k, gx, d0, d1, w1); if (k > 0) e1 = mx(e1, a-last); last = a; float prev = 0.0f;
      for (int l = 0; l <= gy; l++) {
        float b = node(l, gy, d2, d3, w2); if (k == 0) { if (l > 0) e2 = mx(e2, b-prev); prev = b; }
        float s = 1.0f/(a*a+b*b), c = s*sqrtf(s), u = a*c-sxx*(a-px)-sxy*(b-py), v = b*c-syx*(a-px)-syy*(b-py); lx = mn(lx, u); hx = mx(hx, u); ly = mn(ly, v); hy = mx(hy, v);
      }
    }
    e1 = e1*e1*0.125f; e2 = e2*e2*0.125f; k1 = ir2*ir2*ir2*ir; c4 = ir2*ir2;
  }
  for (int q = 0; q < 2; q++) {
    float a0 = q == 0 ? d0 : d2, a1 = q == 0 ? d1 : d3, u0 = q == 0 ? x0 : y0, u1 = q == 0 ? x1 : y1, v0 = q == 0 ? y0 : x0, v1 = q == 0 ? y1 : x1, sx = q == 0 ? sxx : syx, sy = q == 0 ? sxy : syy;
    float A1 = fhi(a0, a1, v0, v1, m), A0 = -fhi(-a1, -a0, v0, v1, m), al = (A0+A1)*0.5f, mag = im, e = (A1-A0)*0.5f+EM*im;       // constant model
    if (lin != 0) {
      float ea = q == 0 ? e1 : e2, eb = q == 0 ? e2 : e1, l = q == 0 ? lx : ly, h = q == 0 ? hx : hy;
      l -= (ea*cap7(a0, a1, 6.0f*u0-9.0f*v1, 6.0f*u1-9.0f*v0, 6.0f*u1+9.0f*v1, k1, 6.0f*c4)+eb*cap7(a0, a1, 12.0f*v0-3.0f*u1, 12.0f*v1-3.0f*u0, 12.0f*v1+3.0f*u1, k1, 4.132f*c4))*(1.0f+16.0f*E);
      h += (ea*cap7(-a1, -a0, 6.0f*u0-9.0f*v1, 6.0f*u1-9.0f*v0, 6.0f*u1+9.0f*v1, k1, 6.0f*c4)+eb*cap7(-a1, -a0, 12.0f*v0-3.0f*u1, 12.0f*v1-3.0f*u0, 12.0f*v1+3.0f*u1, k1, 4.132f*c4))*(1.0f+16.0f*E);
      float mg = ir2+ab(sx)*(ab(d0)+ab(d1)+ab(px))+ab(sy)*(ab(d2)+ab(d3)+ab(py)), el = (h-l)*0.5f+EM*mg; if (el < e) { al = (l+h)*0.5f; e = el; mag = mg; } else { sx = 0.0f; sy = 0.0f; }
    }
    int o = O_X+8*p+4*q; z[o] = al; z[o+1] = lin != 0 ? sx : 0.0f; z[o+2] = lin != 0 ? sy : 0.0f; z[o+3] = mag; z[O_EP+2*p+q] = e;
  }
  return 1;
}
// row r = 2i+q of the model: sum_c lambda_c F_c = lambda.bb + (lambda^T S) t + N, |N| <= sum |lambda_i-lambda_j| ep + sum |lambda_r| eps_r (the last sum covers all rounding)
FN void rowS(ARR z, int r) {
  int i = r/2, q = r%2; float b = z[O_CEN+r], e = ab(z[O_LO+r])+ab(z[O_HI+r]), dx = q == 0 ? 1.0f : 0.0f, dy = q == 0 ? 0.0f : 1.0f, t = 0.0f;
  for (int j = 0; j < N; j++) if (j != i) {
    int o = O_X+8*pr(i, j)+4*q; float al = z[o], sx = z[o+1], sy = z[o+2]; if (i > j) b -= al; else b += al; e += z[o+3]; dx -= sx; dy -= sy;
    sx *= z[O_RAD+2*j]; sy *= z[O_RAD+2*j+1]; z[O_S+NC*r+2*j] = sx; z[O_S+NC*r+2*j+1] = sy; t += ab(sx)+ab(sy);
  }
  dx *= z[O_RAD+2*i]; dy *= z[O_RAD+2*i+1]; z[O_S+NC*r+2*i] = dx; z[O_S+NC*r+2*i+1] = dy; z[O_BB+r] = b; z[O_EPS+r] = EB*(ab(b)+e+t+ab(dx)+ab(dy));
}
FN float pen(ARR z, int i, int j, int q, int pass, float t) {
  float e = z[O_EP+2*pr(i, j)+q], k = e*e; if (pass > 0) k /= ab(z[O_LAM+2*i+q]-z[O_LAM+2*j+q])*e/t+0.01f; return mn(k, KCAP);
}
// normal equations; T = S (pass 0) or S sqrt(w), at offset ot
FN float gram(ARR z, int ot, int r, int s, int pass, float t) {
  float k = 0.0f; for (int v = 0; v < NC; v++) k = fmaf(z[ot+NC*r+v], z[ot+NC*s+v], k);
  int i = r/2, j = s/2, q = r%2; if (r == s) { for (int l = 0; l < N; l++) if (l != i) k += pen(z, i, l, q, pass, t); k += z[O_EPS+r]*z[O_EPS+r]+RIDGE*k+1e-30f; } else if (q == s%2) k -= pen(z, i, j, q, pass, t);
  return k;
}
FN float cholE(ARR z, int o, int i, int j) { float k = z[o+tri(i, j)]; for (int l = 0; l < j; l++) k = fmaf(-z[o+tri(i, l)], z[o+tri(j, l)], k); return i == j ? (k > 0.0f ? sqrtf(k) : -1.0f) : k/z[o+tri(j, j)]; }
FN void solve(ARR z, int o, int x) {
  for (int i = 0; i < NC; i++) { float k = z[x+i]; for (int l = 0; l < i; l++) k = fmaf(-z[o+tri(i, l)], z[x+l], k); z[x+i] = k/z[o+tri(i, i)]; }
  for (int i = NC-1; i >= 0; i--) { float k = z[x+i]; for (int l = NC-1; l > i; l--) k = fmaf(-z[o+tri(l, i)], z[x+l], k); z[x+i] = k/z[o+tri(i, i)]; }
}
FN float combG(ARR z, int x, int v) { float g = 0.0f; for (int r = 0; r < NC; r++) g = fmaf(z[x+r], z[O_S+NC*r+v], g); return g; }
FN float combV(ARR z, int x) { float g = 0.0f; for (int r = 0; r < NC; r++) g = fmaf(z[x+r], z[O_BB+r], g); return g; }
FN float combN(ARR z, int x) {
  float t = 0.0f; for (int r = 0; r < NC; r++) t += ab(z[x+r])*z[O_EPS+r];
  for (int i = 1; i < N; i++) for (int j = 0; j < i; j++) { int p = pr(i, j); for (int q = 0; q < 2; q++) t += ab(z[x+2*i+q]-z[x+2*j+q])*z[O_EP+2*p+q]; }
  return t < HUGE_ ? t*(1.0f+E)+1e-30f : 1e38f*10.0f;
}
// shrink variable k: G_k t_k = -val - (the other terms); 0 = no solution
FN int shrink(ARR z, int k) {
  int x = O_X+NC*k; for (int r = 0; r < NC; r++) z[x+r] = z[O_S+NC*r+k]; solve(z, O_L0, x);
  float val = combV(z, x), t = combN(z, x), gk = 0.0f; for (int v = 0; v < NC; v++) { float g = combG(z, x, v); if (v == k) gk = g; else t += ab(g); } t *= 1.0f+E;
  if (!(gk > 1e-6f) || !(gk < HUGE_) || !(ab(val) < HUGE_)) return 1;
  float c = z[O_CEN+k], a = z[O_RAD+k]*((-val-t)/gk), b = z[O_RAD+k]*((-val+t)/gk), e = E*(ab(c)+ab(a)+ab(b)); a = c+a-e; b = c+b+e;
  if (a > z[O_LO+k]) z[O_LO+k] = a; if (b < z[O_HI+k]) z[O_HI+k] = b; return z[O_LO+k] > z[O_HI+k] ? 0 : 1;
}
FN float score(ARR z, int c) {
  int i = c/2; float w = ab(z[O_G+c]);
  for (int j = 0; j < N; j++) if (j != i) { int p = pr(i, j); float t = z[O_RAD+2*i]+z[O_RAD+2*i+1]+z[O_RAD+2*j]+z[O_RAD+2*j+1]; for (int q = 0; q < 2; q++) w += WNOISE*ab(z[O_LAM+2*i+q]-z[O_LAM+2*j+q])*z[O_EP+2*p+q]*z[O_RAD+c]/t; }
  return w;
}
// the variable to bisect: after stage B the one that contributes most to the slack of the last multiplier test, otherwise a wide one, first of all of a body with a near neighbour. Returns its width
FN float choose(ARR z, IARR y, int scored) {
  float sum = 0.0f, best = -1.0f, wd = 0.0f; if (scored != 0) for (int c = 0; c < NC; c++) if (c != 1) sum += z[O_W+c];
  for (int c = 0; c < NC; c++) if (c != 1) {
    float x = z[O_HI+c]-z[O_LO+c], s = sum > 0.0f && sum < HUGE_ ? z[O_W+c]/sum+WWIDTH*x : x; if (scored == 0 && y[c/2] == 0) s *= WFAR; if (x < 1e-5f) s = 0.0f;
    if (s > best) { best = s; y[2*N] = c; wd = x; }
  }
  return wd;
}
