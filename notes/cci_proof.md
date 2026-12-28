# The second program `Cci.java`: search, lemmas and rounding

Working notes. `verify/Cci.java` and `out/independent/Cci.java` are the same file. The files in `out/neon/`, the file `out/review/cci_v2_review.md` and the first notes (`NOTES.md`) named below are not part of this folder. An earlier version of the program could leave a gap of about 3e-16 when it halved a box at the end of the search; the program and the results here are the corrected ones.

A second, independent search program: 8 boxes side by side in single precision, the end of the search in double precision. It needs about 8.3e9 boxes for n = 10, the older kernel (`core.inc`) 4.57e10.
Written by Claude (first notes: `out/independent/NOTES.md`). Two reviews: Claude (`out/review/cci_v2_review.md`, `out/review/cci/AUDIT.md`) and Neon (`out/neon/cci_review.md`, and of this text `out/neon/check10_review.md`). Neither found a way to lose a solution. Neon found one wrong argument and some missing steps in the first notes; they are corrected here and marked **[N]**.

Lemmas 1 to 7: `problem.md`. Lemmas 8, 10, 3': `notes/gpu_proof.md`. Lemmas 11, 12: `notes/gpu2_proof.md`. Same notation: f(d) = d/r^3, r = |d|, pair p = (i,j) with i > j, alpha_p = lambda_i - lambda_j, box with sides [lo_v, hi_v], centre c, half-widths h_v >= max(hi_v - c_v, c_v - lo_v), pi_p = c_i - c_j, M < r^2 for every pair (Lemma 8), K_p = the points of the pair rectangle with r^2 >= M.

## The search

1. **Start boxes.** One for every non-decreasing sequence of strips (Lemma 10), 5 strips, R between the bounds of Lemma 2. `check.py` checks the constants in fractions; `out/review/cci/roots.py` compared the start boxes for n = 3 to 10 with the list of all sequences.
2. **First stage** (`contract`). |x_i| <= R, order in the strips, reflection rule, centre of mass 0, distance at least sqrt(M), x_i = sum of the ranges of the forces (Lemma 3').
3. **Test** (`evaluate`). Lemma 12 for one choice of (lambda, beta). The maximum over K_p lies on its boundary (Lemma 11): edges by Lemma 16, arcs of the circle exactly. S > 0 discards the box.
4. **Optimiser** (`factor`, `update`, `score`). Only chooses (lambda, beta) and the side to halve. Lemma 12 holds for all numbers, so nothing has to be proved here. These functions do not write to boxes, rectangles, nodes or remainders.
5. **Cuts and halving.** A test that fails still cuts the box (`tighten`, Lemma 17). Then one side is divided at 0.49 (`choose`), and both closed parts are kept.
6. **End** (`Fin`). Boxes with all sides below 0.03 go to double precision: Newton steps with a remainder of second order in slanted boxes (Lemma 18), until the box is empty or lies in a cube of radius 1e-7 that holds exactly one zero (Lemma 7). Anything else is written down as UNDECIDED, and `check.py` rejects the ledger.
7. **Pieces and ledger.** The search down to a fixed depth gives the list of pieces, always the same one. The ledger has one line per piece: number, CRC of its box, counts, solutions as exact doubles. `check.py` makes the list again and demands every piece exactly once. The tree of a piece does not depend on threads or order, so it can be computed again and must give the same line.

**[N]** An alive box can have a pair rectangle that is empty (y0 > y1). Then it holds no solution, and any answer for it is right. Its numbers can become infinite or NaN. That does not touch the other seven boxes, because every operation works box by box. The only choices made for all eight boxes together, `near` or `far` and the number of nodes per edge, are right for each of them: `far` is taken only if the pair rectangle lies outside r^2 = 1.001 M in all eight boxes, and the remainder is computed for the number of nodes that is used.

## Lemma 16 (edges)

*Let d(x) = (x, Y), x in [s,t], w = t - s, r_s, r_t, r_n the distances at s, at t and the smallest one, all positive. Put W_0 = r_s^2, W_1 = r_s^2 + (2/3)ws, W_2 = r_t^2 - (2/3)wt, W_3 = r_t^2 and suppose W_k > 0. With e(d) = d/r and*

    x_0 = s,  x_1 = s + (w/3) r_s^2/W_1,  x_2 = t - (w/3) r_t^2/W_2,  x_3 = t,  D_k = (x_k, Y),
    E_0 = f(s),  E_1 = (e + (w/3)e')(s)/W_1,  E_2 = (e - (w/3)e')(t)/W_2,  E_3 = f(t):

    alpha.f(d) - beta.d <= max_k (alpha.E_k - beta.D_k) + (10/384) |alpha| w^4/r_n^6   on the whole piece.

*Proof.* With q = x^2/r^2 the fourth derivative of e along the line is

    e'''' = ( 15 x Y^2 (3Y^2 - 4x^2),  3Y (3Y^4 - 24 x^2 Y^2 + 8x^4) ) / r^9,
    100 - r^8 |e''''|^2 = 19 - 324q + 1890q^2 - 3060q^3 + 1575q^4
                        = 1575 (q^2 - 34q/35 + 17/200)^2 + (3807/28)q^2 - (639/10)q + 12193/1600 > 0,

because the last quadratic has a negative discriminant. So |e''''| <= 10/r^4. Let H be the cubic Hermite interpolant of e. Then |alpha.(e - H)| <= (10/384)|alpha| w^4/r_n^4. The functions r^2, x r^2, Y r^2 and alpha.H are cubic polynomials in x. From value and derivative at the ends, their Bernstein coefficients are W_k, x_k W_k, Y W_k and W_k alpha.E_k. So (alpha.H - beta.d r^2)/r^2 is a mean of the numbers alpha.E_k - beta.D_k with weights B_k(x) W_k >= 0, hence at most their maximum. What is missing is alpha.(e - H)/r^2 <= (10/384)|alpha| w^4/r_n^6. ∎

* **If w <= r_n, then W_1, W_2 >= (8/9) r_n^2.** For s >= 0, W_1 >= r_s^2. If s < 0 < t, then r_n = |Y| >= w and s^2 + (2/3)ws >= -w^2/9. If t <= 0, then W_1 = Y^2 + (|t| + w)(|t| + w/3) >= r_t^2. W_2 by symmetry.
* **Common nodes can be left out.** Two adjacent pieces of lengths w, w' meet at b. For each of the four polynomials value and derivative agree at b, so its value there is (w' c_2 + w c'_1)/(w + w'), where c_2 and c'_1 are the coefficients next to b on both sides. Hence the value of the pair function at b is a mean of its values at the two neighbouring inner nodes, with weights w' W_2 and w W'_1. **[N]** If w = w' = 0, both inner nodes are at b and have the same value. The largest remainder of all pieces of a pair is used for each of them.
* **[N] Pieces that are too long.** If w^2 > r_n^2, the remainder is set to 10^30. The ends of every edge part are nodes, and on an edge part -beta.d is largest at an end. So the pair function is at most (largest node value) + (1/M + 1/(M - 2^-20))|alpha| <= (largest node value) + 16|alpha| (an end on the circle can lie slightly inside it). This is covered if |alpha| > 0. If |alpha|^2 underflows to 0, then |alpha| < 2^-74 and the missing 16|alpha| is covered by the constant 10^-6 in S.
* An edge inside the circle is replaced by the corner farthest from the origin: more points never hurt a maximum. If that corner lies inside the circle too, K_p is empty.

**Arcs.** On r^2 = M the pair function is linear: gamma.d with gamma = alpha M^(-3/2) - beta. Its maximum on an arc is at sqrt(M) gamma/|gamma| if that point is on the arc, else at an end of the arc, and arc ends belong to the edge parts.

## Lemma 17 (cuts)

*Let S be a lower bound of lambda.c - sum u_p - sum h_v|g_v| (Lemma 12). Every solution x in the box satisfies g_v (x_v - c_v) <= -h_v|g_v| - S for every v.*

*Proof.* From the proof of Lemma 12, g.(x - c) <= -(lambda.c - sum u_p) <= -S - sum_w h_w|g_w|, and g_w (x_w - c_w) >= -h_w|g_w| for the others. ∎

**[N]** Because c_v - h_v <= lo_v and c_v + h_v >= hi_v, it follows that x_v <= lo_v - S/|g_v| if g_v > 0, and x_v >= hi_v + S/|g_v| if g_v < 0.

## Lemma 18 (end of the search)

*Let c be a point, Q an invertible matrix, J = DF(c) (F without F_{0,y}, unknowns without y_0 = 0). Let x = c + Qt be a solution with |t_k| <= T_k. Then for every row vector w (one entry per equation, a missing entry counts as 0) and every index v*

    t_v = -w.F(c) - sum_k ((wJQ)_k - delta_vk) t_k + sum_p a_p.R_p,   a_p = w_i - w_j,
    R_p = f(pi + eps) - f(pi) - Df(pi) eps,   eps = (Qt)_i - (Qt)_j,

*and |a.R_p - (1/2) H[eps,eps]| <= 4 |a| |eps|^3/(|pi| - |eps|)^5 with H = D^2(a.f)(pi), if |eps| < |pi|.*

*Proof.* 0 = w.F(x) = w.F(c) + wJQt - sum_p a_p.R_p, because F_i contains -f(x_i - x_j) and F_j contains +f(x_i - x_j). Along a line, with q = x^2/r^2,

    f''' = ( -24x^4 + 72x^2 Y^2 - 9Y^4,  xY (45Y^2 - 60x^2) ) / r^9,   576 - r^10 |f'''|^2 = 45 (1 - q)(11 + 2q + 35q^2) >= 0,

so |f'''| <= 24/r^5, and 24/3! = 4. ∎

* With |eps_x| <= A, |eps_y| <= B: (1/2)H[eps,eps] <= (1/2)(max(0,H_xx)A^2 + max(0,H_yy)B^2) + |H_xy|AB. A is the smaller one of sum_k |Q_ik - Q_jk| T_k and what the original box allows.
* The sum of these terms is bounded a second time as one quadratic form, so that terms of different pairs can cancel: with eps_p = B_p t and G = sum_p B_p^T H_p B_p, t^T G t lies between sum_k min(0,G_kk)T_k^2 - 2 sum_(k>l) |G_kl| T_k T_l and the same with max and +. The better bound is taken, and the interval for t_v is intersected with the old one.
* `step` uses three sets of rows w: Q^T J^(-1) (approximately, the error is in the second term), and the same with the smallest and with the two smallest singular values of J left out.
* If (|pi| + |eps|)^2 < M for a pair, the box holds no solution (Lemma 8).
* `clip`: a solution lies in the original box, so lo_j <= c_j + sum_k Q_jk t_k <= hi_j for every j. Solved for one t_k at a time, with the others bounded by T.
* A box inside the cube of a known solution is dropped: that cube holds only this one zero.
* **[N] Halving.** The direction with the largest T_k is halved. The new centres are c - Q_k T' and c + Q_k T', where T' is half of T_k, already enlarged by 10^-12. So the two halves only touch at t_k = 0, and rounding of the new centres can open a gap there (each centre moves by at most 2.1e-15; measured 3e-16 on each side). Nothing is lost, because before a half is used `clip` adds 10^-12 to every T_k. The only step before that, the comparison with the cubes of known solutions, has a margin of 10^-13. (The first notes said that the 10^-12 added while halving covers the gap. It does not.) Test: 268,075 boxes for n = 5, 7, 8, 9, 10 centred exactly at a known solution, none lost (`out/review/cci/Halves.java`).

## Rounding

Java float and double arithmetic is strict IEEE. Every vector instruction rounds each lane correctly, and nothing is fused unless the program says `fma`. u = 2^-24, E = 2^-17 = 128u, n <= 10. All coordinates are at most 3.2 (checked in `init`), differences at most 6.4. Every margin has an absolute part of at least 2^-21 (or 10^-6), so underflow never matters.

**First stage.** Disc: four operations on numbers below 16 lose at most 2^-19, margin 2^-17 under the root; then 2^-22, margin 2^-18; lower end of R: 14u, margin 64u **[N]**. Order and reflection: comparisons only. Centre of mass: 11 operations on sums below 32 lose at most 11 * 2^-20, margin 32 * 2^-20. Differences: 2 * 2^-22, margin 4 * 2^-22. Back to the coordinates: the same, because a new end only matters if it lies inside the old interval, so its size is at most 3.2 **[N]**. Distance cut: 3 * 2^-25, margin 64 * 2^-25. Force range `fhi`: everything is relative except M - s0. If s0 > 2M/3, the peak sqrt(s0/2) is larger than the root of that difference and hides it; otherwise its relative error is below 3u. The point t is then wrong by less than 3u relatively, x/r^3 has logarithmic derivatives of at most 2 in x and 3/2 in y^2, together less than 15u|f|; the sum of 9 forces adds less than 10u sum|f|. Margin 64u (1 + sum|f|).

**Rectangles and centre.** Rectangles as above, margin 2^-20. Half-widths: 2 * 2^-23, margin 4 * 2^-23. pi_p and the reference force F_ref are what is stored; pi_p differs from c_i - c_j by at most 4u.

**Circle on an edge.** g = sqrt(M - Y^2 - 2^-21) in floats; errors below 4u against 2^-21 = 8u, so g is below the true crossing and the edge parts are never too short.

**Nodes.** With r_s^2/W_1 <= 3 and w|s|/W_1 <= 3: 1/W_1 is wrong by at most 16u relatively, D by at most 221u (with the subtraction of the centre), E_1 and E_2 by at most 55u/r_n^2 as vectors, end nodes by 17u/r^2. (Neon's finer count gives 59u, 18u and 14u.)

**Pair maxima.** The four products of a node lose at most 4u (|alpha.dE| + |beta|.|dD|) with |dE| <= 1.2/r_n^2 + 1/pp, pp = max(M, |pi|^2), |dD| <= 12.8 per coordinate. Together at most 63u/r_n^2 + 6u/pp for the alpha part. rho contains 256u max(1/r^2 at the break points) >= 204u/r_n^2 (or 256u/M near the circle) and 128u/pp. |alpha| needs 4u and is rounded up by 16u. The constant 0.02606 is 10/384 * (1 + 11,800u); 20u are needed.

**Arcs.** gamma is wrong by at most 7.1u*size, size = |alpha|M^(-3/2) + |beta|_1. If |gamma| <= 2^-11 size, the value is always used. Else its direction is known to 2^-10, and the point is accepted within 2^-8 of the rectangle. **[N]** Exception: the code divides by |gamma| + 10^-20, which spoils the direction if |gamma| < 10^-16. An arc can then be missed only if size < 2^11 * 10^-16, and then all values of the pair function differ by less than 20 size < 10^-11; for 45 pairs this is covered by the constant 10^-6 in S. Value: at most 16u and 46u for the two parts of size, margin 256u.

**Sums.** S = sum_v lambda_v r0_v - sum_v h_v|g_v| - sum_p (top_p + rho_p|alpha_p|) - E*mag - 10^-6 with mag = sum_v |lambda_v|(|c_v| + h_v + sum|F_ref|) + sum_v h_v|g_v| + sum_p (|top_p| + rho_p|alpha_p| + 4|beta_p|_1). Needed: lambda part 9u + 40u + 9u + 3u = 61u; pairs 50u; h|g| 44u; all against 128u. beta part 221u + 51u + 58u = 330u against 512u. lambda and beta are clipped to [-10^6, 10^6], a NaN becomes -10^6; 45 * 10^30 * 2.9 * 10^6 < 3.4 * 10^38, so nothing overflows.

**Cuts.** |g_v| is reduced by 32u(|lambda_v| + sum|beta|), needed are 9u; the quotient gets 16u and 2^-20 more. **[N]** If the sign of g_v is doubtful, the divisor is 10^-20. A box with a solution has S <= -10^-6 (because of that constant), so the cut is 10^14 long and has no effect. If S > -10^-6, the box holds no solution and any cut is right.

**End (doubles, u = 2^-53).** W = 2^-46 = 128u. Values of F: at most 11u per force component and 9 additions, eF = 128u times the sum of the magnitudes. Entries of J: every entry of the 2x2 block of a pair is wrong by less than 12u*4/r^3, so a whole row by less than 58u(1 + sum 4/r^3) < eJ/2; the product JQ adds less than eJ/3, `2 eJ` is used. Products w.F and w.(JQ): 20 additions against 128u of the sum of the magnitudes. Second derivatives: 300u/r^4 against 5120u/r^4. Quadratic form: less than 480u(A^2 + B^2)/r^4 per pair and equation against 5120u. Q^T Q = 1 is checked to 1e-13 per entry, |T| <= 0.22: the first box is wrong by less than 5e-13 in t. A new centre moves t by less than 2.1e-15 **[N]**; a step has 19 of them (margin 1e-12 in `step`), `clip` at most 361 (7.6e-13, margin 1e-12 at its start). Every bound in `clip` is wrong by less than 5e-15, 1e-14 is added, then 1e-12 after the division by |Q_jk| >= 0.05. Lemma 7 (`unique`): 48 RHO^2/r^4 per pair is needed if lengths are Euclidean (|D^2 f| <= 6/r^4, |eps| <= 2 sqrt(2) RHO), 96 with the coarser estimate coordinate by coordinate, 100 is used.

Measured (`out/review/cci/Round.java`, n = 5 to 10, 3.75 million tests on about a million boxes, 553 million nodes, everything recomputed in double): positions of nodes 9.1u, forces 6.8u/r_n^2, sums 4.4u, circle 0.9u; less than 1.6% of the margins of S is used. First stage and cuts were never too tight. 12 planted errors were all noticed.

## What has to be trusted

This text, the Java machine, and its vector instructions. Tests of the last: complete search for n = 5, 33 pieces for n = 6 and 133 pieces for n = 10 without vector instructions (every lane computed one by one), and 332 pieces for n = 10 with array checks: always the same lines. `check.py` accepts only ledgers made with the settings for which all this was tested.
