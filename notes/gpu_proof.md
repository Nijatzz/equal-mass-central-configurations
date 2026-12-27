# Run 10 — the GPU search for the complete list (2026-12-24)

`src/gpu/core.inc` supplies the pair tests and the Java reference arithmetic. `shell.java` drives the CPU reference. `gpu.py` selects either `shell.cu` or `fast.cu`. The latter also implements its own register-based multiplier sum and shrink. Review of the executed path therefore includes the selected CUDA shell and driver.
It is new code in single precision. `verify/CC.java` is unchanged and finishes the last small boxes in double precision.
Lemmas 1 to 7 are in `problem.md`. The new ones follow. In all of them $r_{ij}=|x_i-x_j|$ and $x$ solves (1).

## New lemmas

**Lemma 8 (minimum distance; Astra).** Let $z$ satisfy the hypotheses of Lemma 2(ii) and $P=Z_{\lfloor n/2\rfloor}$. Then $r_{ij}^2>1/P$ for every pair.

*Proof.* Lemma 2(ii) holds for the projections onto any direction, not only that of a furthest body: its proof uses only $r_{ij}\ge|t_i-t_j|$. So the sum $S_k$ of the $k$ largest projections is below $Z_k\le P$. Take the direction $e=(x_i-x_j)/r_{ij}$ and let $A$ be the bodies whose projection lies above the midpoint of those of $i$ and $j$. Add the equations of the bodies in $A$, projected on $e$. Forces inside $A$ cancel: $S_{|A|}=\sum_{a\in A,\,b\notin A}e\cdot(x_a-x_b)/r_{ab}^3$. Every term is $\ge0$, and the term of $(i,j)$ is $1/r_{ij}^2$. ∎

With separation enabled, `shell.java:9` sums the positive prefix with `nextUp` after each addition to get $P_{\rm up}$. It takes `nextDown` of $1/P_{\rm up}$, scales by $2^{20}$, floors and scales back. Thus the stored dyadic $s\le 1/P$ gives $r>0.4294$ for $n=8$ and $r>0.3956$ for $n=9$. Force ranges can use $s$ even when the pair's rectangular enclosure contains the origin. Such a rectangle can still set the `close` flag and affect the split. The kernel omits the group test of Lemma 4.

**Lemma 9 (tidal bound; Neon).** For a pair $i,j$ and another body $l$ let $\rho_l$ be the distance from $x_l$ to the segment $x_ix_j$. Then $r_{ij}^{-3}\le\frac12+\sum_{l\ne i,j}\rho_l^{-3}$.

*Proof.* Interpret $0^{-3}=+\infty$. If any $\rho_l=0$, the bound holds immediately. Otherwise every segment of integration avoids the origin. Set $v=x_i-x_j$, $r=|v|$ and $z_l(t)=x_j-x_l+tv$. Subtracting the two equations gives $v-2v/r^3=\sum_l\int_0^1 Df(z_l(t))v\,dt$. The least eigenvalue of $Df(z)=|z|^{-3}(I-3\hat z\hat z^T)$ is $-2|z|^{-3}$. Taking the dot product with $v$ gives $r^2-2/r\ge-2r^2\sum_l\rho_l^{-3}$. Divide by $2r^2$ and rearrange. ∎

*Use.* The segment lies in the rectangle enclosing its two endpoint boxes. The distance from that rectangle to the third box is a lower bound for $\rho_l$. If the closest point on the segment is an endpoint, $\rho_l^2\ge s$. For an interior foot the nearer end is at most $r_{ij}/2$ along the segment, so Pythagoras gives $\rho_l^2\ge s-r_{ij}^2/4$. Assuming $r_{ij}^2\le c$ gives the common lower bound $s-c/4$. If all the resulting lower bounds are positive, form an upper bound $K$ on $\tfrac12+\sum_l\rho_l^{-3}$ under this assumption. In either case $r_{ij}^2\ge\min(c,K^{-2/3})$. The code returns zero if any squared lower bound is below `0.01f`.

**Lemma 10 (coverage by strip labellings).** Cut $[-R_{\max},R_{\max}]$ into closed strips of $x$. Every configuration can be rotated, reflected and relabelled so that $x_0=(R,0)$ is a furthest body, the strips of the bodies $1,\dots,n-1$ do not decrease, bodies in the same strip are sorted by $y$, and $y_a+y_{n-1}\ge0$, where $a$ is the first body of the last strip in use. (So $y_{n-1}\ge0$, because $y_a\le y_{n-1}$.)

*Proof.* Turn a furthest body onto the positive $x$-axis, give each other body a strip that contains its $x$, and sort by strip, then by $y$. If $y_a+y_{n-1}<0$, reflect in the $x$-axis. The strips stay, the order inside each strip is reversed, and the new value of $y_a+y_{n-1}$ is minus the old one. ∎

One root per non-decreasing strip sequence suffices. A point on a strip boundary may belong to either strip. Tied furthest radii and tied heights can also give multiple representatives.

**Lemma 3' (range with a minimum distance).** On $\{x\in[x_0,x_1],\ y^2\in[s_0,s_1],\ x^2+y^2\ge m\}$ with $x_1\ge0$, put $q=\sqrt{\max(0,m-s_0)}$. If $x_1\le q$, then $x/r^3\le x_1m^{-3/2}$. Otherwise $x/r^3\le\max g(\cdot,s_0)$ over $[\max(x_0,0,q),x_1]$.

*Proof.* Assume $m>0$ and $0\le s_0\le s_1$. Negative $x$ contributes at most zero. If $0\le x\le q$ then $x/r^3\le x\,m^{-3/2}$. This gives the first bound when $x_1\le q$. If $x_1>q$ and this small-$x$ part is nonempty, it is bounded by $q\,m^{-3/2}=g(q,s_0)$ and $q$ is in the maximization interval. For $x\ge q$, monotonicity in $y^2$ gives $x/r^3\le g(x,s_0)$. Lemma 3 places the maximum at $\sqrt{s_0/2}$ clamped to that interval. ∎

For the other branch of `fhi`, $x_1<0$. Put $v=-x>0$. Then $-g(v,y^2)\le-g(v,s_1)$. Unimodality in $v$ puts the minimum of $g(v,s_1)$ at one of $-x_1,-x_0$. An upper bound follows by negating that minimum, even if the maximizing endpoint is infeasible. Oddness gives the lower bound used in `core.inc:85`.

A difference rectangle is cut the same way: if $|y|\le\sqrt u$ and $r^2\ge m>u$, then $|x|\ge\sqrt{m-u}$. If only one sign is possible, this moves one side of the rectangle, and of the two bodies' own ranges.

## Rounding in single precision

Use $u=2^{-24}$, $E=128u$, and the default `EM` and `EB` of $64u$ and $48u$. Java uses `Math.fma(float,float,float)` and a double square root of a float followed by a float cast. The CUDA flags in `gpu.py` request precise division and square root, disable implicit fusing and ask for subnormals to be preserved. **Correction (25 December 2026):** the last flag has no effect, because CuPy's `RawModule` appends `-ftz=true` by itself (`cupy/cuda/compiler.py`). So the searches on the graphics card rounded subnormal numbers to zero. The rounding analysis below holds for the Java version, which keeps them. The proof for $n=9$ is not affected: Java computed every box again and got the same counts and hashes. The following bounds concern $n\le10$ and the default search settings. The checker accepts overrides, including the two error margins, without validating those margins.

### Differences, pair distances and force ranges

For normal results `dlo` and `dhi` round the coordinate subtraction once and then move it outwards by $E$ times its magnitude. In `gap` the upper squared endpoint is inflated *before* subtraction from $m$. If the two terms nearly cancel, their binary32 difference is exact by Sterbenz's lemma. Otherwise the relative error of that subtraction is at most $u$. The two subsequent downward factors $1-E$ cover the multiplication and square root. If the squared endpoint underflows, its absolute error is at most $2^{-150}$, while $m\ge$ `RMIN2`. An error that small in $m-u_{\rm coord}$ is covered by the downward factors. `rect` retains both signs at equality.

A rounded subnormal square can exceed the exact square. A relative pad can also vanish. For example, take $x_0=x_1=2^{-149}$ and $s_0=s_1=(3/2)^2$. The exact force is positive. In a Java 17 call with the default $n=9$ minimum distance, `fhi` returned positive zero. This disproves a relative-error contract on arbitrary float rectangles. The actual search has additional input restrictions.

For example, at $n=8,9,10$ the reference root radii are below 3. After the `TINY` step (line 75) every endpoint is zero or has magnitude at least $10^{-10}$. All are multiples of $2^{-57}$. A nonzero difference rounded outwards at lines 22–23 therefore has magnitude at least $2^{-58}$. A positive `gap` is much larger. If the subtraction nearly cancels, the distinct binary32 operands near $m\ge0.13$ differ by more than $2^{-28}$. This rules out the example in the stage-A call. For the stage-B call, stage A can first intersect a coordinate with a force sum at line 91. For these radii the component denominators $t\sqrt t$ are below $2^{10}$. In the positive branch the larger of the unconstrained peak and the distance cutoff is at least $\sqrt{m/3}$ in exact arithmetic. Clamping it either selects a coordinate endpoint or retains that scale. Thus nonzero stage-A force bounds have magnitude above $2^{-70}$, including the final relative pad. They are multiples of $2^{-93}$, as are their sums. Multiplying the magnitude sum by $E$ gives a lattice of spacing $2^{-110}$ at line 90. Rounding a sum of such multiples preserves that lattice. Consequently the inputs to stage-B `dlo/dhi` are still multiples of $2^{-110}$. After outward rounding a nonzero endpoint has magnitude at least $2^{-111}$. A positive `gap` still exceeds this. These bounds exclude the same underflow example at the stage-B force calls. Individual squares of those endpoints can still underflow.

For normal force values, selecting the first branch of `fhi` always gives a valid analytic bound $x_1m^{-3/2}$ before rounding. In the other branch the subtraction defining $q$ is ill-conditioned only when $s_0$ is near $m$. For $s_0\ge3m/4$ the peak $\sqrt{s_0/2}$ exceeds $q$ by a strict margin, so $q$ drops out of the clamp. When $s_0<3m/4$, $m-s_0>m/4$ bounds amplification from the squared endpoint. The logarithmic derivatives of $g(v,s)$ for $v>0$ have magnitudes at most 2 in $v$ and $3/2$ in $s$. These bounds apply also when `fhi` takes the minimum of the two evaluations for a negative interval. In the close-to-zero squares the relevant denominator is bounded away from zero by the distance cutoff or, for the negative branch, by `rect`'s one-sign gap.

### Tidal arithmetic

At lines 42–45 the inflation of $c/4$ and downward factor on `base` enclose $m-c/4$ from below whenever it is positive. The distance between rectangles uses two outward differences, two squares and a sum before the downward factor. Only a squared bound at least `0.01f` enters the reciprocal. With at most eight outsiders, the square root, product, reciprocal and positive additions lose at most a factor $(1-u)^{12}$ in the lower direction for the computed positive sum relative to its exact value on the stored lower bounds. The final multiplication by $1+E$, including its rounding, more than restores that loss.

The argument $k$ passed to `icbrt` is in $[0.5,8002]$. Here is a one-sided bound on the approximation at line 39. In exact arithmetic the seed is $k^{-21/64}$, so $t=k^{1/3}y$ starts at $k^{1/192}$. The six square roots, two products and division perturb that seed by less than $12u$ relatively (each subsequent square root attenuates the preceding relative error). Hence $0.99<t<1.06$. One exact iteration gives $H(t)=t(4-t^3)/3$, whose maximum on that interval is 1 at $t=1$ and whose minimum exceeds 0.992. The three products forming $ky^3$ have relative error below $4u$. Their absolute contribution inside the subtraction from 4 is below $5u$ since $t^3<1.2$. Rounding that subtraction, the two outer products and the stored $1/3$ changes the normalized update by less than $32u$ in total. The interval is invariant, and the last iterate has $t\le1+32u$. The final factor $1-0.0005$, including rounding, brings it below 1. Squaring and multiplying by $1-E$ preserves the lower bound. Line 47 also clips it to the cap, as required by Lemma 9.

### Linear enclosure, multipliers and shrink

`encl` uses the geometric rectangular lower distance for interpolation. A tidal bound is established only at zeros. Substituting it as the denominator bound for second derivatives throughout a grid cell would invalidate Lemma 6. Lines 103 and 106–117 use `r2` for that purpose. Line 121 uses $m$ in the constant model. Both models cover admissible zeros, so choosing the smaller stored radius at line 126 is legitimate if each rounded enclosure holds. That is shown next.

**The pair model.** Let $D$ be the rectangle `d`, $\rho^2$ the exact minimum of $r^2$ on $D$, and
$M={\tt ir2}+|s_x|(|d_0|+|d_1|+|p_x|)+|s_y|(|d_2|+|d_3|+|p_y|)$, the exact value for the stored floats. For $n\le10$ all distances are below 6, so $M>0.02$, and an underflow (at most $2^{-149}$) never matters against $uM$.

*Claim.* If the linear model is selected, then $|f_q(d)-s_x(d_x-p_x)-s_y(d_y-p_y)-{\tt al}|\le{\tt ep}$ for every $d\in D$.

1. `r2` carries the factor $1-E$, so the stored `ir2`, `c4`, `k1` are at least $\rho^{-2},\rho^{-4},\rho^{-7}$. Also $m\ge{\tt r2}$ (line 102 takes the maximum with the same expression), so ${\tt im}\le{\tt ir2}\le M$.
2. `node` is nondecreasing in its index and hits both ends exactly. The stored nodes therefore cut $D$ into closed cells, and `e1`, `e2` (before squaring) are the largest stored gaps up to a relative error $u$.
3. At a node, $r^2$ has relative error at most $2.01u$, $r^{-3}$ at most $6.6u$, the product with the coordinate at most $7.6u$, and that term is at most $\rho^{-2}$. Each slope term has relative error at most $2.01u$. The two subtractions add $u$ times the magnitudes so far. The stored residual is within $9.7uM$ of the exact one, and its size is at most $M(1+10u)$.
4. In `cap7` the numerators $c_0,c_1$ are differences of two products of squares. Each has an error of at most $4u\,{\tt cm}$ even if the two terms cancel, since `cm` is the sum of both magnitudes (at least $3\rho^2\ge0.12$). Widening by $E\,{\tt cm}=128u\,{\tt cm}$ covers this. The largest corner product is then an upper bound for coordinate times numerator, and if it is not positive the second derivative has no positive part. Otherwise the factor $1+16E=1+2048u$ exceeds the few roundings in the products, in $h^2/8$ and in the final sum. So the stored corrections $Q_l,Q_h\ge0$ are at least those of Lemma 6.
5. The constant model has $|A_0|,|A_1|\le(1+150u){\tt im}$: in the positive branch of `fhi` the point used has $r^2\ge m(1-3u)$. In the negative branch the smaller of the two values belongs to a point with $r^2\ge m$, if the rectangle has an admissible point at all (otherwise the box has no zero and nothing is claimed). So $e\le1.0001\,{\tt im}\le1.0001M$. Selection means `el < e`, hence $h-l\le2.0003M$ for the stored values. As ${\tt lx}\le{\tt hx}$, this gives $Q_l+Q_h\le2.001M$ and $|l|,|h|\le3.02M$, so rounding `l` and `h` costs at most $3.1uM$ each. With 3, every residual on $D$ lies in $[l-12.8uM,\ h+12.8uM]$.
6. `al` is within $3.1uM$ of the middle of $[l,h]$. The two roundings of `el` cost at most $2.2uM$. Altogether $18.1uM$ is needed, and `EM*mg` $\ge63.9uM$ is there. ∎

For the constant model the same count gives at most $4u\,{\tt im}$, again against $64u\,{\tt im}$. In both cases $|{\tt al}|\le2.1M$, where $M={\tt im}$ for the constant model.

**No infinities.** `fhi` is finite for $m\ge$ `RMIN2`. If a slope overflows (possible only for an extremely thin rectangle), `mg` is infinite or NaN, `el < e` is false and the constant model is stored. A selected linear model has $64u\,{\tt mg}<e$, so its slope terms and node values are all finite.

**The rows.** Let $e,T,D$ denote the stored `e`, `t` and $|d_x|+|d_y|$ at lines 134–139. $T$ accumulates absolute off-diagonal entries.

* The signed sum for $b$ costs at most $\gamma_9(|c_r|+\sum|\mathrm{al}|)<20ue$, where $\gamma_j=ju/(1-ju)$ and the slack accounts for rounding $e$. Replacing the exact centre difference by stored $p$ in each pair costs at most $2ue$ over the row.
* For an admissible point write $\delta_i=x_i-c_i$ in one coordinate and let $[d_0,d_1]$ be the possibly clipped difference interval. Then $|\delta_i|\le |d_0|+|d_1|+|p|+|p-(c_i-c_j)|+|\delta_j|$. Multiply by the absolute pair slope. The first four terms are charged to the pair magnitude and the last to its off-diagonal coefficient, since $|\delta_j|\le{\rm rad}_j$. Sum over pairs and both coordinates. The identity coefficient adds at most $|lo_r|+|hi_r|$. Hence the error of up to nine diagonal subtractions evaluated at this point is below $10u(e+T)$, including the 1% slack and the positive accumulations. Rounding the radius products costs at most $2u(T+D)$.
* The subsequent FMA chains have length at most 20. Sum their errors for the constant and all columns, using $|t_v|\le1$. This costs at most $21u\sum_r|\lambda_r|(|b_r|+T_r+D_r)$, including rounding of $T_r$. Thus the total charge in each row is at most $u(32e+33T+23D+21|b|)$. Even after rounding the positive scale, `EB` supplies $48u(e+T+D+|b|)$. This calculation uses the actual displacement in the diagonal estimate. Bounding each diagonal summation error by the final diagonal alone would fail under cancellation.

`combN` has $p=2n+n(n-1)$ nonnegative terms, 90 for $n=9$ and 110 for $n=10$. An individual pair term loses at most one rounding in the multiplier difference, one in the product and $p$ in accumulation. The factor $(1+128u)(1-u)^{p+3}$ exceeds 1 through $p=110$, including rounding of the inflation. The $10^{-30}$ floor covers absolute subnormal accumulation errors in this sum. A subnormal difference of two floats is exact. The sum of $|G_v|$ in the calling code has a separate inflation after at most $2n$ further additions.

**Exceptional values in the tests.** `combN` returns a finite value only if its sum is below $10^{30}$; a NaN fails that comparison and gives infinity. In the finite case $|\lambda_r|\,{\tt eps}_r\le10^{30}$ for every row, and ${\tt eps}_r\ge47u(|b_r|+e_r+T_r+D_r)$. So every product in the FMA chains is below $4\cdot10^{35}$, and no chain can overflow or contain a NaN. In the infinite case the test `val > t*(1+E)` is false, and in `shrink` the two ends become $-\infty$ and $+\infty$ (or NaN), so neither comparison cuts anything. `shrink` also returns unchanged if `gk` or `val` is NaN or out of range.

For `shrink` write $V$ and $G_v$ for the stored dot products and $N$ for `combN`. Once their errors are charged, a zero satisfies $|V+G_k t_k|\le N+\sum_{v\ne k}|G_v|$. Lines 165–168 inflate this right-hand side, require a positive finite pivot above $10^{-6}$ and map the two endpoints back with the original centre and radius. This permits successive intersections even after earlier coordinates have shrunk. Each subtraction, division and radius product rounds once before the endpoint is added to the centre. The final $E(|c|+|a|+|b|)$ covers these errors even if $c+a$ cancels. Underflow is no issue: $t\ge47u\,g_k$ gives $|a|+|b|\ge94u\,{\rm rad}$ with ${\rm rad}\ge10^{-30}$, so this margin is above $10^{-41}$, while an underflow loses at most $2^{-149}<10^{-44}$.

A Java 17 sweep over all 117,051,393 binary32 arguments in $[0.5,8002]$ found $0.99850014<k\,\texttt{icbrt}(k)^3<0.99850144$ by binary64 evaluation. The reported `FC model` test evaluated 3.5 million sampled points for $n=5,6,8,9,10$. The largest error/bound ratio was 0.82 overall and 0.28 where rounding supplied more than half of the bound.

## How the search is organised

1. `FC cells` splits every root box (one per strip sequence) level by level until there are at least the wanted number of open boxes, the *cells*.
2. The GPU searches every cell completely. For each cell it records the number of boxes, the sum of a 32-bit hash of every box after its last test, and the number of boxes handed over.
3. A box is handed over when all widths are below 0.004 or the chosen variable is thinner than $10^{-4}$. `FC finish` completes these boxes with `verify/CC.java`'s `step` in double precision, without any order between bodies. The result is a list of cubes, each with exactly one zero (Lemma 7).
4. `check.py`'s `classify` identifies the zeros in 50-digit arithmetic.
5. `FC hands` recomputes the cells whose records report handovers and compares the multiset of returned boxes. `FC recount` samples other or overlapping cells within a time limit and compares their counts and hash sums.

`src/gpu/check_gpu.py n cells run1 run2 size seconds` checks a complete search that was made twice. It proves the range of $R$, the minimum distance and the list of root boxes in exact arithmetic. It makes the cells again, cuts every cell of more than `size` boxes into smaller ones (`FC refine`), and requires that the second GPU run, made on those, adds up to the first one in every single cell: boxes, hash sum, handovers. No cell of the second run may have more than $10^7$ boxes. Every cell with a handover is recomputed on the CPU and must return the same boxes bit for bit. Random other cells are recomputed for the given time, with a fresh seed each time; with `seconds` = 0 every cell is recomputed. The number of shapes with a mirror axis must be the one that `verify/check.py --symmetric n` proves. A mismatch, a skipped cell, an empty sample or an exception in a worker fails the check. (The gaps that Astra found in the first version of the checker are closed this way.)

What no run can show: both runs and the recount use the same exclusion arithmetic. Its correctness rests on the lemmas and on the rounding section above.

## Reported runs

| $n$ | strips | boxes | GPU time | cells recomputed | shapes |
|---|---|---|---|---|---|
| 5 | 8 | 29,358 | <1 s | all, 0 mismatches | 5 |
| 6 | 8 | 1,178,046 | <1 s | all, 0 mismatches | 9 |
| 8 | 8 | 1,234,012,033 | 165 s | 639 of 85,111, 0 mismatches | **20, 18 with a mirror axis** |
| 9 | 8 | 36,637,531,542 | 76 min | two runs equal in all 326,324 cells; the recount on the CPU was cut off by a shutdown | **42, 39 with a mirror axis** |

The complete check of $n=9$ was made with the second kernel instead (`notes/gpu2_proof.md`). It finds the same 42 shapes.

Coverage test (`fuzz`): known solutions for $n=4,5,6$ turned onto every furthest body, with 5, 8 and 12 strips. Each lies in some root box, and no random box around it was ever discarded or cut wrongly.
