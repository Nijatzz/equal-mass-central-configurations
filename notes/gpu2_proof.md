# Run 10 — the second GPU kernel (`src/gpu2`), 2026-12-24

Working notes. The logs `check_n8.log` and `check_n9.log` named below are not part of this folder. They were replaced by the complete checks `out/gpu/verify_n8.log` and `out/gpu/verify_n9_complete.log`.

Same problem, same strips (Lemma 10), same stage A and same pair rectangles as `notes/gpu_proof.md`; only the separation sweep is gone.
Stage B is new. It never shrinks a box. It answers "no solution", or it names a variable to halve and says which halves are still open.
About 15 times fewer boxes than `src/gpu` (n = 9: 2.5e9 against 3.66e10).

Notation: $f(d)=d/|d|^3$, box with centre $c$ and half-widths $h$ (outward rounded), pair $p=(i,j)$ with $i>j$, $\pi_p=c_i-c_j$, $D_p$ = rectangle that contains $x_i-x_j$, $m_p\le|x_i-x_j|^2$ proved by Lemmas 8 and 9, $K_p=D_p\cap\{|d|^2\ge m_p\}$. A maximum over the empty set is $-\infty$: if some $K_p$ is empty, the box holds no solution, and the code then returns a bound near $-10^{30}$.

## Lemma 11 (saddle)

*Let $\alpha\ne0$. The Hessian of $\alpha\cdot f$ is indefinite at every $d\ne0$. So the maximum of $\varphi(d)=\alpha\cdot f(d)-\beta\cdot d$ over a compact $K\not\ni0$ lies on the boundary of $K$.*

*Proof.* Turn the plane so that $d=(r,0)$ and $\alpha=(a,b)$. The Hessian is $r^{-4}\begin{pmatrix}6a&-3b\\-3b&-3a\end{pmatrix}$ with determinant $-(18a^2+9b^2)r^{-8}<0$. An interior maximum would need a negative semidefinite Hessian. (For $\alpha=0$ the function is linear and its maximum over $K$ is on the boundary too.) ∎

The boundary of $K_p$ consists of parts of the four edges of $D_p$ and of arcs of the circle $|d|^2=m_p$. On the circle $\varphi(d)=(\alpha m_p^{-3/2}-\beta)\cdot d$ is linear: at most $|\alpha m_p^{-3/2}-\beta|\sqrt{m_p}$ and at most its maximum over $D_p$ (`circle`). On an edge, say $d=(x,y)$ with $y$ fixed, only $|x|\ge\sqrt{m_p-y^2}$ counts: one or two intervals. There
$|\varphi''|\le|\alpha|\sqrt{45v^2-18v+9}\;r^{-4}\le3(1+v)|\alpha|r^{-4}$ with $v=x^2/r^2$, because $9(1+v)^2-(45v^2-18v+9)=36v(1-v)\ge0$. On a piece $[s,t]$ of length $w$: $\varphi\le\max(\varphi(s),\varphi(t))+\frac{w^2}8\max|\varphi''|$. Here $v$ is largest at the end with the larger $|x|$, and $r$ is smallest at the end with the smaller $|x|$, or at $x=0$ if the piece contains it (`edge`).

## Lemma 12 (the test)

*Let $\lambda\in\mathbb R^{2n}$ and $\beta_p\in\mathbb R^2$ be arbitrary, $\alpha_p=\lambda_i-\lambda_j$, $u_p\ge\max_{K_p}(\alpha_p\cdot f-\beta_p\cdot d)+\beta_p\cdot\pi_p$, and $g_i=\lambda_i-\sum_{j\ne i}\pm\beta_{ij}$ (plus sign if $i>j$). If $\lambda\cdot c-\sum_pu_p-\sum_vh_v|g_v|>0$, the box contains no solution.*

*Proof.* For a solution $x=c+\delta$: $0=\sum_i\lambda_i\cdot F_i(x)=\lambda\cdot x-\sum_p\alpha_p\cdot f(x_i-x_j)\ge\lambda\cdot c+\lambda\cdot\delta-\sum_p\bigl(u_p+\beta_p\cdot(\delta_i-\delta_j)\bigr)=\lambda\cdot c-\sum_pu_p+g\cdot\delta$. ∎

The choice of $\lambda$ (three weighted least-squares solves) and of $\beta$ (mean slopes, tilted along the concave part of the curvature towards the point where the bound is attained) is heuristic. Nothing about it has to be proved: the code clips $\lambda$ to $[-1,1]$ and $\beta$ to $[-10^6,10^6]$ with comparisons that also turn a NaN into a finite number, and starts from these floats.

## Lemma 13 (halves)

*Same $\lambda,\beta$. Restrict variable $v$ of body $i$ to $[a,b]$. The test holds for the smaller box with $u'_q\le u_q$ for the pairs $q\ni i$, computed on the smaller rectangles, and with $\min(g_va',g_vb')$ instead of $-h_v|g_v|$, where $[a',b']=[a,b]-c_v$. If a rectangle is empty, so is the half.* Same proof, with $\delta_v\in[a',b']$. ∎

A half that passes the test is not created. If both do, the box counts as empty.

## Rounding ($u=2^{-24}$, $E=128u$)

`rs(q)` approximates $q^{-1/2}$ with relative error at most $1.47u$: checked for every float in $[1,4)$; multiplying $q$ by 4 only shifts exponents. All arguments in the proof part are between $m/2\ge0.06$ and about 100, or are $|\alpha|^2$, $k$ and, in `circle`, $(a^2+b^2)m<10^{14}$, all with the floor $10^{-30}$.

* **`edge`, the interval.** `k` $\le(m-y^2(1+100u))(1+u)$ and `g` $<\sqrt{\texttt k}(1-250u)$, so `g` is below the exact crossing and every admissible $|x|\ge$ `g`. If `k` $\le10^{-30}$ the whole edge is used, and then $y^2\ge m(1-2E)$. All nodes have $r^2\ge m(1-5E)$, so no cut-off is needed.
* **Coverage.** The first node is the left end, the last one is set to the right end, and with two intervals the two inner ends are set exactly. Consecutive nodes are joined by segments, so the segments cover the interval whatever the rounding of the inner nodes is. `w` is the difference of the actual nodes.
* **Values at nodes.** $r^2$: $2u$; $r^{-3}$: $10u$; $\alpha\cdot d$: $2u$ of $|\alpha|r$; the fused subtraction of $\beta_xx$ is rounded once; $\alpha_p$ itself is a rounded difference: $u$. Together at most $18u|\alpha|/r^2+2u|\beta_xx|$.
* **Curvature term.** Its factors lose at most $31u$ and it carries $1+E$. Exception (Astra): for a piece shorter than about $10^{-19}$ the square $w^2$ can underflow to 0. The lost term is then below $10^{-36}$, while the allowance in the next line is above $10^{-22}$, because $|\alpha|$ is computed with the floor $10^{-15}$ and $r^2<66$.
* The result is raised by $E(|\alpha|\max r^{-2}+|\beta_x|\max|x|)$ over the nodes. ∎ (needed: less than $20u$)
* **`circle`.** Skipped only if $(1-E)\min|d|^2\ge m$ in floats, hence strictly in exact terms. Gradient error at most $10u(|\alpha|m^{-3/2}+|\beta|)$ per component, paired with the largest $|x|,|y|$ of the rectangle; raised by $E$ times that sum plus $E$ times the norm bound.
* **Sums.** The terms are added by 32 lanes and then in a binary tree, so every term passes through at most 12 additions. Before that each slope sum $g_v$ takes at most 9 signed additions. The allowance `mr` is $E\bigl(\sum_v|\lambda_v|(|c_v|+h_v)+\sum_p(|u_p|+|\beta_p|\cdot(|\pi_p|+h_i+h_j))\bigr)$; less than $40u$ of the same sum is needed (Neon counts $17u$, Astra at most $40u$).
* **Halves.** The improvements $u_q-u'_q\ge0$ may be large. Let $M$ be the sum in `mr`$/E$ and $\Delta=\sum(u_q-u_q')$. If the half contains a solution, its exact slack is $\le0$, so $\Delta\le|\lambda\cdot c|+\sum|u_p|+\sum h_v|g_v|\le M$, and all errors together are at most $80uM$ (Astra). A computed slack above $2EM=256uM$ is therefore impossible.

### Stage A and two helpers

`notes/gpu_proof.md` treats the differences, distances, force ranges and the tidal bound. The referee noticed on 25 December that five more steps were used without an argument. These are its proofs, checked by hand. $n\le10$; multiplying by $E$ is exact, because every endpoint is 0 or a multiple of $2^{-58}$, far above the underflow range.

* **Centre of mass** (`stageA`, first loop). In one direction let $S=\sum\max(|{\tt lo}|,|{\tt hi}|)$. `s0` and `s1` have at most 9 rounded additions, error below $9.1uS$; the stored `s` is at least $127uS$. A solution has $\sum x_i=0$, so $\sum{\tt lo}\le0\le\sum{\tt hi}$ and neither `s0 > s` nor `s1 < -s` can happen. The bound for one coordinate, minus the sum of the other upper ends, takes two more roundings; it is wrong by at most $12uS$ and is moved outwards by $2{\tt s}\ge254uS$. The sums belong to the box before the cuts, which is enough: it contains the solution.
* **Disc.** Let $R$ be the upper end of $x_0$, so $x_i^2+y_i^2\le R^2$. Then `R2` $\ge R^2(1+125u)$ and `y2` $\le y_i^2(1+u)+2^{-150}$, hence `R2-y2` $\ge x_i^2+124uR^2-2^{-150}>x_i^2$ before rounding. Difference, root and product lose at most $3u$, the factor $1+E$ gives back $128u$. The other direction is the same. `far` is at most $\max|x_i|\,(1+u)^3(1-128u)<x_0$ (the $2^{-150}$ does not matter, $x_0>1$), so the box is not discarded and `far` is a valid lower end of $x_0$.
* **Sum of the forces.** For one coordinate let $A=\sum_j\max(|l|,|h|)$. At most 8 rounded additions cost $8.1uA$, the last subtraction $1.1uA$; the allowance is above $127uA$. So the interval contains $x_i=\sum_jf(x_i-x_j)$.
* **`prep`.** Rounding is monotone, so the stored centre lies between the two ends. The distance to an end loses $u$, the product with $1+E$ another $u$, and $(1-u)^2(1+128u)>1$: the half-width reaches both ends.
* **`halfrect`.** One rounded subtraction $t$, wrong by at most $u|t|$, then moved outwards by $E|t|$ as in `dlo` and `dhi`. The result is intersected with the rectangle of the pair, which also contains $x_i-x_j$.

## Memory order on the GPU

The 32 lanes of a warp share the workspace of a box. Every slot that one lane writes and another reads, before or after, is separated by `__syncwarp()`. Shuffles are not enough: NVIDIA's guide says that they "do not imply a memory barrier". Astra found one place without it, between the last reads of a box and the loading of the next one. The kernel frozen as `final7` still has that gap, `final8`, the present code, does not. `final7` made the first run of n = 9 and parts 0 to 10 (of 64) of the first run of n = 10; `final8` made the other parts and both second runs. The two give the same counts and hashes for n = 6 and 8. What `final7` made was repeated with `final8` in the night of 25 December and is the same: n = 9 all 11 tables byte for byte and all 8,332 handover boxes, n = 10 parts 0 to 10 all 11 tables and all 13,014 handover boxes (the GPU writes these boxes in no fixed order, so they were compared as sets).

## Where to look in the code

`core.inc`, from "the proof" on: `circle`, `edge`, `side`, `halfrect`, `shift`, `size`, `half`. The sums are in `FC.node()` (`shell.java`) and `nodeB()` (`fast.cu`), after the comment "the proof". `m` comes from `model()`. The Java and the CUDA version give the same bits; the hash of every box includes the computed slack.

## Tests

| test | result |
|---|---|
| `FC pairs`: bound against the maximum over 5,000 sampled points per rectangle | 8.4 million rectangles, 0 too small |
| the same with planted errors (curvature constant 0, curvature constant 20% too small, no circle, crossing point 2% off) | all found (52,163 / 648 / 105,065 / 47,737 cases) |
| `FC fuzz`: boxes around all known solutions, n = 4, 5, 6, 8, 9; the solution must be in an open child | 1,272,100 boxes, 0 failures |
| complete trees | n = 5, 6, 7, 8, 9: 5, 9, 14, 20, 42 shapes |
| `FC cross`: random cells searched again with `verify/CC.java`, which knows none of the new rules | 6,943 cells of n = 7 and 1,416 of n = 8: no solution missing |
| CUDA against Java | n = 6 complete and 16 cells of n = 9: same bits |
| `check_gpu.py` with `KERNEL=src/gpu2`: two GPU runs with different cells, recount on the CPU | n = 6 (all cells), 7 (half of the cells), 8 (51,159 of 243,140 cells, 21% of the boxes), 9 (19,698 of 597,500 cells, 3.2% of the boxes): no difference; 9, 14, 20 and 42 shapes. Logs: `out/gpu/check_n8.log`, `check_n9.log` |
| `src/gpu/test_check_gpu.py`: `check_gpu.py` recomputes every cell of two small runs, n = 6 | the intact runs pass; the same fault planted in both runs (one cell two boxes short) is found |
