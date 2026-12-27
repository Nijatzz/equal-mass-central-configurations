# Statement and Lemmas 1 to 7

Working notes behind `verify/CC.java` and `verify/check.py`. The numbers of the lemmas are those used in the comments of the code; the README compares them with the paper.

A **central configuration** is an arrangement of point masses that can rotate rigidly about its centre of mass under gravity. For $n$ equal masses in the plane it can be moved and scaled in exactly one way so that

$$F_i(x)=x_i-\sum_{j\ne i}f(x_i-x_j)=0\quad(i=0,\dots,n-1),\qquad f(d)=d/|d|^3. \tag{1}$$

Two configurations count as the same if they differ by translation, scaling, rotation, reflection or relabelling. **List all of them, with proof.**

## The mathematics behind the kernel

Summing (1) gives $\sum x_i=0$. Taking $\sum x_i\cdot F_i=0$ gives $I:=\sum|x_i|^2=U:=\sum_{i<j}1/r_{ij}$, where $r_{ij}=|x_i-x_j|$.

**Lemma 1a (all configurations).** After a rotation, a reflection and a relabelling: $x_0=(R,0)$ with $R=\max|x_i|$, the $x$-coordinates of bodies $1,\dots,n-1$ do not decrease, and $y_{n-1}\ge0$. The unknowns are $u=(R,x_1,y_1,\dots,x_{n-1},y_{n-1})$, so $m=2n-1$. The equation $F_{0,y}=0$ follows from the others.

*Proof.* Turn a furthest body onto the positive $x$-axis and sort the others. Reflecting in the $x$-axis keeps the order and changes the sign of $y_{n-1}$. For the last claim, $\sum_i x_i\times F_i=0$ holds identically, because $(x_i-x_j)\times f(x_i-x_j)=0$. If all other components vanish, this reads $R\,F_{0,y}=0$. ∎

**Lemma 1b (mirror axis).** Put the axis on the $x$-axis. There are $a\equiv n\pmod 2$ bodies on it, sorted by $x$, and $(n-a)/2$ pairs $(x,\pm y)$ with $y\ge0$, sorted by $x$. That makes $m=n$ unknowns and $n$ equations. The case $a=n$ is the straight line. ∎

**Lemma 2 (size).** (i) $R^2\ge (n-1)/(2n^{1/3})$. (ii) Let $z_1>\dots>z_n$ with $z_{n+1-i}=-z_i$, let $Z_k=z_1+\dots+z_k$, and suppose $Z_k>B_k(z):=\sum_{i\le k<j}(z_i-z_j)^{-2}$ for $1\le k<n$. Then $R<z_1$.

*Proof.* (i) $\sum_{i<j}r_{ij}^2=nI$, since the centre of mass is 0. With $N=n(n-1)/2$ pairs, convexity of $t\mapsto t^{-1/2}$ gives $I=U\ge N^{3/2}(nI)^{-1/2}$, so $I\ge N n^{-1/3}$. Finally $R^2\ge I/n$.

(ii) Let $t_1\ge\dots\ge t_n$ be the projections of the bodies onto the direction of a furthest one, so $t_1=R$. Let $S_k=t_1+\dots+t_k$, so $S_n=0=Z_n$. Let $\theta=\max_{k<n}S_k/Z_k>0$, attained at $k$. From $S_{k\pm1}\le\theta Z_{k\pm1}$ and $S_k=\theta Z_k$ we get $t_k\ge\theta z_k>\theta z_{k+1}\ge t_{k+1}$. Add the equations of the first $k$ bodies: inner pairs cancel, and $S_k=\sum_{i\le k<j}(t_i-t_j)/r_{ij}^3\le B_k(t)$. Within each of the two blocks $\theta z$ majorises $t$. While the blocks stay apart, $B_k$ is a sum of one convex function applied to each coordinate of a block. So Karamata's inequality, applied to one block and then to the other, gives $B_k(t)\le B_k(\theta z)=\theta^{-2}B_k(z)<\theta^{-2}Z_k$. Hence $\theta^3<1$, and $R=S_1\le\theta Z_1<z_1$. ∎

The kernel takes for $z$ the straight-line configuration stretched by $10^{-6}$. `check.py` verifies the hypotheses in exact fractions. The comparison idea is from the preprint cited under Target B.

**Lemma 3 (range of a force).** $g(x,s)=x/(x^2+s)^{3/2}$ is odd in $x$. For $x\ge0$ it decreases in $s$, and in $x$ it increases up to $\sqrt{s/2}$ and then decreases, since $\partial_xg=(s-2x^2)/(x^2+s)^{5/2}$. So its extremes on a box are at explicit points. Each coordinate of $x_i$ must lie in the sum of the ranges of the forces on body $i$. ∎

**Lemma 4 (close bodies).** Let $C$ be any set of bodies, $c\in C$, and $e_i=\sum_{j\notin C}f(x_i-x_j)$. Then $\sum_{i\in C}(x_i-x_c)\cdot(x_i-e_i)=\sum_{\{i,j\}\subset C}1/r_{ij}$.

*Proof.* By (1), $x_i-e_i=\sum_{j\in C,\,j\ne i}f(x_i-x_j)$. The two terms of a pair add up to $(x_i-x_j)\cdot f(x_i-x_j)=1/r_{ij}$. ∎

A box is discarded if an upper bound of the left side is below a lower bound of the right side. $C$ runs over the groups of bodies joined by pairs that may be closer than $\sqrt{0.001}$, so no bound for a force inside $C$ is needed.

**Lemma 5 (multipliers).** Suppose that on the box $f_q(x_i-x_j)$, $q\in\{x,y\}$, lies within $\varepsilon_{ij,q}$ of a function linear in $u$. Then for all numbers $\lambda$ the sum $\sum\lambda_{i,q}F_{i,q}$ lies within $\sum_{i<j,q}|\lambda_{i,q}-\lambda_{j,q}|\,\varepsilon_{ij,q}$ of a function linear in $u$.

*Proof.* $f_q(x_i-x_j)$ enters $F_i$ with the sign $-$ and $F_j$ with the sign $+$. ∎

If the linear function stays further from 0 than the error on the whole box, there is no solution. Otherwise the same inequality, solved for one variable, may shrink the box. Any $\lambda$ is allowed, so how it is found (least squares, then reweighting) needs no proof.

**Lemma 6 (linear enclosure).** Let $\varphi$ be $C^2$ on a cell with sides $h_1,h_2$, and $\varphi^*$ its bilinear interpolant. Then $\varphi\ge\varphi^*-\frac{h_1^2}8\max(0,\sup\varphi_{xx})-\frac{h_2^2}8\max(0,\sup\varphi_{yy})$, and the same holds for $-\varphi$. Subtracting a linear function changes neither derivative. For $f_x$ the derivatives are $x(6x^2-9y^2)/r^7$ and $x(12y^2-3x^2)/r^7$, at most $6/r^4$ and $8\sqrt{4/15}/r^4<4.132/r^4$ in size.

*Proof.* Interpolate in one variable, then in the other. In one variable the error is $-\frac12\varphi''(\xi)(x-a)(b-x)$. ∎

**Lemma 7 (exactly one solution near a point).** Let $c$ be a point, $\rho>0$, $J=DF(c)$ for the square system (without $F_{0,y}$ in case 1a), and $\bar r_{ij}=r_{ij}(c)-4\rho>0$. For an equation $r$ of body $i$ put $q_r=\sum_j100\rho^2/\bar r_{ij}^4$. Suppose some matrix $Y$ satisfies $|(YF(c))_v|+\sum_r|Y_{vr}|q_r+\rho\sum_k|(1-YJ)_{vk}|<\rho$ for every $v$. Then the cube $|u-c|_\infty\le\rho$ contains exactly one zero of $F$.

*Proof.* Write $F(u)=F(c)+J(u-c)+Q(u)$. In the cube each coordinate of $x_i-x_j$ moves by at most $2\rho$. All second derivatives of $f$, pure or mixed, are at most $6/r^4$, so each first derivative changes by at most $2\cdot6\cdot2\rho/\bar r^4=24\rho/\bar r^4$. In the maximum norm $Q_r$ therefore has Lipschitz constant at most $\sum_j2\cdot24\rho\cdot2/\bar r_{ij}^4=\sum_j96\rho/\bar r_{ij}^4\le q_r/\rho$, and $Q(c)=0$. So $K(u)=u-YF(u)$ maps the cube into itself and is a contraction there: it has exactly one fixed point. $\|1-YJ\|<1$ makes $Y$ invertible, so the fixed points of $K$ are the zeros of $F$. ∎

**The search tree.** `step` only cuts away parts of a box that contain no solution. It answers EMPTY (no solution), SOLVED (the box lies in a cube of radius $10^{-7}$ that Lemma 7 proves to hold exactly one zero), or SPLIT (bisect one variable; both closed halves are searched). A box thinner than $10^{-11}$ in the chosen variable is reported as UNDECIDED, and `check.py` rejects any ledger that contains one. If the tree is complete, every configuration in normal form lies in one of the SOLVED cubes. By Lemma 1 the zero in each cube is a genuine configuration. So the cubes list every configuration at least once, and nothing else.

**Ledger.** Line `H n a cap`, then one line `E "path" boxes "next" | u… | u…` per entry. A path names a node: `0` is the lower and `1` the upper half of the variable that `step` chose. An entry works through the subtree of `path` depth first, lower half first, for at most `cap` boxes, and lists the centres of its SOLVED cubes. `next` is the first node not reached (`-` if none). Still open afterwards: `next`, and the `1`-siblings of its `0`-steps below `path`. The root is `""`.

**Which cubes are the same configuration.** `check.py` works in 50-digit arithmetic, separately from the kernel. For every SOLVED cube it proves again with Lemma 7 ($\rho=10^{-7}$) that the cube holds exactly one zero. Newton's method finds that zero, and Lemma 7 with $\rho=10^{-20}$ confirms it to 20 digits. Turned onto a furthest body, its error is still below $10^{-19}$. For the representative of a class, Lemma 7 with $\rho=10^{-12}$ shows that no other zero is within $10^{-12}$. So if a turned or reflected copy of another solution agrees with the representative to $10^{-15}$, it is the same configuration. Representatives of different classes must have sorted distance lists that differ by more than $10^{-11}$, otherwise the check fails. A configuration has a mirror axis exactly if a reflected and turned copy of it agrees with itself to $10^{-15}$.

**Rounding.** Java 17 arithmetic is strict IEEE double precision (unit roundoff $u=2^{-53}$), and `Math.sqrt` is correctly rounded. Every bound is moved outwards by at least $2^{-46}=128u$ times the sum of the magnitudes that went into it, which covers more than 60 operations each. The comments in `verify/CC.java` say what covers what.
