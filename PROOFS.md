# Proof record

The proofs below use the equation numbers of the [article](paper.pdf). Section 7 and the end of Section 6 give the exact computational checks. The [question register](QUESTIONS.md) distinguishes these claims from the printed offline question. See the final section for attacks and small cases.

## 1. Model and answer

Let $W_1,\ldots,W_n$ be independent matrices of size $d$ from the Gaussian orthogonal ensemble (GOE). The entries on and above the diagonal are independent centered real Gaussians of variance $(1+\delta_{ij})/d$. The rule knows $d,n$. For each $k$, the sign $\sigma_k\in\{-1,1\}$ is measurable with respect to $W_1,\ldots,W_k$ and an independent random seed. Put

$$
 X_k=d^{-1}\sum_{i=1}^k \sigma_i W_i,\qquad
 R_{\rm end}=\|X_n\|_{\mathrm{op}},\qquad R_{\rm peak}=\max_{k\le n}\|X_k\|_{\mathrm{op}}.
$$

The operator norm is the largest absolute eigenvalue. We take $n/d^2\to a\in(0,\infty)$ as $d\to\infty$. A threshold $C$ means that below $C$ the probability of success tends to zero uniformly over online rules, and above $C$ some deterministic online rule succeeds with probability tending to one. Success at radius $r$ means that the selected cost is at most $r$. We leave equality open.

### The deterministic problem

Use increasing lists, allowing ties. For lists of length $m$ write
$\langle p,x\rangle =m^{-1}\sum_i p_i x_i$ and $|x|^2=\langle x,x\rangle$. Let $D_t(x)$ be the flow

$$
 \dot x_i=H_i(x)=\frac1m\sum_{j\ne i}\frac1{x_i-x_j}.\tag{1}
$$

At ties use continuous extension, justified below. Fix $B=2/\sqrt\pi$, integers $m,K\ge1$ and $h=a/K$. Start at $y_0=0$. In each of $K$ rounds choose an increasing $y_j$ with

$$
               |D_h(y_{j-1})-y_j|\le Bh .\tag{2}
$$

Write $V(m,K)$ for the minimum of $\|y_K\|_\infty$ for end or of $\max_j\|y_j\|_\infty$ for peak. Use the same objective throughout each formula. Section 2 gives an equivalent convex program.

### Theorem 1

The online thresholds $E(a)$ for end and $P(a)$ for peak are given, respectively, by

$$
 C(a)=\sup_{m,K\ge1}V(m,K),\qquad
 0\le C(a)-V(m,K)\le
 2\sqrt a\,\min\{1,(B\sqrt{mh})^{-1}\}+6\sqrt h .\tag{3}
$$

At each fixed radius below threshold the success probability is at most $\exp(-c d^2)$ for some $c>0$ and all sufficiently large $d$.

The formula specifies a real number to arbitrary accuracy. The grids in the error bound can be very large. The numerical separation below uses direct certificates on both sides.

### Theorem 2

Both functions are nondecreasing. As $a\to\infty$,

$$
 P(a)\longrightarrow L=\frac{\pi^{3/2}}{4\sqrt3},\qquad
 E(a)\longrightarrow E_\infty=\sup_{a>0}E(a).
$$

The endpoint threshold is $E_\infty$ also along every sequence $n/d^2\to\infty$. For the peak the displayed limit takes $d\to\infty$ first.

Section 7 gives the numerical bounds of Theorem 3. In the notation of [Kızıldağ and Li, 1 October 2026, PDF pp. 14–15](https://arxiv.org/pdf/2610.01591v1#page=15), multiply the normalized cost by $\sqrt a$. The greedy endpoint curve becomes

$$
 G(a)=\sqrt2\,r(2a),\qquad (r^2)'=1-\sqrt{8/\pi}\,r,\qquad r(0)=0 .\tag{4}
$$

## 2. Ordered points and a convex program

### Lemma 4

The flow (1) defines a contraction semigroup on increasing lists and is strict in order at every positive time. It satisfies

$$
 |D_t(x)|^2=|x|^2+(1-1/m)t,\quad
 |D_t(x)-D_s(x)|\le\sqrt{|t-s|},\quad
 \|D_t(0)\|_\infty\le2\sqrt t .
$$

**Proof.**
On strict lists $H$ is the normalized gradient of $m^{-2}\sum_{i<j}\log(x_j-x_i)$. Pairing the two contributions of each unordered pair gives $2\langle x,H(x)\rangle =1-1/m$. Thus the trajectory stays bounded on bounded intervals and the increasing log sum rules out collisions. Pairing again gives

$$
 \langle x-y,H(x)-H(y)\rangle \le0 ,\tag{5}
$$

since the reciprocal decreases on positive gaps. Differentiating squared distances gives contraction and hence a unique extension to ties by uniform approximation on compact time intervals. This preserves the semigroup law. For a minimum consecutive gap $g$ after rank $i$, the two direct terms give $2/(mg)$. The other distances are at least the corresponding multiples of $g$, so its derivative is at least

$$
 \frac1{mg}\left(2-\sum_{j=1}^{i-1}\frac1{j(j+1)}
                      -\sum_{j=1}^{m-i-1}\frac1{j(j+1)}\right)
 \ge\frac{2}{m^2g}.
$$

This holds almost everywhere for the minimum. Integrate for $g^2$ before taking limits. For $m=1$ the flow is constant. For sorted $x$ the pairing $\langle x,H(D_t(x))\rangle$ is nonnegative by pairing gaps. Differentiating $|D_t(x)-x|^2$ gives an upper bound of one on the derivative, proving the time estimate by the semigroup law.

For the last assertion let $p$ be the monic polynomial with roots $x_i$. The roots after time $t$ are those of

$$
 \sum_{j=0}^{\lfloor m/2\rfloor}\frac{(-t/(2m))^j}{j!}\,p^{(2j)} .\tag{6}
$$

Indeed the evolving product satisfies $\partial_t p=-p''/(2m)$ at every simple root by (1). The degree of the difference is less than $m$, so the identity holds everywhere. Solve it by the finite series and pass to ties. At zero initial data the resulting polynomial is the characteristic polynomial of the tridiagonal matrix with zero diagonal and successive off-diagonals $\sqrt{it/m}$, $1\le i<m$. Expansion by the last row gives leading minors satisfying $p_{i+1}=x p_i-(it/m)p_{i-1}$, agreeing with (6) applied to $x^{i+1}$ with denominator $2m$. The row sums in absolute value are bounded by $2\sqrt t$.

Write $x\prec y$ if every sum over the largest $j$ coordinates of $x$ is at most the corresponding sum for $y$, with equality for $j=m$. Equivalently $\langle p,x\rangle \le\langle p,y\rangle$ for every increasing $p$, by summation by parts and testing constants of both signs. For such a $p$,

$$
 \langle p,H(x)\rangle =\frac1{m^2}\sum_{i<j}\frac{p_j-p_i}{x_j-x_i}\tag{7}
$$

is convex on strictly ordered lists.

### Lemma 5

The map $D_t$ preserves $\prec$ and

$$
 D_t(\theta x+(1-\theta)y)\prec \theta D_t(x)+(1-\theta)D_t(y)
 \quad(0\le\theta\le1).
$$

**Proof.**
The symmetric matrix $J(x)=DH(x)$ has off-diagonal entries $1/(m(x_i-x_j)^2)$ and row sums zero. It is negative semidefinite by the sum of weighted squared differences. The linear evolution with generator $J$ preserves increasing vectors for any continuous strictly ordered background. At an adjacent tie of two entries of such a vector, the upper rank gives more weight to larger values and less to smaller ones, so the derivative of the gap is nonnegative. For a strict first-contact argument add $\varepsilon(1,\ldots,m)$ to the initial data and to the derivative, then send $\varepsilon$ to zero.

Suppose $w$ is continuous from time zero, strict and differentiable at positive times, and $\langle p,\dot w-H(w)\rangle \ge0$ for every increasing $p$. If $x\prec w(0)$, then $v(t)=D_t(x)\prec w(t)$. Indeed, on $[s,t]$, $s>0$, solve $\dot q=-J(v)q$ backwards from any increasing $q(t)=p$. The preceding argument applied in reverse time keeps $q$ increasing and $|q|\le |p|$. By the convex tangent inequality from (7),

$$
 \frac{\mathrm{d}}{\mathrm{d} r}\langle q(r),w(r)-v(r)\rangle
 \ge\langle q,H(w)-H(v)-J(v)(w-v)\rangle \ge0 .
$$

At $s$ the pairing has nonnegative lower limit as $s\downarrow0$ by continuity, boundedness of $q$ and initial majorization. Taking $w$ first a trajectory and then a convex combination of two trajectories gives both claims, using (7) for the combination.

### The convex formulation.

For increasing $u,y$ the distance from $u$ to the convex hull of permutations of $y$ is

$$
 \delta(u,y)=\max_{p\ \mathrm{increasing},\,|p|\le1}\langle p,u-y\rangle.\tag{8}
$$

The support function of the hull at $p$ is $\langle\operatorname{sort} p,y\rangle$ by rearrangement. Subtracting it from $\langle p,u\rangle$ and maximizing over the unit ball gives the distance, by testing the unit direction from a nearest point when outside. Sorting the test can only help. This also shows that the increasing lists in the hull are exactly those majorized by $y$.

Replace (2) by $\delta(D_h(y_{j-1}),y_j)\le Bh$. These are convex constraints by Lemma 5. They give the same value. Successively replace each target by a sorted nearest point in its original hull to the free output from the already replaced previous target. A sorted nearest point exists by rearrangement. The new free output is majorized by the old one, so (8) still allows the move. The new target is majorized by the old one and costs no more. The original constraints (2) give compact feasible sets since $|y_j|\le |y_{j-1}|+\sqrt h+Bh$. Thus the minimum exists. In particular paths can be mixed while averaging their budgets and costs as upper bounds. The free path $D_{jh}(0)$ spends zero and costs at most $2\sqrt a$.

For symmetric matrices use $\langle U,V\rangle =d^{-1}\operatorname{tr}(UV)$, with norm $|U|=\|U\|_F/\sqrt d$. Write $\lambda U$ for the increasing eigenvalues and $\mathcal K(y)$ for the convex hull of the orthogonal orbit of $\operatorname{diag}y$. Then

$$
 |\lambda U-\lambda V|\le |U-V|,\qquad
 \operatorname{dist}(U,\mathcal K(y))=\delta(\lambda U,y).\tag{9}
$$

Indeed the trace pairing is maximized by aligned eigenvectors. Squared change-of-basis entries form a doubly stochastic matrix, whose action cannot increase any upper sum since the weights are in $[0,1]$ and sum to the number of selected entries. Expand the square for the first claim and use the support argument for the second. In particular $U\in\mathcal K(y)$ exactly when $\lambda U\prec y$.

### Lemma 6

For any particle counts $m,d$,

$$
 V(d,K)\le V(m,K)+2\sqrt a\min\{1,(B\sqrt{mh})^{-1}\}.
$$

Consequently $\lim_{d\to\infty}V(d,K)=\sup_m V(m,K)$ for fixed $K$.

**Proof.**
View lists as step functions on $(0,1)$. Write $P_m$ for averaging on $m$ equal cells. It contracts the norm and preserves majorization, by integrated upper tails at the cell endpoints. Repetition $I$ to a common finer grid preserves it by linear interpolation. For $M$ divisible by $m$ we have

$$
 D_t(P_m u)\prec P_mD_t(u),\qquad
 |D_t(Ix)-I D_t(x)|^2\le t(1/m-1/M),\tag{10}
$$

where $u$ has $M$ entries and $x$ has $m$. For the first assertion test the derivative of the group means against increasing vectors. Interactions inside groups cancel. Between groups Jensen's inequality for reciprocals of positive gaps bounds the derivative below by the force on the means. Use the comparison proof above. For the second assertion differentiate half the squared distance for $t>0$. Across distinct groups the repeated coarse force is exactly the interaction between groups at the repeated positions. The contribution is nonpositive by (5) pair by pair. Inside a group each unordered pair contributes $1/M^2$ because the repeated positions coincide. Count the pairs and integrate from zero.

Take $M=md$. Transfer an $m$-path to $d$ by $P_d I$. The first inequality in (10) bounds each new free output in majorization by the averaged fine output. The second and contraction of averaging put this within $\sqrt{h/m}$ of the averaged coarse output. Hence (8) gives budget $Bh+\sqrt{h/m}$, with no cost increase. Mix in the free path in proportion $\sqrt{h/m}/(Bh+\sqrt{h/m})$ to restore the budget. This proves the estimate. Exchange $m,d$ and let $d$ grow to get the asserted limit.

### Evaluation.

For fixed $m,K$ one can grid the bounded lists above. Rounding sorted coordinates to mesh $\eta$ increases each distance by at most $2\eta$ by contraction, and changes the cost by at most $\eta$. Roots in (6) at positive times are simple and can be isolated by bisection using derivative interlacing. The distance in (8) can be computed by Euclidean projection onto a polytope with finitely many upper-sum constraints. Allowing an additional tolerance in the distance test causes a bounded error, since a budget excess $\varepsilon$ is removed by mixing in $\varepsilon/(Bh+\varepsilon)$ of the free path. We make no complexity claim in inverse accuracy.

## 3. What a sign can change in one block

Put $\Delta=d^{-2}$. An unsigned increment of $X$ has law $\sqrt\Delta\,G$ with $G$ a fresh GOE. In a Frobenius orthonormal basis its underlying matrix $G$ has independent $N(0,2/d)$ coordinates. Write $P_t f(U)=\mathbb E f(U+\sqrt t\,G)$, also for vector-valued functions.

### Two Gaussian estimates.

If $f$ is $L_0$-Lipschitz on standard Gaussian space and $g$ is standard Gaussian, then

$$
 \mathbb E\exp(\theta(f(g)-\mathbb E f(g)))\le\exp(\pi^2 L_0^2\theta^2/8).\tag{11}
$$

Subtract an independent copy by Jensen's inequality. Write the difference as the integral of the derivative along the quarter circle between the copies. At each angle the position and tangent are independent standard Gaussians. Jensen over the angle, followed by the Gaussian moment formula conditional on the position, proves (11) for smooth functions. Convolution and passage to the limit give the Lipschitz case.

For each $\eta>0$ we also have

$$
 \mathbb P(\|G\|_{\mathrm{op}}>2+\eta)\le 2\exp(-c_\eta d).\tag{12}
$$

On the unit sphere compare $v^\top Gv$ to $2g^\top v/\sqrt d$. The first process has increment variance $4(1-(v^\top w)^2)/d$, at most that of the second. To see the resulting expectation comparison, on a finite set take independent copies of the two processes, interpolate with coefficients $\sqrt{1-s},\sqrt s$ and use $\beta^{-1}\log\sum_i e^{\beta x_i}$ for the maximum. Differentiating the expectation and integrating by parts in the Gaussian coordinates gives $\beta/4$ times the expected sum over $i,j$ of the increment variance differences (second minus first) weighted by the products of the two normalized exponential weights. This follows from the Hessian $\beta(\operatorname{diag}p-pp^\top)$ for weights $p$. The derivative is nonnegative. Send $\beta\to\infty$ and then take dense nets, dominated by the Frobenius and Euclidean norms. Thus $\mathbb E\lambda_{\max}(G)\le 2\mathbb E\|g\|_2/\sqrt d\le2$. Apply (11) to the largest eigenvalues of $G$ and $-G$ with $L_0=\sqrt{2/d}$.

### Lemma 7

Uniformly in the starting matrix $U$ and time $t\ge0$,

$$
 \mathbb E|\lambda(U+\sqrt t\,G)-D_t(\lambda U)|^2\le 2t/d.
$$

**Proof.**
For a fixed sorted $y$, let $f_y(U)=|\lambda U-y|^2$. By alignment this is a normalized quadratic plus a constant minus the supremum of linear functions. At a simple spectrum $x$ the generator of $P_t$ is

$$
 \frac1d\Delta_F f_y
 =\frac1d\left(\sum_i\partial_{ii}f_y+
       \sum_{i<j}\frac{\partial_i f_y-\partial_j f_y}{x_i-x_j}\right)
 =\frac2d+2\langle x-y,H(x)\rangle.
$$

Here $\Delta_F$ is the ordinary Laplacian in Frobenius coordinates and the partial derivatives on the right act on eigenvalues. In an eigenbasis the off-diagonal direction with two entries $1/\sqrt2$ gives opposite eigenvalue second derivatives $1/(x_i-x_j)$ and $1/(x_j-x_i)$ by the two by two formula.

For $t>0$ the time derivative of $P_t f_y$ is at most the average of this generator. Indeed differentiate the Gaussian density and apply the heat equation to it. Move centered second differences of the density onto $f_y$ before taking limits. Gaussian decay justifies the limit on the density side. On the function side the second differences divided by the squared step are bounded above by those of the quadratic, so reverse Fatou applies. The random spectrum is simple almost surely since the discriminant is a nonzero polynomial. This argument needs no estimate on inverse random gaps at collisions.

Now take $y=D_t(\lambda U)$. The derivative from $y$ adds the expectation of $-2\langle x-y,H(y)\rangle$, justified locally for $t>0$ by Gaussian integrability and smoothness of $y$. By (5) the total derivative is at most $2/d$. Integrate from positive time, then pass to zero by continuity.

### Lemma 8

Let $U_i$ be the state $i$ inputs into a block of $\ell$ steps, with $t=\ell\Delta$ in a compact subinterval of $(0,\infty)$. For every $\varepsilon>0$ and all large $d$,

$$
 \mathbb P\bigl(|\lambda U_\ell-D_t(\lambda U_0)|>Bt+\varepsilon
          \mid\text{past}\bigr)\le e^{-c d^2}\tag{13}
$$

uniformly in the starting state and the online rule.

**Proof.**
Include the independent seed in the past. For *any* $|p|=1$ set $f_p(U)=\langle p,\lambda U\rangle$ and test at step $i$ with

$$
 M_i=P_{(\ell-i)\Delta} f_p(U_i).
$$

With $k=\ell-i+1$ inputs left before this step, the two possible next values are $P_{(k-1)\Delta}f_p(U_{i-1}\pm\sqrt\Delta\,G)$. Each has conditional expectation $M_{i-1}$. Whichever is selected, the absolute conditional drift is at most half the conditional expectation of their absolute difference.

Insert a common independent $G'$ for the remaining Gaussian noise and apply Jensen. The two arguments of $f_p$ are the ends of the arc

$$
 U_{i-1}+\sqrt{k\Delta}(G'\cos\beta+G\sin\beta),
 \qquad -\theta_k\le\beta\le\theta_k,\qquad \sin\theta_k=k^{-1/2},
 \quad 0<\theta_k\le\pi/2 .
$$

At each angle the tangent is an independent $\sqrt{k\Delta}$ times a GOE. At a simple spectrum the Frobenius gradient norm of $f_p$ is $\|p\|_2/d=1/\sqrt d$. Hence the expected absolute derivative is
$\sqrt{k\Delta}\sqrt{2/d}\,d^{-1/2}\sqrt{2/\pi}=B\sqrt{k\Delta}/d$.
Lipschitz continuity gives absolute continuity on the arc, and Fubini gives simplicity at almost every angle. The drift bound is therefore

$$
           B\Delta\,\theta_k/\sin\theta_k .\tag{14}
$$

Its sum is $Bt+o(1)$ by Cesàro convergence. The sign rule is the same for every $p$. As the conditional drift is linear in $p$, (14) bounds the norm of the vector drift itself. Equivalently one may first use a countable dense set of tests.

The chosen value need not be Lipschitz. Each candidate separately is $\sqrt{2\Delta}/d$-Lipschitz in standard Gaussian coordinates by (9). By (11), the selected value has tails about the candidates' common mean bounded by $4\exp(-c u^2d^2/\Delta)$ at deviation $u$. To center at its own mean, subtract a conditionally independent copy by Jensen. The difference is symmetric with tails at most $8\exp(-c' u^2d^2/\Delta)$. Integrating the tails bounds moments of order $2j$ by $8 j!(C\Delta/d^2)^j$. Expand the hyperbolic cosine and use $(2j)!\ge(j!)^2$ and $1+8(e^x-1)\le e^{8x}$ for $x\ge0$. This gives a conditional moment bound $\exp(C'\theta^2\Delta/d^2)$ for the centered increment.

Iterating and optimizing the exponential parameter yields scalar tails $2\exp(-c''u^2d^2/t)$ for the centered sum. A half-net of the normalized sphere has size at most $5^d$ by packing disjoint quarter balls. The vector norm is at most twice the largest absolute test on the net. A union bound thus controls the vector error at every fixed positive tolerance with exceptional probability at most $e^{-c d^2}$. Finally $P_t\lambda(U_0)$ differs from $D_t(\lambda U_0)$ in norm by at most $\sqrt{2t/d}$ by Lemma 7. This proves (13).

### The lower half of Theorem 1.

Split $n$ into $K$ blocks as equally as possible, $K$ fixed. Each duration tends to $h$. By Lemmas 4 and 8, except with probability at most $e^{-c d^2}$ the actual block-end spectra satisfy (2) with budget $Bh+\varepsilon$, for any fixed $\varepsilon>0$. On success at radius $R$ they have cost at most $R$ for the selected objective. Mixing with the free path would give

$$
 V(d,K)\le R+2\sqrt a\,\frac{\varepsilon}{Bh+\varepsilon}.
$$

If $R<C(a)$ choose $K$ with $\sup_m V(m,K)>R$, then $\varepsilon$ sufficiently small. Lemma 6 gives a contradiction for all large $d$. The peak includes the block ends, so the same argument covers that cost.

## 4. Paying for a move one block later

For fixed $K$ put $b=a/(K+1)$ and $\rho=\sqrt{b/h}$. Choose $0<\delta_0<\rho$. Take an optimal $d$-particle path at step $h$, mix in proportion $1-\rho+\delta_0$ of the free path and multiply every coordinate by $\rho$. The scaling law $D_{\rho^2 h}(\rho x)=\rho D_h(x)$ follows from (1). By convexity the resulting targets $y_0=0,\ldots,y_K$ satisfy

$$
 \delta(D_b(y_{j-1}),y_j)\le\rho(\rho-\delta_0)Bh
 =Bb-\rho\delta_0 Bh .\tag{15}
$$

The target cost is at most $V(d,K)+2\sqrt a(1-\rho+\delta_0)$.

### The online rule.

Divide the inputs as equally as possible into $K+1$ blocks numbered $0,\ldots,K$. Block $j$ starts at $X$. Project $X$ in Frobenius distance onto $\mathcal K(y_j)$, obtaining $Y$. Set $\ell=|X-Y|$. If $\ell=0$ use plus signs. Otherwise set $V=(X-Y)/\ell$. For the first

$$
       N=\min\{\text{block size},\lfloor \ell/(B\Delta)\rfloor\}
$$

inputs use $\sigma=-\operatorname{sign}\operatorname{tr}(VW)$, breaking ties arbitrarily. Use plus thereafter. The direction is fixed throughout the block. Block zero uses only plus signs. All targets are fixed in advance and projection onto the compact convex hull is continuous.

### Lemma 9

Conditionally on the block start, the states can be coupled to

$$
 X-B\Delta\min(i,N)V+Z_i+F_i
$$

after $i$ inputs, where $Z_i$ is an unsigned GOE walk, $\max_i\|F_i\|_F=o_{\mathbb P}(1)$ and $\max_i\|Z_i\|_{\mathrm{op}}\le 2\sqrt b+o_{\mathbb P}(1)$. For zero distance use $N=0$ and omit the drift.

**Proof.**
On the Frobenius unit axis $V/\sqrt d$ the active rule replaces a centered Gaussian of standard deviation $\sqrt{2\Delta/d}$ by its negative absolute value. Its mean in matrix form is $-B\Delta V$. The perpendicular component, independent and symmetric, has unchanged law after multiplication by the sign and stays independent of the folded coordinate. For $Z$ replace the folded coordinates on active steps by fresh independent original Gaussians. The remaining centered differences in that one axis form a martingale with terminal mean square $O(b/d)$. The $L^2$ maximal inequality bounds their maximum in Frobenius norm by $o_{\mathbb P}(1)$. Inactive increments can be shared. For each $i$ the unsigned perturbation is distributed as $\sqrt{i\Delta}\,G$. Use (12) and a union bound over $O(d^2)$ steps. These estimates are uniform in the projection.

### Why the time suffices.

Call a correction paid if $\ell$ is at most the block size times $B\Delta$. Block zero is paid. In a paid block the deterministic endpoint is within $B\Delta$ of $Y$ in normalized norm and within $\sqrt d\,B\Delta$ in operator norm. If $j<K$, Lemmas 7 and 4 put the endpoint spectrum within $o_{\mathbb P}(1)$ in normalized norm of $D_b(\lambda Y)$, using Lemma 9 and (9). Since $\lambda Y\prec y_j$, Lemma 5 and (15) put this last vector at distance at most $Bb-\rho\delta_0 Bh$ from the next target hull in list space. The next duration tends to $b$, so its correction is paid with probability tending to one. This induction has finitely many steps.

At the end of block $K$ the norm is at most $\|y_K\|_\infty+2\sqrt b+o_{\mathbb P}(1)$ by the actual matrix decomposition. For the peak, each block starts below the maximum target radius plus $2\sqrt b+o_{\mathbb P}(1)$. Within the block the deterministic part stays on the segment to $Y$, so the peak is at most the maximum target radius plus $4\sqrt b+o_{\mathbb P}(1)$. The normalized error in the induction was used only to decide whether a correction fits in time.

Let $W(K)=\sup_m V(m,K)$. Taking $\delta_0$ sufficiently small, we attain every radius above

$$
 W(K)+2\sqrt a(1-\rho)+4\sqrt b .
$$

By the lower half of Theorem 1 this expression is at least $C(a)$. It is at most $C(a)+6\sqrt h$, as $1-\rho\le1/\sqrt K$. Letting $K$ grow proves achievability for either cost. Lemma 6 now gives (3). This completes the proof of Theorem 1.

### Computing the rule.

One may use the transferred path of Lemma 6 with a small extra mixture of the free path, so the initial optimization can have size independent of $d$ at fixed accuracy. For projection, fit an increasing vector $v$ by least squares to $u-y$ where $u=\lambda X$. The residual belongs to the polar cone and is orthogonal to $v$, by the projection inequality and scaling. Thus $|v|=\delta(u,y)$. The vector $u-v$ stays sorted. Indeed, within a constant fitted block this is immediate. In each maximal block the residual sums to zero and its prefixes have nonnegative sums, since the fitted block can be moved slightly either way and any prefix slightly down. Across blocks the last residual is nonpositive and the next first residual is nonnegative. Hence $u-v=y+\text{residual}$ is sorted and majorized by $y$. Use it in the eigenbasis of $X$ to obtain $Y$. This describes an implementation in real arithmetic.

## 5. Long streams

Peak monotonicity follows by restricting a policy to an initial part. For the endpoint use a suffix of fixed scaled duration $a$ in a longer stream. Lemma 8 applies from the arbitrary starting state. For any realized path satisfying the enlarged constraints in the lower proof, reflect every list by reversing and negating, and average the two paths. Reflection commutes with the flow. The convex constraints and terminal cost are preserved as upper bounds. The new initial vector has mean zero, hence majorizes zero. Replacing just this vector by zero can only help the first constraint by Lemma 5. The lower proof therefore applies to the suffix. This proves monotonicity of $E$ and the lower bound $\sup_a E(a)$ along divergent ratios.

### Lemma 10

Suppose a piecewise continuously differentiable, strictly ordered path $x$ starts at a mean-zero list and satisfies $|H(x)-\dot x|\le B$ along each piece. Its terminal radius or maximum radius bounds $V(m,K)$ from above for every $K$ at that horizon.

**Proof.**
Compare $D_s(x(t))$ with $x(t+s)$. By (5), the derivative of half their squared distance is at most $B$ times the distance. Regularize the distance by adding $\varepsilon$ under its square root, integrate and let $\varepsilon$ decrease to zero. Thus the distance is at most $Bs$. Sample at the mesh times. For the first step use $0\prec x(0)$ and the convex formulation.

A construction for all sufficiently large $m$ suffices for $C(a)$ by Lemma 6, applied at each fixed $K$.

### The sharp peak limit.

For every strict list,

$$
 |H(x)|^2=\frac{2}{m^3}\sum_{i<j}(x_i-x_j)^{-2}.\tag{16}
$$

On expansion the mixed terms on three distinct points cancel since the cyclic sum of $1/((u-v)(u-w))$ vanishes. Set $q_i=(2i-1-m)/m$. If $x_i=f(q_i)$ with continuous derivative bounded below by a positive number, then

$$
 |H(x)|^2\longrightarrow
 \frac{\pi^2}{12}\int_{-1}^1\frac{\mathrm{d} u}{2 f'(u)^2}.\tag{17}
$$

For each lag $k=j-i$ the mean value theorem gives a Riemann sum with coefficient $1/(2k^2)$. Dominate by a constant times $k^{-2}$ and use $\sum k^{-2}=\pi^2/6$. For $u=Lq$ the finite sum is already at most $\pi^2/(12L^2)=B^2$. Holding $u$ fixed in Lemma 10 proves $P(a)\le L$.

For the reverse bound put $p=H(u)$, $c=|p|$, $J=DH(u)$. The entries of $p$ are differences of harmonic sums divided by $2L$, hence increasing, and $c\to B$. Since $Ju=-p$, the tangent inequality for (7) gives

$$
 \langle p,H(x)\rangle \ge 2c^2+\langle Jp,x\rangle,\qquad
 (Jp)_i=-\frac2{m^2}\sum_{j\ne i}(u_i-u_j)^{-3}.
$$

The second formula follows by differentiating (16) divided by two in normalized coordinates. Opposite terms cancel up to the nearer boundary. Thus $(Jp)_i$ has sign opposite $u_i$ or is zero, with magnitude $O(m/\min(i,m+1-i)^2)$ by the tail of the cubic series. Consequently the average of $|(Jp)_i|(L-|u_i|)$ is $O(\log(m)/m)$. Since $\langle Jp,u\rangle =-c^2$, we obtain

$$
      m^{-1}\sum_i |(Jp)_i|\longrightarrow B^2/L .
$$

Fix $m$ and take minimizing peak paths in (2) inside radius $R=P(a)$. During each free step the radius is at most $R+\sqrt{mh}$ by Lemma 4. Integrate the tangent bound, starting just after any collision and taking a limit. At a reset the pairing loses at most $Bch$. Sum over the path, bound the terminal pairing by $cR$ and let $K\to\infty$ to get

$$
 cR\ge a\left(2c^2-Rm^{-1}\sum_i |(Jp)_i|-Bc\right).
$$

Sending $m\to\infty$ gives

$$
                 \frac{L}{1+L/(aB)}\le P(a)\le L .\tag{18}
$$

### Endpoint from an arbitrary long prefix.

We prove

$$
 (1-1/(Ba))E_\infty\le E(a)\le E_\infty\le L\tag{19}
$$

and the simultaneous divergent-ratio assertion in Theorem 2. We already have $E(a)\le P(a)\le L$. Run Frobenius-greedy until a prescribed suffix remains. If $r=|X|$ and $r'$ is the next normalized Frobenius norm, then

$$
 \mathbb E[(r')^2\mid X]=r^2+\Delta(1+1/d-2Br).
$$

Indeed the new square includes the smaller of the two cross terms, with $\mathbb E|\operatorname{tr}(XG)|=Br$. Also $r'$ is the minimum of two norms, hence $\sqrt2\Delta$-Lipschitz in standard Gaussian coordinates. For $r\ge0.8$ and large $d$ the tangent bound for the square root gives $\mathbb E[r'\mid X]\le r-0.2\Delta$, and below this cutoff the conditional mean is at most $0.81$. Apply (11) at $\theta=c/\Delta$ for small fixed $c>0$. Above the cutoff the conditional exponential moment is at most $e^{\theta r}$ times $q=\exp(-0.2c+\pi^2c^2/4)<1$. Below it the moment is at most $\exp(0.81\theta+\pi^2c^2/4)$. Iteration bounds the unconditional moment at any deterministic prefix length by
$1+\exp(0.81\theta+\pi^2c^2/4)/(1-q)$. Thus $\mathbb P(r>1)=o(1)$ uniformly in that length.

Fix $Ba>1$ and $0<\gamma<1-1/(Ba)$. Use a suffix of duration tending to $a$, with $K+1$ blocks and $b=a/(K+1)$. Choose $K$ large enough that $KbB(1-\gamma)>1$. Scale an optimal $K$-step $d$-path for duration $\gamma^2 Kb$ by $1/\gamma$. Its new step is $b$, budget $\gamma Bb$, and terminal cost at most $E(a)/\gamma$ by monotonicity. Run the rule of Section 4 even when the cap binds. For distances $\ell_j$ to the scheduled hull at block starts, we have

$$
 \ell_{j+1}\le(\ell_j-Bb)_++\gamma Bb+o_{\mathbb P}(1).
$$

Indeed use the same unsigned noise from Lemma 9 for the actual start after deterministic motion and for the projection. Their normalized distance is at most the unpaid part plus rounding and a vanishing error. Apply Lemma 7 to the projected start and use the target constraint. This argument is uniform even if an eigenvalue of the starting matrix is large.

From $\ell_0\le1$ with high probability, iteration gives
$\ell_K\le\max\{\gamma Bb,1-KbB(1-\gamma)\}+o_{\mathbb P}(1)$.
Both terms in the maximum are strictly below $Bb$. Thus the final block pays in full and the terminal radius is at most $E(a)/\gamma+2\sqrt b+o_{\mathbb P}(1)$. Let $K$ grow and $\gamma$ increase to $1-1/(Ba)$. The suffix lower bound forces (19). Taking $a$ sufficiently large proves achievability above $E_\infty$ for every divergent ratio, completing Theorem 2.

### Small margins.

For either cost in units of $\sqrt n$ the threshold is $C(a)/\sqrt a$. On each bounded positive range of $a$ this is bounded away from zero. Near zero use $V(2,1)\ge\sqrt{a/2}-Ba$ from the free pair, then use monotonicity. For large $a$ it lies between $(C_\infty-\varepsilon)/\sqrt a$ and $C_\infty/\sqrt a$. Thus for any fixed $0<c<C_\infty^2<c'$ and all sufficiently small margins $\kappa$, every fixed $a\le c/\kappa^2$ fails and every fixed $a\ge c'/\kappa^2$ permits success, with the dimension limit first. This proves the coefficient comparison in Section 1 without assuming a unique crossing at fixed margin.

## 6. Upper certificates by moving spectra

The endpoint can be reduced by changing shape near the end. Holding a linearly spaced list gives the sharp limiting peak. For a smaller terminal radius we start with more space near the outer ranks, then compress those ranks as time runs out. For example the holding path below starts with outer radius above $0.87$ and finishes below $0.745$.

Let $f,g$ be odd polynomials with positive derivative on $[-1,1]$, joined by linear interpolation in time $\tau>0$. Evaluate each intermediate polynomial on the grid $q$ from Section 5. Write $\mathbb A$ for averaging over one or two independent uniform points on $[-1,1]$, according to the integrand. Define

$$
 d_f(u,v)=\frac{f(u)-f(v)}{u-v},\qquad
 A_f=\frac{\pi^2}{12}\mathbb A\frac{1}{f'(u)^2}
$$

using $f'$ on the diagonal.

### Proposition 11

An upper bound on the limsup, as $m\to\infty$, of the maximum squared cost $|H(x)-\dot x|^2$ along this segment is

$$
 \max(A_f,A_g)+\frac{\mathbb A(g-f)^2}{\tau^2}
                    +\frac{\mathbb A(d_f/d_g)-1}{\tau}.\tag{20}
$$

**Proof.**
The force square is convex along the segment by (16) and its endpoint values converge by (17). The velocity $v$ is constant and its squared norm converges to the middle term. By (5), $\langle H(x),v\rangle$ is smallest at the right end. There the cross term $-2\langle H(x),v\rangle$ is the sum over ordered unequal pairs of $(d_f/d_g-1)/(m^2\tau)$ by (7), which also holds for unsorted tests. The integrand is continuous and the diagonal has vanishing weight.

Each row of an upper path file in `certificates/` gives time followed by the coefficients of $u,u^3,\ldots$, all in units of $10^{-14}$. Every segment bound is below $1.27323<4/\pi$. The first $A_f$ in `hold` is also below this budget, so one may wait at that shape before starting or use just a suffix. The initial mean is always zero by symmetry. Strict slack and finitely many knots give the hypotheses of Lemma 10 for all sufficiently large $m$. For peak take the largest knot value at 1, since the shapes are odd, increasing and interpolated linearly.

### How to check the integrals

We give details so the certificate does not depend on a library for quadrature. The squared velocity integral uses polynomial moments $\mathbb A u^{2j}=1/(2j+1)$. For the other two integrals put $\rho=23/20$. On the filled ellipse with boundary $z=(w+w^{-1})/2$, $|w|=\rho$, every knot satisfies

$$
                    \Re f'(z)>1/20,\qquad |f'(z)|<6 .\tag{21}
$$

To test this, expand $f'((w+w^{-1})/2)$ as $c_0+\sum_{k>0}c_k(w^k+w^{-k})$ by the binomial theorem. For the absolute bound sum absolute coefficients weighted by the corresponding powers of $\rho$. For the lower bound subtract $1/20$ from the real part on the boundary. This is a polynomial in $\cos(\arg w)$ with terms $c_k(\rho^k+\rho^{-k})T_k$ for $k>0$, where $T_k(\cos t)=\cos(kt)$. It is even. Check positivity on $[0,1]$ by Bernstein coefficients. For power coefficients $a_j$ up to degree $n$ these are $\sum_{j\le i}a_j\binom{i}{j}/\binom{n}{j}$, by expanding in the basis $\binom ni x^i(1-x)^{n-i}$. Subdivide at midpoints by repeated adjacent averages until the coefficients are positive. The two outer edges of this triangle give the coefficients on the two halves by the binomial theorem. The minimum principle and maximum modulus give (21) throughout the ellipse.

Divided differences obey the same bounds by integrating the derivative on a segment. Hence $1/(f')^2$ and $d_f/d_g$ are holomorphic in each variable separately with absolute bounds 400 and 120. Use the positive symmetric rule in `rule.txt`, giving the 72 positive nodes and their individual weights in units of $10^{-24}$. Check total weight one. Let $\delta_j$ be the absolute error for $T_j$, evaluated by the recurrence $T_{j+1}=2uT_j-T_{j-1}$ with $T_0=1,T_1=u$. Its uniform mean is zero for odd $j$ and $1/(1-j^2)$ for even $j$ by cosine substitution. The exact check is

$$
       2\sum_{j=1}^{284}\delta_j+\frac{4\rho^{-284}}{\rho-1}
                          <2\cdot10^{-16}.
$$

This bounds the error per unit function bound. Indeed the Chebyshev coefficients of positive degree are bounded by $2\rho^{-j}$ for unit bound by the Laurent coefficient formula, and $\delta_j\le2$. For the square telescope one variable at a time, doubling the allowance.

Floor values and derivatives at scale $10^{24}$. For ratios of positive differences add one unit to the numerator and subtract one from the denominator, checking positivity. On the diagonal use an upper numerator derivative and lower denominator derivative. For inverse squares use the lower derivative. Round quotients upwards. The remaining operations are rational. We use $3.1415926<\pi<3.1415927$, certified by successive alternating sums for $16\arctan(1/5)-4\arctan(1/239)=\pi$ (tangent addition).

### When greedy loses.

The terminal optimum is strictly better than greedy for $a\ge0.40$, and the peak optimum is strictly better for $a\ge0.58$. In (4) put $u=2G/\sqrt\pi$. Integrating gives $a=(\pi/8)\sum_{j\ge2}u^j/j$. At $u=0.841,0.907$ this is less than $0.40,0.58$ respectively, while $G$ exceeds $0.744629,0.803719$ respectively. Sum through 100 and bound the tail by $u^{101}/(101(1-u))$. For the second comparison use $L<0.803719$ and the fact that greedy's peak includes its endpoint.


## 7. Lower witnesses and separation


Use $2m$ particles with nearest-point resets as in the article. Along every free piece the squared norm grows at rate at most one. The norm through time $a\le3$ is at most $\sqrt a+Ba<6$ by induction, since adding a coordinate $\sqrt h$ to a vector contracts differences of radii. Pair the particles with their reflections. Let $X_i$ be half the upper coordinate minus half its opposite in increasing order for $1\le i\le m$. Then $\|X\|_2\le6\sqrt m$. For increasing nonnegative $w$, test with $w\cdot X$, the normalized pairing with the odd extension of $mw$. Convexity bounds the force pairing below by the one on the reflected average.

Sum over $l=e_i-e_j,e_i+e_j$ for $i>j$ and over $2e_i$ with half weight, writing a star for this convention. Grouping the positive and negative ranks gives the force bound

$$
 w\cdot\dot X \ge (2m)^{-1}\sum_l^* (l\cdot w)/(l\cdot X).\tag{22}
$$

The half weight accounts for the single opposite particle. Read rows backwards in physical time. Start at zero, adding a unit terminal price to the last coordinate only for end. On each row of duration $h$ let the test go linearly from $x$ to $z$ backwards. Charge peak price $b$ uniformly, with $b=0$ for end after applying the atom. For strictly positive increasing reference $y$ set

$$
 A=l\cdot x,\quad D=l\cdot z,\quad g=l\cdot y,\qquad
 F_l=(A+D)/(2g^2),\qquad
 r=z-x-be_m+\frac h{2m}\sum_l^* F_l l .
$$

In forward time the derivative of the test contributes the flux with positive sign, minus price and residual divided by $h$. By AM–GM the sum of each force and flux term before the common factor is at least $2\sqrt{(l\cdot w)F_l}$. Its time average is at least

$$
 G_l=\frac{A+D}{g}\left(1-\frac{(A-D)^2}{16(A+D)^2}\right)
$$

with value zero when $A+D=0$. The average of $\sqrt{1+u s}$ on $[-1,1]$ is at least $1-u^2/16$ for $|u|\le1$. In its binomial expansion all even coefficients after the constant are negative. Their loss is bounded by $u^2$ times the loss at 1, by monotone convergence of the loss and continuity. That loss is $1-2\sqrt2/3<1/16$.

Integrate on free pieces, taking limits at ties. Take meshes dividing all the row times. Subtract at resets at most $B$ times the mesh times $\sqrt m\|w\|_2$, charging the terminal atom after the last reset. This sum converges to an integral bounded above by the sum of row RMS estimates. In a peak row the radius exceeds the game peak by at most $\sqrt{2m\,\mathrm{mesh}}$ during free motion, by the time modulus. This error vanishes for fixed $m$. The initial test pairs with zero and prices total one. The residual loss is at most $6\sqrt{m}\|r\|_1$ by the bound for $X$. Hence the threshold dominates the sum of

$$
 \frac h{2m}\sum_l^*G_l
 -1.12838\,h\sqrt{m(\|x\|_2^2+x\cdot z+\|z\|_2^2)/3}
 -108\|r\|_1 .\tag{23}
$$

Here $6\sqrt m\le108$. The reference and test data can be arbitrary within the ordering checks. No ODE accuracy is assumed.

### Integer implementation

Use $T=10^{12},Q=10^{14},Y=10^{13}$. Each row contains $Th,Qb$, then $Yy,Qz$, with the end atom recorded as the first price. Floor $QG_l$. For the diagonal, halving all three inputs $A,D,g$ leaves the gain unchanged. Take twice the starred sum of these floors. In the divergence each flux is floored at scale $2Q$. For the diagonal the half weight cancels the factor two in $l$. Each coordinate has less than $2m$ units of uncertainty, so at scale $4mTQ$ add $2m(Th)$ per coordinate after taking absolute values. Integer square root of the floored squared cost plus one rounds the RMS charge upwards at scale $Q$. The final division rounds down.

The checks returned 736664, 745642, 775382 and 738991 millionths for the peak at 1, 23/20 and 2 and the endpoint at 3, respectively.

All squared budgets are below 1.27323. The finite paths reach 0.729881 at 1 and 0.735411 at 23/20. The holding path reaches 0.744629 at any horizon, by taking a suffix or waiting at the first shape. Thus on $[1,23/20]$ the uniform end bound 0.735411 lies below the peak lower bound 0.736664 at 1, and on $[23/20,\infty)$ 0.744629 lies below 0.745642. This uses monotonicity of both thresholds.

### Changing the durations and bounding the curves

Multiply the duration of any lower row by $s^2$ and its reference by $s>0$, leaving the tests and total price unchanged. The residual is unchanged since every flux scales by $s^{-2}$. If the verified gain and RMS charge of that row were $G,C$, the new bound uses $sG-s^2 C$, where the original rounding directions are preserved. The program finds rational factors by bisection, checks positivity and the new total duration, and pays all residuals. Only feasibility matters. A shorter total is sufficient by monotonicity. Each row value is concave as a function of $s^2$. Interpolating two feasible lists of squared factors proves the straight lower chords in the figure. For irrational factors approach from below with rationals and use continuity of this expression. At either switch both witnesses certify the switching value.

For the peak upper paths, take the largest of the knot radii because interpolation is linear and every shape is increasing and odd. The exact caps at 1, 1.5 and 2.25 are 0.750162, 0.774012 and 0.788457 respectively, rounded up. The figure uses monotonicity to extend each upper bound to the left.

### Theorem 3 and the numerical record

The following integer lower bounds are in millionths. The common endpoints at 1.15 and 1.50 are certified by both neighboring peak tables. Use e300 for end, and p100, p115, p200 in that order for the peak. The digits in these names give the original horizons in hundredths.

| Ratio | End | Peak |
|---:|---:|---:|
| 1 | 719531 | 736938 |
| 1.15 | 726014 | 746707 |
| 1.25 | 729094 | 751809 |
| 1.50 | 734014 | 759017 |
| 1.75 | 736570 | 769445 |
| 2 | 737904 | 775595 |
| 2.25 | 738600 | 779073 |
| 2.50 | 738960 | 780925 |
| 2.75 | 739143 | 781797 |
| 3 | 739230 | 782057 |

To reproduce the substitutions, take each row gain rounded down and charge rounded up as above. With these denoted by $G,C$, use $s=10^{-9}\lfloor 10^9G/(2(C+\lambda h))\rfloor$. Bisect for the smallest nonnegative multiple of $10^{-9}$ up to 100 giving total duration at most the horizon. Check all factors are positive. The verifier accepts only after checking that the resulting lower expression minus the full residual allowance passes the printed bound. The Lean declarations also give each chosen multiplier in billionths. Combining the table with Section 6 proves the claimed intervals and the two comparisons proving separation. The endpoint density coefficient lies between $0.739230^2=0.5464609929$ and $0.744629^2=0.554472347641$.

## 8. Attempts to disprove the argument

**A spike hidden by a mean.** A matrix with just one nonzero eigenvalue of size one has normalized Frobenius norm $1/\sqrt d$. Thus any proof replacing that error by a vanishing operator norm error would fail. The lower proof charges the actual spectrum. The upper proof uses a normalized estimate to decide whether the next payment fits. After full payment the errors at the edge are the signed-axis martingale in unnormalized Frobenius norm, a rounding error at most $\sqrt d B\Delta$, and the unsigned block norm. The last term is made small by choosing many blocks before growing the dimension.

**A discontinuous choice based on the same noise.** A rule can deliberately select a rare large value, and the selected map need not be Lipschitz. Both candidates have the same conditional mean before selection. Bounding their tail union and symmetrizing the selected value about its own mean handles this attack. Linearity is used for a fixed rule. Only the centered fluctuations are tested on a net. The constants are independent of the rule and past, so no union over policies is needed.

**An arbitrarily bad prefix.** A union bound over a long prefix is unavailable for an unrestricted horizon. For the endpoint only one deterministic starting time needs the moment estimate. Catch-up uses contraction in normalized distance until full payment in the last block. This argument says nothing about the maximum on the prefix. The peak limit in the paper has the stated order of limits.

**Coincident ranks and boundary prices.** Applying the classical derivatives of the eigenvalues at a collision would be unjustified. The polynomial flow instantly separates the points, and the heat argument uses an upper second-difference bound even at multiple eigenvalues. The terminal price must include the final reset. Charging it before this reset would omit a possible loss in the pairing. The endpoint test uses $w=e_m$ at that reset.

**Rounding and reference order.** Some trial tests from the search had a decreasing adjacent pair. They were rejected. The actual verifier checks every test endpoint, including zero and every price, and all strictly ordered references. The largest cumulative residual allowance of the four tables was below $0.000001468$. A separate floating calculation with 112 Gauss–Legendre nodes instead of the certificate nodes gave maximum segment bounds between 1.27321220 and 1.27322464. This was a diagnostic only. The rational comparisons decide the inequalities. Large initial force alone is allowed on a moving segment since the velocity is part of the cost. The hold is checked separately.

### Small cases

The function `small_cases` in [verify.py](verify.py) uses only the standard library. It checks heat composition in dimensions 2 through 11, compares the heat polynomial at a full collision to the determinant recurrence and checks the two- and three-point solutions explicitly. It also compares the integer gain and divergence reduction against a full signed list with all pairs on 72 seeded instances, including ties, and checks quadrature on two linear shapes.

For a separate filtration test let each two-by-two symmetric matrix have its three upper entries independently uniform on $\{-1,1\}$. Use unscaled radius $3/2$. For four remaining arrivals and zero initial state, count successful continuations recursively. For each fresh matrix maximize the continuation count over the two signs *inside* the sum over fresh matrices. For peak reject a violation immediately. For offline enumerate each stream and its reachable terminal states. Of 4096 equiprobable streams, the optimal counts were 64 for online peak, 1024 for online end and 1024 for offline end. These counts test the objectives only. They carry no claim of universality.
