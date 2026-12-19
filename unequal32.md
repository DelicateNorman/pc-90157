---
title: "Yang pairing at every 10- and 12-particle reduction of 32 fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication, orthonormal increasing determinants and inner product linear in the second entry. For a complex unit $32$-form $Z$ on $2m$ orbitals put $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h, |J|=32-h$. The trace is $\binom{32}h$, as in [Q].

**Theorem.** For $1\le r<16<m$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))=
 \binom{16}r\binom{m-16+r}r\bigg/\binom mr
$$
holds in all the following ranges, with equality precisely for the unit normalization of $(\sum_{i=1}^m e_{2i-1}e_{2i})^{16}$ up to phase and orbital unitaries. Competitors are unrestricted.

$$
\begin{array}{c|c}
 \min(r,16-r)& m\\\hline
 1,\ldots,6&\text{all }m>16\\
 7&17\le m\le27\text{ or }m\ge41\\
 8&17\le m\le27\text{ or }m\ge46
\end{array}
$$

By transposition it suffices to take $r\le8$. Our new cases, in order of proof, are
$$
 (5,28\ldots32),\qquad (6,28\ldots41),\qquad (7,41\ldots45)
 \quad\text{in }(r,m).
$$
For the other cases use [T] for $m\le27$, [K] for $m\ge46$, [U] for the earlier unequal cuts, [E] for $r=4$ in the gap, and the two-, four- and six-particle theorems cited in [T]. This leaves 14/18 in 56 to 80 orbitals and 16/16 in 56 to 90 orbitals in our 32-particle analysis (even dimensions). The general conjecture is open.

We use different quadratic costs for the unequal short inputs. The resulting paired-overlap test also retains the dependence of the short overlaps on the last one. For 14/18 we then apply the polynomial of [K] at five more dimensions. For the partial sums of a top mode we need only a diagonal estimate on a subset of the pairs.

# Reduction and permitted comparisons

Fix one of the new cases. Use [T,U] with $j=(r,16-r,m-16)$, $b_i=2j_i$ and
$$
 F=F_j=\max_{\|A_i\|=1}|[A_0 A_1 A_2]|^2,\qquad
 f=f_j=\prod_{i=0}^2(m-j_i)!\bigg/\left(m!\prod_{i=0}^2 j_i!\right).
$$
Here $A_i$ has degree $b_i$ and brackets give the coefficient of volume. For fixed $A_2$ the maximum over the other inputs is the squared top singular value of the split of $Z=*A_2$ with signed conjugate complementation. Thus every maximizing state supplies a triple. Common unit paired powers give $f$, the right side of the theorem.

Suppose a maximizing triple is not simultaneously paired up to phases. Normalize the volume to $\sqrt F=\lambda\sqrt f>0$, so $\lambda\ge1$. Each input norms the functional with the other two fixed. In particular $\sum_i R_1(A_i)=I$ [A]. We do not assume maximality of $F_j/f_j$ across cuts.

Use moves of $l=1,2,3$ pairs from slot $s$ to slot $a$. Always use $0\to1,0\to2,1\to2$. Use $1\to0$ **only** for $r=7$ at $l=2,3$. For the new triple $j'$ we have $F_{j'}/f_{j'}\le F/f$:

* A move to 2 leaves a short sum $16-l\le15$, covered by [C].
* A move from 0 to 1 uses a smaller cut, already known or proved at an earlier step of this theorem.
* At $r=7$ the reverse move of two pairs just exchanges 7 and 9, so the two ratios coincide. The reverse move of three pairs gives 10 and 6, covered by the preceding step or [U].

Thus for a $2l$-form $g$ and remaining index $t$, with $\iota$ adjoint multiplication,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2
 \le F_{j'}\|g A_a\|^2
 \le (f_{j'}/f) F\|\iota_g(*A_a)\|^2 .
$$
The coefficient is $\binom{j_s}l\binom{m-j_s+l}l/[\binom{j_a+l}l\binom{m-j_a}l]$. There is no comparison to a larger minimum short half-degree at short sum 16.

# Paired overlap with unequal costs

Take $\sigma,\eta_0,\eta_1,k$ equal to the entries of $V/10^9$ from the data below. Check [A, Caps at order two] for $\sigma,\eta_0,\eta_1$. This gives bounds $\eta_0,\eta_1$ on the absolute paired coefficients of the first two inputs in every pairing basis and the upper bound
$$
 T=3\sigma/(2-\sigma)
$$
on the sum of the real parts of all three coefficients, for volume-preserving bases and input phases of product one. For the last input we will use $k$ in place of the old test on $\eta_2$.

We give the details of the modification to [K, (1) through (6)]. Write $P_i$ for the normalized $i$-th power of the standard pairing form in the chosen frame. Use the primitive coordinates there, now with $m$ pairs. Explicitly a primitive $2l$-form $B$ with $\iota_\omega B=0$ lifts at half-degree $i$ by
$$
 B\longmapsto\frac{\omega^{i-l}B}{(i-l)!\sqrt{\binom{m-2l}{i-l}}}.
$$
The coordinates on the primitive space are orthonormal with $[B C\,\omega^{m-2l}/(m-2l)!]$ the bilinear dot product. Write $u_0,u_1,v$ for the paired coefficients and $z_{0l},z_{1l},w_l$ for the positive levels of the three inputs, using zero for absent levels. Set
$$
 p_l=\binom rl/\binom{m-r}l,\quad
 q_l=\binom{16-r}l/\binom{m-16+r}l,\quad
 h_l=\binom{m-16}l/\binom{16}l .
$$
As in [K], testing the slot equations against the paired powers gives
$$
\begin{aligned}
 \lambda\bar u_0&=u_1v+\sum_l\sqrt{q_l h_l}\ z_{1l}\cdot w_l,\\
 \lambda\bar u_1&=u_0v+\sum_l\sqrt{p_l h_l}\ z_{0l}\cdot w_l,\\
 \lambda\bar v&=u_0u_1+\sum_l\sqrt{p_l q_l}\ z_{0l}\cdot z_{1l}.
\end{aligned}
$$
The sums go from 1 through $16-r$; only equal levels contribute and the factors follow from the isometries. In our range $16-r\le\min(m-16,16)$.

Choose a frame maximizing $|v|$ and make $v=y\ge0$. A common phase can always adjust the basis volume without changing absolute overlaps. Suppose $y>k$. Then $y<1$: otherwise the third equation gives $\lambda\le1$ by Cauchy since $\sqrt{p_l q_l}<1$ for every positive level. Equality requires both short inputs paired in the same frame, excluded by hypothesis. As in [K], $\operatorname{Re}w_1=0$ by first variation on the special unitary orbit, and
$$
 \|w_1\|^2\le y^2+7y/5 .
$$
Indeed, if nonzero the unit direction of $w_1$ has real diagonal pair coefficients $d_i$ in a pairing-preserving frame by the real-structure argument of [K]. They sum to zero and have squared sum one. Write $s=\sum_{i\in I}d_i$ on uniform $(m-16)$-subsets, $S=s/\sqrt{\mathbb E s^2}$. The second derivative of the squared overlap with $e^{\mathrm i tS}$ gives $\|w_1\|^2\le y\operatorname{Re}\langle S^2,A_2\rangle$. Here a function represents the vector on the pair determinants divided by the square root of the subset count. By complementation use 16-subsets to check $\mathbb E S^4<1+(7/5)^2$. With $a_i=\binom{16}i/\binom mi$,
$$
 \mathbb E s^2=a_1-a_2,\qquad
 \mathbb E s^4=3(a_2-2a_3+a_4)+(a_1-7a_2+12a_3-6a_4)\sum_i d_i^4.
$$
Check the negative slope and substitute $\sum_i d_i^4\ge1/m$. The replay reconstructs the affine function from the two contrasts of sizes $1,\lfloor m/2\rfloor$ as in [K]. Cauchy on $S^2-1$ gives the bound, also valid for $w_1=0$.

## The two prices

Use opposite phases to make $u_0+\bar u_1=2x$ real nonnegative. Write $u_0=x+d+\mathrm i z$, $u_1=x-d+\mathrm i z$ with real $d,z$. Thus $0\le x\le X(y)=(T-y)/2$, and $\operatorname{Re}(u_0u_1)=x^2-d^2-z^2$.

Use $e=0.100,0.070,0.035$ for $r=5,6,7$ respectively, and put $k_0=k-e,\ k_1=k+e$. All decimals in the proof are exact. At each level set
$$
 L_l=\frac{h_l(k_1p_l+k_0q_l+2\varepsilon_l p_lq_l)}
                  {k_0 k_1-p_lq_l},\qquad
 \varepsilon_1=-1,\quad\varepsilon_l=1\quad(l>1).
$$
Use $D'=\max_{2\le l\le16-r}L_l$, $B'=\max(D',L_1)$. Check $0<e<k<1$ and $k_0 k_1>p_lq_l$ at every level.

Take the real part of the first two slot equations added to $c$ times the third, $c>0$. Each level contributes at most
$$
 \frac c2(k_0\|z_{0l}\|^2+k_1\|z_{1l}\|^2)
 +\frac{L_l}{2c}\|w_l\|^2.
$$
For $l>1$ bound the three dot products by products of norms. Taking the Schur complement in the two short variables uses diagonal $k_0,k_1$, off-diagonal $-\sqrt{p_lq_l}$ and cross vector $(\sqrt{p_lh_l},\sqrt{q_lh_l})$. At level one only the imaginary parts couple to $w_1$. Their mutual term is negative in the bilinear expansion, so the off-diagonal changes sign; both entries of the cross vector also change sign. The remaining real parts are covered by $k_0 k_1>p_1q_1$. This proves the asserted price including the minus sign.

Summing, using $\lambda\ge1$ and the curvature estimate, gives
$$
 2x(1-y)\le c L(x^2,y)+M(y)/(2c)
$$
where
$$
\begin{aligned}
 L(u,y)&=k-y+(1-k+e^2/(1+k))u,\\
 M(y)&=D'(1-y^2)+(B'-D')(y^2+7y/5).
\end{aligned}
$$
Indeed the $d,z$ terms before bounding are $2exd-(1+k)(d^2+z^2)$, at most $e^2x^2/(1+k)$. Levels above $16-r$ have zero contribution and are harmless in the norm sums.

If $x=0$, take large $c$, since $L(0,y)<0$. Otherwise optimizing in $c$ requires
$$
 L(x^2,y)M(y)-2x^2(1-y)^2\ge0 .
$$
The left side is affine in $x^2$ and strictly negative at zero. At the other endpoint $x^2=X(y)^2$ we check strict negativity on $[k,1]$. This is a polynomial of degree at most four. Use the degree-four Bernstein coefficients on 16 equal subintervals: interpolate in powers of the unit interval variable from five equally spaced nodes, and at index $i$ replace its $j$-th power by $\binom ij/\binom4j$. All coefficients are negative. Independently on each of 4096 closed equal intervals $[a,b]$, use $X(a),a$ for the upper bound on $L$, and $a,b$ respectively for the two summands of $M$. If the upper bound on $L$ is nonnegative, check the product of the upper bounds is below $2X(b)^2(1-b)^2$, using $T>1$.

This contradiction gives, by complementation as well,
$$
 |\langle P_{m-16},A_2\rangle|\le k,\qquad
 |\langle P_{16},Z\rangle|\le k \quad\text{in every frame}. \tag{1}
$$

# Conditional caps

Use the six initial caps of [A] on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$ from $W$, with $\eta_2=k$ justified by (1). Write
$$
 D=D_2,\qquad \rho=R_1(Z),\qquad \mu=16/m,\qquad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/m .
$$
For the 20 rows below with $h>0$ we prove
$$
 \Delta\le\gamma\quad\Longrightarrow\quad
 \lambda_{\max}(D)<d=16-\frac{240}m-\frac h{m^2}. \tag{2}
$$
Here $\gamma$ is the upper endpoint of the current interval. Suppose instead that $\Delta\le\gamma$ and the top eigenvalue is at least $d$. Choose canonical coordinates for a unit top eigenvector $g$ [Q], with nonnegative decreasing pair coefficients $a_i$ of squared sum one. Write $S_n=\sum_{i\le n}a_i$.

## The full sum

The bound on $S_m$ is
$$
 dS_m^2\le\|\iota_\omega Z\|^2\le16(m-15)-m(1+\delta-k^2),
 \qquad
 \delta=0\ (r=6),\qquad\delta=9/20\ (r=7). \tag{3}
$$
Indeed retain $g$ for the lower bound. The squared lowering factor at level $l$ is $a'_l=(16-l)(m-15-l)$, with $a'_0-a'_1=m$. Apply (1) at level zero. For $r=6$ this suffices. For $r=7$ we show that the sum of the masses of levels $l\ge2$ weighted by $(a'_1-a'_l)/m$ exceeds $9/20$ in any frame.

Use [K, A weighted estimate in every basis], with its degree-11 polynomial, $a=1/10$, $c=6/5$, $t=155749/100000$, $\epsilon=1/5000$ and the new $L=153/500$. Here $41\le m\le45$ and $k=49/200$. We detail all changes. The subset sum $s$ on 16-subsets has variance $\sigma_s^2=16(m-16)/(m(m-1))$ and $|s|\le\sqrt{16(m-16)/m}<13/4$, so the polynomial $H=P(s)$ still differs from $\sin(ts)$ by less than $\epsilon$. For $W_0,W_1,W_2,W_*$ the three squared projection norms and the remaining squared norm as in [K], the inequality to check is
$$
 (\mathbb E[s H])^2/\sigma_s^2-10W_0
 -\frac{5m}{m-12}W_2-\frac{5m}{7m-36}W_*>L.
$$
Indeed the weights at levels 2 and 3 are $(m-2)/m$ and $(2m-6)/m$ and increase thereafter.

For the marked expansion use $p_0=m$ and inclusion weights $\binom{16}j/\binom mj$ in [K]. For the Newton expansion use $m$ variables and extract order 16. In both calculations the unnormalized inclusion matrices from $j$-subsets have squared singular values $\binom{16-l}{j-l}\binom{m-j-l}{16-j}$ at levels $l\le j$, by the same isometric lifts. Thus, for example, with $C_{ij}=\mathbb E[H\,1_{\{i,j\}\subset I}]$,
$$
 \frac{\binom{m-4}{14}}{\binom m{16}}W_2
 =\sum_{i<j}C_{ij}^2-\frac{120^2}{\binom m2}W_0
 -\frac{15^2\sigma_s^2}{m-2}W_1.
$$
The two expansions agree exactly on all 254 coefficients at each $m$. As in [K], subtract the absolute coefficients of products of more than four power sums, then symmetrize over four independent draws from the distribution assigning mass $d_i^2$ at $d_i$. Both the Bernstein calculation and the independent substitutions on orthants check 135751 sorted indices for each $m$. The minima of the Bernstein coefficients, rounded down in billionths, are
$$
\begin{array}{c|rrrrr}
 m &41&42&43&44&45\\\hline
 \lfloor10^9\min\rfloor&310199751&310772963&310476868&309565836&306068167
\end{array}
$$
Each exceeds $306000000$. This proves the required inequality. Apply the two-real-component argument of [K] to $Z$ and $-\mathrm i Z$: the real first-level directions may use different diagonalizing bases preserving the same pairing form. In each case the sine inner product is bounded by $k$ by (1). The squared norms of the two real parts add separately on every level. The resulting weighted sum is at least
$$
 [1-(1+a)k^2-2(k+\epsilon)^2/L]/c>9/20,
$$
which proves (3).

## The shorter sums

For $1\le n<m$, let $p_i$ be the mean occupation of canonical pair $i$, and put
$$
 \tau=1-\frac2{m-15},\quad
 P=\min\left\{\frac{16}n,\mu+\sqrt{\frac{\gamma(m-n)}{2mn}}\right\},\qquad
 f_d(p)=\frac{(p+\tau d)p(1-p)}{d^2[\tau+(1-\tau)p]-(2d-1)p^2}.
$$
Then $a_i^2\le f_d(p_i)$ by [M, (2)]. Its proof uses at most $m-15$ ways to restore one pair to 28 particles among $m-1$ pair positions and $d>1$, valid here. Centered Cauchy gives the bound $P$ on the first $n$ mean occupations averaged together since $\sum p_i=16$ and $\sum (p_i-\mu)^2\le\Delta/2$. If $P\le12/25$ the increasing majorizing tangent of [K] gives $S_n\le n\sqrt{f_d(P)}$. Otherwise use $S_n\le n/\sqrt{4(d-1)}$ by [B].

When $b=m-n\le10$ also use a bound from the active form $\omega_n$, the first $n$ canonical pairs. For a component with $w$ particles on the last $b$ pairs and primitive degree $u$ on the first $n$, let $j=(32-w-u)/2$. The squared lowering factor at $\omega_n$ is $A=j(n-u-j+1)$. Assign that component the price
$$
 p=\binom nj\bigg/\binom m{16}\quad
 \text{if }u=0,\quad w\in\{0,2,2b\},
$$
and zero otherwise. The mean price on $Z$, with probabilities the squared component norms, is at most $k^2$. Indeed choose an outside basis putting the two-form in the active paired-line projection at $w=2$ into canonical form. Average the full squared paired overlap over independent signs on the outside pairs, using (1). Different subsets do not interfere; retain the empty, singleton and full subsets, counting each only once. This gives exactly the stated prices [O]. The choice of outside basis does not change the active removal or these component norms.

Consequently $d S_n^2\le\|\iota_{\omega_n}Z\|^2\le U$, where $U$ is the maximum mean $A$ over probability distributions on the listed components of mean price at most $k^2$. We compute upper bounds in two ways.

* For each $w=0,\ldots,2b$ take the largest $A$ at each price. For odd $w$ this occurs at $u=1$. For even $w$ take $u=0$ and also $u=2$ if the first has positive price. This follows by monotonicity at fixed $w$; $n\ge18$. For any $v\ge0$ the bound $vk^2+\max(A-vp)$ suffices. Take the least of these bounds at zero and all positive intersections of the lines.
* Independently enumerate $0\le u\le\min(32-w,2n-32+w)$ of the same parity as $w$. Retain the largest value at each price. Check all single components of admissible price and all two-component mixtures of mean price exactly $k^2$ straddling it. These suffice by linearity: with over two positive masses there is a nonzero perturbation preserving both total and mean price, so the point is not extreme. With slack, two positive masses also admit a perturbation.

Use the smaller of the available bounds at each index. Take suffix minima and construct nonnegative decreasing $v_i$ dominating these bounds by their partial sums, exactly as in [K]. For clarity the first calculation uses the tangent test (positive derivative and endpoint signs after clearing the denominator and removing the double zero), and pools adjacent blocks of slopes with increasing means. The replay checks concavity and the positive derivative at $12/25$ as in [K], then repeatedly takes the largest secant slope from the current index, going to the last maximizing index. The denominator is positive on $[0,1]$ by concavity and its endpoint values. In each calculation replace roots by $(1+\lfloor D_0\sqrt{x}\rfloor)/D_0$, using $D_0=10^{10}$ and $2^{42}$ respectively. The first puts $1/n$ outside the root in $P$ and $n$ outside the root in the initial bound; the replay puts both inside with their squares. Check all prefix and order conditions.

With $a_{m+1}=0$ this gives
$$
 1=\sum_{i=1}^m(a_i-a_{i+1})S_i\le\sum_i a_i v_i
 \le\sqrt{\sum_i v_i^2}.
$$
Both computations give $\sum_i v_i^2<1$ in all 20 tests. The largest upper bound rounded **up** to nine decimals is $0.999330385$ at $r=7,m=41,h=1205,\gamma=0.340$. This contradiction proves (2).

# Spectral rows and intervals

Each record has a lower endpoint $\alpha$ on $\Delta$. The first record P has no upper condition; for subsequent records Q, R, S the upper endpoint $\gamma$ is the preceding lower endpoint. Both ends are included. The last lower endpoint is zero. At $h=0$ use the initial cap on $D$ as $d$; otherwise use (2). These conditions are imposed on the selected triple only. No move requires the other triple to lie in a prescribed interval.

Let $x$ denote the spectral cutoff. We verify
$$
 \sum_i(\lambda_i(D)-x)_+\le d-x. \tag{4}
$$
For each P use the degree-32 polynomial of [T, Excess at degree 32] as in [U]. The first calculation checks positive coefficients in powers of $s-2$, the replay checks all possible integer counts $2\le s\le496/x$. All caps satisfy $1<x<d\le16(m-15)/m$.

For the remaining records use the recursion of [H, The excess above a cutoff]. To specify all dimension changes, if (4) failed then for some $2\le s\le496/x$ the sum of $s$ eigenvalues above $x$ would exceed $t_1=d+(s-1)x$. Put
$$
 e'=\frac1{4(d-1)}+\frac{s-1}{4(x-1)},\quad
 z_0=\frac{32s}m+\sqrt{\gamma(2se'-2s^2/m)},\quad
 b'_i=1-\frac{2(i+1)}{i(m-15+i)} .
$$
Indeed the sum $E$ of the modes' one-body matrices has trace $2s$ and norm at most $e'$ by [B] and the upper chord, so centered Cauchy bounds $\operatorname{Tr}E\rho$ by $z_0$. The output after $i+1$ pair removals on degree 31 or 32 touches at least $15-i$ canonical pairs when nonzero. Hence the restoring count in the Gaussian estimate of [H, (5)] is $m-15+i$ in both cases. This gives the coefficient $b'_i$ above. With $B_{16}=0$, descend on $i=15,\ldots,1$ and then ascend on $i=1,\ldots,16$:
$$
 B_i=1+b'_i B_{i+1}+(31-2i)e'/i,\quad
 z_i=\min\{(32-2i)e',B_i z_{i-1}/t_i\},\quad
 t_{i+1}=(t_i-1-z_i/i)/b'_i .
$$
As in [H], the $B_i$ bound consecutive removal mass ratios on degree 31. Commutation with an orbital removal gives the normalized occupation bounds $z_i$ on degree 32, so $t_i$ lower-bound its consecutive ratios. With both rounding conventions of [H] all steps give $t_{i+1}>0$ for all 3403 counts, impossible at length 17. This proves (4).

Use $p=240/[m(m-1)]$, $J=\Gamma(\rho-\mu I)/2$ on two-forms with $\Gamma$ the action summed over orbitals. We take two nonnegative scalars
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)],
 \qquad a=0,\ 33/50. \tag{5}
$$
Here $t$ is the shift cost in the table. To see this without assuming commutation, take a unit eigenvector of $D$ at $y>x$. By [H, Centering at a one-body lift] its expectation of $J$ is at least $y/(m-15)-\mu$ using the restoring count at degree 32. Its expectation of $J^2$ is bounded by
$$
 u=\max(\mu,1-\mu)^2
$$
since the occupations are in $[0,1]$. This maximum matters at $m<32$. In a bounded interval one may also use $u=\gamma/[8(x-1)]$ by [B,H]. Thus the squared norm of the shifted operator on the eigenvector is at most
$$
 (y-p)^2+2a(y-p)(\mu-y/(m-15))+a^2u\le(d-p+a t)^2.
$$
The first expression increases up to $y=d$ since $x>p$, $d\le(m-15)\mu$ and $a<m-15$. The endpoint inequality is checked directly; the second program even drops the term $a^2 t^2$ on the right. Sum on the positive excess and apply (4) to obtain (5).

## Parameters

The tables give the data in integer units. The columns for each case are $(h,10x,1000\alpha,10000t)$. The separate $1000k$ column gives the bound in (1). For $r=5$:

$$
\begin{array}{r|r|rrrr|rrrr}
 m&1000k&\multicolumn{4}{c|}{\mathrm P}&\multicolumn4c{\mathrm Q}\\\hline
28&410&0&52&300&480&0&39&0&300\\
29&390&0&52&300&450&0&39&0&295\\
30&370&0&52&300&420&0&39&0&285\\
31&355&0&52&0&390&-&-&-&-\\
32&350&0&52&0&370&-&-&-&-
\end{array}
$$

For $r=6$:

$$
\begin{array}{r|r|rrrr|rrrr}
 m&1000k&\multicolumn{4}{c|}{\mathrm P}&\multicolumn4c{\mathrm Q}\\\hline
28&420&0&52&400&500&360&40&0&367\\
29&400&0&52&400&480&410&40&0&362\\
30&375&0&52&400&460&450&40&0&347\\
31&355&0&52&400&440&499&40&0&345\\
32&340&0&52&400&400&535&40&0&335\\
33&330&0&52&400&380&570&40&0&335\\
34&315&0&52&400&360&600&40&0&330\\
35&305&0&52&400&350&632&40&0&310\\
36&295&0&52&400&350&650&40&0&290\\
37,\ldots,41&285&0&52&400&350&0&40&0&240
\end{array}
$$

For $r=7$, use $1000k=245$ throughout:

$$
\begin{array}{c|rrrr|rrrr}
 &\multicolumn{4}{c|}{m=41}&\multicolumn4c{m=42,\ldots,45}\\\hline
 \mathrm P&0&50&820&285&0&50&820&285\\
 \mathrm Q&1110&42&340&280&1130&42&340&275\\
 \mathrm R&1205&41&160&290&1230&41&0&280\\
 \mathrm S&1235&40&0&292&-&-&-&-
\end{array}
$$

# Integer certificates

Use [T, Positive combinations, Finite interval] for the row definitions and proofs, with the following specifications. Put $T_h(i,j)=\operatorname{Tr}R_h(A_i)R_h(A_j)$, $S_h(i,j)=\sum_q(-1)^q\binom{b_j-q}h T_q(i,j)$ through $q=\min(b_i,b_j)$, so $F=S_0(0,1)$. All slots here satisfy $b_0\le b_1\le b_2$.

1. Take the five equations $\sum_j T_1(i,j)-b_i=0$ for $i=0,1,2$ then $S_0(i,2)-F=0$ for $i=0,1$. Append $F-f$ and $1$. Use alternating mixed transfer weights $w_h$ and rectangular projections $Q_h$ from zero through the smaller degree, for pairs $01,02,12$.
2. In order $0\to1,0\to2,1\to0,1\to2$, skipping the third direction for $r<7$, use moves of two then three pairs. Trace the difference (right minus left, after dividing by $F$) against the same-order reduction of each input in order. Append $f_{(r,r,m-2r)}-S_0(0,0)$, valid by [C] since $2r\le14$.
3. Put $B=A_2$ if $m\le32$, $B=Z$ otherwise. Take all even self weights on $A_0,A_1,B$ through degree. Use square projections $M_h(B,B)$ from $b_1+1$ through $\deg B$. In the second case $T_h(2,2)=\sum_{i=0}^h\binom{2m-64}{h-i}\operatorname{Tr} R_i(Z)^2$ as in [T]. Use self reversal on the smaller side.
4. Use $M_1$ on slots 0,1, then $M_h$ on all three from 2 through $b_0$, then on slots 1,2 through $b_1$. For $a=0,1,2$ take the compressed removal Gram $K_2(a)$ followed by full $K_4(a),K_6(a)$. At order two use the cap on $D_a$, with the final $d$ for $a=2$. At $2l=4,6$ use $\binom{m-j_a}l\binom{j_a+l}l/\binom ml$ by the known four- and six-particle theorems in [T].
5. Take the three full cubic groups of [T]: the centered joint Gram of size eight, the five sandwiches of size six and then the one-pair move sandwiches into $a$ from the permitted donors in increasing order. Use the final cap on $D$ again. The only one-pair moves are $0\to1,0\to2,1\to2$.
6. Append (5) first at zero, then at $33/50$. For $\alpha>0$ append $\Delta-\alpha$, using $\Delta=T_1(2,2)-2(m-16)^2/m$ by one-body complementation.

The 52 lines of **unequal32.jsonl.gz** have format
$$
 [r,m,\text{case},h,10x,1000\alpha,10000t,V,W,D',J',Y],
$$
increasing in $r$, then $m$, then case letter. The six pairs in $W$ are numerators and denominators of the initial caps on $D_0,D_1,D_2,U_0,U_1,U_2$ in order. The integer multipliers are the entries of $Y$, multiplied by $D'>0$ outside the zero-based index set $J'$. The first five entries are unrestricted. Read the remaining entries as lower triangles by rows, reflecting to the other side and pairing by trace (count off-diagonals twice). All multiplier matrices including scalars are positive definite by integer elimination. The sum vanishes in every coordinate including the constant. There are 41291 multipliers, 11167 positive definite blocks, 19331 positive pivots and 5801 zero coordinates.

This contradicts strict positivity of the contribution from the constant row $1$, since all other contributions are zero or nonnegative. We have excluded a nonpaired maximizing triple. The paired trial and the reduction above now prove the sharp bound and all equality cases in the stated order.

# Reproduction and controls

Keep the earlier programs in the same directory for imports and the data compressed. Use Python 3.10+ with assertions enabled. The second verification can use gmpy2.

~~~sh
python3 -B verifyunequal32.py
python3 -B replayunequal32.py
python3 -B checkunequal32.py
python3 -B checkshortpower32.py
~~~

The first verification uses raw traces and the second transfer weights and complementary cubic coordinates with opposite elimination order. In the latter the purity uses the side of degree $p'=\min(2m-32,32)$ and subtracts $(p')^2/(2m)$. Both calculations use the same integer certificates. Numerical semidefinite optimization with rational correction was used in the search only.

The controls evaluate 41263 paired entries using ordinary caps, setting the shift cost to zero and dropping 28 positive lower purity bounds. There are 1188 move comparisons and 52 shifted scalar checks on disjoint determinants, 520 high-precision differences in the cap tests and 238 rejections of altered inputs or coverage lists. The last program checks 84 boundary cases at and on both sides of the purity thresholds. It uses a mixture in amplitude of a paired state with a determinant having 14 full pairs and four singles, so one-body cross terms vanish. It compares both polynomial expansions coefficient by coefficient and directly projects the test by orthogonalization on the eight grouped contrasts of [K] with the last group size adjusted for $m$ (1645 tuples per dimension). It also rejects ten polynomial corruptions.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Caps at order two](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/six231.pdf).
* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/complete30.pdf).
* [E] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/band8.pdf).
* [T] [Degree 32, excess polynomial and comparison rows](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/thirtytwo.pdf).
* [B] [Bounds on two-body modes](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/close56.pdf).
* [M] [Individual occupation and partial sums](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/major32.pdf).
* [O] [Projection of the outside two-form](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/outer32.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/kernel32.pdf).
* [U] [Unequal cuts of 32 fermions without the middle cut](https://github.com/DelicateNorman/pc-90157/blob/d8fa9849d4fbfda6849cf0d01f8ae4a632552288/asym32.pdf).
