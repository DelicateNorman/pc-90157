---
title: "A sharp pair-mode bound and four more dimensions in Yang's conjecture"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Results

Use ordinary exterior multiplication on $\mathbb C^{2m}$, with increasing determinants orthonormal and inner product linear in the second slot. For a $P$-form $Z$, write $R_j(Z)=Z[j]Z[j]^*$, where $Z[j]_{I,J}=\langle e_Ie_J,Z\rangle$ with $|I|=j$, $|J|=P-j$. A unit input gives trace $\binom Pj$, as in [Q, problem statement]. For a mixed state use the corresponding average.

**Theorem 1.** For a pure or mixed state of $4\le P\le 2m-2$ fermions let $q=m-\lceil P/2\rceil+1$. For any unit eigenvector $g$ of its two-body reduction at eigenvalue $y>1$,
$$
 (y-1)\|R_1(g)\|_{\rm op}\le\frac{q-1}{4q}. \tag{1}
$$
The constant is attained for every integer $q\ge2$, separately for even and odd particle numbers if the dimension and particle number may vary with $q$.

**Theorem 2.** For every complex unit 32-form $Z$,
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le \binom{16}7\binom{m-9}7\bigg/\binom m7
$$
when $17\le m\le29$ or $m\ge38$. The maximizing states are precisely the normalized sixteenth powers of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ up to phase and orbital unitaries. There is no pairing restriction on competitors.

The four dimensions added here are **56, 58, 76 and 78 orbitals**. Use [U,V] for the other dimensions in Theorem 2. At 32 particles the gaps in this series are now 14/18 at 60–74 orbitals and 16/16 at 56–88 orbitals, even only [J]. This is partial on the general question.

# Proof of Theorem 1

The earlier [B] gives $1/4$ on the right for its single-mode estimate. We keep the restoring count of [M] and optimize the resulting rational inequality analytically. For comparison, Christiansen [R, Theorem 1 and Proposition 5] bounds the eigenvalue using the **sum** of fourth powers of the mode coefficients and gives a separate coordinate estimate. His two-body eigenvalue convention is $2y$. Here we bound the largest squared coefficient, with a correction depending on the number of holes.

Write $g=\sum_i a_i E_i$ in canonical coordinates [Q], with $E_i=e_{2i-1}e_{2i}$, $a_i\ge0$ and $\sum_i a_i^2=1$. Each $a_i^2$ occurs twice in the spectrum of $R_1(g)$. Denote adjoint exterior multiplication by $\iota$. For mixed inputs, use the direct sum of the vectors of an ensemble, scaled by square roots of the probabilities. All operators on forms act componentwise; squared norms and expectations then add with the ensemble weights.

At one index put $a=a_i$, $g=a E_i+v$ and decompose the state as
$$
 Z=E_i X+S+Y,\qquad z=\|X\|^2,\qquad p=z+\|S\|^2/2 ,
$$
with $X,Y$ avoiding this pair and $S$ using exactly one of its orbitals. Thus $p$ is the average of the two occupations. The eigenvector equation gives
$$
 \|\iota_g Z\|^2=y,\qquad
 ya=\operatorname{Re}\langle X,\iota_g Z\rangle
    =az+\operatorname{Re}\langle vX,Y\rangle .
$$
At $p=0,1$ this gives $a=0$. Suppose $0<p<1$. With $\tau=1-2/q\ge0$,
$$
 \|vX\|^2\le(1-a^2)z+\tau\|\iota_v X\|^2 .
$$
Indeed the commutator of removal and creation by $v$ gives the right side with coefficient one instead of $\tau$, minus the expectation on $X$ of the summed one-body action of $R_1(v)$. A determinant of the output of removal has $P-4$ particles among $m-1$ pairs, hence meets at least $\lceil P/2\rceil-2$ pair positions. At most $q$ positions can be restored. Cauchy on each such sum bounds $\|\iota_v X\|^2$ by $q/2$ times that expectation, since each whole pair is counted twice and singles have nonnegative weight.

As $z\le p$ and $\|Y\|^2\le1-p$, we have $a^2(y-p)^2\le(1-p)\|vX\|^2$. In $\iota_g Z$ the component containing the pair has squared norm $\|\iota_v X\|^2$, and that avoiding it has squared norm at least $y^2a^2/p$ by testing against $X$. These estimates imply
$$
 a^2\left[\frac{(y-p)^2}{1-p}+\frac{\tau y^2}{p}+p\right]\le p+\tau y .
$$
Consequently, on writing $D_y(p)=y^2[\tau+(1-\tau)p]-(2y-1)p^2$,
$$
 a^2\le f_y(p)=\frac{(p+\tau y)p(1-p)}{D_y(p)} . \tag{2}
$$
Here $D_y(p)>0$ by concavity and the endpoint values. At $\tau=p=0$ we use $a=0$ directly. In (2) one may replace $y$ by a lower bound $d>1$: the bracket divided by $y$ increases since its derivative is $(1-p/y^2)/(1-p)+\tau/p>0$, and $(p+\tau y)/y$ decreases.

The useful cancellation is a square identity. Put
$$
 C=9+\tau-8p,\quad B=4p^2-5(1+\tau)p+4\tau,\quad
 G=(1+\tau)D_y(p)-8(y-1)(p+\tau y)p(1-p).
$$
Then
$$
 C G=(pC+B y)^2+(1-p)(p+\tau)(4p+\tau-3)^2y^2 . \tag{3}
$$
Expand in powers of $y$; equivalently the discriminant of $G$ is $-4p^2(1-p)(p+\tau)(4p+\tau-3)^2$. Since $C>0$, (2) gives (1). Equality at the active index requires $p=(3-\tau)/4=(q+1)/(2q)$ and $y=(q+1)/2$ by (3).

For each $q\ge2$ use $m=2q$, $P=2(q+1)$ and the unit paired power of half-degree $q+1$. Its unit pair mode $\omega/\sqrt{2q}$ has $y=(q+1)/2$ and $a_i^2=1/(2q)$. Indeed removing a pair from each occupied subset and restoring it counts $(q+1)q$ choices before dividing by $2q$; the cross entries with non-whole pairs vanish. For odd particle number add two orbitals and wedge the state with just one of them. Then $m=2q+1$, $P=2q+3$ with the same $q$. The same mode, extended by zero, still has the same eigenvalue: removing it retains the spectator, whereas any nonzero removal involving the new orbitals loses the spectator. This proves sharpness for both parities.

# Reduction of Theorem 2

Fix $m\in\{28,29,38,39\}$ and write $j=(7,9,m-16)$, $b_i=2j_i$. The two cuts have equal largest eigenvalues by transposition. As in [U], with unit inputs $A_i$ of degree $b_i$ and brackets extracting volume, put
$$
 F=\max |[A_0 A_1 A_2]|^2,\qquad f=\prod_i (m-j_i)!\bigg/\left(m!\prod_i j_i!\right).
$$
For fixed $A_2$ the maximum is the largest squared singular value for the split of $Z=*A_2$ (signed conjugate complement). Common paired powers give $f$, the value in the theorem. Suppose a maximizing triple is not simultaneously paired up to phases. Normalize the volume to $\lambda\sqrt f>0$ with $\lambda\ge1$. Every slot is norming. It suffices to exclude such a triple.

In particular $\sum_i R_1(A_i)=I$ [A]. We use [U, Reduction and permitted comparisons] with exactly the following moves. From slot 0 to 1, or either short slot to 2, allow one, two or three pairs. From 1 to 0 allow **two or three only**. A move into 2 has new short sum at most 15 [C]; a move from 0 to 1 has minimum 4, 5 or 6 [U]; the two-pair reverse move exchanges 7 and 9 and the three-pair one gives minimum 6 [U]. Hence no estimate for the 16/16 cut enters. The self comparison on slot 0 is known by [C].

Write $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/m$ and $\Delta=\operatorname{Tr}(\rho-\mu I)^2$. The following parameters will be used for paired-overlap and partial-sum bounds. Decimals are exact.
$$
\begin{array}{c|rrrrr}
 m &10^9\sigma&1000 K&1000 e&1000\delta & b\\\hline
 28&614707868&401&41&0&3\\
 29&631641733&382&42&0&3\\
 38&739344676&267&29&441&4\\
 39&747645161&259&36&463&4
\end{array}
$$
Use the six initial cap tests [A,U] with the first two overlap bounds from the data and $K$ for the last, justified below. As in [U], $\sigma$ gives $T=3\sigma/(2-\sigma)$ as an upper bound on the sum of the three real paired coefficients in every frame with the permitted phases.

## Two overlap tests

We show uniformly over pairing frames, writing $P_{16}$ for the unit paired power, that
$$
 |\langle P_{16},Z\rangle|\le K,\qquad
 \|\iota_\omega Z\|^2\le U=15(m-16)+m(K^2-\delta). \tag{4}
$$
Use the primitive coordinates of [U,J] and let $W_l$ be the squared norm of level $l$ in $Z$, equivalently in $A_2$. Take a frame maximizing the absolute last paired coefficient, now $y\ge0$ after rephasing. Then $W_0=y^2$. One has $y<1$ since a paired last input forces both short inputs paired by [U]. Suppose $y>K$. Define
$$
 p_l=\binom7l/\binom{m-7}l,\qquad
 q_l=\binom9l/\binom{m-9}l,\qquad
 h_l=\binom{m-16}l/\binom{16}l,
$$
and, for $1\le l\le9$,
$$
 B_l=\frac{h_l[(K+e)p_l+(K-e)q_l+2\epsilon_l p_lq_l]}{K^2-e^2-p_lq_l},
 \qquad \epsilon_1=-1,\quad\epsilon_l=1\ (l>1).
$$
Take zero prices above level nine. Check $0<e<K<1<T$ and strict positivity of every denominator. As $9\le\min(m-16,16)$ the three slot equations and the unequal-price Schur argument of [U] give for every $c>0$
$$
 2x(1-y)\le c\,L(x^2,y)+\frac1{2c}\sum_{l\ge1}B_l W_l,\quad
 L(u,y)=K-y+(1-K+e^2/(1+K))u ,
$$
where $0\le x\le X(y)=(T-y)/2$ is half the sum of the real short coefficients after the opposite phases of [U].

At $m=28,29$ use $W_1\le y^2+7y/5$ by the curvature test of [U]. Here $B_1>B_2\ge\max_{l\ge3}B_l$. Thus the sum of prices is at most
$$
 M(y)=B_2(1-y^2)+(B_1-B_2)(y^2+7y/5).
$$

At $m=38,39$ use [J, (1),(2)] with
$$
 H=\frac{m-12}{5m},\qquad J_*=\frac{7m-36}{5m},\qquad
 V(y)=\frac{(y+1/5000)^2}{L_m},\qquad
 L_{38}=0.3074,\quad L_{39}=0.3079.
$$
Indeed with squared lowering factors $(16-l)(m-15-l)$, write $g_l=[15(m-16)-(16-l)(m-15-l)]/m$. Then $6g_2/5-1=H$ and $6g_3/5-1=J_*$. For the sine test on 16-subsets use the degree-11 polynomial of [K,U], inclusion weights $\binom{16}i/\binom mi$ and the level-two projection formula there. The needed interval fits since $16(m-16)/m<(13/4)^2$. For the squared correlation with the standardized subset sum minus the squared projection costs at levels zero, two and the remainder divided by $1/10,H,J_*$ respectively, the marked and Newton calculations agree on 254 terms per dimension. The lower bounds by four-draw symmetrization, rounded down in billionths, are 307419864 and 307985145 respectively. The independent orthant checks use the indicated $L_m$, with 135751 sorted indices in each calculation at each dimension.

At a maximizing frame the imaginary component of $Z$ for the pairing real structure of [J] has zero first level (the paired phase derivative vanishes), so
$$
 W_1\le V(y)+y^2/10+H W_2+J_*\sum_{l\ge3}W_l .
$$
Use $\nu=(B_1-B_2)/(1+H)>0$ and verify $R=B_1-\nu=B_2+\nu H\ge B_l+\nu J_*$ for $l\ge3$. Thus the weighted sum is at most
$$
 M(y)=R(1-y^2)+\nu[V(y)+y^2/10].
$$

In both tests $x=0$ is impossible by taking $c$ large. At $x>0$ optimizing in $c$ requires $L(x^2,y)M(y)\ge2x^2(1-y)^2$. The difference is affine in $x^2$ and strictly negative at zero. At $X(y)^2$ check strict negativity by degree-four Bernstein coefficients on eight equal intervals of $[K,1]$. Independently on 4096 equal closed intervals $[u,v]$ use the upper bound $L(X(u)^2,u)$, the left endpoint for the first summand of $M$ and the right endpoint for its second. Compare to $2X(v)^2(1-v)^2$ when the upper bound on $L$ is nonnegative. This proves the first part of (4).

For the second part use the paired-line mass at most $K^2$ and the lowering factors, sufficient as stated for $m=28,29$. For the other two dimensions use the effective loss of [V,J]. Let $S$ be the variance-one normalization of $\sum_{i\in I}d_i$ for uniform 16-subsets with real $\sum d_i=0$, $\sum d_i^2=1$. The fourth-moment test of [U] gives $\mathbb E S^4<(43/25)^2<1+(7/5)^2$ in all four dimensions. Its coefficient of $\sum d_i^4$ is negative; use $1/m$ as lower bound on this power sum. The replay recovers the formula from two contrasts of sizes 1 and $\lfloor m/2\rfloor$. Thus at **any** frame with absolute overlap $a$, the imaginary first level has squared mass at most $(86/25)(K-a)$ by the phase derivative after making the constant coefficient real. Use both real components in the sine inequality to get
$$
 K^2-a^2+\sum_{l\ge2}g_l W_l\ge
 K^2-a^2+\frac56\left[1-\frac{11}{10}a^2-V(K)-
 \min\left(V(K),\frac{86}{25}(K-a)\right)\right]>\delta.
$$
Check the last comparison at $0,K-25V(K)/86,K$ by piecewise concavity. This finishes (4).

# Intervals and conditional caps

The table gives closed intervals $\alpha\le\Delta\le\gamma$; zero in the $\gamma$ column denotes no upper bound. Read each half downwards. All denominators are indicated by the headings.
$$
\begin{array}{rrrrrr|rrrrrr}
 m&1000\gamma&h&100x&1000\alpha&10000t&m&1000\gamma&h&100x&1000\alpha&10000t\\\hline
28&0&0&540&1200&530&38&0&0&525&1200&380\\
28&1200&413&410&600&498&38&1200&1010&435&430&62\\
28&600&414&380&320&349&38&430&1020&403&290&70\\
28&320&415&370&180&254&38&290&1087&384&170&192\\
28&180&416&365&120&189&38&170&1093&373&100&190\\
28&120&416&370&100&154&38&100&1095&365&50&146\\
28&100&416&355&60&141&38&50&1097&362&20&103\\
28&60&416&365&40&109&38&20&1099&359&0&66\\
28&40&418&353&0&89&39&0&0&520&1200&340\\
29&0&0&540&1200&530&39&1200&1080&430&420&47\\
29&1200&455&410&600&474&39&420&1105&405&220&76\\
29&600&455&385&310&332&39&220&1165&377&120&167\\
29&310&456&373&160&237&39&120&1180&370&40&189\\
29&160&457&370&100&170&39&40&1185&362&0&195\\
29&100&457&365&50&134&-&-&-&-&-&-\\
29&50&457&360&0&95&-&-&-&-&-&-
\end{array}
$$
When $h=0$ take $d$ to be the initial two-body cap for $D$. Otherwise put $d=16-240/m-h/m^2$. We prove
$$
 D\preceq dI,\qquad \sum_i(\lambda_i(D)-x)_+\le d-x. \tag{5}
$$
At $h=0$ use the ordinary cutoff test of [T,U], by polynomial coefficients and separately by enumerating all admissible integer counts. In the other 26 cases use only the upper condition on $\Delta$ for (5).

## The leading eigenvalue

Suppose the top eigenvalue is at least $d$. Order its canonical pair coefficients $a_1\ge\cdots\ge a_m\ge0$, and let $S_i=\sum_{j\le i}a_j$, $S_0=0$. We use the joint estimates of [J], giving the details of the dimension changes. First $S_m\le\sqrt{U/d}$ by (4). For $1\le j<m$ put
$$
 P=\mu+\sqrt{\gamma(m-j)/(2mj)},\qquad
 q=m-15,\qquad c_m=\frac{q-1}{4q}.
$$
By centered Cauchy $P$ bounds the first $j$ mean occupations on average since $\sum(p_i-\mu)^2\le\gamma/2$. At $P\le13/25$ use $S_j\le j\sqrt{f_d(P)}$ by (2) and the increasing majorizing tangent at $P$, checked by the double-root test of [M] and independently by strict concavity and positive derivative at $13/25$ as in [J]. Otherwise use $S_j\le j\sqrt{c_m/(d-1)}$ by (1).

Let $\omega_n$ be the sum of the first $n$ canonical pairs, $W'_a$ the particle number in the last $a$ pairs, and $N=\binom m{16}$. Use [J]'s operators $P_a^+,P_a^-$: on outside degree $w$ in $\{0,2,2a\}$ or $\{0,2a-2,2a\}$ respectively use $\binom{m-a}{16-w/2}/N$ times the projection onto the active paired line tensored with the outside identity. Use zero elsewhere. Each expectation is at most $K^2$ by canonicalizing the projected outside two-form or the complement at the other sector, then averaging pair signs in (4). Coincident degrees count just once, including at $a=1$. Each inequality is independent of the choice of outside basis.

For $a\ge c$ let
$$
 R(a,c;s,z)=\sqrt{2\gamma[as^2+cz^2+2csz-(as+cz)^2/m]} .
$$
Then the expectation of $sW'_a+zW'_c$ differs from $32(as+cz)/m$ by at most $R(a,c;s,z)$ by centered Cauchy, with signed $s,z$. The occupation sets are nested.

For each of 93 records $[m,a,10^6p,10^6r,10^6s]$ of **shortprices.json**, $1\le a\le11$, use [J, (7)]. Let $A$ be the largest eigenvalue of squared removal by $\omega_{m-a}$ minus $pP_a^++rP_a^-+sW'_a$ as quadratic forms, $p,r\ge0$. This gives
$$
 dS_{m-a}^2\le A+(p+r)K^2+32as/m+R(a,a;s,0).
$$
Indeed at outside degree $w$ and active primitive degree $u$, with $l=(32-w-u)/2\ge0$ integral and $l+u\le m-a$, the lowering factor squared is $l(m-a-u-l+1)$, and a projection price is paid only at $u=0$. The first computation tests the least $u$ of the required parity and, for even $w$, the alternative $u=2$, decreasing the gain by $m-a$. Here $m-a\ge17$, so these choices fit, and larger primitive degree cannot improve the gain. The replay enumerates all admissible degrees.

## Nested tests including the shorter strings

Use $b$ from the first table, $n=m-b$, and for each of the 124 lines
$$
 [m,b,c,20y,10^4 p,10^4 r,10^4 A,10^4 F',10^4 s,10^4 z,10^6 T']
$$
of **shortnest.json** put $L=\iota_{\omega_n+y(\omega_{m-c}-\omega_n)}$. Here $0<c<b$, $0<y<1$, and the four projection prices are nonnegative. Check the strict inequality
$$
 \begin{aligned}
 L^*L&\prec D_0 I+p P_c^++r P_c^-+A P_b^++F' P_b^-+s W'_b+z W'_c,\\
 D_0&=T'-(p+r+A+F')K^2-32(bs+cz)/m .
 \end{aligned}
$$
Consequently by (4), the occupation estimate and the top mode,
$$
 (1-y)S_n+yS_{m-c}\le\sqrt{(T'+R(b,c;s,z))/d}. \tag{6}
$$

For the check split into groups of $n,B=b-c,c$ pairs. At last-group particle number $l=0,\ldots,2c$ and first and middle primitive degrees $0\le u\le\min(32,n)$, $0\le v\le B$, take $R'=(32-l-u-v)/2$ a nonnegative integer. The divided products on unit primitives have $R'-j$ first raises and $j$ middle raises. Use the full interval
$$
 \max(0,R'+u-n)\le j\le\min(R',B-v).
$$
In particular one cannot always start at zero at the two smaller dimensions. Empty intervals give no block. The identity has diagonal $M_j=\binom{n-u}{R'-j}\binom{B-v}j$. Use [J]'s divided-power matrices with these sizes: the occupations multiply $M_j$ by $w=l+v+2j$ and $l$ respectively. The $P_b^\pm$ entries are diagonal, $M_j\binom n{R'-j}/N$ at $u=0$ and the indicated $w$. The $P_c^\pm$ entries are $M_j M_k/N$ at $u=v=0$ and the indicated $l$. All other projection entries vanish.

In these coordinates $L^*L$ has diagonal and consecutive $(j,j+1)$ entries
$$
 \begin{aligned}
 &M_j[(R'-j)(n+1-u-R'+j)+y^2 j(B-v-j+1)],\\
 &y M_j(R'-j)(B-v-j).
 \end{aligned}
$$
This follows by lowering the first factor with coefficient $n-u-(R'-j)+1$ when $R'>j$, or the second with coefficient $y(B-v-j+1)$ when $j>0$. The replay takes inner products of the lowered columns directly. Multiply the difference by $m10^{10}N$ and verify positive definiteness in both pivot orders. There are 22460 blocks and 37674 positive pivots.

## From partial sums to a contradiction

Let $U_j$ collect the upper bounds on $S_j$ with $U_0=0$. We may take suffix minima at any stage. For closed cells $[l,r]$ covering $[0,U_n]$ suppose $l\le S_n\le r$. Tighten $U_n$ to $r$ and apply (6) with $S_n$ replaced by $l$, then take suffix minima again. If $U_n<l$ discard this cell. Otherwise seek a decreasing nonnegative vector $v$ whose partial sums dominate these bounds with $\sum v_i^2<1$. This is impossible for a feasible cell, since setting $a_{m+1}=0$ gives
$$
 1=\sum_{i=1}^m(a_i-a_{i+1})S_i\le\sum_i a_i v_i\le\sqrt{\sum_i v_i^2}.
$$
Pool consecutive differences into blocks of nonincreasing mean as in [J], or independently take the largest forward secant slope successively. Pooling at an increase raises intermediate sums and preserves the endpoints; a maximum secant dominates intervening bounds and leaves no larger subsequent secant.

If needed, use $z=a_{n+1}$, $0\le z\le r/n$. Sorting gives the stronger bounds
$$
 V_i(z)=\min\{U_i,r+(i-n)z\}\qquad(0\le i\le m).
$$
One method tests both ends and all knots $(U_i-r)/(i-n)$ inside, $i\ne n$. Between knots the bounds are affine; interpolate the two dominating vectors, using convexity of squared norm. Bisect the original cell if needed. The other method bisects in $z$, taking the left endpoint at $i<n$ and the right at $i>n$, and trisects the original cell if needed. This proves coverage by intervals, independently of any search mesh.

Use the rounding of [J]: round roots up by $(1+\lfloor S\sqrt{t}\rfloor)/S$ for radicand $t$ and round bounds after division by $y$ in (6) up on this grid. Use lower grid split points. The first method uses $S=10^{10}$ with $1/j$ moved outside the root in $P$, and $j$ outside in the resulting bound. At knots with denominator $q'$ in grid units, use heights scaled by $q'S$ and round each block contribution to the squared norm up to an integer before comparing to $(q'S)^2$. The second uses $S=2^{42}$ with $P$ as displayed and $j^2$ inside the next root. For the single-prefix prices round the root of $R^2/d^2$ directly; for (6) take $1/10000$ outside the occupation root and $20^2$ inside the final root to bound the right side multiplied by 20. Round $r/n$ up on the grid; the secant costs are exact. In the 26 bounded rows the two procedures exclude the whole range in 265 and 467 final cells respectively. This gives the first bound in (5).

# The excess above $x$

For a bounded row, suppose the second part of (5) fails. Take the $s$ eigenvalues $y_j>x$, with orthonormal modes $g_j$, so $2\le s\le496/x$ and $T_0=\sum y_j>t_1=d+(s-1)x$. Use [V, (6)] with
$$
 E_j=R_1(g_j),\quad E=\sum E_j,\quad H_0=\sum\iota_{g_j}^*\iota_{g_j},\quad
 v=\|(H_0-T_0 I)Z\|^2/T_0 .
$$
The constants are
$$
 \begin{aligned}
 e'&=c_m[(d-1)^{-1}+(s-1)/(x-1)],&
 z_0&=32s/m+\sqrt{2s\gamma(e'-s/m)},\\
 L_*&=\min\{16e',s-1+16c_m/(t_1/s-1)\},&
 c&=2[1+(s-1)x/d]/m .
 \end{aligned}
$$
Use (1) and the decreasing upper chord on $[x,d]$ to get $E\preceq e'I$. Centered Cauchy gives $\operatorname{Tr}E\rho\le z_0$ since $\operatorname{Tr}E^2\le2se'$. The summed one-body action $\Gamma(E)$ on 32 particles is between zero and $2L_* I$: each term has norm at most its one-body trace 2, the term of highest $y_j$ at most $32c_m/(t_1/s-1)$, and the total at most $32e'$. Hence the standard deviation is at most $L_*$. Use the derivation identity from [V] with trace correction
$$
 \sum_j y_j\operatorname{Tr}(E E_j)\ge x\operatorname{Tr}E^2+\sum_j(y_j-x)\operatorname{Tr}E_j^2
 \ge 2(xs^2+T_0-sx)/m\ge cT_0
$$
by positivity of cross traces and $T_0\le sd$. Thus the normalized occupation after one removal is at most $z_0-c+L_*\sqrt{v/t_1}$.

For degree 31 or 32 the restoring count after $i+1$ removals is at most $q+i$. Use [H,V] with $b_i'=1-2(i+1)/[i(q+i)]$. Descend on degree 31 from $B_{16}=0$:
$$
 B_i=1+b_i' B_{i+1}+(31-2i)e'/i,\qquad i=15,\ldots,1.
$$
For $l\le v\le u$ ascend on degree 32:
$$
 \begin{aligned}
 z_i&=\min\{(32-2i)e',B_i z_{i-1}/t_i\},\\
 z_1&\leftarrow\min\{z_1,z_0-c+L_*\sqrt{u/t_1}\}
 &&\text{only at step one for finite }u,\\
 t_{i+1}&=(t_i-1-z_i/i+l\,1_{\{i=1\}})/b_i',\qquad 1\le i\le16 .
 \end{aligned}
$$
Here $B_i$ bound consecutive removal mass ratios above, so commutation with orbital removal gives the second bound for $z_i$, the normalized occupation bound. The $t_i$ give lower ratio bounds, with the gain at step one from $\|H_0 Z\|^2=T_0^2+vT_0$. Use [V]'s rounding: try the full line, then where needed bisect in $\sqrt v$ up to 3 and separately test the remaining ray, rounding the root of $1/t_1$ up and each new ratio bound down on the first grid. Independently use trisection in $v$ up to 16 and the remaining ray, expand $B_i$ as a sum, rounding the root of $L_*^2u/t_1$ and $z_i/i$ up and each new ratio bound down on the second grid. For all 3374 counts, using 3537 and 3666 accepted intervals respectively, all next ratios through $t_{17}$ are positive. This contradicts zero mass after 17 removals, proving (5).

# Two shifted rows

Put $p=240/[m(m-1)]$ and $J=\Gamma(\rho-\mu I)/2$ on two-forms. For $a=0,33/50$ use
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)]\ge0. \tag{7}
$$
By (5), expanding the trace in an eigenbasis of $D$, it suffices to bound the squared action of $D-pI-aJ$ on every unit eigenmode $g$ at $y>x$ by $(d-p+a t)^2$. This is immediate at zero. At $a=33/50$ it suffices to check
$$
 (y-p)^2-2a(y-p)r(y)+a^2 u\le(d-p+a t)^2
$$
where $r(y)$ bounds the expectation of $J$ below and $u$ its second moment above. The left side is convex for each affine bound used below. By [H,U] use the restoring bound $r(y)=y/q-\mu$. For the four unbounded rows take $u=\max(\mu,1-\mu)^2$ and check $x,d$. For the other rows use $u=\gamma/[8(x-1)]$ by [H] and (1), and apply the restoring bound from $x$ to $y_0=d-1/20$, including the endpoints.

For $y_0\le y\le d$ we have
$$
 \langle g,Jg\rangle=\sum_i a_i^2(p_i-\mu)
 \ge -\sqrt{\gamma(c_m/(y_0-1)-1/m)/2} .
$$
Indeed center both factors and use $\sum a_i^4\le\max a_i^2$ and (1). This suffices for 20 bounded rows by substitution at $d$ (the upper bound increases with $y$). The replay clears the square root after dropping the favorable $a^2t^2$ on the right.

For the first three bounded rows at each of $m=38,39$, use [J, (10)] instead. With $s=f_d'(\mu)>0$ and $b=(d/U-f_d(\mu))/s$, take
$$
 r(y)=b-(d-y)/3 .
$$
Indeed $(\sum a_i)^2\le U/y$ by (4) and $(\sum a_i)^2\sum a_i^4\ge1$ by Hölder. Check $-\partial_y f_y(z)\le s/3-1/U$ for $0\le z\le1$ as below. Use also the upper tangent at $\mu$ for $f_d$. Weight (2) by $a_i^2$ and sum:
$$
 y/U\le\sum_i a_i^4
 \le f_d(\mu)+s\langle g,Jg\rangle+(s/3-1/U)(d-y).
$$
This proves the stated choice. Check at $y_0,d$, again omitting $a^2t^2$ at $d$ in the replay.

Specifically, writing $N,D$ temporarily for the numerator and denominator in (2), verify positivity of
$$
 (s/3-1/U)D^2+(\partial_y N)D-N\partial_y D
$$
by tensor Bernstein coefficients of degrees four in $y$ and five in $z$ on the indicated rectangle. Independently divide $[0,1]$ into 64 equal closed intervals $[l,h]$. The denominator increases in $y$ and is concave in $z$, so set $L=\min(D_{y_0}(l),D_{y_0}(h))$. Use
$$
 -\partial_y f_y(z)\le\frac{h(1-l)}{L^2}
 \max\{0,(h+\tau d)[2d(\tau+(1-\tau)h)-2l^2]-\tau L\}
 <s/3-1/U
$$
by substitution. This finishes (7) without any commutation hypothesis on $D$ and $J$.

# Integer comparison and equality

Use exactly [U, Integer certificates] at $r=7$ with (7) as its two shifted rows. The 30 lines of **sharp14.jsonl.gz** (read the left half of the interval table then the right) are
$$
 [m,1000\gamma,h,100x,1000\alpha,10000t,V,W,D',J',Y].
$$
The four entries of $V/10^9$ give $\sigma$ and the three paired caps. The pairs of integers in $W$ give the initial caps on $R_2(*A_i)$ followed by $R_2(A_i)$ in increasing slot order in each group. Substitute $d$ for the third in the bounded rows.

Use the five norming equations, $F-f$, 1, mixed weights and projections, moves of two and three pairs and the self comparison on slot 0. For self weights and square projections on the last slot use $A_2$ at $m\le32$ and $Z$ otherwise. Follow with the mixed matrices, removal matrices and cubic groups of [T,U]. In particular the one-pair sandwiches have precisely the three directions $0\to1,0\to2,1\to2$. Finish with (7) at zero and $33/50$ in that order and, when $\alpha>0$, append $\Delta-\alpha$.

Multiply entries of $Y$ outside the zero-based list $J'$ by $D'>0$. Leave the first five multipliers free. Read all others as lower triangles by rows, reflecting and using trace pairing. The two checks, in raw traces and in transfer and complementary cubic coordinates, verify positive definiteness including scalar blocks by opposite orders of integer elimination and exact cancellation including constants. Across the 30 records there are 24005 multipliers, 6575 positive definite blocks, 11285 positive pivots and 3363 zero coordinates. The contribution from 1 is strictly positive and all others are nonnegative at the supposed maximum. This contradiction excludes every nonpaired maximizing triple. The paired trial attains the bound; any maximizing state supplies a maximizing triple. This proves Theorem 2.

## Reproduction

Keep all earlier programs in the same directory and the data compressed. Use Python 3.10+ with assertions enabled. The replay can use gmpy2. Only the last diagnostic needs NumPy.

~~~sh
python3 -B verifysharp14.py
python3 -B replaysharp14.py
python3 -B checksharp14.py
python3 -B checkpairmode.py
python3 -B checkmixedmode.py
~~~

The controls check 23979 ordinary paired entries, 810 determinant moves, 30 shifted and 26 purity cases, 300 cap differences and 78 boundary probes. They reject 162 record or coverage changes and 744 altered prices. They check (3) at 84 tensor interpolation nodes, eight saturating examples by direct determinant contraction and, per sine dimension, eight direct projections (1645 tuples), rejecting four polynomial changes in total. There are also 24 complex mixed samples of both parities in total. The searches and numerical diagnostics are not needed for either proof.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[R] M. R. Christiansen, [A Correlational Bound for Eigenvalues of Fermionic 2-Body Operators](https://arxiv.org/pdf/2505.21167v1), Theorem 1 and Proposition 5.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/complete30.pdf).
* [T] [Degree 32, excess polynomial and comparison rows](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/thirtytwo.pdf).
* [M] [Individual occupation and partial sums](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/major32.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/unequal32.pdf).
* [V] [Covariance and the 14/18 split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/covar32.pdf).
* [J] [Joint prefix tests and the 16/16 split in 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/joint90.pdf).
* [B] [Twenty-two fermions and an individual mode bound](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/close56.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/bd25a2707b1ca82a86f9e2a8b9b443fa27aad0ef/six231.pdf).
