---
title: "A coupled phase bound and Yang pairing in 72 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication with increasing determinants orthonormal. The inner product is linear in the second slot. Put $R_j(Z)=Z[j]Z[j]^*$ with $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=j$, $|J|=\deg Z-j$. The trace on unit inputs is $\binom{\deg Z}j$ as in [Q].

**Theorem.** For every complex unit 32-form $Z$ on $\mathbb C^{72}$,
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le f=\binom{16}7\binom{27}7\bigg/\binom{36}7 .
$$
The maximizers are precisely the normalized sixteenth pairing powers, up to phase and orbital unitaries. Competitors are unrestricted. With [F,N], this covers the 14/18 split of 32 particles in even dimensions 34–62 and from 72 onward. Our remaining gaps at 32 particles are 14/18 at 64–70 and 16/16 at 56–88, even only. The general conjecture remains open.

In the proof we retain the cosine and sine contributions of the **same** paired test to control the first level at intermediate overlaps. We also strengthen [F]'s estimate in the six outside orbitals using the linear coefficient of a bounded cubic.

# Proof of the theorem

Take $m=36$, half-degrees $j=(7,9,20)$ and unit inputs $A_i$ of degree $2j_i$. As in [U,S], maximize $F=|[A_0 A_1 A_2]|^2$ where brackets give the volume coefficient. For fixed $A_2$ the maximum is the common top eigenvalue in the theorem at $Z=*A_2$, by the singular value characterization. The trial of common normalized pairing powers gives $f$. Suppose a maximizing triple is not simultaneously paired. Normalize volume to $\lambda\sqrt f>0$, $\lambda\ge1$. Use the norming equations and the moves of [S]: one to three pairs $0\to1,0\to2,1\to2$, and just two or three pairs $1\to0$. Moves to 2 have short sum at most 15 [C]. Between the other slots the minimum becomes 4, 5 or 6 [U], except for the exchange of 7 and 9. Thus no 16/16 estimate is assumed. The self test at slot 0 uses [C].

Use $E_i=e_{2i-1}e_{2i}$, $\omega=\sum_i E_i$ and $P_{16}=\omega^{16}/(16!\sqrt{\binom{36}{16}})$ in any orthonormal frame. Let $\iota$ denote adjoint exterior multiplication. We will show
$$
 |\langle P_{16},Z\rangle|\le K,\qquad
 \|\iota_\omega Z\|^2\le U=300+36(K^2-\delta)
$$
for $K=0.2858,\ \delta=0.462$. All decimals are exact.

# Four inequalities on the slice

Use $s=\sum_{i\in I}d_i$ for a uniform 16-subset of the 36 positions. The real coefficients satisfy $\sum d_i=0$, $\sum d_i^2=1$. Put $\nu=\mathbb E s^2=16/63$ and $S=s/\sqrt\nu$. A function represents a vector on the whole-pair determinants with coefficients divided by $\sqrt{\binom{36}{16}}$. In particular $e^{its}$ is a unit paired power for every real $t$. Centered Cauchy gives $|s|\le\sqrt{320/36}<2.99$.

For the calculations let $P,F_s,H$ be polynomials of $s$ given by the integer lists below divided by $10^{13}$. For $P$ and $F_s$ use odd powers from one through nine. For $H$ use even powers from zero through eight.
$$
 \begin{aligned}
 P:&\ (16894055756798,-8011315552800,1118391755823,\\
   &\qquad -68188435561,1708842010),\\
 F_s:&\ (7599998701312,-731619446821,21122937551,-288559678,2070111),\\
 H:&\ (9999981488726,-2887897076349,138917190246,-2647535515,23864404).
 \end{aligned}
$$
Use the uniform approximations
$$
 \begin{aligned}
 |P-\sin(1.69s)|&<\epsilon=0.00151 &&(|s|\le2.99),\\
 |F_s-\sin(0.76s)|,\ |H-\cos(0.76s)|&<0.00001 &&(|s|\le3).
 \end{aligned}
$$
By parity it suffices to use the positive half intervals. Subtract the approximant from the Taylor polynomial through degree 28 and use absolute Bernstein coefficients on 64 equal intervals, adding $(td)^{29}/29!$ for frequency $t$ and radius $d$. Independently use degree 30 with $(td)^{31}/31!$ and sum the absolute terms about the midpoint at the half-width on 256 intervals. In units of $10^{-10}$ the resulting upper bounds are $(14915578,3762,18512)$ and $(14915577,3762,18519)$ respectively.

Use the orthogonal levels of primitive degree $2l$ as in [K,U], writing $\Pi_l$ for their restrictions to the whole-pair subspace. With
$$
 A=1/25,\quad C=217/200,\quad L=0.3214,\qquad
 g_l=\frac{300-(16-l)(21-l)}{36},
$$
set $b=Cg_2-1=89/3600$ and $c=Cg_3-1=1187/1200$. We need
$$
\begin{aligned}
 (\mathbb E[SP])^2-\|\Pi_0P\|^2/A-\|\Pi_2P\|^2/b-\|\Pi_{\ge3}P\|^2/c&> L,\\
 \mathbb E H&>0.9274,\\
 \mathbb E[sF_s]&>0.17936,\\
 (\mathbb E H)^2+(\mathbb E[S F_s])^2-29\|\Pi_1H\|^2-\mathbb E[H^2+F_s^2]&>-0.0096.
\end{aligned}
$$
In particular $\mathbb E[S F_s]>0.35585$ by squaring. To compute the squared projections from the inclusion matrices of $j$-subsets in 16-subsets ($j=0,1,2$), use squared singular values $\binom{16-l}{j-l}\binom{36-j-l}{16-j}$ on levels $0\le l\le j$ by primitive lifting [U]. The marked moments and Newton recurrence [K,N] give identical expansions with $103,7,12,103$ terms after using the first two power sums.

Apply the four-draw certificate of [K] to each left side. Write $p_j=\sum d_i^j$. A product of at most four such power sums with $j\ge3$ is the expected monomial of exponents $j-2$ on independent draws assigning mass $d_i^2$ to $d_i$, padding with zero exponents. Average over permutations of the four exponents. For each longer product subtract the absolute coefficient, since $|p_j|\le1$. Test the resulting polynomial on $[-1,1]^4$ with separate degree 20, as in [K]. The minimum coefficients rounded down in billionths are $321546990,927486949,179363446,-9563358$. The replay substitutes $\pm u/(1+u)$ in each variable and clears denominators after subtracting the proposed lower bound. Both tests use 135751 sorted indices per polynomial, including endpoints via the top degrees. The first implementation adds 1 to each polynomial and subtracts it from the reported bound to reuse the earlier checker; the replay adjusts the earlier fixed threshold before substitution.

# Bounding paired overlap

Rephase $Z$ in an arbitrary frame so the paired coefficient is $a\ge0$. Write $Z=X+\mathrm iY$ in the pairing real structure of [K], so $X_0=aP_{16}$, $Y_0=0$ and $W_l=\|Z_l\|^2=\|X_l\|^2+\|Y_l\|^2$ on the full levels. Suppose all absolute paired coefficients are bounded by $k$. For $B=X,Y$ separately put
$$
 V(k)=(k+\epsilon)^2/L,\qquad Q_B=A\|B_0\|^2+b\|B_2\|^2+c\sum_{l\ge3}\|B_l\|^2 .
$$
Then $\|B_1\|^2\le V(k)+Q_B$. Indeed for $B_1\ne0$ diagonalize its direction as $S$ in a pairing-preserving frame [K]. The sine is the difference of two paired powers divided by $2\mathrm i$, so its pairing with $Z$, hence also with $B$, has modulus at most $k$. With $v=|\mathbb E[SP]|$, weighted Cauchy on the other levels and then on two scalars gives
$$
 v\|B_1\|\le k+\epsilon+\sqrt{(v^2-L)Q_B}\le v\sqrt{V(k)+Q_B}.
$$
The two directions may use different frames.

Use the initial tests of [A,U,S] for the six two-body caps, the paired coefficient bounds $\eta_0,\eta_1$ and the real sum bound $T=3\sigma/(2-\sigma)$ with the allowed phases. The exact parameters are
$$
 \sigma=0.721021663,\quad \eta_0=0.727767394,\quad
 \eta_1=0.667406614,\quad e=0.0265 .
$$
For the third coefficient, take a frame maximizing $a$, with value $y$. We have $y<1$ since a paired last input forces simultaneous pairing [U]. Suppose $y>K$. The real paired overlap has derivative zero along every paired phase, so $Y_1=0$ (use its direction if nonzero). Hence
$$
 W_1\le V(y)+Ay^2+bW_2+c\sum_{l\ge3}W_l .
$$
Use the prices of [S]. For $1\le l\le9$ put
$$
 \begin{aligned}
 p_l&=\frac{\binom7l}{\binom{29}l},\qquad q_l=\frac{\binom9l}{\binom{27}l},\qquad
 h_l=\frac{\binom{20}l}{\binom{16}l},\\
 B_l&=\frac{h_l[(K+e)p_l+(K-e)q_l+2\epsilon_l p_lq_l]}{K^2-e^2-p_lq_l},
 \qquad \epsilon_1=-1,\quad\epsilon_l=1\ (l>1).
 \end{aligned}
$$
Above level nine take $B_l=0$. Check positive denominators and $0<e<K<1<T$. Set
$$
 \theta=\min\left\{\frac{B_1-B_2}{1+b},\frac{B_1-\max_{3\le l\le9} B_l}{1+c}\right\}>0 .
$$
Here the **second** entry is smaller. Keeping $\theta W_1$ separate leaves a common upper price $B_1-\theta$ after adding the costs for levels two and above. Thus
$$
 \sum_{l\ge1} B_l W_l\le M(y)=(B_1-\theta)(1-y^2)+\theta[V(y)+Ay^2].
$$
By [S, Two overlap tests] the unequal-price Schur inequality requires
$$
 [K-y+(1-K+e^2/(1+K))t^2]M(y)\ge2t^2(1-y)^2
$$
for some $0\le t\le t_*=(T-y)/2$, half the real short sum. The difference is affine in $t^2$, strictly negative at zero, and strictly negative at $t_*$ by the degree-four Bernstein test on eight equal intervals of $[K,1]$. Independently use 4096 closed intervals as in [S], bounding the bracket and the first summand of $M$ at the left endpoint and the second summand and right side at the right endpoint whenever the bracket bound is nonnegative. This contradiction proves the paired bound $K$ in every frame, also for the complementary last input.

# A coupled phase test

Return to an arbitrary frame. Put
$$
 x=\|X_1\|,\qquad u=\|Y_1\|,\qquad
 w=\sum_{l\ge2}W_l=1-a^2-x^2-u^2,\qquad G=\sum_{l\ge2}g_l W_l .
$$
The squared lowering gains are $(16-l)(21-l)$, so the full squared gain equals $300+36(a^2-G)$. Suppose $G<g(a)=\delta-K^2+a^2$. Since $g_l$ is increasing for $2\le l\le16$, the estimates for $X_1$ and then for both first levels give
$$
 u^2>r(a)=1-(1+A)a^2-V(K)-C g(a),\qquad r(a)<V(K).
$$
Indeed $Q_X+Q_Y\le Aa^2+CG-w$, and one uses either $Q_X$ alone or the sum before canceling $w$.

With $a_i=\binom{16}i/\binom{36}i$, [U] gives
$$
 \nu^2\mathbb E S^4=3(a_2-2a_3+a_4)+(a_1-7a_2+12a_3-6a_4)\sum d_i^4 .
$$
The slope is negative, so $\sum d_i^4\ge1/36$ gives $\mathbb E S^4<(43/25)^2$, also checked by reconstructing the affine formula from contrasts of sizes 1 and 18. For $u>0$ use a pairing-preserving frame diagonalizing $Y_1=u S$. The real overlap with $e^{itS}$ has value $a$ and derivative $u$ at zero, and absolute second derivative at most $43/25$. Evaluating the lower Taylor parabola at $25u/43$ gives $u^2\le(86/25)(K-a)$ [V], true also at $u=0$.

For the remaining amplitudes, use the same direction at a fixed frequency in the unstandardized sum:
$$
 K\ge\operatorname{Re}\langle e^{\mathrm i\,0.76s},Z\rangle
 =\langle\cos(0.76s),X\rangle+\langle\sin(0.76s),Y\rangle .
$$
Replacing the two functions by $H,F_s$ costs at most $0.00002$. The constant and imaginary first level contribute at least $0.9274a+0.35585u$. For the rest use weighted Cauchy with
$$
 \begin{aligned}
 30\|\Pi_1 H\|^2+\|\Pi_{\ge2}H\|^2+\|\Pi_{\ge2}F_s\|^2
 &\le\mathbb E[H^2+F_s^2]+29\|\Pi_1 H\|^2\\
 &\quad-(\mathbb E H)^2-(\mathbb E[S F_s])^2<0.0096 ,
 \end{aligned}
$$
where $S$ is a unit first-level vector. Consequently
$$
 0.9274a+0.35585u\le K+0.00002+\sqrt{0.0096(x^2/30+w)} .
$$

On a closed interval $[l,h]\subset[0,K]$ put $g=g(h)$ and $r=r(h)$, upper and lower bounds respectively. Exclude $r>V(K)$ or $r>(86/25)(K-l)$. Otherwise check $r>0$. Now $w\le36g/34$ and
$$
 x^2/30+w\le B=\big[1-l^2-r+29(36/34)g\big]/30 .
$$
Check $0.9274l+0.35585\sqrt r>K+0.00002+\sqrt{0.0096 B}$, a contradiction. On 2858 intervals of length $0.0001$ the three tests succeed in order on 1862, 662 and 334 cells. For the last test take a lower bound on $\sqrt r$ by subtracting one grid unit from the upper rounding at spacing $10^{-10}$, check the sign, then square. Independently bisect from $[0,K]$ and clear both radicals by squaring twice with sign tests (10 terminal cells). This proves $G\ge g(a)$ and hence the bound $U$.

# Six outside orbitals

Use local notation for this lemma. Let $A,D$ be complex scalars, $B$ a two-form and $C$ a four-form on a complex six-space with unit volume element $V$. Put $E_i=e_{2i-1}e_{2i}$ in any orthonormal frame. Suppose
$$
 \left| A+\left\langle B,\omega\right\rangle+
 \left\langle C,\omega^2/2\right\rangle+D\langle V,\omega^3/6\rangle\right|\le 1
$$
for every $\omega=\sum_{i=1}^3 z_i E_i$ with $|z_i|=1$. The pairing is linear in the second slot. Set $a=|A|$, $z=|D|$, $u=\|B\|^2$ and $v=\|C\|^2$. We strengthen [F] to
$$
 16a^2+15u+(38/3)v+(38/7)z^2\le16 .
$$
Recall from [F] that
$$
 a+z\le1,\quad u+v\le1,\quad u\le\min(1-a,(1-z)^2),\quad
 v\le\min(1-z,(1-a)^2).
$$
For clarity, the estimate $v\le1-z$ follows by reversal: conjugate the phase expression and multiply by $\langle V,\omega^3/6\rangle$. By the complementary coefficients in [F] this interchanges the two endpoint moduli and interchanges the two middle forms up to signed conjugate complement. Thus $u\le1-a$ applies in reverse.

Take the canonical basis of $B$ with nonnegative canonical coefficients, and take $z_i=t$ for all three phases. The resulting cubic has modulus at most 1 on the closed disk by the maximum principle. Its derivative at zero is the sum of the canonical coefficients. For $a<1$ this is at most $1-a^2$ by composing with the disk automorphism sending $A$ to zero and applying Schwarz's lemma. For $a=1$ the polynomial is constant. Averaging out the other two phases bounds each coefficient by $1-a$. Thus the decreasing list is weakly majorized by $(1-a,a(1-a),0)$, giving $u\le(1-a)^2(1+a^2)$ by convexity.

For $a\ge3/5$ use $u\le1-a$ and $v,z^2\le(1-a)^2$; the resulting quadratic $16a^2+15(1-a)+(380/21)(1-a)^2$ is convex and at most 16 at both endpoints. For $a\le3/5$ check closed squares of side $1/150$ with lower left $(l,h)=(i,j)/150$, $0\le i<90$, $0\le j<150-i$. This covers the triangle boundary as well. Put
$$
 u_*=\min((1-l)^2(1+l^2),(1-h)^2),\qquad
 v_*=\min(1-u_*,(1-l)^2,1-h).
$$
Both bounds for $u$ decrease in the corresponding variable. For $u\le u_*$ the maximum allowed by $v\le\min(1-u,(1-l)^2,1-h)$ of the weighted middle sum is bounded by $15u_*+(38/3)v_*$ since $15>38/3$. Use the upper right corner in the two endpoint terms. The greatest resulting bound is $1508332912/94921875<16$. The replay instead subdivides $[0,3/5]\times[0,1]$ into quarters recursively, omitting cells strictly beyond $a+z=1$ and certifying 56 cells.

Return to the 32-form and pair the first 66 orbitals by $\omega_{33}$. At outside degree $2j$ project onto the active unit paired power of half-degree $16-j$, leaving an outside form of squared norm $X_j$. Expanding the full pairing power as in [F] gives the hypothesis of the lemma with the four projected forms scaled by $\sqrt{w_j}/K$ (conjugating scalars as appropriate), where
$$
 w_j=\binom{33}{16-j}/\binom{36}{16},\qquad
 (w_0,w_1,w_2,w_3)=(19/119,152/1071,40/357,4/51).
$$
Multiplying the conclusion by $18K^2/(16w_0)$ yields
$$
 18X_0+15X_1+10X_2+3X_3\le(18\cdot119/19)K^2 .
$$
On the projected lines the squared lowering gains are $288,285,280,273$; off these lines at even outside degree the gain drops by at least 33. At outside degrees $1,3,5$ the largest gains are $270,266,260$. Hence
$$
 \|\iota_{\omega_{33}} Z\|^2\le270+(18\cdot119/19)K^2 . \tag{1}
$$

# Conditional bounds

Set $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/36$, $\Delta=\operatorname{Tr}(\rho-\mu I)^2$. Use each closed interval $\alpha\le\Delta\le\gamma$ in the table, with a zero upper entry indicating no upper bound.
$$
\begin{array}{rrrrr}
 1000\gamma & h & 100x & 1000\alpha & 10000t\\\hline
0&0&535&1200&380\\
1200&961&430&500&215\\
500&989&401&320&281\\
320&1000&387&215&257\\
215&1011&379&156&211\\
156&1016&374&123&180\\
123&1020&370&100&160\\
100&1024&367&84&145\\
84&1026&366&72&133\\
72&1028&365&63&123\\
63&1029&363&56&115\\
56&1030&363&49&109\\
49&1031&361&40&102\\
40&1033&360&30&92\\
30&1035&358&15&80\\
15&1038&356&0&57
\end{array}
$$

Let $d$ be the initial cap on $D$ for the first row and $16-240/36-h/36^2$ otherwise. As in [S, (5)] we need
$$
 D\preceq d I,\qquad \sum_i(\lambda_i(D)-x)_+\le d-x . \tag{2}
$$
At $h=0$ use the initial and ordinary spectral tests of [U], checking both polynomial coefficients and individual counts. Else use only the upper bound on $\Delta$ for (2).

## Partial sums of a leading mode

In a bounded row, suppose a top eigenvalue is at least $d$. In the canonical frame let $a_i$ be the decreasing nonnegative coefficients of its unit eigenmode. Write $S_j=\sum_{i\le j}a_i$ and $\omega_j=\sum_{i\le j}E_i$. By testing $D$ on $\omega_j$,
$$
 dS_j^2\le\|\iota_{\omega_j} Z\|^2 .
$$
Use the bound $U$ for $j=36$ and **(1)** for $j=33$. For $1\le j<36$ put
$$
 P=\mu+\sqrt{\gamma(36-j)/(72j)},\qquad \tau=19/21,\quad
 f_y(p)=\frac{(p+\tau y)p(1-p)}{y^2[\tau+(1-\tau)p]-(2y-1)p^2}.
$$
The first $j$ pair occupations have average at most $P$ by centered Cauchy. Use [S, (1),(2)] at $q=21$:
$$
 S_j\le j\sqrt{f_d(P)}\quad(P\le13/25),\qquad
 S_j\le j\sqrt{5/[21(d-1)]}\quad\text{otherwise}.
$$
In the first case check the increasing majorizing tangent by the double-root test at $P$, independently by concavity on $[0,1]$ and positive derivative at $13/25$ as in [S]. Apply Cauchy after averaging.

For $4\le b\le11$ put $n=36-b$ and $G_j=(16-j)(n-15+j)$, $0\le j\le b$. For $0\le i<b$ set $s=(G_{i+1}-G_i)/2$, $A=G_i-2is$. Then
$$
 d S_n^2\le A+32sb/36+|s|\sqrt{2\gamma bn/36}.
$$
Indeed, on outside degree $w=2j$ the greatest squared lowering gain on the active $n$ pairs is $G_j$, and on $w=2j+1$ it is $(15-j)(n-15+j)$, at most $(G_j+G_{j+1})/2$. The affine function $A+sw$ dominates all gains by discrete concavity. The mean outside occupation differs from $32b/36$ by at most the displayed root by centered Cauchy. The replay tests $l(n+1-u-l)-sw$ directly at every admissible primitive degree $u$, $2l+u=32-w$, $l,u\ge0$, $l+u\le n$.

Take suffix minima with $S_0=0$. Pool increasing adjacent slopes as in [S], and independently take the largest forward secants. This gives decreasing nonnegative $v_i$ with $\sum_{i\le j}v_i\ge S_j$. The two grids for rounding roots upwards are as in [S], with spacings $10^{-10}$ and $2^{-42}$. The first moves $1/j$ outside the root in $P$, takes $j$ outside the next root, and rounds the occupation root before multiplying by $|s|$. The second puts $j^2$ inside the root in the sum bound, takes $P$ as written and rounds the occupation root with $s^2/d^2$ inside. With either convention the greatest $\sum v_i^2$, rounded up to ten decimals, is 0.9999218621. This contradicts
$$
 1=\sum_{i=1}^{36}(a_i-a_{i+1})S_i\le\sum_i v_i a_i\le\sqrt{\sum_i v_i^2},
 \qquad a_{37}=0 .
$$

## Excess and shifted tests

For the bounded rows use the recurrence of [S, The excess above $x$] at $m=36,q=21,c_m=5/21$, without further changes. In detail, on failure of the second part of (2) there are $2\le s\le496/x$ modes above $x$ with sum $T_0>t_1=d+(s-1)x$. At the first removal [V] and the sharp mode estimate of [S] give the constants
$$
 \begin{aligned}
 e'&=(5/21)[1/(d-1)+(s-1)/(x-1)],\\
 z_0&=32s/36+\sqrt{2s\gamma(e'-s/36)},\\
 L_*&=\min\{16e',s-1+80/[21(t_1/s-1)]\},\qquad
 c=2[1+(s-1)x/d]/36 .
 \end{aligned}
$$
The sum of one-body mode reductions has norm at most $e'$ by the upper chord. The initial normalized occupation is at most $z_0$. After one removal it is at most $z_0-c+L_*\sqrt{v/t_1}$ by the covariance identity with normalized variance $v$ as in [V,S]. With $b_i'=1-2(i+1)/[i(21+i)]$ use the descending degree-31 and ascending degree-32 recurrences of [S] including the gain from $v$ only at step one. The two subdivisions and roundings in [V] give positive lower bounds through ratio 17 for all 1975 counts on 2278 and 2433 intervals respectively. This contradicts zero mass after 17 removals, proving (2).

With $p=240/(36\cdot35)$ use $J=\Gamma(\rho-\mu I)/2$, half the summed one-body action on two-forms. The rows at $a=0,33/50$ are
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)]\ge0 . \tag{3}
$$
As in [S, (7)], use (2) and bound the squared action on a unit mode $g$ at $y>x$ by $(d-p+a t)^2$. This is immediate for $a=0$. At $a=33/50$ check
$$
 (y-p)^2-2a(y-p)r(y)+a^2 u\le(d-p+a t)^2 ,
$$
with $r(y)$ a lower bound on the expectation of $J$ and $u$ an upper bound on that of $J^2$. Use $r(y)=y/21-\mu$ from $x$ to $y_0=d-1/20$ or all the way to $d$ for the first row, $u=\gamma/[8(x-1)]$ or $(20/36)^2$ for the first row [H,S]. On $[y_0,d]$ in the last thirteen rows use the centered bound of [S],
$$
 r(y)=-\sqrt{\gamma(5/[21(y_0-1)]-1/36)/2}.
$$

For the first two bounded rows set $s=f_d'(\mu)>0$, $b=(d/U-f_d(\mu))/s$ and use the modified slope
$$
 r(y)=b-\tfrac23(d-y)\qquad(y_0\le y\le d).
$$
Indeed the canonical coefficients of $g$ satisfy $\sum a_i^4\ge y/U$ by Hölder and $y(\sum a_i)^2\le U$. Weight [S, (2)] by $a_i^2$ and sum with the upper tangent of $f_d$ at $\mu$ to obtain
$$
 y/U\le f_d(\mu)+s\langle g,Jg\rangle+(2s/3-1/U)(d-y).
$$
Here use $-\partial_y f_y(z)\le2s/3-1/U$ on the same interval and $0\le z\le1$, verified as in [S] by tensor Bernstein coefficients of degrees $(4,5)$ after clearing the squared denominator, and separately by 64 closed occupation intervals. These are exactly [S]'s derivative tests with $s/3$ replaced by $2s/3$. Since $1-4a/3>0$, all action bounds remain convex in $y$; test interval endpoints, using monotonicity for the constant negative bound. This proves (3).

# Final comparison

Use [U, Integer certificates] at $r=7$ with (3) and the conditional cap $d$ exactly as in [S]. In **tilt72.jsonl.gz** the sixteen records have format
$$
 [36,1000\gamma,h,100x,1000\alpha,10000t,V,W,D',J',Y].
$$
Here $V/10^9$ gives $\sigma,\eta_0,\eta_1,K$ and $W$ gives the six initial caps as numerator and denominator pairs in the order of [S]. Replace the third by $d$ for the bounded rows. Take the five norming equations, $F-f$, 1, the mixed weights and projections, two- and three-pair moves and the self test. Use $Z$ as the last self input. Append the mixed matrices, removal matrices and cubic groups with the indicated one-pair directions. Finish with (3) and, if $\alpha>0$, $\Delta-\alpha$.

Multiply entries of $Y$ outside the zero-based list $J'$ by $D'>0$. The first five multipliers are free. Read the rest as lower triangles by rows, reflecting for the trace pairing. The raw and transfer calculations check positive definiteness by opposite elimination orders and exact cancellation in all coordinates including constants. There are 12895 multipliers, 3599 positive definite blocks, 6111 positive pivots and 1824 zero coordinates. This is impossible with a strictly positive contribution from the constant 1 and all other terms zero or nonnegative. The common paired trial thus maximizes, and all maximizing triples are simultaneously paired, proving the theorem.


# Reproduction

Keep previous scripts in the same directory and leave the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional in the replay.

~~~sh
python3 -B verifytilt72.py
python3 -B replaytilt72.py
python3 -B checktilt72.py
~~~

The controls check 12880 paired entries at ordinary caps, 432 moves on disjoint determinants, 16 shifted and 15 purity cases, 160 cap differences and 45 boundary probes. Eight direct grouped projections (1639 tuples) agree with both polynomial calculations. There are 62 rejections of record or coverage changes, eight failures of altered polynomial tests and two rejections of a strengthened cap (last row with $h$ increased by 20). The numerical search is not used in the proof.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/complete30.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/unequal32.pdf).
* [V] [Covariance and the 14/18 split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/covar32.pdf).
* [J] [Joint prefix tests and the 16/16 split in 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/joint90.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/sharp14.pdf).
* [F] [The 14/18 split at 74 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/six74.pdf).
* [N] [The 14/18 split at 60 and 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ae247072b6be51225c42ba85ec54b38c881cded5/nine62.pdf).
