---
title: "The middle split of 32 fermions in even dimensions 66 through 78"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

In $\mathbb C^{2m}$ give increasing determinants norm one and use ordinary exterior multiplication. Write $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ for the split of a unit complex $32$-form at $j$, with inner product linear in the second entry. Thus $R_j=Z[j]Z[j]^*$ has trace $\binom{32}j$.

**Theorem.** For $33\le m\le39$, with no restriction on the state,
$$
 \lambda_{\max}(R_{16})\le f=\binom{16}8\binom{m-8}8\bigg/\binom m8 .
$$
Equality holds precisely for normalized sixteenth powers of the pairing form $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$, up to phase and orbital unitaries. At trace $601080390$ the values are
$$
\begin{array}{r|r@{/}l}
2m&\multicolumn{2}{c}{f}\\\hline
66&1802625&1798\\
68&101547875&91698\\
70&259748775&213962\\
72&40405365&30566\\
74&55797885&38998\\
76&1141320375&740962\\
78&39443625&23902
\end{array}
$$

**Corollary.** For $m\ge33$ and $1\le r\le15$ the sharp bound for $R_{2r}$ is $\binom{16}r\binom{m-16+r}r/\binom mr$ with the same equality description. Use [T,U] for the other cases. At 32 particles this series leaves the 16/16 split in even dimensions 56 through 64. The general conjecture [Q] remains open; see also [F] for asymptotic results.

We use the previous papers linked below as lemmas. We give a common comparison for seven dimensions. In particular a single bound on each partial occupation sum suffices. The second spectral constraint now allows just the ordinary centered cubic, without an estimate on the occupation of a near-maximal mode. All terminating decimals in the proof are rational.

# Reduction and constants

Assume that a nonpaired $Z$ maximizes the left side. Use the trilinear reduction of [A,T] with half-degrees $(8,8,m-16)$. With signed conjugate complement $*Z$ in the last place, maximize the squared absolute volume bracket $F$ of three unit inputs. This is the same maximum by the split variational principle. Symmetric bilinear polarization with $Z$ fixed gives equal short inputs $B$ without changing the value. The three inputs are still norming under independent variation. Choose phases so that
$$
 B^2=\lambda\sqrt f\,Z,\qquad \lambda=\sqrt{F/f}\ge1.
$$
Indeed the normalized powers $P_j$ of $\omega$ give $\|P_8^2\|^2=\binom{16}8^2\binom m{16}/\binom m8^2=f$. Also $R_1(Z)=2R_1(B)$ by [S]. Moving one to three pairs from either short slot to the other requires only unequal bounds [U], and moving them into the last slot requires only smaller short sums [C].

We prove in every pairing frame, writing $\iota$ for adjoint multiplication,
$$
 |\langle P_8,B\rangle|\le X,\qquad |\langle P_{16},Z\rangle|\le K,\qquad
 \|\iota_\omega Z\|^2\le U .\tag{1}
$$
Here and below use these tables; $S_0$ is a cutoff for the final comparison and $\sigma$ a tail bound.
$$
\begin{array}{r|rrrrrr}
m&K&X&U&S_0&\sigma&D\\\hline
39&.2144&.445&320.46&126&.548&.541\\
38&.2152&.438&307.82&122&.544&.554\\
37&.2175&.432&294.78&119&.539&.566\\
36&.2235&.428&281.01&114&.534&.574\\
35&.2305&.424&267.45&109&.528&.574\\
34&.2375&.420&253.87&104&.521&.573\\
33&.2455&.415&240.40&98&.513&.572
\end{array}
$$

# Pairing bounds

## Signed comparison

Use [T, The signed comparison], including its norming inequalities and the cancellation on primitive level two. We spell out the specialization. Put
$$
 p_i=\binom8i/\binom{m-8}i,\quad c_i^2=p_i\binom{m-16}i/\binom{16}i,\quad
 p=p_1,\qquad \kappa=\frac{m(m-1)}{30(m-8)} .
$$
Take $1\le i\le8$, $c_i>0$. Both $p_i,c_i$ are bounded on the tail by their values at three. We have
$$
 (p_2+c_2^2)/(1-c_2^2)<K<p,\qquad 2\kappa p<1 .
$$
Suppose the maximum absolute last coefficient is $y>K$, necessarily less than one. Use a maximizing frame with the last constant $y$ real and short constant of nonnegative real part. As in [T], the imaginary first level of $Z$ vanishes, so its nonconstant part has groups first, real second, imaginary second and tail. For $y\le p$ the two norming columns in [T, Matrix at the endpoint] must have joint operator norm at least one. Use
$$
 W_y=(1+y)\operatorname{diag}(1+y,p+y,y-p_2,y+p_2,y-p_3)^{-1},
 \quad q_y=\frac{\sqrt{(1-y)(p-y)}}{1-\kappa y}.
$$
The reflection estimate there uses the same slice function with the prefactor $\kappa$ above. As $y$ increases, the weights, the difference of the third and fourth, and $q_y$ are nonincreasing. The first column alone must have norm at least one if $y>p$.

For precision define $v_{ji}$ by [M,T], using $a=m-2i$ and multiplying the following three entries for $j=i+1,i,i-1$ by $\binom{15-i}7/\sqrt{f\binom{m-2}7\binom a{8-i}}$:
$$
\begin{aligned}
 &\sqrt{\binom{a-2}{15-i}\frac{(i+1)(m-i)}m},\\
 &\frac{2(16-i)}a\sqrt{\binom a{16-i}\frac{i(m-i)}m},\\
 &\frac{(17-i)(16-i)}{(a+2)(a+1)}
    \sqrt{\binom{a+2}{17-i}\frac{i(m+1-i)}m}.
\end{aligned}
$$
Other entries vanish. The submatrix with $i,j\ge3$ has norm less than $\sigma$. Check by positive definiteness of $\sigma^2 I$ minus its column Gram, and separately by the positive vector test of [T] using undivided powers. The respective upper root grids are $10^{-10}$ and $2^{-56}$, always taking the next point.

Use
$$
 E=\begin{pmatrix}0&0&0&0\\c_1&0&0&0\\0&c_2&0&0\\0&0&c_2&0\\0&0&0&c_3\end{pmatrix},\quad
 L=\begin{pmatrix}c_1&0&0&0\\0&0&v_{21}&0\\0&0&v_{22}&v_{32}\\v_{12}&v_{22}&0&v_{32}\\0&v_{23}&v_{23}&\sigma\end{pmatrix}.
$$
Set $W=W_K,q=q_K$ and
$$
 A=I-E^tWE,\quad B'=I-q^2L^tWL,\quad H=q E^tWL.
$$
In $C'=H+H^t$ replace entries 23 and 32 by $H_{23}-H_{32}$. Indeed the middle tangent map on primitive four-forms is $\mathrm i$ times a real self-adjoint compression of a one-body operator. The two cross terms cancel up to the weight difference [T, (4)]. Use the same upper roots on both sides of this subtraction. Keep $A$ exact and round roots in $B',C'$ upward on the respective grids. This lowers the quadratic bound on nonnegative vectors in [T, (5)].

Check $A$ strictly positive diagonal and
$$
 (1-t)^2A-t(1-t)C'+t^2 B'\succ0\quad(0\le t\le1).
$$
First take the leading minors, testing nonnegative Bernstein coefficients with positive last coefficient after at most one midpoint subdivision, as in [T]. Independently permute to order $1,3,4,2$ and test positive definiteness of all three Bernstein coefficient matrices on each cell by reverse elimination. No scaling at zero is needed here. Midpoint subdivision gives six cells per dimension except five at $m=35$. Thus the required norm is impossible, including for $y>p$ by $A$ alone. This proves the bound $K$.

## Components and the short slot

On uniform 16-subsets let $s=\sum_{i\in I}d_i$ with $\sum d_i=0,\sum d_i^2=1$, $\nu=16(m-16)/(m(m-1))$, $S=s/\sqrt\nu$. For the following constants, $|s|\le\sqrt{16(m-16)/m}<d_*$:
$$
\begin{array}{r|rrrrr}
m&C&t&d_*&10^6\epsilon&L_0\\\hline
39&1.115&1.69&3.072&95&.32240\\
38&1.100&1.64&3.044&60&.31960\\
37&1.090&1.64&3.014&54&.31985\\
36&1.090&1.73&2.982&88&.32195\\
35&1.090&1.73&2.948&77&.32115\\
34&1.090&1.73&2.911&67&.31915\\
33&1.090&1.69&2.871&44&.31720
\end{array}
$$
For either real component $T$ of any rephasing of $Z$, group levels three and above in subscript 3. Set $H=C(m-2)/m-1$, $J=C(2m-6)/m-1$, $V=(K+\epsilon)^2/L_0$. Then
$$
 \|T_1\|^2\le V+.13\|T_0\|^2+H\|T_2\|^2+J\|T_3\|^2.\tag{2}
$$
Use [R, One real component]. The polynomial $P$ with coefficients **initial** in **rangeparams66.py** in ascending powers divided by $10^{13}$ approximates $\sin(ts)$ within $\epsilon$. Check $4\nu(.70)^2>L_0(2-32/m)^2$ for the large-coordinate estimate. For $\max|d_i|\le.70$ write $N_i$ for squared slice projection norms, using the same tail convention. Verify
$$
 (\mathbb E[SP])^2-N_0(P)/.13-N_2(P)/H-N_3(P)/J>L_0.
$$
The four independent draws of [R,T] work throughout: use $d_i^2$ as probabilities to express power sums of order $j$ as means of $d^{j-2}$. Scale to the cutoff, symmetrize and subtract the absolute coefficient sum for terms with more than four factors. Use the marked expansion with degree 20 per variable on each orthant (135751 sorted indices); independently Newton recursion with degree 22 (194580 indices). The first lower bounds before subtracting $L_0$, rounded down in billionths, are in table order
$$
 322480919,\ 319639097,\ 319900546,\ 322011544,\ 321218752,\ 319202371,\ 317240749 .
$$
Bound the error on the positive half by parity: degree 28 Taylor with Bernstein bounds on 64 equal intervals, independently degree 32 with translated coefficients at 232 midpoints, both with the absolute derivative remainder.

Use [K, (2)] to bound the short coefficient by $X_0=(1-p)/(1+p)$, checking $1-2p\ge p$ and $1-2p\ge p_i+2c_i^2$ for $i\ge2$. In its maximizing frame make that coefficient $x$ real nonnegative and let $y$ be the real part of the last coefficient. Use the second comparison in [A, Two uses of the same comparison] with (2) and $D$ in the first table. Set
$$
\begin{aligned}
 B_1&=c_1^2/(D+p),\quad B_i=c_i^2/(D-p_i)\quad(i\ge2),\\
 \theta&=\min\{(B_1-B_2)/(1+H),(B_1-\max_{i\ge3}B_i)/(1+J)\},\\
 M(y)&=(B_1-\theta)(1-y^2)+\theta(V+.13y^2).
\end{aligned}
$$
Here $D>p$, $0<\theta<B_1$, $KB_1<2X^2$ and $V+1.13K^2<1$. Thus $M<B_1$ and the norming test with multiplier $M/[x(1-y)]$ is allowed for $x\ge X$ even at negative $y$. It requires
$$
 [D+(1-D)x^2-y] M(y)-x^2(1-y)^2\ge0.
$$
Check strict negativity at $x=X,X_0$ on $[-K,K]$ by cubic Bernstein coefficients on 64 equal intervals and independently by separate endpoint extrema on 4096 equal intervals (zero is a subdivision point). Affinity in $x^2$ proves the short bound.

## Gain

Write $Z=X'+\mathrm i Y$ after rephasing to a real constant $a\ge0$. Set $u=\|Y_1\|$, $b_0=15(m-16)$,
$$
 g_i=[b_0-(16-i)(m-15-i)]/m,\qquad
 G=\sum_{i=2}^{16}g_i\|Z_i\|^2
$$
using individual levels in the sum. The squared lowering norm in (1) is $b_0+m(a^2-G)$. Since $Cg_2=1+H$, $Cg_i\ge1+J$ from three on, applying (2) to the real part and also to both components gives
$$
 1-1.13a^2-V-CG\le\min(u^2,V).
$$
Consequently the gain is at most $b_0+m[a^2-(1-1.13a^2-2V)/C]$. This is below $U$ even at $a=K$ for $33\le m\le37$, and up to $a=.05$ for $m=39$.

For $m=38$ use [A, The gain], with $t=.24$, $g=3.1$. Here $\mathbb E S^4<g$ by [K, (3)], checking the negative slope and $\sum d_i^4\ge 1/m$. Independently reconstruct the affine function of this power sum at contrasts of sizes $1,\lfloor m/2\rfloor$. The analogous bound at $m=39$ is $3$. With $c=1-t^2/2$, $s_*=t-gt^3/6$, $q=gt^4/4-(t^2/2-gt^4/24)^2$, testing $\exp(\mathrm i t S)$ along the imaginary first level gives
$$
 ca+s_* u\le K+\sqrt{q(1-a^2-u^2)} .
$$
A gain above $U$ for $a\in[l,h]$ requires
$r=1-1.13h^2-V-C[h^2+(b_0-U)/m]<\min(u^2,V)$.
On 4096 equal cells of $[0,K]$ check $r>V$ or $r>0$ and $s_*\sqrt r>K-cl+\sqrt{q(1-l^2-r)}$. Independently use 6144 cells with the larger quadratic root of [A] to bound $u$, noting $K<s_*\sqrt{1-K^2}$.

For $m=39$ and $.05\le a\le .2144$, use [T, Mixed tests] on the intervals cut at $.09,.13$. Use **table** and **polys** of **rangeparams66.py** in exactly the order and scales of [T]: the row
$(l,h,r,C,A,t,b,d,w,e,j,g,L,\epsilon_0,\epsilon_1,\epsilon_2)$
has denominators $10^4$ for the endpoints and $L$, $10^6$ for errors and $1000$ otherwise. The three polynomials $R,P,Q$ (denominator $10^{15}$) approximate $\sin(ts),\sin(bs)+w\sin(ds),\cos(bs)-w\cos(ds)$ respectively on $|s|\le3.072$, using the errors in order. Use the degree 34 and 32 error checks of [T]. Recompute $H,J$ with the row's $C$.

Explicitly use $V_x=(K+\epsilon_0)^2/L$,
$$
 T=1-a^2-(1+g)(V_x+Aa^2)-C(a^2+24.54/39),\quad
 B_*=K(1+w)+\epsilon_1+\epsilon_2 .
$$
Check $T>0$, $4\nu r^2T>K^2-a^2$ at the two endpoints and $4\nu(.70)^2>L(46/39)^2$. The signed projection of $P$ is positive since $\nu(b+wd)-\nu^2(b^3+wd^3)/2>\epsilon_1$. For the real test at cutoff $.70$ and mixed test at cutoff $r$, respectively check
$$
\begin{aligned}
 &(\mathbb E[SR])^2-N_0(R)/A-(1+g)[N_2(R)/(H-e)+N_3(R)/(J-j)]>L,\\
 &T D_*-(B_*-a\mathbb E Q)^2>0,\\
 &D_*=(\mathbb E[SP])^2-N_2(P)/H-N_3(P)/J\\
 &\hspace{34mm}{}-N_1(Q)/g-N_2(Q)/e-N_3(Q)/j.
\end{aligned}
$$
The mixed check at $l,h$ suffices by positivity of $T$, hence of $D_*$ at a successful endpoint, and concavity in $a$. Use degree 22 in both four-draw calculations. The first calculation gives margins rounded down in billionths (real, left, right)
$$
 (291322,4685017,4391970),\quad(269487,4108809,3190160),\quad
 (219708,853388,1371953).
$$
For clarity, the real test gives
$(1+g)\|X'_1\|^2\le(1+g)(V_x+Aa^2)+(H-e)\|X'_2\|^2+(J-j)\|X'_3\|^2$.
The mixed phase difference, or a single reflection at a large coordinate of the imaginary direction, gives
$$
 u^2\le T+g\|X'_1\|^2+e\|X'_2\|^2+j\|X'_3\|^2
                 +H\|Y_2\|^2+J\|Y_3\|^2
$$
by weighted Cauchy as in [T]. Adding gives $G\ge a^2+24.54/39$. This completes (1).

# Active pairings

For $b$ outside pairs write $n=m-b$, $\xi$ for the sum of the active $n$ pairs and $\Omega$ for half the expected outside particle number in $Z$. We prove
$$
 \|\iota_\xi Z\|^2+t(\Omega-16b/m)\le P \tag{3}
$$
on the entire interval $0\le\Omega\le b$ in each row:
$$
\begin{array}{rr|rr|rr}
m&b&100t&100P&\text{leaves}&\text{excluded}\\\hline
39&6&500&27352&543&316\\
39&4&450&30195&883&493\\
39&3&160&31525&1787&670\\
38&4&400&28785&518&255\\
38&3&180&30116&934&337\\
37&3&170&28760&146&41\\
36&3&160&27340&141&51\\
35&3&160&25950&99&34\\
34&3&150&24560&66&24\\
33&3&150&23170&78&25
\end{array}
$$

Use [B, Active bounds and Checking (6)] with the refinements and constants of [T, Active pairings]. We list the specialization to remove ambiguity about which comparisons are used.

* In [B] use $m$ in place of 41, $m-16$ in place of the long half-degree 25, and $X,K$ from (1). With $j$ outside particles and $u$ the least active primitive degree in the group, write $a_{uj},z_{uj}$ for sector norms of $B,Z$ respectively. Group by degree zero, odd, positive even for $b=4,6$; by zero, one, positive even, odd at least three for $b=3$. Each list has squared norm one, $\Omega=\sum(j/2)z_{uj}^2=\sum j a_{uj}^2$, and the odd mass of $Z$ is at most twice that of $B$. Use the first two weighted coefficients of [A, (8)] at half-degrees 8 and 16.
* Use the active norming tests of [B] with ordered half-degrees $(8,8,m-16)$ or $(m-16,8,8)$, reversing the outside count for the long input to report on $Z$. Test active degree zero and also degree one for $b=3$ only. The exterior factors depend just on the outside counts and $b$; the largest short sum needed after augmenting the odd cases is at most seven. Use both bounds involving the outside two-form squared with the five-term mixture of [B] for $b=3$. For $b=4,6$ use the derivative bound, the auxiliary creation bounds with the same outside form and the additional norming test on the outside four-form of $Z$. For the latter, use $(\delta,\eta,\beta,Y_0,R_0)=(.100,.290,.580,.290,.950)$ at four and $(.242,.370,.960,.355,1.500)$ at six. The denominator floor in the second disk coefficient estimate is $.025$. These are the parameters of [T] for the two opposite shifts in this sector.

Read **sectorsrange66.jsonl.gz** as $[m,b,100t,100P,\text{tree}]$ in table order. Use exactly the preorder, closed children, parameter order, chords, multipliers and grids of [B], using the full interval for $\Omega$ throughout. With $r=16-(j+u)/2$ the left of (3) is bounded above by
$$
 G=\sum z_{uj}^2[r(n-u-r+1)+t(j/2-16b/m)].
$$
For every leaf with bit $\eta$, write the homogeneous constraints as $Q_i\le c_i$ or equalities. Check
$$
 \eta(380\|z\|^2-G)+\sum_i\lambda_i Q_i\succ0,\qquad
 \eta(380-P)+\sum_i\lambda_i c_i<0
$$
with just the first three multipliers free. A zero bit excludes the leaf; a one proves the bound there. As in [B], use elimination rounded down at $2^{-78}$, and independently a positive vector test at $10^{-22}$; off-diagonal entries are nonpositive. The 5195 leaves include 2246 exclusions.

# Variance bands

From here on write $D=R_2(Z)$, $\rho=R_1(Z)$,
$$
 \mu=16/m,\quad p=\frac{240}{m(m-1)},\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2,\qquad S'=\operatorname{Tr}(D-pI)^2 .
$$
The first two records per dimension test $\Delta\ge1.60$ and $S'\ge S_0$ respectively with just the initial caps. Otherwise take $S'\le S_0$ and use these closed intervals $\alpha\le\Delta\le\gamma$. Read down each half, left first, with columns $m,1000\gamma,1000\alpha,h,100x$.
$$
\begin{array}{rrrrr|rrrrr}
m&\gamma'&\alpha'&h&x'&m&\gamma'&\alpha'&h&x'\\\hline
39&1600&880&1329&183&38&30&5&1419&155\\
39&880&550&1400&177&38&5&0&1436&152\\
39&550&350&1440&172&37&1600&880&1056&176\\
39&350&287&1467&169&37&880&550&1102&168\\
39&287&224&1477&167&37&550&350&1129&164\\
39&224&161&1488&166&37&350&287&1150&160\\
39&161&139&1501&164&37&287&224&1159&158\\
39&139&101&1505&163&37&224&161&1172&157\\
39&101&79&1515&161&37&161&123&1186&155\\
39&79&49&1521&160&37&123&85&1196&153\\
39&49&24&1530&158&37&85&55&1207&152\\
39&24&0&1541&156&37&55&30&1218&150\\
38&1600&880&1232&182&37&30&5&1228&148\\
38&880&550&1279&174&37&5&0&1245&145\\
38&550&350&1317&170&36&1600&160&1042&179\\
38&350&287&1345&166&36&160&84&1130&156\\
38&287&224&1355&165&36&84&24&1146&153\\
38&224&161&1366&163&36&24&0&1163&148\\
38&161&123&1379&162&35&1600&0&1003&181\\
38&123&85&1387&160&34&1600&0&961&182\\
38&85&55&1398&158&33&1600&0&869&180\\
38&55&30&1408&157&-&-&-&-&-\\
\end{array}
$$
For each band we prove
$$
 D\preceq dI,\qquad d=16-\frac{240}m-\frac{h}{m^2}. \tag{4}
$$

## Partial sums with one sorting constraint

Let $y\ge d$ be an eigenvalue with unit eigenmode $g$. In its canonical frame write $g=\sum a_i E_i$ with decreasing nonnegative coefficients and $E_i$ the elementary pair. Set $c_i=\sqrt y\,a_i$ and $S_j=\sum_{i\le j}c_i$. Retaining the mode gives $S_j^2\le\|\iota_{\sum_{i\le j} E_i} Z\|^2$. Write $P_i$ for the mean occupation of pair $i$ (average of its two orbital occupations) minus $\mu$. Then $\sum P_i=0$, $\sum P_i^2\le\gamma/2$, hence
$$
 \sum_{i\le j}P_i\le T_j=\sqrt{\gamma j(m-j)/(2m)} .
$$
Take $k=m-\max b$ over the rows of (3) for this dimension. Let $U_0=0$ and take the least applicable upper bound $U_j$ for $S_j$ below.

* For $j>k$ use $\sqrt U$ by monotonicity and (1). At every $j=m-b$ of (3) use $\sqrt{P+tT_j}$ since $\Omega=16b/m-\sum_{i\le j}P_i$.
* For $1\le j\le k$ set $z=\mu+T_j/j$, $\tau=1-2/(m-15)$, $c_*=(m-16)/(4(m-15))$. As in [A] with [D, Theorem 1 and (2)], use $S_j\le j\sqrt{c_* d/(d-1)}$ if $z>13/25$. Otherwise use
$$
 S_j\le j\sqrt{d F_d(z)},\qquad
 F_y(z)=\frac{(z+\tau y)z(1-z)}{y^2[\tau+(1-\tau)z]-(2y-1)z^2}.
$$
Indeed $yF_y$ decreases in $y>1$ at each occupation in $(0,1)$ by differentiation. At the rounded $z$ check the tangent of positive slope and intercept; it majorizes $F_d$ by clearing the denominator (double contact, linear factor nonnegative at both ends). Independently check concavity on $[0,1]$ and positive derivative at $13/25$ as in [A]. Average over the first $j$ occupations and apply Cauchy.
* For $30\le j\le k$ also use lines through adjacent even outside counts, $b=m-j$:
$$
 S_j^2\le(16-i)(j-15+i)+s(32b/m-2i-2T_j),
 \quad s=(30-j-2i)/2,\quad 0\le i<b.
$$
The slopes are nonpositive including the possible zero. The alternate check maximizes over the actual outside count $w$ and each active primitive degree $u$ with $2r+u=32-w$: the gain is $r(j+1-u-r)$.

Round roots up on the $10^{-12}$ grid using $T_j$ and including $j^2$ inside the single-mode root, and independently at $2^{-46}$ using $T_j/j$ and taking $j$ outside that root.

Use [A, Partial sums and ordering] with $z=c_{k+1}\in[0,U_k/k]$:
$$
 S_j\le\min(U_j,U_k+(j-k)z).
$$
At each crossing with the individual bounds and at both endpoints pool adjacent increasing slopes of this list until decreasing in the weak sense. The partial sums of the resulting vector $v$ majorize the list. Check $v_m\ge0$ and $\|v\|^2<d$. Between knots a convex combination $\bar v$ of endpoint vectors still weakly majorizes $c$, by affinity on that interval. Hence $y=\|c\|^2\le c\cdot\bar v$ by summation by parts, impossible by Cauchy. This proves (4). There are 1645 knot tests with smallest $d-\|v\|^2$ rounded down in billionths 330607. The replay bounds the lists on closed cells using the left endpoint before $k$, the right after $k$. It uses maximum forward secants with ties to the furthest point and midpoint subdivision on demand, giving 503 cells.

# Two eigenvalues and an ordinary cubic

Let $y\ge u$ be the largest two eigenvalues of $D$ counting multiplicities. We claim
$$
 u\le x+\tfrac75(d-y). \tag{5}
$$
Use the common matrix estimate of [A, (12) through (14)] with 16 and $m-16$ as particle and hole counts in pair units. In particular its comparison matrix is $(E-sI/m)/2$ and the scalar tests have coefficients $T/16$ and $U'/(m-16)$. With local notation
$$
\begin{aligned}
 v&=3/4,\quad s=1+v,\quad b=1-2\mu,\quad T=y+vu,\quad U'=T+bs,\\
 c(T)&=(3U'/(m-16)+T/16)/2-s/m,\quad h_0=(4\mu-1)/2,\\
 A&=c_* /(y-1),\qquad C=c_* /(u-1),\\
 M(i,j)&=2[(i^2+2ij)A+j^2 C-(i+j)^2/m],
\end{aligned}
$$
on $x+7(d-y)/5\le u\le y\le d$ check $c(T)>h_0>0$, $C\ge A\ge1/m$. Then [A] requires for $i=c(T)-h_0$, $j=v[c(T)-vh_0]$,
$$
\begin{aligned}
 T^2/16+U'^2/(m-16)&\le y+v^2u+(1+v^2)\mu b\\
 &\quad+s(2T+bs)/m+M(1,v)/8+\sqrt{\gamma M(i,j)}.
\end{aligned}
$$
Here $M$ bounds a squared centered norm of the two mode matrices, using [D] for $A,C$. Exclude the inequality on the triangle starting at $y=(5x+7d)/12$ by the cropped rectangles of [A], with roots rounded up at $10^{-10}$. The independent boundary check uses $u=x+7(d-y)/5$. Along it $T,U'$ decrease in $y$ but $y+v^2u$ increases. Take the corresponding endpoint bounds and trisect as necessary. Check
$$
 v^2+2vs/m+[c(v)-c(0)]\sqrt{\gamma M(1,v)}
 <2v[T/16+U'/(m-16)]
$$
with upper roots at $2^{-50}$. This suffices for increasing $u$ from the boundary by the seminorm argument of [A]. The two calculations give 5486 nonempty accepted rectangles and 177 boundary segments. This proves (5).

Put $M_0=(d-p)^2$. For each band $S_0>M_0>7 S_0/12$. We obtain
$$
 \operatorname{Tr}[(D-pI)^2(D-xI)]\le M_0(d-x). \tag{6}
$$
Indeed for $y\le x$ the left side is nonpositive. Otherwise put $s=(u-x)_+$. The contribution is at most
$$
 (y-x-s)M_0+s S_0
 \le(y-x)M_0+\tfrac75(d-y)(S_0-M_0)\le(d-x)M_0 .
$$
Here $p<x<y\le d$, $y-x-s\ge0$, and we used (5). This explains the choice of the slope.

## Correction to the lower square-trace row

Here $p$ is the eigenvalue on the primitive part of the paired trial, **not** the mean eigenvalue of $D$. In this paper and the earlier comparisons in **dual64**, **joint68**, **harmonic70**, **tilted88**, **active86**, **middle84**, **middle82** and **middle80**, distinguish
$$
 S'=\operatorname{Tr}(D-pI)^2,\qquad
 L_2=\operatorname{Tr}D^2-496p.
$$
Earlier instructions identifying the two for the lower cutoff row should read $L_2-s_0$ there. Since $\operatorname{Tr}D=496$,
$$
 L_2-S'=p\left[496-\binom{2m}2 p\right]
       =\frac{16p(m-16)}{m-1}>0 .
$$
Thus $S'\ge s_0$ implies the recorded row is nonnegative. All band selection and all spectral upper bounds still use $S'$ (also denoted $S$ or $S_2'$ in earlier papers). In particular the first applicable record in **harmonic70** is still chosen by the centered square. In its comparison of generator expressions use the same subtraction $496p$ on both sides. Alternatively replace this row by $S'-s_0$ and **increase** the multiplier on the constant one by the row price times the displayed difference. The cancellation is then identical and the constant price remains strictly positive. No change to any bound, band or certificate is needed.

## Integer contradiction

Read **range66.jsonl.gz** in descending order of $m$, with two cutoff records followed by the bands for that dimension in table order:
$$
 [m,1000\gamma,1000\alpha,h,100x,100s_0,V',W',D',J',Y'] .
$$
The two cutoffs have $\gamma=h=x=0$ with $(\alpha,s_0)=(1.60,0),(0,S_0)$ respectively. Bands have $s_0=0$. Verify $V'=[10000X,10000K]$ and the six initial caps $W'$ by [S, (4)] on the half-degrees $(8,8,m-16)$ and their complements in $m$, using $X,X,K$ respectively (creation first, then removal). In a band replace the third cap by $d$.

Use [J, Integer comparison and controls] at $r=8$ with both short donors, as in [T, Integer contradiction]. In order use the five norming equations, $F-f$, the constant one, the repeated-input identity $\operatorname{Tr}(R_{16}(B)R_{16}(B))-1=0$, mixed weights and projections, two- and three-pair moves, self weights on the short inputs and $Z$, square projections, mixed matrices, removal matrices and all three cubic groups. Use all one-pair sandwiches from either short input into each other slot. In a band append (6) as right minus left **twice**: the two stored scalar prices simply add. There is no shifted cubic. Append $L_2-s_0$ when $s_0>0$, then $\Delta-\alpha$ when $\alpha>0$, as in [A].

Multiply entries of $Y'$ outside the zero-based list $J'$ by the positive denominator $D'$. The first five multipliers are free, the others lower triangles read by rows and reflected for trace pairing. Both computations verify 47446 multipliers, 13075 positive definite blocks, 22309 positive pivots and 6612 exact cancellations including constants. Thus a strictly positive price on one plus nonnegative terms vanishes. This excludes every nonpaired maximizer. The trial value and unitary invariance give the theorem.

# Reproduction

Keep earlier programs for imports, leave the two data files compressed and use Python 3.10+ with assertions enabled. The optional gmpy2 library speeds up rational arithmetic.

~~~sh
python3 -B verifyrange66.py
python3 -B replayrange66.py
python3 -B checkrange66.py
python3 -B checksectorsrange66.py
python3 -B checkprimitiverange66.py
python3 -B checkmixedrange66.py
python3 -B checktrace66.py
~~~

The first two commands check the proof inequalities by exact arithmetic. The last command rechecks the lower square rows, including the earlier comparisons and the constant adjustment above. Numerical searches were used to choose parameters and find candidate multipliers. Controls include paired eigenvalues and positivity, 1596 determinant moves, 342 initial caps at 95-digit precision, 1266 sector coefficients, 256 splitting probabilities, 270 mixed projected quantities and 225 signed cross tests including 135 nonzero cases detecting reversal. The tests reject 260 changes to trees or their parameters, 81 to phase calculations, 228 to coverage and 114 to multipliers. These controls do not substitute for any proof step.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8 and the discussion following it.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), including the lemmas cited there:

* [A] [The middle split in 86 orbitals](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/active86.pdf).
* [R] [Every even cut from 88 orbitals](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/tilted88.pdf).
* [J] [Every even cut from 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/joint90.pdf).
* [K] [The degree-11 polynomial and primitive levels](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/kernel32.pdf).
* [S] [Caps at order two and shared third moments](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/six231.pdf).
* [C] [All even cuts through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/complete30.pdf).
* [U] [All unequal even splits of 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/joint68.pdf).
* [D] [The single-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/sharp14.pdf).

* [M] [The middle split in 84 orbitals](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/middle84.pdf).
* [O] [Orbital residuals and two occupation bounds](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/orbital32.pdf).
* [B] [Mixed phases and the middle split in 82 orbitals](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/middle82.pdf).
* [T] [Signed tangent comparison and the middle split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/85e8edfae099659bf49041307c6b91557f01d1e4/middle80.pdf).
