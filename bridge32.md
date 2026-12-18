---
title: "Yang pairing for 32 fermions from 1,600 orbitals onward"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge800$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

Here we prove $800\le m\le1600$, adding 800 even dimensions to [W] with one common endpoint. Together with the other two ranges of [T], this leaves $28\le m\le55$ and $70\le m\le799$ outside the all-cut statement at 32 particles. The general conjecture [Q] remains open.

# Comparing cuts

Use [T, Comparing cuts at the same dimension] at a fixed $800\le m\le1600$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
$$
 f_j=\prod_i(m-j_i)!\bigg/\left(m!\prod_i j_i!\right).
$$
By maximizing in the first two positions with $Z=*A_2$ fixed this is the volume formulation of the problem, with $*$ signed conjugate complementation. Use transposition and the established two-, four- and six-particle bounds cited in [T]. Take any $4\le r\le8$ with largest ratio $F_j/f_j$ among these five cuts. Suppose a maximizing triple there is not simultaneously paired. Take positive volume.

All comparisons of [T, Unbounded interval] are valid: moves between the two short positions use this choice of cut or the solved two-, four- and six-particle cases. Moves of $h/2$ pairs into the last position leave the short half-degrees summing to $16-h/2\le15$, so [C] applies. Likewise each higher removal matrix used there with omitted short position $a$ has $j_a+h/2\le15$. No self cap for two copies at half-degree eight is used.

Use the same order-two caps as in [T]. Write $D=R_2(Z)$, $\rho=R_1(Z)$, $P=\operatorname{Tr}\rho^2$, and take
$$
 d=16-240/m-330/m^2,\quad y=27/10 .
$$
Then $15<d<16$ by monotonicity, and $512/m\le P\le32$. For the decreasing eigenvalues of $D$ we have
$$
 \sum_i(\lambda_i-5)_+\le d-5. \tag{1}
$$
To justify (1) on the present interval, use the degree-32 excess calculation of [T] with $x=5$. Recheck all its scalar hypotheses, including the nonpairing caps of [A] with $\sigma=1-11/(2m)$ and $\eta_2=1-14/m$. In particular the complementary test III uses $J=16(16-d)/15$ and $L=m(16(m-15)/m-1+\eta_2^2)/d$. Verify $L>4J$, $LJ<256$ and the three signs for the quadratic in the eigenvalue count in [T]. In all 49 tests per cut the numerator and denominator of each strictly positive difference have nonnegative coefficients with positive constant on substituting $m=800+x$. The test of $d>15$ replaces the earlier lower bound on $d$.


# A smaller purity cost

Write $\Delta=P-512/m=\|\rho-(16/m)I\|_{\rm HS}^2$. Assuming just (1), the stated $m$ and $d$, we show that for $0\le v\le y$,
$$
 \operatorname{Tr}[(D-vI)^2(D-yI)]\le(d-v)^2(d-y)+265\Delta. \tag{2}
$$
We lower the coefficient from 300 in [W] to 265 on this interval. Two changes will be useful. We retain the exact finite-dimensional norm bound when estimating a single removal. We also bound the contributions of all modes except the first using the mass remaining after the first mode.

## Single removal on both degrees

If $m\le M$ and $1\le r\le16$, the squared norm of removal by a unit two-form is bounded by
$$
 N(r,k)=r(k-r+1)/k
$$
with $k=M$ on degree $2r$ and $k=M-1$ on degree $2r+1$. The even-degree assertion is the two-particle theorem [Q] and monotonicity in the ambient dimension. For odd degree append a vacuum space up to $2M$ orbitals if needed. In canonical pair coordinates, separate the sectors specified by the singly occupied pairs and the occupied orbital of each. Removal preserves these labels, so the images from different sectors are orthogonal. With $j\ge1$ singles there are $r'=(2r+1-j)/2\le r$ full pairs on $M-j$ available pairs, and the restricted two-form has norm at most one. This gives zero for $r'=0$ and otherwise a bound $N(r',M-j)\le N(r,M-1)$, first increasing the dimension and then increasing $r'$ to $r$ (here $M\ge800$). With one fixed single, the uniform power on the other pairs and its uniform two-form as removal mode, the odd-degree bound is sharp at $m=M$.

## Finite recurrence

Take $m_0\le m\le M$ as specified below and write $d_0=d(m_0)$, $d_1=d(M)$, $\mu=16/m_0$. Let $g_j$ be orthonormal two-form eigenmodes of $D$ in descending order. Recall [T,F,B]
$$
 \begin{aligned}
 &\lambda_jR_1(g_j)\preceq\rho,\quad \sum_j\lambda_j R_1(g_j)=31\rho,\quad
 R_1(g_j)\preceq g(\lambda_j)I\quad(\lambda_j>1),\\
 &g(x)=1/[4(x-1)],\qquad
 \operatorname{Tr}\rho R_1(g_1)\le 2(16-\lambda_1)/15 .
 \end{aligned} \tag{3}
$$

Use the notation of [W]. Let $L_j=\sqrt{w_j}\,\iota_{g_j}$ with $0\le w_j\le z\le1$ and $w_j\le a\le z$ for $j>1$. For $E=\sum_jw_j R_1(g_j)$ and each input $V$ of degree 31 or 32, let
$$
 T_i=\sum_{|I|=i}\|V_I\|^2,\quad
 E_i=\sum_{|I|=i}\langle V_I,\Gamma(E)V_I\rangle,\quad
 C_i=\sum_{|I|=i-1,j}w_j\|L_jV_I\|^2 ,
$$
where $V_I$ is the result of the ordered removal word $I$ and $\Gamma$ sums the one-body action. With $h_i=1-2(i+1)/[i(M-15+i)]$ the commutator and Gaussian matching of [S; W, (4)] give
$$
 T_i^2\le T_{i-1}(C_i+h_iT_{i+1}+E_i/i).
$$
Indeed an output after $i+1$ removals touches at least $15-i$ pairs in either degree whenever that output is possible, so the bound $M-15+i$ on available pairs still applies. For $C_i$ we now have
$$
 C_i\le \min\{zT_i,\ aT_i+z(z-a)n_iT_{i-1}\}. \tag{4}
$$
Here use $n_i=N(16-i,M-1)$ for degree 31 ($i\le15$) and $n_i=N(17-i,M)$ for degree 32 ($i\le16$). Indeed the first mode contributes at most $(z-a)$ times its weighted removal mass beyond $aT_i$, with weight at most $z$ inside this mass. On $Z$ at $i=1$, we can use any upper bound on $\lambda_1$ for $n_1$.

Given a bound $\gamma(l)$ on $\Gamma(E)$ in degree $l$, start with $B_{16}=0$ and descend in degree 31 for $i=15,\ldots,1$:
$$
 b_i=h_iB_{i+1}+\gamma(31-2i)/i,\quad
 B_i=\min\left(z+b_i,\frac{a+b_i+\sqrt{(a+b_i)^2+4z(z-a)n_i}}2\right).
$$
These give $T_i\le B_iT_{i-1}$ by solving the two inequalities. As in [W], in degree 32 commute each one-orbital removal through the words and sum with the eigenvalues of $E$ in its eigenbasis. This gives $E_i\le B_i E_{i-1}$.

Suppose $T=T_1(Z)>t_1>0$. Take $Q$ bounding $E_0/T$ under this assumption, where $E_0=\operatorname{Tr}(E\rho)$. On degree 32 use the above $n_i$, with $n_1$ optionally sharpened. For $i=1,\ldots,16$ use
$$
 \begin{aligned}
 q_1&=\min(\gamma(30),B_1Q),\\
 q_i&=\min(\gamma(32-2i),B_iq_{i-1}/t_i)\qquad(i\ge2),\\
 t_{i+1}&=\big[t_i-\min(z,a+z(z-a)n_i/t_i)-q_i/i\big]/h_i .
 \end{aligned} \tag{5}
$$
Then $T_i/T_{i-1}\ge t_i$ and $E_i/T_i\le q_i$ while the lower bounds are positive: divide the commutator inequality by $T_{i-1}T_i$ and use (4). Positivity through $t_{17}$ contradicts $T_{17}=0$.

## Low purity

Let $P_*$ be the boundary from the table below. For $P\le P_*$, give unit weights to the $s$ modes above $y$, zero to the others. We show $\sum(\lambda_j-y)_+\le d-y$. If this fails then $2\le s\le183$ by (1) and $\operatorname{Tr}D=496$, and
$$
 T_1>d+(s-1)y\ge t_1=d_0+(s-1)y .
$$
Under this violation, for either decreasing convex function $f(t)=1/t$ or $g(t)=1/[4(t-1)]$, summing the upper chords on $[y,d]$ gives
$$
 \sum_{j=1}^s f(\lambda_j)\le f(d)+(s-1)f(y)\le f(d_0)+(s-1)f(y)
$$
and likewise for $g$. Only the original violation, not the weaker $T_1>t_1$ alone, licenses this step.

With $z=a=1$ use
$$
 c=\min(31/y,\,1/d_0+(s-1)/y),\qquad P_+=P_* .
$$
Then $E\preceq c\rho$ by (3), and we take
$$
 \gamma(l)=\min\{cl,\ c\sqrt{lP_+},\ l[g(d_0)+(s-1)g(y)]\}.
$$
The first two bounds follow by summing the largest $l$ eigenvalues of $c\rho$ using the occupation cap one or Cauchy. The last uses $R_1(g_j)\preceq g(\lambda_j)I$ for $\lambda_j>1$ by [B, One eigenvector].
Take $J=c(P_+-512/M)$ and
$Q=\min(cP_+,(\sqrt J+\sqrt{J+8s\mu})^2/4)/t_1$.
In fact $\operatorname{Tr}E=2s$ and $\operatorname{Tr}E^2\le cE_0$. Centering $\rho$ and applying Cauchy gives
$E_0\le 2s\mu+\sqrt{J E_0}$; solve for $\sqrt{E_0}$. The positive recursion gives a contradiction. The excess bound implies (2) since positive terms have squared factors at most $(d-v)^2$.

## High purity

For $P\ge P_*$, fix a closed box $L\le\lambda_1\le U$ and $p\le\Delta\le p'$ in the subdivision below. Write
$$
 H=d(d-y),\quad H_i=d_i(d_i-y)\quad(i=0,1),\quad
 w_j=\lambda_j(\lambda_j-y)_+/H,\quad t_*=d_0+265p/H_1.
$$
We prove $T\le t_*$. Indeed this suffices:
$$
 \sum_j\lambda_j^2(\lambda_j-y)_+=H T\le d^2(d-y)+265\Delta .
$$
For $\lambda_j>y$ multiply the upper bound by $(1-v/d)^2$, since $(1-v/\lambda_j)^2\le(1-v/d)^2\le1$. Dropping the nonpositive contributions proves (2).

Put $V(t)=t(t-y)_+/H_0$ and use
$$
 z=\min(1,V(U)),\qquad a=V(\min(U,(d_1+5)/2,d_1+5-L)).
$$
In (5) put $n_1=U$. The weight bounds follow from $\lambda_1\le d$ and $\lambda_1+\lambda_2\le d+5$ by (1). Every box has $0<a\le z$ since its bound on $\lambda_2$ lies between 5 and $(d_1+5)/2<d_0$ and does not exceed $U$. With $P_+=p'+512/m_0$, take
$$
 c=[31(5-y)+d_1-5]/H_0,\qquad
 \gamma(l)=c\min\{l,\sqrt{lP_+},l\mu+\sqrt{lp'}\}.
$$
In fact $(\lambda-y)_+\le(5-y)+(\lambda-5)_+$ and (3) give
$$
 H E\preceq 31(5-y)\rho+\sum_j(\lambda_j-5)_+\rho\preceq c H_0\rho.
$$
The centered term in $\gamma$ uses Cauchy on $\rho-(16/m)I$ against a rank $l$ projection.

### Centering the first step

Suppose $T>t_*$. Use $t_1=t_*$ unless we have a larger lower bound in a subcase below. Set $q=E_0/T$. Start with $Q=cP_+/t_1$. When $L>5$ also minimize with
$$
 \frac{[31(5-y)+d_1-L]P_+ + 2(U-5)U(16-L)/15}{H_0 t_1}.
$$
As in [F], retain the first mode in the excess sum before using the individual inequalities in (3). The leading contribution to $H E_0$ there is bounded by $(U-5)U\,2(16-L)/15$, and the remaining excesses sum to at most $d_1-L$.

We can now improve $Q$ by controlling the trace of $E$ separately. More precisely put
$$
 A=2\mu/y,\qquad B=A L(L-y)_+^2/H_1,\qquad u=1/\sqrt{T_1}.
$$
We have
$$
 q\le A-Bu^2+\sqrt{p'c q}\,u. \tag{6}
$$
Indeed $\operatorname{Tr}E=2\sum_j w_j$ and
$$
 T_1-y\sum_j w_j
 =\sum_j\lambda_j(\lambda_j-y)_+^2/H\ge L(L-y)_+^2/H_1 .
$$
Since $\operatorname{Tr} E^2\le c\operatorname{Tr}(E\rho)=cE_0$ by positivity, Hilbert–Schmidt Cauchy gives
$$
 E_0\le\mu\operatorname{Tr}E+\sqrt{p'cE_0}.
$$
Dividing by $T_1$ proves (6).

With $K=p'cQ$, maximize $A-Bu^2+\sqrt K u$ over $0\le u\le1/\sqrt{t_1}$. Replace $Q$ by the smaller of itself and
$$
 \begin{cases}
 A-B/t_1+\sqrt{K/t_1},&K t_1\ge4B^2,\\
 A+K/(4B),&K t_1<4B^2 .
 \end{cases}
$$
The first line includes $B=0$. This can be iterated with the new upper bound (14 times, stopping if unchanged). No fixed point assumption is needed.

### Removing the leading mode from the cost

Suppose $L>5$ and set
$$
 D_*=\frac{L^2(L-y)}{H_1},\qquad c'=\frac{31(5-y)+d_1-L}{H_0},\qquad
 \xi_0=\frac{2(16-L)}{15}.
$$
Let $E'=E-w_1R_1(g_1)$ and $e_0=\operatorname{Tr}(E'\rho)$. We have
$$
 w_1\lambda_1\ge D_*,\qquad E'\preceq c'\rho,\qquad
 \operatorname{Tr}E'\le 2(T-D_*)/y.
$$
Indeed use (3) and the excesses above five after the first, and $\lambda_j>y$ on every active mode. Moreover
$$
 \operatorname{Tr}\rho R_1(g_1)\le\xi=
 \min\left(\xi_0,2\mu+\sqrt{p'(\xi_0/L-2/M)}\right).
$$
By (3), $\operatorname{Tr}R_1(g_1)^2\le\xi_0/L$. The centered one-body matrix of $g_1$ is $R_1(g_1)-I/m$, of squared Hilbert–Schmidt norm at most $\xi_0/L-2/m$. Pair it with $\rho-(16/m)I$ and apply Cauchy.

If $T\le T^+$ is known we can further minimize $c'$ and $\gamma(l)$ with, respectively,
$$
 (T^+-D_*)/y^2,\qquad
 z\min(2,lg(L))+\frac{T^+-D_*}{y}\min(2,lg(y)).
$$
For the first, each remaining mode costs at most $w_j\rho/\lambda_j$ by (3). For the second, each $R_1(g_j)$ has trace two and norm bounded by $g(\lambda_j)$ on active modes.

Since $\operatorname{Tr}[(E')^2]\le c'e_0$, Cauchy as before gives $e_0\le A(T-D_*)+\sqrt{p'c'e_0}$. Put $x=1/T$, so $x\in[x_-,x_+]$ where $x_+=1/t_1$ and $x_-=1/T^+$ or zero without an upper bound. Then
$$
 q\le z\xi x+r,\qquad r=e_0/T\le A-AD_* x+\sqrt{p'c'r x}.
$$
Minimize $Q$ with $(z\xi+c'P_+)/t_1$ and, by Young's inequality, for $\theta=j/32$, $j=1,\ldots,16$, with
$$
 \max_{x\in\{x_-,x_+\}}
 \left[z\xi x+\frac{A+(p'c'/(4\theta)-AD_*)x}{1-\theta}\right]. \tag{7}
$$
The expression being maximized is affine in $x$.

## Exhaustion by rational boxes

Use the seven dimension ranges in the table with purity boundary $P_*$ specified by the third column. For the low-purity case check the 182 counts $s=2,\ldots,183$ in each range. For high purity, start with adjacent intervals from $0,14,31/2,d_1$ for $\lambda_1$ and $[P_*-512/m_0,32]$ for $\Delta$. These closed boxes cover the possibilities.

Try (5) on the whole box with $t_1=t_*$. If necessary, for $L>5$, $U-L\le1/4$ and $p'-p\le1$ try
$$
 t_*<T\le t_*+h,\qquad T>t_*+h .
$$
Use $T^+=t_*+h$ only in the first case and increase $t_1$ to $t_*+h$ only in the second. Try successive $4h=2,4,6,8,12,16,1,3,5$, stopping the list on failure of the first case or success of both. Accept only if all steps are positive on the whole box or on **both** parts. If necessary, bisect the box in $\lambda_1$ when $L>5$ and $U-L>p'-p$, otherwise in $\Delta$, and check both children.

Use $S=10^9$ and bound square roots from above by $(1+\lfloor S\sqrt x\rfloor)/S$. Round $\gamma,B_i,q_i$ and high-purity bounds for $Q$ up to multiples of $1/S$; start with exact $t_1$ and round $t_{i+1}$ down. As in [W] the upper recursions increase with cost bounds and decrease with positive denominator bounds; (5) increases with $t_i$ and decreases with $q_i$. Use exact arithmetic in selecting the branch of (6) with the current upper bound. In (7) take the larger endpoint value after inserting the bound on $\xi$.

We give the number of accepted high-purity boxes, how many of them used a mass split, and minimum $S t_{17}$ for low and high purity.
$$
 \begin{array}{ccr|rr|rr}
 m_0&M&100P_*&\text{boxes}&\text{splits}&\text{low minimum}&\text{high minimum}\\\hline
 800&840&103&311&91&1854912658&9635173\\
 840&900&100&301&79&1849913921&1449197\\
 900&1000&98&272&72&1798288084&8195951\\
 1000&1100&97&200&40&1776260117&21953466\\
 1100&1200&95&174&16&1780506201&7056150\\
 1200&1400&94&173&18&1701303412&528338\\
 1400&1600&90&141&21&1748140793&10872163
 \end{array}
$$

This proves (2).

## Independent check by quadratic inequalities

Both (6) and the centered estimate on the remaining modes are of the form
$$
 q\le e x+r,\quad r\le A-bx+\sqrt{Kxr},\qquad x=1/T.
$$
For (6) take $e=0$, $r=q$, $b=B$, $K=p'c$. For the second use $e=z\xi$, $b=AD_*$, $K=p'c'$. Check a proposed upper bound $v'$ on $q$ by putting $u=v'-ex$ and verifying throughout $[x_-,x_+]$ that
$$
 A-bx>0,\qquad 2(u-A+bx)\ge Kx,\qquad (u-A+bx)^2-Kxu\ge0 .
$$
The last expression is quadratic in $x$, tested at its minimum by clipping the vertex to the interval (or checking the linear case). For fixed $x$ the quadratic in $u$ has nonnegative derivative there, and is strictly increasing thereafter. A larger $r$ would contradict the inequality for $r$. Thus these tests suffice independently of how $v'$ was chosen. The replay chooses candidates using Young bounds, and uses products of odd-degree ratios from every earlier restart as in [W].

# Exact polynomial argument

Apply [T, Positive combinations: Unbounded interval] with the above $d$ and the same centered cubic row, the right side of (2) minus the left with $v=240/[m(m-1)]$. In the notation there $P-512/m=T_1(2,2)-2(m-16)^2/m$ by complementation of the one-body matrix. Here $T_1(2,2)$ denotes the self trace, not a word mass.

Use all five steps and row order of that section, including the two one-pair moves between the first two positions. The common denominator is checked positive by translation at 800. The five lines in **bridge32a.json.gz** ($r=4,5,6$) and **bridge32b.json.gz** ($r=7,8$) give $[r,Y]$ with integer polynomials in increasing powers of $m$. The first five multipliers are unrestricted. For each subsequent block read the lower triangle by rows, reflect and pair by trace (off-diagonal entries count twice).

Clear the denominator and check polynomial cancellation identically, coordinate by coordinate. For each multiplier block $B$ after the equations, put $D'=\max_{i,j}\deg B_{ij}$ and test every coefficient matrix through degree $D'$ of
$$
 (1+x)^{D'}B\left(\frac{800+1600x}{1+x}\right)
$$
for positive definiteness by integer elimination. This proves strict positivity on the closed interval: take $x\ge0$ and use the coefficient of $x^{D'}$ at the right endpoint.

$$
\begin{array}{c|rrrrr}
 r&|Y|&\max\deg Y&\text{blocks}&\text{identities}&\text{sign matrices}\\\hline
 4&241&235&102&92&21875\\
 5&255&218&114&97&22706\\
 6&263&262&120&100&29403\\
 7&271&322&126&102&38672\\
 8&278&292&131&104&36539
\end{array}
$$

The row proofs in [T] give nonnegative terms, with the constant row contributing strictly positively. This contradicts the identity. Since a ratio larger than one could only be attained by a nonpaired triple, the largest ratio is one. The paired trial gives this at every cut. Thus every tested cut qualifies for the same argument, excluding all nonpaired maximizers at each. Every maximizing state supplies a last position via complementation, and the trial gives sufficiency.

# Reproduction

Use Python 3.10 or later with assertions, python-flint and preferably gmpy2. Leave both data files compressed and keep the earlier programs for imports. Run in the repository root:

~~~sh
python3 -B verifybridge32.py
python3 -B replaybridge32.py
python3 -B checkbridge32.py
python3 -B checkbridgebounds.py
~~~

The first verifier uses **bridgemoment32.py** for (5)–(7). Using the raw trace rows of **v32spec.py**, it subtracts $35\Delta$ from the final row of [W] and checks polynomial cancellation symbolically. The second uses **replaybridgemoment32.py**, the quadratic tests, rounding denominator $10^{12}$ and a different cover with nine ranges of $m$. The two scaled minima are 1761699358283 on 1638 low-purity counts and 311924046 on 2414 high-purity cases. It uses complementary cubics, polarization and transfers of **r32spec.py**, replacing the cost with the help of $\Delta=T_1(2,2)+32-2(m-16)-512/m$. It checks all signs by homogeneous Horner at the reversed endpoints and elimination from the other corner. Transfer checks use the 405 nodes per cut $800,802,\ldots,1600$ and $801,857,859,1599$, for 200475 independently recomputed coordinates. These are cross-checks, not a sampling argument for the interval.

The controls check paired values with ordinary and strict caps, the unsquared scalar tests and every possible count above five at sample dimensions. The polynomial tests include the old cost 300 substituted in both coordinates, another wrong cost 264, and multiplication of the entire certificate by $(m-859)^2-2$ which leaves both endpoint signs and the cancellation intact. There are 223 rejected tests, including range errors, omitting a child of a split and leaving a gap between the two mass ranges.

The last program tests the single-removal bounds on coherent sectors, including odd inputs with one fixed single. It also uses sums of two normalized paired powers on disjoint orbital supports with squared amplitudes $p,1-p$. There are no cross terms in the first two reductions, so both leading modes and the remaining purity cost can be checked by counting. The tests cover 3157 sectors (319 checks that reducing the dimension parameter fails in the sharp sector), 132 inputs with two active modes and 396 applications of the Young bound.

In discovery, in addition to the change in the moment bounds, one must keep the correct finite scalings of the mixed-parity entries in the numerical search. Dropping such entries or omitting a square root factor could fail to recover feasibility even at the known endpoint of [W]. Only the final integer polynomials enter the exact tests.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [F] [The preceding half-line and leading-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/front32.pdf).

* [S] [Simultaneous removals and Gaussian matching](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/spectrum.pdf).

* [B] [The eigenvector estimate](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/close56.pdf).

* [W] [Finite removal factors, the weighted recurrence and interval signs](https://github.com/DelicateNorman/pc-90157/blob/845d7742892cde2351ecb237e304e81cae47b93f/window32.pdf).
