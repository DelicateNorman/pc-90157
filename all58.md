---
title: "Yang pairing for every even fermionic reduction in 58 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior products on $\mathbb C^{58}$ with increasing determinants orthonormal. For a unit $2n$-form $Z$ write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$, linear in $Z$. Put $R_h(Z)=Z[h]Z[h]^*$, with trace $\binom{2n}h$.

**Theorem.** For every $1\le k<n<29$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2k}(Z))
 =\binom nk\binom{29-n+k}k\bigg/\binom{29}k .
$$
There is no restriction on the complex competitors. The four new cases are below. A split $a/b$ means either orientation at $2n=a+b$.
$$
\begin{array}{c|c|l|r}
 & j & \text{splits} & \text{maximum}\\\hline
0&(7,11,11)&14/22,\ 22/22&2164032/3335\\
1&(8,10,11)&16/20,\ 16/22,\ 20/22&2569788/3335\\
2&(9,9,11)&18/18,\ 18/22&11421280/14007\\
3&(9,10,10)&18/20,\ 20/20&59676188/70035
\end{array}
$$
For the displayed cases equality holds exactly for the normalized pairing powers
$P_n=\omega^n/(n!\sqrt{\binom{29}n})$, with $\omega=\sum_{a=1}^{29}e_{2a-1}e_{2a}$, up to phase and orbital unitaries. This resolves the fixed dimension. See [Q,F] for the question and leading asymptotics.

## Reduction and induction

Write $[\,\cdot\,]$ for the coefficient of the unit volume, and define the signed conjugate complement by $\langle *U,V\rangle=[UV]$. For positive half-degrees $j=(j_0,j_1,j_2)$ summing to 29 put
$$
 F_j=\max |[A_0A_1A_2]|^2,\qquad
 f(j)=\frac{\prod_i(29-j_i)!}{29!\prod_i j_i!},
$$
where $A_i$ are unit forms of degrees $b_i=2j_i$. Norming both sides of the split identifies the desired maximum with $F_{(k,n-k,29-n)}$ by using $*Z$ in the remaining position. Each maximizing state extends to such a triple. The paired inputs give $f(j)$ by counting, and complementation preserves pairing up to phase and complementary degree.

Sort the half-degrees. Of the 70 sorted triples, 62 have $j_0+j_1\le16$ and follow from [L]. The four with sum 17 follow from [Y]. The remaining four are precisely the table, in order of $(j_0+j_1,j_0)$. We prove the rows in this order. In each row put $F=F_j$, $f=f(j)$.

Assume a maximizing triple is not simultaneously paired in one frame up to phases. For equal degrees keep the third input fixed and polarize the symmetric product on the equal positions to obtain a diagonal maximum. Indeed $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law give this reduction. The fixed input cannot be paired, because a paired slot forces both others onto their paired lines. For remaining half-degrees $a,b$ the factors on primitive levels $l$ after division by $\sqrt f$ are
$\sqrt{\binom al\binom bl/(\binom{29-a}l\binom{29-b}l)}$ [I], strictly below one for $l>0$. Thus the diagonal triple is still nonpaired.

Normalize to positive volume. Norming and the one-body relation [A] give $A_sA_t=\sqrt F\,*A_i$ and $\sum_i R_1(A_i)=I$ for distinct $i,s,t$. For a move $j'=j+q(e_c-e_a)$ use
$$
 R_{2q}(A_a)\preceq [f(j')/f]R_{2q}(*A_c) \tag{1}
$$
whenever the sorted destination is earlier or identical. Indeed for a test $g$ of degree $2q$, with $t$ the remaining position,
$F\|\iota_g A_a\|^2=\|gA_cA_t\|^2\le F_{j'}\|gA_c\|^2$.
Here $\iota_g$ is adjoint multiplication. For an earlier destination $F_{j'}=f(j')$, while for a permutation $F_{j'}=F$. The numbers of moves at $q=1,2,3$ are $(4,4,4),(4,5,6),(4,6,6),(6,6,6)$.

# Mean two-body spectrum

Write $U=\sum_i R_2(A_i)/3$ with decreasing eigenvalues $y_i$. We use the comparison of [Y, Mean two-body spectrum] with the following exact data. In row order each entry of **all58.json.gz** is $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$. Divide $v$ by $10^9$ to get the first two numerical columns. The simultaneous overlap tree $\mathcal T$ [I] bounds the sum of squared paired amplitudes by $P$ in every frame, with individual amplitudes bounded by $\eta_i$ [S]. The six caps $W_*$ for the two-body reductions of the complements then the inputs pass cases II, II, II, III, III, III of [S].
$$
\begin{array}{c|c|c|c|rr|rr}
 &\sigma & \eta & P &\text{null}&\text{tests}&b&x\\\hline
0&.611111113&(.655,.529,.529)&.400&71&662&.563&1.10\\
1&.570305854&(.606,.539,.513)&.360&80&857&.602&1.08\\
2&.550000001&(.564,.564,.506)&.360&59&532&.600&1.05\\
3&.526315791&(.558,.525,.525)&.345&75&649&.611&1.04
\end{array}
$$
The counts give leaves below the threshold and quadratic tests respectively. We obtain
$$
 y_1<H=\sum_i j_i(30-j_i)/87-b,\qquad
 \sum_i(y_i-x)_+\le H-x . \tag{2}
$$
Here are the details of how to apply that comparison. Use $\tau=1-2/(30-j_0)$ since the restoration count is at most $30-j_0$. For a mode at $y\ge x$, its one-body matrix is at most $G(y)I$ [A,E] with
$$
 G(y)=\frac{1/3+\tau y}{1/2-y+(3/2+3\tau)y^2}.
$$
Both $G,yG$ decrease there. If $y_1\ge H$, the decreasing canonical pair coefficients of the top unit mode multiplied by $\sqrt{y_1}$ are bounded individually by $\sqrt{HG(H)}$. Their first $n'=29-d$ terms sum to at most the square root of $\langle\omega_{n'},U\omega_{n'}\rangle$ for the corresponding partial pairing sum.

Use the seven entries of $\mathcal B$ for $d=0,\ldots,6$. Follow [Y, Prefix comparisons] with the present $j,f,P,\eta$ and all moves (1) for $q=1,2$. In particular with $w$ outside particles, use primitive degree $l$ of the same parity between zero and $\min(2j_i-w,2n'-2j_i+w)$. For $z=j_i-(w+l)/2$, $t=n'-l-z$, the gain is $z(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom zq\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{z+q}q}{\binom{n'}q}.
$$
Use the four mass and outside prices, six paired charges and $8,9,10,12$ move prices respectively in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

For the indicated columns below, replace the basic check by the norming trees of [Y,D]. Keep the same basic rows, three prices per tested component and the 40 extra derivative prices at $d=2,3$ only. Use $P/3,2P/5,9P/20,P/2$ for the tangents and $(n'+1-j_t)/(n'+1-j_s)$ for the derivative ratio. Use the $10^4$ split grid, $10^{14}$ coupling grid and $10^{11}$ price divisor. No equal-input rows are needed here. The bounds are on squared prefix sums.
$$
\begin{array}{c|rrrr|rr|r}
 & d=1&2&3&4 &\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
0&-&162.60&154.60&-&17&2966&902\\
1&167.19&163.64&155.41&145.71&34&5004&584\\
2&167.86&164.40&155.78&146.19&35&5284&584\\
3&168.29&164.68&156.17&146.62&56&8800&584
\end{array}
$$
A dash retains the basic check. The least concave nondecreasing majorant of the bounds on the partial sums has squared increments summing to less than $H-.002$ in each row. Summation by parts against the decreasing coefficients and Cauchy give $y_1<H$ as in [D].

For $s\ge2$ eigenvalues exceeding $x$ with sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/29+3J^2/58\le T+s/9+s(T+J)/29+(C_s-s^2/29)/4,
$$
with $C_2=3G((H+x)/2)+G(x)$ and $C_s=s^2G(x)$ otherwise. For $s=2$ the difference of left and right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The second check instead uses the sharper [C] comparison for each possible count. This proves (2).

# A linear refinement of the lifting estimate

Rows 1 through 3 use [Y, Lifting at unequal degrees] with a bound that retains the unused parts of two spectral estimates. This lets us apply a second, tighter comparison in row 3. We give the refinement and all constants here.

In position $i$ write $X=A_i$ of degree $p$, and let $Y,Z$ be the other two inputs. Put $B=R_2(X)$, $\rho=R_1(X)$, $\Delta=\operatorname{Tr}(\rho-pI/58)^2$, and define
$$
 V=\operatorname{Tr}(B-hI)^2,\qquad R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
Each use of a letter in the table assumes $V\le V_*$ and $R\le R_*$. The caps $W_*$ give $B\preceq KI$ in every application.
$$
\begin{array}{c|rrrrr|rrrr|rr}
 &p&h&K&V_*&R_*& L&M&S&m_0&u&v\\\hline
 A&16&.08&5.91&41&68&4.31&800&390&207&1.8&2.4\\
 B&20&.12&6.66&51&90&6.52&1050&600&334&0&2.8\\
 C&22&.15&6.94&55&99&7.72&1100&730&430&0&2.9\\
 D&18&.10&6.32&51&98&5.38&930&630&283&0&0\\
 E&20&.12&6.66&61&131&6.52&1050&920&356&.6&3.5\\
 F&20&.12&6.66&55&105&6.52&1050&705&343&0&3.1
\end{array}
$$
The next table gives the quadratic coefficients in units of $10^{-5}$ and five lifting parameters.
$$
\begin{array}{c|rrr|rrrrr}
 &10^5 a&10^5 b&10^5 c&x_0&y_0&e_0&d&q\\\hline
 A&6510&785&855&.2275&.159&119&.55&.078\\
 B&6410&825&678&.2306&.116&156&.29&.024\\
 C&7050&760&660&.2253&.104&242&.21&.016\\
 D&6010&760&750&.2277&.134&72&.48&.026\\
 E&5640&750&680&.2223&.125&69&.51&.025\\
 F&5960&810&675&.2223&.125&69&.51&.025
\end{array}
$$

## The contracted square

Write $\mathcal C T=\sum_a\iota_{e_a}T L_{e_a}$ for contraction with $L_g$ left multiplication, and $\mathcal D$ for its Hilbert--Schmidt adjoint. For $C_B=\mathcal C((B-hI)^2)$ we claim
$$
 \operatorname{Tr} C_B^2\le M\Delta+S+u(V-V_*)+v(R-R_*) . \tag{3}
$$
Use $s_0=1.05$, $g(z)=1/\max(1,4(z-.88))$, and let $l(z)$ be zero up to $s_0$ and $z(z-s_0)/(z-h)^2$ thereafter. As in [Y, Contracted square], the one-body matrices $\rho_j$ of the unit eigenmodes at $z_j$ satisfy $\rho_j\preceq g(z_j)I$. To check the only parameter-dependent step set $\tau=1-2/(30-p/2)$. On $1.13\le z\le K$, $0\le t\le1$ check the positive denominator and
$$
 4(z-.88)(t+\tau z)t(1-t)\le z^2(\tau+(1-\tau)t)-(2z-1)t^2.
$$
This is the occupation comparison in [Y] with $t$ the mean occupation of a canonical pair. The Pauli bound covers the remaining range.

Put $w_j=(z_j-h)^2$. Then $C_B=\sum_j w_j\rho_j$. The part $C_0$ using $(1-l(z_j))w_j$ in place of $w_j$ is bounded by $57h^2 I+D\rho$, $D=(s_0-2h)(p-1)$, by summing the affine weights $h^2+(s_0-2h)z_j$. Pair with $C_0$ and center $\rho$. The inequalities $57h^2+Dp/58\le .94 L$ and $D^2\le .24(.94)M$ give $\operatorname{Tr} C_0^2\le L\operatorname{Tr} C_0+M\Delta$ by charging $.06\operatorname{Tr} C_0^2$ to the centered term.

For $0\le z\le t\le K$ the finite checks verify
$$
\begin{aligned}
 g(t)[1-(1-l(z))(1-l(t))]+\frac{L}{2V_*}(2-l(z)-l(t))\\
 \le a+b(2K-z-t)+c(K-z)(K-t).
\end{aligned}
$$
Raising arguments below $s_0$ to $s_0$ suffices. The first check uses rational rectangles as in [Y]. The second uses Bernstein subdivision after putting $z=s_0+y(t-s_0)$ for $0\le y\le1$ and splitting at $t=1.13$. Both checks also cover the occupation comparison above.

Multiply by $2w_iw_j$ and sum over ordered pairs, using $z,t$ in increasing order for each. Since $\operatorname{Tr}(\rho_i\rho_j)\le2g(t)$ and $\operatorname{Tr}C_0\le2V$, the bound on $\operatorname{Tr} C_B^2-M\Delta$ becomes
$$
 D(V,R)=2[aV^2+2bVR+cR^2+LV(1-V/V_*)].
$$
Indeed the second term on the left absorbs $(V/V_*)L\operatorname{Tr}C_0$. For the refinement observe that $aV_*\le L$ and
$$
 0\le u\le4aV_*-2L,\qquad 0\le v\le4bV_*+2cR_*.
$$
The first upper bound is the minimum derivative in $V$ on the rectangle. The second bounds the secant slope in $R$ from below at $V=V_*$ when the right endpoint is $R_*$. Thus first increasing $V$ and then $R$ costs at least $u(V_*-V)+v(R_*-R)$. Since $D(V_*,R_*)\le S$, this proves (3). The replay checks the affine bound directly by its nine Bernstein coefficients.

## Odd degrees and lifting

For a unit $d'$-form $T$ with $d'=p+1$ we need an upper bound on $\operatorname{Tr}R_3(T)^2$. As in [Y, An odd-degree purity estimate], the self traces are simultaneous averages over odd $j=1,3,\ldots,d'$ of
$$
 Q_r(j)=\sum_l(-1)^l\binom{d'-j}l^2\binom j{r-l}.
$$
The top trace equals one, forcing the odd parity. Since $\operatorname{Tr}R_1(T)^2\ge (d')^2/58$, adding a positive multiple of $Q_1-(d')^2/58$ to $Q_3$ gives the following upper bounds after maximizing over odd $j$.
$$
\begin{array}{c|rrrr}
 d'&17&19&21&23\\\hline
 \text{multiple}&85/6&97/6&85/6&24\\
 \text{bound}&295885/348&136363/116&176295/116&61019/29
\end{array}
$$
The checks use triangular inversion and the explicit sum independently. Each bound times $V_*+2h\binom p2-1653h^2$ is less than $m_0^2$. By complementary split transposition and Cauchy this proves $\operatorname{Tr}(R_{p-2}(X)R_{p-2}(T))\le m_0$.

Let $A_X,A_Y,A_Z$ now denote projections of the three third reductions onto $\ker\mathcal C$. Put $\theta=\operatorname{Tr} A_X^2$, $m_3=\operatorname{Tr} A_X(A_Y+A_Z)$, $s_1=\operatorname{Tr}(A_X^2\mathcal D B)$. Define
$$
 J=x_0I+y_0B,\qquad
 E g=\frac{*((\iota_g Y)Z+(\iota_g Z)Y)}{2\sqrt F}-(Jg)X
$$
for two-forms $g$. Put $\alpha=1-(p-2)/54$, $\nu=1-(p-1)(p-2)/2970$, $\ell=54-p$. By [Y, (7)] and its double contraction bound,
$$
\begin{aligned}
 m_3+(3x_0-1/2)\theta+y_0s_1
 &\le \sqrt{\ell s_1+(\ell+6m_0/(\ell+1))\theta}\,\|E\|_{\rm HS}\\
 &\quad+3y_0\alpha\sqrt{\theta\operatorname{Tr} C_B^2}
       +3y_0\nu\sqrt{\theta\Delta V}.
\end{aligned}
$$
The derivation uses even degrees with sum 58, norming, and the preceding mixed bound. In particular the contraction factors on strings starting at $j=0,1,2,3$ satisfy
$$
 (3-j)(56-p-j)\le\ell+\frac2{\ell+1}\binom{3-j}2\binom{57-p-j}2
$$
in every row. It permits equal inputs and includes both other projections even if one equals $A_X$.

Define
$$
 j_0=\tfrac12-3x_0+d+q+\frac{\ell+6m_0/(\ell+1)}{4e_0},\quad
 c_1=\frac{(3y_0\alpha)^2}{4d},\quad c_2=\frac{(3y_0\nu)^2V_*}{4q}.
$$
Charge $e_0\|E\|_{\rm HS}^2,d\theta,q\theta$ to the respective terms. Since $\ell\le4e_0y_0$ and $s_1\ge0$, (3) gives the following nonnegative row.
$$
 e_0 e+j_0\theta-m_3+(c_1 M+c_2)\Delta
 +c_1[S+u(V-V_*)+v(R-R_*)]. \tag{4}
$$
Here use the linear majorant $e$ for $\|E\|_{\rm HS}^2$ from [Y, Extra rows]. With $G_0$ the unscaled two-removal Gram numerator at $X$ [S, (5)], $l'=\binom{\deg Y}2+\binom{\deg Z}2$ and $d'=\binom{58-p}2$, it is
$$
 e=\frac{\mathbf1^tG_0\mathbf1-(F-f)(l')^2/d'}{4f}
 -\operatorname{Tr}[J(R_2(Y)+R_2(Z))]+\operatorname{Tr}[J^2R_2(*X)].
$$
Projection off multiplication by $X$ gives $\mathbf1^tG_0\mathbf1\ge F(l')^2/d'$, proving the claimed direction since $F\ge f$.

# Cases and exact certificates

Use the row order of [Y, Exact linear comparisons], with the following specifications.

* Start with the five equations for the one-body traces and equal squared products, $F-f$ and one. For equal positions $i<j$ include $\operatorname{Tr}(R_{b_i}(A_i)R_{b_i}(A_j))-1$, zero by diagonalization. Include mixed weights and rectangular projections in alternating order for $01,02,12$ from order zero through the smaller degree.
* Use all permitted two- and three-pair moves in increasing donor, destination, order and test position order. In rows 0 and 1 only, use $f(j_0,j_0,29-2j_0)-\|A_0^2\|^2$ by [L]. There is no such upper bound imposed on an 18-form square. Use even self weights of all three positions and the last self projections at orders $b_1+1$ through $b_2$.
* Take the square projection Grams on the first two positions at order one, on all three from two through $b_0$, and on the last two thereafter through $b_1$. Take the compressed order-two and full order-four and order-six tests in each position, since $j_i+3\le14$ for the higher multiplication bounds [L]. Use the centered joint Grams with the five trace sandwiches per position and the permitted one-pair sandwiches in increasing donor order.
* Insert the case rows below. Finish with the uncentered mean sandwich and the cubic comparison $\operatorname{Tr}[(U-p_*I)^2(xI-U)]+(H-p_*)^2(H-x)$ of [A] from (2), where $p_*=\sum_i\binom{j_i}2/(3\binom{29}2)$.

For a letter in the lifting table, the two **threshold** records each insert one row, $V-V_*$ then $R-R_*$ in separate records. If neither is nonnegative, both upper bounds hold and we may use the **lift** (4).

1. Row 0 needs no insertions.
2. Row 1 takes the two threshold records for each of A, B, C in positions 0, 1, 2 respectively. The seventh record inserts all three lifts in that order.
3. Row 2 takes the two threshold records for D in position 0, then one record with its lift.
4. Row 3 takes the two threshold records for E in position 1. If both tests are negative, E applies at positions 1 and 2 because the inputs coincide. Take two more records, each inserting both E lifts in increasing order, followed by one threshold test for F in position 1. If these also fail, F applies at both positions. Insert just the two F lifts in the last record.

Thus even a threshold equality is covered. The two threshold tests for letter F use only the earlier bounds from letter E.

For each record $[D',J',Y']$ in $\mathcal R$, multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'$. The first five prices are unrestricted. The remaining prices are lower triangles with off-diagonal products counted twice. Both calculations give the following counts per record.
$$
\begin{array}{c|r|rrrr}
 &\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
0&1&850&221&392&115\\
1&6&865&234&405&117\\
1&1&867&236&407&117\\
2&3&874&241&412&119\\
3&2&922&245&428&121\\
3&2&924&247&430&121\\
3&1&923&246&429&121
\end{array}
$$
Every coefficient including the constant vanishes. All terms are nonnegative after the equations, and the price on one is strictly positive, a contradiction. This excludes a nonpaired maximum in each successive row and completes the proof.

\newpage

## Reproduction

Keep **all58.json.gz** compressed, **data58.py** and earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands check all records in raw traces and transfer coordinates, including the scalar estimates. The third and fourth run just the scalar checks. The remaining commands test scope, errors and exterior examples. The last command reuses the mixed-map controls of [Y] and needs NumPy. The replay can use gmpy2 for speed.

~~~sh
python3 -B verifyall58.py
python3 -B replayall58.py
python3 -B verifyrates58.py
python3 -B replayrates58.py
python3 -B checkscope58.py
python3 -B checkall58.py
python3 -B checkodd58.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/8cd4ba0a243e04a2341aaf28c04e63289909e291/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
