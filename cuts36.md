---
title: "Yang pairing at every even cut of 36 fermions in 60 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior products on $\mathbb C^{60}$ with increasing determinants orthonormal. For a unit $2n$-form $Z$ write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$, linear in $Z$. Put $R_h(Z)=Z[h]Z[h]^*$, with trace $\binom{2n}h$.

**Theorem.** For $1\le k<18$,
$$
 \max_{\|Z\|=1,\ \deg Z=36}\lambda_{\max}(R_{2k}(Z))
 =\binom{18}k\binom{12+k}k\bigg/\binom{30}k .
$$
The maximum is over all complex competitors. Each row below gives an exact value, also for its complementary formulations. A split $a/b$ means $2n=a+b$ and $h=a$ or $b$.
$$
\begin{array}{c|c|l|r}
 r&j&\text{splits}&\text{maximum}\\\hline
6&(6,12,12)&12/24,\ 24/24&420784/725\\
7&(7,11,12)&14/22,\ 14/24,\ 22/24&571064/725\\
8&(8,10,12)&16/20,\ 16/24,\ 20/24&3140852/3335\\
9&(9,9,12)&18/18,\ 18/24&1998724/2001
\end{array}
$$
For the displayed cases equality holds exactly for the normalized pairing powers
$P_n=\omega^n/(n!\sqrt{\binom{30}n})$, with $\omega=\sum_{a=1}^{30}e_{2a-1}e_{2a}$, up to phase and orbital unitaries. This is a partial result for the finite conjecture. See [Q,F] for the question and leading asymptotics.

## Reduction and induction

Write $[\,\cdot\,]$ for the coefficient of the unit volume, and define the signed conjugate complement by $\langle *U,V\rangle=[UV]$. For positive half-degrees $j=(j_0,j_1,j_2)$ summing to 30 put
$$
 F_j=\max |[A_0A_1A_2]|^2,\qquad
 f(j)=\frac{\prod_i(30-j_i)!}{30!\prod_i j_i!},
$$
where $A_i$ are unit forms of degrees $b_i=2j_i$. Norming both sides of the split identifies the desired maximum with $F_{(k,n-k,30-n)}$ by using $*Z$ in the remaining position. Each maximizing state extends to such a triple. The paired inputs give $f(j)$ by counting, and complementation preserves pairing up to phase and complementary degree.


Sort the half-degrees. We number positions and parameter rows from zero. If the two smallest entries sum to at most 16 use [L], and if they sum to 17 use [N]. This leaves exactly the four rows above for $n=18$. Write $F=F_j$, $f=f(j)$ and argue in increasing order of $r$.

Suppose a maximizing triple is not simultaneously paired up to phases. At $r=6,9$ we can require the two equal-degree inputs to coincide. Indeed fix the third input and apply $4AB=(A+B)^2-(A-B)^2$ and the parallelogram identity to the other two. The fixed input cannot be paired, since for a paired slot the primitive factors of the other half-degrees $a,b$, divided by $\sqrt f$, are
$\sqrt{\binom al\binom bl/(\binom{30-a}l\binom{30-b}l)}$ [I,M]. These are strictly below one for $l>0$ since $a+b<30$. Thus a paired fixed input would force the original triple to be paired. The diagonal maximum remains nonpaired.

Normalize to positive volume. Norming and the one-body relation [A] give $A_sA_t=\sqrt F\,*A_i$ and $\sum_i R_1(A_i)=I$ for distinct $i,s,t$. For a move $j'=j+q(e_c-e_a)$ use
$$
 R_{2q}(A_a)\preceq [f(j')/f]R_{2q}(*A_c) \tag{1}
$$
for $q=1,2,3$ and distinct positions $a,c$ whenever the two smallest entries of $j'$ sum to at most 17, or sum to 18 with smallest entry at most $r$. Indeed for a test $g$ of degree $2q$, with $t$ the remaining position,
$F\|\iota_g A_a\|^2=\|gA_cA_t\|^2\le F_{j'}\|gA_c\|^2$.
Here $\iota_g$ is adjoint multiplication. For an earlier destination $F_{j'}=f(j')$, while for a permutation $F_{j'}=F$. The counts in order of $q$ are $(4,4,4),(4,4,4),(3,5,5),(4,4,6)$.

# Mean spectrum

Write $U=\sum_i R_2(A_i)/3$ with decreasing eigenvalues $y_i$. In particular, different inputs need not have the same leading eigenmode.

Read **cuts36.json.gz** in increasing order of $r$. Each record group is $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ as in [Y]. Divide the four integers in $v$ by $10^9$ to obtain $\sigma$ and the three individual paired amplitude caps $\eta_i$ from [S]. The simultaneous overlap tree $\mathcal T$ [I] gives the cap $P$ on their actual squared sum in any one frame. The counts below give null leaves and remaining quadratic tests. The six caps in $W_*$ for $R_2(*A_i)$ then $R_2(A_i)$ pass cases II, II, II, III, III, III of [S]. All decimals are exact.
$$
\begin{array}{c|c|c|c|rr|rr}
 r&\sigma &\eta &P&\text{null}&\text{tests}&b&x\\\hline
6&.666666668&(.718,.544,.544)&.480&35&306&.485&1.17\\
7&.622738895&(.667,.542,.522)&.425&47&414&.550&1.13\\
8&.587038829&(.619,.554,.506)&.380&69&683&.595&1.10\\
9&.571428573&(.580,.580,.499)&.365&92&839&.602&1.09
\end{array}
$$
We claim
$$
 y_1<H=\sum_i j_i(31-j_i)/90-b,\qquad
 \sum_i(y_i-x)_+\le H-x . \tag{2}
$$
Apply the mean comparison of [N] without a purity condition. Use $\tau=1-2/(31-j_0)$ since the restoration count is at most $31-j_0$. For a mode at $y\ge x$, its one-body matrix is at most $G(y)I$ [A,E] with
$$
 G(y)=\frac{1/3+\tau y}{1/2-y+(3/2+3\tau)y^2}.
$$
Both $G,yG$ decrease there. If $y_1\ge H$, the decreasing canonical pair coefficients of the top unit mode multiplied by $\sqrt{y_1}$ are bounded individually by $\sqrt{HG(H)}$. Their first $n'=30-d$ terms sum to at most the square root of $\langle\omega_{n'},U\omega_{n'}\rangle$ for the corresponding partial pairing sum.

## Prefix and excess tests

Use the seven entries of $\mathcal B$ for $d=0,\ldots,6$. Follow [Y, Prefix comparisons] with the present $j,f,P,\eta$ and all moves (1) for $q=1,2$. In particular with $w$ outside particles, use primitive degree $l$ of the same parity between zero and $\min(2j_i-w,2n'-2j_i+w)$. For $z=j_i-(w+l)/2$, $t=n'-l-z$, the gain is $z(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom zq\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{z+q}q}{\binom{n'}q}.
$$
Use the four mass and outside prices, six paired charges and eight move prices per case in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

For the indicated columns below, replace the basic check by the norming trees of [Y,D]. Keep the same basic rows, three prices per tested component and the 40 extra derivative prices at $d=2,3$ only. Use $P/3,2P/5,9P/20,P/2$ for the tangents and $(n'+1-j_t)/(n'+1-j_s)$ for the derivative ratio. Use the $10^4$ split grid, $10^{14}$ coupling grid and $10^{11}$ price divisor. No equal-input rows are needed here. The bounds are on squared prefix sums.

$$
\begin{array}{c|rrrr|rr|r}
 r& d=1&2&3&4&\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
6&-&-&-&-&0&0&1281\\
7&177.46&173.55&165.68&155.12&62&8586&609\\
8&178.79&174.99&166.99&156.60&49&6957&609\\
9&179.24&175.53&166.96&157.12&66&9468&609
\end{array}
$$
A dash retains the basic check. The least concave nondecreasing majorant of the bounds on the partial sums has squared increments summing to less than $H-.0006$ in each row. Summation by parts against the decreasing coefficients and Cauchy give $y_1<H$ as in [D].

For $s\ge2$ eigenvalues exceeding $x$ with sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/30+3J^2/60\le T+s/9+s(T+J)/30+(C_s-s^2/30)/4,
$$
with $C_2=3G((H+x)/2)+G(x)$ and $C_s=s^2G(x)$ otherwise. For $s=2$ the difference of left and right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The second check instead uses the sharper [C] comparison for each possible count. This proves (2).


# Weighted lifting

The new step is to weight the two products of lifts separately in a two-form eigenbasis. This uses part of the positive term involving the lifted second reduction to lower the cost of both products.

In position $i$ write $X=A_i$ of degree $p$, and let $Y,Z$ be the other two inputs. Put $B=R_2(X)$, $\rho=R_1(X)$, $\Delta=\operatorname{Tr}(\rho-pI/60)^2$, and define
$$
 V=\operatorname{Tr}(B-hI)^2,\qquad R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
Each use of a lift in the table assumes $V\le V_*$ and $R\le R_*$. The caps $W_*$ give $B\preceq KI$ in every application.

Use the 28 rows of **coeffs36.txt** in file order. They are part of the certificate, read as exact fractions, with columns
$$
\begin{gathered}
 p,h,K,V_*,R_*,L,M,a,b,c,S,m_0,u,v,\\
 x_0,y_0,e_0,d,q,s_0,\lambda,w,z,D.
\end{gathered}
$$
Here $b$ is local to this estimate. We specify below which hypotheses precede each use of a row.

## Odd degrees and lifting

For a unit $d'$-form $T$ with $d'=p+1$ we need an upper bound on $\operatorname{Tr}R_3(T)^2$. As in [Y, An odd-degree purity estimate], the self traces are simultaneous averages over odd $j=1,3,\ldots,d'$ of
$$
 Q_r(j)=\sum_l(-1)^l\binom{d'-j}l^2\binom j{r-l}.
$$
The top trace equals one, forcing the odd parity since $Q_{d'}(j)=(-1)^{d'-j}$. Since $\operatorname{Tr}R_1(T)^2\ge (d')^2/60$, adding a positive multiple of $Q_1-(d')^2/60$ to $Q_3$ gives the following upper bounds after maximizing over odd $j$.
$$
\begin{array}{c|rrrrrr}
 d'&15&17&19&21&23&25\\\hline
 \text{multiple}&49/6&85/6&97/6&85/6&24&33\\
 \text{bound}&4375/8&61387/72&424403/360&12187/8&10557/5&11125/4
\end{array}
$$
The checks use triangular inversion and the explicit sum independently. Each bound times $V_*+2h\binom p2-1770h^2$ is less than $m_0^2$. By complementary split transposition and Cauchy this proves $\operatorname{Tr}(R_{p-2}(X)R_{p-2}(T))\le m_0$.

Let $A_X,A_Y,A_Z$ now denote projections of the three third reductions onto $\ker\mathcal C$. Put $\theta=\operatorname{Tr} A_X^2$, $m_3=\operatorname{Tr} A_X(A_Y+A_Z)$, $s_1=\operatorname{Tr}(A_X^2\mathcal D B)$. Define
$$
 J=x_0I+y_0B,\qquad
 E g=\frac{*((\iota_g Y)Z+(\iota_g Z)Y)}{2\sqrt F}-(Jg)X
$$
for two-forms $g$. Put $\alpha=1-(p-2)/56$, $\nu=1-(p-1)(p-2)/3192$, $\ell=56-p$. Write $A=A_X$, $U_3=\mathcal D B$ with $\mathcal D$ the Hilbert--Schmidt adjoint of $\mathcal C T=\sum_i\iota_{e_i} T L_{e_i}$ and $L_g$ left multiplication. As in [Y, proof of (7)] for multiplication $W_3$ by $X$,
$$
 W_3^*\mathcal D E=R_3(Y)+R_3(Z)+W_3^*W_3[(1/2-3x_0)I-y_0 U_3].
$$
The derivation uses even degrees with sum 60, norming, and the preceding mixed bound for the contraction estimate. In particular the contraction factors on strings starting at $j=0,1,2,3$ satisfy
$$
 (3-j)(58-p-j)\le\ell+\frac2{\ell+1}\binom{3-j}2\binom{59-p-j}2
$$
in every row. To see the dependence on dimension, the split identity gives
$$
 W_3^*W_3=I-\Gamma_3(\rho)+\mathcal D B-R_3(X)
 =\mu I-\nu\Gamma_3(\rho)+\alpha\mathcal D B-A_X
$$
for multiplication $W_3$ by $X$, where $\Gamma_j$ denotes summed one-body action. The scalar $\mu$ drops out on pairing with $A_X$. Indeed $\mathcal C\mathcal D B=56B+(p-1)\Gamma_2(\rho)$ and $\mathcal C\Gamma_3(\rho)=57\Gamma_2(\rho)+pI$, giving precisely $\alpha,\nu$ above. Pair the identity for $W_3^*\mathcal D E$ with $A$ and take real parts. Using the double contraction estimate of [Y,N] with these string factors gives
$$
\begin{aligned}
 m_3+(3x_0-1/2)\theta+y_0s_1
 &\le \sqrt{\ell s_1+(\ell+6m_0/(\ell+1))\theta}\,\|E\|_{\rm HS}\\
 &\quad+y_0\alpha|\operatorname{Tr} A U_3^2|
 +y_0\nu|\operatorname{Tr} A\Gamma_3(\rho)U_3|.
\end{aligned}\tag{3}
$$

## Resolving the products

Let $H_1=\mathbb C^{60}$. Split a three-form by $T a=\sum_i\iota_{e_i}a\otimes e_i$ into $\Lambda^2 H_1\otimes H_1$, so $T^*T=3I$. Put
$$
 Y_0=TAT^*,\quad W=I-TT^*,\quad C=B-hI,\quad Q=\rho-pI/60 .
$$
Because $A$ pairs to zero with every single lift, centering adds only vanishing terms. We have
$$
\begin{aligned}
 \operatorname{Tr} A U_3^2&=-\operatorname{Tr} Y_0(C\otimes I) W(C\otimes I),\\
 \operatorname{Tr} A\Gamma_3(\rho) U_3&=\operatorname{Tr} Y_0(C\otimes Q).
\end{aligned}
$$
Indeed $T^*(C\otimes I)T=U_3-3hI$, and the term with $C^2$ drops out. In the second identity move $\Gamma_3(Q)$ through $T^*$ by the derivation rule. The term with $\Gamma_2(Q)C\otimes I$ again pairs to zero.

Use blocks in a unit eigenbasis $g_i$ of $B$, with eigenvalues $t_i$ and $\sigma_i=R_1(g_i)$. Then
$\|W_{ij}\|_{\rm HS}^2=\operatorname{Tr}(\sigma_i\sigma_j)$.
In fact the $(a,b)$ entry of $W_{ij}$ is
$\langle\iota_{e_b}g_i,\iota_{e_a}g_j\rangle$ by anticommutation. For $w\ge0$,
$$
 \sum_{i,j}(1+w(t_i+t_j))\|(Y_0)_{ij}\|_{\rm HS}^2
 =9\theta+6w s_1,
$$
since $Y_0^2=3TA^2T^*$. Write $v_i=(t_i-h)^2$. Weighted Cauchy bounds the first absolute trace in (3) by
$$
 \sqrt{(9\theta+6w s_1) Z_w},\qquad
 Z_w=\sum_{i,j}\frac{v_i v_j\operatorname{Tr}(\sigma_i\sigma_j)}{1+w(t_i+t_j)}.
$$
Using weight $z\ge0$ on the diagonal blocks bounds the second by
$$
 \sqrt{(9\theta+6z s_1)\Delta V_z},\qquad
 V_z=\sum_i\frac{v_i}{1+2zt_i}\le \frac{V_*+2zR_*}{1+2zK}.
$$
The last inequality uses the secant of the convex reciprocal on $[0,K]$.

## Bounding the weighted sum

We claim
$$
 Z_w\le M\Delta+S+u(V-V_*)+v(R-R_*) .\tag{4}
$$
Use the tabulated $s_0$, $g(z)=1/\max(1,4(z-.88))$, and let $l(z)$ be zero up to $s_0$ and $z(z-s_0)/(z-h)^2$ thereafter. Here $2h<s_0$ makes $l$ nondecreasing with $0\le l\le1$. As in [Y, Contracted square], the one-body matrices $\sigma_j$ of the unit eigenmodes at $t_j$ satisfy $\sigma_j\preceq g(t_j)I$. To check the only parameter-dependent step set $\tau=1-2/(31-p/2)$. On $1.13\le z\le K$, $0\le t\le1$ check the positive denominator and
$$
 4(z-.88)(t+\tau z)t(1-t)\le z^2(\tau+(1-\tau)t)-(2z-1)t^2.
$$
This is the occupation comparison in [Y] with $t$ the mean occupation of a canonical pair. The Pauli bound covers the remaining range.

Put $r(t)=1-l(t)$ locally and $C_0=\sum_i r(t_i)v_i\sigma_i$. Because $r(t)(t-h)^2\le h^2+(s_0-2h)t$, we have $C_0\preceq59h^2 I+D_0\rho$ with $D_0=(s_0-2h)(p-1)$. The checks give
$$
 59h^2+D_0p/60\le(1-\lambda)L,\qquad D_0^2\le4\lambda(1-\lambda)M,\quad 0<\lambda<1.
$$
Pair with $C_0$ and use $D_0\operatorname{Tr}(C_0Q)\le\lambda\operatorname{Tr} C_0^2+(1-\lambda)M\Delta$ to get $\operatorname{Tr} C_0^2\le L\operatorname{Tr} C_0+M\Delta$.

For real $0\le i\le j\le K$ the checks give
$$
 \frac{g(j)(1-r(i)r(j))}{1+w(i+j)}+\frac D2(r(i)+r(j))
 \le a+b(2K-i-j)+c(K-i)(K-j). \tag{5}
$$
For $j\le s_0$ use the minimum of the right side at $(s_0,s_0)$. When $i\le s_0\le j$, the difference of left and right is convex in $i$, so both endpoints $0,s_0$ suffice. On the remaining triangle the first check takes rational rectangles, bounds the decreasing prefactor at the lower corner and uses bilinearity at the four corners of the ranges of $r$. The second check uses Bernstein subdivision after putting $i=s_0+t(j-s_0)$ for $0\le t\le1$, or $i=0$, and splitting at $j=1.13$. Both also check the occupation inequality.

In $Z_w$ split off the fraction $r(t_i)r(t_j)$ of each summand and discard its denominator, costing at most $\operatorname{Tr} C_0^2$. For the rest apply (5) with sorted eigenvalues since $\operatorname{Tr}(\sigma_i\sigma_j)\le2g(\max(t_i,t_j))$. Summing (5) with weights $2v_iv_j$ over ordered pairs absorbs $DV\operatorname{Tr} C_0$. Using $\operatorname{Tr} C_0\le2V$ gives
$$
 Z_w-M\Delta\le 2(aV^2+2bVR+cR^2)+2V\max(0,L-DV).
$$
To compare with the affine expression in (4), check both alternatives in the maximum and $R=0,R_*$ by convexity in $R$. For each quadratic difference in $V$, check the endpoints and any interior minimum on $[0,V_*]$. The replay uses Bernstein coefficients on six equal subintervals instead. This proves (4).

## Linear row

The constants satisfy
$$
 \frac{\ell}{4e_0}+\frac23(wd+zq)\le y_0 .
$$
Charge $e_0\|E\|_{\rm HS}^2$ to the first product in (3), and $d(\theta+2ws_1/3)$ and $q(\theta+2zs_1/3)$ to the other two by the arithmetic-geometric mean inequality. Since $s_1\ge0$, substitution of (4) gives the nonnegative row
$$
 e_0 e+j_0\theta-m_3+(c_1 M+c_2)\Delta
 +c_1[S+u(V-V_*)+v(R-R_*)], \tag{6}
$$
where
$$
 j_0=\tfrac12-3x_0+d+q+\frac{\ell+6m_0/(\ell+1)}{4e_0},\quad
 c_1=\frac{(3y_0\alpha)^2}{4d},\quad c_2=\frac{(3y_0\nu)^2(V_*+2zR_*)}{4q(1+2zK)}.
$$
Here use the linear majorant $e$ for $\|E\|_{\rm HS}^2$ from [Y, Extra rows]. With $G_0$ the unscaled two-removal Gram numerator at $X$ [S, (5)], $l'=\binom{\deg Y}2+\binom{\deg Z}2$ and $d'=\binom{60-p}2$, it is
$$
 e=\frac{\mathbf1^tG_0\mathbf1-(F-f)(l')^2/d'}{4f}
 -\operatorname{Tr}[J(R_2(Y)+R_2(Z))]+\operatorname{Tr}[J^2R_2(*X)].
$$
Projection off multiplication by $X$ gives $\mathbf1^tG_0\mathbf1\ge F(l')^2/d'$, proving the claimed direction since $F\ge f$.

# Cases and exact certificates

Use [Y, Exact linear comparisons] with the following order.

* Take the five equations for the one-body traces and equal squared products, $F-f$ and one. At $r=6,9$ insert $\operatorname{Tr}(R_h(A_i)R_h(A_j))-1$ on the equal positions, $h=24,18$ respectively, zero by polarization. Include mixed weights and rectangular projections in alternating order for $01,02,12$ from order zero through the smaller degree.
* Use every permitted two- and three-pair move in increasing donor, destination, order and test position order. Only for $r<9$ use $f(r,r,30-2r)-\|A_0^2\|^2$ by [L] since $2r\le16$. Then use the even self weights at all positions and the last self projections above degree $b_1$ through 24.
* Take the square projection Grams on the first two positions at order one, on all three from two through $b_0$, and on the last two thereafter through $b_1$. Take the compressed order-two and full order-four and order-six tests in each position, since $j_i+3\le15$ for the higher multiplication bounds [L]. Use the centered joint Grams with the five trace sandwiches per position and the permitted one-pair sandwiches in increasing donor order.
* Insert the case rows below. Finish with the uncentered mean sandwich and the cubic comparison $\operatorname{Tr}[(U-p_*I)^2(xI-U)]+(H-p_*)^2(H-x)$ of [A] from (2), where $p_*=\sum_i\binom{j_i}2/(3\binom{30}2)$.

The group starts below refer to **coeffs36.txt**. Each group consists of three consecutive rows applied to positions 0, 1 and 2 respectively, except at $r=6$ where row 0 alone applies in position 1.
$$
\begin{array}{c|l|r}
 r&\text{group starts}&\text{records}\\\hline
6&0&3\\
7&1&7\\
8&4,7,10,13,16&31\\
9&19,22,25&19
\end{array}
$$
For each group in turn, test each of its rows in order, first $V-V_*$ then $R-R_*$ in separate records. In each record insert (6) for each row of the immediately preceding group in order, if any, followed by the test. The record excludes the case that the test is nonnegative, so the next group can use all the current lifts. After the last group take one final record with its lifts alone. Both equal-degree positions at $r=9$ are included separately.

For each record $[D',J',Y']$ in $\mathcal R$, multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'$. The first five prices are unrestricted. The remaining prices are lower triangles with off-diagonal products counted twice. Both calculations give the following counts per record.
$$
\begin{array}{r|r|rrrr}
 r&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
6&3&848&221&392&114\\
7&6&853&224&395&116\\
7&1&855&226&397&116\\
8&6&844&233&399&118\\
8&24&847&236&402&118\\
8&1&846&235&401&118\\
9&6&871&238&409&120\\
9&12&874&241&412&120\\
9&1&873&240&411&120
\end{array}
$$
Every coefficient including the constant vanishes. All terms are nonnegative after the equations, and the price on one is strictly positive, a contradiction. This excludes a nonpaired maximum in each successive row and completes the proof.

## Reproduction

Leave **cuts36.json.gz** compressed, **prices36.py**, **coeffs36.txt** and earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands check the records in raw traces and transfer coordinates, including the scalar checks. The third and fourth run those scalar checks separately. The fifth verifies scope, order of use and the constants in (6). The last three test error detection, paired spectra, the split products and the mixed maps from [Y]. The last two need NumPy. Both calculations can use gmpy2 for speed.

~~~sh
python3 -B verifycuts36.py
python3 -B replaycuts36.py
python3 -B verifyproducts36.py
python3 -B replayproducts36.py
python3 -B checkplan36.py
python3 -B checkcuts36.py
python3 -B checksplit.py
python3 -B checkodd58.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6d16ce2cd7fcc0f703e781f54b3f2249e7783210/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
