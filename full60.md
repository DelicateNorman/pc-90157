---
title: "Yang pairing at every even cut of 34 fermions in 60 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior products on $\mathbb C^{60}$ with increasing determinants orthonormal. For a unit $2n$-form $Z$ write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$, linear in $Z$. Put $R_h(Z)=Z[h]Z[h]^*$, with trace $\binom{2n}h$.

**Theorem.** For $1\le k<17$,
$$
 \max_{\|Z\|=1,\ \deg Z=34}\lambda_{\max}(R_{2k}(Z))
 =\binom{17}k\binom{13+k}k\bigg/\binom{30}k .
$$
The maximum is over all complex competitors. Each row below gives an exact value, also for its complementary formulations. A split $a/b$ means $2n=a+b$ and $h=a$ or $b$.
$$
\begin{array}{c|c|l|r}
 r&j&\text{splits}&\text{maximum}\\\hline
5&(5,12,13)&10/24,\ 10/26,\ 24/26&32368/87\\
6&(6,11,13)&12/22,\ 12/26,\ 22/26&1229984/2175\\
7&(7,10,13)&14/20,\ 14/26,\ 20/26&966416/1305\\
8&(8,9,13)&16/18,\ 16/26,\ 18/26&1691228/2001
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


Sort the half-degrees. Positions in all formulas and data are numbered from zero. If the largest is at least 14, the two smallest sum to at most 16 and [L] applies. The triple $(4,13,13)$ follows from [B]. These results, together with the four displayed triples, cover all the cuts in the statement. We prove the table in order of $r$ and write $F=F_j$, $f=f(j)$ in each row.

Assume a maximizing triple is not simultaneously paired up to phases. Normalize to positive volume. Norming and the one-body relation [A] give $A_sA_t=\sqrt F\,*A_i$ and $\sum_i R_1(A_i)=I$ for distinct $i,s,t$. For a move $j'=j+q(e_c-e_a)$ use
$$
 R_{2q}(A_a)\preceq [f(j')/f]R_{2q}(*A_c) \tag{1}
$$
exactly for destinations with largest entry at least 14, or largest entry 13 and smallest entry at most $r$. Indeed for a test $g$ of degree $2q$, with $t$ the remaining position,
$F\|\iota_g A_a\|^2=\|gA_cA_t\|^2\le F_{j'}\|gA_c\|^2$.
Here $\iota_g$ is adjoint multiplication. For an earlier destination $F_{j'}=f(j')$, while for a permutation $F_{j'}=F$. The numbers of moves at $q=1,2,3$ are $(4,4,4),(3,4,4),(3,3,5),(4,4,4)$.

# Conditional spectrum of the mean reduction

Write $U=\sum_i R_2(A_i)/3$ with decreasing eigenvalues $y_i$. In particular, different inputs need not have the same leading eigenmode. The last row uses a sequence of bounds on the one-body purity of the input in position 2 to restrict the leading mode of the mean. Each bound is used only after a separate certificate has excluded its violation.

Read **full60.json.gz** in increasing order of $r$. Each record group is $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ as in [Y]. Divide the four integers in $v$ by $10^9$ to obtain $\sigma$ and the three individual paired amplitude caps $\eta_i$ from [S]. The simultaneous overlap tree $\mathcal T$ [I] gives the cap $P$ on their actual squared sum in any one frame. The counts below give null leaves and remaining quadratic tests. The six caps in $W_*$ for $R_2(*A_i)$ then $R_2(A_i)$ pass cases II, II, II, III, III, III of [S]. All decimals are exact.
$$
\begin{array}{c|c|c|c|rr|rr}
 r&\sigma &\eta &P&\text{null}&\text{tests}&b&x\\\hline
5&.714658874&(.772,.574,.561)&.575&19&160&.431&1.27\\
6&.669226982&(.718,.564,.530)&.480&34&373&.483&1.19\\
7&.631390363&(.668,.569,.508)&.435&44&488&.540&1.16\\
8&.607935698&(.623,.589,.496)&.400&105&1029&.565&1.14
\end{array}
$$
For $r=8$ let $\delta=\operatorname{Tr}(R_1(A_2)-13I/30)^2$. Replace $(b,x)$ by the following values if $\delta\le\gamma$.
$$
\begin{array}{r|rr}
 \gamma&b&x\\\hline
 .500&.578&1.15\\
 .240&.582&1.16\\
 .140&.584&1.16
\end{array}
$$
We claim
$$
 y_1<H=\sum_i j_i(31-j_i)/90-b,\qquad
 \sum_i(y_i-x)_+\le H-x . \tag{2}
$$
Here are the details of how to apply that comparison. Use $\tau=1-2/(31-j_0)$ since the restoration count is at most $31-j_0$. For a mode at $y\ge x$, its one-body matrix is at most $G(y)I$ [A,E] with
$$
 G(y)=\frac{1/3+\tau y}{1/2-y+(3/2+3\tau)y^2}.
$$
Both $G,yG$ decrease there. If $y_1\ge H$, the decreasing canonical pair coefficients of the top unit mode multiplied by $\sqrt{y_1}$ are bounded individually by $\sqrt{HG(H)}$. Their first $n'=30-d$ terms sum to at most the square root of $\langle\omega_{n'},U\omega_{n'}\rangle$ for the corresponding partial pairing sum.

## A bound from the last input

For $r=8$ under a purity condition, we additionally use [O, A direction bound with occupations]. Let the top mode have eigenvalue $y\ge H$ and nonnegative decreasing pair coefficients $a_j$ in canonical coordinates. With $\tau=21/23$, put
$$
 q(p)=\frac{p(1-p)}{\tau+(1-\tau)p},\quad
 f_y(Q)=\frac{y(1+3\tau y)Q}{[1+\tau(6y-1)]Q+(3y-1)^2}.
$$
For one canonical pair let $p_i$ be its average orbital occupation in $A_i$, so $\sum_i p_i=1$. Then $ya_j^2\le f_y(\sum_i q(p_i))$. Indeed write the mode as $g=a_j P_0+w$, $P_0$ that coordinate pair. For $c_i=\operatorname{Re}\langle\iota_{P_0}A_i,\iota_g A_i\rangle$ we have $\sum_i c_i=3ya_j$. The split into the occupied, singly occupied and empty parts gives [O, (3)]
$$
 \frac{(c_i-a_jp_i)_+^2}{1-p_i}+\tau\frac{c_i^2}{p_i}
 \le (1-a_j^2)p_i+\tau\|\iota_g A_i\|^2 .
$$
The count after the two removals is at most $31-j_i\le23$. At occupancy zero or one the corresponding numerator vanishes, with $0/0$ taken as zero. Expand about $a_jp_i$, sum and use Cauchy on the positive parts with weights $q(p_i)$. This proves the bound, including $Q=0$ by the vanishing of those parts.

On $0\le Q\le3/(4\tau)<1$ this function decreases in $y\ge H>2$ by [O] and is increasing and concave in $Q$. Since $q$ is concave, the function
$$
 \psi(z)=\sqrt{f_H(q(z)+2q((1-z)/2))}
$$
is concave, maximized at $1/3$, and bounds $\sqrt y\,a_j$ at $z=p_2$. Average over the first $n'$ pairs. Their mean occupation in the last input is at least
$13/30-\sqrt{\gamma(30-n')/(60n')}$ by Hilbert--Schmidt Cauchy on the centered orbital projection. Thus for every $1\le n'\le30$ the sum of the first $n'$ scaled coefficients is bounded by
$$
 n'\psi\left(\max\left\{\tfrac13,\tfrac{13}{30}
       -\sqrt{\tfrac{\gamma(30-n')}{60n'}}\right\}\right).
$$
Rounding the inner root upwards moves the argument towards the maximum. Both calculations also round the outer root up.

## Prefix and excess tests

Use the seven entries of $\mathcal B$ for $d=0,\ldots,6$. Follow [Y, Prefix comparisons] with the present $j,f,P,\eta$ and all moves (1) for $q=1,2$. In particular with $w$ outside particles, use primitive degree $l$ of the same parity between zero and $\min(2j_i-w,2n'-2j_i+w)$. For $z=j_i-(w+l)/2$, $t=n'-l-z$, the gain is $z(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom zq\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{z+q}q}{\binom{n'}q}.
$$
Use the four mass and outside prices, six paired charges and $8,7,6,8$ move prices respectively in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

For the indicated columns below, replace the basic check by the norming trees of [Y,D]. Keep the same basic rows, three prices per tested component and the 40 extra derivative prices at $d=2,3$ only. Use $P/3,2P/5,9P/20,P/2$ for the tangents and $(n'+1-j_t)/(n'+1-j_s)$ for the derivative ratio. Use the $10^4$ split grid, $10^{14}$ coupling grid and $10^{11}$ price divisor. No equal-input rows are needed here. The bounds are on squared prefix sums.

$$
\begin{array}{c|rrrr|rr|r}
 r& d=1&2&3&4&\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
5&-&-&-&-&0&0&1277\\
6&-&-&-&-&0&0&1277\\
7&176.30&172.46&164.60&154.17&47&6651&605\\
8&177.15&173.32&165.33&155.10&44&6732&605
\end{array}
$$
A dash retains the basic check. The least concave nondecreasing majorant of the bounds on the partial sums has squared increments summing to less than $H-.002$ in each row. Summation by parts against the decreasing coefficients and Cauchy give $y_1<H$ as in [D].

For $s\ge2$ eigenvalues exceeding $x$ with sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/30+3J^2/60\le T+s/9+s(T+J)/30+(C_s-s^2/30)/4,
$$
with $C_2=3G((H+x)/2)+G(x)$ and $C_s=s^2G(x)$ otherwise. For $s=2$ the difference of left and right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The second check instead uses the sharper [C] comparison for each possible count. This proves (2).


# Lifting with successive thresholds

Use [M, A linear refinement of the lifting estimate] in 60 orbitals. We spell out the parameter changes, including the small-eigenvalue cutoff and the cost of the one-body variance.

In position $i$ write $X=A_i$ of degree $p$, and let $Y,Z$ be the other two inputs. Put $B=R_2(X)$, $\rho=R_1(X)$, $\Delta=\operatorname{Tr}(\rho-pI/60)^2$, and define
$$
 V=\operatorname{Tr}(B-hI)^2,\qquad R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
Each use of a lift in the table assumes $V\le V_*$ and $R\le R_*$. The caps $W_*$ give $B\preceq KI$ in every application.

The following table gives the constants in **data60.py**. Index 0 applies at $r=7$ in position 1. At $r=8$ the groups 1--3, 4--6 and 7--9 each apply in positions 0, 1 and 2 respectively.
$$
\begin{array}{c|rrrrr|rrrr|rr}
 &p&h&K&V_*&R_*& L&M&S&m_0&u&v\\\hline
0&20&.12&6.79&47&47&6.37&1050&407&322&0&0\\
1&16&0.08&5.98&42&70&4.114&292&423&207&2.12&2.91\\
2&18&0.1&6.42&49&85&5.134&338&556&271&0.96&3.28\\
3&26&0.19&7.48&66&115&4.271&70&1048&663&1.92&6.03\\
4&16&0.08&5.98&41&61&4.114&292&375&205&1.92&2.7\\
5&18&0.1&6.42&47&72&5.134&338&474&266&0.6&3.01\\
6&26&0.19&7.48&64&105&4.271&70&922&657&1.61&5.61\\
7&16&0.08&5.98&40&56&4.114&292&345&203&1.73&2.58\\
8&18&0.1&6.42&46&67&5.134&338&442&264&0.42&2.9\\
9&26&0.19&7.48&62&96&4.271&70&815&652&1.31&5.22
\end{array}
$$
The next table lists $10^5a,10^5b,10^5c$, the cutoff $s_0$, charge $\lambda$ and lifting parameters.
$$
\begin{array}{c|rrr|rr|rrrrr}
 &10^5a&10^5b&10^5c&s_0&\lambda&x_0&y_0&e_0&d&q\\\hline
0&6810&800&655&1.05&0.06&.251&.104&106&.254&.024\\
1&6160&729&1210&0.95&0.14&.23665&.159&118&.378&.043\\
2&5730&757&1057&0.95&0.14&.24187&.132&129&.289&.020\\
3&3963&445&2128&0.55&0.07&.21805&.0922&300&.194&.013\\
4&6193&749&1208&0.95&0.14&.23665&.159&118&.378&.043\\
5&5784&793&1055&0.95&0.14&.24187&.132&129&.289&.020\\
6&3968&460&2125&0.55&0.07&.21805&.0922&300&.194&.013\\
7&6227&770&1207&0.95&0.14&.23665&.159&118&.378&.043\\
8&5813&812&1053&0.95&0.14&.24187&.132&129&.289&.020\\
9&3973&475&2122&0.55&0.07&.21805&.0922&300&.194&.013
\end{array}
$$

## The contracted square

Write $\mathcal C T=\sum_a\iota_{e_a}T L_{e_a}$ for contraction with $L_g$ left multiplication, and $\mathcal D$ for its Hilbert--Schmidt adjoint. For $C_B=\mathcal C((B-hI)^2)$ we claim
$$
 \operatorname{Tr} C_B^2\le M\Delta+S+u(V-V_*)+v(R-R_*) . \tag{3}
$$
Use the tabulated $s_0$, $g(z)=1/\max(1,4(z-.88))$, and let $l(z)$ be zero up to $s_0$ and $z(z-s_0)/(z-h)^2$ thereafter. Here $2h<s_0$ makes $l$ nondecreasing with $0\le l\le1$. As in [Y, Contracted square], the one-body matrices $\rho_j$ of the unit eigenmodes at $z_j$ satisfy $\rho_j\preceq g(z_j)I$. To check the only parameter-dependent step set $\tau=1-2/(31-p/2)$. On $1.13\le z\le K$, $0\le t\le1$ check the positive denominator and
$$
 4(z-.88)(t+\tau z)t(1-t)\le z^2(\tau+(1-\tau)t)-(2z-1)t^2.
$$
This is the occupation comparison in [Y] with $t$ the mean occupation of a canonical pair. The Pauli bound covers the remaining range.

Put $w_j=(z_j-h)^2$. Then $C_B=\sum_j w_j\rho_j$. The part $C_0$ using $(1-l(z_j))w_j$ in place of $w_j$ is bounded by $59h^2 I+D\rho$, $D=(s_0-2h)(p-1)$, by summing the affine weights $h^2+(s_0-2h)z_j$. Pair with $C_0$ and center $\rho$. The inequalities $59h^2+Dp/60\le (1-\lambda)L$ and $D^2\le 4\lambda(1-\lambda)M$ give $\operatorname{Tr} C_0^2\le L\operatorname{Tr} C_0+M\Delta$ by charging $\lambda\operatorname{Tr} C_0^2$ to the centered term.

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
The first upper bound is the minimum derivative in $V$ on the rectangle. The second is a lower bound for the secant slope in $R$ at $V=V_*$ when the right endpoint is $R_*$. Thus first increasing $V$ and then $R$ costs at least $u(V_*-V)+v(R_*-R)$. Since $D(V_*,R_*)\le S$, this proves (3). The replay checks the affine bound directly by its nine Bernstein coefficients.

## Odd degrees and lifting

For a unit $d'$-form $T$ with $d'=p+1$ we need an upper bound on $\operatorname{Tr}R_3(T)^2$. As in [Y, An odd-degree purity estimate], the self traces are simultaneous averages over odd $j=1,3,\ldots,d'$ of
$$
 Q_r(j)=\sum_l(-1)^l\binom{d'-j}l^2\binom j{r-l}.
$$
The top trace equals one, forcing the odd parity since $Q_{d'}(j)=(-1)^{d'-j}$. Since $\operatorname{Tr}R_1(T)^2\ge (d')^2/60$, adding a positive multiple of $Q_1-(d')^2/60$ to $Q_3$ gives the following upper bounds after maximizing over odd $j$.
$$
\begin{array}{c|rrrr}
 d'&17&19&21&27\\\hline
 \text{multiple}&85/6&97/6&85/6&38\\
 \text{bound}&61387/72&424403/360&12187/8&34893/10
\end{array}
$$
The checks use triangular inversion and the explicit sum independently. Each bound times $V_*+2h\binom p2-1770h^2$ is less than $m_0^2$. By complementary split transposition and Cauchy this proves $\operatorname{Tr}(R_{p-2}(X)R_{p-2}(T))\le m_0$.

Let $A_X,A_Y,A_Z$ now denote projections of the three third reductions onto $\ker\mathcal C$. Put $\theta=\operatorname{Tr} A_X^2$, $m_3=\operatorname{Tr} A_X(A_Y+A_Z)$, $s_1=\operatorname{Tr}(A_X^2\mathcal D B)$. Define
$$
 J=x_0I+y_0B,\qquad
 E g=\frac{*((\iota_g Y)Z+(\iota_g Z)Y)}{2\sqrt F}-(Jg)X
$$
for two-forms $g$. Put $\alpha=1-(p-2)/56$, $\nu=1-(p-1)(p-2)/3192$, $\ell=56-p$. By [Y, (7)] and its double contraction bound,
$$
\begin{aligned}
 m_3+(3x_0-1/2)\theta+y_0s_1
 &\le \sqrt{\ell s_1+(\ell+6m_0/(\ell+1))\theta}\,\|E\|_{\rm HS}\\
 &\quad+3y_0\alpha\sqrt{\theta\operatorname{Tr} C_B^2}
       +3y_0\nu\sqrt{\theta\Delta V}.
\end{aligned}
$$
The derivation uses even degrees with sum 60, norming, and the preceding mixed bound. In particular the contraction factors on strings starting at $j=0,1,2,3$ satisfy
$$
 (3-j)(58-p-j)\le\ell+\frac2{\ell+1}\binom{3-j}2\binom{59-p-j}2
$$
in every row. To see the dependence on dimension, the split identity gives
$$
 W_3^*W_3=I-\Gamma_3(\rho)+\mathcal D B-R_3(X)
 =\mu I-\nu\Gamma_3(\rho)+\alpha\mathcal D B-A_X
$$
for multiplication $W_3$ by $X$, where $\Gamma_j$ denotes summed one-body action. The scalar $\mu$ drops out on pairing with $A_X$. Indeed $\mathcal C\mathcal D B=56B+(p-1)\Gamma_2(\rho)$ and $\mathcal C\Gamma_3(\rho)=57\Gamma_2(\rho)+pI$, giving precisely $\alpha,\nu$ above. The split of a three-form into two plus one still has squared norm three, so the two products of lifts have the same constants as in [Y].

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
Here use the linear majorant $e$ for $\|E\|_{\rm HS}^2$ from [Y, Extra rows]. With $G_0$ the unscaled two-removal Gram numerator at $X$ [S, (5)], $l'=\binom{\deg Y}2+\binom{\deg Z}2$ and $d'=\binom{60-p}2$, it is
$$
 e=\frac{\mathbf1^tG_0\mathbf1-(F-f)(l')^2/d'}{4f}
 -\operatorname{Tr}[J(R_2(Y)+R_2(Z))]+\operatorname{Tr}[J^2R_2(*X)].
$$
Projection off multiplication by $X$ gives $\mathbf1^tG_0\mathbf1\ge F(l')^2/d'$, proving the claimed direction since $F\ge f$.

# Cases and exact certificates

Use [Y, Exact linear comparisons] with the following order.

* Take the five equations for the one-body traces and equal squared products, $F-f$ and one. Include mixed weights and rectangular projections in alternating order for $01,02,12$ from order zero through the smaller degree.
* Use every permitted two- and three-pair move in increasing donor, destination, order and test position order. Use $f(r,r,30-2r)-\|A_0^2\|^2$ by [L] since $2r\le16$. Then use the even self weights at all positions and the last self projections above degree $b_1$ through 26.
* Take the square projection Grams on the first two positions at order one, on all three from two through $b_0$, and on the last two thereafter through $b_1$. Take the compressed order-two and full order-four and order-six tests in each position, since $j_i+3\le16$ for the higher multiplication bounds [L]. Use the centered joint Grams with the five trace sandwiches per position and the permitted one-pair sandwiches in increasing donor order.
* Insert the case rows below. Finish with the uncentered mean sandwich and the cubic comparison $\operatorname{Tr}[(U-p_*I)^2(xI-U)]+(H-p_*)^2(H-x)$ of [A] from (2), where $p_*=\sum_i\binom{j_i}2/(3\binom{30}2)$.

At $r=8$, $\delta=\Delta$ in position 2. A threshold record inserts $V-V_*$ or $R-R_*$ at a specified position, in that order in separate records. A density test inserts $\delta-\gamma$. A lift inserts (4), using only bounds already established. In the following list, a test excludes the case in which its test row is nonnegative, including equality. Failure of every test in a group thus gives the upper bounds used in the next step.

* At $r=5,6$ no rows are inserted.
* At $r=7$ use the two threshold records for index 0 in position 1, then one record with that lift.
* At $r=8$ use the following sequence of 22 records. A group of three indices always uses positions 0, 1 and 2 respectively. Insert lifts before the test in every applicable record. The column $\gamma$ refers to the density bound already available when using (2).
$$
\begin{array}{c|c|cc|c|l}
 \text{records}&\gamma& b&x&\text{lifts}&\text{tests}\\\hline
1&-&.565&1.14&-&\delta-.500\\
2\text{--}7&.500&.578&1.15&-&\text{thresholds 1,2,3}\\
8\text{--}14&.500&.578&1.15&1,2,3&\text{thresholds 4,5,6 then }\delta-.240\\
15\text{--}21&.240&.582&1.16&4,5,6&\text{thresholds 7,8,9 then }\delta-.140\\
22&.140&.584&1.16&7,8,9&-
\end{array}
$$
Thus each group excludes violations of the next group's hypotheses using the preceding spectral and lifting bounds. In particular, the first record has no purity hypothesis. The last requires no further split.

For each record $[D',J',Y']$ in $\mathcal R$, multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'$. The first five prices are unrestricted. The remaining prices are lower triangles with off-diagonal products counted twice. Both calculations give the following counts per record.
$$
\begin{array}{r|r|rrrr}
 r&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
5&1&834&213&382&110\\
6&1&819&216&380&112\\
7&3&826&221&385&114\\
8&7&853&226&395&116\\
8&14&856&229&398&116\\
8&1&855&228&397&116
\end{array}
$$
Every coefficient including the constant vanishes. All terms are nonnegative after the equations, and the price on one is strictly positive, a contradiction. This excludes a nonpaired maximum in each successive row and completes the proof.

## Reproduction

Leave **full60.json.gz** compressed, **data60.py** and earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands check the records in raw traces and transfer coordinates, including the scalar checks. The third and fourth run those scalar checks separately. The other commands check scope, dependencies, error detection and exterior examples. The last command reuses the mixed-map tests from [Y] and needs NumPy. The replay can use gmpy2 for speed.

~~~sh
python3 -B verifyfull60.py
python3 -B replayfull60.py
python3 -B verifyrates60.py
python3 -B replayrates60.py
python3 -B checkscope60.py
python3 -B checkfull60.py
python3 -B checkodd58.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d45ea638c6ac32b70563a19d637e1e83ef1f19fc/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
