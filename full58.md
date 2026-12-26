---
title: "Yang pairing at every even cut of 34 fermions in 58 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

Use ordinary exterior multiplication on $\mathbb C^{58}$ with increasing determinants orthonormal. For a unit $N$-form $\Psi$ let $\Psi[h]_{I,J}=\langle e_I e_J,\Psi\rangle$ for $|I|=h$, $|J|=N-h$, linear in $\Psi$. Write $R_h(\Psi)=\Psi[h]\Psi[h]^*$, of trace $\binom Nh$, and $M(N,h)=\max_\Psi\lambda_{\max}(R_h(\Psi))$ [Q].

**Theorem.** For every $1\le k<17$,
$$
 M(34,2k)=\binom{17}k\binom{12+k}k\bigg/\binom{29}k .
$$
The new cases have the following values. A pair of numbers in the middle column is the split $h/(N-h)$, in either orientation.
$$
\begin{array}{c|l|r}
 r &\text{splits}& \text{maximum}\\\hline
 5&10/24,\ 24/24&420784/1305\\
 6&12/22,\ 12/24,\ 22/24&210392/435\\
 7&14/20,\ 14/24,\ 20/24&6281704/10005\\
 8&16/18,\ 16/24,\ 18/24&1427660/2001
\end{array}
$$
In the table equality holds exactly for normalized pairing powers up to phase and orbital unitaries. There is no pairing restriction on competing complex forms. This is a fixed-dimensional result. See [F] for leading asymptotics.

Use the volume formulation [A]. For positive half-degrees $j$ of sum 29 let $F_j$ be the maximum squared modulus of the volume coefficient $[A_0 A_1 A_2]$ for unit inputs of degrees $2j_i$. Norming a split on both sides and taking signed conjugate complementation $*$ in the remaining position identifies $M(34,2k)$ with $F_{(k,17-k,12)}$. Permuting the three entries gives the other splits. Each maximizing state extends to a maximizing triple. Complementation, defined by $\langle *U,V\rangle=[UV]$, preserves paired powers up to phase and complementary degree. Write
$$
 \omega=\sum_{a=1}^{29}e_{2a-1}e_{2a},\qquad
 P_l=\frac{\omega^l}{l!\sqrt{\tbinom{29}l}},\qquad
 f(j)=\frac{\prod_i(29-j_i)!}{29!\prod_i j_i!}.
$$
The three $P_{j_i}$ give $f(j)$ by counting. If the largest entry is at least 13, the two smallest sum to at most 16 and [L] applies. The only triples with largest entry 12 are the four rows in the table.

## Order of proof and permitted transfers

Prove the rows in increasing order of $r$ with $j=(r,17-r,12)$, $F=F_j$, $f=f(j)$. Suppose a maximizing triple is not simultaneously paired up to phases in a common frame. At $r=5$ keep the first position fixed and polarize the symmetric product in the last two to obtain $A_1=A_2$ as in [B,T]. Indeed $4UV=(U+V)^2-(U-V)^2$ and the parallelogram identity suffice. The diagonal maximum is still nonpaired. With one slot paired, division by $\sqrt f$ gives a pairing of the other half-degrees $a,b$ with factors
$\sqrt{\binom al\binom bl/(\binom{29-a}l\binom{29-b}l)}$ at primitive level $l$ [I]. Only the paired lines have factor one, so a paired first slot would already force the original triple paired.

Normalize to positive volume. Norming under independent variations and the one-body identity [A] give, for distinct $i,s,t$,
$$
 A_s A_t=\sqrt F\,*A_i,\qquad \sum_i R_1(A_i)=I .
$$
For $q=1,2,3$ and $j'=j+q(e_c-e_a)$ use
$$
 R_{2q}(A_a)\preceq [f(j')/f]R_{2q}(*A_c) \tag{1}
$$
exactly when $\max j'\ge13$ or $\max j'=12$ and $\min j'\le r$. Indeed if $j'$ is a permutation the ratio is one. Every other such destination follows from [L] or an earlier row. For a test $g$ and remaining slot $t$, norming gives $F\|\iota_g A_a\|^2=\|g A_c A_t\|^2\le F_{j'}\|g A_c\|^2$ with $\iota_g$ adjoint multiplication. This proves (1) since $F\ge f$. No comparison with largest half-degree less than 12 is needed.

# Mean two-body spectrum

Read **full58.json.gz** in order of $r$. Each entry is $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$. Use the caps [S, (4)] and simultaneous overlap tree [I] as in [D]. The four integers in $v$ divided by $10^9$ are $\sigma,\eta_0,\eta_1,\eta_2$. Every decimal is exact. The checks give the following bounds on individual paired amplitudes $\eta_i$ and on their simultaneous squared sum $P$ in every common frame.
$$
\begin{array}{c|c|c|c|rr|rr}
r&\sigma&\eta&P&\text{null}&\text{tests}&b&x\\\hline
5&.705882354&(.763,.562,.562)&.625&13&83&.420&1.25\\
6&.657911563&(.707,.551,.532)&.560&13&90&.453&1.17\\
7&.616533573&(.655,.555,.511)&.420&48&447&.519&1.10\\
8&.589348719&(.609,.575,.498)&.390&56&558&.592&1.14
\end{array}
$$
Here null counts leaves below the threshold in $\mathcal T$ and the tests column counts the remaining quadratic tests. The six caps of $W_*$ on $R_2(*A_i)$ then $R_2(A_i)$ pass cases II, II, II, III, III, III.

Let $U=\sum_i R_2(A_i)/3$ with decreasing eigenvalues $y_i$. We claim
$$
 y_1<H=\frac{\sum_i j_i(30-j_i)}{87}-b,\qquad
 \sum_i(y_i-x)_+\le H-x. \tag{2}
$$
Use [E,A] with $\tau=1-2/(30-r)$, the restoration count being at most $30-r$. For any unit mode at $y\ge x$ its one-body matrix is at most $G(y)I$ where
$$
 G(y)=\frac{1/3+\tau y}{1/2-y+(3/2+3\tau)y^2}.
$$
Both $G,yG$ decrease above $x$ by expansion there. If $y_1\ge H$, its unit mode has decreasing nonnegative canonical pair coefficients times $\sqrt{y_1}$ each bounded by $\sqrt{HG(H)}$. The square of the first $n$ terms' sum is also bounded by $\langle\omega_n,U\omega_n\rangle$ for the sum of those $n$ coordinate pairs.

## Prefix comparisons

Use seven entries $d=0,\ldots,6$ of $\mathcal B$, with $n=29-d$. The basic rows are [T, Mean eigenvalues] with all permitted moves of orders one and two in increasing order of $q$, donor, destination. For clarity take outside count $w$ and active primitive degree $l$ of the same parity,
$$
 0\le w\le2d,\quad 0\le l\le\min(2j_i-w,2n-2j_i+w),\quad
 z=j_i-(w+l)/2,\quad t=n-l-z .
$$
The second limit on $l$ excludes strings whose raising index would exceed their length. Check these inequalities on squared component norms.

* Use the three slot mass equations and the total outside count $2d$. The prices are three free constants $a_i$ and a free slope $u$. The next six prices are nonnegative pairs $(Z_s,W_s')$ as in [T].
* Bound the gain $z(t+1)$ by $a_i+wu$ plus the paired charges and moves. At $l=0$ put $\beta=\binom nz/\binom{29}{j_i}$. Add $\beta\sum_s Z_s$ at $w=0,2d$, or $\beta Z_i$ at $w=2$ outside the endpoints. Also add $\beta W_i'$ once at $w\in\{0,2,2d\}$.
* For each move add its nonnegative price times
$$
 \left(\mathbf1_{i=a}\binom zq\binom{t+q}q-
 \mathbf1_{i=c}\frac{f(j')}{f}\binom tq\binom{z+q}q\right)\bigg/\binom nq .
$$
These are the two string factors in (1). The paired charges are valid by the outside phase average of [E].

Except for the four entries below, divide prices by $10^9$. Summing the comparisons gives a bound of $(\sum a_i+2du+P\sum Z_s+\sum\eta_s^2W_s')/3$ on the squared prefix sum.

At $r=8$ and $1\le d\le4$ use the norming tests [D, (3)] and interval trees as in [M, The mean bound]. Use the same 18 basic prices at each leaf, with no equal-input or covariance rows. Append three interval prices per tested norm in slot and outside count order. Use the common derivative estimate at $d=2,3$, appending the 40 prices from [M] with tangent points $P/3,2P/5,9P/20,P/2$. The normalization change in [D, (3)] is to use $f=1427660/2001$ and $n=29-d$. For the derivative use $\beta_{iw}=\binom{n}{j_i-w/2}/\binom{29}{j_i}$, testing at $w=2d-2$ and replacing the ratio in [D, (6)] by $(n+1-j_t)/(n+1-j_s)$ as in [M].

Keep the splitting and coupling grids $10^4,10^{14}$ and the leaf price divisor $10^{11}$ of [D]. The positive vector and independent elimination tests check strict bounds on the unnormalized prefix forms as follows.
$$
\begin{array}{r|r|rrrr}
d&\text{bound}&\text{components}&\text{couplings}&\text{leaves}&\text{pivots}\\\hline
1&166.36&90&209&10&900\\
2&162.58&142&523&21&2982\\
3&154.37&188&949&25&4700\\
4&144.90&228&1464&1&228
\end{array}
$$

The other entries have $1230,1231,1231,583$ component checks respectively in the four cases. Both concave majorant calculations of [D] give sums of squared increments below $H-.0015$, contradicting $y_1\ge H$ by summation by parts and Cauchy.

## Spectral excess

If $s\ge2$ modes above $x$ have sum $T\ge H+(s-1)x$, put $J=T+s/3$. As in [C], the orbital inequality of [A] requires
$$
 3T^2/29+3J^2/58\le T+s/9+s(T+J)/29+(C_s-s^2/29)/4.
$$
Use $C_2=3G((H+x)/2)+G(x)$ and $C_s=s^2 G(x)$ otherwise. The left minus right has positive value and derivative at $s=2,T=H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay checks every count using the sharper [C] estimate. This proves (2), hence the cubic comparison of [A] at $p_*=\sum_i\binom{j_i}2/(3\binom{29}2)$.

# Two additional estimates at $(8,9,12)$

We extend the lifting argument of [M] to three distinct degrees. Use it twice, first at $i=0$ then at $i=1$. Write $X=A_i$ of degree $p=16,18$ respectively. Let $Y,Z$ denote the other inputs in slot order, of degrees $q,t$. Put
$$
 B=R_2(X),\quad \rho=R_1(X),\quad
 \Delta=\operatorname{Tr}[(\rho-pI/58)^2],
$$
$$
 B'=B-hI,\quad V=\operatorname{Tr}[(B')^2],\quad
 R=\operatorname{Tr}[(B')^2(KI-B)] .
$$
Use the following data. In particular $B\preceq KI$ follows from $W_*$.
$$
\begin{array}{r|rrrr|rrrr}
 p&h&K&V_*&R_*&L&M&S&m_0\\\hline
16&.08&6&39.6&62&4.31&800&355&203\\
18&.10&6.4&44.5&71&5.38&930&440&264
\end{array}
$$
For now suppose $V\le V_*$ and $R\le R_*$ for both positions. The other cases receive separate certificates. Use the common-index contraction $\mathcal C T=\sum_a\iota_{e_a}T L_{e_a}$ and its Hilbert--Schmidt adjoint $\mathcal D$ with $L_g$ left multiplication. Write $\Gamma_j$ for the action summed over the $j$ orbitals.

## Contracted square

We show
$$
 \operatorname{Tr} C_B^2\le S+M\Delta,\qquad C_B=\mathcal C((B')^2). \tag{3}
$$
Let $\rho_j$ be the one-body matrices of orthonormal eigenmodes of $B$ with eigenvalues $u_j$. Each has trace two. We first prove
$$
 \rho_j\preceq g(u_j)I,\qquad
 g(v)=1/\max(1,4(v-.88)).
$$
The Pauli bound suffices up to 1.13. Above that point apply [O] or [M, A bound on a contracted square] with $\tau=1-2/(30-p/2)$, the restoration count being at most $30-p/2$. At mean occupation $z$ of a canonical pair in $X$, the squared pair coefficient at $v$ is bounded by
$$
 \frac{(z+\tau v)z(1-z)}
 {v^2(\tau+(1-\tau)z)-(2v-1)z^2}.
$$
Indeed if the eigenmode is $aP+w$ at a coordinate pair $P$ and $T=\iota_P X$, its equation gives $(v-z)^2a^2/(1-z)\le\|wT\|^2\le z(1-a^2)+\tau(v-v^2a^2/z)$ by the commutator as in [M]. At $z=0$ or 1 the occupied or empty term vanishes, forcing $a=0$ since $v>1$. Here $z$ need not be at most one half. On $[1.13,K]\times[0,1]$ check that the denominator is positive and dominates $4(v-.88)$ times the numerator. The direct check bisects both variables, using the lower endpoints for the positive denominator term and the upper endpoints in the subtracted term and numerator, except that $z(1-z)$ uses its maximum on the interval. The independent check uses Bernstein coefficients of the cleared polynomials.

Put $s=1.05$ and let $l(u)$ vanish for $u\le s$, otherwise $l(u)=u(u-s)/(u-h)^2$. Set $w_j=(u_j-h)^2$. Then
$$
 C_0=\sum_j (1-l(u_j))w_j\rho_j
 \preceq 57h^2 I+D\rho,\qquad D=(s-2h)(p-1).
$$
Indeed $\sum_j\rho_j=57I$, $\sum_j u_j\rho_j=(p-1)\rho$ and each remaining weight is bounded by $h^2+(s-2h)u_j$. Pair with $C_0$, center $\rho$ and bound the cross term by $.06\operatorname{Tr} C_0^2+D^2\Delta/.24$. Since $57h^2+Dp/58\le .94L$ and $D^2\le .24(.94)M$, this yields $\operatorname{Tr} C_0^2\le L\operatorname{Tr} C_0+M\Delta$.

Use the next inequality for $0\le u\le v\le K$:
$$
\begin{aligned}
 &g(v)[1-(1-l(u))(1-l(v))]+\frac L{2V_*}(2-l(u)-l(v))\\
 &\hspace{20mm}\le a+b(2K-u-v)+c(K-u)(K-v),\\
 &(a,b,c)=
 \begin{cases}
 (.0647,.0082,.0083)&p=16,\\
 (.0615,.009,.0072)&p=18 .
 \end{cases}
\end{aligned} \tag{4}
$$
Raise arguments below $s$ to $s$, which only decreases the right side and leaves the left side unchanged. Use the rectangle check of [M, (3)] as $l$ increases and $g$ decreases. The direct calculation visits 413 and 321 boxes respectively. The replay splits $v$ at 1.13, parametrizes $u=s+y(v-s)$ on $0\le y\le1$ with $v$ affine on each interval, clears positive denominators and verifies positive Bernstein coefficients by subdivision.

Expand $\operatorname{Tr}(C_B^2-C_0^2)$ and bound $\operatorname{Tr}(\rho_i\rho_j)$ by twice $g$ at the larger eigenvalue. Summing (4) with weights $2w_iw_j$ absorbs $(V/V_*)L\operatorname{Tr} C_0$. Using $\operatorname{Tr} C_0\le2V$ gives
$$
 \operatorname{Tr} C_B^2-M\Delta\le
 2[aV^2+2bVR+cR^2+LV(1-V/V_*)]\le S .
$$
The bracket increases through the allowed endpoints since $2aV_*\ge L$. This proves (3).

## An odd-degree purity estimate

For a unit $d$-form $T$, $d=p+1$, we need a bound on $\operatorname{Tr}R_3(T)^2$. Use the transfer decomposition [J,K] of $T\otimes T$ at equal degrees. Write $Q_r=\operatorname{Tr}R_r(T)^2$. Then $Q_r$ is the average with common probability weights of $Q_r(j)$ specified by
$$
 \sum_{i=0}^r(-1)^i\binom{d-i}{r-i}Q_i(j)
 =\binom{d-j}{r}\binom{d-j+r}{r},\qquad 0\le j\le d .
$$
Indeed the two sides before and after averaging compute the squared norm after the divided transfer of $r$ indices, by the split identity and by the raising factors on the strings. Binomial inversion gives
$$
 Q_r(j)=\sum_l(-1)^l\binom{d-j}l^2\binom j{r-l}.
$$
In particular $Q_d(j)=(-1)^{d-j}$, so $Q_d=1$ forces **odd** $j$ here. Define
$$
 T_r(j)=Q_r(j)-\sum_{i<r}
 \binom{d-i}{r-i}^2 T_i(j)/\binom{58-2i}{r-i}.
$$
The averages of these last quantities are nonnegative, being squared norms of projections onto $\ker\mathcal C$ [J]. The following are finite inequalities on odd $j$. Entries in the middle column multiply $T_1,T_4,T_5$ in order. Add their dot product to $Q_3(j)$ to get at most the last column.
$$
\begin{array}{r|c|r}
 d&\text{coefficients}&\text{bound}\\\hline
17&\left(\frac{11172519715}{2924333247},\frac{2913401361}{20599076960},
 \frac{286206135}{26778800048}\right)&842\\
19&(97/6,0,0)&1176
\end{array}
$$
The checks use transfer inversion and the explicit sum respectively, with triangular and alternating primitives. Averaging proves the same bounds on $Q_3$.

For any such $T$, complementary split transposition and Cauchy now give
$$
 \operatorname{Tr}(R_{p-2}(X)R_{p-2}(T))
 \le\sqrt{(V_*+2h\binom p2-1653h^2)Q_3}<m_0 .\tag{5}
$$
This step uses the upper bound on $V$ and the fact that $T$ has three particles left at the specified split. It makes no isotropy assumption.

# Lifting at unequal degrees

Let $A_X,A_Y,A_Z$ be the respective projections of $R_3(X),R_3(Y),R_3(Z)$ onto $\ker\mathcal C$. Set
$$
 \theta=\operatorname{Tr} A_X^2,\qquad m_3=\operatorname{Tr} A_X(A_Y+A_Z),
 \qquad U_3=\mathcal D B,\quad s_1=\operatorname{Tr}(A_X^2 U_3).
$$
For $r'=2,3$ define the maps
$$
 W_{r'}g=gX,\qquad
 N_{r'}(Y,Z)g=\frac{(-1)^{r'}}{\sqrt F}*((\iota_gY)Z),
 \qquad M_{r'}=\tfrac12(N_{r'}(Y,Z)+N_{r'}(Z,Y)).
$$
Use the parameters
$$
\begin{array}{r|rrrrrr}
p&a_0&b_0&e_0&j_0&c_0&d_0\\\hline
16&.235&.140&68&.475&22.7&85\\
18&.237&.122&74&.481&19.3&68
\end{array}
$$
With $J=a_0 I+b_0 B$, $E=M_2-W_2J$ and $\epsilon=\|E\|_{\rm HS}^2$, our bound is
$$
 m_3-j_0\theta\le e_0\epsilon+c_0+d_0\Delta .\tag{6}
$$
The term $m_3$ contains two different mixed projections. Neither is replaced by the diagonal projection.

By norming $W_{r'}^*N_{r'}(Y,Z)=R_{r'}(Y)$. Moving a test of degree $r'$ across $(\iota_gY)Z$ cancels the displayed sign. Also
$$
 \mathcal D M_2=2M_3+\tfrac12 W_3 .
$$
To see this sum cyclically over $i,j,k$ the removals by $e_k$ of $Y_{ij}Z+Z_{ij}Y$, with subscripts indicating removals. Each pure third removal occurs three times and each mixed term once. The sum is twice the pure terms plus the third removal of $YZ=\sqrt F\,*X$. Apply $-*/(2\sqrt F)$ as in [M]. This argument only uses the even parities of the inputs.

Put $\alpha=1-(p-2)/54,\ \nu=1-(p-1)(p-2)/(54\cdot55)$. Then
$$
 D_3=W_3^*W_3=I-\Gamma_3(\rho)+U_3-R_3(X)
 =\mu I-\nu\Gamma_3(\rho)+\alpha U_3-A_X .
$$
Here $\Gamma_r$ denotes the summed orbital action. This uses $\mathcal C R_3(X)=(p-2)B$, $\mathcal C U_3=54B+(p-1)\Gamma_2(\rho)$ and $\mathcal C\Gamma_3(\rho)=55\Gamma_2(\rho)+pI$, determining the part in the image of $\mathcal D$ up to the scalar. Thus
$$
 W_3^*\mathcal D E=R_3(Y)+R_3(Z)+D_3[(1/2-3a_0)I-b_0 U_3].
$$
Pair with $A_X$ and take real parts. The scalar and single lifts vanish. The product estimates of [M, Two products of lifts] use no equality of the slots. They give
$$
\begin{aligned}
 m_3+(3a_0-1/2)\theta+b_0s_1
 &\le \|\mathcal C(W_3 A_X)\|_{\rm HS}\sqrt\epsilon\\
 &\quad+3b_0\alpha\sqrt{\theta\operatorname{Tr}C_B^2}
 +3b_0\nu\sqrt{\theta\Delta V}.
\end{aligned}\tag{7}
$$
In fact the two products involve only $X$. Centering the two-body factor at $h$ and the density at $p/58$ adds only lower lifts, and the three-form splitting map has squared norm three.

For the first term of (7), (5) bounds the squared norm of the map
$(z_I)\mapsto\sum_{|I|=2}z_I(\iota_{e_I} X)$ on families of three-forms, by applying its adjoint to $T$. As in [K,M],
$$
 \tfrac12\mathcal C^2(W_3 A_X)e_i
 =\sum_{|I|=2} A_X(e_I e_i)(\iota_{e_I}X).
$$
The squared norm summed over $i$ is therefore at most $3m_0\theta$. For strings starting at input degrees $j=0,1,2,3$, put $l=54-p$. The two contraction factors satisfy
$$
 (3-j)(56-p-j)\le l+\frac2{l+1}\binom{3-j}2\binom{57-p-j}2 .
$$
Since $D_3\preceq I+U_3$, we obtain
$$
 \|\mathcal C(W_3 A_X)\|_{\rm HS}^2\le
 l s_1+(l+6m_0/(l+1))\theta .
$$
Bound the first term of (7) by $e_0\epsilon$ plus this last expression divided by $4e_0$. For the next two terms use (3) and the arithmetic-geometric mean inequality with charges $.38\theta$ and $.045\theta$. Explicitly put
$$
 c_1=(3b_0\alpha)^2/1.52,\qquad c_2=(3b_0\nu)^2 V_*/.18.
$$
In both rows $l\le4e_0b_0$, $c_1 S\le c_0$, $c_1M+c_2\le d_0$, and
$$
 .5-3a_0+.38+.045+\frac{l+6m_0/(l+1)}{4e_0}\le j_0 .
$$
This proves (6).

# Exact linear comparisons

Use [A, The exact linear comparison] with the conventions in [T,M]. Here is the complete row order for each record.

* Begin with the five equations (one-body tests and equality of the three squared products), $F-f$ and one. For $r=5$ only, insert $\operatorname{Tr}(R_{24}(A_1)R_{24}(A_2))-1$, zero by polarization. Include all mixed weights and rectangular projections for slot pairs $01,02,12$, alternating at each order from zero through the smaller degree.
* Use the permitted two- and three-pair moves (1) in increasing donor, destination, order and test position order. Each is tested against all three reductions. Include $f( r,r,29-2r)-\|A_0^2\|^2$ by [L] since $2r\le16$. Take the even self weights of the three inputs, then the self projections above degree $2j_1$ through 24 at position 2.
* Use the square projection Grams at order one on the first two positions, through orders $2,\ldots,2r$ on all three, and $2r+1,\ldots,2j_1$ on the last two. Use the compressed order-two and full order-four and order-six matrices at each position. The higher multiplication caps require only $j_i+3\le15$ [L].
* Use each centered joint Gram and its five trace sandwiches, then all one-pair sandwiches permitted by (1) at that destination in increasing donor order. The transfer counts at orders one, two, three in pair units, before choice of test, are $(4,4,4),(4,4,4),(3,4,5),(4,4,5)$ respectively.
* Insert the extra rows below at $r=8$ only. Finish with the uncentered mean sandwich and the cubic row $\operatorname{Tr}[(U-p_*I)^2(xI-U)]+(H-p_*)^2(H-x)$ from (2).

## Extra rows

At $r=8$ the first four alternatives use one row each, in order $V-V_*,R-R_*$ first for $p=16$, then for $p=18$. If none applies, (3) through (7) apply in both positions. The fifth record then uses two rows, one per position in that order:
$$
 e_0 e+j_0\theta-m_3+c_0+d_0\Delta .
$$
Use the order-three primitive trace entries for $\theta,m_3$. For a linear upper bound $e\ge\epsilon$ let $G_0$ be the unscaled two-by-two Gram numerator of [S, (5)] for the omitted $X$ at order two. Write $l'=\binom q2+\binom t2$ and $d'=\binom{58-p}2$. Set
$$
 e=\frac{\mathbf 1^tG_0\mathbf 1-(F-f)(l')^2/d'}{4f}
   -\operatorname{Tr}[J(R_2(Y)+R_2(Z))]
   +\operatorname{Tr}[J^2 R_2(*X)].
$$
Indeed $G_0/F$ is the Gram of the two removal maps whose inner products with $W_2$ sum to $l'$. Projection off $W_2$ gives $\mathbf1^tG_0\mathbf1\ge F(l')^2/d'$. Since $F\ge f$ the first term bounds $\|M_2\|_{\rm HS}^2$ from above. The other terms are exact.

## Certificates

For each record $[D',J',Y']$ in $\mathcal R$, multiply entries of $Y'$ outside the zero-based list $J'$ by $D'$. The first five prices are free. Read the rest as lower triangles with off-diagonal products counted twice. Both calculations give the following counts per record.
$$
\begin{array}{r|rrrrr}
 r&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
5&1&832&211&380&109\\
6&1&837&214&383&111\\
7&1&825&220&384&113\\
8&4&853&226&395&115\\
8&1&854&227&396&115
\end{array}
$$
Every coefficient including the constant vanishes. This is impossible in each applicable record since all terms are nonnegative with a strictly positive multiplier on the constant one. In increasing order this excludes all four nonpaired maxima and proves the theorem.

# Reproduction

Leave the certificate compressed and previous modules in place. Use Python 3.10+ with assertions enabled. The first two commands verify the records in raw traces and transfer coordinates and call the scalar checks. Those can also be run separately as shown. The last two commands run controls, including negative tests and exterior algebra examples. Only the last needs NumPy. The replay can use gmpy2 for speed.

~~~sh
python3 -B verifyfull58.py
python3 -B replayfull58.py
python3 -B verifylift58.py
python3 -B replaylift58.py
python3 -B checkfull58.py
python3 -B checkodd58.py
~~~

\newpage

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/edges30.pdf).
* [P] [One-percent comparison at (8,9,11)](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/percent56.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/sharp56.pdf).
* [T] [Half-degrees (8,10,10)](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/twenty56.pdf).
* [O] [Single-mode bounds](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/blend32.pdf).
* [J] [Lifted errors in the balanced case](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/balanced54.pdf).
* [K] [Double contractions and mixed trace bounds](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/balanced66.pdf).
* [M] [Every even cut in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/21e52b1783bb95e399474c30fd375b8c4636f142/all56.pdf).
