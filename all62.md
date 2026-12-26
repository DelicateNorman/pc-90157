---
title: "Sharp Yang pairing for every even reduction in 62 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication on $\mathbb C^{62}$ with increasing determinants orthonormal and inner product linear in its second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$. Put $R_h(Z)=Z[h]Z[h]^*$, of trace $\binom{2n}h$.

**Theorem.** For $1\le k<n<31$,
$$
 \max_{\|Z\|=1,\ \deg Z=2n}\lambda_{\max}(R_{2k}(Z))
 =\binom nk\binom{31-n+k}k\bigg/\binom{31}k .
$$
The maximum is over all complex competitors. The ten new rows cover 25 unordered splits, or 45 choices of $(n,k)$. A split $a/b$ means $2n=a+b$ and $2k=a$ or $b$. The last column counts moves of orders one, two and three in (1).
$$
\begin{array}{c|c|l|r|c}
 z&j&\text{splits}&\text{maximum}&\text{moves}\\\hline
0&(5,13,13)&10/26,\ 26/26&388416/899&(4,4,4)\\
1&(6,12,13)&12/24,\ 12/26,\ 24/26&614992/899&(4,4,4)\\
2&(7,11,13)&14/22,\ 14/26,\ 22/26&4217088/4495&(3,4,4)\\
3&(8,10,13)&16/20,\ 16/26,\ 20/26&5073684/4495&(3,4,5)\\
4&(9,9,13)&18/18,\ 18/26&74414032/62031&(4,4,4)\\
5&(7,12,12)&14/24,\ 24/24&21700432/22475&(4,4,4)\\
6&(8,11,12)&16/22,\ 16/24,\ 22/24&5425108/4495&(4,4,5)\\
7&(9,10,12)&18/20,\ 18/24,\ 20/24&417733316/310155&(4,5,6)\\
8&(9,11,11)&18/22,\ 22/22&86801728/62031&(4,6,6)\\
9&(10,10,11)&20/20,\ 20/22&151903024/103385&(6,6,6)
\end{array}
$$
In the table equality holds exactly for the normalized pairing powers
$\omega^n/(n!\sqrt{\binom{31}n})$, $\omega=\sum_{i=1}^{31} e_{2i-1}e_{2i}$, up to phase and orbital unitaries. This is a partial result for [Q]. See [F] for the leading asymptotics.

## Volume and order of proof

Let brackets extract the unit volume coefficient, with signed conjugate complementation determined by $\langle *A,B\rangle=[AB]$. For positive half-degrees $j$ summing to 31 write
$$
 F_j=\max |[X_0X_1X_2]|^2,\qquad
 f(j)=\frac{\prod_i(31-j_i)!}{31!\prod_i j_i!},
$$
with unit inputs of degrees $p_i=2j_i$. Norming both sides of the split, with $*Z$ in the remaining position, gives $F_{(k,n-k,31-n)}$ for the maximum at $2n,2k$. Each maximizing state extends to such a maximizing triple. The paired inputs in one frame attain $f(j)$ by counting. Complementation preserves paired powers up to phase and complementary degree.

Write each triple in nondecreasing order. Sort the resulting 80 distinct triples by the sum of the smallest two entries and then by their minimum $r=j_0$. When the sum is at most 16 use [L], and for sum 17 use [T]. For minimum at most four use [B6,B8] and the earlier two- and four-particle theorems cited there. These results account for 70 triples. Take the ten remaining triples in the table order $z=0,\ldots,9$. Write $F=F_j,\ f=f(j)$ for the current row.

Suppose there is a nonpaired maximizing triple, meaning that its inputs are not simultaneously paired in one common frame up to phases. No slot can be paired. Indeed with one paired slot and remaining half-degrees $a,b$ the singular values of the volume pairing divided by $\sqrt f$ on the primitive levels $l$ are
$\sqrt{\binom al\binom bl/(\binom{31-a}l\binom{31-b}l)}$ [I,M]. Only the paired lines at $l=0$ give one. For two equal degrees fix the remaining slot and polarize in the equal ones. The identity $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law show that some normalized diagonal input still attains the maximum. Its fixed slot remains nonpaired. Use this triple in rows 0, 4, 5, 8 and 9. Choose phases to give positive volume. Write
$$
 \rho_i=R_1(X_i),\qquad B_i=R_2(X_i),\qquad B=\tfrac13\sum_i B_i.
$$
Norming and the one-body identity [A] give $X_s X_t=\sqrt F\,*X_i$ at distinct positions $i,s,t$ and $\sum_i \rho_i=I$.

Use the moves $j'=j+q(e_c-e_a)$, $a\ne c,\ q=1,2,3$, for which the sorted destination is earlier in the stated order or identical. Then
$$
 R_{2q}(X_a)\preceq[f(j')/f]R_{2q}(*X_c). \tag{1}
$$
Indeed for a $2q$-form $g$, with $t$ the remaining position,
$F\|\iota_g X_a\|^2=\|g X_c X_t\|^2\le F_{j'}\|g X_c\|^2$,
where $\iota_g$ is adjoint multiplication. Use $F\ge f$ and the earlier value $F_{j'}=f(j')$ or, on permutations, $F_{j'}=F$ with ratio one.

# Mean spectrum

For decreasing eigenvalues $y_i$ of $B$ we use
$$
 y_1<H=\sum_i j_i(32-j_i)/93-b,\qquad
 \sum_i(y_i-x)_+\le H-x .\tag{2}
$$
Here are the substitutions for [T, Mean spectrum]. Read the ten groups $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ in **all62.json.gz** in order of $z$. Positions and certificate indices are zero-based. All decimals are exact. The tables are transcribed in **data62.py**. Divide the integers in $v$ by $10^9$ to obtain $\sigma$ and the three paired amplitude caps $\eta_i$ of [S]. The simultaneous overlap tree $\mathcal T$ [I] bounds the sum of their actual squared amplitudes by $P$ in every common frame. The counts give null leaves and remaining quadratic tests. The six caps in $W_*$ for $R_2(*X_i)$ then $B_i$ pass cases II, II, II, III, III, III of [S].
$$
\begin{array}{c|c|c|c|rr|rr}
 z&\sigma&\eta&P&\text{null}&\text{tests}&b&x\\\hline
0&.722222224&(.781,.572,.572)&.590&18&149&.466&1.33\\
1&.676217570&(.728,.556,.540)&.505&25&252&.523&1.24\\
2&.635229573&(.678,.555,.517)&.450&33&312&.558&1.17\\
3&.603704116&(.633,.568,.501)&.405&47&527&.579&1.13\\
4&.590909092&(.594,.594,.496)&.385&78&758&.588&1.12\\
5&.631578949&(.678,.533,.533)&.430&44&439&.567&1.16\\
6&.591391482&(.631,.538,.516)&.395&43&443&.584&1.10\\
7&.562691949&(.588,.556,.505)&.365&60&583&.600&1.07\\
8&.550000001&(.585,.524,.524)&.370&41&442&.598&1.05\\
9&.523809525&(.545,.545,.516)&.360&52&410&.602&1.03
\end{array}
$$

For any unit eigenmode $g$ of $B$ at $u\ge1/3$,
$$
 R_1(g)\preceq G_\tau(u)I,\qquad
 \tau=1-\frac2{32-r},\qquad
 G_\tau(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Indeed for a canonical pair of coefficient $a\ge0$ the occupation inequality of [N,U] uses at most $32-j_i\le32-r$ eligible pairs after the two removals. Summing with $\sum_i\rho_i=I$ and applying Cauchy gives $(3u-1)^2a^2/2+9\tau u^2 a^2\le1-a^2+3\tau u$, as required. The denominator is positive. Differentiation shows that $G_\tau$ decreases above $1/3$ and $uG_\tau$ decreases above $x$.

If $y_1\ge H$, the decreasing canonical pair coefficients of a top mode multiplied by $\sqrt{y_1}$ are individually at most $\sqrt{HG_\tau(H)}$. For $n'=31-d$ the square of the sum of their first $n'$ terms is bounded by the mean removal expectation on the corresponding unnormalized partial pairing sum. Apply the seven prefix comparisons of [Y,W] to $\mathcal B$ at $d=0,\ldots,6$. With $w$ outside particles take active primitive degree $l$ of the same parity from zero through $\min(2j_i-w,2n'-2j_i+w)$. For $a'=j_i-(w+l)/2,\ t=n'-l-a'$ the gain is $a'(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom{a'}q\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{a'+q}q}{\binom{n'}q}.
$$
Use four mass and outside prices, six paired charges with $\beta=\binom{n'}{a'}/\binom{31}{j_i}$ at $l=0$, then the allowed moves of orders one and two, in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

In the indicated columns replace the basic test by the norming trees of [D,Y]. Here $n'\ge27>2j_i$ for every tree. Use the present $j,f,\eta,P$, three prices per tested component and the 40 additional derivative prices at $d=2,3$ with tangents at $P/3,2P/5,9P/20,P/2$ and derivative ratio $(n'+1-j_t)/(n'+1-j_s)$. The split, coupling and price divisors are $10^4,10^{14},10^{11}$.
$$
\begin{array}{c|rrrr|rr|r}
 z&d=1&2&3&4&\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
0&183.16&179.28&171.11&160.05&50&7486&632\\
1&186.71&182.71&174.64&163.55&71&10886&633\\
2&189.26&185.23&177.01&166.09&53&7450&633\\
3&190.61&186.80&178.19&167.62&42&6600&633\\
4&190.98&187.18&178.53&168.11&39&6312&633\\
5&189.58&185.65&177.46&166.57&56&8018&634\\
6&191.76&187.82&179.68&168.55&43&6402&634\\
7&192.65&188.80&179.97&169.56&37&5914&634\\
8&193.40&189.58&180.50&170.02&44&6860&634\\
9&193.92&190.16&180.88&170.49&52&8632&634
\end{array}
$$
These are caps on squares of prefix sums. Retain basic tests at $d=0,5,6$. In particular the $d=4$ calculation uses the outside squared costs $3/2$ for $(2,2,4)$ and $4/3$ for $(2,3,3)$ and their permutations [D]. The least concave nondecreasing majorant of the prefix bounds has squared increments summing to less than $H-.002$ in every row. Summation by parts against the decreasing coefficients and Cauchy contradict $y_1\ge H$ [D].

If $s\ge2$ modes above $x$ have sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/31+3J^2/62\le T+s/9+s(T+J)/31+(C_s-s^2/31)/4,
$$
where $C_2=3G_\tau((H+x)/2)+G_\tau(x)$ and $C_s=s^2G_\tau(x)$ otherwise. At $s=2$ the left minus right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay uses the sharper [C] estimate for each possible count through 1891. This proves (2).

# A common estimate with two variable moments

Rows 1 through 9 use the primitive comparison of [T]. Its constant bound on a contracted square would discard information about the mean spectrum. We keep an affine upper bound in two spectral moments throughout the final comparison. Row 9 also uses a smaller one-body cap. Let $\mathcal C T=\sum_a\iota_{e_a} T L_{e_a}$ with $L_g$ left multiplication, and $\mathcal D$ its Hilbert--Schmidt adjoint.

## Contracted square of the mean

Put
$$
 K>H,\qquad h=.11,\qquad V=\operatorname{Tr}(B-hI)^2,\qquad
 R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
Take the constants below in position order, with $b^*=(b_i^*)$ and $m_*=(m_i)$. Assume for now that $\operatorname{Tr}(B_i^2)\le b_i^*$ for all $i$, $V\le V_*$ and $R\le R_*$. Both moments are nonnegative by (2).
$$
\begin{array}{c|r|c|rr|c|rrr}
 z&K&b^*&V_*&R_*&m_*&S&s_V&s_R\\\hline
1&6.40&(30,100,120)&45&32&(100,529,649)&244&3.647&1.337\\
2&6.47&(35,85,125)&48&40&(139,425,662)&273&3.600&1.541\\
3&6.51&(55,80,130)&54&72&(217,350,675)&408&3.733&2.398\\
4&6.52&(70,70,140)&60&104&(288,288,701)&618&4.658&3.154\\
5&6.48&(40,105,105)&51&48&(149,542,542)&305&3.474&1.762\\
6&6.55&(55,100,115)&60&96&(217,461,567)&578&4.658&2.990\\
7&6.58&(80,90,125)&69&144&(308,371,591)&977&5.514&4.124\\
8&6.60&(80,105,105)&66&136&(308,472,472)&883&5.258&3.910\\
9&6.62&(95,95,115)&75&184&(381,381,494)&1020&5.800&2.972
\end{array}
$$
We claim
$$
 Z=\operatorname{Tr}\left(\mathcal C((B-hI)^2)\right)^2
 \le \Phi=S+s_V(V-V_*)+s_R(R-R_*) .\tag{3}
$$
In a unit eigenbasis of $B$ write $\sigma_i$ for the one-body matrix of the mode at $y_i$, $v_i=(y_i-h)^2$. Then $Z=\sum_{i,j}v_iv_j\operatorname{Tr}(\sigma_i\sigma_j)$. Use the following parameters.
$$
\begin{array}{c|rrrrrrr}
 z&s&\kappa&a&b&c&D&L\\\hline
 1\text{--}8&.45&9&.040&.00430&.01020&.05400&2.8081\\
 9&.65&7&.03870&.00353&.00567&.04997&3.7481
\end{array}
$$
Put $r_0(u)=1$ up to $s$ and $1-u(u-s)/(u-h)^2$ above it. This is nonnegative and nonincreasing. We have $\mathcal C B=\sum_i(p_i-1)\rho_i/3\preceq \kappa I$ and $\mathcal C I=61I$. Since $r_0(u)(u-h)^2\le h^2+(s-2h)u$,
$$
 C_0=\sum_i r_0(y_i)v_i\sigma_i\preceq LI,\qquad
 L=61h^2+\kappa(s-2h) .
$$
For $0\le u\le v\le K$ the scalar checks verify
$$
 G_\tau(v)(1-r_0(u)r_0(v))+\tfrac D2(r_0(u)+r_0(v))
 \le a+b(2K-u-v)+c(K-u)(K-v). \tag{4}
$$
Here one may use 1 for $G_\tau$ below $s$. Raising arguments below $s$ to $s$ suffices. The direct check uses rational rectangles, bounding $G_\tau$ at the lower endpoint and testing all four corners of the two $r_0$ ranges by bilinearity. The replay clears positive denominators after substituting $v=s+(K-s)t,\ u=s+(v-s)w$ and uses Bernstein subdivision on the unit square. For rows 1 through 8 it checks both endpoints of $10/11\le\tau\le12/13$ since the cleared inequality is affine in $\tau$. Row 9 has $\tau=10/11$.

The fraction $r_0(y_i)r_0(y_j)$ of each summand of $Z$ contributes a total $\operatorname{Tr} C_0^2\le L\operatorname{Tr}C_0$. For the remainder use $\operatorname{Tr}(\sigma_i\sigma_j)\le2G_\tau(\max(y_i,y_j))$ when the larger eigenvalue exceeds $s$. Sum (4) with weights $2v_iv_j$ over ordered pairs, absorbing $DV\operatorname{Tr} C_0$. Since $\operatorname{Tr} C_0\le2V$,
$$
 Z\le 2(aV^2+2bVR+cR^2)+2V\max(0,L-DV).
$$
Subtract the right hand side from $\Phi$, checking both branches of the maximum separately. The gap is concave in $R$, so test $0,R_*$ and minimize each quadratic in $V$ by checking $0,V_*$ and any interior minimum. All gaps are positive. The second check uses tensor Bernstein coefficients on eight equal $V$ intervals times the entire $R$ interval.

## A common primitive test

For each position let $A_i$ be the orthogonal projection of $R_3(X_i)$ onto $\ker\mathcal C$. Divide the four data columns by $10^4$ to get $x_i,y_i',d,q$, respectively.
$$
\begin{array}{c|c|c|rr}
 z&x&y'&d&q\\\hline
1&(2122,2607,2531)&(2344,939,929)&30846&230\\
2&(2189,2500,2383)&(1944,957,889)&45705&120\\
3&(2271,2393,2268)&(1458,1180,1009)&42232&119\\
4&(2340,2340,2250)&(1253,1253,960)&44150&125\\
5&(2153,2438,2438)&(2088,926,926)&45490&120\\
6&(2219,2341,2306)&(1527,1134,1064)&53104&128\\
7&(2262,2298,2250)&(1323,1234,1073)&49186&120\\
8&(2260,2275,2275)&(1219,1145,1146)&46712&132\\
9&(2238,2238,2224)&(1289,1289,1246)&39079&332
\end{array}
$$
Write $U_i=\mathcal D B_i,\ U=\mathcal D B$ and define
$$
\begin{gathered}
 \ell_i=58-p_i,\qquad \alpha_i=1-\frac{p_i-2}{58},\qquad
 \nu_i=1-\frac{(p_i-1)(p_i-2)}{58\cdot59},\\
 t_i=\frac1{3\alpha_i},\quad A=\sum_i t_iA_i,\quad
 \theta=\operatorname{Tr} A^2,\quad
 Q=\sum_i(p_i-20)(\rho_i-p_i I/62),\quad\Delta=\operatorname{Tr} Q^2 .
\end{gathered}
$$
Let $W_i$ be multiplication by $X_i$ on three-forms, $D_i=W_i^*W_i$, and $\Gamma_j$ summed one-body action. For the other slots $s,t$ use the error map on two-forms
$$
 J_i=x_iI+y_i'B,\qquad
 E_i g=\frac{*((\iota_g X_s)X_t+(\iota_g X_t)X_s)}{2\sqrt F}-(J_i g)X_i.
$$
The identities of [U, (5)] are
$$
\begin{aligned}
 D_i&=I-\Gamma_3(\rho_i)+U_i-R_3(X_i)
       =\mu_i I-\nu_i\Gamma_3(\rho_i)+\alpha_i U_i-A_i,\\
 W_i^*\mathcal D E_i&=R_3(X_s)+R_3(X_t)+D_i[(1/2-3x_i)I-y_i' U].
\end{aligned}\tag{5}
$$
The first uses $\mathcal C R_3(X_i)=(p_i-2)B_i$, $\mathcal C U_i=58 B_i+(p_i-1)\Gamma_2(\rho_i)$ and $\mathcal C\Gamma_3(\rho_i)=59\Gamma_2(\rho_i)+p_i I$. The scalar $\mu_i$ drops out on testing with $A$. The second follows from the cyclic removal identity [Y, proof of (7)], which uses even parity and norming, and $\mathcal D J_i=3x_iI+y_i'U$.

## Contraction costs

For a unit odd $n'$-form $T$ use [Y,W] to bound $\operatorname{Tr}R_3(T)^2$. The self traces are simultaneous averages over odd $j=1,3,\ldots,n'$ of
$$
 P_l(j)=\sum_a(-1)^a\binom{n'-j}a^2\binom j{l-a}.
$$
Parity follows from $P_{n'}(j)=(-1)^{n'-j}$ and the top self trace one. Maximize $P_3+\lambda(P_1-(n')^2/62)$ over those $j$, using $\operatorname{Tr}R_1(T)^2\ge(n')^2/62$. The checks use transfer inversion and the explicit formula, respectively.
$$
\begin{array}{c|rrrr}
 n'&13&15&17&19\\\hline
 \lambda&4&49/6&85/6&97/6\\
 \text{bound}&10140/31&67935/124&105995/124&439717/372\\\hline
 n'&21&23&25&27\\\hline
 \lambda&85/6&24&33&38\\
 \text{bound}&189315/124&65665/31&173125/62&108630/31
\end{array}
$$
At $n'=p_i+1$ the bound times $b_i^*$ is strictly below $m_i^2$. Thus by split transposition and Cauchy, $\operatorname{Tr}(R_{p_i-2}(X_i)R_{p_i-2}(T))\le m_i$. Applying the adjoint to $T$ gives the same upper bound on the squared norm of the map $(z_I)\mapsto\sum_{|I|=2} z_I(\iota_{e_I}X_i)$ on families of three-forms [U]. Since $\mathcal C A=0$,
$$
 \tfrac12\mathcal C^2(W_i A)e_a=\sum_{|I|=2}A(e_I e_a)(\iota_{e_I}X_i).
$$
The sum of squared norms over $a$ is at most $3m_i\theta$. For $j=0,1,2,3$ the contraction factors on strings starting at input degree $j$ satisfy
$$
 (3-j)(60-p_i-j)\le\ell_i+\frac2{\ell_i+1}\binom{3-j}2\binom{61-p_i-j}2 .
$$
As in [U, (6)] this gives
$$
 \|\mathcal C(W_i A)\|_{\rm HS}^2\le
 \ell_i\operatorname{Tr}(A^2D_i)+\frac{6m_i}{\ell_i+1}\theta .\tag{6}
$$

## Combining the errors

Set
$$
 c_i=t_i/y_i',\quad e_i=3\ell_i c_i^2/4,\qquad
 L_i=\operatorname{Tr}[A(A_s+A_t+(3x_i-1/2)A_i)].
$$
Pair the second identity of (5) with $A$, multiply by $c_i$ and sum. Since $c_i y_i'=t_i$, $\sum_i t_i\alpha_i U_i=U$ and $\nu_i/\alpha_i=(57+p_i)/59$, we obtain
$$
\begin{aligned}
 \sum_i c_i\operatorname{Re}\langle\mathcal C(W_i A),E_i\rangle_{\rm HS}
 &=\sum_i c_i L_i+\operatorname{Tr}(A^2U)-\operatorname{Tr}(A U^2)\\
 &\quad+\tfrac1{177}\operatorname{Re}\operatorname{Tr}(A\Gamma_3(Q)U).
\end{aligned}\tag{7}
$$
Indeed $\sum_i t_i\nu_i\rho_i$ differs from $Q/177$ by a scalar matrix since $\sum_i\rho_i=I$. Every single lift pairs to zero with $A$.

Bound each term on the left of (7) by $e_i\|E_i\|_{\rm HS}^2+c_i^2\|\mathcal C(W_i A)\|_{\rm HS}^2/(4e_i)$. In (6) the coefficient of $\operatorname{Tr}(A^2D_i)$ becomes $1/3$. The first identity in (5) gives
$\sum_i D_i/3=U-\sum_i R_3(X_i)/3\preceq U$.
This absorbs the full $\operatorname{Tr}(A^2U)$ cost.

For the other two products use [U, Cancellation and two remaining products]. Splitting a three-form into two plus one has squared norm three in every dimension. With $A$ primitive and $B$ centered at $h$, the crossed blocks have squared norms $\operatorname{Tr}(\sigma_i\sigma_j)$ and the diagonal test with $Q$ costs $\Delta V$ [W]. By (3) and $V\le V_*$,
$$
\begin{aligned}
 |\operatorname{Tr}(A U^2)|&\le3\sqrt{\theta Z}\le d\theta+\frac{9\Phi}{4d},\\
 \tfrac1{177}|\operatorname{Tr}(A\Gamma_3(Q)U)|
 &\le\tfrac1{59}\sqrt{\theta\Delta V}\le q\theta+\tfrac{V_*}{4\cdot59^2 q}\Delta .
\end{aligned}
$$
Consequently the following row is nonnegative.
$$
 \sum_i(e_i\epsilon_i-c_i L_i)
 +\left(d+q+\sum_i\tfrac{2m_i}{\ell_i(\ell_i+1)}\right)\theta
 +\frac{9\Phi}{4d}+\frac{V_*\Delta}{4\cdot59^2 q} .\tag{8}
$$
Here $\epsilon_i$ is the linear majorant of $\|E_i\|_{\rm HS}^2$ from [U]. With $G_i$ the unscaled two-removal Gram numerator at $X_i$ [S,Y], $l=\binom{p_s}2+\binom{p_t}2$ and $d'=\binom{62-p_i}2$ take
$$
 \epsilon_i=\frac{\mathbf1^t G_i\mathbf1-(F-f)l^2/d'}{4f}
 -\operatorname{Tr}[J_i(B_s+B_t)]+\operatorname{Tr}[J_i^2 R_2(*X_i)] .
$$
Projection gives $\mathbf1^t G_i\mathbf1\ge F l^2/d'$, justifying the correction since $F\ge f$. The other two terms are exact by norming and the split identity.

For reproducibility write $T_{ij}=\operatorname{Tr}(\rho_i\rho_j)$ and $u_i=p_i-20$. The records use the full expansion $\Delta=\sum_{ij}u_i u_j(T_{ij}-p_i p_j/62)$. The replay first eliminates the third centered density. To return to the recorded coefficients it adds $\sum_i(2u_2u_i-u_2^2)(\sum_j T_{ij}-p_i)$ to the reduced expression. This follows by expanding the square after removing $u_2$ from every weight. The replay checks the identity coefficient by coefficient.

# Exact certificates

Follow the order in [U, Six exact comparisons] with the following specifications.

* Take the five equations for one-body traces and equality of the three squared products, $F-f$ and one. In rows 0, 4, 5, 8 and 9 insert the squared overlap minus one on the equal positions, which vanishes by polarization. Include mixed weights and rectangular projections for $01,02,12$ alternating at each order from zero through the smaller degree.
* Use the allowed two- and three-pair moves of (1) in donor, destination, order and test position order. Take the self-square upper bound $f(r,r,31-2r)-\|X_0^2\|^2$ in position 0 only when $2r\le16$, by [L]. Omit it when $r>8$.
* Take even self weights and the last self projections above $p_1$ through $p_2$. Take the square projection Grams on the first two positions at order one, all three from two through $p_0$, then the last two through $p_1$. Use the compressed order-two and full order-four and order-six removal Grams. Their higher multiplication bounds use [L] since $j_i+q\le16$.
* Take the centered joint Grams, five trace sandwiches per position and permitted one-pair sandwiches in increasing donor order. Insert the case row if specified below. End with the uncentered mean sandwich at $H$ and the cubic comparison from (2) at $p_*=\sum_i\binom{j_i}2/(3\binom{31}2)$ [A].

At $z=0$ there is one record with no added row. At $1\le z\le9$ use six records each with one added row in the following order.
$$
 \operatorname{Tr} B_0^2-b_0^*,\quad
 \operatorname{Tr} B_1^2-b_1^*,\quad
 \operatorname{Tr} B_2^2-b_2^*,\quad V-V_*,\quad R-R_*,\quad (8).
$$
The first five separately exclude nonnegativity of their test rows, with no further moment hypotheses. Thus every hypothesis of (8) is available before the sixth record.

For each record $[D',J',Y']$ in $\mathcal R$ multiply entries of $Y'$ outside the index list $J'$ by $D'$. The first five prices are unrestricted. All others give lower triangles with off-diagonal products counted twice. Both checks require every scalar price after the equations to be positive and every matrix of prices to be positive definite. The counts per record are
$$
\begin{array}{r|r|rrrr}
 z&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
0&1&844&219&390&113\\
1&6&850&223&394&115\\
2&6&835&226&392&117\\
3&6&844&233&399&119\\
4&6&868&235&406&121\\
5&6&863&230&403&119\\
6&6&871&236&409&121\\
7&6&882&245&418&123\\
8&6&892&251&426&125\\
9&6&940&257&442&127
\end{array}
$$
Every coefficient including the constant vanishes. All terms after the equations are nonnegative in the case tested, and the price on one is strictly positive. This excludes a nonpaired maximum in each row and proves the theorem.

## Reproduction

Use Python 3.10+ with assertions enabled, keeping **all62.json.gz** compressed and earlier modules in place. The first two commands check all records in raw traces and transfer coordinates, including the scalar estimates. The next two commands run the latter separately. The final two test dependencies, spectra, error detection and the common identity in small complex examples from [U]. The last command needs NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall62.py
python3 -B replayall62.py
python3 -B verifycost62.py
python3 -B replaycost62.py
python3 -B checkall62.py
python3 -B checkcommon60.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B8] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
* [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/balanced60.pdf).
* [W] [Every even cut of 36 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/cuts36.pdf), [#8741](https://github.com/OpenRSI-Foundation/physics-commons/issues/8741).
* [P] [The 0.8 percent estimate and the sharp (8,11,11) case](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/cuts38.pdf), [#8765](https://github.com/OpenRSI-Foundation/physics-commons/issues/8765).
* [B6] [Six-particle reductions in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/spectrum.pdf).
* [U] [Every even reduction in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/all60.pdf), [#8794](https://github.com/OpenRSI-Foundation/physics-commons/issues/8794).
* [T] [Every even cut of 34 fermions in 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1aa69024c29568e4ce1998fcb84cdec64da94d8/full62.pdf), [#8837](https://github.com/OpenRSI-Foundation/physics-commons/issues/8837).
