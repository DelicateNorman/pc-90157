---
title: "Sharp Yang pairing at every even cut of 34 fermions in 62 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication on $\mathbb C^{62}$ with increasing determinants orthonormal and inner product linear in its second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$. Put $R_h(Z)=Z[h]Z[h]^*$, of trace $\binom{2n}h$.

**Theorem.** For every $1\le k<17$,
$$
 \max_{\|Z\|=1,\ \deg Z=34}\lambda_{\max}(R_{2k}(Z))
 =\binom{17}k\binom{14+k}k\bigg/\binom{31}k .
$$
The maximum is over all complex competitors. The table includes the complementary formulations of the four new cases. A split $a/b$ means $2n=a+b$ and $h=a$ or $b$.
$$
\begin{array}{c|c|l|r}
 r&j&\text{splits}&\text{maximum}\\\hline
5&(5,12,14)&10/24,\ 10/28,\ 24/28&1142128/2697\\
6&(6,11,14)&12/22,\ 12/28,\ 22/28&1757120/2697\\
7&(7,10,14)&14/20,\ 14/28,\ 20/28&3865664/4495\\
8&(8,9,14)&16/18,\ 16/28,\ 18/28&2657644/2697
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

Sort the triple. When the two smallest entries sum to at most 16, use [L]. When the smallest is at most four, use [B6,B8]. This leaves the four rows in the table for $n=17$. Take them in increasing order of $r$ and put $F=F_j,\ f=f(j)$ for the current row. Suppose there is a nonpaired maximizing triple, meaning that its inputs are not simultaneously paired in one common frame up to phases. Choose phases to give positive volume. Write
$$
 \rho_i=R_1(X_i),\qquad B_i=R_2(X_i),\qquad B=\tfrac13\sum_i B_i.
$$
Norming and the one-body identity [A] give $X_s X_t=\sqrt F\,*X_i$ at distinct positions $i,s,t$ and $\sum_i \rho_i=I$.

Use the moves $j'=j+q(e_c-e_a)$, $a\ne c,\ q=1,2,3$, for which the two smallest entries sum to at most 16 or sum to 17 with minimum at most $r$. Then
$$
 R_{2q}(X_a)\preceq[f(j')/f]R_{2q}(*X_c). \tag{1}
$$
Indeed for a $2q$-form $g$, with $t$ the remaining position,
$F\|\iota_g X_a\|^2=\|g X_c X_t\|^2\le F_{j'}\|g X_c\|^2$,
where $\iota_g$ is adjoint multiplication. Use $F\ge f$ and the earlier value $F_{j'}=f(j')$ or, on permutations, $F_{j'}=F$ with ratio one. The counts at $q=1,2,3$ are $(3,4,4),(3,3,4),(3,3,4),(4,4,4)$ respectively.

# Mean spectrum

For decreasing eigenvalues $y_i$ of $B$ we use
$$
 y_1<H=\sum_i j_i(32-j_i)/93-b,\qquad
 \sum_i(y_i-x)_+\le H-x .\tag{2}
$$
Here are the substitutions for [U, Mean spectrum], including the change of dimension. Read the four groups $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ in **full62.json.gz** in order of $r$. Positions and certificate indices are zero-based. All decimals are exact. Divide the integers in $v$ by $10^9$ to obtain $\sigma$ and the three paired amplitude caps $\eta_i$ of [S]. The simultaneous overlap tree $\mathcal T$ [I] bounds the sum of their actual squared amplitudes by $P$ in every common frame. The counts give null leaves and remaining quadratic tests. The six caps in $W_*$ for $R_2(*X_i)$ then $B_i$ pass cases II, II, I, III, III, III of [S].
$$
\begin{array}{c|c|c|c|rr|rr}
 r&\sigma&\eta&P&\text{null}&\text{tests}&b&x\\\hline
5&.723500269&(.781,.586,.561)&.590&17&154&.415&1.30\\
6&.680522120&(.728,.576,.529)&.500&30&326&.519&1.28\\
7&.645745774&(.679,.582,.507)&.450&47&549&.549&1.22\\
8&.625043588&(.636,.603,.495)&.430&63&568&.563&1.20
\end{array}
$$

For any unit eigenmode $g$ of $B$ at $u\ge1/3$,
$$
 R_1(g)\preceq G_\tau(u)I,\qquad
 \tau=1-\frac2{32-r},\qquad
 G_\tau(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Indeed for a canonical pair of coefficient $a\ge0$ the occupation inequality of [N,U] uses at most $32-j_i\le32-r$ eligible pairs after the two removals. Summing with $\sum_i\rho_i=I$ and applying Cauchy gives $(3u-1)^2a^2/2+9\tau u^2 a^2\le1-a^2+3\tau u$, as required. The denominator is positive. Differentiation shows that $G_\tau$ decreases above $1/3$ and $uG_\tau$ decreases above $x$.

If $y_1\ge H$, the decreasing canonical pair coefficients of a top mode multiplied by $\sqrt{y_1}$ are individually at most $\sqrt{HG_\tau(H)}$. For $n'=31-d$ the square of the sum of their first $n'$ terms is bounded by the mean removal expectation on the corresponding unnormalized partial pairing sum. Apply the seven prefix comparisons of [Y,W] to $\mathcal B$ at $d=0,\ldots,6$. With $w$ outside particles take active primitive degree $l$ of the same parity from zero through $\min(2j_i-w,2n'-2j_i+w)$. For $z=j_i-(w+l)/2,\ t=n'-l-z$ the gain is $z(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom zq\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{z+q}q}{\binom{n'}q}.
$$
Use four mass and outside prices, six paired charges with $\beta=\binom{n'}z/\binom{31}{j_i}$ at $l=0$, then the $7,6,6,8$ allowed moves of orders one and two respectively, in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

In the indicated columns replace the basic test by the norming trees of [D,Y]. Here $n'\ge28\ge2j_i$ for every tree. Use the present $j,f,\eta,P$, three prices per tested component and the 40 additional derivative prices at $d=2,3$ with tangents at $P/3,2P/5,9P/20,P/2$ and derivative ratio $(n'+1-j_t)/(n'+1-j_s)$. The split, coupling and price divisors are $10^4,10^{14},10^{11}$.
$$
\begin{array}{c|rrr|rr|r}
 r&d=1&2&3&\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
5&-&-&-&0&0&1320\\
6&185.30&181.22&173.40&51&7550&870\\
7&187.25&183.30&175.36&48&6888&870\\
8&188.30&184.34&176.24&48&7306&870
\end{array}
$$
These are caps on squares of prefix sums. Dashes retain basic tests, as do all unlisted columns. The least concave nondecreasing majorant of the prefix bounds has squared increments summing to less than $H-.002$ in every row. Summation by parts against the decreasing coefficients and Cauchy contradict $y_1\ge H$ [D].

If $s\ge2$ modes above $x$ have sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/31+3J^2/62\le T+s/9+s(T+J)/31+(C_s-s^2/31)/4,
$$
where $C_2=3G_\tau((H+x)/2)+G_\tau(x)$ and $C_s=s^2G_\tau(x)$ otherwise. At $s=2$ the left minus right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay uses the sharper [C] estimate for each possible count through 1891. This proves (2).

# One estimate for the last two triples

For $r=7,8$ use the common primitive test of [U]. We give the coefficients and the argument for the one-body difference when the degrees are unevenly spaced. Let $\mathcal C T=\sum_a\iota_{e_a} T L_{e_a}$ with $L_g$ left multiplication, and $\mathcal D$ its Hilbert--Schmidt adjoint.

## Contracted square of the mean

Put
$$
 K=6.44>H,\qquad h=.11,\qquad V=\operatorname{Tr}(B-hI)^2,\qquad
 R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
Assume for now $V\le52,\ R\le55$. We claim
$$
 Z=\operatorname{Tr}\left(\mathcal C((B-hI)^2)\right)^2\le325 .\tag{3}
$$
In a unit eigenbasis of $B$ write $\sigma_i$ for the one-body matrix of the mode at $y_i$, $v_i=(y_i-h)^2$. Then $Z=\sum_{i,j}v_iv_j\operatorname{Tr}(\sigma_i\sigma_j)$. Put $s=.45$, $r_0(u)=1$ up to $s$ and $1-u(u-s)/(u-h)^2$ above it. This is nonnegative and nonincreasing. We have $\mathcal C B=\sum_i(p_i-1)\rho_i/3\preceq9I$ and $\mathcal C I=61I$. Since $r_0(u)(u-h)^2\le h^2+(s-2h)u$,
$$
 C_0=\sum_i r_0(y_i)v_i\sigma_i\preceq LI,\qquad
 L=61h^2+9(s-2h)=2.8081 .
$$
Set $a=.039,\ b=.0042,\ c=.0101,\ D=.054$. For $0\le u\le v\le K$ the scalar checks verify
$$
 G_\tau(v)(1-r_0(u)r_0(v))+\tfrac D2(r_0(u)+r_0(v))
 \le a+b(2K-u-v)+c(K-u)(K-v). \tag{4}
$$
Here one may use 1 for $G_\tau$ below $s$. Raising arguments below $s$ to $s$ suffices. The direct check uses rational rectangles, bounding the decreasing prefactor by the larger of $G_{23/25},G_{11/12}$ at the lower endpoint and checking all four corners of the two $r_0$ ranges by bilinearity. The replay clears positive denominators after setting $v=s+(K-s)t,\ u=s+(v-s)z$ and uses Bernstein subdivision on the unit square separately for both values of $\tau$.

The fraction $r_0(y_i)r_0(y_j)$ of each summand of $Z$ contributes a total $\operatorname{Tr} C_0^2\le L\operatorname{Tr}C_0$. For the remainder use $\operatorname{Tr}(\sigma_i\sigma_j)\le2G_\tau(\max(y_i,y_j))$ when the larger eigenvalue exceeds $s$. Sum (4) with weights $2v_iv_j$ over ordered pairs, absorbing $DV\operatorname{Tr} C_0$. Since $\operatorname{Tr} C_0\le2V$,
$$
 Z\le 2(aV^2+2bVR+cR^2)+2V\max(0,L-DV).
$$
At fixed $V$ use $R=55$. The two resulting quadratics are below 325 on $[0,52]$, checked by endpoints and any interior minimum of the gap and independently by Bernstein coefficients.

## A common primitive test

For each position let $A_i$ be the orthogonal projection of $R_3(X_i)$ onto $\ker\mathcal C$. Assume the three additional bounds $\operatorname{Tr}B_i^2\le b_i^*$ for the current row. The following constants are in position order.
$$
\begin{array}{c|rr|rr|rr|r}
 r&i&p_i&b_i^*&m_i&x_i&y_i'&d\\\hline
7&0&14&36&141&.227&.173&4\\
7&1&20&70&327&.256&.100&4\\
7&2&28&150&799&.232&.090&4\\
8&0&16&52&211&.236&.138&7/2\\
8&1&18&64&276&.2445&.123&7/2\\
8&2&28&150&799&.2235&.097&7/2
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
\begin{array}{c|rrrrr}
 n'&15&17&19&21&29\\\hline
 \lambda&49/6&85/6&97/6&85/6&39\\
 \text{bound}&67935/124&105995/124&439717/372&189315/124&263871/62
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

For the other two products use [U, Cancellation and two remaining products]. Splitting a three-form into two plus one has squared norm three in every dimension. With $A$ primitive and $B$ centered at $h$, the crossed blocks have squared norms $\operatorname{Tr}(\sigma_i\sigma_j)$ and the diagonal test with $Q$ costs $\Delta V$ [W]. By (3) and $V\le52$,
$$
\begin{aligned}
 |\operatorname{Tr}(A U^2)|&\le3\sqrt{\theta Z}\le d\theta+\frac{2925}{4d},\\
 \tfrac1{177}|\operatorname{Tr}(A\Gamma_3(Q)U)|
 &\le\tfrac1{59}\sqrt{\theta\Delta V}\le\tfrac1{20}\theta+\tfrac{260}{3481}\Delta .
\end{aligned}
$$
Consequently the following row is nonnegative.
$$
 \sum_i(e_i\epsilon_i-c_i L_i)
 +\left(d+\tfrac1{20}+\sum_i\tfrac{2m_i}{\ell_i(\ell_i+1)}\right)\theta
 +\frac{2925}{4d}+\frac{260}{3481}\Delta .\tag{8}
$$
Here $\epsilon_i$ is the linear majorant of $\|E_i\|_{\rm HS}^2$ from [U]. With $G_i$ the unscaled two-removal Gram numerator at $X_i$ [S,Y], $l=\binom{p_s}2+\binom{p_t}2$ and $d'=\binom{62-p_i}2$ take
$$
 \epsilon_i=\frac{\mathbf1^t G_i\mathbf1-(F-f)l^2/d'}{4f}
 -\operatorname{Tr}[J_i(B_s+B_t)]+\operatorname{Tr}[J_i^2 R_2(*X_i)] .
$$
Projection gives $\mathbf1^t G_i\mathbf1\ge F l^2/d'$, justifying the correction since $F\ge f$. The other two terms are exact by norming and the split identity.

For reproducibility write $T_{ij}=\operatorname{Tr}(\rho_i\rho_j)$ and $u_i=p_i-20$. The records use the full expansion $\Delta=\sum_{ij}u_i u_j(T_{ij}-p_i p_j/62)$. The replay first eliminates the third centered density. To return to the recorded coefficients it adds $\sum_i(16u_i-64)(\sum_j T_{ij}-p_i)$ to the reduced expression. This follows by expanding the square since $u_2=8$. The replay checks the identity coefficient by coefficient.

# Exact certificates

Follow the order in [U, Six exact comparisons] with the following specifications.

* Take the five equations for one-body traces and equality of the three squared products, $F-f$ and one. Include mixed weights and rectangular projections for $01,02,12$ alternating at each order from zero through the smaller degree.
* Use the allowed two- and three-pair moves of (1) in donor, destination, order and test position order. Take the self-square upper bound $f(r,r,31-2r)-\|X_0^2\|^2$ in position 0 only, by [L] since $2r\le16$.
* Take even self weights and the last self projections above $p_1$ through 28. Take the square projection Grams on the first two positions at order one, all three from two through $p_0$, then the last two through $p_1$. Use the compressed order-two and full order-four and order-six removal Grams. Their higher multiplication bounds use [L] for $j_i+q\le16$ and [B6] for $(3,14,14)$.
* Take the centered joint Grams, five trace sandwiches per position and permitted one-pair sandwiches in increasing donor order. Insert the case row if specified below. End with the uncentered mean sandwich at $H$ and the cubic comparison from (2) at $p_*=\sum_i\binom{j_i}2/(3\binom{31}2)$ [A].

At $r=5,6$ there is one record each with no added row. At $r=7,8$ use six records each with one added row in the following order.
$$
 \operatorname{Tr} B_0^2-b_0^*,\quad
 \operatorname{Tr} B_1^2-b_1^*,\quad
 \operatorname{Tr} B_2^2-b_2^*,\quad V-52,\quad R-55,\quad (8).
$$
The first five separately exclude nonnegativity of their test rows, with no further moment hypotheses. Thus every hypothesis of (8) is available before the sixth record.

For each record $[D',J',Y']$ in $\mathcal R$ multiply entries of $Y'$ outside the index list $J'$ by $D'$. The first five prices are unrestricted. All others give lower triangles with off-diagonal products counted twice. The counts per record are
$$
\begin{array}{r|r|rrrr}
 r&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
5&1&816&215&379&111\\
6&1&819&216&380&113\\
7&6&826&221&385&115\\
8&6&856&229&398&117
\end{array}
$$
Every coefficient including the constant vanishes. All terms after the equations are nonnegative in the case tested, and the price on one is strictly positive. This excludes a nonpaired maximum in each row and proves the theorem.

## Reproduction

Use Python 3.10+ with assertions enabled, keeping **full62.json.gz** compressed and earlier modules in place. The first two commands check all records in raw traces and transfer coordinates, including the scalar estimates. The next two commands run the latter separately. The final two test dependencies, spectra, error detection and the common identity in small complex examples from [U]. The last command needs NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyfull62.py
python3 -B replayfull62.py
python3 -B verifymean62.py
python3 -B replaymean62.py
python3 -B checkfull62.py
python3 -B checkcommon60.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B8] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
* [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/balanced60.pdf).
* [W] [Every even cut of 36 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/cuts36.pdf), [#8741](https://github.com/OpenRSI-Foundation/physics-commons/issues/8741).
* [P] [The 0.8 percent estimate and the sharp (8,11,11) case](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/cuts38.pdf), [#8765](https://github.com/OpenRSI-Foundation/physics-commons/issues/8765).
* [B6] [Six-particle reductions in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/spectrum.pdf).
* [U] [Every even reduction in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64a3a3c9ccfa96719242d37c90ad78cfbfac7c1a/all60.pdf), [#8794](https://github.com/OpenRSI-Foundation/physics-commons/issues/8794).
