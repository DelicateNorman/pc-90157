---
title: "Sharp Yang pairing for every even reduction in 60 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication on $\mathbb C^{60}$ with increasing determinants orthonormal and inner product linear in the second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$. Put $R_h(Z)=Z[h]Z[h]^*$, of trace $\binom{2n}h$.

**Theorem.** For every $1\le k<n<30$,
$$
 \max_{\|Z\|=1,\ \deg Z=2n}\lambda_{\max}(R_{2k}(Z))
 =\binom nk\binom{30-n+k}k\bigg/\binom{30}k .
$$
All complex competitors are allowed. The new cases are the three equivalent formulations below. Their common maximum is $10850216/10005$. In each of them equality holds exactly for normalized pairing powers
$\omega^n/(n!\sqrt{\binom{30}n})$, $\omega=\sum_{i=1}^{30} e_{2i-1}e_{2i}$, up to phase and orbital unitaries.
$$
\begin{array}{r|c|r}
 2n&2k&\text{trace}\\\hline
38&18,20&33578000610\\
40&18,22&113380261800\\
42&20,22&513791607420
\end{array}
$$
This is a partial result for [Q]. See [F] for the leading asymptotics. The proof closes the interval of [P] by using the same primitive test on all three maps of the maximizing triple. Averaging their multiplication Grams cancels the one-body action and leaves a nonpositive term that can be dropped.

## Reduction

Let $[\,\cdot\,]$ extract the volume coefficient and define signed conjugate complementation by $\langle *A,B\rangle=[AB]$. For positive half-degrees $j=(j_0,j_1,j_2)$ summing to 30 let
$$
 F_j=\max |[X_0X_1X_2]|^2,\qquad
 f(j)=\frac{\prod_i(30-j_i)!}{30!\prod_i j_i!},
$$
where $X_i$ are unit forms of degrees $p_i=2j_i$. Norming both sides of the split and putting $*Z$ in the remaining position gives the maximum in the theorem as $F_{(k,n-k,30-n)}$. Every maximizing state extends to a maximizing triple. Pairing powers in one common frame attain $f(j)$ by counting, and complementation preserves this family.

Sort the entries. When the two smallest sum to at most 16 use [L], for sums 17 and 18 use [N] and [W] respectively. Otherwise all entries are at most 11. The three possibilities are $(10,10,10)$ from [B], $(8,11,11)$ from the **first** row of [P], and
$$
 j=(9,10,11),\quad (p_0,p_1,p_2)=(18,20,22),\quad
 F=F_j,\quad f=f(j)=10850216/10005 .
$$
Only this last triple remains. We will not need the upper endpoint of the second row of [P].

# Constraints at a nonpaired maximum

Suppose a maximizing triple is not simultaneously paired up to phases in one frame. Normalize the volume to be positive. Write
$$
 \rho_i=R_1(X_i),\quad B_i=R_2(X_i),\quad B=(B_0+B_1+B_2)/3 .
$$
By norming and the one-body identity of [A] we have $X_sX_t=\sqrt F\,*X_i$ for distinct $i,s,t$ and $\sum_i\rho_i=I$. We always use $F\ge f$, including a possible tie.

For $j'=j+q(e_c-e_a)$, with $a\ne c$ and $q=1,2,3$, the transfer inequality is
$$
 R_{2q}(X_a)\preceq [f(j')/f]R_{2q}(*X_c). \tag{1}
$$
Indeed for a test form $g$ of degree $2q$, with $t$ the remaining position,
$F\|\iota_g X_a\|^2=\|g X_c X_t\|^2\le F_{j'}\|g X_c\|^2$,
where $\iota_g$ is adjoint multiplication. For permutations of $j$, the ratio is one and $F_{j'}=F$. Every other destination has already been settled as above. In particular moving one pair from 11 to 9 uses [B]. We use all six moves at each order in the final comparisons.

## Mean spectrum

Let $y_1\ge y_2\ge\cdots$ be the eigenvalues of $B$. We use
$$
 y_1<H=628/90-.612,\qquad \sum_i(y_i-x)_+\le H-x,\quad x=1.06 .\tag{2}
$$
Here are the data and precise substitutions for [W, Mean spectrum] and [P]. All decimals are exact. Read the single group $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ of **all60.json.gz**. As in [I,W] the four entries of $v$ divided by $10^9$ are
$$
 \sigma=.543355500,\qquad \eta=(.573,.541,.513).
$$
In any common frame the absolute paired amplitudes are at most $\eta_i$, and their squared sum is at most $P=.345$ by $\mathcal T$ (89 null leaves and 825 quadratic tests). The six caps in $W_*$ for $R_2(*X_i)$ then $B_i$ pass cases II, II, II, III, III, III of [S]. These tests only require a nonpaired maximum with $F\ge f$.

For a unit eigenmode $g$ of $B$ at $u\ge1/3$,
$$
 R_1(g)\preceq G(u) I,\qquad G(u)=\frac{22+60u}{33-66u+279u^2}.
$$
To check the range used here, take a canonical pair with coefficient $a\ge0$, orbital mean occupation $z_i$ in $X_i$, and $c_i$ the real part of the inner product of the two removals by that pair and by $g$ on $X_i$. Then $\sum z_i=1$, $\sum c_i=3ua$. Use the occupation estimate of [N, A bound from the last input] with $\tau=1-2/22=10/11$ since at most $31-j_i\le22$ pairs are eligible for restoration. Sum the three inequalities
$$
 \frac{(c_i-az_i)_+^2}{1-z_i}+\tau\frac{c_i^2}{z_i}
 \le (1-a^2)z_i+\tau\|\iota_g X_i\|^2.
$$
Zero denominators have vanishing numerators. Cauchy gives $(3u-1)^2a^2/2+9\tau u^2a^2\le1-a^2+3\tau u$. This proves the stated bound. The positive denominator and decrease of $G$ on $u\ge1/3$ and of $uG(u)$ on $u\ge x$ follow by differentiation.

If $y_1\ge H$, the descending canonical pair coefficients of a top unit mode times $\sqrt{y_1}$ are at most $\sqrt{HG(H)}$. The square of the sum of their first $n'=30-d$ terms is bounded by the mean removal expectation on the corresponding unnormalized partial pairing sum. For $d=0,\ldots,6$ apply the prefix comparisons [Y,W] with (1). In these prefix calculations only, use the five one-pair moves omitting the balanced destination, then all six two-pair moves, in increasing donor and destination order at each count. The ratio is always $f(j')/f$, including one on permutations.

Use the seven entries of $\mathcal B$ in order. The 609 basic checks at $d=0,5,6$ use the four mass and outside prices, six paired charges and eleven move prices divided by $10^9$ as in [W]. For $d=1,2,3,4$ use the norming trees of [W] with the present $j,f,\eta,P$. Keep the three prices per tested component, 40 extra derivative prices at $d=2,3$ only, tangents at $P/3,2P/5,9P/20,P/2$ and the split, coupling and price divisors $10^4,10^{14},10^{11}$. Both calculations give
$$
\begin{array}{c|rrrr}
 d&1&2&3&4\\\hline
 \text{squared prefix cap}&180.26&176.46&167.85&158.03\\
 \text{leaves}&18&18&15&1\\
 \text{pivots}&1674&2646&2925&237
\end{array}
$$
The squared increments of the least concave nondecreasing majorant of the prefix bounds sum to less than $H-.002$. Summation by parts and Cauchy contradict $y_1\ge H$ as in [W]. The excess comparison in [W] at the present $H,x,\tau$ gives the rest of (2). One calculation checks the value and derivative at count two and six polynomial coefficients for larger counts. The other checks all counts up to 1770.

# A single contracted square

Write $\mathcal C T=\sum_a\iota_{e_a}T L_{e_a}$, where $L_g$ is left multiplication, and let $\mathcal D$ be its Hilbert--Schmidt adjoint. Use
$$
 K=6.37>H,\quad h=.11,\quad V=\operatorname{Tr}(B-hI)^2,\quad
 R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
In this section assume $V\le62,\ R\le115$. Both will be established by separate certificates. We claim
$$
 Z=\operatorname{Tr}\left(\mathcal C((B-hI)^2)\right)^2\le625+4(V-62). \tag{3}
$$
In an eigenbasis $g_i$ of $B$ put $\sigma_i=R_1(g_i)$ and $v_i=(y_i-h)^2$. Then $Z=\sum_{i,j}v_iv_j\operatorname{Tr}(\sigma_i\sigma_j)$. Set $s=.63$, $r(u)=1$ for $u\le s$, and $r(u)=1-u(u-s)/(u-h)^2$ otherwise. This function decreases weakly from one and is nonnegative. Since $r(u)(u-h)^2\le h^2+(s-2h)u$ and
$$
 \mathcal C B=\tfrac13(17\rho_0+19\rho_1+21\rho_2)\preceq7I,
$$
we have $C_0=\sum_i r(y_i)v_i\sigma_i\preceq L I$ with $L=59h^2+7(s-2h)=3.5839$. Here $\mathcal C I=59I$ on contraction from two to one.

For $0\le u\le v\le K$ let $g(v)=1$ below $s$ and $G(v)$ at and above $s$. With $a=.041,\ b=.0044,\ c=.0065,\ D=.058$, the scalar checks verify
$$
 g(v)(1-r(u)r(v))+\tfrac D2(r(u)+r(v))
 \le a+b(2K-u-v)+c(K-u)(K-v). \tag{4}
$$
Raising arguments below $s$ to $s$ suffices. On the remaining triangle one check bounds $G$ at the lower endpoint of the second interval and the right side at the upper corner, using bilinearity on the rectangle of the two $r$ ranges. The replay clears positive denominators after $v=s+(K-s)t,\ u=s+(v-s)z$ and uses Bernstein subdivision on the unit square.

In $Z$ the term weighted by $r(y_i)r(y_j)$ contributes $\operatorname{Tr} C_0^2\le L\operatorname{Tr} C_0$. For the rest sort the eigenvalues and use $\operatorname{Tr}(\sigma_i\sigma_j)\le2g(\max(y_i,y_j))$. Summing (4) over ordered pairs with weights $2v_iv_j$ absorbs $DV\operatorname{Tr} C_0$. Thus
$$
 Z\le2(aV^2+2bVR+cR^2)+2V\max(0,L-DV).
$$
This increases weakly in $R$ at fixed $V$. At $R=115$ both quadratics in $V$ are below the right side of (3) on $[0,62]$, checked by endpoints and any interior minimum of the difference, independently by Bernstein coefficients.

# Testing the three maps together

Use $\Gamma_j$ for the summed one-body action on $j$-forms. Let $A_i$ be the orthogonal projection of $R_3(X_i)$ onto $\ker\mathcal C$. A primitive test means a Hermitian operator in this kernel. Its trace against every single lift $\mathcal D T$ vanishes. Write
$$
 U_i=\mathcal D B_i,\quad U=\mathcal D B,\quad
 \alpha_i=1-\frac{p_i-2}{56},\quad
 \nu_i=1-\frac{(p_i-1)(p_i-2)}{56\cdot57}.
$$
The common test and the centered one-body difference are
$$
 t_i=\frac1{3\alpha_i},\quad A=\sum_i t_i A_i,\quad
 \theta=\operatorname{Tr} A^2,\qquad
 Q=\rho_2-\rho_0-\frac4{60}I,\quad \Delta=\operatorname{Tr} Q^2.
$$
In particular $t=(7/15,28/57,14/27)$. No equality of the inputs or of their leading directions is assumed.

We need three further hypotheses besides $V\le62,\ R\le115$. With the following constants assume $V_i=\operatorname{Tr}(B_i-h_iI)^2\le V_{i,*}$.
$$
\begin{array}{c|rrrrrr}
 i&p_i&h_i&V_{i,*}&m_i&x_i&y_i'\\\hline
0&18&.10&63&300&.219&.152\\
1&20&.12&69&370&.221&.140\\
2&22&.15&75&470&.220&.127
\end{array}
$$
The primes distinguish coefficients from eigenvalues. In the following formulas $s,t$ as position indices denote the other two slots for a given $i$. Let $W_i$ be multiplication by $X_i$ on three-forms, and define on two-forms
$$
 J_i=x_iI+y_i' B,\qquad
 E_i g=\frac{*((\iota_g X_s)X_t+(\iota_g X_t)X_s)}{2\sqrt F}-(J_i g)X_i .
$$
In particular all three $J_i$ use the **mean** $B$.

## Identities and a contraction bound

Put $D_i=W_i^*W_i$. The split and removal identities [Y,W] give
$$
\begin{aligned}
 D_i&=I-\Gamma_3(\rho_i)+U_i-R_3(X_i)
     =\mu_i I-\nu_i\Gamma_3(\rho_i)+\alpha_i U_i-A_i,\\
 W_i^*\mathcal D E_i&=R_3(X_s)+R_3(X_t)
          +D_i[(1/2-3x_i)I-y_i' U] .
\end{aligned}\tag{5}
$$
Indeed $\mathcal C R_3(X_i)=(p_i-2)B_i$, $\mathcal C U_i=56 B_i+(p_i-1)\Gamma_2(\rho_i)$ and $\mathcal C\Gamma_3(\rho_i)=57\Gamma_2(\rho_i)+p_iI$ determine the nonprimitive part up to the immaterial scalar. In the second identity the two removals lifted once give the two third reductions and $D_i/2$ by the cyclic removal formula [Y, proof of (7)]. The lift of multiplication after $J_i$ gives $W_i\mathcal D J_i$ by even parity, so the formula applies to our choice of $J_i$.

For $\ell_i=56-p_i$, we have
$$
 \|\mathcal C(W_i A)\|_{\rm HS}^2
 \le\ell_i\operatorname{Tr}(A^2 D_i)+\frac{6m_i}{\ell_i+1}\theta . \tag{6}
$$
Here are details for the common test. For any unit $(p_i+1)$-form $T$, the upper bounds on $\operatorname{Tr}R_3(T)^2$ in [W] for degrees $19,21,23$ are $424403/360,12187/8,10557/5$ respectively. Each times $V_{i,*}+2h_i\binom{p_i}2-1770h_i^2$ is less than $m_i^2$. By split transposition and Cauchy,
$\operatorname{Tr}(R_{p_i-2}(X_i)R_{p_i-2}(T))\le m_i$.
Thus the squared norm of the map $(z_I)\mapsto\sum_{|I|=2}z_I(\iota_{e_I}X_i)$ on families of three-forms is at most $m_i$, by applying its adjoint to $T$.

Since $\mathcal C A=0$, the double contraction identity of [Y] gives
$$
 \tfrac12\mathcal C^2(W_i A)e_a
 =\sum_{|I|=2} A(e_I e_a)(\iota_{e_I}X_i).
$$
The sum of squared norms over $a$ is therefore at most $3m_i\theta$. On strings starting at input degrees $j=0,1,2,3$ the contraction and divided double contraction factors satisfy
$$
 (3-j)(58-p_i-j)\le\ell_i+
 \frac2{\ell_i+1}\binom{3-j}2\binom{59-p_i-j}2 .
$$
This proves (6) because $\|W_i A\|_{\rm HS}^2=\operatorname{Tr}(A^2D_i)$. Only primitivity and Hermiticity of the test were needed here.

## Cancellation and two remaining products

Define
$$
 c_i=t_i/y_i',\qquad e_i=3\ell_i c_i^2/4,\qquad
 L_i=\operatorname{Tr}\big[A(A_s+A_t+(3x_i-1/2)A_i)\big].
$$
Pair the second identity in (5) with $A$, multiply by $c_i$, sum, and take real parts. Using the second expression for $D_i$ gives
$$
\begin{aligned}
 \sum_i c_i\operatorname{Re}\langle\mathcal C(W_i A),E_i\rangle_{\rm HS}
 &=\sum_i c_i L_i+\operatorname{Tr}(A^2U)-\operatorname{Tr}(A U^2)\\
 &\quad+\frac2{171}\operatorname{Re}\operatorname{Tr}(A\Gamma_3(Q)U).
\end{aligned}\tag{7}
$$
In fact $c_i y_i'=t_i$, $\sum_i t_i\alpha_i U_i=U$ and $\sum_i t_i A_i=A$. Also $\nu_i/\alpha_i=(55+p_i)/57$, so $\sum_i t_i\nu_i\rho_i$ differs from $2Q/171$ by a scalar matrix. That scalar contributes zero by primitivity.

Bound the left side of (7) by $\sum_i(e_i\|E_i\|_{\rm HS}^2+c_i^2\|\mathcal C(W_i A)\|_{\rm HS}^2/(4e_i))$. In (6) each $\operatorname{Tr}(A^2D_i)$ now has coefficient $1/3$. By the **first** expression in (5),
$$
 \tfrac13\sum_i D_i=U-\tfrac13\sum_i R_3(X_i)\preceq U,
$$
because $\sum_i\Gamma_3(\rho_i)=3I$. This accounts for the full $\operatorname{Tr}(A^2U)$ on the right of (7).

For the remaining products the unweighted split argument of [W, Resolving the products] yields
$$
 |\operatorname{Tr}(A U^2)|\le3\sqrt{\theta Z},\qquad
 |\operatorname{Tr}(A\Gamma_3(Q)U)|\le3\sqrt{\theta\Delta V}.
$$
Indeed split by $Tz=\sum_a\iota_{e_a}z\otimes e_a$, so $T^*T=3I$. Set $Y=TAT^*$ and $C=B-hI$. The two traces equal
$-\operatorname{Tr}Y(C\otimes I)(I-TT^*)(C\otimes I)$ and $\operatorname{Tr}Y(C\otimes Q)$ respectively. This uses the derivation rule and vanishing of single lifts. In the eigenbasis of $B$ the squared block norms of $I-TT^*$ are $\operatorname{Tr}(\sigma_i\sigma_j)$ by anticommutation. Cauchy and $\|Y\|_{\rm HS}^2=9\theta$ give the bounds.

Consequently (3), $V\le62$ and the arithmetic-geometric mean inequality give
$$
\begin{aligned}
 |\operatorname{Tr}(A U^2)|&\le3\theta+\tfrac34[625+4(V-62)],\\
 \tfrac2{171}|\operatorname{Tr}(A\Gamma_3(Q)U)|
 &\le\tfrac1{25}\theta+\tfrac{1550}{3249}\Delta .
\end{aligned}
$$
Combining with (6) and (7), the following row is nonnegative for any linear majorants $\epsilon_i\ge\|E_i\|_{\rm HS}^2$.
$$
\begin{aligned}
 &\sum_i(e_i\epsilon_i-c_i L_i)
 +\left(\frac{76}{25}+\sum_i\frac{2m_i}{\ell_i(\ell_i+1)}\right)\theta\\
 &\qquad+\tfrac34[625+4(V-62)]+\tfrac{1550}{3249}\Delta .
\end{aligned}\tag{8}
$$
Use [W, Linear row] with the new $J_i$. Specifically let $G_i$ be the unscaled two-removal Gram numerator at $X_i$ [S,Y], $l=\binom{p_s}2+\binom{p_t}2$, $d=\binom{60-p_i}2$. Take
$$
 \epsilon_i=
 \frac{\mathbf1^tG_i\mathbf1-(F-f)l^2/d}{4f}
 -\operatorname{Tr}[J_i(B_s+B_t)]+\operatorname{Tr}[J_i^2R_2(*X_i)] .
$$
The numerator correction follows from $\mathbf1^tG_i\mathbf1\ge Fl^2/d$ by projection and $F\ge f$. The cross and square terms are exact by norming and the split identity. In (8) all inner products between primitive parts use the order-three projection Gram. The mean occurs only to degree three in the two-body trace variables.

# Six exact comparisons

Use the second triple of [P, Certificate order] with the following specifications.

* Use $f$ throughout in place of the raised endpoint. Begin with the five equations, $F-f$ and one. There is no diagonal equality. Use the mixed weights and rectangular projections on $01,02,12$ in alternating order through the smaller degree.
* Take the two- and three-pair moves of (1) in donor, destination, order and test position order. Include the three self-square upper bounds in position order. Their sorted triples are $(9,9,12),(10,10,10),(8,11,11)$, using [W], [B] and the first row of [P] respectively.
* Keep the self weights, last self projections, square projection Grams, compressed order-two and full order-four and order-six Grams, centered joint Grams and trace sandwiches of [P]. Use all one-pair transfers (1). The higher multiplication bounds use $j_i+3\le14$ and [L].
* Insert one case row as specified below. Finish with the uncentered mean sandwich at $H$ and the cubic comparison from (2) with $p_*=\sum_i\binom{j_i}2/(3\binom{30}2)$ [W].

The six records in $\mathcal R$ use, in order,
$$
 V_0-63,\qquad V_1-69,\qquad V_2-75,\qquad V-62,\qquad R-115,\qquad (8).
$$
The first five are separate contradiction tests. Each excludes nonnegativity of its case row without using any of the other four hypotheses. The last therefore has all five bounds available.

For each record $[D',J',Y']$, multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'$. The first five prices are unrestricted. The remaining prices are lower triangles with off-diagonal terms counted twice. In both calculations each record has 927 prices, 250 positive definite blocks with 433 positive pivots, and 122 vanishing coefficients including the constant. All terms after the equations are nonnegative in the case being tested, with a strictly positive price on one. The resulting contradictions exclude a nonpaired maximum, completing the proof.

## Reproduction

Keep **all60.json.gz** compressed and leave the earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands verify all records in raw traces and transfer coordinates. They include the next two scalar tests. The last two commands test coverage, spectra, negative controls and the common identity in small complex examples. NumPy is needed for the last command. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall60.py
python3 -B replayall60.py
python3 -B verifymean60.py
python3 -B replaymean60.py
python3 -B checkall60.py
python3 -B checkcommon60.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B8] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
* [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/balanced60.pdf).
* [W] [Every even cut of 36 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/cuts36.pdf), [#8741](https://github.com/OpenRSI-Foundation/physics-commons/issues/8741).
* [P] [The 0.8 percent estimate and the sharp (8,11,11) case](https://github.com/DelicateNorman/pc-90157/blob/faedc8e2fba8df58845ae3d1f4d9d673a28c45ba/cuts38.pdf), [#8765](https://github.com/OpenRSI-Foundation/physics-commons/issues/8765).
