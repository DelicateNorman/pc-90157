---
title: "Yang pairing for every even cut in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication on $\mathbb C^{56}$, orthonormal increasing determinants and inner product linear in the second entry. Write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ at $|I|=h, |I|+|J|=\deg Z$ and $R_h(Z)=Z[h]Z[h]^*$. Thus a unit $2n$-form has reduction of trace $\binom{2n}h$ [Q].

**Theorem.** For every $1\le k<n<28$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2k}(Z))
 =\binom nk\binom{28-n+k}k\bigg/\binom{28}k .
$$
The maximum is over arbitrary complex $2n$-forms. The new cases are
$$
\begin{array}{rr|r|r}
2n &2k & \operatorname{Tr}R_{2k} & \text{maximum}\\\hline
36&18&9075135300&1570426/2415\\
38&18,20&33578000610&1570426/2415
\end{array}
$$
In these cases equality holds exactly for the normalized pairing powers $P_n=\omega^n/(n!\sqrt{\binom{28}n})$ up to phase and basis, with $\omega=\sum_{a=1}^{28}e_{2a-1}e_{2a}$. The result is for fixed dimension. See [F] for leading asymptotics.

## Remaining triple

Use signed conjugate complementation defined by $\langle *U,V\rangle=[UV]$ for the coefficient of a fixed unit volume. Norming the split against two independent inputs and taking $*Z$ in the remaining position gives the maximum $F_j$ of $|[A_0A_1A_2]|^2$ on unit inputs of half-degrees $j=(k,n-k,28-n)$. The paired trial gives
$$
 f(j)=\frac{\prod_i(28-j_i)!}{28!\prod_i j_i!}
$$
by counting. Symmetry allows sorting $j$. If $\max j_i\ge11$, the other two entries sum to at most 17 so [L,D] apply. If the largest entry is 10 we have $(8,10,10)$ from [T] or
$$
 j=(9,9,10),\quad f=f(j)=1570426/2415,\qquad F=F_j\ge f .
$$
These exhaust the triples. For the rest of the proof take this last $j$.

Suppose some maximizing triple is not simultaneously paired up to phases. As in [B,T] keep the last position fixed and polarize the symmetric product in the first two, using $4AB=(A+B)^2-(A-B)^2$ and the parallelogram identity. This gives a diagonal maximum $X,X,Y$ with positive volume $\sqrt F$. It is still nonpaired. Indeed if one position is paired the other two are forced onto the paired lines in that frame. The primitive pairing factors after division by $\sqrt f$ for remaining half-degrees $i,h$ are $\sqrt{\binom il\binom hl/(\binom{28-i}l\binom{28-h}l)}$ at level $l$, strictly less than one above level zero [I,B]. In particular $X$ cannot be paired. Excluding this diagonal maximum suffices also for the equality cases since each maximizing state extends to a maximizing triple and complementation preserves the paired lines.

Norming is valid under independent variations. By orbital variation as in [A] we have
$$
 X^2=\sqrt F\,*Y,\quad XY=\sqrt F\,*X,\quad
 2\rho+\rho_Y=I,\quad \rho=R_1(X),\quad \rho_Y=R_1(Y).
$$
Put $B=R_2(X),\ U=(2B+R_2(Y))/3$ and $\Delta=\operatorname{Tr}(\rho-9I/28)^2$. The proof uses the mean spectrum and a new constraint relating the second and third reductions. All decimals are exact.

# Spectral estimates

Use **all56.json.gz** in the order $[\mathcal T,\mathcal B,W_*,\mathcal R]$. The first three entries have the meanings of [D]. The last contains three terminal records. Throughout, a move of $q=1,2,3$ pairs from any slot $a$ to another slot $c$ uses
$$
 R_{2q}(A_a)\preceq [f(j')/f] R_{2q}(*A_c),\qquad j'=j+q(e_c-e_a).
$$
For permutations the ratio is one by symmetry. Every other destination is covered by [L,D,T], so the comparison follows as in [T]. In particular the one-pair moves between the short positions require [T].

Use the caps and simultaneous overlap proof [S,I] as in [D] at $\sigma=.526315791,\ \eta=(.547,.547,.515),\ P=.345$. The six entries of $W_*$ pass cases II, II, II, III, III, III of [S, (4)]. Tree $\mathcal T$ has 72 null leaves and 634 quadratic tests. The sum of the three squared paired overlaps is at most $P$ in every common frame.

We also use $|\langle P_9,X\rangle|<.39$ everywhere. Here are the substitutions in [B, A cap on each repeated input]. At a frame maximizing the squared overlap $p_0<1$, make the coefficient nonnegative and let $t$ be the fraction of the remaining mass at level one. For $\lambda=\sqrt{F/f}$, $q=\langle P_{10},Y\rangle$, set
$$
 b=(1-t)\frac{36}{171}-t\frac9{19},\qquad
 c=t\frac9{19}\frac{10}{18}+(1-t)\frac{36}{171}\frac{45}{153}.
$$
Testing the paired lines gives $\lambda\operatorname{Re}q\le p_0+(1-p_0)b$ and $p_0|\lambda-q|^2\le c(1-p_0)(1-|q|^2)$. These use the negative sign at the stationary first level and Cauchy with squared factors respectively. If $p_0\ge p_*=.39^2$, the reduction of [B] applies since $3p_*>(1-p_*)5/19$. It requires $p_*(1-b)(1-c)\le c(1+b)$. The quadratic difference has positive global minimum $7091124039/2601781150000$.

## The mean bound

We prove, for the eigenvalues of $U$,
$$
 \max_i y_i < H=\frac{550}{84}-.620=\frac{3112}{525},\qquad
 \sum_i(y_i-x)_+\le H-x,\quad x=1.1 . \tag{1}
$$
Use [D, Active spaces and Checking the four bounds] with the changes below. The direction test uses $\tau=1-2/(29-9)=.9$ and $G(t)=(1/3+\tau t)/(1/2-t+(3/2+3\tau)t^2)$. If the leading eigenvalue were $y\ge H$, the decreasing canonical coefficients of its unit mode times $\sqrt y$ would be bounded by $\sqrt{HG(H)}$ since $G,tG$ decrease above $x$.

For $n'=28-d$ let $\omega_{n'}$ be the first $n'$ coordinate pairs summed in this frame. The squared prefix sum is bounded by $\langle\omega_{n'},U\omega_{n'}\rangle$. In entry $d$ of $\mathcal B$ use the following.

* For $d=0,5,6$ take the prefix comparison of [T], using **all** twelve moves of orders one and two. Order by $q$, then donor, then destination, all increasing. Divide the 22 prices by $10^9$.
* For $d=1,2,3,4$ use the norming tests [D, (3)] including the same outside and primitive factors. Use the interval tree, splitting grid and upper rounding of [D]. Take the four caps $156.32,151.98,144.85,135.46$ for the unnormalized quadratic forms in that order. At each leaf divide the prices by $10^{11}$. After the four free mass prices insert free prices on the differences of squared component norms in slots 0 minus 1, in the component order of slot 0. These vanish since the inputs are equal. Then use the six overlap and twelve move prices of the previous bullet. At $d=2$ only, replace $\eta$ in the individual prefix charges by $(.39,.39,.515)$. Use no four-orbital covariance row. Append the three interval prices per tested component as in [D].
* At both $d=2,3$ finish with the 40 prices of [D, (6)] and its product bounds. Use the same nine products in the same order and tangent points $P/3,2P/5,9P/20,P/2$. Explicitly the paired coefficients in [D] use $\beta_{iw}=\binom{n'}{j_i-w/2}/\binom{28}{j_i}$. Test at outside count $2d-2$ in place of four. Indeed the two leading products in this equation have counts $(0,2)$ and $(2,0)$ in either case. They again have the same sign. The scalar disk projection in [D, (4)] uses only the constant and linear coefficients, so applies unchanged. The ratio $c_{is}/c_{it}$ becomes $(n'+1-j_t)/(n'+1-j_s)$ by dividing the multinomials. This gives [D, (6)] with these substitutions even when the tested count itself is two.

The positive vector test and independent Schur elimination of [D] give the following counts.
$$
\begin{array}{c|rrrr}
 d&\text{components}&\text{couplings}&\text{leaves}&\text{pivots}\\\hline
1&87&223&4&348\\
2&137&554&10&1370\\
3&181&996&11&1991\\
4&219&1522&1&219
\end{array}
$$
There are also 559 component checks in the other three entries. Both concave majorants of [D] have squared increments summing to less than $H-.00139$. This contradicts $y\ge H$ by summation by parts and Cauchy.

For $s\ge2$ modes above $x$ of sum $T\ge H+(s-1)x$ and $J=T+s/3$, apply [A, (2)] as in [T]:
$$
 3T^2/28+3J^2/56\le T+s/9+s(T+J)/28+(C_s-s^2/28)/4 .
$$
Use $C_2=3(.073)+.318$ and $C_s=.318s^2$ otherwise as $G(x)<.318$ and $G((H+x)/2)<.073$. At $s=2,T=H+x$ the difference left minus right is $1948087/30870000$ with derivative $11637/9800$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay checks every count with the sharper [C] estimate. This proves (1). It gives the cubic comparison of [A] with $p=117/1134$.

# A bound on a contracted square

Use $\mathcal C T=\sum_i\iota_{e_i}T L_{e_i}$, $\mathcal D T=\sum_i L_{e_i}T\iota_{e_i}$ on maps between exterior powers, where $L$ is left multiplication and $\iota=L^*$. These maps are Hilbert--Schmidt adjoints. Write $\Gamma_j$ for the action summed over the $j$ orbitals. Let
$$
 h=1/8,\qquad B'=B-hI,\quad V=\operatorname{Tr}[(B')^2],\quad
 R=\operatorname{Tr}[(B')^2(KI-B)],\qquad K=6.07 .
$$
The move from 0 to 2 gives $1.1 B\preceq R_2(*Y)\preceq I+R_2(Y)$, hence $B\preceq(3H+1)I/3.1\preceq KI$. We will handle $V\ge V_*=48.4$ and $R\ge R_*=86.5$ separately in the terminal comparison. For now assume $V\le V_*,R\le R_*$. Put $C_B=\mathcal C((B')^2)$. The following estimate keeps the contribution of small eigenvalues under control using the one-body matrix:
$$
 \operatorname{Tr} C_B^2\le483+750\Delta . \tag{2}
$$

For an orthonormal eigenbasis of $B$ let $u_i$ denote the eigenvalues, $\rho_i$ the one-body matrices of the unit eigenvectors. Then $\operatorname{Tr}\rho_i=2$ and with $w_i=(u_i-h)^2$,
$$
 C_B=\sum_i w_i\rho_i,\quad \sum_i u_i\rho_i=17\rho,\quad
 \sum_i\rho_i=55I.
$$
For $u=u_i\ge s_0=.75$ the single-mode direction estimate [O] gives
$$
 \rho_i\preceq g(u)I,\qquad g(u)=\frac{5+9u}{38u^2-20u+10}.
$$
Indeed in a canonical pair let $p'$ be the mean occupation of the two orbitals in $X$, so $p'\le1/2$. The squared canonical coefficient is at most
$$
 \frac{(p'+.9u)p'(1-p')}{u^2(.9+.1p')-(2u-1)(p')^2}
$$
with at most $28+1-9=20$ ways to restore a pair. For clarity, writing the unit eigenvector as $rP+v$ at one pair and $Z=\iota_P X$, we have $\|Z\|^2\le p'$ and the part of $X$ empty there has squared norm $\le1-p'$. Thus $(u-p')^2 r^2/(1-p')\le\|vZ\|^2\le p'(1-r^2)+.9(u-u^2r^2/p')$ by the commutator and restoration count of [E]. If $p'=0$ then $r=0$. The fraction increases up to $1/2$ because $(p'+.9u)/(.9+.1p')$ and $p'(1-p')$ increase and the denominator correction after dividing by $.9+.1p'$ is decreasing. The denominator is positive since $.9u^2>(2u-1)/4$. Substitution gives $g$.

Set $z(u)=0$ up to $s_0$, otherwise $z(u)=u(u-s_0)/(u-h)^2$. Write $z_i=z(u_i)$ and $C_0=\sum_i(1-z_i)w_i\rho_i$. The low weights are bounded by $u/2+1/64$, so
$$
 0\preceq C_0\preceq (17/2)\rho+(55/64)I .
$$
Pair with $C_0$, center $\rho$ and bound the cross term by
$\operatorname{Tr} C_0^2/40+10(17/2)^2\Delta$. After moving the first term back this gives
$$
 \operatorname{Tr} C_0^2\le L\operatorname{Tr} C_0+750\Delta,\qquad L=3.69.
$$

For $0\le u\le v\le K$ put $a=.0528,b=.006,c=.009$. We use the scalar bound
$$
 g(v)[1-(1-z(u))(1-z(v))]+\frac{L}{2V_*}(2-z(u)-z(v))
 \le a+b(2K-u-v)+c(K-u)(K-v). \tag{3}
$$
The first term is taken as zero when $v\le s_0$. Raising arguments below $s_0$ to $s_0$ suffices since the right side decreases. The direct check starts with $[s_0,K]^2$ and bisects both axes where necessary. On a rectangle use the upper endpoints in the right side and the square bracket, the lower endpoints in the remaining terms, first restricting the upper endpoint of $u$ and lower endpoint of $v$ by $u\le v$. Here $z$ increases and $g$ decreases. All 330 visited nonempty boxes pass or split by depth nine. The replay instead puts $v=s_0+(K-s_0)x$, $u=s_0+(v-s_0)y$ on the unit square, clears the positive denominators and checks positive Bernstein coefficients on 12 subrectangles.

In $\operatorname{Tr}(C_B^2-C_0^2)$ use $\operatorname{Tr}(\rho_i\rho_j)\le2g(\max(u_i,u_j))$ whenever the weight is nonzero. Summing (3) with weights $2w_iw_j$ absorbs $(V/V_*)L\operatorname{Tr}C_0$. Bound the leftover using $\operatorname{Tr}C_0\le2V$. Thus
$$
 \operatorname{Tr} C_B^2-750\Delta
 \le 2\big[aV^2+2bVR+cR^2+LV(1-V/V_*)\big]\le483.
$$
The bracket increases up to both upper endpoints since $2aV_*>L$. This proves (2).

# Lifting the error of the two removal maps

On degree $r=2,3$ use the maps
$$
 W_r g=gX,\quad N_r(S,T)g=\frac{(-1)^r}{\sqrt F}*((\iota_g S)T),
 \quad M_r=\tfrac12\big(N_r(X,Y)+N_r(Y,X)\big).
$$
The unequal degrees are essential here. By norming, $W_r^*N_r(S,T)=R_r(S)$ for the indicated inputs. Indeed test against $vX$ and move $v$ past $(\iota_g S)T$ in the bracket, cancelling the sign. Put
$$
 a_0=.221,\quad b_0=.147,\quad Z=a_0 I+b_0B,\quad
 E=M_2-W_2 Z,\quad \epsilon=\|E\|_{\rm HS}^2 .
$$
Let $A,A_Y$ be the orthogonal projections of $R_3(X),R_3(Y)$ onto $\ker\mathcal C$. Set $\theta=\operatorname{Tr}A^2$, $m_3=\operatorname{Tr}(AA_Y)$ and $s=\operatorname{Tr}(A^2\mathcal D B)\ge0$. We will prove
$$
 .067\theta+m_3\le63\epsilon+21+81\Delta . \tag{4}
$$

By the product rule,
$$
 \mathcal D M_2=2M_3+\tfrac12 W_3 .
$$
Indeed on $e_i e_j e_k$ take the cyclic sum of contractions by $e_k$ of $X_{ij}Y+Y_{ij}X$, with subscripts denoting removals. The pure terms $X_{ijk}Y+Y_{ijk}X$ occur three times. All mixed terms occur once, so the sum is twice the pure terms plus the removal of all three indices from $XY$. Apply $-*/(2\sqrt F)$ as in [J, (9)], using $XY=\sqrt F\,*X$. This gives the identity, including the factor on $W_3$.

Write $U_3=\mathcal D B$ and
$$
 D_3=W_3^*W_3=I-\Gamma_3(\rho)+U_3-R_3(X)
     =\mu I-\nu\Gamma_3(\rho)+\alpha U_3-A,
 \quad \nu=1-\frac{272}{52\cdot53},\quad\alpha=\frac{36}{52}.
$$
The split identity gives the first equality after $W_3^*W_3$. For the second use
$\mathcal C R_3(X)=16B$,
$\mathcal C U_3=52B+17\Gamma_2(\rho)$ and
$\mathcal C\Gamma_3(\rho)=53\Gamma_2(\rho)+18I$.
These determine the part in the image of $\mathcal D$ up to the scalar, whose value is immaterial.

Since $\mathcal D(W_2Z)=W_3\mathcal D Z$,
$$
 W_3^*\mathcal D E=R_3(X)+R_3(Y)+D_3[(1/2-3a_0)I-b_0 U_3].
$$
Pair with $A$, taking real parts. The scalar and lift terms alone are orthogonal to $A$. We obtain
$$
\begin{aligned}
 (1/2+3a_0)\theta+m_3+b_0s
 &\le \|\mathcal C(W_3 A)\|_{\rm HS}\sqrt\epsilon\\
 &\quad + b_0\alpha|\operatorname{Tr}(A U_3^2)|
 + b_0\nu|\operatorname{Tr}(A\Gamma_3(\rho) U_3)|.
\end{aligned} \tag{5}
$$

## Double contraction

We show
$$
 \|\mathcal C(W_3 A)\|_{\rm HS}^2\le34s+130\theta .
$$
We use [K, Two contractions of a primitive multiplier] with a mixed bound requiring no scalar density assumption. For any unit 19-form $T$ put $b_i=\operatorname{Tr}(R_i(X)R_i(T))$. Then $b_{16}\le560$. To verify this, [K, (2)] expresses $b_i$ as the average with common probability weights of the entries $b_i(j)$ for $j=0,\ldots,18$ determined by
$$
 \sum_{i=0}^r(-1)^i\binom{18-i}{r-i}b_i(j)
 =\binom{18-j}r\binom{19-j+r}r.
$$
This is the decomposition of $X\otimes T$ into orthogonal transfer strings, with no parity restriction. In **verifydisk56.py**, function **mixed**, take the positive integers in **nums** and **den** as numerators and common denominator of $q_i$ at $i=1,3,7,8,14,15,17$. For each $j$ the exact check gives
$$
 b_{16}(j)+\sum_i q_i b_i(j)\le 6703018141438381684896/12039113061949436112<560 .
$$
Averaging and using $b_i\ge0$ suffices. The check also computes the entries by binomial inversion.

Consequently the squared norm of the map $(z_I)\mapsto\sum_{|I|=2}z_I(\iota_{e_I}X)$ on families of three-forms is at most 560. Indeed the squared norm of its adjoint applied to $T$ is $b_{16}$ by the split Gram identity. By $\mathcal C A=0$,
$$
 \tfrac12\mathcal C^2(W_3 A)e_i
 =\sum_{|I|=2}A(e_I e_i)(\iota_{e_I}X)
$$
as in [K]. Summing in $i$ costs at most $3\cdot560\theta$ in squared norm. On maps from degree three to 21 the squared contraction and double divided contraction factors on each string starting at input degree $j=0,1,2,3$ satisfy
$$
 (3-j)(36-j)\le34+\tfrac2{35}\binom{3-j}2\binom{37-j}2 .
$$
Use $\operatorname{Tr}(A^2D_3)\le s+\theta$ and $34+6\cdot560/35=130$ to obtain the asserted estimate.

## Two products of lifts

We need
$$
 |\operatorname{Tr}(A U_3^2)|\le3\sqrt{\theta\operatorname{Tr} C_B^2},
 \qquad
 |\operatorname{Tr}(A\Gamma_3(\rho) U_3)|\le3\sqrt{\theta\Delta V}.
$$
For the first use [J, (13)] with both centered operators equal to $B'$. In detail let $Tz=\sum_i(\iota_{e_i}z)\otimes e_i$, so $T^*T=3I$ and $\mathcal D B'=T^*(B'\otimes I)T$. In the middle $TT^*$ the direct term gives a lift orthogonal to $A$. The crossed blocks $B'L_{e_j}\iota_{e_i}B'$ have total squared Hilbert--Schmidt norm $\operatorname{Tr}C_B^2$ by cyclicity. Compression costs a factor at most three. For the second put $Q=\rho-9I/28$. By the derivation rule
$$
 \Gamma_3(Q)\mathcal D B'=\mathcal D(\Gamma_2(Q)B')+T^*(B'\otimes Q)T .
$$
Only the last term survives. Centering in both products changes only scalar or lift terms.

Bound the first term of (5) by $63\epsilon+(34s+130\theta)/252$. For the other terms use the two preceding bounds, (2) and the arithmetic-geometric mean inequality with costs $.54\theta$ and $.04\theta$ respectively. With
$$
 q_1=(3b_0\alpha)^2/(4\cdot.54),\qquad q_2=(3b_0\nu)^2 V_* /(4\cdot.04)
$$
we have $483q_1<21$, $750q_1+q_2<81$. Also $34/252<b_0$ and $1/2+3a_0-130/252-.54-.04>.067$. This proves (4).

# Three exact comparisons

Use [T, Terminal comparison] at $j=(9,9,10)$ with (1) and threshold $f$. Here are the rows in order.

* Use the five norming equations, $F-f$, one, and $\operatorname{Tr}(R_{18}(A_0)R_{18}(A_1))-1=0$ by the diagonal choice. Use the three pairs of mixed transfer weights and rectangular projections as in [A].
* Include every two- and three-pair move in donor, destination, order and test position order, each increasing. Omit the self-square upper bound entirely. Take the even self weights of all inputs and the last self projections at orders 19 and 20. Use square projection Grams on positions 0 and 1 at one, all three from 2 through 18.
* Keep all three compressed order-two and full order-four and order-six tests, with [L] supplying the higher multiplication bounds. Use the three centered joint Grams and the five trace sandwiches per position. Append both one-pair sandwiches at every destination in increasing donor order.
* Insert one scalar row as below. Finish with the uncentered mean sandwich and cubic row from (1).

In $\mathcal R$ each record $[D',J',Y']$ has the scaling and triangle convention of [T]. Use the three alternative inserted rows in order
$$
 V-V_*,\quad R-R_*,\quad 63e+21+81\Delta-.067\theta-m_3.
$$
At least one applies. For the last row the square projection Grams give $\theta$ and $m_3$ at order three in positions $00$ and $02$. Use the following linear upper bound $e\ge\epsilon$. Let $G$ be the unscaled two-by-two Gram numerator in [S, (5)] at omitted slot 0, order two, $l=\binom{18}2+\binom{20}2$ and $d=\binom{38}2$. Put
$$
 e=\frac{\mathbf1^t G\mathbf1-(F-f)l^2/d}{4f}
  -\operatorname{Tr}\big[Z(B+R_2(Y))\big]
  +\operatorname{Tr}\big[Z^2 R_2(*X)\big].
$$
Indeed $G/F$ is the Gram of the two individual removal maps, whose inner products with $W_2$ sum to $l$. Projecting their sum off $W_2$ gives $\mathbf1^t G\mathbf1\ge F l^2/d$. Since $F\ge f$, the first term dominates $\|M_2\|_{\rm HS}^2$. The remaining terms are the exact cross and square terms. The use of $B$ in $Z$ and $R_2(X)$ in the cross term refers to position 0, equal to position 1.

Multiply entries of $Y'$ outside the zero-based list $J'$ by $D'$. The first five multipliers are unrestricted. The rest are positive definite blocks, given by lower triangles with off-diagonals counted twice. Both checks verify for each record 913 entries, 240 positive definite blocks, 421 positive pivots and 118 zero coefficients including the constant. The multiplier on one is strictly positive, a contradiction in every case. This proves the theorem.

## Reproduction

Keep the earlier modules in place and leave the certificate compressed. Use Python 3.10+ with assertions enabled. The first two programs verify the records in raw traces and transfer coordinates respectively. They also call the scalar checks, which can be run separately as shown. The last two are controls. The last uses NumPy and the transfer replay can use gmpy2 for speed.

~~~sh
python3 -B verifyall56.py
python3 -B replayall56.py
python3 -B verifydisk56.py
python3 -B replaydisk56.py
python3 -B checkall56.py
python3 -B checkmaps56.py
~~~

\newpage

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488) and [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/edges30.pdf).
* [P] [One-percent comparison at (8,9,11)](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/percent56.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/sharp56.pdf).
* [T] [Half-degrees (8,10,10)](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/twenty56.pdf).
* [O] [Single-mode bounds](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/blend32.pdf).
* [J] [Lifted errors in the balanced case](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/balanced54.pdf).
* [K] [Double contractions and mixed trace bounds](https://github.com/DelicateNorman/pc-90157/blob/224d0a4b20ed5b87f563047b904db6e8aad9409f/balanced66.pdf).
