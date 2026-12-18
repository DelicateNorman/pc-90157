---
title: "Yang pairing for 32 fermions from 3,200 orbitals onward"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge1600$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

The new part is $1600\le m<3600$, adding 2000 even dimensions to [F]. We prove the closed interval $1600\le m\le3600$ below, overlapping [F] at the right endpoint. With the two other ranges in [T], the all-cut result for 32 particles leaves $28\le m\le55$ and $70\le m\le1599$ open. This is a partial result for [Q].

# The maximum and its spectrum

Use [T, Comparing cuts at the same dimension] at a fixed $1600\le m\le3600$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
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
To justify (1) on the present interval, use the degree-32 excess calculation of [T] with $x=5$. Recheck all its scalar hypotheses, including the nonpairing caps of [A] with $\sigma=1-11/(2m)$ and $\eta_2=1-14/m$. In particular the complementary test III uses $J=16(16-d)/15$ and $L=m(16(m-15)/m-1+\eta_2^2)/d$. Verify $L>4J$, $LJ<256$ and the three signs for the quadratic in the eigenvalue count in [T]. In all 49 tests per cut the numerator and denominator of each strictly positive difference have nonnegative coefficients with positive constant on substituting $m=1600+x$. The test of $d>15$ replaces the earlier lower bound on $d$.


# A centered estimate in finite dimension

Put $\Delta=P-512/m=\|\rho-(16/m)I\|_{\rm HS}^2$. The claim needed at a nonpaired maximum is, for every $0\le v\le y$,
$$
 \operatorname{Tr}[(D-vI)^2(D-yI)]\le(d-v)^2(d-y)+300\Delta. \tag{2}
$$
For this estimate we use only (1), the choice of $d$ and the specified dimensions. Unlike [F], we retain the finite pair count on **both** the even and odd particle spaces, and bound the cost of the first step using the centered one-body matrix.

Throughout the recursion take $m_0\le m\le M$ for consecutive endpoints
$$
 1600,\ 1720,\ 1880,\ 2100,\ 2400,\ 2800,\ 3200,\ 3600 .
$$
Write $d_0=d(m_0),\ d_1=d(M)$ with $d(m)$ as above, and $\mu=16/m_0$. For orthonormal two-particle eigenmodes $g_j$ in descending order recall [T, F]
$$
 \lambda_j R_1(g_j)\preceq\rho,\qquad \sum_j\lambda_j R_1(g_j)=31\rho,\qquad
 \operatorname{Tr}\rho R_1(g_1)\le2(16-\lambda_1)/15. \tag{3}
$$
For the last inequality write $u=\operatorname{Tr}\rho R_1(g_1)/2$. In canonical pair coordinates each output of multiplication by $g_1$ contains at most 17 whole pairs. Cauchy bounds the squared norm by $17(1-u)$ since an empty pair has indicator at most one minus half its occupation. The commutator gives that norm squared as $\lambda_1+1-2u$.

## Keeping the number of available pairs

Take weights $0\le w_j\le z\le1$ with $w_j\le a\le z$ for $j>1$. Put $L_j=\sqrt{w_j}\,\iota_{g_j}$ (adjoint removal with this weight) and $E=\sum_j w_jR_1(g_j)$. As in [T], for a $b$-form $V$, $b=31,32$, let $V_I$ be the result of applying the ordered word $I$ in the $L_j$ and set
$$
 T_i=\sum_{|I|=i}\|V_I\|^2,\quad
 E_i=\sum_{|I|=i}\langle V_I,\Gamma(E)V_I\rangle,\quad
 C_i=\sum_{|I|=i-1,j} w_j\|L_jV_I\|^2 ,
$$
where $\Gamma$ sums the one-body action on the particles. For $1\le i\le\lfloor b/2\rfloor$ put
$$
 h_i=1-\frac{2(i+1)}{i(M-15+i)}.
$$
Then
$$
 \begin{aligned}
 T_i^2&\le T_{i-1}(C_i+h_iT_{i+1}+E_i/i),\\
 C_i&\le\min\{zT_i,\ aT_i+(z-a)\lfloor(b-2i+2)/2\rfloor T_{i-1}\}.
 \end{aligned} \tag{4}
$$
For the second inequality separate the first mode as in [F]: the squared removal norm for a unit two-form is at most half the input degree rounded down.

For the first inequality use [T, (A)] before discarding the Gaussian expectation. With $G_j$ the skew matrix of $\sqrt{w_j}g_j$ put
$$
 D_i'=\sum_{|I|=i-1,j,k}
 \langle L_j V_I,\Gamma(G_kG_j^*)L_k V_I\rangle .
$$
Cauchy and commuting removals past adjoints give $T_i^2\le T_{i-1}(C_i+T_{i+1}-D_i')$. For $u=\sum_j z_j\sqrt{w_j}g_j$ with independent standard complex Gaussian $z_j$ and $L=\iota_u$, matching indices gives
$$
 \mathbb E\|L^{i+1}V\|^2=(i+1)!\,T_{i+1},\qquad
 \mathbb E\langle L^iV,\Gamma(R_1(u))L^iV\rangle=i!(E_i+iD_i').
$$
The marked pair in the one-body matrix either matches internally or matches into both removal words, with multiplicities $i!$ and $i^2(i-1)!$.

If $b-2i\ge2$, each output of the next removal touches at least $\lceil(b-2i-2)/2\rceil=15-i$ pairs in canonical coordinates for $u$, for either value of $b$. Thus at most $M-15+i$ whole pairs can be restored. Cauchy on each output bounds $\|L^{i+1}V\|^2$ by $(M-15+i)/2$ times the one-body expectation on $L^iV$: each squared coefficient on a whole pair counts twice there [S]. This is automatic if the next removal vanishes. Taking expectations yields
$E_i+iD_i'\ge2(i+1)T_{i+1}/(M-15+i)$, proving (4).

## The two recursions

Take $\gamma(l)$ bounding $\Gamma(E)$ on degree $l$. Start at $B_{16}=0$ and descend for $i=15,\ldots,1$:
$$
 b_i=h_i B_{i+1}+\gamma(31-2i)/i,\quad
 B_i=\min\left(z+b_i,\frac{a+b_i+\sqrt{(a+b_i)^2+4(z-a)(16-i)}}{2}\right).
$$
On degree 31, $T_i\le B_iT_{i-1}$ by induction in (4), solving the two quadratic inequalities. A zero mass propagates. On $Z$, commuting one-orbital removals through the words and summing with the eigenvalues of $E$ in its eigenbasis gives $E_i\le B_i E_{i-1}$ [T].

Assume $T_1(Z)>t_1>0$. Take $Q$ bounding **the ratio** $E_0/T_1=\operatorname{Tr}(E\rho)/T_1$ under this assumption. For $i=1,\ldots,16$ set
$$
 \begin{aligned}
 q_1&=\min(\gamma(30),B_1Q),\\
 q_i&=\min(\gamma(32-2i),B_iq_{i-1}/t_i)\qquad(i\ge2),\\
 t_{i+1}&=\big[t_i-\min(z,a+(z-a)(17-i)/t_i)-q_i/i\big]/h_i .
 \end{aligned} \tag{5}
$$
As long as the $t_i$ are positive we get $T_i/T_{i-1}\ge t_i$ and $E_i/T_i\le q_i$ successively, using $T_0=1$ and dividing (4) by $T_{i-1}T_i$. Hence $t_{17}>0$ contradicts $T_{17}=0$ if every preceding step is positive.

## Low purity

For $P\le4/5$, give unit weights to the $s$ modes above $y$, zero to the others. We show $\sum(\lambda_j-y)_+\le d-y$. If this fails then $2\le s\le183$ by (1) and $\operatorname{Tr}D=496$, and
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
 c=\min(31/y,\,1/d_0+(s-1)/y),\qquad P_+=4/5,\qquad Q=cP_+/t_1 .
$$
Then $E\preceq c\rho$ by (3), and we take
$$
 \gamma(l)=\min\{cl,\ c\sqrt{lP_+},\ l[g(d_0)+(s-1)g(y)]\}.
$$
The first two bounds follow by summing the largest $l$ eigenvalues of $c\rho$ using the occupation cap one or Cauchy. The last uses $R_1(g_j)\preceq g(\lambda_j)I$ for $\lambda_j>1$ by [B, One eigenvector]. The positive recursion below gives a contradiction. The excess bound implies (2) since positive terms have squared factors at most $(d-v)^2$.

## High purity

For $P\ge4/5$, fix a closed box $L\le\lambda_1\le U$ and $p\le\Delta\le p'$ in the subdivision below. Write
$$
 H=d(d-y),\quad H_i=d_i(d_i-y)\quad(i=0,1),\quad
 w_j=\lambda_j(\lambda_j-y)_+/H,\quad t_1=d_0+300p/H_1.
$$
We prove $T_1\le t_1$. Indeed this suffices:
$$
 \sum_j\lambda_j^2(\lambda_j-y)_+=H T_1\le d^2(d-y)+300\Delta .
$$
For $\lambda_j>y$ multiply the upper bound by $(1-v/d)^2$, since $(1-v/\lambda_j)^2\le(1-v/d)^2\le1$. Dropping the nonpositive contributions proves (2).

Put $V(t)=t(t-y)_+/H_0$ and use
$$
 z=\min(1,V(U)),\qquad a=V(\min(U,(d_1+5)/2,d_1+5-L)).
$$
These follow from $\lambda_1\le d$ and $\lambda_1+\lambda_2\le d+5$ by (1). Every box has $0<a\le z$ since its bound on $\lambda_2$ lies between 5 and $(d_1+5)/2<d_0$ and does not exceed $U$. With $P_+=p'+512/m_0$, take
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

Suppose $T_1>t_1$ and set $q=E_0/T_1$. Start with $Q=cP_+/t_1$. When $L>5$ also minimize with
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

## Exact cover and rounding

For $S=10^9$ use $(1+\lfloor S\sqrt x\rfloor)/S$ to bound each numerical square root from above. Round $\gamma,B_i,q_i$ and the high-purity bounds $Q$ upwards to multiples of $1/S$, $t_{i+1}$ downwards, and start with exact $t_1$. The upper recursions increase with the cost bounds and decrease with positive denominator bounds. Formula (5) increases with $t_i$ and decreases with $q_i$. The maximization for (6) increases with $Q$, including across the branch change.

For low purity try each $s=2,\ldots,183$ in each of the seven ranges. At high purity start with consecutive endpoints $0,14,31/2,d_1$ for $\lambda_1$ and $[4/5-512/m_0,32]$ for $\Delta$. This covers all possibilities by (1) and the purity bounds. Accept a box only if all sixteen steps in (5) give positive values. Otherwise bisect $[L,U]$ when $L>5$, $U-L>1/1000$ and $U-L>p'-p$; in all other cases bisect $[p,p']$. Recheck each split, both children and every leaf.

Here are the numbers of accepted high-purity boxes and the minimum $S t_{17}$ in the two cases, with 182 low-purity counts in every row.
$$
 \begin{array}{cc|r|rr}
 m_0&M&\text{boxes}&\text{low minimum}&\text{high minimum}\\\hline
 1600&1720&129&1759665303&8855123\\
 1720&1880&114&1749763477&6103773\\
 1880&2100&104&1738757224&5946220\\
 2100&2400&93&1727893543&2004917\\
 2400&2800&80&1718194536&6294101\\
 2800&3200&72&1715351410&4506667\\
 3200&3600&65&1712652139&28739356
 \end{array}
$$

This completes (2). A separate verification uses Young's inequality in (6) instead of iterating. For each $\theta=j/64$, $j=1,\ldots,32$, we may also take
$$
 Q=\frac{A+\max(0,p'c/(4\theta)-B)/t_1}{1-\theta}
$$
since $\sqrt{p'cq}\,u\le\theta q+p'cu^2/(4\theta)$. This check uses different boxes and all earlier restarts in (5): normalize masses by the first mass, multiply the ratio lower bounds from step two, and for the cost use the minimum over earlier bounds propagated by products of the $B_i$. This is valid because each restart costs at most its local $\gamma$ times the actual mass; dividing by the later mass uses only lower bounds for the intervening ratios.

# Exact polynomial argument

Apply [T, Positive combinations: Unbounded interval] with the above $d$ and the same centered cubic row, the right side of (2) minus the left with $v=240/[m(m-1)]$. In the notation there $P-512/m=T_1(2,2)-2(m-16)^2/m$ by complementation of the one-body matrix. Here $T_1(2,2)$ denotes the self trace, not a word mass.

Use all five steps and row order of that section, including the two one-pair moves between the first two positions. The common denominator is checked positive by translation at 1600. The five lines in **window32a.json.gz** ($r=4,5,6$) and **window32b.json.gz** ($r=7,8$) give $[r,Y]$ with integer polynomials in increasing powers of $m$. The first five multipliers are unrestricted. For each subsequent block read the lower triangle by rows, reflect and pair by trace (off-diagonal entries count twice).

Clear the denominator and check polynomial cancellation identically, coordinate by coordinate. For each multiplier block $B$ after the equations, put $D'=\max_{i,j}\deg B_{ij}$ and test every coefficient matrix through degree $D'$ of
$$
 (1+x)^{D'}B\left(\frac{1600+3600x}{1+x}\right)
$$
for positive definiteness by integer elimination. This proves strict positivity on the closed interval: take $x\ge0$ and use the coefficient of $x^{D'}$ at the right endpoint.

$$
\begin{array}{c|rrrrr}
 r&|Y|&\max\deg Y&\text{blocks}&\text{identities}&\text{sign matrices}\\\hline
 4&241&235&102&92&21875\\
 5&255&263&114&97&27836\\
 6&263&244&120&100&27243\\
 7&271&313&126&102&37538\\
 8&278&281&131&104&35098
\end{array}
$$

The row proofs in [T] give nonnegative terms, with the constant row contributing strictly positively. This contradicts the identity. Since a ratio larger than one could only be attained by a nonpaired triple, the largest ratio is one. The paired trial gives this at every cut. Thus every tested cut qualifies for the same argument, excluding all nonpaired maximizers at each. Every maximizing state supplies a last position via complementation, and the trial gives sufficiency.

# Reproduction

Use Python 3.10 or later with assertions, python-flint and preferably gmpy2. Leave both data files compressed and keep the earlier programs for imports. Run in the repository root:

~~~sh
python3 -B verifywindow32.py
python3 -B replaywindow32.py
python3 -B checkwindow32.py
python3 -B checkfinite32.py
~~~

The first program uses **windowmoment32.py** and checks all polynomial identities symbolically in the raw traces of **v32spec.py**. The second uses **replaywindowmoment32.py** with $10^{11}$ in place of $10^9$, ten ranges of $m$ and the Young bounds. Its minima at scale $10^{11}$ are 171463126709 for 1820 low-purity counts and 110256926 for 1284 high-purity boxes. It checks all coefficient matrices using homogeneous Horner at the reversed endpoints, with elimination from the other corner. It reconstructs the identities in transfers and complementary cubics via **r32spec.py** at $1600,1605,\ldots,3600$ and $1601,1719,2262,3599$. These 405 nodes per cut and 200475 transfer coordinates give a cross-check; positivity is not inferred by sampling.

The controls test the paired values with both ordinary and strict caps, the scalar hypotheses before squaring and all possible counts above five at sample dimensions. They reject 190 corrupted polynomial tests and 12 incorrect ranges, counts or partitions. An internal sign test multiplies **all** multipliers by $(m-2262)^2-2$, preserving the identities and both endpoint signs.

The last program checks sharpness of the finite factor in (4) at $M=m$. Take one unnormalized mode equal to the sum of $k$ canonical pairs, with $k=m$ in degree 32 and $k=m-1$ in degree 31. Take the sum of all determinants of $r=\lfloor b/2\rfloor$ of these pairs, with one additional fixed single for odd degree. After $i$ removals the mass is
$\binom{k}{r-i}\prod_{j=1}^i(k-r+j)^2$,
$C_i=kT_i$, and $E_i=2(r-i)T_i$. This gives equality in the first inequality of (4), which is homogeneous in the single mode. There are 341 step checks; at all 319 steps with $T_{i+1}>0$, decreasing the available count by one fails. Further tests use 154 active paired subsets for the centered trace calculation and 165 normalizations for the trial value.

An earlier fit on an unbounded interval passed several samples but failed at $m=2262$. We instead fitted on the finite interval, using a quadratic in a rescaled reciprocal dimension for the free variables and pivoting near the geometric midpoint. The resulting multipliers have much higher degree after exact elimination. The search and its floating point tolerances are not needed in the proof.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [F] [The preceding half-line and leading-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/front32.pdf).

* [S] [Simultaneous removals and Gaussian matching](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/spectrum.pdf).

* [B] [The eigenvector estimate](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/close56.pdf).
