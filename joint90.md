---
title: "Yang pairing for every even cut of 32 fermions from 90 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

Let $Z$ be a complex unit 32-form on $2m$ orbitals, with the increasing determinants orthonormal. Use ordinary wedges, abbreviated by juxtaposition. For a $p$-form $V$ define $V[h]_{I,J}=\langle e_Ie_J,V\rangle$ for $|I|=h$, $|J|=p-h$, and $R_h(V)=V[h]V[h]^*$. The inner product is linear in the second slot. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For $m\ge45$ and $1\le r\le15$,
$$
 \lambda_{\max}(R_{2r}(Z))\le
 \binom{16}r\binom{m-16+r}r\bigg/\binom mr.
$$
Equality holds exactly for the unit normalization of $\omega^{16}$ up to phase and orbital unitaries, where $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$. There is no restriction on the competing states.

The new case is **$m=45$, $r=8$**, the middle cut in 90 orbitals. For $m\ge46$ use [K]; for the other cuts at $m=45$ use [U] and transposition. The remaining gaps in this series for 32 particles are the 14/18 split in 56–78 orbitals and the 16/16 split in 56–88 orbitals, even dimensions only [V]. This is a partial result on the general conjecture.

There are three main changes to the earlier proof. Near a maximizing pairing frame we use the level-one sine estimate inside the overlap exclusion itself. In the estimate of a pair eigenmode we keep a joint constraint on the sums of its first 40 and first 41 or 42 coefficients. Finally we use a weighted fourth moment to improve the correction for the one-body density in the spectral comparison. We give exact checks of the finite inequalities, with two reconstructions of the certificate system.

# Norming and the repeated input

Henceforth $m=45$. Use the signed conjugate complement $*$, the volume coefficient $[\,\cdot\,]$, $j=(8,8,29)$ and
$$
 F=\max_{\|A_i\|=1}|[A_0 A_1 A_2]|^2,\qquad
 f=\frac{\prod_i(45-j_i)!}{45!\prod_i j_i!}=
 \binom{16}8\binom{37}8\bigg/\binom{45}8 .
$$
The input degrees are $2j_i$. For fixed $A_2$ the maximum equals the squared top singular value of the middle split of $Z=*A_2$ [S]. Paired $Z$ gives $f$ by the paired split spectrum [S]. Suppose a nonpaired $Z$ is a maximizer. At this fixed $Z$ one can choose **$A_0=A_1$**. Indeed for the symmetric bilinear form $B(X,Y)=[XY A_2]$, polarize as $4B(X,Y)=B(X+Y,X+Y)-B(X-Y,X-Y)$ and use $\|X+Y\|^2+\|X-Y\|^2=4$ for unit inputs. The diagonal maximum therefore attains the bilinear maximum. This argument selects a triple without changing the maximizing state.

Make the volume $\lambda\sqrt f>0$, so $\lambda\ge1$. Each slot is norming. The comparisons in [U] now allow all moves of one, two or three pairs from either slot 0 or 1 to either other slot. A move into 2 leaves short sum at most 15 [C]. A move between short slots gives minimum 7, 6 or 5 at short sum 16, already proved at 45 pairs [U]. Hence each moved ratio $F'/f'$ is at most $F/f$. No maximality across unproved cuts is used.

Put $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/45$, $\Delta=\operatorname{Tr}(\rho-\mu I)^2$, and use $P_i$ for the normalized paired power at half-degree $i$ in any pairing basis.

# Feeding the sine estimate into the overlap test

Use [K, Norming and level coordinates] with $m=45$. The orthogonal levels have primitive degrees $2l$; a primitive form $B$ lifts at half-degree $i$ by
$$
 \frac{\omega^{i-l} B}{(i-l)!\sqrt{\binom{45-2l}{i-l}}}.
$$
Use the bracket coordinates and real structure of [K]. Signed complementation from half-degree 29 to 16 preserves the squared norm at each level: in the volume pairing of the two decompositions different levels pair to zero and the coefficients of the bilinear dot products on equal levels are one, by the displayed normalization. In particular the absolute paired coefficients of $A_2$ and $Z$ coincide.

Use real $p_l=\binom8l/\binom{37}l$, $h_l=\binom{29}l/\binom{16}l$ for $1\le l\le8$. As in [K, (2)] each short absolute paired coefficient is at most
$$
 X_*=(1-p_1)/(1+p_1)=29/45 .
$$
Indeed $X_*>1/2$, $1-2p_1\ge p_1$ and $1-2p_1\ge p_l+2p_l h_l$ for $2\le l\le8$, the precise tests for that argument. It uses the short maximizing frame, not the one below.

## A one-component test

At any frame rephase $Z$ so that $Z_0=aP_{16}$ with $a\ge0$. Decompose $Z=X+\mathrm i Y$ into the two fixed real components for the antiunitary involution of [K, Two estimates from phase curves]. Thus $Y_0=0$ and the squared norms add on each level. If the absolute paired overlap in **all** frames is at most $k$, then for $B=X,Y$,
$$
 \|B_1\|^2\le v(k)+\tfrac1{10}\|B_0\|^2+
     H\|B_2\|^2+J_*\sum_{l\ge3}\|B_l\|^2,\qquad
 v(k)=\frac{(k+1/5000)^2}{153/500},
 \quad H=\tfrac{11}{75},\quad J_*=\tfrac{31}{25}. \tag{1}
$$

This is [K, From real tests to complex states] with the degree-11 polynomial and the verified 45-pair inequality of [U]. Indeed for the unit direction of $B_1$ use its pairing-preserving diagonalization and the corresponding subset function $S$ of variance one. For the polynomial test the squared correlation with $S$ minus the three squared projection costs at zero, two and the remaining levels divided by $1/10,H,J_*$ respectively exceeds $153/500$. The projected remainder is a **single** subspace, so Cauchy on that subspace gives the constant $J_*$ at all levels from three on. The sine error is below $1/5000$, and the sine inner product is bounded by $k$ by the paired phases. This proves (1) as in [K], also trivial if $B_1=0$. The two exact expansions agree on 254 terms and both tests use 135751 signed indices. The marked minimum rounded down in billionths is 306068167.

## At the frame maximizing the last overlap

Now choose a frame maximizing $a$, write $y=a$, and take $k=y$ in (1). Keep $A_0=A_1$ and adjust phases with product one to make the last paired coefficient $y$ and the real part $x$ of the common short paired coefficient nonnegative. One has $y<1$ since $Z$ is not paired. In this frame $Y_1=0$: if not, diagonalize its unit direction as $S$. Then $\exp(\mathrm i t S)$ represents a unit paired power and the real part of its overlap with $Z$ has derivative $\|Y_1\|>0$ at zero [V], impossible. Thus for $W_l=\|Z_l\|^2=\|(A_2)_l\|^2$,
$$
 W_1\le v(y)+y^2/10+H W_2+J_*\sum_{l\ge3}W_l . \tag{2}
$$
We claim $y\le K=89/400$. Suppose $y>K$. Since $K>p_l$, use the level prices of [K, (6)]:
$$
 B_1=\frac{2p_1 h_1}{K+p_1},\qquad
 B_l=\frac{2p_l h_l}{K-p_l}\quad(2\le l\le8),\qquad B_l=0\quad(l>8).
$$
The plus in the first denominator uses stationarity of the last overlap in bracket coordinates as in [K]; the real direction on pair determinants has purely imaginary bracket coordinates at level one. Taking the three norming equations against paired powers as in [K], with the first two added to $c>0$ times the last, gives
$$
 2x(1-y)\le c[K-y+(1-K)x^2]+\frac1{2c}\sum_{l\ge1} B_l W_l .
$$

Set $\nu=(B_1-B_2)/(1+H)$. Check $\nu>0$ and
$$
 R=B_1-\nu=B_2+\nu H\ \ge\ B_l+\nu J_*\quad(l\ge3).
$$
Using (2) gives the upper bound
$$
 M(y)=R(1-y^2)+\nu[v(y)+y^2/10]
$$
on the sum of the level prices. If $x=0$ let $c$ tend to infinity to obtain a contradiction. Otherwise optimizing in $c$ requires
$$
 [K-y+(1-K)x^2]M(y)-2x^2(1-y)^2\ge0.
$$
The left side is affine in $x^2$, negative at zero and strictly negative at $X_*^2$. For the latter use the cubic Bernstein coefficients on $[K,1]$, all negative. Independently check 8192 closed equal intervals $[l,r]$: use $l$ in the first bracket and the first term of $M$, $r$ in its second term and in the subtracted square. This proves the claim.

## Back in any pairing frame

We need the stronger loss
$$
 \|\iota_\omega Z\|^2\le U=435+45(K^2-\delta),\qquad
 \delta=5537/10000 , \tag{3}
$$
where $\iota$ means adjoint multiplication. With $a$ again the nonnegative overlap in this frame, the phase-derivative bound of [V] gives $\|Y_1\|^2\le(86/25)(K-a)$. Explicitly the real part of the test with $\exp(\mathrm i t S)$ is at least $a+t\|Y_1\|-t^2\sqrt{\mathbb E S^4}/2$, by the integral Taylor remainder. The fourth moment at 45 pairs is below $(43/25)^2$: use [K, (3)] with 16-subsets of 45, negative slope and $\sum d_i^4\ge1/45$. The independent check recovers the moment polynomial using contrasts of sizes 1 and 22. No attainment of $1/45$ is needed.

The squared lowering factors at level $l$ are $(16-l)(30-l)$, starting at $480,435$. Put $g_l=[435-(16-l)(30-l)]/45$. Then $6g_l/5-1$ is $H$ at two and at least $J_*$ from three on. Add (1) for the two components, with $k=K$ and the derivative bound on $Y_1$ as in [V, (3)]. This gives
$$
 K^2-a^2+\sum_{l\ge2}g_l W_l\ge
 K^2-a^2+\tfrac56\left[1-\tfrac{11}{10}a^2-v(K)-\min(v(K),\tfrac{86}{25}(K-a))\right]>\delta .
$$
Check at $0,K-25v(K)/86,K$ by piecewise concavity. This proves (3).

# Conditional comparison

Use the following 27 intervals $[\alpha,\gamma]$ of $\Delta$, including both endpoints. A zero in the first column is a sentinel for an unbounded upper endpoint. The first row uses the initial cap $d$ on $D$ of [A], and the other rows use $d=(21600-h)/2025$. All decimals in our estimates denote exact rationals.

$$
\begin{array}{rrrrr|rrrrr}
 1000\gamma & h & 100x &1000\alpha &10000t&
 1000\gamma & h & 100x &1000\alpha &10000t\\\hline
 0&0&520&1200&310&173&1650&369&164&84\\
 1200&1410&455&650&10&164&1653&369&155&86\\
 650&1510&415&450&10&155&1656&368&146&88\\
 450&1550&400&370&16&146&1659&367&137&90\\
 370&1560&390&350&22&137&1662&366&129&92\\
 350&1595&385&310&47&129&1665&365&120&94\\
 310&1606&380&280&54&120&1668&365&110&96\\
 280&1616&379&255&61&110&1671&364&100&98\\
 255&1625&376&235&67&100&1675&364&87&100\\
 235&1631&374&220&71&87&1679&363&72&103\\
 220&1635&373&205&74&72&1685&362&55&107\\
 205&1640&372&193&77&55&1691&361&35&111\\
 193&1644&371&183&80&35&1699&360&0&116\\
 183&1648&370&173&82&-&-&-&-&-
\end{array}
$$
Read down the left half, then down the right. We will use, on $\alpha\le\Delta\le\gamma$,
$$
 D\preceq dI,\qquad
 \sum_i(\lambda_i(D)-x)_+\le d-x. \tag{4}
$$
The first row uses the ordinary excess polynomial of [T], checked both as coefficients and at all admissible integer counts. For the other 26 rows the proofs of (4) require only $\Delta\le\gamma$.

## A local estimate for one eigenmode

For any unit pair eigenmode at $3\le y\le32/3$, its squared canonical coefficients $a_i^2$ [Q] obey
$$
 a_i^2\le f_y(p_i),\qquad
 f_y(p)=\frac{(p+14y/15)p(1-p)}
 {y^2(14+p)/15-(2y-1)p^2}\le \frac{121}{500(y-1)} . \tag{5}
$$
Here $p_i$ is the average of the two occupations of $\rho$ in pair $i$. Use [M, (2)] with 30 restoring positions; its proof uses only the coordinate eigenvector equation and $y>1$. It also gives $a_i^2\le f_d(p_i)$ when $y\ge d>1$. The upper limit $32/3$ is the ordinary Yang two-body bound [Q].

For the last inequality in (5), put $F_0=(121/500)$ times the denominator minus $(y-1)$ times the numerator. The denominator is positive by its endpoints and concavity in $p$. Use bidegree $(2,3)$ Bernstein coefficients on 8 by 64 equal intervals; the smallest is $26831471/884736000$. Independently expand $7500\cdot288^4 F_0$ by forward differences in unit coordinates on each of 276 by 288 equal cells. Multiply by 12 to clear the factorials. The minimum of the constant plus all negative nonconstant coefficients is 19345146377856.

# Leading-mode estimates

Suppose the largest eigenvalue is at least $d$, and choose its canonical coordinates with $a_1\ge\cdots\ge a_{45}\ge0$. Use $S_j=\sum_{i\le j}a_i$, $S_0=0$. For any pair form, keeping this top mode gives a lower bound on squared removal, namely $d$ times its squared inner product with the mode. In particular $S_{45}\le\sqrt{U/d}$ by (3).

For $1\le j<45$ put $P=\mu+\sqrt{\gamma(45-j)/(90j)}$. This bounds the average occupation over the first $j$ pairs by centered Cauchy since $\sum (p_i-\mu)^2\le\Delta/2$. At $P\le13/25$ use $S_j\le j\sqrt{f_d(P)}$ by (5), the increasing majorizing tangent and Cauchy. Check the tangent by the double-root and endpoint test of [M] and independently by strict concavity and positive derivative at $13/25$ as in [V]. Otherwise take $S_j\le j\sqrt{121/[500(d-1)]}$.

## Outside occupation and two projections

For the first $n=45-b$ active pairs let $\omega_n$ be their sum and $W_b$ the particle number on the outside $b$ pairs. On degree 32 define $P_b^+$ on each outside particle number $w$ as follows. For $w\in\{0,2,2b\}$ take $\binom n{16-w/2}/N$ times the orthogonal projection onto the active paired line, tensored with the outside identity, $N=\binom{45}{16}$. Set it to zero on all other sectors. Define $P_b^-$ with $\{0,2b-2,2b\}$ instead, counting each distinct sector once in either definition.

**Each expectation on $Z$ is at most $K^2$.** As in [U], project first onto the active paired line at the exceptional non-endpoint sector. In the outside space put the resulting two-form in canonical coordinates for $P_b^+$, or its signed complement in canonical coordinates for $P_b^-$. In the second case the original outside vector is supported on complements of single whole pairs. Average the squared full paired overlap over all independent signs on the outside pairs. Different pair subsets have orthogonal sign characters; the exceptional projection and the two endpoints are retained in full. At $b=1$ there are only the endpoints. The operators do not depend on the outside basis. **Different inequalities can use different bases.**

For any real $s,z$, $c\le b$, the expectation of $sW_b+zW_c$ differs from $32(bs+cz)/45$ by at most
$$
 R(b,c;s,z)=\sqrt{2\gamma[bs^2+cz^2+2csz-(bs+cz)^2/45]} . \tag{6}
$$
The outside sets are nested suffixes of the canonical pairs. This follows by subtracting the scalar part of the one-body weight and applying Hilbert–Schmidt Cauchy against $\rho-\mu I$.

For each of 27 lines $[b,10^6 a,10^6 q,10^6 s]$ of **jactivity.json**, $1\le b\le11$, take the squared removal by $\omega_n$ minus $aP_b^++qP_b^-+sW_b$ in the sense of quadratic forms, $a,q\ge0$. At fixed outside particle number $w$ and active primitive degree $u$ of parity $w$, $0\le u\le\min(32-w,2n-32+w)$, put $l=(32-w-u)/2$. The value is
$$
 l(n-u-l+1)-a P_b^+-q P_b^--sw ,
$$
where each price is its indicated scalar at $u=0$, zero otherwise. Let $A$ be its largest value. The first calculation uses that lowering is largest at the least $u$ and, when this is zero, the next value is smaller by $n$. The second enumerates every allowed $u$. We have the additional bound
$$
 d S_n^2\le A+(a+q)K^2+32bs/45+R(b,b;s,0). \tag{7}
$$

## Joint bounds on two sums

Use three groups of $40,B=5-c,c$ pairs in order, with $c=3$ or 4. For each of 65 lines
$$
 [c,20y,10^4 p,10^4 q,10^4 a,10^4 b,10^4 s,10^4 z,10^6 A]
$$
of **jointprices.json**, write $L=\iota_{\omega_{40}+y(\omega_{45-c}-\omega_{40})}$. The four projection prices are nonnegative, but the two occupation prices may have either sign. Check
$$
 L^*L\ \prec\
 D_0 I + pP_c^+ + qP_c^- + aP_5^+ + bP_5^- + sW_5+zW_c,
 \quad D_0=A-(p+q+a+b)K^2-32(5s+cz)/45 .
$$
By the preceding bounds and the top mode, this gives, for $0<y<1$,
$$
 (1-y)S_{40}+y S_{45-c}\le\sqrt{[A+R(5,c;s,z)]/d}. \tag{8}
$$

Here is the entire matrix check. Fix the last particle number $l=0,\ldots,2c$ and use primitive strings on the first and middle groups [H]. Take primitive degrees $0\le u\le32$, $0\le v\le B$ for which $r'=(32-u-v-l)/2$ is a nonnegative integer. On unit primitives use divided powers with $r'-j$ first and $j$ middle raises, $0\le j\le\min(r',B-v)$. The first group always has room since $u+r'\le32$. Different primitive vectors give orthogonal blocks, and the last-group factor is the identity at fixed $l$.

In quadratic form coordinates the identity is diagonal with entries $M_j=\binom{40-u}{r'-j}\binom{B-v}j$. Occupation entries are $M_j$ times $w=l+v+2j$ and $l$, respectively. For $P_5^\pm$ use the diagonal entry $M_j\binom{40}{r'-j}/N$ if $u=0$ and $w$ is in the respective set, zero otherwise. For $P_c^\pm$ use the full matrix $M_j M_k/N$ if $u=v=0$ and $l$ is in the respective set, zero otherwise. This follows by expanding the divided power of the sum on the first two groups: each divided product has coefficient one.

The nonzero positions of $L^*L$ are tridiagonal:
$$
 \begin{aligned}
 (L^*L)_{jj}&=M_j[(r'-j)(41-u-r'+j)+y^2 j(B-v-j+1)],\\
 (L^*L)_{j,j+1}&=yM_j(r'-j)(B-v-j).
 \end{aligned}
$$
Independently, form the lowered columns. For $i=r'-j$ they have coordinates $41-u-i$ at $(i-1,j)$ and $y(B-v-j+1)$ at $(i,j-1)$ when the respective index is positive. Use the binomial squared norms at the output indices. Clear the matrices by $45\cdot160000\cdot10^4 N$ in the first calculation and $9\cdot16\cdot10^8 N$ in the second. Integer elimination from opposite ends verifies 35725 positive pivots in 19415 blocks (multiplicities omitted).

# Sorting at the common index

Let $U_i$ be the smallest available upper bounds on $S_i$ before (8), including $U_0=0$. Upper bounds can always be replaced by their suffix minima since the partial sums increase. They remain upper bounds if rounded up. We want decreasing nonnegative numbers $v_i$ with $\sum_{i\le j} v_i\ge S_j$ and $\sum_i v_i^2<1$. This contradicts
$$
 1=\sum_{i=1}^{45}(a_i-a_{i+1})S_i\le\sum_{i=1}^{45}v_i a_i
 \le\sqrt{\sum_i v_i^2},\qquad a_{46}=0.
$$
As in [V] the first method starts with successive differences of the current bounds and pools adjacent blocks with increasing means, replacing them by their common average. This only raises the partial sums, keeps the endpoints and gives the required order. The replay takes the maximum secant slope from the current index to a later bound, proceeding to the furthest maximizing index. It verifies the order and intermediate sums.

Enclose $S_{40}$ in a closed cell $[a,b]\subset[0,U_{40}]$. Replace $U_{40}$ by $b$ and intersect with all (8) with $S_{40}$ replaced by $a$. Take suffix minima again to obtain $T_i$. A cell with $T_{40}<a$ is empty. Use the above test on $T$ if it passes. Otherwise retain the sorting condition across index 40. Put $x'=a_{41}$, so $0\le x'\le b/40$. Then
$$
 S_i\le V_i(x')=\min\{T_i,\ b+(i-40)x'\}\qquad(0\le i\le45).
$$
Indeed each of the preceding coefficients is at least $x'$, and each later one at most $x'$.

* First method: test $0,b/40$ and all $(T_i-b)/(i-40)$ in this interval for $i\ne40$. Between consecutive knots the bounds are affine. Interpolating admissible decreasing vectors preserves order and majorization; convexity preserves the squared-norm test. If necessary bisect the $S_{40}$ cell and repeat. This verifies 322 final cells over 26 rows.
* Independent replay: enclose $x'$ in a closed subinterval and use its left endpoint for $i<40$ and its right for $i>40$. Use bisection on this coordinate and trisection on $S_{40}$ if needed. The 553 accepted cells include unsplit cases. This avoids any inference from isolated trial points.

Both algorithms start with the full range and use overlapping endpoints at each split. Round roots up by $(1+\lfloor S\sqrt{t}\rfloor)/S$ for a radicand $t$, and round each bound divided by $y$ in (8) up to the same grid. For the first calculation take $S=10^{10}$. Move $1/j$ outside the root in $P$ and use $j$ outside in the initial sum bound. For a knot with denominator $q$ in grid units, scale the heights by $qS$, rounding the contribution of each pooled block to the squared norm up to an integer before comparing to $(qS)^2$. Use the lower grid midpoint for subdivision. In the replay take $S=2^{42}$, put $j$ inside the root with its square in the initial bound and take the root in $P$ as displayed. In (7) round the root of $R^2/d^2$ up directly. In (8) move $1/10000$ outside the root for (6) and $20$ inside the final root with its square. Round the upper endpoint of the $x'$ interval up and use the lower grid split points; the secant cost uses exact fractions. All checks terminate strictly below one. This proves the first part of (4).

# Excess above a cutoff

For the second part of (4) use the covariance proof of [V, (6)] with the following substitutions. We include the formulas to specify all dimension and rounding changes. On failure take the $s$ eigenmodes $g_j$ of $D$ with eigenvalues $y_j>x$, so $2\le s\le496/x$ and $T=\sum y_j>t_1=d+(s-1)x$. Write
$$
 E=\sum_j R_1(g_j),\quad H_0=\sum_j L_j^*L_j,\quad L_j=\iota_{g_j},\quad
 v=\|(H_0-TI)Z\|^2/T .
$$
Use
$$
\begin{aligned}
 e&=\tfrac{121}{500}[(d-1)^{-1}+(s-1)/(x-1)],\\
 z_0&=32s/45+\sqrt{2s\gamma(e-s/45)},\\
 L_*&=\min\{16e,\ s-1+(484/125)/(t_1/s-1)\},\\
 c&=2[1+(s-1)x/d]/45 .
\end{aligned}
$$
By (5) and the decreasing upper chord $E\preceq eI$; centered Cauchy gives $\operatorname{Tr}E\rho\le z_0$. For the sum of one-body actions $\Gamma(E)$ on 32 particles the standard deviation is at most $L_*$: use half the spectral range, bounding the largest-mode term by $32\cdot121/[500(t_1/s-1)]$ and each other term by 2, or use $32e$ in total. The trace correction in [V] is
$$
 \sum_j y_j\operatorname{Tr}(E R_1(g_j))\ge
 2(xs^2+T-sx)/45\ge cT .
$$
Indeed each one-body trace is 2 in 90 dimensions and the cross traces are nonnegative. Hence after one removal the normalized occupation is at most $z_0-c+L_*\sqrt{v/t_1}$, by the derivation identity of [V].

After $i+1$ pair removals on degree 31 or 32, at most $30+i$ pair positions can be restored. Thus the recurrence of [H,V] uses $b_i'=1-2(i+1)/[i(30+i)]$. With $B_{16}=0$ descend on degree 31:
$$
 B_i=1+b_i' B_{i+1}+(31-2i)e/i,\qquad i=15,\ldots,1 .
$$
Given $v\in[l,u]$ ascend on degree 32 for $i=1,\ldots,16$:
$$
 \begin{aligned}
 z_i&=\min\{(32-2i)e,B_i z_{i-1}/t_i\},\\
 z_1&\leftarrow\min\{z_1,z_0-c+L_*\sqrt{u/t_1}\}
 &&\text{only at step one for finite }u,\\
 t_{i+1}&=(t_i-1-z_i/i+l\,1_{\{i=1\}})/b_i'.
 \end{aligned}
$$
The $t_i$ bound consecutive mass ratios from below, the $z_i$ bound normalized occupations from above. The gain $l$ uses $\|H_0Z\|^2=T^2+vT$ before the first Cauchy step. Follow [V] exactly for rounding and subdivision: after trying the whole line, use bisection in $\sqrt v$ up to 3 or, independently, trisection in $v$ up to 16, checking the remaining ray separately. All 3397 counts give positive next ratios through $t_{17}$, on 3691 and 3894 accepted intervals respectively. This contradicts zero mass after 17 removals, proving (4).

# A shift bound from the fourth powers of a pair mode

On two-forms let $J=\Gamma(\rho-\mu I)/2$, $p=240/(45\cdot44)=4/33$. Use the two nonnegative scalars at $a=0,33/50$,
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)]. \tag{9}
$$
As in [U], (4) implies this once we show that the squared action of $D-pI-aJ$ on any unit eigenmode $g$ at $y>x$ is at most $(d-p+a t)^2$. Indeed take the trace in the eigenbasis and discard contributions at $y\le x$ for the lower bound. The case $a=0$ is immediate. Take $a=33/50$. The second moment of $J$ is at most $u=\gamma/[8(x-1)]$ on such a mode by [H] or (5); at the unbounded first interval use $u=(29/45)^2$.

The restoring count gives the expectation lower bound $\langle g,Jg\rangle\ge y/30-\mu$ [H], sufficient throughout the first interval. For the other rows we will improve this near $d$. In the canonical coordinates of $g$, (3) and Hölder give
$$
 y\left(\sum_i a_i\right)^2\le U,\qquad
 1=\left(\sum_i a_i^2\right)^3\le\left(\sum_i a_i\right)^2\sum_i a_i^4 .
$$
With $s=f_d'(\mu)>0$ and $b=(d/U-f_d(\mu))/s$, we claim
$$
 \langle g,Jg\rangle\ge b-(d-y)/3 \qquad(d-1/20\le y\le d). \tag{10}
$$
In fact for $0\le z\le1$ in that range,
$$
 f_y(z)\le f_d(\mu)+s(z-\mu)+(s/3-1/U)(d-y).
$$
Use the majorizing tangent as above at $\mu$ and check $-\partial_y f_y(z)\le s/3-1/U$. To see the finite check explicitly, let $\tau=14/15$ and $N_0,D_0$ be the numerator and denominator of (5). Verify positivity of
$$
 (s/3-1/U)D_0^2+(\partial_y N_0)D_0-N_0\partial_y D_0
$$
by tensor Bernstein coefficients of degrees four in $y$ and five in $z$. Independently let $L=\min\{\tau(d-1/20)^2,(d-1/20-1)^2\}$. The denominator increases in $y$ and is concave in $z$, hence $D_0\ge L$. Use
$$
 N_0\partial_y D_0-D_0\partial_y N_0
 \le z(1-z)[2d(1+\tau d)-\tau L]\le(s/3-1/U)L^2
$$
by direct substitution using $z(1-z)\le1/4$. Now weight $a_i^2\le f_y(p_i)$ by $a_i^2$ and sum. The left is at least $y/U$; the occupation term on the right is $s\sum a_i^2(p_i-\mu)=s\langle g,Jg\rangle$. Rearrangement gives (10).

For either affine lower bound $r(y)$ the squared action is bounded by
$$
 (y-p)^2-2a(y-p)r(y)+a^2 u .
$$
This is convex as $1-2a r'(y)>0$. Check at $x,d$ for the first row. Otherwise use the restoring bound at $x,d-1/20$ and (10) at $d-1/20,d$. All values are at most $(d-p+a t)^2$; the replay at $d$ for (10) even omits $a^2t^2$ on the right. This proves (9) without assuming $D$ commutes with $J$.

# Integer comparison and controls

Use [K, Spectral rows and full comparison] for $r=8$ with the substitutions above. The file **joint90.jsonl.gz** has one line per row, in the order specified:
$$
 [1000\gamma,h,100x,1000\alpha,10000t,V,W,D',J',Y] .
$$
The first entry is zero for the unbounded row. The pairs of integers in $V=[29,45,223,1000]$ give $29/45$ for the first two overlap caps and $223/1000$ (a relaxation of $K$) for the last, for the six initial order-two tests of [A] only. The pairs in $W$ give initial caps on $R_2(*A_i)$ followed by $R_2(A_i)$, in increasing order of $i$ within each group. Replace the third cap by $d$ for the bounded intervals.

Specifically, take the five norming equations, $F-f$, 1, and $\operatorname{Tr}(R_{16}(A_0)R_{16}(A_1))-1=0$ from the repeated input. Use [T, Finite interval] on the mixed pairs, moves, self weights on $A_0,A_1,Z$, square projections, removal matrices and cubic groups. There is no self comparison of the first input's square with an assumed middle-cut bound. Both donors among the first two slots may move as listed at the start. Use (9) first at zero then at $33/50$, and append $\Delta-\alpha$ if $\alpha>0$. The raw calculation uses [K]'s recombination of the centered cubic blocks with the actual $d,x$; the replay uses the complementary cubic variables with $16/45$ for the center.

Multiply entries of $Y$ outside the zero-based list $J'$ by $D'>0$. The first five entries are unrestricted. All other entries form positive definite multipliers in lower triangles by rows, including scalars. Reflect and use trace pairing. A positive scalar on the repeated-input equation is allowed since this equation vanishes. There are 22490 multipliers, 6209 positive definite blocks, 10583 positive pivots and 3132 exact zero coordinates including constants, across the 27 records. Integer elimination in both orders and exact cancellation in two coordinate systems verify the comparison. The positive contribution of the constant 1 makes the identity impossible at the supposed nonpaired maximum. This proves the theorem.

## Reproduction

Keep all earlier programs in the directory and the data compressed. Use Python 3.10+ with assertions enabled. The replay optionally uses gmpy2.

~~~sh
python3 -B verifyjoint90.py
python3 -B replayjoint90.py
python3 -B checkjoint90.py
python3 -B checkjointforms32.py
~~~

The controls check 22437 ordinary paired entries without the shifted and purity rows, 756 moves on disjoint determinants, the shifted scalars, 162 cap differences and 78 purity endpoints and neighbors. They reject 390 price alterations and 96 record or coverage changes. They check 25 complex polarizations, 39 divided powers, 4094 complementary sign patterns and eight direct grouped projections (1645 tuples). Both partial-sum procedures also reject increasing $h$ by 70 at $\gamma=183/1000$. This last check tests the procedures only. Numerical searches were used to choose the parameters and recover integer multipliers; the proofs use exact arithmetic.

# References



[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/complete30.pdf).
* [T] [Degree 32, excess polynomial and comparison rows](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/thirtytwo.pdf).
* [M] [Individual occupation and partial sums](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/major32.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/unequal32.pdf).
* [V] [Covariance and the 14/18 split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/covar32.pdf).
* [S] [Repeated inputs in the middle split](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/same32.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/20b88e8f5049cafbba4b27b8961fa7e1ba5587bf/six231.pdf).
