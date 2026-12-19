---
title: "Yang pairing in 80 orbitals via removal covariance"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The finite result

Use ordinary exterior multiplication and orthonormal increasing determinants. For an exterior form $Z$ write $R_h(Z)=Z[h]Z[h]^*$ with $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$, $|I|=h$, $|I|+|J|=\deg Z$. Inner products are linear in the second argument.

**Theorem.** On $\mathbb C^{80}$, for unrestricted complex unit $32$-forms $Z$,
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \ \le\ \binom{16}7\binom{31}7\bigg/\binom{40}7 .
$$
Equality holds precisely for normalized sixteenth powers of a common pairing form $\omega=\sum_{j=1}^{40}e_{2j-1}e_{2j}$, up to phase and orbital unitaries.

The trace at order 14 is $\binom{32}{14}$. The two matrices have the same nonzero spectrum by transposition. Together with [U] this gives the sharp maximum and equality cases for the 14/18 split in even dimensions 34–54 and **from 80 onward**. The gaps in this series at 32 particles are now 14/18 in 56–78 and 16/16 in 56–90, even only. This is a partial result on [Q]. In particular it does not lower the threshold of 92 orbitals for all even cuts at 32 particles.

The new spectral argument uses a variance twice. The variance is a gain in the first removal inequality. If it is small, the one-body occupation after removal is constrained by a covariance with the same operator. We also improve the estimate on the leading mode by differentiating the imaginary part of the state through pairing tests and by keeping the mean occupation outside an active set.

## Reduction and earlier inputs

Set $m=40$, $j=(7,9,24)$ and $b_i=2j_i$. Use the norming reduction of [U] on
$$
 F=\max_{\|A_i\|=1}|[A_0 A_1 A_2]|^2,\qquad
 f=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Here the degrees are $b_i$ and brackets extract the volume coefficient. At fixed $A_2$ the maximum is $\lambda_{\max}(R_{14}(*A_2))$ by duality, with signed conjugate complementation. Paired powers give $f$, equal to the displayed trial value by factorial cancellation. Assume a maximizing triple not simultaneously paired up to phases. Normalize its volume to $\sqrt F>0$. Write
$$
 Z=*A_2,\quad D=R_2(Z),\quad \rho=R_1(Z),\quad
 \Delta=\operatorname{Tr}(\rho-\tfrac25 I)^2,\quad \eta=127/500 .
$$

Use [U, Reduction and permitted comparisons] at $r=7$. The allowed moves of one, two or three pairs are $0\to1,0\to2,1\to2$ and, **only at two or three**, $1\to0$. Moves into 2 leave a short sum at most 15 [C]. From 0 into 1 the new minimum is 6, 5 or 4, all proved at $m=40$ [U]. From 1 into 0 the two-pair move exchanges 7 and 9; the three-pair move leaves minimum 6. No comparison with the 16/16 split is used. The ordinary self comparison at short half-degree 7 uses [C].

The overlap argument of [U, Paired overlap with unequal costs] applies unchanged with
$$
 \sigma=755439362/10^9,\qquad e=7/200,\qquad k=\eta.
$$
Indeed $9\le\min(24,16)$; the six initial caps and all signs use [U] with this triple, including the bound on the first level at a maximizing frame. In particular the last overlap polynomial is checked on 16 Bernstein subintervals and independently on 4096 closed intervals. Thus in **every** pairing frame, writing $P_{16}$ for the unit paired power,
$$
 |\langle P_{16},Z\rangle|\le\eta . \tag{1}
$$

# The full sum: an extra bound on one real component

For any pairing frame use [K, Two estimates from phase curves and A weighted estimate in every basis]. The level $l$ is the isometric lift of primitive degree $2l$; the squared lowering factor is $(16-l)(25-l)$. Rephase $Z$ so its constant component is $aP_{16}$, $0\le a\le\eta$. Write $Z=X+\mathrm iY$ in the fixed real space of the involution induced on forms by $e_{2j-1}\mapsto e_{2j}$, $e_{2j}\mapsto-e_{2j-1}$ and conjugation. Thus $Y_0=0$, and squared norms add at each level. Set
$$
 g_l=\frac{360-(16-l)(25-l)}{40},\quad
 G=\sum_{l\ge2}g_l\|Z_l\|^2,\quad
 Q_B=\sum_{l\ge2}(6g_l/5-1)\|B_l\|^2,\quad
 V=\frac{(\eta+1/5000)^2}{153/500}.
$$
In particular $Q_B\ge0$. The sine tests of [K], with [U]'s dimension substitutions, give
$$
 \|X_1\|^2\le V+a^2/10+Q_X,\qquad
 \|Y_1\|^2\le V+Q_Y . \tag{2}
$$

Here are details on the finite check in (2). A nonzero first level of a real component can be diagonalized by a pairing-preserving basis change [K]. Its unit direction becomes the centered function $S=s/\sqrt{\mathbb E s^2}$ on uniform 16-subsets $I$ of 40, with $s=\sum_{i\in I}d_i$, $\sum d_i=0$, $\sum d_i^2=1$, $\mathbb E s^2=16\cdot24/(40\cdot39)$. Functions on pair determinants are divided by $\sqrt{\binom{40}{16}}$ to produce vector coefficients. Use [K]'s degree-11 polynomial $H=P(s)$; $|s|\le\sqrt{16\cdot24/40}<13/4$, so the same sine error $1/5000$ applies. For its squared projection norms $W_0,W_1,W_2,W_*$ as in [K] check
$$
 (\mathbb E[SH])^2-10W_0-\tfrac{50}7W_2-\tfrac{50}{61}W_*>153/500 .
$$
Indeed $g_2=38/40$ and $g_3=74/40$. Use inclusion weights $\binom{16}i/\binom{40}i$, the level-two formula of [U] at 40, and [K]'s four-draw symmetrization. The marked expansion and Newton expansion agree on 254 coefficients. The first Bernstein minimum rounded down in billionths is 309044306. Both sign calculations use 135751 sorted indices. Testing against the difference of the two paired powers with functions $\exp(\pm\mathrm i\,155749s/100000)$ and applying weighted Cauchy gives (2) exactly as in [K]. The two components need not use the same diagonalizing basis.

There is a second bound on $R=\|Y_1\|$. If nonzero, use the basis of $Y_1=RS$. Then the real part of $\langle\mathrm i S,Z\rangle$ is $R$. Since $\exp(\mathrm i t S)$ represents a unit paired power, for $t>0$
$$
 \eta\ge\operatorname{Re}\langle\exp(\mathrm i t S),Z\rangle
 \ge a+tR-\tfrac12t^2\sqrt{\mathbb E S^4}.
$$
We used $|\exp(\mathrm i x)-1-\mathrm i x|\le x^2/2$ and $\|Z\|=1$. The fourth moment of [U] at 40 is below $(43/25)^2$: the coefficient of $\sum d_i^4$ is negative. The fourth moment is therefore largest when this sum is **smallest**, $1/40$, attained by 20 equal entries of each sign. Optimizing gives $R^2\le(86/25)(\eta-a)$, also true at $R=0$.

Consequently
$$
 \eta^2-a^2+G\ \ge\
 \eta^2-a^2+\tfrac56[1-\tfrac{11}{10}a^2-V-\min(V,\tfrac{86}{25}(\eta-a))]
 \ >\ \tfrac{237}{500}. \tag{3}
$$
Use $Q_Y\ge0$ to take the minimum in (2), and add the level masses. The second inequality is checked at $0,\eta-25V/86,\eta$ by concavity on each piece. This is **not** a lower bound of $237/500$ on $G$ alone.

# Conditional estimates

Use the following seven intervals of $\Delta$, including both endpoints. The lower endpoint is $\alpha$, and the upper endpoint $\gamma$ for each row after P is the preceding $\alpha$. P has no upper condition. The table is in integer units. For P let $d$ be the initial cap on $D$ of [U]. Otherwise set $d=10-h/1600$.
$$
\begin{array}{c|rrrr}
 & h & 100x & 1000\alpha &10000t\\\hline
 \mathrm P&0&500&820&285\\
 \mathrm Q&1130&420&340&300\\
 \mathrm R&1167&382&200&300\\
 \mathrm S&1183&375&140&301\\
 \mathrm T&1192&370&100&302\\
 \mathrm U&1199&365&65&303\\
 \mathrm V&1206&362&0&305
\end{array}
$$
We prove on each interval
$$
 D\preceq dI,\qquad \sum_i(\lambda_i(D)-x)_+\le d-x . \tag{4}
$$
For P use the initial caps and the polynomial test of [T] as in [U]. In the remaining cases only the upper endpoint is required for (4).

## A local inequality

For any unit pair eigenmode at $3\le y\le10$ let $a_i$ be its nonnegative canonical pair coefficients [Q] and $p_i$ the mean of the two occupations of $\rho$ at pair $i$. Then
$$
 a_i^2\le f_y(p_i),\qquad
 f_y(p)=\frac{(p+23y/25)p(1-p)}{y^2(23+2p)/25-(2y-1)p^2}
 \le \frac{6}{25(y-1)} . \tag{5}
$$
The first inequality is [M, (2)] with $m-15=25$ possible restoring positions. Its proof uses the coordinate eigenvector equation, not that this is a top mode, and $y>1$. It also gives $a_i^2\le f_d(p_i)$ at $y\ge d>1$. The denominator is positive by concavity in $p$ and the endpoints.

For the second inequality let $B$ be $6/25$ times the denominator minus $(y-1)$ times the numerator. Verify positivity on $[3,10]\times[0,1]$ by tensor Bernstein coefficients of degrees two and three, with 8 and 64 equal subintervals. The minimum is $2721/1638400$. Independently divide into 224 by 512 cells. Expand $625\cdot512^4 B$ in ordinary powers of the two unit cell coordinates by forward differences, multiplying by 12 to clear factorials. The constant plus all negative nonconstant coefficients is at least 1352151439104.

## The first bound in (4)

Suppose the top eigenvalue is at least $d$. Sort its canonical coefficients in decreasing order and put $S_j=\sum_{i\le j}a_i$. Retaining its term in $\|\iota_\omega Z\|^2$ (removal is adjoint multiplication), (3) gives
$$
 d S_{40}^2\le 360+40(a^2-G)<360+40(\eta^2-237/500).
$$
Here $a$ is the overlap in this particular basis, whereas $a_i$ are coordinates of the eigenmode. For $1\le j<40$ use
$$
 P=\tfrac25+\sqrt{\gamma(40-j)/(80j)},\qquad
 S_j\le j\sqrt{\begin{cases}
 f_d(P)&P\le53/100,\\
 6/[25(d-1)]&P>53/100.
 \end{cases}}
$$
As in [U], $\sum p_i=16$ and $\sum(p_i-2/5)^2\le\gamma/2$ give the mean occupation bound $P$. For the first branch verify an increasing majorizing tangent at $P$ by the double root and endpoint test of [M], independently by $f_d''<0$ on $[0,1]$ and $f_d'(53/100)>0$. The second branch is (5).

Use a further bound for $b=40-j=1,\ldots,7$. Split $Z$ by outside particle number $w=0,\ldots,2b$ and active primitive degree $u$ of parity $w$, from zero or one through $\min(32-w,2j-32+w)$. The probabilities are the squared component norms. Put
$$
 l=(32-w-u)/2,\quad A=l(j-u-l+1),\quad
 p=\begin{cases}
 \binom jl/\binom{40}{16}&u=0,\ w\in\{0,2,2b\},\\
 0&\text{otherwise}.
 \end{cases}
$$
As in [U], $dS_j^2\le\mathbb E A$ by the active lowering formula; $\mathbb E p\le\eta^2$ by reducing the outside two-form in the active paired projection to canonical form and averaging the signs of the outside pairs in (1). The other variable is basis independent on the outside:
$$
 |\mathbb E w-4b/5|\le R_b=\sqrt{2\gamma b(40-b)/40}
$$
by centered Cauchy applied to $\rho$ and the outside projection. This makes the extra occupation condition compatible with the special basis used to price the projection.

For each sign $\epsilon=\pm1$ use the upper bounds
$$
 \mathbb E A\le c\eta^2+v(4\epsilon b/5+R_b)
           +\max(A-cp-v\epsilon w),\qquad c,v\ge0 .
$$
Keep only the largest $A$ at fixed $(p,w)$, attained at the least possible $u$ there. Check the origin, axis intersections of two tied planes and triple ties with independent differences. Any of these prices suffices if the final test passes. The second calculation directly maximizes the mean over the feasible distributions with the two-sided constraint. Enumerate singletons, mixtures of two tight at an endpoint or at the price cap, and mixtures of three tight at both the price cap and one endpoint. These include every vertex by counting independent active conditions on the positive support, including normalization. The two occupation endpoints are distinct.

As in [U], take minima of the bounds on $S_j$ and then suffix minima. Take nonnegative decreasing slopes $v_i$ majorizing these partial sums by pooling adjacent blocks with increasing means, independently by the furthest maximizing secant at each step. In all calculations round square roots up by $(1+\lfloor L\sqrt z\rfloor)/L$, $L=10^{10}$ in the first calculation and $L=2^{42}$ in the second. For $P$ put $1/j$ outside the root in the first calculation; in the second use the displayed expression. For the first bound on $S_j$ put $j$ inside the root with its square in the second calculation. Check order and every partial sum. The largest $\sum v_i^2$ rounded up to ten decimals is 0.9998568933, at S. This contradicts
$$
 1=\sum_i (a_i-a_{i+1}) S_i\le\sum_i a_i v_i\le\sqrt{\sum_i v_i^2},
 \qquad a_{41}=0 .
$$

# A covariance estimate at the first removal

To prove the other bound in (4), suppose it fails. Take all $s$ modes $g_j$ of $D$ strictly above $x$, with eigenvalues $y_j$ in decreasing order and orthonormal vectors. Put
$$
 t_1=d+(s-1)x,\quad T=\sum_j y_j>t_1,\qquad
 E_j=R_1(g_j),\quad E=\sum_j E_j,\quad
 e=\tfrac6{25}\left(\frac1{d-1}+\frac{s-1}{x-1}\right).
$$
Thus $2\le s\le\lfloor496/x\rfloor$. The squared canonical coefficients in (5) are the eigenvalues of $E_j$, each repeated twice. The decreasing upper chord of $6/[25(y-1)]$ on $[x,d]$ gives $E\preceq e I$. For the summed one-body action $\Gamma$ on 32 particles set
$$
 z_0=\tfrac45 s+\sqrt{2s\gamma(e-s/40)},\qquad
 L_*=\min\{16e,\ s-1+96/[25(t_1/s-1)]\}.
$$
Then $\langle Z,\Gamma(E)Z\rangle=\operatorname{Tr}E\rho\le z_0$ by centered Cauchy, since $\operatorname{Tr}E^2\le 2se$. Moreover $0\preceq\Gamma(E)\preceq 2L_* I$: the norm is at most $32e$, but also each term has norm at most its one-body trace 2, and the first term has norm at most $32\cdot6/[25(t_1/s-1)]$ since $y_1\ge T/s$. In particular the standard deviation of $\Gamma(E)$ on $Z$ is at most $L_*$, by subtracting the midpoint.

Write $L_j=\iota_{g_j}$, $H=\sum_j L_j^* L_j$ and
$$
 v=\|(H-TI)Z\|^2/T,\qquad
 c=\frac{1+(s-1)x/d}{20}.
$$
Let $T_i$ be the sum of squared norms after all ordered words of length $i$ in $L_j$ applied to $Z$, and $E_i'$ the corresponding sum of expectations of $\Gamma(E)$ on the outputs, without normalization. In particular $T_0=1$, $T_1=T$.

**Covariance bound.** We have
$$
 E_1'/T\le z_0-c+L_*\sqrt{v/t_1}. \tag{6}
$$
Indeed the derivation rule for $\Gamma(E)$ and its adjoint give
$L_j\Gamma(E)=\Gamma(E)L_j+\iota_{\Gamma(E)g_j}$, with each action taken in the appropriate degree. Therefore
$$
 \langle HZ,\Gamma(E)Z\rangle
 = E_1' +\sum_j y_j\operatorname{Tr}(E E_j).
$$
Here $\langle L_j Z,\iota_h Z\rangle=\langle h,Dg_j\rangle$ and $\langle \Gamma(E)g_j,g_j\rangle=\operatorname{Tr}(E E_j)$ is real. Positivity of cross traces and $\operatorname{Tr}E=2s$, $\operatorname{Tr}E_j=2$ imply
$$
 \sum_j y_j\operatorname{Tr}(E E_j)
 \ge x\operatorname{Tr}E^2+\sum_j(y_j-x)\operatorname{Tr}E_j^2
 \ge [xs^2+T-sx]/20\ge cT,
$$
using $T\le sd$. On the left of the identity subtract $T\langle Z,\Gamma(E)Z\rangle$ and apply Cauchy to the two centered vectors, with bound $\sqrt{vT}L_*$. This proves (6).

## Combining (6) with the removal inequalities

Use [H, The excess above a cutoff] at $m=40$. At degrees 31 and 32, after $i+1$ removals a nonzero output occupies at least $15-i$ canonical pairs, so there are at most $25+i$ choices for restoration. Thus [H, (5)] gives at degree 32
$$
 T_i^2\le T_{i-1}\big(T_i+b_i' T_{i+1}+E_i'/i\big),\qquad
 b_i'=1-\frac{2(i+1)}{i(25+i)},\qquad 1\le i\le16 .
$$
At $i=1$ we can **add $vT$ on the left**. Indeed the first Cauchy step in [H] bounds $T^2$ by $\|HZ\|^2=T^2+vT$, and the commutation and Gaussian estimate that follow bound this latter quantity. No covariance bound at subsequent depths is assumed.

At degree 31 the same inequality through depth 15 gives the ratio bounds $B_{16}=0$,
$$
 B_i=1+b_i' B_{i+1}+(31-2i)e/i,\qquad i=15,\ldots,1.
$$
This follows by descending induction using $\Gamma(E)\preceq(31-2i)eI$ on its outputs. By diagonalizing $E$ and commuting orbital removals through the words as in [H], $E_i'\le B_i E_{i-1}'$ at degree 32.

For a closed interval $l\le v\le u$, allowing $u=+\infty$, iterate from $t_1,z_0$:
$$
\begin{aligned}
 z_i&=\min\{(32-2i)e,\ B_i z_{i-1}/t_i\},\\
 z_1&\leftarrow\min\{z_1,\ z_0-c+L_*\sqrt{u/t_1}\}
              &&\text{at step 1 only if }u<\infty,\\
 t_{i+1}&=(t_i-1-z_i/i+l\,1_{\{i=1\}})/b_i'.
\end{aligned}
$$
While $t_i>0$ these give $T_i/T_{i-1}\ge t_i$ and $E_i'/T_i\le z_i$ by induction. In every case all next $t$ through $t_{17}$ are strictly positive. This is impossible since $T_{17}=0$, proving (4).

Both programs first try the whole nonnegative line. Where needed the first verifies $v\ge9$ separately and bisects $\sqrt v\in[0,3]$ until all cells pass, using the upper endpoint times the rounded-up root of $1/t_1$ in (6). It descends for $B_i$ and rounds each next $t$ down on the first grid above. The second checks $v\ge16$ separately where needed and trisects $v\in[0,16]$, using the root of $L_*^2u/t_1$. It expands the recurrence for $B_i$ as a sum with weights $\prod_{k=i}^{j-1}b_k'$ and rounds each $z_i/i$ up and each next $t$ down on the second grid. The 779 mode counts require 826 and 858 accepted intervals respectively, including the unbounded pieces.

# Finishing the comparison

Use precisely the integer rows of [U, Integer certificates] for $r=7$ and $m>32$, including the move exclusions stated above. For clarity, after the five norming equations use $F-f$, the constant 1, mixed transfer and rectangular rows, scalar moves, the self bound on slot 0, even self weights (using $Z$ on the last slot), the high square projections on $Z$, the square projection Grams, compressed order-two and full order-four and order-six removal Grams, then the three cubic groups with the stated one-pair comparisons. Use the final cap $d$ for $D$.

End with the two scalar rows of [U, (5)] for $a=0,33/50$, that is, with $p=2/13$, $J=\Gamma(\rho-2I/5)/2$ acting on two-forms,
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)]\ge0 .
$$
These follow from (4) as in [U]. Specifically at eigenvalue $y>x$, the expectation of $J$ is at least $y/25-2/5$ by the restoring count. For $J^2$ use $u=9/25$ at P and $\gamma/[8(x-1)]$ otherwise. The latter follows from the one-body bound on a single mode, also implied by (5). The squared norm cost on that eigenvector is thus at most
$$
 (y-p)^2+2a(y-p)(2/5-y/25)+a^2u\le(d-p+at)^2 .
$$
The left expression increases up to $d$ since $x>p$, $a<25$ and $d\le10$. The endpoint test passes even without the $a^2 t^2$ on the right. Append $\Delta-\alpha$ when $\alpha>0$.

The file **covar32.jsonl.gz** consists of seven lines in table order
$$
 [7,40,\text{case},h,100x,1000\alpha,10000t,V',W,D',J',Y].
$$
Note the factor **100** on $x$. As in [U], $V'$ gives $\sigma$ and three overlap bounds scaled by $10^9$; $W$ gives the six initial caps as fractions. Multiply the entries of $Y$ outside the zero-based list $J'$ by $D'>0$. The first five multipliers are unrestricted. All others form positive definite matrices (including scalars), reading lower triangles by rows, reflecting and pairing by trace. The sum is identically zero including its constant coefficient. Two independent exact computations give 5641 entries, 1574 positive definite blocks, 2673 positive pivots and 798 vanishing coordinates. The constant row 1 contributes strictly positively and all other contributions are zero or nonnegative, a contradiction. This eliminates every nonpaired maximizing triple and proves the theorem.

## Reproduction

Keep the earlier programs alongside the new files and the certificates compressed. Use Python 3.10+ with assertions enabled. The replay optionally uses gmpy2. Only the last diagnostic requires NumPy.

~~~sh
python3 -B verifycovar32.py
python3 -B replaycovar32.py
python3 -B checkcovar32.py
python3 -B checkcovarforms32.py
~~~

The bounds in the note use exact rational arithmetic. The first two verifications use raw traces and transfer weights with opposite elimination orders. The controls evaluate 5635 paired entries at ordinary caps, 189 determinant move comparisons, seven shifted rows, six purity rows, 70 cap differences and 18 boundary probes. They compare eight grouped projections with both polynomial expansions and reject 56 damaged data or coverage inputs and two polynomial changes. The final numerical test checks the covariance identity on 15 complex examples and detects 30 sign or transpose changes. Numerical optimization and sample tests are not used to infer inequalities.

\newpage

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/6a44391fca33473d8b7003a5bf6c941e5e3f9918/complete30.pdf).
* [T] [Degree 32, excess polynomial and comparison rows](https://github.com/DelicateNorman/pc-90157/blob/6a44391fca33473d8b7003a5bf6c941e5e3f9918/thirtytwo.pdf).
* [M] [Individual occupation and partial sums](https://github.com/DelicateNorman/pc-90157/blob/6a44391fca33473d8b7003a5bf6c941e5e3f9918/major32.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/6a44391fca33473d8b7003a5bf6c941e5e3f9918/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/6a44391fca33473d8b7003a5bf6c941e5e3f9918/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/6a44391fca33473d8b7003a5bf6c941e5e3f9918/unequal32.pdf).
