---
title: "Yang pairing in 54 orbitals: 59 sharp triples and two strict bounds"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Work in $\mathbb C^{54}$ with increasing determinants orthonormal, ordinary exterior multiplication and inner products linear in the second argument. Brackets take the coefficient of unit volume. For $s=(i,j,k)$ with $i,j,k>0$ and $i+j+k=27$, write
$$
 F_s=\max|[ABC]|^2,\qquad
 f_s=\binom{i+j}i\binom{i+k}i\bigg/\binom{27}i,\qquad R_s=F_s/f_s ,
$$
over arbitrary unit complex forms of degrees $2i,2j,2k$. The order is immaterial. The common paired powers $P_i,P_j,P_k$ attain $f_s$ by counting, where
$$
 P_l=\frac{\omega^l}{l!\sqrt{\binom{27}l}},\qquad
 \omega=\sum_{t=1}^{27}e_{2t-1}e_{2t}
$$
in an orthonormal basis. Signed conjugate complementation in the third slot and singular value maximization in the other two show that $F_s$ is the sharp maximum in [Q] at trace $\binom{2(i+j)}{2i}$.

**Theorem.** For all but two of the 61 sorted positive triples, $F_s=f_s$, with maximizing inputs exactly the paired powers in a common basis up to separate phases, hence maximizing states exactly the unitary and phase orbit of $P_{i+j}$. For the two exceptions we prove
$$
 1\le R_{(5,11,11)}<\frac{1003}{1000},\qquad
 1\le R_{(8,9,10)}<\frac{101}{100}.
$$
We do not establish equality in these last two cases. The 59 sharp cases comprise the two-particle theorem and earlier results on two four-forms and balanced triples, plus 44 cases proved here. The earlier result [S] covers all even cuts through 52 orbitals.

Here are examples, including both remaining cases. The column $f_s$ is a trial value, sharp in the first four rows. Traces are distinct values over permutations.
$$
\begin{array}{c|r|rrr}
 s& f_s&\multicolumn{3}{c}{\text{traces}}\\\hline
 (2,12,13)&245/9&20475&27405&121548660036300\\
 (6,10,11)&346528/1035&225792840&548354040&513791607420\\
 (7,10,10)&1322464/3105&1391975640&137846528820&\\
 (8,8,11)&50388/115&601080390&22239974430&\\\hline
 (5,11,11)&81536/345&64512240&2104098963720&\\
 (8,9,10)&165308/345&2203961430&7307872110&33578000610
\end{array}
$$

# Weighted comparison

We use [A,B,S] and the integer data **cross54.json** as parts of this proof. We add a trace estimate using the reciprocal of the mean pair creation operator. This retains information about all eigenvalues, not just those above the excess threshold in [S].

Set $w_s=1$ except for $1003/1000$ at $(5,11,11)$ and $101/100$ at $(8,9,10)$, also in any order. Include triples with a zero with ratio and weight one. Those with a one, two twos or all entries equal are settled by [R,E,F], including equality. The 46 tests are
$$
 2\le i\le j\le k,\qquad j\ge3,\quad i<k,\quad i+j+k=27.
$$
Assume a tested triple $s$ attains the largest $R_s/w_s$ and admits a nonpaired maximizing triple. Thus with $F=F_s$, $f=f_s$, $R=R_s$ and $F_*=w_s f$,
$$
 F\ge F_*,\qquad F_{s'}\le R f_{s'}\,w_{s'}/w_s . \tag{1}
$$
The first uses known ratios and weights one. As in [W], this is a single comparison, without assuming any unresolved case has ratio one.

As in [A], polarize to identical inputs at repeated positions. At fixed third input, the parallelogram identity and $4XY=(X+Y)^2-(X-Y)^2$ yield a diagonal maximum. If it were paired, the paired third input would force the original maximum paired too, by simplicity of the top level [A, Paired overlap].

Use actual degrees $a,b,c$ in any order from $(2i,2j,2k)$ and inputs $X_a,X_b,X_c$. Sum over **positions**, including repetitions, unless specified otherwise. Write $N=54$, $m=27$, $R_l(X)=X_l X_l^*$ for the row Gram matrix of the increasing split, $\rho_X=R_1(X)$, $L_g$ for left multiplication, $\iota_g=L_g^*$, and $*$ for signed conjugate complementation. After fixing positive volume, norming gives $\sqrt F\langle X_a,\cdot\rangle$ as the slot functional. Thus $\sum_b\rho_{X_b}=I$ by counting a given orbital.

# A reciprocal trace inequality

On the two-form space of dimension $n=\binom{54}2$, define
$$
 U_b=R_2(X_b),\qquad D_b=R_2(*X_b),\qquad
 U=\tfrac13\sum_b U_b,\qquad D=\tfrac13\sum_b D_b=U+\alpha I,\quad \alpha=1/3 .
$$
Indeed $D_b=I-2H_b+U_b$ with $2H_b$ the sum of the actions of $\rho_{X_b}$ on the two orbitals [A]. In particular $D$ is positive definite even when the individual $D_b$ are singular.

For a fixed position $b$, let $a,c$ be the other positions in increasing order. Use the maps of [A, Shared third moments]
$$
 W_bg=gX_b,\quad N_{b,a}g=*((\iota_g X_a)X_c)/\sqrt F,\quad
 N_{b,c}g=*(X_a(\iota_g X_c))/\sqrt F.
$$
Their identities $W_b^*W_b=D_b,\ W_b^*N_{b,a}=U_a,\ W_b^*N_{b,c}=U_c$ follow by duality and norming. The Gram matrix of the last two maps in the Hilbert–Schmidt inner product is $G_b/F$, with $G_b$ the two-by-two matrix $G$ of [A] at $r=2$. Thus
$$
 B_b=\frac{G_b-(F-F_*)v_bv_b^t/\binom{N-b}2}{F_*}
 \succeq G_b/F,\qquad
 v_b=(\tbinom a2,\tbinom c2)^t .
$$
Indeed projecting off $W_b$ gives $G_b-Fv_b v_b^t/\binom{N-b}2\succeq0$, and $F\ge F_*$.

**Lemma.** With $\mathbf 1=(1,1)^t$, one has
$$
 \frac1{12}\sum_b\mathbf 1^t B_b\mathbf 1\ \ge\
 \operatorname{Tr}(U D^{-1}U)=\sum_j\frac{(d_j-\alpha)^2}{d_j}, \tag{2}
$$
where $d_j$ are the eigenvalues of $D$.

**Proof.** For any unit eigenvector $g$ at $d$, stack the three vectors $W_bg$ in a direct sum. Their squared norm sums to $3d$. The inner product with the stack of $(N_{b,a}+N_{b,c})g$ equals
$$
 \sum_b\langle g,(U_a+U_c)g\rangle=6(d-\alpha)
$$
since each position occurs twice. Therefore the latter stack has squared norm at least $12(d-\alpha)^2/d$ by Cauchy–Schwarz. Sum over an orthonormal eigenbasis and use the Gram bounds. This proves (2), including when two positions coincide.

Suppose now, for some $H>\xi>h>0$, that
$$
 d_1=\max_j d_j\le H,\qquad\sum_j(d_j-\xi)_+\le H-\xi .
$$
With $T=\operatorname{Tr}D$ and $V=\operatorname{Tr}(D-hI)^2$, (2) gives
$$
 \frac1{12}\sum_b\mathbf 1^t B_b\mathbf 1\ \ge\
 T-2\alpha n+\frac{\alpha^2}{h^2}
 \left(2hn-T+\frac V\xi-(H-h)^2\left(\frac1\xi-\frac1H\right)\right).
 \tag{3}
$$

Indeed
$$
 \frac{(d-\alpha)^2}d
 =d-2\alpha+\frac{\alpha^2}{h^2}\left(2h-d+\frac{(d-h)^2}d\right).
$$
Replacing the last denominator by $\xi$ is safe below $\xi$. Above it the increase inside parentheses is $(d-\xi)(d-h)^2/(\xi d)$, at most $(d-\xi)(H-h)^2/(\xi H)$ by monotonicity of $(d-h)^2/d$ there. This proves (3); no rank assumption or commutation among the individual operators is needed. The right side requires only first and second trace moments.

# Ten uses of the mean criterion

Only the ten cases below use (3). We apply [S, A dimension-dependent test for the mean spectrum] with $m=27$, $s_*=20$, $h=435/1000$ and $\xi=53/20$. These half-degrees are all at least six. Thus the coordinate constant is $\tau=10/11$, and the removal coefficients for $p=2k,2k-1$ use $c_r=1-2(r+1)/(r(28-k+r))$.

Use the following table, where $\sigma,\eta_1,\eta_2,\eta_3,P,H$ are in thousandths. The first four parameters use [A, Paired overlap], which needs just $R\ge1$ and nonpairing at a maximum. Thus the hypotheses still hold under (1). The last three columns are the number of terminal boxes for $P$ and the floors of 1000 times the minimum linear gap in [S, (4)] and the gap at $s=20$, respectively.
$$
\begin{array}{c|rrrr|rr|rrr}
 (i,j,k)&\sigma&\eta_1&\eta_2&\eta_3&P&H&\text{leaves}&\min&s=20\\\hline
(6,7,14)&687&689&650&509&940&6077&257&348&1408\\
(6,8,13)&664&686&610&506&860&6142&315&258&1040\\
(6,9,12)&647&685&575&511&780&6180&2257&194&816\\
(6,10,11)&638&684&546&525&780&6206&388&166&831\\
(7,7,13)&650&640&640&497&820&6148&257&244&1051\\
(7,8,12)&620&634&596&496&740&6199&252&168&827\\
(7,9,11)&597&630&557&505&660&6224&827&116&796\\
(7,10,10)&589&629&526&526&660&6237&381&120&922\\
(8,8,11)&579&585&585&498&620&6230&891&97&796\\
(8,9,10)&549&578&542&512&580&6249&394&84&875
\end{array}
$$
For the linear bounds in [S], set $y_r=((20-s)a_r+(s-2)z_r)/180$ with the following integers.
$$
\begin{array}{c|rrr|rrr}
 k&a_1&a_2&a_3&z_1&z_2&z_3\\\hline
6&58&48&38&263&160&99\\
7&67&56&47&326&210&140\\
8&75&64&55&389&262&184\\
9&82&71&63&452&315&230\\
10&88&78&70&513&367&277\\
11&93&84&76&573&420&324\\
12&98&89&82&629&470&371\\
13&102&93&87&683&519&416\\
14&105&96&91&731&565&460
\end{array}
$$

Explicitly, the phase boxes of [S, Simultaneous overlaps] give $\sum_l|\langle P_{k_l},X_{2k_l}\rangle|^2\le P$ in every common basis, with $k_l$ the half-degrees by position. The cap comparison is
$$
 \sum_l k_l(28-k_l)-27(3-P)<(27/2)(H-1/3)(H-2/3).
$$
Use $G$ of [S] with the above $\tau$, $e=(s-1)G(\xi)+G(H)$ for $2\le s<20$ and $e=20G(\xi)$ at 20. Compute the $B_{p,r}$ backward and the three steps of $A_r,b_r$ as in [S, The linear tests]. All division pivots $q_r$ are positive. The displayed gaps verify the comparisons and prove the two spectral hypotheses of (3). These are rational checks in mean52.py, using the box routine in mean48.py.

# Certificate instructions

Use the normalized weight blocks, split traces, square and rectangular projections, and symmetric third moments of [A], including all transfer inequalities at the same dimension. Use **M** through order 18 subject to $r\le\min(b,N-b)$ for each participating degree $b$; use the signed **zero** row of [B] at a repeated smaller degree. Neither **lost** nor any **P** order above 8 is used.

Here are all adjustments for (1). Put $\Phi(a,b,c)=f_{s'}w_{s'}/w_s$ with $s'=(a/2,b/2,c/2)$. In the notation of [A]:

* **F** is $F-F_*\ge0$; the **one**, **f**, **M**, **trans** and **zero** rows are unchanged.
* **tr** uses $\Phi(a-r,b+r,c) S_{i-r}(b,i)-f T_r(a,i)$, for $r=2,4,6,8,10$. Indeed $F\|\iota_g X_a\|^2=\|gX_bX_c\|^2$ by norming, so $f\|\iota_g X_a\|^2\le\Phi(a-r,b+r,c)\|gX_b\|^2$ for $r$-forms $g$ by (1). The **move** row takes this same ratio $\Phi/f$ at $r=2$.
* **P** uses $\Phi(b,r,N-b-r)/f$ multiplying the first block matrix for $r=4,6,8$. This follows by bounding squared creation by $R\Phi$ in [A]. The **inv** upper block is $B_b$ above. Other two-form matrix rows and individual cap tests are unchanged.
* For the ten listed triples use **mean**, **tail** $435$ of [S] and **res** $435$, the left minus right side of (3). In the basis of [A], $D=(I+\sum_b U_b)/3$. All additive constants multiply the constant column.

Each key in cross54.json is a tested triple joined by hyphens. Divide the first ten parameters by 1000 and check the overlap and cap conditions. Check strict positivity of the symmetric elimination pivots of all matrix multipliers and nonnegativity of scalar multipliers except for **one**, **f**, **zero**. Sum the scalar products and matrix trace pairings. Every cubic coefficient cancels exactly. Add to the constant the largest coefficient in each normalized weight block, giving an upper bound $B$ for a nonnegative quantity. For the unscaled integer lists:
$$
\begin{array}{r|r|r|r|r}
 \text{tests}&\text{terms}&\text{cubics}&\text{weights}&\lfloor\min(-B)/10^{15}\rfloor\\\hline
 46&5666&1385&2474&618472
\end{array}
$$
All upper bounds are negative. Thus a largest weighted ratio greater than one is impossible, since it would occur at a tested triple with a nonpaired maximizer. When the largest weighted ratio is one, neither exceptional triple can tie: a tie there still requires a nonpaired maximizer, since its weight is strictly larger than one. All other ratios are one, and now each weight-one test also excludes nonpaired equality. This proves the theorem.

# Reproduction

Run verify54.py (standard-library fractions), replay54.py (alternate polynomial and string reconstruction), and check54.py (separate phase subdivision, direct inversion of the removal bounds, tests of (3), paired controls and damaged inputs) with assertions enabled. No numerical optimization is needed.

One detail of the replay concerns equivalent trace expressions. The main calculation uses $D=U+I/3$. The replay computes $\operatorname{Tr}D^2$ from the nine complementary overlaps. After replacing each block mass by one in the scalar term, the latter expression differs from the former off the constraint space by
$$
 \frac19\sum_{i,j}(N-2j)M_1(i,j).
$$
Here $i,j$ are actual degrees summed over positions. Indeed for $L=\sum_i\rho_{X_i}-I$, the complementary expression squares $U+I/3-\Gamma_2(L)/3$, where $\Gamma_2$ sums the two orbital actions. Use $\operatorname{Tr}L=0$, $\operatorname{Tr}\Gamma_2(L)^2=(N-2)\operatorname{Tr}L^2$ and $\operatorname{Tr}(U_j\Gamma_2(L))=(j-1)\operatorname{Tr}(\rho_{X_j}L)$, as in [A]. This difference vanishes by **one**. The replay subtracts it explicitly and then checks equality of the two expansions column by column, with the full certificate compared up to block constants.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/a936935bd5f0ba380d7b5b9013f7db6630ce57a5): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a936935bd5f0ba380d7b5b9013f7db6630ce57a5/cross42.pdf); [B] [Vanishing projection in 44 and 46 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a936935bd5f0ba380d7b5b9013f7db6630ce57a5/cross46.pdf); [S] [A mean spectrum criterion in 50 and 52 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a936935bd5f0ba380d7b5b9013f7db6630ce57a5/cross52.pdf); [W] [Weighted comparison in 30 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a936935bd5f0ba380d7b5b9013f7db6630ce57a5/weight30.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/a936935bd5f0ba380d7b5b9013f7db6630ce57a5/extension.pdf); [F] [Balanced 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a936935bd5f0ba380d7b5b9013f7db6630ce57a5/balanced54.pdf).
