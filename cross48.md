---
title: "Averaging unequal degrees: sharp Yang pairing for all even cuts in 48 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use the usual exterior product on $\mathbb C^{48}$, with increasing determinants orthonormal and inner products linear in the second variable. For $i+j+k=24$, $i,j,k>0$, let $F$ maximize $|[ABC]|^2$ over arbitrary unit complex forms of degrees $2i,2j,2k$. Brackets take the coefficient of volume.

**Theorem.** For every such triple,
$$
 F=f=\binom{i+j}i\binom{i+k}i\bigg/\binom{24}i .
$$
Exactly the common paired powers maximize, up to phases and choice of orthonormal basis. These are $P_i,P_j,P_k$ with
$$
 P_a=\omega^a/(a!\sqrt{\binom{24}a}),\qquad
 \omega=\sum_{\ell=1}^{24}e_{2\ell-1}e_{2\ell}.
$$
Signed conjugate complementation of the last position and singular value maximization at the first two give the sharp largest eigenvalue in [Q] at trace $\binom{2(i+j)}{2i}$. The optimizing states are exactly $P_{i+j}$ up to unitary and phase. Together with [B], this proves the conjectured bound through 48 orbitals. We do not claim the unrestricted dimension conjecture.

The five cases using the new spectral estimate have the following values and distinct traces over permutations.
$$
\begin{array}{c|c|rrr}
 (i,j,k)& F & \multicolumn{3}{c}{\text{traces}}\\\hline
 (6,7,11)&68952/437&9657700&548354040&3796297200\\
 (6,8,10)&78078/437&30421755&225792840&7307872110\\
 (6,9,9)&325325/1748&86493225&9075135300&\\
 (7,7,10)&252824/1311&40116600&1391975640&\\
 (7,8,9)&92950/437&145422675&471435600&2203961430
\end{array}
$$

# Reduction

Use the largest-ratio argument and certificate system of [A,B] at $m=24$ only. The two earlier papers and the integer data **cross48.json** are parts of this proof. The trial value follows by counting. Include triples with a zero at ratio one. For positive slots the two-particle theorem [R], two four-form result [E] and balanced result [C] settle triples with a one, with two twos, and $(8,8,8)$, respectively, including equality. Of 48 sorted positive triples, test the remaining 35:
$$
 2\le i\le j\le k,\qquad j\ge3,\qquad i<k,\qquad i+j+k=24 .
$$

Suppose such a triple has largest ratio $R=F/f$ and a nonpaired maximizer. As in [A], polarize to identical inputs at repeated degrees. Indeed at fixed other slot the parallelogram identity applied to the two squares in $4AB=(A+B)^2-(A-B)^2$ gives a diagonal maximum. A paired diagonal maximum would force the original maximum paired by simplicity at that fixed slot [A, Paired overlap].

Write the three half-degrees as $k_i$ and inputs as $X_i$ for $1\le i\le3$, now indexing by **position**, including repetitions. Fix the volume positive. Use $L_g$ for multiplication by $g$, $\iota_g=L_g^*$, $*$ for signed conjugate complementation, $R_s(X)$ for the Gram matrix of rows of the increasing $s$-split, and $\rho_X=R_1(X)$. By norming as in [A, (2)], each slot functional is $\sqrt F\langle X_i,\cdot\rangle$ and $\sum_i\rho_{X_i}=I$ by counting any given orbital. The individual one-body matrices need not be scalar.

# A spectral estimate for the five listed cases

Use the following operators on two-forms:
$$
 U=\tfrac13\sum_i R_2(X_i),\qquad
 D=\tfrac13\sum_i R_2(*X_i)=U+I/3,\qquad d_1\ge d_2\ge\cdots\ge0
$$
where $d_j$ are the eigenvalues of $D$. The identity follows from the mean one-body matrix $I/3$ by the split formula of [A, Shared third moments]. Thus $U,D$ measure the **mean** squared norms of removal and creation. Put $H=279/50,\ \xi=5/2$. We prove
$$
 d_1\le H,\qquad
 \operatorname{Tr}\big((D-hI)^2(\xi I-D)\big)+(H-h)^2(H-\xi)\ge0
 \quad(h=420/1000,435/1000).
 \tag{1}
$$

## Simultaneous overlaps

In any fixed-volume paired basis put $z_i=\langle P_{k_i},X_i\rangle$, $x_i=|z_i|$ and $w=2\operatorname{Re}(z_1z_2z_3)$. For each ordering $i,j,l$ of the positions put
$$
 r_i=\frac{k_j k_l}{(24-k_j)(24-k_l)},\qquad T=\frac{3\sigma}{2-\sigma}.
$$
Use $\sigma,\eta_i$ from the parameters of [A], with their inequalities checked in the final calculation. Thus $x_i\le\eta_i<T$ and the real sum of the three overlaps after phase changes of product one is at most $T$ [A, Paired overlap]. Make $z_i$ nonnegative and optimize the opposite phases on the other two positions. The maximum sum is then $x_i+|z'_j+\overline{z'_l}|$ for the rephased overlaps. Squaring after subtracting $x_i$ and multiplying by $x_i$ gives
$$
 w\le x_i\left((T-x_i)^2-x_j^2-x_l^2\right).
$$
The result holds also at $x_i=0$.

Testing the slot functional at $P_{k_i}$, the relative factors on positive levels are at most $\sqrt{r_i}$ [A]. Consequently, for $\lambda=\sqrt R\ge1$,
$$
 |\lambda\overline{z_i}-z_j z_l|^2\le r_i(1-x_j^2)(1-x_l^2).
$$
Expanding and dividing by $\lambda$ now gives
$$
 x_i^2+\min\{0,x_j^2 x_l^2-r_i(1-x_j^2)(1-x_l^2)\}\le w\le 2x_1x_2x_3 .
$$

Here are rational bounds $\sum_i x_i^2\le P$; entries for $\sigma,\eta_i,P$ are in thousandths.
$$
\begin{array}{c|r|rrr|r|r}
 (k_1,k_2,k_3)&\sigma&\eta_1&\eta_2&\eta_3&P&\text{leaves}\\\hline
 (6,7,11)&634&648&604&497&1060&1\\
 (6,8,10)&610&644&562&506&820&27\\
 (6,9,9)&600&642&527&527&740&90\\
 (7,7,10)&589&593&593&496&740&50\\
 (7,8,9)&555&585&544&511&580&611
\end{array}
$$
For reproducibility start with the box $[0,\eta]$. In a box $[a,b]$ accept if $\sum b_i^2\le P$. Otherwise use the three lower bounds on $w$ at $a$ (the expressions increase in each coordinate). For upper bounds take $2\prod b_i$ and, for each $i$, the larger of $a_i V_i,b_i V_i$, where $V_i=(T-a_i)^2-a_j^2-a_l^2$. Discard if any lower bound exceeds any upper bound. Otherwise bisect, cycling through coordinates starting at 1. All leaves accept or discard at depth at most 45, as checked by mean48.py.

## The leading eigenvalue

Let $g$ be a top unit eigenvector, in paired coordinates [R, Lemma 5.7] with nonnegative coefficients $w_t$ of squared sum one; $S=\sum_t w_t$. Volume can be fixed by an overall phase change of $g$. For $u=d_1-1/3$,
$$
 3u S^2\le 3\langle\omega,U\omega\rangle
 \le Z=\sum_i k_i(25-k_i)-24(3-P).
$$
The first estimate retains $g$ in the spectral expansion. In the second the squared lowering factors at level $l$ on $X_i$ are $(k_i-l)(25-k_i-l)$, dropping by 24 at the first step.

For the reverse constraint apply the weighted creation estimate [A, (7)] to each $X_i$ at this same $g$. It applies to any direction: for each determinant let $J,Q$ sum respectively $w_t,w_t^2$ over occupied pairs with half weight for singles. The creation norm squared is at most the expectation of $1+SJ-J^2-Q$, by Cauchy–Schwarz on possible added pairs with weights $w_t$ (ignore zeros). Indeed if $O,E,L$ are the weight sums on whole, empty and single pairs, the cost is $OE$ plus the square sum on empties, and $OE\le J(S-J)$. In the equal mixture over the three inputs, $J,Q$ have means $S/3,1/3$. Hence
$$
 d_1\le 2/3+2S^2/9.
$$
For all five rows $Z<(27/2)(H-1/3)(H-2/3)$, contradicting $d_1\ge H$.

## Eigenvector coordinates in the mean

For a unit eigenvector $g$ at $d\ge\xi$ we claim
$$
 \rho_g\preceq G(d)I,\quad
 G(d)=\frac{a+\tau u}{a+(u-a)^2/(1-a)+\tau u^2/a},\quad
 u=d-1/3,\quad a=1/3,\quad \tau=17/19.
 \tag{2}
$$
We adapt [D, Coordinate bound] to a direct sum. Write $W=(X_i/\sqrt3)_i$, using multiplication and removal componentwise. In paired coordinates write $g=rP_0+v$ at any one pair $P_0$, $r\ge0$. Set $Z=\iota_{P_0}W$, $z=\|Z\|^2\le a$ and let $Y$ be the part avoiding both orbitals, so $\|Y\|^2=1-2a+z\le1-a$. Since $Ug=ug$, comparing $\iota_g W$ with $Z$ yields
$$
 (u-z)r=\langle Y,vZ\rangle,\qquad
 u^2 r^2\le a(u-\|\iota_v Z\|^2).
$$
Indeed the part containing the pair has squared norm $\|\iota_v Z\|^2$, and $Z$ avoids it. With $\Gamma(K)=\sum K_{ij}L_{e_i}\iota_{e_j}$, we have
$$
 \|\iota_v Z\|^2\le(19/2)\langle Z,\Gamma(\rho_v)Z\rangle.
$$
In component $i$, removal outputs have degree $2k_i-4$, so on 23 remaining pairs there are at most $25-k_i\le19$ choices per output. Use Cauchy–Schwarz, counting both orbitals of each occupied pair. The commutator $[\iota_v,L_v]=\|v\|^2 I-\Gamma(\rho_v)$ gives
$$
 \frac{(u-a)^2 r^2}{1-a}\le\|vZ\|^2
 \le a(1-r^2)+\tau(u-u^2r^2/a).
$$
This proves (2) since the squared pair coefficients are exactly the one-body eigenvalues, each twice.

For $z=d-5/2\ge0$, $G=4(102z+259)/(1908z^2+7812z+8197)$. Differentiating gives strictly positive numerator coefficients for $-G'$ and $G''$ with positive denominators.

## Simultaneous removal in several directions

We prove
$$
 \sum_{j=1}^s d_j<L_s=H+(s-1)\xi\quad(2\le s\le19,\ d_s\ge\xi),
 \qquad d_{20}<\xi .
 \tag{3}
$$
For the last case put $L_{20}=20\xi$. Suppose one test fails. Take the first $s$ orthonormal eigenvectors $g_j$; all their eigenvalues are at least $\xi$. By (2),
$$
 E=\sum_j\rho_{g_j}\preceq eI,\qquad
 e=\begin{cases}
 (s-1)G(\xi)+G(H)&s<20,\\
 20G(\xi)&s=20 .
 \end{cases}
$$
Indeed for $s<20$ sum the chord upper bound for the convex decreasing $G$ on $[\xi,H]$, using $\sum_{j=1}^s d_j\ge L_s$.

For a form $W$ of degree $p=2k$ or $2k-1$, $6\le k\le11$, let $W_I$ range over all ordered words of length $r$ in $\iota_{g_j}$ applied to $W$. Include the empty word and write
$$
 T_r(W)=\sum_I\|W_I\|^2,\qquad E_r(W)=\sum_I\langle W_I,\Gamma(E) W_I\rangle .
$$
We use the word bound [B, (5)] with the dimension adjusted to 48. For $1\le r\le\lfloor p/2\rfloor$,
$$
 T_r^2\le T_{r-1}(T_r+c_r T_{r+1}+E_r/r),\qquad
 c_r=1-\frac{2(r+1)}{r(25-k+r)}>0 .
 \tag{4}
$$
To recall why, Cauchy–Schwarz on words of length $r-1$ with $\sum_j L_{g_j}\iota_{g_j}$, followed by the commutator as in [B], gives the right side with parentheses $T_r+T_{r+1}-D_r$. Here, with $G_j$ the skew coefficient matrix of $g_j$,
$$
 D_r=\sum_{|I|=r-1}\sum_{l,j}
 \langle\iota_{g_l} W_I,\Gamma(G_jG_l^*)\iota_{g_j}W_I\rangle .
$$

For $g$ uniform on the complex unit sphere of the span, the expectations of $\|\iota_g^{r+1} W\|^2$ and $\langle\iota_g^r W,\Gamma(\rho_g)\iota_g^r W\rangle$ are proportional by the same factor to $(r+1)T_{r+1}$ and $E_r+rD_r$, respectively. The common factor is $r!/[s(s+1)\cdots(s+r)]$, pairing the marked coordinates together or to the words as in [B]. When removing from $\iota_g^r W$, each output permits at most $24-\lceil p/2\rceil+r+1=25-k+r$ choices. Thus the first expectation is at most $(25-k+r)/2$ times the second by the same counting as in (2). Substitution gives (4).

From $E_r\le(p-2r)eT_r$, backward induction in (4) gives $T_r\le B_{p,r}T_{r-1}$ with
$$
 B_{p,\lfloor p/2\rfloor+1}=0,\qquad B_{p,r}=1+c_r B_{p,r+1}+(p-2r)e/r.
$$
Now take $W=X_i$ and $k=k_i$, and put $t_i=\operatorname{Tr}(E\rho_{X_i})$. Then $\sum_i t_i=2s$. Decomposing $E=\sum_l v_l v_l^*$, the single removals commute with the word operators, so for $1\le r\le3$,
$$
 E_r(X_i)=\sum_l T_r(\iota_{v_l}X_i)\le t_i\,C_r,\qquad
 C_r=\prod_{j=1}^r B_{2k-1,j}.
$$

## A linear bound in the occupation

Take $A_4=B_{2k,4},\ b_4=0$. Given $T_{r+1}\le A_{r+1}T_r+b_{r+1}t_i$, use
$$
 2y_r T_r-y_r^2 T_{r-1}\le T_r+c_r T_{r+1}+E_r/r
$$
from (4) by completing the square (if $T_{r-1}=0$, all later word sums vanish). Then $T_r\le A_r T_{r-1}+b_r t_i$ for the following choices at $r=3,2,1$:
$$
 q_r=2y_r-1-c_r A_{r+1}>0,\qquad
 A_r=y_r^2/q_r,\qquad b_r=(C_r/r+c_r b_{r+1})/q_r .
$$

Use $y_r=((20-s)a_r+(s-2)z_r)/180$ with the following integers.
$$
\begin{array}{c|rrr|rrr}
 k&a_1&a_2&a_3&z_1&z_2&z_3\\\hline
 6&58&47&38&280&169&104\\
 7&66&55&47&346&221&147\\
 8&73&63&55&411&275&193\\
 9&80&70&62&474&329&240\\
 10&85&76&68&536&383&288\\
 11&90&81&74&593&435&335
\end{array}
$$
All denominators $q_r$ are positive. Writing $A_1(k_i),b_1(k_i)$ for these outputs, we now have
$$
 L_s\le\sum_{j=1}^s d_j
 =\frac{s+\sum_i T_1(X_i)}3
 \le\frac{s+\sum_i A_1(k_i)+2s\max_i b_1(k_i)}3<L_s.
$$
The final strict check is rational. The floors of 1000 times the gaps (left endpoint $L_s$ minus the computed upper bound) are as follows, taking the minimum over $2\le s\le20$ and also showing the last test separately:
$$
\begin{array}{c|rrrrr}
 &(6,7,11)&(6,8,10)&(6,9,9)&(7,7,10)&(7,8,9)\\\hline
 \min&246&157&136&133&89\\
 s=20&1908&1861&2002&1851&1947
\end{array}
$$
This proves (3). Hence the total excess $\sum_j(d_j-\xi)_+$ is at most $H-\xi$: there are at most 19 positive terms, and we use $d_1\le H$ for a single term. On these terms $(d_j-h)^2\le(H-h)^2$; the smaller eigenvalues contribute nonnegatively to the trace in (1). This proves (1).

# Exact certificates and conclusion

Use the ten parameters (in thousandths), terms and signs in **cross48.json** for each of the 35 tests. The comparison, weight blocks, symmetric trace moments and rows are those of [A] and the **zero** row and order range through 16 for **M** of [B]. The row **lost** of [B] is not used. The only additions, for the five cases in (1), are:

* **mean** is the matrix row $\mathcal L(HI-D)$ of [A, Shared third moments]. In that basis $D=(I+\sum_i U_{2k_i})/3$ where $U_{2k_i}=R_2(X_i)$; count repeated inputs twice. The row is positive semidefinite by (1).
* **tail** $j$ is the scalar left side of the trace inequality in (1), $h=j/1000$. Use $j=435$ for $(7,8,9)$, 420 for the other four. The additive term multiplies the constant column. As in [A], real traces of three Hermitian factors are symmetric without assuming commutation.

Verify the parameters as in [A] and the two new rows as above. Scalar multipliers are nonnegative except on the equalities **one**, **f**, **zero**, and every supplied symmetric matrix multiplier has strictly positive elimination pivots. Sum the products of scalar rows and the trace pairings of matrix rows with their multipliers. Every cubic coefficient cancels exactly. For each normalized weight block take the maximum of its remaining coefficients and sum these maxima with the constant to obtain an upper bound $B$. The counts and sign margin with unscaled multipliers are
$$
\begin{array}{c|r|r|r|r}
 \text{tests}&\text{terms}&\text{cubics}&\text{weights}&\lfloor\min(-B)/10^{15}\rfloor\\\hline
 35&3975&1025&1683&425405
\end{array}
$$
Each upper bound is negative, contradicting the nonnegative sum. Thus the largest ratio cannot exceed one, since otherwise every maximizing triple there would be nonpaired and would require a test. With all ratios one, the contradictions exclude nonpaired maximizers in each tested case as well.

Run verify48.py with assertions enabled; it uses mean48.py and verifycross.py with exact fractions. The separate replay48.py uses replaycross.py with polynomial division, string inversion and alternating projection, comparing every weight coefficient up to block constants. The controls in check48.py include an alternative phase subdivision, inversion of 114 three-by-three systems, paired tests and corrupted inputs. Numerical optimization is unnecessary for verification.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/539ecf44f9f879e40f6a37990adc6743686c42fd): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/539ecf44f9f879e40f6a37990adc6743686c42fd/cross42.pdf); [B] [A vanishing projection and a cubic spectral bound in 44 and 46 orbitals](https://github.com/DelicateNorman/pc-90157/blob/539ecf44f9f879e40f6a37990adc6743686c42fd/cross46.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/539ecf44f9f879e40f6a37990adc6743686c42fd/extension.pdf); [C] [Balanced 42 and 48 orbitals](https://github.com/DelicateNorman/pc-90157/blob/539ecf44f9f879e40f6a37990adc6743686c42fd/balanced48.pdf); [D] [Balanced 72 orbitals](https://github.com/DelicateNorman/pc-90157/blob/539ecf44f9f879e40f6a37990adc6743686c42fd/balanced72.pdf).
