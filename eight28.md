---
title: "Eight out of twenty-eight fermions: sharp through 710 orbitals and a uniform comparison"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Take $2m$ orbitals, $m>14$, and arbitrary complex unit twenty-eight-forms $\Psi$. We use orthonormal increasing determinants, ordinary exterior multiplication, inner product linear in the second argument and the split reduction $R_h(V)=V[h]V[h]^*$ with entries of $V[h]$ given by $\langle e_I e_J,V\rangle$ at $|I|=h,\ |J|=\deg V-h$. Write
$$
 B_m=\max_\Psi\lambda_{\max}(R_8(\Psi)),\qquad
 f_m=1001\binom{m-10}4\bigg/\binom m4 .
$$
The trace is 3108105 as in [Q]. The cut retaining twenty particles has the same maximum and maximizers by transposition.

**Theorem 1.** For every $m>14$,
$$
 1\le B_m/f_m<207/199 .
$$
For $15\le m\le355$ the ratio equals one, and the maximizing states are exactly
$$
 P_{14}=\frac{\omega^{14}}{14!\sqrt{\binom m{14}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. We do not settle exact optimality beyond 710 orbitals.

For $j=(4,k,l)$ with $m=4+k+l$ write $F_j$ for the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ on complex unit forms of degrees $b_i=2j_i$, and set
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}
 =\binom{k+4}4\binom{l+4}4\bigg/\binom m4 .
$$
Both quantities are invariant under permutations. Counting gives $f_j$ on the normalized pairing powers $P_{j_i}$ of one common $\omega$. Maximizing first in the middle slot gives $\max\|A_0 A_2\|^2$. For fixed last slot the other two give the squared top singular value of the split at eight of $*A_2$ for signed conjugate complementation $*$. In particular $B_m=F_{(4,10,m-14)}$ and simultaneous pairing of every maximizing triple implies the state classification.

**Theorem 2.** Also $F_{(4,k,l)}=f_{(4,k,l)}$ throughout this table of inclusive intervals (no assertion about uniqueness in this table):
$$
\begin{array}{c|rrrrrrr}
 k&11&12&13&14&15&16&17\\
 l_{\min}&48&39&34&33&32&31&30\\
 l_{\max}&118&75&57&47&41&36&33\\\hline
 k&18&19&20&21&22&23\\
 l_{\min}&29&28&27&26&25&24\\
 l_{\max}&30&29&27&26&25&24
\end{array}\tag{1}
$$

# The scalar calculation

Take $X=A_0$, $Z=A_2$, with $k,l$ from (1) or $k=10,\ l\ge198$. Put $T_h=\operatorname{Tr}R_h(X)R_h(Z)$ for $0\le h\le8$; $T_0=1$. We use the nonnegative transfer weights $w_s$ of [W, (3)–(5)] and the rectangular projection norms $Q_h$ of [W,C]. In $w$ coordinates the formulas are
$$
 \begin{aligned}
 T_h&=\sum_{s=0}^8 w_s\sum_{i=0}^h(-1)^i
 \binom{8-s}i\binom{2l-s}i\binom s{h-i},\\
 Q_h&=T_h-\sum_{i=h+1}^8\frac{\binom ih^2}{\binom{2k+2i}{i-h}}Q_i,\\
 \|XZ\|^2&=\binom{2l+8}8 w_0 .
 \end{aligned}
$$
Indeed, by [W] the complement traces are
$$
 U_i=\sum_{h=0}^i(-1)^h\binom{8-h}{i-h}T_h
 =\sum_s \binom{8-s}i\binom{2l-s+i}i w_s.
$$
The first transform is its own inverse. Inverting gives the displayed formula for $T_h$ by Vandermonde, or it can be checked by expansion at the nine orders. In particular $\sum_s w_s=1$, and $U_8=\|XZ\|^2$.

Set $\rho=\binom{2l+8}8/f_j$. We solve the following identity in all nine coordinates for $R$ and eight coefficients $y_i$:
$$
 R\sum_{s=0}^8 w_s-\rho w_0
  = y_1 w_1+y_2 w_e+y_3 w_5+y_4 w_7
    +y_5 Q_1+y_6 Q_3+y_7 Q_5+y_8 Q_7 . \tag{2}
$$
When all $y_i$ are positive we obtain $F_j/f_j\le R$.

For (1) and $k=10,\ 198\le l\le341$ take $e=3$. In each of these 319 systems the solution is unique, $R=1$ and all $y_i>0$. This proves Theorem 2 and the value part of Theorem 1 for $212\le m\le355$. At equality all eight odd rows vanish, so the mixed list $T_1,\ldots,T_8$ agrees with the paired trial. Indeed the coefficient rows of those eight forms together with total mass are independent, and the trial is itself a maximizer.

## The change of row for the unbounded interval

Take $k=10,\ l=342+z$. The $w_3$ coefficient in the all-odd list is negative at $z=0$. Instead take $e=2$ in (2). Over $\mathbb Q(z)$ the nine reduced fractions in the order $R,y_1,\ldots,y_8$, with positive leading denominator coefficients, have degrees
$$
 \begin{array}{c|rrrrrrrrr}
 &R&y_1&y_2&y_3&y_4&y_5&y_6&y_7&y_8\\
 \text{numerator}&10&17&16&13&11&10&10&10&10\\
 \text{denominator}&10&10&10&10&10&10&10&10&10
 \end{array}
$$
All coefficients are positive. For $R=A/D$, $207D-199A$ has degree nine and all coefficients positive as well. Substitution in (2) gives an identity, so even if an elimination pivot could vanish on specialization this proves
$$
 B_m/f_m\le R<207/199,\qquad \lim_{z\to\infty}R=207/199 .
$$
The limit concerns this upper bound. A second verification with small integer arguments is given below.

## Equality at $212\le m\le355$

Return to $k=10$ and $e=3$. Use [E, Rigidity from a single mixed pair], including the proof there. That argument needs the mixed list just obtained, the sharp value on the neighbor $(4,9,l+1)$ (also [E]), and explicit signs. Replace its parameters by
$$
 \sigma=1-\frac{57}{10m},\qquad \eta=1-\frac{21}{2m}.
$$
For clarity we give the details of the transfer of that argument.

Write $x=4$, $p=m-k$, $s=\binom x2/\binom p2$, $t=\binom l2/\binom p2$ and $g_a=a(m-a)/(m-1)$. On a norming triple let $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)$, reusing $U$ now for operators. The first derivative identity for $X,Z$ gives uniform one-body occupations by [E]. Its derivative gives
$$
 U_0-sD_1=U_2-tD_1=B_0,\qquad b=\operatorname{Tr}B_0=\frac{xl}{p-1}.
$$
The move to the stated neighbor gives $U_1\preceq\beta D_2$ where $\beta=k(m+1-k)/((k+x)(l+1))$. Put
$$
 \begin{aligned}
 L&=1-1/\binom{2m}2,\quad G=k(m-k)/m,\quad d=(k+1)(m-k)/m,\\
 S&=s g_k/g_x,\quad T=t g_k/g_l,\quad M=\binom{2k}2/g_k,\\
 \delta&=1-\beta b/((1-\beta t)g_k),\qquad B=(S+T)\delta/(1+\delta).
 \end{aligned}
$$
At each of the 144 integers check the overlap signs [A, Caps at order two] for position 1 using $\sigma,\eta$ above, and
$$
 \beta t<1,\quad M>1,\quad 0<S,T,\delta,B<1,\qquad
 (1-B)G(1-\eta^2)> Ld(d+G)B(M-1). \tag{3}
$$
If simultaneous pairing fails, put $u=(\operatorname{Tr}B_0^2/b^2+L-1)/L$. By [E, (5)–(6)] uniform occupation and the overlap exclusion give
$$
 1-u\ge\frac{G(1-\eta^2)}{Ld(d+G)}.
$$
But the fixed second mixed trace and $U_1\preceq\beta D_2$ give $(1-B)(1-u)\le B(M-1)$ by [E, (7) and following]. This contradicts (3), proving equality classification on the stated interval.

# The remaining dimensions

For $15\le m\le50$ use [H, Theorem 1]. For $51\le m\le211$ we exclude a maximizing triple that is not simultaneously paired. Set $j=(4,10,m-14)$ and $F=F_j,\ f=f_j$. Phase the triple to positive volume. Thus $F\ge f$, each slot is normed by the other two, and $\sum_i R_1(A_i)=I$.

Use the rows and their proofs in [E, Certificates through Finite contradiction] with the following full specifications. The decompressed **band410.jsonl.gz** has one line per $m$, in increasing order:
$$
 [10,m,H,V,W_0,d',J,y],\qquad H=8\quad(m\le62),\quad H=6\quad(m\ge63).
$$
As in [E], $V/10^9$ gives $(\sigma,\eta_0,\eta_1,\eta_2)$ for the overlap tests of [A], and the six numerator-denominator pairs in $W_0$ give the caps $d_0,d_1,d_2,u_0,u_1,u_2$ on $D_i,U_i$ respectively. Check [A, (4)] with half-degrees $j_i$ and $m-j_i$ using the same $\eta_i$.

Use these moves of one pair, in order:

| Move | New half-degrees | Range and reason for sharp value |
|:---|:---|:---|
| $0\to1$ | $(3,11,l)$ | all, [H] |
| $2\to1$ | $(4,11,l-1)$ | only $63\le m\le133$, by (1) |
| $0\to2$ | $(3,10,l+1)$ | all, [H] |
| $1\to2$ | $(4,9,l+1)$ | all, [E] |

Indeed $l-1=m-15$, giving $48\le l-1\le118$ for the second move. Hence for each listed $i\to a$, by norming as in [E, (2)],
$$
 U_i\preceq\alpha_{ia}D_a,\qquad
 \alpha_{ia}=\frac{j_i(m-j_i+1)}{(j_a+1)(m-j_a)} .
$$
The comparison uses no other case of the present theorem.

Use these rows:

1. Take the five equations in the order of [E], then $F-f$ and 1. For $(s,t)=(0,1),(0,2),(1,2)$ in turn use $w_i,Q_i$ alternating at increasing odd $1\le i<b_s$, formed by the triangular rules there. Take the full square projection Grams $M_h$ at $1\le h\le H$, restricted to positions 0 and 1 only at order one. The orders are at most all $b_i$ and $2m-b_i$.
2. For each omitted position $a=0,1,2$ take its compressed $K_2(a)$ then its full $K_4(a),K_6(a)$ and, if $H=8$, the order-eight row below. The squared multiplication caps for four and six follow from [F,H].
3. Finally for each $a$ use the centered joint eight-by-eight congruence, then the five six-by-six sandwich matrices of [E], then its six-by-six tests on $\alpha_{ia}D_a-U_i$ for the moves into $a$ above, in table order. In particular use the centered $U_2$ itself.

## Removal at order eight

Use the same $G,v,D,P$ notation from [E, Removal] at $h=8$ with $s<t$ the remaining positions. Here we write $d=D=\binom{2m-b_a}8$; $P$ is the trace Gram of the order-eight reductions of $A_s,A_t,*A_a$. The real Hilbert–Schmidt Gram of the two removal maps and multiplication by $A_a$ is
$$
 \mathcal G=\begin{pmatrix}G/F&v\\v^t&d\end{pmatrix}.
$$
The formula applies to order eight as in [T]: the crossed entry of $G$ is $\sum_{i=8}^{b_s}(-1)^i\binom i8 T_i(s,t)$ for the mixed traces of [E]. Applying the adjoint of the multiplication map to the three maps on the left gives the Gram $P$ by norming.

* At $a=0$ take the full three-by-three $K_8(0)$ by the ordinary formula of [E] with $\lambda=f_{(4,4,m-8)}$, known by [H]. The upper block of $\mathcal G$ is enlarged by $(F/f-1)(G/F-vv^t/d)\succeq0$ before subtracting $P/\lambda$.
* At $a=1,2$ the squared multiplication norm is bounded by **$F$ itself**, since $(4,j_a,m-j_a-4)$ is a permutation of $j$. Thus $F\mathcal G-P\succeq0$. Use the last two rows and columns as a principal submatrix of
$$
 \frac1f\left(\begin{pmatrix}G&Fv\\Fv^t&Fd\end{pmatrix}-P\right).
$$
In particular this does not assume the desired value.

## Exact contradiction

Multiply the entries of $y$ at zero-based indices outside $J$ by $d'$. Use these integers as multipliers in row order with matrix multipliers given by lower triangles row by row, then reflected. Use trace products counting off-diagonals twice. The first five multipliers are free and all subsequent ones are strictly positive or positive definite. The counts of integers per line for $51$–$62$, $63$–$133$, $134$–$211$ are 631, 628, 607 respectively.

Every coefficient of the sum vanishes: the coordinates are 1, the 36 mixed traces, self traces through $4,H,H$ respectively by self symmetry, and the 35 real cubics of [E]. Thus the count is $76+2H$. But the constant row contributes strictly positively and all other terms are nonnegative, a contradiction. This proves the remaining equality assertions and finishes Theorem 1.

# Independent arithmetic and reproduction

Use Python 3.12 with assertions enabled and keep the data compressed. SymPy 1.14 is used by **pivot410.py**; the others need only the standard library, with optional gmpy2 for **replayband410.py**.

* **verifyband410.py** and **replayband410.py** check the finite contradiction in trace and transfer coordinates respectively as in [E]. Both verify 99,506 multipliers, 34,553 strict signs (scalars or positive pivots) and 14,216 zero coefficients. The two orientations of the cap tests give 483 of type II and 483 of type III. **checkband410.py** adds 554 move checks, 1,771 inequalities at 80-digit precision and 3,438 rejections of altered inputs.
* **pivot410.py** solves (2) exactly at the 319 points, checks (3) and the overlap signs at the indicated 144 points, and solves the unbounded case symbolically with 225 positive coefficients including the difference. **replaypivot410.py** checks the finite identities in the original traces by the opposite expansion [C, (3)] using the previously published **wide8.json** (the multipliers there are for $f_j$ times (2)). It tests the determinants directly for equality, and evaluates the comparison independently using the difference of the two scalar means and separate upper bounds as in [E, Reproduction].

For the unbounded case the latter script also gives a proof using only integer determinants. Form a matrix with **rows** minus total mass and the eight right-hand forms of (2), in that order in $w$ coordinates, clearing each $Q$ row by constant positive denominators. Compute $T$ by the $U$ inversion above and $Q$ by the explicit formula [C, (3)]. Let $D_*$ be its determinant times $1001\binom{l+4}4$, and $D_i$ the determinants replacing row $i$ ($0$ through $8$) by
$$
 -\binom{2l+8}8\binom{l+14}4\, (1,0,\ldots,0) .
$$
By Cramer's rule the ratios to $D_*$ give $R$ and the multipliers for the cleared rows. All determinants including factors have degree at most 44 in $z$: four $Q$ rows of degree at most eight and at most twelve more from the replacement. For $D_*,D_0,\ldots,D_8,207D_*-199D_0$, check the forward differences of orders 0 to 44 at $z=0$. Every nonzero difference is negative, including each order zero; the counts are $24,24,31,30,27,25,24,24,24,24,23$. The binomial basis is nonnegative on nonnegative integers, proving the signs. Five boundary controls include using $26/25$ instead of $207/199$, which fails for this certificate.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/ridge.pdf), Theorem 1.
* [E] [Eight out of twenty-two, twenty-four and twenty-six](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/band789.pdf).
* [T] [The twelve-particle reduction of twenty-six fermions](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/cuts67.pdf).
* [W] [Transfer weights and a general range](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/wide.pdf).
* [C] [Eight-particle scalar identities](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/central8.pdf).
* [Data] [Earlier multipliers](https://github.com/DelicateNorman/pc-90157/blob/e2cd01e2b2d791d0b75173797a8384661ec64201/wide8.json).
