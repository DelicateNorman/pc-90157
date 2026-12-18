---
title: "Eight-particle reductions of twenty-two, twenty-four and twenty-six fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For $n=11,12,13$ and every integer $m>n$, let $\Psi$ be an arbitrary unit complex $2n$-form in $2m$ orbitals. Use the split matrix at eight and its product $R_8(\Psi)$ with its adjoint, with increasing determinants orthonormal, as in [Q]. Its trace is $\binom{2n}8$. We use ordinary exterior multiplication and inner product linear in the second entry.

**Theorem.** The sharp bound is
$$
 \lambda_{\max}(R_8(\Psi))\le
 \binom n4\binom{m-n+4}4\bigg/\binom m4 .
$$
It holds also at the transposed cut $2n-8$. Equality is attained by the normalized pairing power
$$
 P_n=\omega^n/(n!\sqrt{\binom mn}),\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}.
$$
For every case of the theorem these are the **only** maximizing states, up to phase and a unitary change of basis. No pairing assumption is made on the competing states.

Equivalently, let $F_j$ be the maximum of the squared modulus of the coefficient of unit volume in $A_0A_1A_2$ on unit inputs of degrees $b_i=2j_i$, for positive half-degrees $j=(4,k,l)$ with $m=4+k+l$. We obtain
$$
 F_j=f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}
 \qquad (k=7,8,9,\ l\ge1),
$$
including permutations. The paired powers of a common $\omega$ attain $f_j$ by counting. Maximizing over the first two positions with the third fixed gives the largest squared singular value of the eight-particle split of $*A_2$ (signed conjugate complement). This proves the equivalence with $n=4+k$ and transfers simultaneous pairing to the claimed equality cases.

# Which triples enter the comparison?

Use [S, Theorem 2] for all $k=6$, and for
$$
 k=7,\ l\ge339;\qquad k=8,\ l\ge338;\qquad k=9,\ l\ge100.
$$
The first two thresholds give $m\ge350$; the third gives $m\ge113$. For $m\le50$ use [H, Theorem 1], which includes all equality cases. For $k=7$ these results already include equality on their ranges. For $k=8,9$ we will prove high-dimensional rigidity separately. The following table gives the dimensions for a joint finite argument; it deliberately includes $k=9$, $113\le m\le199$, to classify equality where the value alone was known:
$$
 \begin{array}{c|c}
 k & m\\\hline
 7,8 &51,\ldots,349\\
 9 &51,\ldots,199 .
 \end{array} \tag{1}
$$

We will show that the maximum is $f_j$ throughout (1) and that all maximizing triples there are simultaneous pairing powers in one orthonormal basis, up to separate phases. Suppose either conclusion fails. Fix such a dimension and take the largest $R=F_j/f_j$ among (1) at this $m$. If $R>1$, a maximizing triple attaining that ratio cannot be simultaneously paired. If $R=1$, take a nonpaired maximizing triple among the ties, possible by the assumed failure. Use this choice henceforth, with $F=F_j$, $f=f_j$.

Adjust phase for volume $\sqrt F$. By norming each position and applying an orbital occupation to volume as a derivation,
$$
 A_sA_t=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,t,a$ in the first identity. On two-forms use $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)=I-2L_i+U_i$, where $L_i$ is half the sum of the actions of $R_1(A_i)$ on the two orbitals. Thus $L_2=I-L_0-L_1$.

When $j'$ moves one unit from position $i$ to $a$ use only the following list, sorted by recipient then donor:

| Move | Triple up to permutation | Reason $F_{j'}/f_{j'}\le R$ |
|:---|:---|:---|
| $0\to1$ | $(3,k+1,l)$ | [H] |
| $2\to1$ (only $k=7,8$) | $(4,k+1,l-1)$ | (1), or [S] when $k=8$ and $m\ge200$ |
| $0\to2$ | $(3,k,l+1)$ | [H] |
| $1\to2$ | $(4,k-1,l+1)$ | (1), or [S] when $k=7$ |

Thus neither the neighboring ten-particle problem nor the unknown $(4,10,l-1)$ is used. With $\iota_g$ adjoint to multiplication by a two-form $g$ and $v$ the remaining position, norming and complementation give
$$
 F\|\iota_gA_i\|^2=\|gA_aA_v\|^2\le R f_{j'}\|gA_a\|^2.
$$
Consequently
$$
 U_i\preceq \alpha_{ia}D_a,\qquad
 \alpha_{ia}=\frac{f_{j'}}f=\frac{j_i(m-j_i+1)}{(j_a+1)(m-j_a)} . \tag{2}
$$
This coefficient uses the nominal paired values even though below we use stricter caps for individual operators.

# Certificates

We use the formulas and proofs in [A, Caps at order two and Certificate rows] and [B, Fixed dimensions] as parts of this proof. Each decompressed line of **band789.jsonl.gz** is
$$
 [k,m,H,V,W_0,d,J,y].
$$
The order $H$ is either 4 or 6 and selects rows, not the cut in the theorem. Divide the four integers in $V$ by $10^9$ for $\sigma,\eta_0,\eta_1,\eta_2$. Use the six numerator-denominator pairs of $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$ in [A]. Check its strict overlap inequalities and cap tests (4) on $q=j_i$ and $q=m-j_i$, respectively, with the same $\eta_i$. Their hypotheses hold: a norming triple at $F\ge f$ which is not simultaneously paired, including the tie case. Thus $D_i\preceq d_iI$, $U_i\preceq u_iI$.

Here are all rows in order. Use $N=2m$,
$$
 T_h(s,t)=\operatorname{Tr}R_h(A_s)R_h(A_t),\qquad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Take $T_0=1$, $T_h(s,s)=T_{b_s-h}(s,s)$, and $F=S_0(0,1)$ by the product norm formula.

* First take the five equations $\sum_t T_1(s,t)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F$ and $S_0(1,2)-F$. Next take $F-f$ and 1.
* For $(s,t)=(0,1),(0,2),(1,2)$ in order, append $w_i,Q_i$ of [A, Scalars] alternating for increasing **odd** $1\le i<b_s$. Use the full triangular formulas before selection. They are squared projection norms as $b_s\le b_t$ and $b_s+b_t\le N$.
* Append the square projection Grams $M_h$ of [A] for $h=1,\ldots,H$ on all three positions except that only positions 0 and 1 are used for order one. The required $H\le b_i,N-b_i$ holds throughout.

## Removal

For each omitted $a=0,1,2$ let $s<t$ be the remaining positions, $p=m-j_a$, and take even $h=2,\ldots,H$. Use
$$
 v=\left(\binom{b_s}h,\binom{b_t}h\right)^t,\quad D=\binom{2p}h,\quad
 G=\begin{pmatrix}S_h(t,s)&x\\x&S_h(s,t)\end{pmatrix},\quad
 x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t).
$$
For the order-$h$ trace Gram $P$ on $A_s,A_t,*A_a$ use the complementary formulas in [A]. Put
$$
 B=\frac{G-(F-f)vv^t/D}{f},\qquad
 K_h(a)=\begin{pmatrix}B&v\\v^t&D\end{pmatrix}-P/\lambda,
 \quad
 \lambda=\begin{cases}
 d_a & h=2,\\
 f_{(h/2,j_a,p-h/2)} & h=4,6 .
 \end{cases}
$$
This is always the ordinary case [A, (5)], including order six. Indeed $Wg=gA_a$ has squared norm bounded by $\lambda$ by the cap and the four- and six-particle theorems [F,H]. For
$$
 N_s g=*((\iota_gA_s)A_t)/\sqrt F,\qquad N_t g=*(A_s(\iota_gA_t))/\sqrt F,
$$
the real Hilbert–Schmidt Gram of $N_s,N_t,W$ has upper block $G/F$ and last column $(v^t,D)^t$. Applying $W^*$ on the left gives the reductions with Gram $P$ [A]. Since $B-G/F=(F/f-1)(G/F-vv^t/D)\succeq0$ by projection off $W$, the asserted $K_h(a)$ are positive semidefinite.

At order two append the compression with rows $(1,0,-c_s)$, $(0,1,-c_t)$, where $c_i=\binom{j_i}2/\binom p2$. At all other included orders append the **whole** $K_h(a)$.

## Joint and cubic rows

Use $E=(I,U_0,U_1,U_2,L_0,L_1)$ with trace formulas and the 35 real cubic traces of [A, Shared cubics]. They are symmetric by cyclicity and conjugation. Replace the nonidentity entries of $E$ by
$$
 U_i-\frac{\binom{j_i}2}{\binom m2}I\quad(i=0,1,2),\qquad
 L_i-\frac{j_i}m I\quad(i=0,1)
$$
respectively to form $E'$. Write $\mathcal L_V(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(V_i Z V_j)$ for either list $V$. In particular in this finite argument we use the centered $U_2$ itself and all six tests, not the shorter list in [S].

For each $a$ in order, $s<t$ as above and $q=j_a$, append the following:

1. At order two use the eight-by-eight matrix
$$
 \begin{pmatrix} B&Y\\Y^t&\mathcal L_E(D_a)\end{pmatrix}
$$
with $Y$ the two rows of $\mathcal L_E(I)$ for $U_s,U_t$. This is the Gram of $N_s,N_t$ followed by the six $WE_i$, with upper block increased by $B-G/F$ [A]. Take the congruence changing the first two entries to $N_i-c_i W$ for $i=s,t$, and the last six to $W E'_i$ as in [B]. Use this transformed matrix.
2. Append $\mathcal L_{E'}$ of each of
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a .
$$
3. For each move to $a$ in the table append $\mathcal L_{E'}(\alpha_{ia}D_a-U_i)$ in order.

All of these matrices are positive semidefinite by [A] and (2). In particular the two majorants involving $L_a$ come from the two-particle removal count and its complementary version. The sandwich trace of a positive operator against any real combination of the test operators is nonnegative.

# Finite contradiction

Use zero-based indexing. Decode the list $y$ by multiplying each entry whose index is **not** in $J$ by the common positive integer $d$. These are the integer multipliers in row order. Read the symmetric matrix multipliers by lower triangles, row by row. Use trace products (off-diagonal terms count twice).

Verify the coverage in (1) and the cap parameters. Leave five equation multipliers free, and check ordinary positivity for every remaining scalar multiplier and positive definiteness for every matrix multiplier. Expand the sum in the following coordinates:

* $1$ and the $16+2k$ mixed $T_i(s,t)$ with $s<t$, $1\le i\le b_s$;
* self traces through orders $4,H,H$ at positions $0,1,2$ respectively;
* the 35 cubics described above.

All $56+2k+2H$ coefficients are zero in every record. This contradicts the strictly positive contribution on the scalar row 1, since the trace product of two positive semidefinite matrices is nonnegative. This rules out either kind of failure in (1).

# Rigidity from a single mixed pair

It remains to prove the equality assertion when
$$
 (k,m)=(8,m),\ m\ge350,\qquad\text{or}\qquad(k,m)=(9,m),\ m\ge200. \tag{3}
$$
Here $F=f$ by [S]. For each of these dimensions we also know the value after the move $1\to2$ by (1) or [S]. In particular
$$
 U_1\preceq\beta D_2,\qquad
 \beta=\frac{k(m-k+1)}{(k+4)(l+1)} . \tag{4}
$$
This uses no equality conclusion for the neighbor.

Write $(X,Y,Z)=(A_0,A_1,A_2)$ with half-degrees $x=4,k,l$ and put $p=x+l=m-k$. Unlike the two-list criterion of [H], here we know the paired trace list only on $X,Z$. We first explain exactly what that gives.

The eight multipliers of [S, The two outer columns] are strictly positive, so every odd $w_i,Q_i$ for $X,Z$ vanishes at equality. The same is true at the paired trial. With $T_0$ fixed, the determinant of these eight linear forms in $T_1,\ldots,T_8$ is nonzero on (3); the degrees of its reduced numerator and denominator are 10 and 26 in both cases. This is checked below. Thus all $T_i(0,2)$ coincide with the paired values.

By the one-removal calculation in [H, (2)] on $X,Z$,
$$
 (\partial_i X)Z=\frac{x}{p}\partial_i(XZ),\qquad
 X(\partial_i Z)=\frac l p\partial_i(XZ).
$$
Indeed the sum of the squared residuals of the first identity is $S_1(2,0)-(2x)^2 f/(2p)$, zero on the trial and hence here. Pairing with all first derivatives of $XZ$ gives $R_1(X)/x=R_1(Z)/l$ by norming. The common matrix has trace 2 and squared Hilbert–Schmidt norm $T_1(0,2)/(xl)=2/m$. It is therefore $I/m$ by equality in Cauchy–Schwarz. The sum relation gives $R_1(Y)=kI/m$ as well.

Differentiating the two identities again and cancelling the cross terms as in [H, (3)] gives
$$
 U_0-U_2=\frac{x-l}{p}D_1 .
$$
Put
$$
 s=\frac{\binom x2}{\binom p2},\quad t=\frac{\binom l2}{\binom p2},
 \quad B_0=U_0-sD_1=U_2-tD_1,\quad b=\operatorname{Tr}B_0=\frac{xl}{p-1}.
$$
Indeed $s-t=(x-l)/p$ and the trace follows by subtraction. We do not assume $B_0$ positive.

Let $d_0'=(k+1)(m-k)/m$ be the Yang bound on $\lambda=\|D_1\|_{\rm op}$ and put $G_0=k(m-k)/m$. By the removal Gram at $a=1,h=2$, $J=N_0-sW$ satisfies
$$
 W^*J=B_0,\qquad
 \|J\|_{\rm HS}^2=S_2(2,0)/f-2s\binom{2x}2+s^2\binom{2p}2=b^2/d_0' .
$$
The last equality is unchanged from the paired trial: there $J$ has range in the top output line of $W$, by [H, Forcing the Yang two-particle equality] (complement the outputs there, an isometry), and $B_0$ is $b$ times the top pair projection. Indeed the scalar eigenvalues of $U_0$ and $D_1$ off that line have ratio $s$ [F]. Hence
$$
 \operatorname{Tr}B_0^2\le b^2\lambda/d_0'. \tag{5}
$$

## A uniform occupation sharpens the creation gap

Assume the maximizing triple is not simultaneously paired. Put
$$
 \sigma=1-\frac{26}{5m},\qquad \eta=1-\frac9m,\qquad y_*=\frac{3\sigma}{2-\sigma}.
$$
The overlap tests in [A] hold for position 1 as verified below. Thus $|\langle P_k,Y\rangle|<\eta$ in every orthonormal basis.

Choose a unit maximizing two-form for $\|gY\|^2$ and write its canonical pair coefficients as $w_i\ge0$ with $\sum_i w_i^2=1$ [R]; put $A=\sum_i w_i$. Retaining this eigenvector in the test at the equal two-form gives
$$
 \lambda A^2\le m(d_0'-1+\eta^2).
$$
Indeed its squared overlap with the equal two-form is $A^2/m$, and the top two distinct squared raising factors on degree $2k$ are $d_0',d_0'-1$ with the top on the paired line [A].

In these very coordinates the means of the occupied pair weight and squared weight, counting singles by halves, are $kA/m$ and $k/m$, since $R_1(Y)=kI/m$. The occupation estimate of [A, proof of (4)] therefore gives
$$
 \lambda\le 1+A(kA/m)-(kA/m)^2-k/m=d_0'-G_0+G_0 A^2/m .
$$
Multiply by $\lambda$ and use the preceding estimate to obtain
$$
 (d_0'-\lambda)(\lambda+G_0)\ge G_0(1-\eta^2).
$$
In particular the loss in (5) satisfies
$$
 1-\frac{\operatorname{Tr}B_0^2}{b^2}
 \ge \frac{G_0(1-\eta^2)}{d_0'(d_0'+G_0)} . \tag{6}
$$

## The neighboring move bounds the loss from above

Write
$$
 D=\binom{2m}2,\quad L=1-1/D,\quad \mu_a=\binom{2a}2/D,\quad
 g_a=\frac{a(m-a)}{m-1},\qquad
 P=B_0/b-I/D,\quad Q=(U_1-\mu_k I)/g_k .
$$
Here $P,Q$ are traceless Hermitian matrices. With $S=s g_k/g_x$ and $T=t g_k/g_l$, we have
$$
 \frac{U_0-\mu_x I}{g_x}=(1-S)P+S Q,\qquad
 \frac{U_2-\mu_l I}{g_l}=(1-T)P+T Q .
$$
Indeed $D_1$ has the same traceless part as $U_1$, and $b+s g_k=g_x$, $b+t g_k=g_l$. Put
$$
 u=\operatorname{Tr}(P^2)/L,\quad v=\operatorname{Tr}(PQ)/L,\quad w=\operatorname{Tr}(Q^2)/L.
$$
For paired powers $P=Q$ is the top pair projection minus $I/D$, by the two-particle spectrum [F]. Since $T_2(0,2)$ is fixed at that trial,
$$
 1=(1-S)(1-T)u+(S+T-2ST)v+STw. \tag{7}
$$

The traceless part of $D_2$ is also that of $U_2$, and its mean eigenvalue is $\mu_{x+k}$. Thus (4) gives
$$
 Q\preceq(1-\delta)P+\delta L I,\qquad
 \delta=1-\frac{\beta b}{(1-\beta t)g_k}.
$$
Here $1-\beta t>0$ and $\beta\mu_{x+k}-\mu_k=\delta L(1-\beta t)g_k$. Taking the trace against the **positive** $U_1/g_k$, and separately using $\operatorname{Tr}((P-Q)^2)\ge0$, gives
$$
 w\le(1-\delta)v+\delta M,\qquad 2v\le u+w,\qquad M=\binom{2k}2/g_k.
$$

As $0<\delta<1$, these imply
$$
 v\le u+\frac{\delta(M-u)}{1+\delta},\qquad
 w\le u+\frac{2\delta(M-u)}{1+\delta}.
$$
Now $0<S,T<1$, so (7) gives
$$
 (1-B)(1-u)\le B(M-1),\qquad B=\frac{(S+T)\delta}{1+\delta}.
$$
But $1-u=(1-\operatorname{Tr}B_0^2/b^2)/L$, and $B<1$. Therefore (6) contradicts the strict inequality
$$
 (1-B)G_0(1-\eta^2)> L d_0'(d_0'+G_0)B(M-1). \tag{8}
$$
This excludes a nonpaired maximizer on (3).

## Exact signs used on the two rays

For $j=(x,k,l)$ put $o_i=j_i/(m-j_i)$, $p_i=\binom{j_i}2/\binom{m-j_i}2$, $r_*=(y_*-\eta)^2$. Besides the signs already indicated, the required overlap conditions [A] are
$$
 \begin{aligned}
 &\sigma^2-\sigma+2\prod o_i>0,\quad \sigma^2>p_0p_1,\quad
 \sigma^3>\sigma\sum_{i<j}p_i p_j+2\prod p_i,\\
 &y_*>\eta,\qquad 4\eta>r_*,\qquad
 (4\eta-r_*)^2>o_0o_2(4-r_*)^2 .
 \end{aligned}
$$
Clearly $1/2<\sigma<1$, $0<\eta<1$. Use $m=350+z$ for $k=8$, $m=200+z$ for $k=9$.
Take each left-minus-right difference above and in (8), the seven quantities $1-\beta t,\delta,1-\delta,1-S,1-T,1-B,M-1$, and the negative of the eight-row determinant (rows in the order $w_1,Q_1,\ldots,w_7,Q_7$, trace columns in increasing positive order). For each of the fifteen fractions, cancel common factors before translating, choosing positive leading denominator. All coefficients of numerator and denominator after translation are strictly positive. This gives 169 signs per substitution in **uniform789.py**, and completes the proof.

# Reproduction

Use Python 3.12 with assertions enabled. The five scripts and compressed integer data are in the same directory as the earlier programs used for the high-dimensional checks.

* **verifyband789.py** uses exact rational arithmetic in the original coordinates. Of 747 records, 582 use $H=6$ and 165 use $H=4$. The counts are 457,749 integer multipliers, 155,442 positive scalar or leading-minor checks, and 61,788 zero coefficients. Of the six caps per record, 2,241 pass [A, (4)] by test II and 2,241 by test III.
* **replayband789.py** uses the binomial transformations of [A] from mixed transfer weights to traces, opposite elimination for the projections, and $D_0,D_1$ replacing $L_0,L_1$ as formal generators. It polarizes scalar forms and checks the signs by integer Schur complements from the other end. The caps are checked separately via the two parabolas on their intervals. This replay supports optional gmpy2 acceleration.
* **checkband789.py** supplements the proof with 2,839 comparisons by factorial ratios, 8,217 tests at 80-digit precision and 15,240 rejections of altered inputs.
* **uniform789.py** uses the rational function and row definitions from **verifystrip67.py** (python-flint 0.9.0). **checkuniform789.py** checks the inequalities a second way with SymPy 1.14, using $\delta$ from the difference of the two means and the separate upper bounds on $u,v,w$ in (7). It also checks nonsingularity in transfer coordinates. With odd weights zero, the four odd $Q$ equations and total mass determine five even weights. The determinant has degree at most 32: each of the four nonconstant rows has degree at most eight by the transfer expansion of [S] and the denominators in the $Q$ recursion depend only on $k$. All 33 forward differences from each endpoint, including order zero, are checked; 21 are nonzero with the same sign. The binomial basis is nonnegative at the integers on each ray.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/2b223ef7946b86ca89fdd58bba10817d1992fda0/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/2b223ef7946b86ca89fdd58bba10817d1992fda0/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/2b223ef7946b86ca89fdd58bba10817d1992fda0/ridge.pdf), Theorem 1.
* [B] [Twenty fermions through 1500 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2b223ef7946b86ca89fdd58bba10817d1992fda0/twenty46.pdf).
* [S] [All even reductions of twenty fermions](https://github.com/DelicateNorman/pc-90157/blob/2b223ef7946b86ca89fdd58bba10817d1992fda0/strip67.pdf), including the two outer columns in Theorem 2.
