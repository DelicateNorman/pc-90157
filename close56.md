---
title: "The Yang pairing bound for every even reduction of twenty-two fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem 1.** For integers $m>11$, $1\le r<11$, and every unit complex twenty-two-form $\Psi$ on $\mathbb C^{2m}$,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{11}{r}\binom{m-11+r}{r}\bigg/\binom mr .
$$
Equality holds precisely at the normalized pairing powers
$$
 P_{11}=\frac{\omega^{11}}{11!\sqrt{\binom m{11}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. There is no restriction on the competing states.

Here and below products are exterior products, increasing determinants are orthonormal and the inner product is linear in the second entry. For an $a$-form $V$ let $R_h(V)=V[h]V[h]^*$, where the split matrix has entries $\langle e_I e_J,V\rangle$ for $|I|=h$ and $|J|=a-h$. Thus the trace in Theorem 1 is $\binom{22}{2r}$, as in [Q].

For a positive integer triple $j$ with sum $m$ write
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
The maximum is on unit forms of degrees $b_i=2j_i$, and brackets take the coefficient of unit volume. Simultaneous pairing means normalized powers $P_{j_i}$ of a common pairing form, up to separate phases. These attain $f_j$ by counting. As in [B], fixing the third position and maximizing over the first two gives the squared largest singular value of the split of $*A_2$, where $*$ is conjugate signed complementation. Maximizing first in the third position gives the squared product norm of the other two. All permutations are equivalent; $*P_s$ agrees with $P_{m-s}$ up to phase.

**Theorem 2.** For $m\ge651$ and $j=(5,k,m-5-k)$, $k=6,7$, one has $F_j=f_j$, with equality precisely at simultaneous pairing. Thus we also obtain the ten-particle cut of twenty-four fermions in this range, including equality.

For Theorem 1, take $r\le5$ by transposition. For $r\le4$ use [R,F,H,E] respectively. For $r=5$ the trace is 646646 and the proposed maximum is $462\binom{m-6}5/\binom m5$. This follows, including equality, from [B] up to $m=650$ and from Theorem 2 with $k=6$ thereafter. Indeed a maximizing state supplies a maximizing triple by taking singular vectors. We do not use the approximate part of [B].

# A bound on the sum of spectral excesses

**Lemma.** Suppose $q=11$ or $12$ and $m\ge651$. For every unit complex $2q$-form $X$ let $d_i$ be the eigenvalues of $U=R_2(X)$. Put
$$
 x=\frac{41}{10},\qquad c=\frac{q(m-q+1)}m,\qquad
 p_q=\binom q2\bigg/\binom m2 .
$$
Then
$$
 \sum_i (d_i-x)_+\le c-x,\qquad
 (c-x)(c-p_q)^2+\operatorname{Tr}\big[(U-p_q I)^2(xI-U)\big]\ge0 . \tag{1}
$$
Indeed the first conclusion implies the second: $p_q<1<x<c$, the eigenvalues are at most $c$ by [R], and only those above $x$ can cost anything in the trace. We prove the first conclusion. We use the simultaneous removal argument of [G] with two changes: a sharper estimate for a single eigenvector and a different first step for a list of them.

## One eigenvector

For a unit eigenvector $v$ at $d>x$, we claim
$$
 R_1(v)\preceq h(d)I,\qquad h(d)=\frac{1}{4(d-1)}.
$$
In canonical coordinates consider any pair with coefficient $r$ in $v$. Let $z$ be its probability of double occupation in $X$. The calculation in [G, One eigenvector without a uniform occupation hypothesis], before its last estimate, gives
$$
 [d^2-(2d-1)z^2]r^2\le(d+z)z(1-z).
$$
It includes single occupations, and $r=0$ at $z=0,1$. Now
$$
 \begin{aligned}
 d^2-(2d-1)z^2-4(d-1)(d+z)z(1-z)
 &=\big[(2z-1)d+z(z-2)\big]^2+z^2(1-z^2)\ge0 .
 \end{aligned}
$$
The claimed bound follows since the eigenvalues of $R_1(v)$ are the squared pair coefficients.

## Keeping the diagonal at the first step

Let $s$ count the eigenvalues above $x$. The cases $s=0,1$ follow from the cap $c$. Otherwise take the corresponding orthonormal eigenvectors $v_i$, with split matrices $G_i=v_i[1]$. Put $e=\sum_{i=1}^s h(d_i)$, so $\sum_i G_iG_i^*\preceq eI$. In this subsection write $L_i=\iota_{v_i}$ for the adjoint of exterior multiplication and $\Gamma(K)$ for the sum of one-body actions of $K$. Put
$$
 T_t=\sum_{i_1,\ldots,i_t}\|L_{i_1}\cdots L_{i_t}X\|^2,\qquad T_1=\sum_{i=1}^s d_i .
$$
For $2\le t\le q$ use [G, A bound for simultaneous removals], which gives $T_t\le(A_t+B_t e)T_{t-1}$ with $A_{q+1}=B_{q+1}=0$ and
$$
 b_t=1-\frac{2(t+1)}{t(m-q+t+1)},\quad
 A_t=1+b_t A_{t+1},\quad B_t=\frac{2(q-t)}t+b_t B_{t+1}.
$$
At $t=1$, start instead from [G, (6)]:
$$
 T_1^2\le T_1+T_2-D_1,\qquad
 D_1=\sum_{i,j}\langle L_i X,\Gamma(G_jG_i^*) L_j X\rangle .
$$
The diagonal terms are nonnegative. For the others use $\|\Gamma(K)\|\le 2(q-1)\|K\|$ on this degree, by compression from tensor space. With $u_i=\sqrt{h(d_i)d_i}$,
$$
 -D_1\le 2(q-1)\sum_{i\ne j}u_i u_j
 \le 2(q-1)(1-1/s)\left(\sum_i u_i\right)^2
 \le 2(q-1)(1-1/s)eT_1 .
$$
Here both last steps are Cauchy–Schwarz. The saving $1/s$ will matter for the small values of $s$. Dividing by $T_1>0$ gives
$$
 T_1\le 1+A_2+\big[B_2+2(q-1)(1-1/s)\big]e .
$$

We have $1+A_2\le c$. To verify this, set $\bar A_t=(q+1-t)(m-q+t)/m$. Then
$$
 \bar A_t-1-b_t\bar A_{t+1}=\frac{2(q-t)}{tm},
 \qquad 1+\bar A_2=c+2(q-1)/m.
$$
Here $1>b_t\ge 1-3/642$ for $2\le t\le q$. Each prefix product starting at 2 of at most ten factors exceeds $19/20$ by Bernoulli's inequality. Thus
$$
 \bar A_2-A_2=\sum_{t=2}^q\left(\prod_{i=2}^{t-1} b_i\right)\frac{2(q-t)}{tm}
 >\frac{2(q-1)}{m},
$$
since $(19/20)\sum_{t=2}^q(q-t)/t>q-1$ for both $q$. Dropping the factors $b_t$ from the upper bound on $B_2$, we get
$$
 T_1\le c+\big[B-2(q-1)/s\big]e,\qquad B=\sum_{t=1}^q 2(q-t)/t.
$$

## The threshold comparison

If (1)'s excess bound fails, $T_1>c+(s-1)x$. The decreasing convex function $h$ is below its chord on $[x,c]$, so
$$
 e\le h(c)+(s-1)h(x)\le a+(s-1)b,\qquad
 a=h\left(\frac{q(652-q)}{651}\right),\quad b=5/62 .
$$
This contradicts the preceding estimate: the polynomial
$$
 s(s-1)x-\big[sB-2(q-1)\big]\big[a+(s-1)b\big]
$$
has the following strictly positive coefficients in powers of $s-2$:
$$
\begin{array}{c|c|ccc}
 q&B&0&1&2\\ \hline
 11&55991/1260&447039829/499968000&677262143/333312000&40337/78120\\
 12&58301/1155&387857/83891115&232631041/335564460&1048/35805
\end{array}
$$
This proves the lemma.

# The maximum ratio at fixed dimension

Fix $m\ge651$ and consider only $j=(5,k,m-5-k)$ for $k=6,7$. Pick one with largest $R=F_j/f_j$ among these two, ties arbitrary. Put $F=F_j$, $f=f_j$. We have $R\ge1$. On a maximizing triple, phased to positive volume, the norming relations are
$$
 A_s A_t=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,t,a$ in the first relation. For the second apply any orbital occupation as a derivation on volume and use norming [A]. The goal is to prove $F=f$ for the chosen triple and classify every maximizer. It then follows that both ratios are one, so either column may be chosen and both equality assertions follow.

Set $N=2m$ and use two-form operators
$$
 U_i=R_2(A_i),\quad D_i=R_2(*A_i)=I-2L_i+U_i .
$$
Here $L_i$ is half the sum of the actions of $R_1(A_i)$ on the two orbitals. Thus $L_2=I-L_0-L_1$. The ordinary two-particle bounds [R] are
$$
 U_i\preceq u_i I,\quad D_i\preceq d_i I,\quad
 u_i=j_i(m-j_i+1)/m,\quad d_i=(j_i+1)(m-j_i)/m .
$$
No nonpairing cap or overlap restriction is used.

For a move $i\to a$ form $j'$ by moving one pair from $i$ to $a$. Use exactly the following moves, in order of recipient $a$, then donor $i$. Write $l=m-5-k$.

| Move | New triple, up to order | Reason $F_{j'}/f_{j'}\le R$ |
|:---|:---|:---|
| $1\to0$ (only $k=6$) | $(6,5,l)$ | permutation |
| $0\to1$ | $(4,k+1,l)$ | [E] |
| $2\to1$ (only $k=6$) | $(5,7,l-1)$ | other column |
| $0\to2$ | $(4,k,l+1)$ | [S] or [E] |
| $1\to2$ | $(5,k-1,l+1)$ | [M] if $k=6$; other column if $k=7$ |

For a two-form $g$ write $\iota_g$ for the adjoint of multiplication by $g$. For the remaining position $v$, complementation and norming yield
$$
 F\|\iota_g A_i\|^2=\|g A_a A_v\|^2
 \le R f_{j'}\|g A_a\|^2=R f_{j'}\|\iota_g(*A_a)\|^2.
$$
Cancelling $R$ and using the factorial ratio gives
$$
 U_i\preceq (u_i/d_a)D_a . \tag{2}
$$
Neither comparison to the other column assumes that its ratio is one. In particular, we never require an estimate at $(6,6,l)$ or $(5,8,l-1)$.

# Rows of the identity

We use [A, Certificate rows] and [S, Rows of the identity] as parts of the proof, specifying all changes here. Each row below is either a vanishing equation, a nonnegative scalar or a real positive semidefinite matrix. Use
$$
 T_h(s,t)=\operatorname{Tr}R_h(A_s)R_h(A_t),\quad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Use $T_0=1$, symmetry in the positions for $T$, and $T_h(s,s)=T_{b_s-h}(s,s)$. By the exterior norm expansion $F=S_0(0,1)$. All positions are numbered from zero.

## Projections

* In order use the five equations $\sum_t T_1(s,t)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F,S_0(1,2)-F$. Append $F-f$.
* For $(s,t)=(0,1),(0,2),(1,2)$ in order, append $w_h,Q_h$ alternating for increasing odd $1\le h<b_s$. Use the full systems from [A], including the even indices in defining the odd ones:
$$
\begin{aligned}
 S_h(s,t)&=\sum_{i=0}^h\binom{b_t-i}{h-i}\binom{b_s+b_t-h-i}{b_s-i}w_i,\\
 T_h(s,t)&=\sum_{i=h}^{b_s}\binom ih^2 Q_i\bigg/\binom{N-b_s-b_t+2i}{i-h}.
\end{aligned}
$$
These are squared norms of projections, since $b_s\le b_t$ and $b_s+b_t\le N$.
* For $h=1,2,3,4$ in order, use the square projection Grams of [A]:
$$
 M_h(s,t)=T_h(s,t)-\sum_{i<h}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}} M_i(s,t),\qquad M_0(s,t)=1 .
$$
Use positions 0 and 1 only for $h=1$ and all three for $h=3$. At $h=2,4$ compress to the two vectors $e_i-(g_i/g_0)e_0$ for $i=1,2$, where $g_i=\binom{j_i}{h/2}\binom{m-j_i}{h/2}$ and $e_i$ here denotes a position vector. These congruences preserve positivity and $h\le b_i,N-b_i$ throughout.

## Removal

For each omitted position $a=0,1,2$, let $s<t$ be the other positions, $p=m-j_a$. Take $h=2$ then 4. Set
$$
 v=\left(\binom{b_s}h,\binom{b_t}h\right)^t,\quad d=\binom{2p}h,\qquad
 G=\begin{pmatrix} S_h(t,s)&x\\x&S_h(s,t)\end{pmatrix},\quad
 x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t).
$$

Write $P$ for the order-$h$ trace Gram on $A_s,A_t,*A_a$ using the complementary trace expansion of [A]. Use
$$
 B=\frac{G-(F-f)vv^t/d}{f},\qquad
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda ,
$$
with $\lambda=d_a$ for $h=2$, $\lambda=f_{(2,j_a,p-2)}$ for $h=4$. Indeed set
$$
 Wg=gA_a,\qquad N_sg=*((\iota_g A_s)A_t)/\sqrt F,\qquad
 N_tg=*(A_s(\iota_g A_t))/\sqrt F .
$$
Their real Hilbert–Schmidt Gram in the order $N_s,N_t,W$ has leading block $G/F$ and last column $(v^t,d)^t$. Applying $W^*$ on the left gives the three reductions by norming, with Gram $P$ [A]. Now $\|W\|^2\le\lambda$ by [R,F], and $B-G/F=(F/f-1)(G/F-vv^t/d)\succeq0$ by projection off $W$. Thus $K_h(a)$ is positive semidefinite.

* At order two append the compression to $N_i-c_iW$ coordinates for $i=s,t$, $c_i=\binom{j_i}2/\binom p2$, that is, rows $(1,0,-c_s),(0,1,-c_t)$ of the compressing matrix.
* At order four append $z^tK_4(a)z$ with
$$
 z=\left(1,-\frac{\binom{j_s}3 j_t}{j_s\binom{j_t}3},
              \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t .
$$

## Third moments

Use $E=(I,U_0,U_1,U_2,L_0,L_1)$. For any list $V$ of Hermitian operators write
$\mathcal L_V(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(V_i Z V_j)$.
Use the pairwise trace formulas of [A, Shared cubics]. For the five nonidentity entries of $E$ keep one real trace for each unordered triple with repetition. This uses only cyclicity and conjugation. Define
$$
 \begin{aligned}
 C_i&=U_i-\frac{\binom{j_i}2}{\binom m2}I\quad(i=0,1),
 &C_2&=D_2-\frac{\binom{m-j_2}2}{\binom m2}I,\\
 h_i&=\frac{j_i(m-j_i)}{m-1},
 &J_i&=C_i-(h_i/h_0)C_0\quad(i=1,2).
 \end{aligned}
$$
In particular $C_2$ uses the **complement**. Put $C_*=(C_0,C_1,C_2)$ and $J_*=(J_1,J_2)$.

For $a=0,1,2$ in order take $s<t$ as before and $q=j_a$.

1. Use the joint matrix of [A] at order two, with the $B$ above:
$$
 \begin{pmatrix}B&Y\\Y^t&\mathcal L_E(D_a)\end{pmatrix},
$$
where $Y$ consists of rows $s+1,t+1$ of $\mathcal L_E(I)$. It is the Gram of $N_s,N_t$ followed by the six $W E_i$, enlarged in the first block by $B-G/F$; indeed $W^*N_i=U_i$ for $i=s,t$. Append the **compression** of this matrix to the four combinations
$$
 N_i-c_i W-\frac{h_i-c_i h_a}{d_a h_0} W C_0\quad(i=s,t),
 \qquad W J_1,\quad W J_2 .
$$
All coefficients here are real and these combinations are in the indicated span. Apply the congruence to the entire matrix, including the enlargement.
2. Append $\mathcal L_{J_*}(U_a)$, then $\mathcal L_{C_*}$ of each of
$$
 d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a .
$$
3. For each move to $a$ in the table, append
$\mathcal L_{C_*}((u_i/d_a)D_a-U_i)$, in the indicated order.

These are positive semidefinite by [A] and (2). In particular the last two one-body inequalities of item 2 use the removal estimate and its complement, not any adjacent conjectural bound. For a positive operator $Z$, taking a real linear combination $V$ of the tests gives $\operatorname{Tr}(V Z V)\ge0$.

## One additional scalar

After all three positions append
$$
 (d_2-x)h_2^2+\operatorname{Tr}\big[C_2^2(xI-D_2)\big],\qquad x=41/10 .
$$
This is nonnegative by (1) with $X=*A_2$ of degree $2(5+k)$, since $d_2=c$ and $h_2=c-p_{5+k}$. The scalar uses only the same trace coordinates. In particular the centering is by the small eigenvalue on a paired state, not by the normalized trace.

# Exact cancellation and equality

After decompression **close56.json.gz** has two records $[k,Y]$ in increasing order of $k$. Each entry of $Y$ is a list of integer coefficients of a polynomial in **$m$**, constant term first (an empty list represents zero). Use these polynomials as multipliers in precisely the row order above. For each matrix read the lower triangle row by row and reflect. Use trace products, counting off-diagonal terms twice.

The following two checks are exact. First, leave the five equation multipliers free. In every remaining multiplier substitute $m=651+y$. For each matrix the constant coefficient matrix is positive definite and every other coefficient matrix is positive semidefinite. Treat scalars as matrices of size one. Thus all these multipliers are positive definite on $y\ge0$.

Second, expand the sum of the products. It vanishes identically, coordinate by coordinate. The coordinates are 1, all mixed $T_h(s,t)$ for $s<t$, $1\le h\le b_s$, self traces at orders 1 through 4 at each position, and the 35 cubics on $E$. Details for reproducing the two checks and their sizes follow below.

Consequently $F-f=0$, and **every** nonnegative scalar row vanishes, since all trace products are nonnegative. To see the equality consequence, for each of $(s,t)=(0,1),(0,2)$ take the ten odd $w,Q$ rows in the ten unknowns $T_1,\ldots,T_{10}$ after fixing $T_0=1$. Their determinant never vanishes for $m\ge651$. Specifically, reduce each determinant to a fraction of coprime polynomials. For each numerator and denominator the constant coefficient after translation by 651 is nonzero and all coefficients have its weak sign. The numerator-denominator degrees in those two systems are
$$
 \begin{array}{c|cc}
 k &(0,1)&(0,2)\\ \hline
 6&(10,10)&(15,40)\\
 7&(12,12)&(15,40).
 \end{array}
$$
The paired triple is now also a maximizer, so **its** odd rows vanish by the same certificate. Uniqueness of both trace lists therefore gives equality of both lists with the paired ones. By [H, Rigidity from mixed traces, Lemma], our arbitrary maximizing triple is simultaneously paired. This finishes the proof of both theorems.

# Verification details

**verifyclose56.py** implements the preceding checks over the integers and rational function field, using Python 3.12 with python-flint 0.9.0. Run all scripts with assertions enabled.

| $k$ | multipliers | maximum degree | coefficient matrices | zero coefficients |
|:---:|---:|---:|---:|---:|
| 6 | 207 | 156 | 9839 | 80 |
| 7 | 197 | 171 | 10723 | 82 |

Here a zero coefficient is a rational function identically zero, one for each trace coordinate including the constant. Clearing all row denominators by their least common multiple of degrees 44 and 50 respectively, the cleared row entries have degrees at most 48 and 54 respectively. The original denominators are nonzero on the range by their formulas; no elimination pivot needs to remain nonzero after specialization.

**replayclose56.py** uses transfer coordinates for the mixed pairs, opposite triangular formulas for the projections as in [A], scalar polarization of the matrices, and complementary generators $D_0,D_1$ in place of $L_0,L_1$. The change of mixed coordinates from $w$ to $T$ uses
$$
 T_h(s,t)=\sum_i w_i\sum_{v=0}^h(-1)^v
 \binom{b_s-i}v\binom{b_t-i}v\binom i{h-v}.
$$
This adds at most 14 degrees. The cubic change of generators has constant coefficients, and terms involving identity are already accounted for by the pairwise traces. Thus the cleared sum in transfer coordinates has degree at most $171+54+14=239$. The replay verifies all 240 nodes $m=651,\ldots,890$ for each column. It also checks sign matrices by forward differences using reverse integer elimination: the binomial basis is nonnegative on the nonnegative integers. There are 38,880 coefficient checks and 23,048 difference matrices.

**checkclose56.py** checks the algebra of the spectral lemma, including a direct recurrence at four dimensions and tests of all multiplicities allowed by the trace there. It also checks the mixed ranks independently. With the odd weights set to zero, use mass and the five odd $Q_h$ to determine the six even weights. For the pair $(0,t)$ multiply column $Q_h$ by
$$
 \binom{N-b_t-10+11+h}{10-h}.
$$
This clears all its denominators: in the replay $Q_h$ is the sum of $(-1)^{i-h}\binom ih^2 T_i/\binom{N-10-b_t+i+h+1}{i-h}$ for $h\le i\le10$. Each denominator divides the displayed polynomial over the rationals. At $t=1$ the mixed change of coordinates is constant and each column has degree at most $10-h$, so the determinant has degree at most 25. At $t=2$ the denominators are constant and each nonconstant column has degree at most 10, giving a bound of 50. From $m=651$ the forward differences at all orders through these bounds have the weak sign of the nonzero initial value, with 26 and 31 nonzero differences respectively for each $k$. The script also checks 48 moves and 88 rejections of modified inputs. These checks are supplementary.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/ridge.pdf), Theorem 1.
* [M] [Ten particles out of twenty](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/middle55.pdf).
* [G] [The spectral estimate](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/spectrum.pdf).
* [S] [Twenty fermions](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/strip67.pdf).
* [E] [Eight-particle cuts of 22, 24 and 26 fermions](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/band789.pdf).
* [B] [Twenty-two fermions through 1300 orbitals](https://github.com/DelicateNorman/pc-90157/blob/30bae55810a566b1859eb7210974439a293ba756/cut56.pdf).
