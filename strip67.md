---
title: "The Yang pairing bound for every even reduction of twenty fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem 1.** For integers $m>10$, $1\le r<10$, and every unit complex twenty-form $\Psi$ on $\mathbb C^{2m}$,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{10}{r}\binom{m-10+r}{r}\bigg/\binom mr .
$$
Equality holds precisely at the normalized pairing powers
$$
 P_{10}=\frac{\omega^{10}}{10!\sqrt{\binom m{10}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. There is no restriction on the competing states.

Here and below products are exterior products, increasing determinants are orthonormal and the inner product is linear in the second entry. For an $a$-form $V$ let $R_h(V)=V[h]V[h]^*$, where the split matrix has entries $\langle e_I e_J,V\rangle$ for $|I|=h$ and $|J|=a-h$. Thus the trace in Theorem 1 is $\binom{20}{2r}$, as in [Q].

For a positive integer triple $j$ with sum $m$ write
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
The maximum is on unit forms of degrees $b_i=2j_i$, and brackets take the coefficient of unit volume. Simultaneous pairing means normalized powers $P_{j_i}$ of a common pairing form, up to separate phases. These attain $f_j$ by counting. As in [B], fixing the third position and maximizing over the first two gives the squared largest singular value of the split of $*A_2$, where $*$ is conjugate signed complementation. Maximizing first in the third position gives the squared product norm of the other two. All permutations are equivalent; $*P_s$ agrees with $P_{m-s}$ up to phase.

**Theorem 2.** For $j=(4,k,l)$, we have $F_j=f_j$ in all the following ranges:
$$
\begin{array}{c|rrrr}
 k&6&7&8&9\\ \hline
 l\ \text{at least}&1&339&338&100 .
\end{array}
$$
For the first two columns, equality requires simultaneous pairing. No new equality classification is asserted here in the last two columns.

To get Theorem 1 take $r\le5$ by transposition. The cases $r=1,2,3,5$ follow from [R,F,H,M], respectively. At $r=4$ apply Theorem 2 with $k=6,l=m-10$. The pairing value in this case is $210\binom{m-6}4/\binom m4$ at trace 125970. The earlier result [B] proves the first column with equality for $m\le750$. Only $m<350$ is needed from that result here. We will treat the first two columns together for all $m\ge350$. In particular the approximate tail bound of [B] is no longer needed.

# Closing the comparison

## The two outer columns

Apply [C, (3)–(4)] with $k$ fixed at 8 or 9 and the mixed pair of half-degrees $4,l$. The eight rational multipliers there are specified in **wide8.json** in the order $w_1,Q_1,\ldots,w_7,Q_7$. The published quadrant signs in [C] are not used. Instead, in each numerator and denominator $\sum c_{ij}k^i l^j$ set
$$
 (k,l)=(8,338+x)\quad\text{or}\quad (9,100+x).
$$
For both substitutions **every coefficient in each of the sixteen polynomials is negative**, including the constant. This involves 192 coefficients per substitution, verified by direct translation. Thus every quotient is positive, with no pole on $x\ge0$. The identity of [C] holds by clearing denominators before specialization, and the odd projection weights are nonnegative. This proves the two value assertions.

## The maximum ratio at fixed dimension

Fix $m\ge350$ and consider only $j=(4,k,m-4-k)$ for $k=6,7$. Pick one with largest $R=F_j/f_j$ among these two, ties arbitrary. Put $F=F_j$, $f=f_j$. We have $R\ge1$. On a maximizing triple, phased to positive volume, the norming relations are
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

For a move $i\to a$ form $j'$ by moving one pair from $i$ to $a$. Use exactly the following moves, in order of recipient $a$, then donor $i$. Write $l=m-4-k$.

| Move | New triple, up to order | Reason $F_{j'}/f_{j'}\le R$ |
|:---|:---|:---|
| $1\to0$ (only $k=6$) | $(5,5,l)$ | [M] |
| $0\to1$ | $(3,k+1,l)$ | [H] |
| $2\to1$ | $(4,k+1,l-1)$ | other column if $k=6$; outer bound if $k=7$ |
| $0\to2$ | $(3,k,l+1)$ | [H] |
| $1\to2$ | $(4,k-1,l+1)$ | [E] if $k=6$; other column if $k=7$ |

Indeed $l-1=m-12\ge338$ when $k=7$. For a two-form $g$ write $\iota_g$ for the adjoint of multiplication by $g$. For the remaining position $v$, complementation and norming yield
$$
 F\|\iota_g A_i\|^2=\|g A_a A_v\|^2
 \le R f_{j'}\|g A_a\|^2=R f_{j'}\|\iota_g(*A_a)\|^2.
$$
Cancelling $R$ and using the factorial ratio gives
$$
 U_i\preceq (u_i/d_a)D_a . \tag{1}
$$
This explains the additional comparison to the right of each column without assuming either of the two desired conclusions.

# Rows of the identity

We use [A, Certificate rows] and [B, Row specification and Shared third moments] as parts of the proof, specifying all changes here. Each row below is either a vanishing equation, a nonnegative scalar or a real positive semidefinite matrix. Use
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

These are positive semidefinite by [A] and (1). In particular the last two one-body inequalities of item 2 use the removal estimate and its complement, not any adjacent conjectural bound. For a positive operator $Z$, taking a real linear combination $V$ of the tests gives $\operatorname{Tr}(V Z V)\ge0$.

# Exact cancellation and equality

After decompression **strip67.json.gz** has two records $[k,Y]$ in increasing order of $k$. Each entry of $Y$ is a list of integer coefficients of a polynomial in **$m$**, constant term first (an empty list represents zero). Use these polynomials as multipliers in precisely the row order above. For each matrix read the lower triangle row by row and reflect. Use trace products, counting off-diagonal terms twice.

The following two checks are exact. First, leave the five equation multipliers free. In every remaining multiplier substitute $m=350+x$. For each matrix the constant coefficient matrix is positive definite and every other coefficient matrix is positive semidefinite. Treat scalars as matrices of size one. Thus all these multipliers are positive definite on $x\ge0$.

Second, expand the sum of the products. It vanishes identically, coordinate by coordinate. The coordinates are 1, all mixed $T_h(s,t)$ for $s<t$, $1\le h\le b_s$, self traces at orders 1 through 4 at each position, and the 35 cubics on $E$. Details for reproducing the two checks and their sizes follow below.

Consequently $F-f=0$, and **every** nonnegative scalar row vanishes, since all trace products are nonnegative. To see the equality consequence, for each of $(s,t)=(0,1),(0,2)$ take the eight odd $w,Q$ rows in the eight unknowns $T_1,\ldots,T_8$ after fixing $T_0=1$. Their determinant never vanishes for $m\ge350$. Specifically, reduce each determinant to a fraction of coprime polynomials. For each numerator and denominator the constant coefficient after translation by 350 is nonzero and all coefficients have its weak sign. The numerator-denominator degrees in those two systems are
$$
 \begin{array}{c|cc}
 k &(0,1)&(0,2)\\ \hline
 6&(8,8)&(10,26)\\
 7&(9,9)&(10,26).
 \end{array}
$$
The paired triple is now also a maximizer, so **its** odd rows vanish by the same certificate. Uniqueness of both trace lists therefore gives equality of both lists with the paired ones. By [H, Rigidity from mixed traces, Lemma], our arbitrary maximizing triple is simultaneously paired. This finishes the proof of both theorems.

# Verification details

**verifystrip67.py** implements the preceding checks over the integers and rational function field, using Python 3.12 with python-flint 0.9.0. Run all scripts with assertions enabled. See [C] and its accompanying verifiers for the underlying two-variable identity from **wide8.json**.

| $k$ | multipliers | maximum degree | coefficient matrices | zero coefficients |
|:---:|---:|---:|---:|---:|
| 6 | 202 | 134 | 7736 | 76 |
| 7 | 198 | 131 | 7558 | 78 |

Here a zero coefficient is a rational function identically zero, one for each trace coordinate including the constant. Clearing all row denominators by their least common multiple of degrees 44 and 48 respectively, the cleared row entries have degrees at most 52. The original denominators are nonzero on the range by their formulas; no elimination pivot needs to remain nonzero after specialization.

**replaystrip67.py** uses transfer coordinates for the mixed pairs, opposite triangular formulas for the projections as in [A], scalar polarization of the matrices, and complementary generators $D_0,D_1$ in place of $L_0,L_1$. The change of mixed coordinates from $w$ to $T$ uses
$$
 T_h(s,t)=\sum_i w_i\sum_{v=0}^h(-1)^v
 \binom{b_s-i}v\binom{b_t-i}v\binom i{h-v}.
$$
This adds at most 14 degrees. The cubic change of generators has constant coefficients, and terms involving identity are already accounted for by the pairwise traces. Thus the cleared sum in transfer coordinates has degree at most $134+52+14=200$. The replay verifies all 201 nodes $m=350,\ldots,550$ for each column. It also checks sign matrices by forward differences using reverse integer elimination: the binomial basis is nonnegative on the nonnegative integers. There are 30,954 coefficient checks and 16,875 difference matrices.

**checkstrip67.py** adds 342 specialized tests of the identity in [C], 384 sign differences, 24 independent rank tests in even transfer weights, 54 move checks and 108 rejections of modified inputs. These are supplementary tests. The numerical optimization used in discovery is not needed for verification.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/six231.pdf).
* [T] [Fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/sixteen.pdf), (5).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/ridge.pdf), Theorem 1.
* [P] [Eight particles through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/band8.pdf).
* [E] [Eighteen fermions](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/eighteen.pdf).
* [M] [Ten particles out of twenty](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/middle55.pdf).
* [B] [Twenty fermions through 1500 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/twenty46.pdf).
* [C] [Eight-particle quadrants](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/central8.pdf), [polynomials](https://github.com/DelicateNorman/pc-90157/blob/bc39f0b4b8ad1c7894fa5c4299c150ca62fa32e7/wide8.json).
