---
title: "The twelve-particle reduction of twenty-six fermions: equality through 352 orbitals and a uniform bound"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $m>13$, $1\le r<13$, and take the maximum $B_{m,r}$ of the largest eigenvalue of the $2r$-particle reduction on arbitrary complex unit twenty-six-forms on $2m$ orbitals. Set
$$
 f_{m,r}=\binom{13}r\binom{m-13+r}r\bigg/\binom mr .
$$
Use exterior multiplication, orthonormal increasing determinants and the inner product linear in the second argument. For a form $X$ of degree $b$, $R_h(X)=X[h]X[h]^*$ with $X[h]_{I,J}=\langle e_I e_J,X\rangle$ at $|I|=h$, $|J|=b-h$. Thus the trace used in $B_{m,r}$ is $\binom{26}{2r}$ as in [Q].

**Theorem.** For all such $m,r$,
$$
 1\le B_{m,r}/f_{m,r}<16/15 .
$$
If $m\le176$ or $r\notin\{6,7\}$, the ratio is **one**, and the maximizing states are exactly
$$
 P_{13}=\frac{\omega^{13}}{13!\sqrt{\binom m{13}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. In this paper we do not settle exact optimality in the split into twelve and fourteen beyond 352 orbitals.

By [T], only $r=6,7$ need proof. These cuts are transposes. We use $r=6$ at trace 9657700 and
$$
 f=f_{m,6}=1716\binom{m-7}6\bigg/\binom m6 .
$$

# Auxiliary dimensions and projection

For half-degrees $j=(6,7,l)$, $l=m-13$, write $F$ for the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ on unit inputs of degrees $b_i=2j_i$. Their order does not matter, and
$$
 f_j=\frac{\prod_i (m-j_i)!}{m!\prod_i j_i!}=f
$$
is attained by the three common pairing powers $P_{j_i}$ by counting. Maximizing in the last slot first gives the squared norm of the product of the first two. For fixed last slot the maximum over the other slots is the squared top singular value of the split at twelve of $*A_2$, for signed conjugate complementation $*$. Thus $F=B_{m,6}$, and simultaneous pairing of all maximizing triples gives the state classification.

For $14\le m\le27$ the value and equality follow from [P]: the two exceptions in the initial 54-orbital theorem do not include $(6,7,14)$. We prove below that every maximizer is simultaneously paired for $28\le m\le176$ and that $F<t$ at each of four further points. Here $t=f(1+\delta/100000)$ with the following data:
$$
 \begin{array}{c|rrrrr}
 m&28,\ldots,176&235&340&550&1400\\\hline
 \delta&0&300&600&1200&3499\\
 H&10\ (m=28),\ 6\ (m>28)&6&6&6&6
 \end{array} \tag{1}
$$
The last row gives the largest removal order used in the checks.

For even or odd $N$ let $V_N$ be the maximum squared norm of the product of unit forms of degrees 12 and 14 in $N$ orbitals. As in [B, Dimension comparison], projecting out individual orbitals gives
$$
 (N-26)V_N\le\frac{(N-12)(N-14)}{N}V_{N-1},\qquad N>26 .
$$
Indeed, for a maximizing pair take the Fourier basis in an eigenbasis of the first one-body reduction, so its diagonal is constant. Projection onto determinants avoiding one orbital commutes with exterior multiplication. The first projected squared norm is $1-12/N$; summing the second projected squared norms gives $N-14$. The product projection counts each determinant $N-26$ times.

Multiply from $N=2a+1$ through $2m$ for $m>a\ge176$. The factor telescopes to
$$
 \prod_{i=0}^{11}\frac{2a-i}{2a-14-i}\frac{2m-14-i}{2m-i}.
$$
The even indices give $f_{m,6}/f_{a,6}$. With
$$
 H_*(u)=\prod_{i=1,3,5,7,9,11}\frac{2u-i}{2u-14-i},
$$
we obtain
$$
 \frac{B_{m,6}}{f_{m,6}}\le
 \frac{B_{a,6}}{f_{a,6}}\,\frac{H_*(a)}{H_*(m)} .
$$
Each factor of $H_*$ decreases to one. Starting at $a=176$, for each consecutive pair $a,b$ in (1) check by integer multiplication
$$
 15(100000+\delta_a)H_*(a)<1600000 H_*(b-1).
$$
At $a=1400$ use 1 in place of $H_*(b-1)$. This proves the uniform comparison given (1); no odd-dimensional conjecture is needed.

# The four moves

We now prove the finite claims used in (1). At each listed $m$, suppose that a maximizing triple satisfies $F\ge t$, requiring also that it is not simultaneously paired when $\delta=0$. Phase it to positive volume. Norming in each slot and applying rank-one orbital occupations as derivations on volume [A] give
$$
 A_s A_u=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I ,
$$
where $s,u,a$ are distinct in the first identity. On two-forms write $L_i$ for half the sum of the actions of $R_1(A_i)$ on the two orbitals. Put
$$
 U_i=R_2(A_i),\quad D_i=R_2(*A_i)=I-2L_i+U_i,\quad L_2=I-L_0-L_1 .
$$

We use these moves of a pair from position $i$ to $a$, in order:

| Move | New half-degrees $j'$ | Maximum $F_{j'}$ | Reason |
|:---|:---|:---|:---|
| $1\to0$ | $(7,6,l)$ | $F$ | permutation |
| $0\to1$ | $(5,8,l)$ | $f_{j'}$ | [T] |
| $0\to2$ | $(5,7,l+1)$ | $f_{j'}$ | [S] |
| $1\to2$ | $(6,6,l+1)$ | $f_{j'}$ | [M] |

For any two-form $g$ let $\iota_g$ be adjoint to multiplication by $g$. With remaining position $v$, norming and complementary removal give
$$
 F\|\iota_g A_i\|^2=\|g A_a A_v\|^2
 \le F_{j'}\|g A_a\|^2=F_{j'}\|\iota_g(*A_a)\|^2.
$$
Thus $U_i\preceq\alpha_{ia}D_a$ with
$$
 \alpha_{10}=1,\qquad
 \alpha_{ia}=\frac{f_{j'}}t=\frac{j_i(m-j_i+1)}{(j_a+1)(m-j_a)}
 \frac{100000}{100000+\delta}\quad\text{for the other three moves}.
$$
In particular the first comparison does not use a conjectured value, even in the four auxiliary dimensions.

# Input and spectral row

Each successive decompressed line of **cuts67.jsonl.gz** is
$$
 [H,m,b,V,W_0,d_0',J,y',\delta]
$$
in increasing order of $m$ in (1). For $\delta=0$, read $V/10^9$ as $(\sigma,\eta_0,\eta_1,\eta_2)$ and the six numerator-denominator pairs of $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$. Check the strict overlap inequalities and cap tests of [A, Caps at order two, (4)], at $q=j_i$ and $m-j_i$ respectively with the same $\eta_i$. These tests apply because $F\ge f$ and simultaneous pairing is excluded. For $\delta>0$, $V,W_0$ are empty and we use only [R]:
$$
 d_i=(j_i+1)(m-j_i)/m,\qquad u_i=j_i(m-j_i+1)/m .
$$
In both cases $D_i\preceq d_i I$ and $U_i\preceq u_i I$.

Use [T, (2)–(3)] on the twenty-six-form $*A_2$. To make the arithmetic explicit, let
$$
 d=d_2,\quad y=b/10,\quad p=156/[m(m-1)],\quad h(z)=1/[4(z-1)] .
$$
Starting from $a_{14}=c_{14}=0$, for $i=13,\ldots,2$ put
$$
 \beta_i=1-\frac{2(i+1)}{i(m-12+i)},\quad
 a_i=1+\beta_i a_{i+1},\quad c_i=2(13-i)/i+\beta_i c_{i+1}.
$$
For each line check $1<y<d\le13(m-12)/m$ and positivity of all three coefficients in powers of $s-2$ of
$$
 s[d+(s-1)y-1-a_2]-[s(c_2+24)-24]\,[h(d)+(s-1)h(y)].
$$
Thus [T] bounds the sum of positive excesses of eigenvalues of $D_2$ above $y$ by $d-y$. The higher-threshold argument there needs only the displayed tests, not $m\ge400$. As $p<1$, we have
$$
 (d-p)^2(d-y)+\operatorname{Tr}[(D_2-pI)^2(yI-D_2)]\ge0 . \tag{2}
$$

# Positive combination

We use the rows of [S, A positive combination], whose definitions and proofs we adopt with the following specifications. Use $j=(6,7,m-13)$, threshold $t$ and the four moves above. Thus
$$
 T_h(s,u)=\operatorname{Tr}R_h(A_s)R_h(A_u),\quad
 S_h(s,u)=\sum_{i=0}^{\min(b_s,b_u)}(-1)^i\binom{b_u-i}h T_i(s,u).
$$
Here $T_0=1$, $F=S_0(0,1)$ and $T_h(s,s)=T_{b_s-h}(s,s)$.

1. Use the five equations $\sum_u T_1(s,u)-b_s=0$ for $s=0,1,2$, then $S_0(0,2)-F=S_0(1,2)-F=0$. Append $F-t$ and 1.
2. At $(s,u)=(0,1),(0,2),(1,2)$ in order use $w_i,Q_i$ alternating for increasing odd $1\le i<b_s$ as in [A]. Here $b_s\le b_u$ and $b_s+b_u\le2m$.
3. Use all square projection Grams $M_h$ of [A] for $1\le h\le H$, on positions 0 and 1 for $h=1$ and on all positions otherwise. The orders are at most every $b_i$ and $2m-b_i$.

Next for each $a=0,1,2$ take the remaining $s<u$ and use the compressed $K_2(a)$ of [S] and then full $K_h(a)$ at every even $h=4,\ldots,H$. In detail, put
$$
 p_a=m-j_a,\quad r_h=\binom{2p_a}h,\quad
 v=\left(\binom{b_s}h,\binom{b_u}h\right)^t,\quad
 z=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,u),
$$
$$
 G=\begin{pmatrix}S_h(u,s)&z\\z&S_h(s,u)\end{pmatrix},
 \quad B=\frac{G-(F-t)vv^t/r_h}{t},
 \quad K_h(a)=\begin{pmatrix}B&v\\v^t&r_h\end{pmatrix}-P/\lambda ,
$$
where $P$ is the order-$h$ trace Gram on $A_s,A_u,*A_a$ by [A]. At $h=2$ compress by rows $(1,0,-c_s),(0,1,-c_u)$ with $c_i=\binom{j_i}2/\binom{p_a}2$.

As in [S], the three maps
$$
 g\mapsto *((\iota_g A_s) A_u)/\sqrt F,\quad
 g\mapsto *(A_s(\iota_g A_u))/\sqrt F,\quad g\mapsto g A_a
$$
have real Hilbert–Schmidt Gram with leading block $G/F$ and last column $(v^t,r_h)^t$. The calculation in [A, (5)] uses only evenness of $h$ and sufficient degrees: the crossed term selects $h$ of $i$ exchanged indices with sign $(-1)^i$. Projection off the multiplication map gives
$$
 B-G/F=(F/t-1)(G/F-vv^t/r_h)\succeq0 .
$$
Applying the adjoint of that map on the left gives the reductions with Gram $P$. Thus it suffices to bound the squared multiplication norm by $\lambda$. Use $d_a$ at $h=2$ and $f_{(h/2,j_a,p_a-h/2)}$ otherwise. At orders four and six this follows from [F,H]. Only $m=28$ requires higher orders:

| Order | $a=0$ | $a=1$ | $a=2$ |
|:---|:---|:---|:---|
| 8 | $(4,6,18)$ [G] | $(4,7,17)$ [E] | $(4,15,9)$ [E] |
| 10 | $(5,6,17)$ [C] | $(5,7,16)$ [S] | $(5,15,8)$ [T] |

Finally for each $a$ in order append the joint and cubic rows of [S]. Use its eight-by-eight congruence at order two with the **same** $B$ above, then the six-by-six sandwich matrices for
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-j_a)L_a-U_a,\quad (j_a+1)(I-L_a)-D_a,
$$
then those for $\alpha_{ia}D_a-U_i$ for moves into $a$ in table order. Here the centered list of [S] uses $U_2$ itself. These matrices are positive semidefinite by [S], the enlargement above, the caps and the four moves. After all positions append the left side of (2) as one scalar, using $D_2=-I+U_2+2L_0+2L_1$.

Multiply entries of $y'$ whose zero-based indices are outside $J$ by $d_0'$. Use the resulting integers in row order, reading matrix multipliers by lower triangles row by row and reflecting. Take trace products, so off-diagonals count twice. Check the following:

* After the five unrestricted multipliers, each scalar multiplier is positive and each matrix multiplier positive definite.
* Every coefficient in the weighted sum vanishes. The coordinates are 1, the 38 mixed $T_i(s,u)$ with $s<u$ and $1\le i\le b_s$, the 35 real cubic traces of [A], and self traces through $H$ modulo self symmetry. This gives $92$ coordinates at $H=6$ and $97$ at $H=10$, with $631$ and $691$ multipliers respectively.

This is impossible: all trace products are nonnegative and the constant row contributes strictly positively. Thus at the 149 consecutive points all maximizing triples are simultaneously paired, implying $F=f$, while at the four auxiliary points $F<t$. The dimension comparison now proves the theorem.

# Reproduction

Leave the data compressed. Run the three scripts with Python 3.10 or later and assertions enabled. The standard library suffices; gmpy2 is optional for the replay.

* **verifycuts67.py** checks 153 records with 96,603 multipliers, 33,690 positive scalar or leading minor tests and 14,081 zero coefficients. The 894 nonpairing cap checks split as 2, 445, 447 by tests I, II, III in order. The four auxiliary records use 24 ordinary caps. It checks the dimension comparison by the product formula.
* **replaycuts67.py** reconstructs the identities with mixed transfer weights, complementary generators and polarization, using reverse elimination for signs. It tests the spectral inequality at all possible integer counts from 2 up to $\lfloor325/y\rfloor$. It follows the 2,448 individual projection steps from 353 to 2,800 orbitals with the four new bounds and checks the limiting product.
* **checkcuts67.py** supplements these checks with 612 moves, 1,639 inequalities at 80-digit precision, paired products, complex commutators and direct complex Gram checks at orders eight and ten. Its 3,240 rejection tests include changing 3499 to 3500 in the last projection bound: the limiting comparison would no longer suffice.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

[A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/six231.pdf).
[F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/fourall.pdf).
[H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/ridge.pdf), Theorem 1.
[E] [Eight out of twenty-two, twenty-four and twenty-six](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/band789.pdf).
[P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/README.md), including all cuts through 52 orbitals.
[C] [The Yang pairing bound for every even reduction of twenty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/close56.pdf).
[S] [The ten-particle split of 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/steps57.pdf).
[M] [Every even reduction of 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/exact66.pdf).
[B] [Dimension comparison](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/cut56.pdf).
[G] [All even reductions of twenty fermions](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/strip67.pdf).
[T] [The ten-particle reduction of twenty-six fermions](https://github.com/DelicateNorman/pc-90157/blob/cc92dace96240ce1b4ca60f10d2895807595089e/ten26.pdf).
