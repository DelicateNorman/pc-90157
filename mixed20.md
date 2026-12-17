---
title: "Yang pairing for degrees four, six and ten in twenty orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · half-degrees (2,3,5)"
---

# Result

Take $V=\mathbb C^{20}$ with increasing determinants orthonormal and inner products linear in the second argument. Write products for exterior products and $[\,\cdot\,]$ for the coefficient of a unit volume form. For arbitrary unit complex forms $X,Y,Z$ of degrees $4,6,10$,
$$
 |[XYZ]|^2\le 14/3.
$$

Equality holds precisely on $(P_2,P_3,P_5)$ up to simultaneous unitaries and individual phases, with
$$
 P_j=\binom{10}j^{-1/2}\sum_{|I|=j}\prod_{i\in I}e_{2i-1}e_{2i}.
$$
Indeed $|[P_2P_3P_5]|=10\sqrt{\binom{10}5/(\binom{10}2\binom{10}3)}=\sqrt{14/3}$. Equivalently the sharp maximum of the largest eigenvalue is $14/3$ for four of ten, four of fourteen and six of sixteen fermions (traces $210,1001,8008$), respectively. The maximizing pure states are $P_5,P_7,P_8$ up to unitary change and phase. As in [Q], signed conjugate complementation in any one slot takes $P_j$ to $P_{10-j}$ up to phase and identifies the other two slots with the contraction defining the eigenvalue.

The proof uses the $(3,3,4)$ result [A] and a sum over contractions as in the companion $(2,4,4)$ paper [B]. The two large degrees are now unequal. We keep the one-particle overlap in the estimate until the final scalar contradiction.

# Transfer and two-particle directions

Use $R_j(A)=A_j A_j^*$, with $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ for increasing subsets of sizes $j,\deg A-j$. Set $\rho_A=R_1(A)$ and let $L_g$ be multiplication by $g$. Thus $\langle g,R_j(A)g\rangle=\|L_g^*A\|^2$ for $g$ of degree $j$. We use the split formula proved in [S, (1)]:
$$
 \|AB\|^2=\sum_{j=0}^{\min(\deg A,\deg B)}
 (-1)^j\operatorname{Tr}\big(R_j(A)R_j(B)\big).
 \tag{1}
$$

Take any maximizing triple, phased so $[XYZ]=\lambda>0$. Put $F=\lambda^2\ge F_0=14/3$. The functional in any single slot is $\lambda$ times inner product with the corresponding maximizing vector in the first argument, by equality in Cauchy–Schwarz. In particular $F=\|XY\|^2$. Inserting an orbital occupation projection in each slot in turn and summing counts each volume term exactly once. Hence
$\rho_X+\rho_Y+\rho_Z=I$.

For a unit two-form $g$, write
$$
 \begin{aligned}
 x&=\|L_g^* X\|^2,\quad y=\|L_g^*Y\|^2,\quad z=\|L_g^*Z\|^2,\\
 a&=\|gX\|^2,\quad b=\|gY\|^2,\quad c=\|gZ\|^2,\quad
 t=\operatorname{Tr}(\rho_g\rho_X),\quad v=\operatorname{Tr}(\rho_g\rho_Y).
 \end{aligned}
$$
From (1) and $\operatorname{Tr}\rho_g=2$ we have
$$
 a=1+x-t,\quad b=1+y-v,\quad c=t+v-1+z,\qquad 2x/9\le t\le2 .
 \tag{2}
$$
For the lower bound on $t$, put $g$ in paired coordinates with weights $r_i$ [R]. Each output two-subset of $L_g^*X$ permits at most nine removed pairs. By Cauchy–Schwarz, $x$ is at most nine times the sum of their joint occupations weighted by $r_i^2$, and $t$ counts both individual occupations with these weights. The upper bound follows from $\rho_X\le I$.

The norming functionals in the second and third slots imply
$$
 Fy=\|(gX) Z\|^2\le F a,\qquad
 Fz=\|(gX) Y\|^2\le(35/6)a .
$$
For example, norm the functional $W\mapsto[X(gW)Z]$ on unit four-forms, then use that $gX$ is of degree six. For $Z$ the test is on eight-forms and we apply [A] to two six-forms. Thus
$$
 y\le a,\quad z\le5a/4,\quad b+c=t+y+z\le t+9a/4=M.
 \tag{3}
$$

Now use an orthonormal Takagi basis of $K=X_2$. As in [E], its vectors $g$ satisfy $K\bar g=s g$ with $s\ge0$, $x=s^2$, $s=\langle g^2,X\rangle$. We have $x\le\|g^2\|^2=2(1-\sum_i r_i^4)\le9/5$, with equality at the upper end only for a phased $P_2$ in paired coordinates. Put $r=\sqrt5 s$. Since $\lambda s=|[(gY)(gZ)]|\le\sqrt{bc}$,
$$
 F_0x\le bc,\qquad
 28r\le 2\sqrt{210}\,\lambda s\le15b+14c\le14/5+14M .
 \tag{4}
$$
Here $b\le14/5$ by Yang's two-particle theorem [R] for two of eight in twenty orbitals (trace $28$). Equations (2) and (4) give
$$
 0\le\frac{49}{25}+\frac95x-\frac85r-\frac{2x}9
 =\frac{(r-3)(71r-147)}{225}.
$$
Since $r\le3$, if any $r=3$, then $\lambda=\sqrt{F_0}$ and $X$ is paired. We exclude the alternative that every $r\le147/71$. In this branch $\|R_2(X)\|_{\rm op}\le(147/71)^2/5<1$, so $x<1$ and $a<2$ for **every** unit two-form.

# A lower and an upper constraint on the same sum

Set $T_j=\operatorname{Tr}(R_j(X)R_j(Y))$, $T=T_1$, $P=T_2$, $B=T_4=\|L_X^*Y\|^2$. We have $0\le B\le\sup_g\|gX\|^2\le2$ by duality with unit two-forms. Also $16 B\le18 T_3$. In fact put $u=L_X^*Y$, $u_i=L_{\iota_i X}^*Y$ with $\iota_i$ orbital removal. Then $T_3=\sum_i\|u_i\|^2$ by the columns of the third split. The identity $\sum_i(\iota_i X)e_i=-4X$ gives $\sum_i\iota_i u_i=-4u$. Pair with $u$ and use $\sum_i\|e_i u\|^2=18\|u\|^2$. Thus by (1),
$$
 F=1-T+P-T_3+B,\qquad P\ge11/3+T-B/9=P_0 .
 \tag{5}
$$

In the Takagi basis set $h_g=L_g^*Y$. The $Y$ norming equation gives
$$
 \lambda y=|[(gZ)(Xh_g)]|\le\sqrt c\,\|Xh_g\|.
$$
Multiply by $x$ and sum. Since $R_2(X)$ has this eigenbasis, $\sum_g xy=P$. Hence
$$
 F P^2\le S\,W,\qquad
 W=\sum_g x^2c,\qquad S=\sum_g\|Xh_g\|^2 .
 \tag{6}
$$
For $0\le j\le4$ the sum of $R_j(h_g)$ is $\binom{6-j}2 R_j(Y)$ by basis invariance and counting removed indices, as in [B]. Thus
$$
 S=15-10T+6P-3T_3+B=12-7T+3F+3P-2B .
 \tag{7}
$$

We will prove the scalar estimate
$$
 t(xc+a/4-v/2)\le (11/40)(1-t).
 \tag{8}
$$
For $t>0$ multiply by $x/t$; when $t=0$ we also have $x=0$ and assign $x/t=0$, so the multiplied inequality still holds. As in [M, (8)] we have
$$
 \sum_g x/t\le15,\qquad \sum_g x=6,\qquad \sum_g xv=3T.
$$
For the last identity take the trace of $R_2(X)$ against the sum of the two one-orbital actions of $\rho_Y$, counting three partners per occupied orbital of $X$. For the first let $D$ be the corresponding sum for $\rho_X$. Since $\langle g,Dg\rangle=t$, Cauchy–Schwarz gives
$$
 \sum_g\frac{x}{t+\delta}\le\operatorname{Tr}\big(R_2(X)(D+\delta I)^{-1}\big)
 =\sum_{i<j}\frac{p_{ij}}{n_i+n_j+\delta}\le15
$$
for $\delta>0$, with joint and individual occupations $p_{ij}, n_i$ in an orbital eigenbasis of $\rho_X$. Indeed $4/(n_i+n_j)\le 1/n_i+1/n_j$ on positive arguments, zero occupations do not contribute and $\sum_{j\ne i}p_{ij}=3n_i$. Send $\delta$ to zero. Thus (8), using $a\ge y$, gives
$$
 W\le99/40+3T/2-P/4=C .
 \tag{9}
$$

# The contradiction

By (6)–(9) we need
$$
 F(P^2-3C)\le(12-7T+3P-2B)C.
$$
But $P\ge P_0\ge 3+T$, so $P^2-3C>0$ even using $C\le99/40+3T/2$. Replacing $F$ by $14/3$ requires
$$
 \Delta=(14/3)P^2-(26-7T+3P-2B)C\le0 .
$$
This quadratic in $P$ has positive leading coefficient and derivative at $P_0$ equal to $13967/360+55T/12-46B/27>0$. Yet
$$
 \Delta(P_0)
 =\frac{119 B^2}{972}+\frac{215 BT}{108}-\frac{3869 B}{3240}
 +\frac{29 T^2}3-\frac{1043 T}{180}+\frac{5489}{1080}>0.
$$
Indeed dropping the first two terms and replacing $B$ in the negative term by two leaves a quadratic of positive leading coefficient and negative discriminant. This excludes the small branch.

# Exact verification of (8)

All we need are $0\le x\le1$, $0\le t\le2$, $a\ge0$, $t\ge2x/9$, and (2)–(4). Set
$$
 d=t-1+5a/4,\quad
 D=(11/40)(1-t)-t(a/4+xd),\quad
 L=(11/40)(1-t)-t(a/4+d/2),\quad
 J=t(x-1/2).
$$
Here $D$ denotes a scalar. We have $c\le d+v$, $b\le1+a$, $M^2\ge4F_0x$.

For $x\le1/2$ the gap in (8), right minus left, is at least $D+t(1/2-x)v$. Since $v\ge0$ and $v\ge c-d\ge F_0x/(1+a)-d$, it suffices that at least one of
$$
 D,\quad G=(1+a)D+t(1/2-x)(F_0x-(1+a)d),\quad G+5D
$$
is nonnegative. Indeed the gap is at least both $D$ and $G/(1+a)$, so these two cannot both be negative under the third test.

For $x\ge1/2$ the gap is at least $L-Jc$ since $v\ge c-d$. Now $c(M-c)\ge F_0 x$ by (3)–(4), and $J\ge0$. Thus it suffices to check both
$$
 2L-JM\ge0,\qquad L^2-LJM+J^2 F_0x\ge0 .
$$
Together these give $2L-JM\ge J\sqrt{M^2-4F_0x}$, as required, without dividing by $J$.

**Reproduction.** The polynomials just specified have degree at most four in each variable. Here is the finite rational check in boxes235.py, using the subdivision rule from [M].

1. For $j=0,1$ separately substitute $x=(u+j)/2$, $t=2w$. For each polynomial $\sum c_{mn}u^m w^n$ initialize the array
$$
 A_{ik}=\sum_{m\le i,n\le k}c_{mn}
 \frac{\binom im\binom kn}{\binom4m\binom4n}
 \quad (0\le i,k\le4).
$$
These are its Bernstein coefficients by binomial expansion. Since the basis functions are nonnegative and sum to one, the minimum coefficient bounds the polynomial from below on the closed box.
2. Exclude a box if any one of $-a,2x/9-t,4F_0x-M^2$ has all coefficients strictly positive. Otherwise accept it if one of the three tests for $j=0$, or both tests for $j=1$, have nonnegative coefficients throughout, using the appropriate branch.
3. On a remaining box bisect, alternating coordinates starting with $w$. In each line along the split coordinate, take successive neighbor averages until one entry remains. First entries from the successive lines and last entries in reverse order are the two child coefficient lines, by the binomial substitution of $u/2,(1+u)/2$ or likewise for $w$. Overall positive scaling of an array does not affect these tests.

This gives 262 terminal boxes and maximum depth 17 from the two starting boxes. No undecided box is accepted. A second implementation, replay235.py, uses degree five in each coordinate and recovers coefficients by rational interpolation on every box from scratch. Starting with the other coordinate, it verifies 166 boxes and excludes 260.

# Equality and references

We have shown that $X$ must be paired. Fix $X=P_2$ in a paired basis. In the matrix of $[P_2 Y Z]$ a row indexed by a six-subset with $j$ whole pairs has $4+j$ untouched pairs. Choose two for the term of $P_2$; the column is forced and has $2+j$ whole pairs, hence $2+j$ untouched pairs. The two absolute sums on this block are therefore $\binom{4+j}2/\sqrt{45}$ per row and $\binom{2+j}2/\sqrt{45}$ per column. Columns with fewer than two whole pairs are zero. Only $j=3$ can attain $\sqrt{14/3}$ by the geometric mean bound on the operator norm. Its matrix up to scale joins disjoint three- and five-subsets of ten with positive signs. Its row Gram matrix connects three-subsets differing by one replacement because they leave six unused elements. Such replacements connect all rows, so Perron–Frobenius gives simplicity of the largest singular value. By regularity the corresponding directions are the constant vectors, giving $Y=P_3$ and $Z=P_5$ up to phases.

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816); [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, companion papers in [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [E] [symmetric split](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/extension.pdf), [S] [determinant expansion](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/six.pdf), [M] [trace estimate and certificate method](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/mixed.pdf), [A] [the (3,3,4) result](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/twenty.pdf). [B] The $(2,4,4)$ companion in this repository (equal8.pdf); we only use the summation method here.

This proves the stated half-degrees. Together with the other cases in the submission and the known two-particle theorem, it covers all cuts through twenty orbitals. It does not resolve all dimensions.
