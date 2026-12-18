---
title: "Joint cubic traces and the last Yang pairing cut in 28 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · finite-dimensional theorem"
---

# Result

Take complex forms on 28 orbitals, with increasing determinants orthonormal, ordinary exterior multiplication, and inner products linear in the second entry. Use brackets for the coefficient of unit volume.

**Theorem.** For arbitrary unit forms of degrees $6,10,12$,
$$
 F=\max |[X_6 X_{10} X_{12}]|^2=\frac{168}{13}.
$$
Equality requires, and is attained by, the three powers
$$
 X_{2k}=e^{i\theta_k}\frac{\omega^k}{k!\sqrt{\binom{14}k}},
 \qquad k=3,5,6,\qquad \omega=\sum_{i=1}^{14}e_{2i-1}e_{2i}
$$
in a common orthonormal basis. Thus the largest reduction eigenvalue in [Q] has the same sharp maximum for six of sixteen, six of eighteen and ten of twenty-two particles, and the exchanged cuts. Their respective traces are $8008,18564,646646$. Indeed the volume maximization is precisely the product norm maximization, by signed conjugate complementation in the remaining slot. Maximizing the overlap with the product in the split of a state gives the largest singular value before squaring.

This replaces the ratio bound $511/500$ of [U]. Together with [O], [D] and the earlier results cited there, it settles all even cuts through 28 orbitals. We do not claim the unrestricted dimension conjecture.

The new ingredient is to use **the same cubic traces** for inequalities from all three slots. They are real parts of ordered traces. The two-body matrices need not commute. An integer certificate cancels every cubic trace and leaves a contradiction in the two-copy weights. The data file **joint28.json** is part of this proof.

# Comparisons and the hypothesis to exclude

For nonnegative even $a,b,c$ with $a+b+c=28$, let
$$
 \phi(a,b,c)=\binom{(a+b)/2}{a/2}\binom{(a+c)/2}{a/2}/\binom{14}{a/2}.
$$
This is symmetric, and is the squared trial value by counting partitions into whole pairs in the displayed basis. Write $f=\phi(6,10,12)=168/13$ and $R=F/f\ge1$. By [D, Result] the largest ratio in this dimension is the larger of $R$ and the ratio for $(8,10,10)$ in actual degrees. The latter is one by [O] with $k=5$. Thus every destination has maximum at most $R\phi$, including permutations of the present triple and destinations with a zero slot. No sharp bound for the present triple has been used.

Suppose there is a maximizing triple not of the stated form. Write $\mathcal I=(6,10,12)$, and $(A,B,C)=(X_a,X_b,X_c)$ in any order, with phases chosen for positive volume. The functional in the first slot is
$$
 [ZBC]=\sqrt F\langle A,Z\rangle,
$$
and similarly at the other slots, by Cauchy–Schwarz at the maximum. In particular $\|AC\|^2=F$. Write $R_r(A)=A_r A_r^*$ for the reduction using the increasing split $(A_r)_{I,J}=\langle e_I e_J,A\rangle$, $|I|=r$, and $\rho_a=R_1(A)$. Testing the three slot functionals on occupation of a given unit orbital counts the orbital once, so $\sum_b\rho_b=I$.

Let $L_g$ denote left multiplication and $\iota_g=L_g^*$. For even $r\le a$ and any $r$-form $g$, norming and the destination bound give
$$
 f\|\iota_g A\|^2\le\phi(a-r,b+r,c)\|g B\|^2 .
 \tag{1}
$$
In fact $F\|\iota_g A\|^2=\|gBC\|^2$ by duality; divide by $R$.

We use the following nonpairing consequence of [U, Overlaps and operator norms, row 356], independent of its later numerical thresholds:
$$
 \|gB\|^2\le d_b\|g\|^2\quad (r=2),\qquad
 (d_6,d_{10},d_{12})=(3143,3583,3673)/1000.
 \tag{2}
$$
For clarity, apply the overlap argument of [D] with the [U] parameters $\sigma=651/1000$ and upper bounds $(696,561,521)/1000$ on absolute paired overlaps. The off-diagonal level factors of the three-position matrix are $\sqrt{p_i p_j}$ with $p_i=\binom{i}{l}/\binom{14-i}{l}$ at half-degrees $i,j$ and level $l$. At level one $\sigma^2-\sigma+2\prod_i p_i>0$, and at level two the leading minors of $\sigma I$ minus this matrix are positive. For each proposed overlap $h$ and the other two positions' first factor $s$, one has $h+2\sqrt{(h-s)/(1-s)}>3\sigma/(2-\sigma)$. These are the tests in [D, Setup and overlap estimates] excluding such overlaps under nonpairing and $R\ge1$. For $k=b/2$, the top squared creation norm $d$ then satisfies
$$
 d\le d_0=(k+1)(14-k)/14,\qquad
 4(k+1)d(d-1)\le14k(d_0-1+h^2)
$$
by [D, (3)], giving (2). The rational check includes all these comparisons.

# Two-copy rows

Here are the precise specializations of [D, Linear certificate system] and [U, Matrix rows] used below. Put $e=1$. For each unordered block $p\le q$ from $\mathcal I$, including self-pairs, use nonnegative weights of sum one with $0\le j\le p$, only even $j$ for $p=q$. For either order $(a,c)$ of the block, the following quantities have the displayed coefficients on it, zero elsewhere:
$$
\begin{aligned}
 T_i(a,c)=\operatorname{Tr}(R_i(A)R_i(C)):\quad&
 \sum_{l=0}^i(-1)^l\binom{a-j}l\binom{c-j}l\binom j{i-l},\\
 S_r(a,c)=\sum_{|I|=r}\|A\,\iota_{e_I}C\|^2:\quad&
 \binom{c-j}{c-r}\binom{a+c-j-r}{c-r}.
\end{aligned}
$$
Use zero outside binomial ranges. The weights are the squared norms of the strings for transfer of one index in $A\otimes C$, starting at $(j,a+c-j)$. Applying the divided raise of order $c-r$ gives the second coefficient, then inversion of $S_r=\sum_i(-1)^i\binom{c-i}r T_i$ gives the first. For a self-pair $T_a=1$ has coefficients $(-1)^j$, removing odd indices. In these expressions identical degrees refer to the same input.

Use $F=S_0(6,10)$. Rows named **one** $a$ and **f** $a,b$ vanish:
$$
 \sum_{i\in\mathcal I}T_1(a,i)-a e,\qquad S_0(a,b)-F\quad (a\ne b).
$$
Row **F** is $F-fe\ge0$. Row **tr** $a,b,r,i$ for $r=2,4,6$ is
$$
 \phi(a-r,b+r,c) S_{i-r}(b,i)-f T_r(a,i)\ge0 .
$$
Here $(a,b,c)$ is a permutation of $\mathcal I$ and $i$ any one of its entries. Test (1) on all columns of the $r$-split of $X_i$.

The matrix rows **M** $i$, $1\le i\le6$, in degree order $\mathcal I$ are positive semidefinite:
$$
 M_i(a,c)=T_i(a,c)-\sum_{l<i}\frac{\binom{a-l}{i-l}\binom{c-l}{i-l}}
 {\binom{28-2l}{i-l}}M_l(a,c),\qquad M_0=T_0 .
$$
These are the Gram matrices of reductions projected onto the kernel of common-index contraction. Its commutator with the adjoint lift in degree $l$ is $28-2l$; the divided lift from the kernel has squared norm factor $\binom{28-2l}{i-l}$, whereas divided contraction of the reduction gives $\binom{a-l}{i-l}R_l(A)$.

# Maps with a fixed slot

For each $b$ take remaining degrees $a<c$ when ordering a matrix. For $r=2,4$ use linear maps on $r$-forms into $(b+r)$-forms,
$$
 Wg=g B,\qquad N_a g=*((\iota_g A)C)/\sqrt F,\qquad
 N_c g=*(A(\iota_g C))/\sqrt F
$$
with $*$ the signed conjugate complement. Norming gives $W^*N_i=R_r(X_i)$ for $i=a,c$: pair against a test $h$ and conjugate the volume with $hB$ and the product inside $*$. All moved degrees are even. Also $W^*W$ is the complementary reduction of $B$, namely the reduction of $*B$ (by duality, $\|gB\|=\|\iota_g(*B)\|$).

Let $n=(\binom ar,\binom cr)^t$, $d=\binom{28-b}r$. The Hilbert–Schmidt Gram of $N_a,N_c,W$ and the Gram after applying $W^*$ are
$$
 \mathcal A=\begin{pmatrix}G/F&n\\ n^t&d\end{pmatrix},\qquad
 Z=\begin{pmatrix}
 T_r(a,a)&T_r(a,c)&S_{a-r}(b,a)\\
 T_r(a,c)&T_r(c,c)&S_{c-r}(b,c)\\
 S_{a-r}(b,a)&S_{c-r}(b,c)&z
 \end{pmatrix},
$$
$$
\begin{aligned}
 G&=\begin{pmatrix}S_r(c,a)&x\\x&S_r(a,c)\end{pmatrix},\\
 x&=\sum_{l=r}^a(-1)^l\binom lr T_l(a,c),\qquad
 z=\sum_{l=0}^r(-1)^l\binom{28-b-l}{r-l}S_{b-l}(b,b).
\end{aligned}
$$
These are the cross and complement identities of [U, Matrix rows]. In the cross term, crossing $l-r$ further indices after choosing the $r$ removed ones gives sign $(-1)^l$ and multiplicity $\binom lr$. The last entry is the trace of the square of the hole reduction: the split formula lifts $R_l(B)$ with sign $(-1)^l$ and contracting the other copy gives the binomial factor. In particular $J=G-Fnn^t/d\succeq0$ by projecting off $W$.

For $r=4$ the squared operator norm of $W$ is at most $R\phi(b,4,24-b)$ by the largest ratio. Thus the following row **P** $b,4$ is positive semidefinite:
$$
 \frac{\phi(b,4,24-b)}f
 \begin{pmatrix}G&Fn\\ Fn^t&Fd\end{pmatrix}-Z .
$$

# One set of cubic traces

From here take $r=2$. On the common 378-dimensional two-form space put
$$
 U_b=R_2(B),\qquad H_b=\tfrac12\mathcal D\rho_b,\qquad
 D_b=W^*W=I-2H_b+U_b .
$$
Here $\mathcal D\rho$ is the sum of the orbital actions on the two factors; the last identity is the split formula. Since $\sum H_b=I$, use the six Hermitian operators in the order
$$
 E=(I,U_6,U_{10},U_{12},H_6,H_{10}),\qquad H_{12}=I-H_6-H_{10}.
$$
Index from 0. Their Gram matrix $K_{ij}=\operatorname{Tr}(E_i E_j)$ is given by
$$
\begin{array}{ll}
 \operatorname{Tr} I=378,&\operatorname{Tr} U_b=\binom b2,\quad
 \operatorname{Tr} H_b=27b/2,\\
 \operatorname{Tr}(U_a U_b)=T_2(a,b),&
 \operatorname{Tr}(U_a H_b)=(a-1)T_1(a,b)/2,\\
 \multicolumn{2}{l}{\operatorname{Tr}(H_a H_b)=(26 T_1(a,b)+ab)/4 .}
\end{array}
$$
Use the displayed entries for the six chosen operators only. Contraction of $U_a$ gives $(a-1)\rho_a$; contraction of $\mathcal D\rho_b$ gives $26\rho_b+b I$.

For $L$ in their real span put
$$
 \mathcal L(L)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i L E_j).
$$
For $L\succeq0$ this matrix is positive semidefinite: the quadratic form is $\operatorname{Tr}(P L P)$ for a real linear combination $P$ of the six operators. The trilinear expression is symmetric by cyclicity and conjugation. If any argument is the identity it is an entry of $K$. Otherwise use a **shared** formal coordinate for each unordered triple of indices from 1 to 5 with repetition. This introduces 35 real coordinates without any sign requirement.

Use the following matrix rows, each the image under $\mathcal L$ of the indicated operator; $k=b/2$:
$$
\begin{array}{c|l}
 \text{pos }b,2& U_b\\
 \text{dc }b& d_b I-D_b\\
 \text{us }b& (15-k)H_b-U_b\\
 \text{ds }b& (k+1)(I-H_b)-D_b\\
 \text{move }b,a& \phi(a-2,b+2,c)D_b/f-U_a .
\end{array}
$$
Use **move** for both orders of the remaining degrees $a,c$. The first operator is a reduction; the second and fifth are positive semidefinite by (2) and (1). For the third take a unit $g$ in its own paired coordinates with weights $w_i$. At each output of $\iota_g B$ at most $15-k$ pairs could have been removed since $2k-2$ orbitals touch at least $k-1$ pairs. By Cauchy–Schwarz the squared norm is at most $15-k$ times the sum of $|w_i|^2$ times joint occupation probabilities of the pairs. Each probability is bounded by the mean of the two individual occupations, giving $\langle g,H_b g\rangle$ for the weighted mean. Complementing $B$ yields the fourth row.

Finally take the real Hilbert–Schmidt Gram of $N_a,N_c$ followed by $WE_i$, $0\le i\le5$. Its lower block is $\mathcal L(D_b)$, its cross block $Y$ consists of the rows of $K$ for $U_a,U_c$, and its upper block is $G/F$. Replacing $J/F$ by $J/f$ can only increase it. This proves positivity of the $8$ by $8$ row **inv** $b,2$:
$$
 \begin{pmatrix}
 (G-(F-f)nn^t/d)/f & Y\\
 Y^t&\mathcal L(D_b)
 \end{pmatrix}.
$$
In particular no inverse, strict positivity of $D_b$, or simultaneous choice of eigenvectors is required.

# Exact contradiction

Read each of the 88 lists in joint28.json as a name, its arguments in order, then an integer or a list of integers. Sum the scalar rows with the indicated multipliers. For a matrix row use the list as the upper triangle of a symmetric multiplier, in row order including the diagonal; add the trace of its product with the row. Thus off-diagonal terms count twice.

The following finite arithmetic instructions reproduce the sign; verifyjoint28.py implements them with rational numbers.

1. Check that scalar multipliers except for **one** and **f** are nonnegative, and that each matrix multiplier is positive definite, for example by positive pivots in symmetric elimination. Thus the sum is nonnegative.
2. Expand the sum in the constant, 42 block weights and 35 cubic coordinates. Every cubic coefficient is zero. For each of the six blocks take the largest coefficient on its weights. Since the weights are nonnegative with sum one, the constant plus these six maxima is an upper bound.
3. That upper bound, with the integers as given and no scaling, is
$$
 -\frac{10553282892932978596166322}{928625}<0 .
$$

This contradiction excludes a nonpaired maximizer. The paired trial supplies the value and all the claimed equality cases.

For context on finding the certificate, we searched the matrix inequalities by semidefinite programming. After rounding multipliers, the 35 coefficients can be corrected individually: for a monomial indexed by $i,j,k$ with $1\le i\le j\le k$, use entry $(j,k)$ of a multiplier for $\mathcal L(E_i)$, counting it twice off the diagonal. For $E_i=H_b$ use the sum of **us** and **pos** divided by $15-b/2$. Clear denominators and check all signs afresh. Only the resulting integers enter the proof.

As a second check, replayjoint28.py collects the cubic coefficients as a polynomial in six formal variables. Division by the variable representing $I$ is exact. It evaluates the quotient on $K$, reconstructing the other rows by triangular inversion, kernel projection and complement strings. Constant shifts within a block are immaterial once absorbed into the constant. The separate checkjoint28.py exercises complex signs, noncommuting traces, paired counts and invalid certificates.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, prior materials for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [D] [Reduction in 28 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4db9efafaef9e0717822510b1cfa2f8e6cfa06b0/reduction28.pdf); [U] [Seven sharp values and two bounds](https://github.com/DelicateNorman/pc-90157/blob/4db9efafaef9e0717822510b1cfa2f8e6cfa06b0/upper28.pdf); [O] [One-orbital descent](https://github.com/DelicateNorman/pc-90157/blob/4db9efafaef9e0717822510b1cfa2f8e6cfa06b0/descent.pdf). These references are at the preceding pin.
