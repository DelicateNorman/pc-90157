---
title: "Yang pairing in the (2,3,3) case: ten fermions in sixteen orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · further case"
---

# Statement

Let $V=\mathbb C^{16}$ with ordered determinants orthonormal in each exterior power. The inner product is linear in the second variable. Write products for exterior products and $[\,\cdot\,]$ for the coefficient of a fixed unit volume form. With $p_i=e_{2i-1}e_{2i}$ in a common orthonormal basis, put
$$
 P_j=\binom8j^{-1/2}\sum_{|I|=j}\prod_{i\in I}p_i .
$$

**Theorem.** For a unit four-form $X$ and two unit six-forms $Y,Z$, all complex,
$$
 |[XYZ]|^2\le 25/7 .
$$
Equality holds exactly on $(P_2,P_3,P_3)$ up to simultaneous unitary changes of orbitals and separate phases.

This is the triple of half-degrees $(2,3,3)$ in [Q]. Thus the sharp squared norms for products of degrees $(4,6)$ and $(6,6)$ in this dimension both equal $25/7$. Equivalently the largest eigenvalues for four of ten and six of twelve fermions have this same sharp bound in the convention of traces $\binom{10}4$ and $\binom{12}6$ respectively. Their extremal pure states are $P_5$ and $P_6$ up to unitary change and phase, by signed conjugate complementation as in [E]. The bound is attained: splitting eight pairs into groups of two, three and three gives
$$
 |[P_2P_3P_3]|=\frac{8!}{2!\,3!\,3!\sqrt{\binom82}\binom83}=\frac5{\sqrt7}.
$$

We use the sharp four-by-four result [E] only for the estimate $\|X^2\|^2\le45/14$ at $m=8$. Our argument here first excludes large two-particle singular values at a hypothetical superior maximum. To exclude the complementary range we use a second variation at a maximizing six-form and an alternating sum of overlaps of reductions.

# Identities

Let $L_A$ be multiplication by $A$; write $\iota_i=L_{e_i}^*$. For $A$ of degree $d$ let $R_j(A)=A_j A_j^*$ where $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ on increasing $j$- and $(d-j)$-subsets. In particular $\rho_A=R_1(A)$ has trace $d\|A\|^2$. For arbitrary forms of fixed respective degrees,
$$
 \|AB\|^2=\sum_{j=0}^{\min(\deg A,\deg B)}(-1)^j
 \operatorname{Tr}\big(R_j(A)R_j(B)\big),\qquad R_0(A)=\|A\|^2 .
 \tag{1}
$$
Indeed the inner product of two concatenated determinants is a determinant of pairings. In its permutation expansion group the terms by the number $j$ of indices crossing from the first block to the second in either direction. Within each block move the crossing indices to the front, with signs included in the split matrices. The interchange has sign $(-1)^j$ (the two crossing groups pass the intervening indices twice). The internal permutations give determinant pairings. Thus if the crossing sets on the left are $I,J$, the right ones are $J,I$, while the noncrossing sets $S,T$ match, giving
$$
 (-1)^j\sum_{I,J,S,T}
 \overline{(A_j)_{I,S}(B_j)_{J,T}}\,(A_j)_{J,S}(B_j)_{I,T}.
$$
This is the claimed trace. The determinant expansion includes cancellations for repeated orbitals, so no exclusion between the two factors is imposed on the sum.

In particular for any two-form $g$ and form $A$ of degree at least two,
$$
 \|gA\|^2=\|g\|^2\|A\|^2-\operatorname{Tr}(\rho_g\rho_A)+\|L_g^* A\|^2.
 \tag{2}
$$
Here $\langle g,R_2(A)g\rangle=\|L_g^*A\|^2$ by definition.

# At a maximum

Write $\lambda$ for the maximum modulus of $[XYZ]$, $F=\lambda^2$. For each fixed $X$, polarization in $Y,Z$ and the parallelogram identity allow a maximizing pair with $Y=Z$, since $4YZ=(Y+Z)^2-(Y-Z)^2$. Fix **any** maximizing diagonal triple, phased so $[XY^2]=\lambda$. Then $\lambda=\|Y^2\|=\|XY\|$. As linear functionals of their arguments, we have
$$
 [HY^2]=\lambda\langle X,H\rangle,\qquad
 [XUY]=\lambda\langle Y,U\rangle
 \tag{3}
$$
by equality in Cauchy–Schwarz. In every term contributing to the volume, each chosen unit orbital occurs in exactly one of the three factors in a basis starting with that orbital. Inserting the projection onto its occupation in each slot in turn, adding and using (3) gives
$$
 \rho_X+2\rho_Y=I .
 \tag{4}
$$

The key second variation is valid for every six-form $k$:
$$
 2\|Yk\|^2\le F\big(\|k\|^2+|\langle Y,k\rangle|^2\big).
 \tag{5}
$$
In $\|(Y+zk)^2\|^2\le F\|Y+zk\|^4$, average over the argument of $z$. The constant terms agree and the coefficients of $|z|^2$ are $4\|Yk\|^2$ and $2F(\|k\|^2+|\langle Y,k\rangle|^2)$ respectively. Divide the difference by $|z|^2$ and let $|z|\to0$.

Take $k=gX$ for any two-form $g$. By (3) and isometry of complementary pairing,
$$
 \|Y(gX)\|=\max_{\|H\|=1,\ \deg H=4}|[X(gH)Y]|=\lambda\|L_g^*Y\| .
$$
Consequently
$$
 2\|L_g^*Y\|^2\le\|gX\|^2+|\langle Y,gX\rangle|^2\le2\|gX\|^2 .
 \tag{6}
$$
The weaker inequality on the right suffices for the next step; the first is needed later.

# A dichotomy

Let $K=X_2$ and $s=\|K\|_{\rm op}>0$. As in [E], by symmetric unitary congruence take a unit two-form $g$ with $K\bar g=sg$. Set $x=s^2$, $t=\operatorname{Tr}(\rho_g\rho_X)$. We recall that
$$
 s=\langle g^2,X\rangle,\qquad x\le 7/4,\qquad t\ge 2x/7 .
$$
Indeed write $g=\sum_i\sqrt{q_i}\,p_i$ in a suitable orthonormal basis, $q_i\ge0$, $\sum q_i=1$. Then $x\le\|g^2\|^2=2(1-\sum q_i^2)\le7/4$. Equality at $7/4$ implies that all $q_i=1/8$ and $X$ is proportional to $g^2$. Also the probability that pair $i$ is occupied in $X$ is at least $xq_i/(1-q_i)$ by Cauchy–Schwarz on the $p_i$ row of $Kg=sg$ in this basis; $q_i=1$ is excluded by $x>0$. Both orbitals have at least that occupation. Hence $t\ge2x\sum_i q_i^2/(1-q_i)\ge2x/7$ by Cauchy–Schwarz.

Complementary pairing in degree eight, (3), (2), (4) and (6) now give
$$
 \begin{aligned}
 \lambda s=|[(gY)^2]|&\le\|gY\|^2
 =t/2+\|L_g^*Y\|^2\\
 &\le t/2+\|gX\|^2
 =1-t/2+x\le1+6x/7.
 \end{aligned}
$$
Since the paired trial value gives $\lambda\ge5/\sqrt7$,
$$
 0\le1+6s^2/7-5s/\sqrt7
 =\tfrac67(s-\sqrt7/3)(s-\sqrt7/2).
$$
Thus either $x\le7/9$, or $x=7/4$. In the latter case $\lambda=5/\sqrt7$ and $X$ has the required form.

# Excluding the small branch

Put $T_j=\operatorname{Tr}(R_j(X)R_j(Y))$, $p_j'=\operatorname{Tr}(R_j(X)^2)$, and $B=L_X^*Y$. By (1) and (4),
$$
 F=1-T_1+T_2-T_3+\|B\|^2,\qquad T_1=2-p_1'/2 .
 \tag{7}
$$
We have $T_3\ge\|B\|^2$. In fact $R_3(X)=\sum_i|\iota_i X\rangle\langle\iota_i X|$ since the columns of $X_3$ are $-\iota_i X$. Set $v_i=L_{\iota_i X}^*Y$, so $T_3=\sum_i\|v_i\|^2$. Then
$$
 \sum_i\iota_i v_i=-4B
$$
because $\sum_i(\iota_i X)e_i=-4X$. Pairing with $B$ and using $\sum_i\|e_i B\|^2=14\|B\|^2$ gives $16\|B\|^2\le14T_3$, also valid for $B=0$.

Apply (6) to every column $g_I=L_{e_I}^* X$ of $K$ and sum over increasing two-subsets $I$. As $\sum_I |g_I\rangle\langle g_I|=R_2(X)$ the left side sums to $2T_2$, and the squared scalar products on the right sum to $\langle B,R_2(X)B\rangle\le x\|B\|^2$. By (2),
$$
 \sum_I\|g_I X\|^2=6-3p_1'+p_2' .
$$
Here $\sum_I\|g_I\|^2=6$ and $\sum_I\rho_{g_I}=3\rho_X$: after fixing one orbital, each triple of remaining indices in the one-particle contraction occurs for the three choices of a two-subset, with the same sorting sign in the two factors. The last term is $\sum_I\langle g_I,R_2(X)g_I\rangle$. Therefore
$$
 2T_2\le6-3p_1'+p_2'+x\|B\|^2 .
 \tag{8}
$$

Using (7)–(8), followed by (1) on $X,X$ (the first and third splits are signed transposes), gives
$$
 F\le2-p_1'+p_2'/2+x\|B\|^2/2
 =1+\tfrac12\|X^2\|^2+\tfrac12 x\|B\|^2 .
$$
Moreover $\|B\|^2\le\max_{\|u\|=1,\ \deg u=2}\|uX\|^2\le1+x$ by (2) and the definition of $s$. Since [E] gives $\|X^2\|^2\le45/14$, the small branch $x\le7/9$ would imply
$$
 F\le1+45/28+\tfrac12(7/9)(1+7/9)=7481/2268<25/7 ,
$$
contradicting the trial value. This proves the bound and forces $X$ to be a phased $P_2$ at every diagonal optimum.

# Arbitrary equality cases

If $X,Y,Z$ maximize, the same $X$ occurs in a diagonal maximum: polarize the last two entries as above and take any nonzero normalized sum or difference, using equality in the modulus and norm bounds. Thus work in a paired basis with $X=P_2$ up to phase.

Consider the matrix of $[P_2 Y Z]$ on increasing six-subsets. A row with $d$ whole pairs, $0\le d\le3$, has $2+d$ untouched pairs, from which two must be chosen for the $P_2$ term. This forces the column, with the same number $d$ of whole pairs. Hence the four blocks have absolute row and column sums $1,3,6,10$ respectively in units of $1/\sqrt{28}$. Only the last block can attain $10/\sqrt{28}=\lambda$. There the matrix, up to scalar, joins disjoint three-subsets of eight, since whole pairs commute. Its square has positive entries between three-subsets differing by a single replacement: their union has size four, leaving room for a disjoint three-subset. These replacements connect the entire block. The square is therefore irreducible; its highest eigenvalue is simple by Perron–Frobenius and the constant vector spans that eigenspace. Thus both six-forms are $P_3$ up to phases. The converse was checked by counting.

# Sources and scope

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and our [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816); Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Conjecture 5.6 and Lemma 5.7.
* [E] Zhang and Cui, [Yang pairing for the exterior product of two four-forms in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/f71ea66ff5994587cbe6e4849073a4f0ed043b35/extension.pdf), theorem at $m=8$, and the norming two-form calculation. This is the preceding paper in the same [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). The new step here is (5)–(8), converting a variation in degree six into a bound using degree four.

The new case uses sixteen orbitals. No general bound for all products involving a six-form is asserted.
