---
title: "Three six-forms in eighteen orbitals: the sharp Yang bound"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · the balanced triple (3,3,3)"
---

# Theorem

Use $V=\mathbb C^{18}$ with increasing determinants orthonormal and inner products linear in the second argument. Write $[\,\cdot\,]$ for the coefficient of a unit volume vector, and juxtaposition for exterior multiplication. For unit complex six-forms $X,Y,Z$,
$$
 |[XYZ]|^2\le 100/21 .
$$
The maximizing triples, up to independent phases, are exactly three copies in a common orthonormal basis of
$$
 P=\frac1{\sqrt{84}}\sum_{1\le i<j<k\le9}p_i p_j p_k,\qquad
 p_i=e_{2i-1}e_{2i}.
$$
In particular, the sharp largest eigenvalue for the six-body reduction of twelve fermions in eighteen orbitals is $100/21$ at trace $\binom{12}6=924$. The maximizing pure states are the normalized sixth powers of the equal-weight pairing form, up to phase and unitary change of basis. Indeed signed conjugate complementation identifies the third slot with a unit twelve-form; the first two then give its reduction by the contraction formula in [T]. Counting ordered partitions gives $|[P^3]|=\binom63/\sqrt{84}=10/\sqrt{21}$.

We use diagonal reduction and a variation in a single orbital as in [T]. The main point is to bound the two-particle purity from **both** sides at a putative superior maximum. One direction uses partial contraction of the three-body reduction. In the other direction we test against products of a two-form and a four-form and sum over all two-particle eigenvectors.

# Setup

Let $\lambda$ be the maximum modulus. It is attained on a triple of identical unit forms by symmetric reduction. Here are details. Among maximizers choose one with greatest sum of the three squared absolute pairwise overlaps. For any nonproportional pair $A,B$, write $A=\alpha U+\beta W$, $B=\alpha U-\beta W$ after rephasing to make $r=\langle A,B\rangle\ge0$, with $U,W$ orthonormal and $\alpha,\beta$ positive of squares $(1\pm r)/2$. Then $AB=\alpha^2 U^2-\beta^2 W^2$, so replacing both by $U$ or both by $W$ still maximizes. The weighted average of the new scores with weights $\alpha^2,\beta^2$ exceeds the old score by $1-r^2$, since the overlaps with the third entry average to the previous sum. This is impossible.

Write $R_j(A)=A_jA_j^*$ where $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ for increasing subsets of sizes $j,\deg A-j$. Thus $\operatorname{Tr}R_j(A)=\binom{\deg A}j\|A\|^2$. We use the split identity proved by determinant expansion in [S, (1)]:
$$
 \|AB\|^2=\sum_{j=0}^{\min(\deg A,\deg B)}(-1)^j\operatorname{Tr}(R_j(A)R_j(B)).
 \tag{1}
$$

Fix any diagonal maximizer $X$, phased so $[X^3]=\lambda$. Set $F=\lambda^2$, $R_j=R_j(X)$ and $p=\operatorname{Tr}R_2^2$, $q=\operatorname{Tr}R_3^2$. Norm attainment in one slot gives
$$
 [X^2 H]=\lambda\langle X,H\rangle,\qquad R_1=I/3.
 \tag{2}
$$
Indeed substituting the projection of $X$ onto occupation of any one unit orbital gives $\lambda/3$ on the left: each volume term uses the orbital exactly once in three symmetric positions. Since the splits of sizes $j$ and $6-j$ are signed transposes, their purities coincide. Thus (1) and $\operatorname{Tr}R_1^2=2$ give
$$
 F=\|X^2\|^2=2-4+2p-q=-2+2p-q .
 \tag{3}
$$

# Lower bound on $p$

Let $a_i$ denote removal of orbital $i$, $a_i^*$ its insertion. On operators on exterior powers put
$$
 C(A)=\sum_i a_i A a_i^*,\qquad D(A)=\sum_i a_i^* A a_i .
$$
They are adjoints in the Hilbert–Schmidt inner product and lower or raise the degree by one. On degree $j$ we have
$$
 (CD-DC)(A)=(18-2j)A,\qquad
 C(R_j)=(7-j)R_{j-1},\qquad C(I_j)=(19-j)I_{j-1}
$$
for the applicable indices, where $I_j$ is the identity in degree $j$. For the first formula use $a_i a_l^*=\delta_{il}-a_l^*a_i$ on both sides of $A$ in $CD$: the constant term contributes $18A$, each single contraction subtracts $jA$, and the double remainder is $DC(A)$. For the second formula, each complement set of size $7-j$ in the $(j-1)$-split is counted once per choice of removed index, the two sorting signs cancelling. The last follows by counting available orbitals.

Set $A=R_2-(15/153)I_2$, $B=R_3-(20/816)I_3$. By (2) we have $C(A)=0$ and $C(B)=4A$. Hence
$$
 \|D(A)\|_{\rm HS}^2=14\|A\|_{\rm HS}^2,\qquad
 \langle D(A),B\rangle_{\rm HS}=4\|A\|_{\rm HS}^2 .
$$
Cauchy–Schwarz (or the trivial inequality for $A=0$) implies
$$
 q-\frac{400}{816}\ge\frac{16}{14}\left(p-\frac{225}{153}\right).
$$
Consequently by (3) and the trial value,
$$
 \frac{100}{21}\le F\le\frac{18p-17}{21},\qquad p\ge\frac{13}{2}.
 \tag{4}
$$

# A decreasing bound for $F$

Take an orthonormal eigenbasis $g_i$ of $R_2$ with eigenvalues $u_i$. For $L_g$ multiplication by $g$, put $h_i=L_{g_i}^*X$. Then
$$
 \|h_i\|^2=u_i,\qquad
 \|g_i X\|^2=1-\operatorname{Tr}(R_1(g_i)R_1)+u_i=u_i+1/3 .
$$
Here we used (1), (2), and $\operatorname{Tr}R_1(g_i)=2$. Using (2) on $H=g_i h_i$ and pairing complementary degrees eight and ten gives
$$
 \lambda u_i=|[(g_i X)(h_i X)]|
 \le\sqrt{u_i+1/3}\,\|h_i X\|.
$$
Summing yields
$$
 F\sum_i\frac{u_i^2}{u_i+1/3}\le\sum_i\|h_i X\|^2 .
 \tag{5}
$$

The right side is known exactly. For $0\le j\le4$,
$$
 \sum_i R_j(h_i)=\binom{6-j}{2}R_j .
$$
Indeed the sum over a complete orthonormal basis is independent of that basis, as $h_i$ is antilinear in $g_i$. On determinant vectors every complement of size $6-j$ contributes for each choice of a two-subset, with equal signs in the two factors because the removed pair passes the $j$ retained indices with positive sign. Thus (1) and (3) give
$$
 \sum_i\|h_i X\|^2
 =15-10\cdot2+6p-3q+p
 =1+p+3F .
 \tag{6}
$$

By Yang's two-particle theorem [R, Theorem 5.5] on six fermions in eighteen orbitals, $0\le u_i\le 7/3$: multiply the trace-one bound $(18-6+2)/(5\cdot18)$ by $\binom62$. Use the identity
$$
 \frac{u^2}{u+1/3}-\frac{144u^2+192u-7}{600}
 =\frac6{25}\frac{(7/3-u)(u-1/12)^2}{u+1/3}\ge0
$$
on this interval. There are 153 eigenvalues with sum 15 and sum of squares $p$. Equations (5)–(6) give
$$
 F\left(\frac6{25}p+\frac{603}{200}\right)\le1+p+3F,\qquad
 F\le\frac{200(1+p)}{48p+3}.
$$
This bound is strictly decreasing in $p$. By (4) it is at most its value at $13/2$, namely $100/21$. Equality thus holds throughout, and every $u_i$ is either $7/3$ or $1/12$. Their sum forces exactly one $7/3$. The equality statement of the two-particle theorem [R] now forces $X$ to be $P$ up to orbital unitaries and phase.

# All triples

With $P$ fixed, the bilinear form $[P Y Z]$ has simple top singular value. Split six-subsets into blocks by the number $d$ of whole pairs. A row in this block has $3+d$ untouched pairs from which the three pairs of the $P$ term must be chosen; its column then has $d$ whole pairs as well. Both absolute row and column sums in the block are $\binom{3+d}{3}/\sqrt{84}$. Only $d=3$ can attain the top value $20/\sqrt{84}$. Its matrix up to scalar joins disjoint three-subsets of nine, with no relative signs. Its square is strictly positive (two three-subsets leave at least three elements outside their union), proving simplicity by Perron–Frobenius.

For completeness apply the multiplicity argument of [T]. At any maximizing triple with a nonproportional pair, the bilinear form fixing the third entry must have a multiple top singular value: both members of the pair maximize its operator norm in the first slot by symmetry. The set of maximizing triples with a repeated top singular value for at least one fixed slot is closed by continuity. It contains no proportional triples by the diagonal classification and simplicity just proved. If nonempty, maximize the overlap score on this compact set, then apply the two replacements from the setup to a nonproportional pair. The fixed third entry keeps its multiplicity, so both replacements stay in the set, again contradicting maximality. This proves the equality statement.

# Sources

* [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157), [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816), and [prior balanced reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c040409583e10d9d30d4baf6e349c70fb1002ce3/yang/balanced.md).
* [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 with equality cases, and Conjecture 5.6.
* [T] Zhang and Cui, [twelve-orbital companion](https://github.com/DelicateNorman/pc-90157/blob/be149724e1907e8b998eed0d8aa2fff5e2ee00cc/proof.pdf); [S] the [sixteen-orbital companion](https://github.com/DelicateNorman/pc-90157/blob/c096154bc9f8488129c6a3498a6ce2220d44076c/six.pdf), equation (1). We use the determinant identity, not an extrapolation of that bound.

The result concerns only the triple $(3,3,3)$, not every cut in eighteen orbitals.
