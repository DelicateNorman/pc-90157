---
title: "Yang pairing for six-forms with uniform one-body occupations"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · constrained diagonal theorem in every even dimension from 24"
---

# Theorem

Let $m\ge12$ and $N=2m$. Work over the complex numbers with ordinary exterior multiplication, increasing determinants orthonormal and inner product linear in the second entry. Write $R_j(X)=X_jX_j^*$, where the split has entries $\langle e_I e_J,X\rangle$ on increasing $j$- and $(6-j)$-subsets for a six-form $X$. Put $\rho_X=R_1(X)$.

For every unit six-form $X$ with $\rho_X=(3/m)I$ we have
$$
 \|X^2\|^2\le F_0=\frac{20(m-3)(m-4)(m-5)}{m(m-1)(m-2)} .
 \tag{1}
$$
Equality holds precisely for normalized third powers of the equal-weight pairing form
$\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ in an orthonormal basis, up to phase.

The hypothesis is uniformity of the **full** one-body matrix at trace six, not just a constant diagonal in some basis. This is the diagonal exterior-product question in [Q] for $(k,n-k,m-n)=(3,3,m-6)$. In the unrestricted problem the supremum for two six-form inputs can be taken on the diagonal by polarization. Therefore any strict violation of that unrestricted inequality would require a nonuniform diagonal maximizer. We neither assume nor conclude that general maximizers are uniform.

# An identity for arbitrary six-forms of unit norm

Let $\iota_i$ be removal of orbital $i$, adjoint to left multiplication. On operators on exterior powers put $\mathcal C(K)=\sum_i\iota_i K\iota_i^*$, $\mathcal D=\mathcal C^*$ for the Hilbert–Schmidt product. As in [T, Lifting the reductions], decompose
$$
 R_i=\sum_{j=0}^i
 \frac{\binom{6-j}{i-j}}{\binom{N-2j}{i-j}}
 \frac{\mathcal D^{i-j}}{(i-j)!} A_j,\qquad \mathcal C(A_j)=0,
 \qquad 0\le i\le5.
$$
Indeed $\mathcal C R_i=(7-i)R_{i-1}$ by counting, and $\mathcal C\mathcal D-\mathcal D\mathcal C=N-2j$ on degree $j$ by anticommutation. Subtracting the terms of order $j<i$ thus leaves a kernel component: the lowering factor on the divided lift of order $s>0$ is $N-2j-s+1$. Moving lifts across the inner product gives orthogonality and norm factors
$$
 p_i:=\operatorname{Tr}(R_i^2)=
 \sum_{j=0}^i
 \frac{\binom{6-j}{i-j}^{2}}{\binom{N-2j}{i-j}}\theta_j,\qquad
 \theta_j=\|A_j\|_{\rm HS}^2 .
 \tag{2}
$$
Here $\theta_0=1$ and $\theta_1=\|\rho_X-(3/m)I\|_{\rm HS}^2$.

The two complementary splits are signed transposes, so $p_i=p_{6-i}$. The determinant expansion [A, (1)] gives
$\|X^2\|^2=2-2p_1+2p_2-p_3$.
Add the identically zero expression
$$
 \frac{2(m-3)}{m+1}(p_4-p_2)
 -\frac{(m-4)(m-3)}{m+1}(p_5-p_1).
$$
On substituting (2), the coefficients of $\theta_2,\theta_4$ cancel and we obtain
$$
 \begin{aligned}
 \|X^2\|^2=F_0
 &+\frac{(m-5)(m-4)(4m^2-16m-25)}
 {(m+1)(2m-5)(2m-3)}\theta_1\\
 &-\frac{2(m-5)(m-2)}{(m+1)(2m-7)}\theta_3
 -\frac{(m-4)(m-3)}{m+1}\theta_5 .
 \end{aligned}
 \tag{3}
$$

This proves (1) with equality under its hypothesis exactly when $A_3=A_5=0$. The paired trial
$P_3=\omega^3/(3!\sqrt{\binom m3})$ has uniform occupations and
$\|P_3^2\|^2=20^2\binom m6/\binom m3^2=F_0$ by counting.

# From equality to exterior cubes on subspaces

Suppose $X$ is an equality case, so $A_1=A_3=A_5=0$. We first show $A_4\ne0$. In (2) the relations $p_4=p_2,\ p_5=p_1$ determine $\theta_2,\theta_4$ uniquely: eliminating $\theta_4$ with the combination above leaves a coefficient $-(2-16/(N-4))\ne0$ on $\theta_2$, and $p_4$ contains $\theta_4$ with coefficient one. Hence $\theta_4$ agrees with that for $P_3$. For $P_3$, the matrix entry of $R_4$ between two disjoint sets each consisting of two whole pairs is $(m-4)/\binom m3>0$. All positive-order lifts have zero entries between disjoint sets. Thus $A_4\ne0$.

There must be some disjoint four-subsets in some basis with a nonzero $R_4$ entry. To see this, if all such entries vanished then they would vanish for $A_4$ too. Induct on the number of shared indices. Given row and column with one common index $e$ displayed first and three-subsets $I,J$ remaining, take an orbital $f$ unused there. Replace $e$ in the row by $(e+f)/\sqrt2$ and in the column by $(e-f)/\sqrt2$. The new entry and the two cross terms vanish by induction in the rotated and original bases. Thus the entries with $e$ and $f$ in common are equal. Summing over all available common indices gives zero by $\mathcal C A_4=0$. This proves vanishing at the next overlap size, a contradiction.

Since $A_5=0$, write $R_5=\mathcal D B$ for an operator on four-forms. Choose a unit determinant $h$ on a four-plane $H$, put $U=H^\perp$, and denote by $\pi_U$ exterior projection. Define
$$
 g=L_h^*X\in\wedge^2 U,\quad Y=\pi_U X,\quad b=\pi_U(Bh)\in\wedge^4 U ,
$$
where $L$ denotes left multiplication. Then
$$
 b=\frac{2}{N-8}\pi_U(R_4 h),\qquad
 \iota_{\iota_u g}Y=-u b\quad (u\in U).
 \tag{4}
$$
Here $\iota_v=L_v^*$ for an orbital $v$. For the first identity, $\mathcal C R_5=2R_4$, while $\mathcal C\mathcal D B=(N-8)B+\mathcal D\mathcal C B$ and the last term has zero projection between the indicated disjoint supports. For the second, take $u$ a basis orbital in $U$. In $R_5$ the column indexed by $hu$, restricted to rows in $\wedge^5 U$, equals $u b$ by the lift, since only $u$ is common. In $X_5X_5^*$ the same column has entry at a five-subset $I$ in $U$ equal to $\sum_j X_{Ij}\overline{X_{huj}}$, using ordered coefficients. This is the negative of the removal on the left, since moving $j$ past $I$ gives a minus. Both sides are linear in $u$.

For a generic orthonormal frame giving $H$, $b\ne0$ by the disjoint entry just proved. Here and below, a nonvanishing test on frames given by a real analytic function and attained at some frame holds on an open dense set: the unitary group is connected, so vanishing on an open set would give identical vanishing. The tests used here are polynomial in the frame entries and their conjugates.

There is a nonempty open set with $\|Y\|^2>3/m$. Indeed over all coordinate choices of $H$ in any basis the mean is $\binom{N-4}6/\binom N6$. This ratio increases with $m$ by the product formula, and at $m=12$ already exceeds $1/4$.

Take a frame meeting both tests. In paired coordinates [R] on $U$, write $g=\sum r_i e_i f_i$ with $r_i>0$, listing only active pairs and leaving a kernel $K$. For $u\in K$, (4) gives $ub=0$. Hence $b$ contains every kernel orbital, so $\dim K\le4$.
For an active pair,
$$
 r_i\iota_{f_i}Y=-e_i b,\qquad r_i\iota_{e_i}Y=f_i b.
$$
Thus no determinant of $Y$ contains just one orbital of such a pair. Every determinant in its support must meet an active pair since its degree is six. By the same equations it must then contain all kernel orbitals. A nonempty kernel would give $\|Y\|^2=\|\iota_u Y\|^2\le\|\iota_u X\|^2=3/m$ for a kernel basis vector $u$, a contradiction.

This proves that invertibility of $g$ holds at some frame and so generically. For any frame with $g$ invertible and $Y\ne0$, the paired equations show that $Y$ is a sum of whole triples of pairs. For any two-pair subset $S$ and $i\notin S$, the quantity $r_i Y_{S\cup\{i\}}$ equals $b_S$ and is independent of $i$. Therefore $Y_T\prod_{i\in T}r_i$ is constant on triples $T$ by exchanging one index at a time. We have proved
$$
 Y\ \text{is proportional to}\ \left(\sum_i r_i^{-1} e_i f_i\right)^3 .
 \tag{5}
$$

# Compatibility and equality

We record a uniqueness fact for reconstructing two-forms. On an eight-dimensional space a nondegenerate two-form $a$ is determined projectively by $a^3$. Indeed, contraction of a fixed volume covector with $a^3$ gives a covariant alternating matrix proportional to the inverse of the skew coefficient matrix of $a$. In paired coordinates this says that the coefficient on a complementary pair is six times the product of the other three pair coefficients, and a change of basis only changes the volume scale. A two-form of rank less than eight gives a cube supported on at most six dimensions.

On a larger space suppose two two-forms have proportional nonzero cubes and are nondegenerate on projection to a common eight-space $D$. Project onto nearby eight-spaces, where both remain nondegenerate. Their projections are proportional by the preceding fact; the proportionality scalar is locally constant since its cube is fixed (orthogonal exterior projection preserves products). Thus for a fixed scalar their difference projects to zero on a nonempty open set of frames. By real analyticity it does so on every eight-space, proving proportionality on the whole space.

Choose an orthonormal basis with the following finite list of properties:

* Each coordinate subspace $U$ of codimension four satisfies (5) with nonzero cube. This holds generically by invertibility and nonvanishing above.
* The projection of $X$ to the first eight orbitals $D$ has full one-body rank eight there. This too is a generic nonvanishing test: take one $U$ as in (5), then four active pairs inside it. Their projected cube has full one-body rank since all four coefficients are nonzero.

For each such $U$ containing $D$ choose a two-form $a_U$ whose cube is the projection of $X$. Its projection to $D$ must be nondegenerate. By eight-dimensional uniqueness we can choose the cube-root phases so that all these two-forms agree on projection to $D$. On each intersection of two such subspaces the cubes agree by projection; uniqueness on the intersection and agreement on $D$ give identical projected two-forms there. Define $a$ by taking each two-index coefficient from any one of these subspaces containing those indices. This is well-defined, and $a^3=X$, since $D$ together with any six coordinate indices fits inside such a subspace ($N-4\ge20$).

Finally $a$ must be nondegenerate by the one-body rank of $X$. In paired coordinates every triple has squared weight proportional to the product of its three squared pair coefficients. The difference of occupations of two pairs is therefore proportional to the difference of their squared coefficients times the strictly positive second elementary symmetric sum on the remaining pairs. Uniform occupations force all pair coefficients to have equal modulus. This proves the equality statement.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp 22-orbital results](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/sharp22.pdf); [T] [Two ten-forms](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/ten24.pdf).

The calculation is analytic; uniform6.py checks the identity on independent exact examples, including the paired case, a uniform sum of disjoint determinants, and the sign in (4).
