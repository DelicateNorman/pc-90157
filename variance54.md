---
title: "A variance bound and sharp Yang pairing at (5,11,11)"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result and comparison

On $\mathbb C^{54}$ use unit complex exterior forms, ordinary exterior multiplication, orthonormal increasing determinants and inner products linear in the second argument. Write brackets for the coefficient of unit volume. For a triple $s=(i,j,k)$ of nonnegative integers summing to 27, let $F_s$ be the maximum squared absolute volume of a product of three such forms of degrees $2i,2j,2k$. Put
$$
 f_s=\binom{i+j}i\binom{i+k}i\bigg/\binom{27}i,\qquad
 P_j=\omega^j\bigg/\left(j!\sqrt{\binom{27}j}\right),
 \qquad \omega=\sum_{a=1}^{27}e_{2a-1}e_{2a}
$$
in an orthonormal basis. The $P_i,P_j,P_k$ attain $f_s$ by counting.

**Theorem.** At $s=(5,11,11)$,
$$
 F_s=f_s=81536/345,
$$
and the maximizing inputs are exactly the paired powers in a common basis, up to separate phases. This improves the strict ratio bound in [W]. Thus 60 of the 61 sorted positive triples in 54 orbitals are sharp. The remaining case $(8,9,10)$ has $F_s/f_s<101/100$ by [W]; we do not settle it here.

Maximizing over the last input gives the squared wedge norm of the other two; maximizing that norm is equivalent by duality to maximizing the largest eigenvalue in [Q]. For our triple the possible traces over permutations are $\binom{32}{10}=64512240$ and $\binom{44}{22}=2104098963720$. Signed conjugate complementation gives exactly the paired states of the respective total degrees.

Suppose a nonpaired maximum occurs at $(5,11,11)$. Write $F=F_s$, $R=F/f_s\ge1$ and $\lambda=\sqrt R$. We use [A,S,W] and the integer list **variance54.json** as parts of the proof. Only comparisons
$$
 F_t\le R f_t
$$
are needed for transfers $t$ retaining one position of $s$. Indeed [W] gives $F_t=f_t$ unless $t$ permutes $s$, in which case the comparison is an identity: the other exception shares no position. A zero position gives ratio one by duality. This allows **unit** weights throughout this new list without assuming a result at $(8,9,10)$.

Fix the degree-ten input $Y$. Polarization in the two degree-22 inputs via $4AB=(A+B)^2-(A-B)^2$ and the parallelogram identity give a diagonal maximum $X,X,Y$. If this were paired, fixing the paired $Y$ would already force the original maximum paired by simplicity in [A, Paired overlap]. Take positive volume. Each slot functional is $\sqrt F$ times inner product against the input by norming. Consequently $2\rho_X+\rho_Y=I$ by counting each orbital [A]. Here $R_j(V)$ is the row Gram of the increasing split with $j$ indices on the left, $\rho_V=R_1(V)$.

# Exclusion at the repeated position

Let $p$ be the greatest squared overlap of $X$ with $P_{11}$ over orthonormal bases. Suppose $p\ge1/12$; simplicity excludes $p=1$. Choose a nearest basis with fixed volume and phases giving $\langle P_{11},X\rangle=\sqrt p$ while preserving the positive triple volume. A common phase change of the basis can fix its volume without changing absolute overlaps.

Let $w$ be the fraction of $1-p$ at the first nonconstant level in [A]. Stationarity at this one input puts that component in the negative real eigenspace of the primitive bracket: the positive eigenspace is filled by the tangent to the special unitary orbit, and the real part of the inner product with each such tangent vanishes. This is the one-input argument of [S, The repeated 14-form]. In the volume pairing divided by $\sqrt{f_s}$ with one paired input fixed, the other two slots of half-degrees $i,j$ pair only at equal levels, with squared factors
$$
 \binom i l\binom j l\bigg/\left(\binom{27-i}l\binom{27-j}l\right)
$$
decreasing on common levels. The first two positive-level factors at $(11,11)$ are $11/16,11/24$; the first two **squared** factors at $(11,5)$ are $5/32,5/252$.

Put $q=\langle P_5,Y\rangle$, $x=\lambda\operatorname{Re}q$ and
$$
 b=(1-w)11/24-w\,11/16,\qquad
 c=(5/32)(w+(1-w)8/63).
$$
Test the $Y$ slot with $P_5$, taking real parts with the negative sign at level one. Then test an $X$ slot with $P_{11}$, applying Cauchy–Schwarz to the nonconstant levels with the factors on $X$. This gives
$$
 x\le B=p+(1-p)b<1,\qquad p|\lambda-q|^2\le c(1-p)(1-|q|^2).
$$
In particular $|q|<1$ (otherwise $q=\lambda$), so $x^2<R$ and
$$
 c(1-p)\ge p\,\frac{(R-x)^2}{R-x^2}.
$$
The fraction decreases in $x<1$ on this domain. If $x\le-1/2$, its value is at least $3+(R-1)^2/(R-1/4)$, contradicting $3p>(1-p)5/32$. Otherwise $-1/2<B<1$. Evaluate at $B$, then decrease $R$ to one: the derivative in $R$ has sign $R+B-2B^2>0$. Thus $c(1-p)\ge p(1-B)/(1+B)$, or
$$
 p(1-b)(1-c)\le c(1+b).
$$
But at $p=1/12$ the left side minus the right is
$$
 11(15125w^2-9370w+1616)/1161216>0
$$
by negative discriminant, and it increases with $p$. This proves $p<1/12$.

In any basis, testing the $Y$ slot again in absolute value bounds its paired overlap by $p+(1-p)11/16$ since $\lambda\ge1$. Hence in every common basis
$$
 2|\langle P_{11},X\rangle|^2+|\langle P_5,Y\rangle|^2
 \le 24913/36864 < P=17/25 .
$$

# Keeping the variance in the mean estimate

Write $X_l$ for the inputs by position and $k_l$ for their half-degrees, counting both copies of $X$. Use the operators
$$
 U=\tfrac13\sum_l R_2(X_l),\qquad
 D=\tfrac13\sum_l R_2(*X_l)=U+I/3
$$
of [W], with $*$ signed conjugate complementation. Write $d_1\ge d_2\ge\cdots$ for the eigenvalues of $D$. We will use
$$
 H=241/40,\qquad \xi=53/20,\qquad h=87/200 .
$$

Use the direction estimate of [S] at any eigenvalue $d\ge\xi$ with a changed count. In the proof there, after two pair removals with the chosen coordinate pair excluded, component $l$ has degree $2k_l-4$ on 26 pairs. At most $26-(k_l-2)\le23$ pairs are eligible. Thus take $\tau=1-2/23=21/23$ in that proof; for any unit eigenvector $g$,
$$
 \rho_g\preceq G(d)I,\qquad
 G(d)=\frac{1/3+\tau u}{1/3+(3/2)(u-1/3)^2+3\tau u^2},\qquad u=d-1/3 .
$$
The function is decreasing and convex on this interval by [S] or by expanding the numerators of $-G',G''$ in $d-\xi$.

Suppose $d_1\ge H$. Put a top unit direction into paired coordinates with nonnegative coefficients $r_i$ [R, Lemma 5.7], $\sum_i r_i^2=1$, $S=\sum_i r_i$. Since $G(H)<(41/200)^2$, all $r_i<41/200$. Retaining this direction at the equal two-form, the first lowering gap of 27 in [S] gives
$$
 3(d_1-1/3)S^2
 \le 3\langle\omega,U\omega\rangle
 \le \sum_l k_l(28-k_l)-27(3-P)
 =10659/25 < 75(H-1/3).
$$
Consequently $S<5$.

Choose a position uniformly and sample a determinant according to its squared input coefficients. Let $J,Q$ be the sums of $r_i,r_i^2$ on occupied pairs with half weight on singletons. Their means are $S/3,1/3$ by the one-body identity. The creation estimate in the proof of [A, (7)] **before** Jensen gives
$$
 d_1\le \mathbb E(1+SJ-J^2-Q)=2/3+2S^2/9-\operatorname{Var}(J).
$$
Indeed at an output use Cauchy–Schwarz weighted by the possible added pairs. Each input has cost at most the product of its whole and empty weight sums plus the sum of empty squared weights. The product is at most $J(S-J)$ and the latter sum at most $1-Q$.

Let $t$ be the conditional mean of $J$ at $Y$. Only ten orbitals are occupied, so $t\le5(41/200)=41/40$. The other two means both equal $(S-t)/2$. The variance of these three means gives
$$
 \operatorname{Var}(J)\ge (S/3-t)^2/2
 \ge (S/3-41/40)_+^2/2 .
$$
The resulting upper bound on $d_1$ increases with $S\ge0$ on both pieces. Thus
$$
 d_1\le 2/3+50/9-(5/3-41/40)^2/2=57757/9600=H-83/9600,
$$
a contradiction. This proves $d_1<H$.

# Excess and exact sign test

For the excess bound use [S, The linear tests] with the above $G,H,\xi$, $s_*=20$. The assumption of half-degrees at least six in [S] was used for the direction count, replaced above. In the linear tests the count for $p'=2k,2k-1$ is $28-k+r$ for $r$ prior removals, since $\lceil p'/2\rceil=k$. Both $k=5,11$ admit $B_{2k,4}$ and the first three steps, and $27-k\ge16$. Thus the same recursions and completing the square in [S, (3)–(4)] apply. For each $s=2,\ldots,20$ use $y_r=((20-s)a_r+(s-2)z_r)/180$, with rows
$$
\begin{array}{c|rrr|rrr}
 k&a_1&a_2&a_3&z_1&z_2&z_3\\\hline
 5&49&39&29&201&113&62\\
 11&94&84&76&573&420&324
\end{array}
$$
All pivots are positive. The floor of 1000 times the minimum gap in [S, (4)] is 85; at $s=20$ it is 838. Hence $\sum_j(d_j-\xi)_+\le H-\xi$. We have both spectral hypotheses of [W, (3)].

Apply [W, Certificate instructions] with all weights one, $F_*=f_s$, and the above $H,\xi,h$. The parameters in thousandths, in order of half-degrees $(5,11,11)$, are
$$
 (\sigma;\eta;D';U'):\qquad 688;\quad742,553,553;\quad
 4799,6811,6811;\quad4260,6812,6812 .
$$
Use the individual cap and overlap tests of [A], including complementation. The **tr** and **move** rows keep the third position, and **P** keeps the named position, so the comparison at the start suffices. Use **mean**, **tail** $435$ and **res** $435$ with both repeated positions counted. This distinguishes the new list from the earlier weighted list for this triple, which used none of the three rows.

Check the scalar signs, positive matrix pivots and cancellation of every symmetric cubic. Add the largest coefficient in each normalized weight block to the constant to upper bound the nonnegative sum by $B_{\rm cert}$. For the unscaled integer list we obtain
$$
\begin{array}{r|r|r|r}
 \text{terms}&\text{cubics}&\text{weights}&\lfloor -B_{\rm cert}/10^{36}\rfloor\\\hline
 86&10&29&1037
\end{array}
$$
This contradiction excludes a nonpaired maximizer. Since the paired value is attained, the theorem follows.

Run **variance54.py** with assertions enabled for the rational proof. **checkvariance54.py** additionally checks the level factors, polynomial signs, conditional variance, direct inversion of all 38 linear systems, reciprocal estimate, paired controls, transfer destinations, reconstruction of both lists by polynomial division and complementary projections, and damaged inputs. Only the second program needs SymPy.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/51631923e3746b7b159bc3f3848fdb838d2b39b7): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/51631923e3746b7b159bc3f3848fdb838d2b39b7/cross42.pdf); [B] [Vanishing projection in 44 and 46 orbitals](https://github.com/DelicateNorman/pc-90157/blob/51631923e3746b7b159bc3f3848fdb838d2b39b7/cross46.pdf); [S] [A mean spectrum criterion in 50 and 52 orbitals](https://github.com/DelicateNorman/pc-90157/blob/51631923e3746b7b159bc3f3848fdb838d2b39b7/cross52.pdf); [W] [Weighted comparison in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/51631923e3746b7b159bc3f3848fdb838d2b39b7/cross54.pdf).
