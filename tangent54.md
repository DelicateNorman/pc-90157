---
title: "A simultaneous tangent bound and all even cuts in 54 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The result

Give the exterior powers of $\mathbb C^{54}$ their orthonormal increasing determinant bases. Use ordinary exterior multiplication, inner products linear in the second argument and brackets for the coefficient of a unit volume element. For a triple $s=(a,b,c)$ of nonnegative integers of sum 27 write
$$
 F_s=\max|[XYZ]|^2,\qquad
 f_s=\binom{a+b}a\binom{a+c}a\bigg/\binom{27}a
$$
where $X,Y,Z$ are arbitrary complex unit forms of degrees $2a,2b,2c$. In an orthonormal basis set
$$
 \omega=\sum_{j=1}^{27}e_{2j-1}e_{2j},\qquad
 P_k=\omega^k\bigg/\left(k!\sqrt{\binom{27}k}\right).
$$
The triple $P_a,P_b,P_c$ attains $f_s$ by counting.

**Theorem.** $F_{(8,9,10)}=165308/345=f_{(8,9,10)}$, with maximizers exactly the paired powers in a common basis up to separate phases. Together with [W,V] this gives $F_s=f_s$ and the same equality characterization for **every positive triple of sum 27**. The two lists of integers **tangent54.json** and **last54.json** are parts of this proof.

For the new case the traces over permutations are
$$
 \binom{34}{16}=2203961430,\qquad
 \binom{36}{16}=7307872110,\qquad
 \binom{38}{18}=33578000610.
$$
Indeed maximizing first over the third form gives the squared wedge norm in the first two. By duality its maximum equals the maximum largest eigenvalue in [Q], at trace $\binom{2(a+b)}{2a}$. Signed conjugate complementation in the third position gives precisely the paired maximizing states of degree $2(a+b)$. Combined with [S] this proves the proposed bound and equality classification through 54 orbitals; the unrestricted dimension conjecture remains open here.

# Reduction and paired levels

Use [A,S,W,V] for the earlier results and row definitions. Set $s=(8,9,10)$, $F=F_s$, $R=F/f_s\ge1$, $\lambda=\sqrt R$. Every triple $t$ of sum 27 satisfies
$$
 F_t\le R f_t .
$$
This follows from [W,V] if $t$ is positive and not a permutation of $s$, is an identity for permutations of $s$, and follows by duality otherwise. Thus the comparison in [W] holds here with all weights one, independently of the conjecture in higher dimension.

Suppose there is a nonpaired maximizing triple. Use $i=1,2,3$ for positions, $k=(8,9,10)$ for half-degrees, $d_i=27-k_i$, and $X_i$ for the unit inputs. For $R_j(X)$ use the row Gram of the increasing split with $j$ indices on the left, and $\rho_X=R_1(X)$. Norming each slot gives
$$
 [X_1\cdots X_{i-1} Z X_{i+1}\cdots X_3]
 =[X_1X_2X_3]\langle X_i,Z\rangle,\qquad
 \sum_i\rho_{X_i}=I.
$$
For the second identity count the occurrences of a fixed orbital in the volume and vary the orbital. Set $x_i=|\langle P_{k_i},X_i\rangle|$. By [A, Paired overlap] with $\sigma=549/1000$ as in [W], in every common basis
$$
 x_i\le\eta_i,\qquad \eta=(578,542,512)/1000.
$$

We prove the stronger joint estimate
$$
 \sum_i x_i^2< P,\qquad P=2/5 . \tag{1}
$$
Here we maximize the sum of **squares** over bases, retaining the complex phase in all three norming equations. The resulting tangent condition is different from that used for the individual caps in [A].

Choose a maximizing basis, possible by compactness. Its volume may be fixed by a common phase, preserving absolute overlaps. Rephase the three inputs independently so their paired coefficients are the nonnegative $x_i$. Write $[X_1X_2X_3]/\sqrt{f_s}=\lambda(u+iv)$ with $u^2+v^2=1$, taking $v\ge0$ by conjugating all coefficients in this basis if necessary. This preserves the problem and the choice of maximizing basis.

At level $r$ write the orthogonal component of $X_i$ as the isometric lift
$$
 \omega^{k_i-r}Z_{ir}\bigg/\left((k_i-r)!\sqrt{\binom{27-2r}{k_i-r}}\right),
 \quad \deg Z_{ir}=2r,\qquad \iota_\omega Z_{ir}=0 ,
$$
where $\iota_\omega$ is the adjoint of multiplication. Take zero at missing levels. For $r>0$ write
$$
 p_{ir}=\binom{k_i}r\bigg/\binom{d_i}r,\qquad Y_{ir}=\sqrt{p_{ir}}\,Z_{ir}
$$
at present levels, and use $Y_{ir}=0$ otherwise. In the common primitive space at each level choose orthonormal coordinates making the unitary symmetric bracket $[ZW\omega^{27-2r}/(27-2r)!]$ the bilinear dot product. Such coordinates exist by taking a real orthonormal basis fixed by the associated conjugation. By the level factors in [A] and the slot tests, for $\{i,j,l\}=\{1,2,3\}$,
$$
 \sum_{r>0}\|Z_{ir}\|^2=1-x_i^2,\qquad
 \sum_{r>0}Y_{jr}\cdot Y_{lr}=\lambda(u+iv)x_i-x_j x_l . \tag{2}
$$
Only common levels contribute to the second sum.

At the maximum of the sum of squares,
$$
 \sum_i d_i x_i\operatorname{Re}Y_{i1}=0 . \tag{3}
$$
To see this, the tangent vectors $z$ to the special unitary orbit of $\omega$ fill the real coordinate space of the first primitive bracket [A]. Differentiating the fixed volume shows primitivity; differentiating the norm and volume twice gives $\operatorname{Re}[z^2\omega^{25}/25!]=\|z\|^2$. The orbit dimension is $54^2-1-27\cdot55=\binom{54}2-1$, as required. Differentiating $P_{k_i}$ gives the level-one lift of $z$ times
$$
 \sqrt{\binom{25}{k_i-1}/\binom{27}{k_i}}=\sqrt{k_i d_i/(27\cdot26)} .
$$
Testing the derivative of the objective against all $z$ therefore gives (3) after rescaling. This calculation does not divide by an overlap, including at $x_i=0$.

# Rational tests for the joint estimate

Suppose $\sum x_i^2\ge P$ at this maximum. Parametrize the upper semicircle by
$$
 u=2t/(1+t^2),\qquad v=(1-t^2)/(1+t^2),\qquad -1\le t\le1.
$$
The file **tangent54.json** is a tree in preorder on $[0,\eta_1]\times[0,\eta_2]\times[0,\eta_3]\times[-1,1]$. An integer $0,1,2,3$ means bisect the corresponding coordinate in this order, using both closed halves, lower first. A null leaf requires the sum of squared upper bounds on the first three coordinates to be strictly less than $P$. Each other leaf is a list of 16 integers
$$
 (a_1,a_2,a_3,b_1,b_2,b_3,c_1,c_2,c_3,q_1,\ldots,q_6,\beta)
$$
with $a_i>0$ and $\beta\ge0$. Here and below sums indexed by $i$ use $j,l$ for the other two indices.

For three complex scalars $z_i$ put $y=(\operatorname{Re}z,\operatorname{Im}z)\in\mathbb R^6$. Test positivity of the two real quadratic forms
$$
 Q_r(y)=\sum_i\left(\frac{a_i}{p_{ir}}|z_i|^2
 + b_i\operatorname{Re}(z_j z_l)+ c_i\operatorname{Im}(z_j z_l)\right)
 +{\bf1}_{r=1}(q\cdot y)\sum_i \frac{d_i x_i}{18}\operatorname{Re}z_i ,
 \qquad r=1,2 . \tag{4}
$$
For $r=1$ test the eight corners in the $x$ coordinates, sufficient by affinity. For $r=2$ test just once. Use $Q_2$ also at every higher level with $z_i$ taken from the corresponding coordinate of $Y_{ir}$; $p_{ir}\le p_{i2}$ since $k_i<d_i$. We may increase the diagonal charges to $a_i$ times squared coordinates of $Z_{ir}$, including zero at missing levels. Sum over coordinates and positive levels. The term with $q$ vanishes by (3). Substituting (2) and adding the nonnegative term with $\beta$ yields
$$
 0\le C(x)+\lambda L(x,t),\qquad
 \begin{aligned}
 C(x)&=\sum_i(a_i(1-x_i^2)-b_i x_j x_l)+\beta(\textstyle\sum_i x_i^2-P),\\
 L(x,t)&=\sum_i (b_i u+c_i v)x_i .
 \end{aligned} \tag{5}
$$

At each endpoint in $t$ check $L<0$ by maximizing the linear function on the $x$ box. Also check $C+L<0$ by testing 27 coefficients: for each coordinate interval $[A,B]$, independently substitute for $(x_i,x_i^2)$ each of
$$
 (A,A^2),\qquad ((A+B)/2,AB),\qquad (B,B^2).
$$
Indeed the pair at $x_i=A+s(B-A)$ is their convex combination with weights $(1-s)^2,2s(1-s),s^2$. There is no product between $x_i$ and $x_i^2$ in this test. Thus the inequalities hold throughout the box at the two phases.

Every tested phase interval has length at most one in $t$, so its arc is strictly shorter than a semicircle. For instance the angular speed $2/(1+t^2)$ is at most two. Each point on the arc is a nonnegative combination of its two endpoints with coefficients summing to at least one, by the triangle inequality. Hence $L$ is at most the larger of its two negative endpoint values. This contradicts (5) since $\lambda\ge1$. These tests give 36 null leaves and 206 other leaves, with $206\cdot9=1854$ positive definite forms. This proves (1) at the maximum, hence in every basis.

# Mean spectrum on active pairs

Use the operators of [S,W]
$$
 U=\tfrac13\sum_i R_2(X_i),\qquad
 D=\tfrac13\sum_i R_2(*X_i)=U+I/3,
$$
where $*$ denotes signed conjugate complementation. Write $\delta_1\ge\delta_2\ge\cdots$ for the eigenvalues of $D$ and put
$$
 H=6115/1000,\quad \xi=27/10,\quad h=87/200.
$$
In the direction estimate of [S] the number of eligible pairs is at most $28-k_i\le20$, so $\tau=9/10$ works. For a unit eigenvector $g$ at $\delta\ge\xi$,
$$
 \rho_g\preceq G(\delta) I,\qquad
 G(\delta)=\frac{1/3+\tau x}{1/3+(3/2)(x-1/3)^2+3\tau x^2},
 \qquad x=\delta-1/3.
$$
Suppose $\delta_1\ge H$ and take a top unit eigenvector in paired coordinates [R, Lemma 5.7]. Write $w_i$ for its coefficients multiplied by $\sqrt{\delta_1-1/3}$, now indexed by pairs in decreasing order, nonnegative. Then
$$
 w_i^2\le (\delta_1-1/3)G(\delta_1)\le(H-1/3)G(H)<(4868/10000)^2
$$
by differentiation. We bound the largest partial sums using a variation of [B, Flat tests on fewer pairs], allowing three different degrees.

Keep the first $n=27-d$ pairs, $0\le d\le4$. Write $\omega_n$ for their sum. Retaining the top spectral direction gives
$$
 \left(\sum_{j\le n} w_j\right)^2\le\langle\omega_n,U\omega_n\rangle
 =\frac n3\sum_{i=1}^3\|\iota_{\omega_n/\sqrt n} X_i\|^2. \tag{6}
$$
For input $i$ let $p_{iw}'$ be its squared mass with $w$ outside particles, $0\le w\le2d$. Then $\sum_w p_{iw}'=1$ and $\sum_{i,w} w p_{iw}'=2d$ by the one-body identity. For even $w$ let $y_{iw}$ be the squared mass there with active component on the paired line of half-degree $k_i-w/2$, counting all outside determinants. Write
$$
 B_{iw}=\binom n{k_i-w/2}\bigg/\binom{27}{k_i}.
$$
For each $s=1,2,3$ the following inequalities hold, counting every index only once:
$$
 J_s=\sum_i\sum_{w\in\{0,2d\}} B_{iw}y_{iw}
 +{\bf1}_{d>1}B_{s2}y_{s2}\le P,
 \qquad J_*=\sum_{w\in\{0,2,2d\},\,w\le2d} B_{3w}y_{3w}\le (512/1000)^2 . \tag{7}
$$
In $J_s$ omit the last term when $d\le1$. For a fixed $s$ and $d>1$, choose an orthonormal basis of the outside orbitals putting the outside two-form multiplying that active paired line of input $s$ in paired coordinates. Give each outside pair an independent uniform phase. In each full paired power the term at a given subset of outside pairs has active factor the unit paired power times $\sqrt{B_{iw}}$. On averaging the absolute square of the overlap, distinct subsets do not interfere. The vacuum and top sectors contribute in full for all inputs, and the two-particle sector contributes in full for $s$. Drop other nonnegative terms and apply (1). Use the individual estimate for input three similarly. Different $J_s$ may use different outside bases, because the masses on their left are basis independent.

The active squared lowering factor at primitive degree $b$ and lift order $j$, $b+2j=2k_i-w$, is $j(n-b-j+1)/n$ by the pairing commutator. Put
$$
 t=k_i-w/2,\qquad M_{iw}=t(n+1-t)/n.
$$
For even $w$ the paired line has value $M_{iw}$ and other levels have value at most $M_{iw}-1$. For odd $w$ the largest value is $M_{iw}-1/2-1/(4n)$.

The table gives $A_1,A_2,A_3,C,Z_1,Z_2,Z_3,Z_*$ as numerators over $D_0$. The last column is $1000 S_n$ and is **not** divided by $D_0$.
$$
\begin{array}{r|r|rrr|r|rrrr|r}
 d&D_0&A_1&A_2&A_3&C&Z_1&Z_2&Z_3&Z_*&1000 S_n\\\hline
 0&27&133&144&153&0&27&0&0&0&12122\\
 1&884&4284&4658&4964&238&1275&0&0&21&12086\\
 2&100000&487945&527945&559945&16056&55164&69093&68578&13781&11976\\
 3&3876&21641&23103&24548&-646&0&975&0&0&11655\\
 4&46&256&274&292&-9&0&0&0&0&11183
\end{array}
$$
Check each factor against $A_i+Cw$, adding on a paired line the coefficient of $y_{iw}$ in $\sum_s Z_s J_s+Z_*J_*$. For instance, at $d=2,w=2$ the extra coefficient is $B_{i2}(Z_i+{\bf1}_{i=3}Z_*)$. All inequalities hold, and the $Z$ are nonnegative. Multiplication by the masses and use of (6)–(7) give
$$
 \left(\sum_{j\le n}w_j\right)^2
 \le \frac n3\left(\sum_i A_i+2d C+P\sum_s Z_s+(512/1000)^2 Z_*\right)< S_n^2.
$$

Set $S_j=4868j/10000$ for $0\le j\le22$. The increments $v_j=S_j-S_{j-1}$ are nonnegative and weakly decreasing: the last five, in units of $1/10000$, are
$$
 4734,\quad4720,\quad3210,\quad1100,\quad360.
$$
By summation by parts against $w_j+v_j$, the partial sum bounds for $w-v$ give $\sum w_j^2\le\sum v_j^2$. Thus
$$
 \delta_1=1/3+\sum w_j^2\le 1/3+\sum v_j^2=229128569/37500000<H,
$$
a contradiction. We have proved $\delta_1<H$; the smaller bound on the preceding line was derived under the contrary hypothesis.

# Tail, reciprocal and final sign

Apply [S, The linear tests] at the above $H,\xi,G$, with $s_*=20$. Use
$y_r=((20-s)a_r+(s-2)z_r)/180$ for $r=1,2,3$ with
$$
\begin{array}{c|rrr|rrr}
 k&a_1&a_2&a_3&z_1&z_2&z_3\\\hline
 8&75&64&55&389&262&184\\
 9&82&71&63&452&315&230\\
 10&88&78&70&513&367&277
\end{array}
$$
The direction function decreases and is convex on $[\xi,\infty)$ as in [S]. The linear tests need only this direction bound and the top bound already proved, not the sufficient leading-eigenvalue test [S, (1)]. With $c_r=1-2(r+1)/(r(28-k+r))$ in those recursions, all pivots are positive and the floors of 1000 times the minimum gap in [S, (4)] and the gap at 20 are 20 and 2531. Thus $\sum_j(\delta_j-\xi)_+\le H-\xi$.

Use the row definitions in [A] and [W, Certificate instructions] with all weights one and $F_*=f_s$. The two spectral hypotheses of [W, (3)] now hold. Use **mean**, **tail** $435$ and **res** $435$ at the new $H=6115/1000,\xi=27/10,h=435/1000$. The ten individual parameters of **last54.json** in thousandths are
$$
 (\sigma;\eta;D';U'):\qquad 549;\quad578,542,512;\quad
 6121,6414,6633;\quad5926,6334,6667.
$$
The tests on paired overlaps and individual caps are unchanged. Check scalar signs and positive pivots on every matrix multiplier. Sum the scalar products and matrix trace pairings; all symmetric cubic coefficients cancel. The constant plus the largest coefficient from each normalized weight block gives an upper bound $B$ on this nonnegative sum. With the unscaled integers the counts and sign are
$$
\begin{array}{r|r|r|r}
 \text{terms}&\text{cubics}&\text{weights}&\lfloor -B/10^{39}\rfloor\\\hline
 203&35&83&646
\end{array}
$$
The strict contradiction excludes every nonpaired maximum, proving the theorem.

# Verification

Run **tangent54.py** with assertions enabled. It checks the tree, all spectral comparisons and the integer certificate with standard-library rational arithmetic. The new proof uses the explicit tangent option; the earlier weighted list for the same triple uses its original parameters.

**checktangent54.py** uses SymPy as well. It checks the tangent signs on two pairs, recomputes level factors by counting, reconstructs the dyadic boxes, tests (4) by positive coefficients of the determinant polynomial, and interpolates the three coordinate polynomials. It checks each phase quadratic directly on its full interval after clearing $1+t^2$. It checks all 630 active strings, the spectral functions, 57 linear systems by inversion, the reciprocal bound, paired controls and the new and old sign lists by the complementary reconstruction of [W]. Damaged inputs include missing branches, sign and pivot changes, cubic perturbations and a false final bound.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/b7262d1baca6ae3f5b9ee5d38344fe4c39080d54): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/b7262d1baca6ae3f5b9ee5d38344fe4c39080d54/cross42.pdf); [B] [Balanced cuts in 72 orbitals](https://github.com/DelicateNorman/pc-90157/blob/b7262d1baca6ae3f5b9ee5d38344fe4c39080d54/balanced72.pdf); [S] [A mean spectrum criterion in 50 and 52 orbitals](https://github.com/DelicateNorman/pc-90157/blob/b7262d1baca6ae3f5b9ee5d38344fe4c39080d54/cross52.pdf); [W] [Weighted comparison in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/b7262d1baca6ae3f5b9ee5d38344fe4c39080d54/cross54.pdf); [V] [Variance at (5,11,11)](https://github.com/DelicateNorman/pc-90157/blob/b7262d1baca6ae3f5b9ee5d38344fe4c39080d54/variance54.pdf).
