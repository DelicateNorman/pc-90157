---
title: "Stability of the balanced Yang cubic and three bounds in 24 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · finite-dimensional partial result"
---

# Statements

Take complex exterior powers, increasing determinants orthonormal, inner product linear in the second entry. Use ordinary exterior multiplication and brackets for the coefficient of unit volume. In $2m$ orbitals, write
$$
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},\qquad
 P_j=\omega^j/\left(j!\sqrt{\binom mj}\right)
$$
in any orthonormal basis. Use $F_{abc}$ for the maximum of $|[XYZ]|^2$ over unit forms of degrees $2a,2b,2c$ with $a+b+c=m$. No pairing assumption is made.

**Stability.** For any unit eight-form $W$ in 24 orbitals set
$$
 H=980/99,\qquad c=\frac{|[W^3]|}{\sqrt H},\qquad
 P=\max_{\rm bases}|\langle P_4,W\rangle|^2 .
$$
We have $c\le1$ by the balanced result [B]. We prove
$$
 c\ge39/40 \quad\Longrightarrow\quad P>24/25,\qquad 1-P\le\frac{20}{13}(1-c).
 \tag{1}
$$

**Upper bounds.** With twelve pairs,
$$
 F_{345}\le\frac{980441}{93150},\qquad
 F_{255}<\frac{37}{5},\qquad
 F_{336}<\frac{169}{20}.
 \tag{2}
$$
By signed conjugate complementation these apply to the sharp largest eigenvalues in [Q] for the indicated half-degrees $(k,n-k,m-n)$ in any order, with binomial trace. Earlier bounds were $8330/759$, $7.5931$ and $103/12$, respectively [U, T]. The paired trials $98/11,147/22,84/11$ are **not** proved optimal here.

We obtain the first bound in (2) by transporting (1) to a bound on a bilinear form in 22 orbitals and averaging in 23 orbitals. The other two bounds follow from that first improvement and the previous comparison methods.

# Stability by a constrained maximum

We use the paired levels and the moment calculation proved in [B]. We give the needed details, in particular why the latter calculation still works for a constrained maximum. In a nearest basis rephase $W$ and write
$$
 W=\sqrt P\,P_4+V,\qquad V\perp P_4 .
$$
For $0<P<1$ let $w$ be the fraction of $\|V\|^2$ in level one. Orient volume to this basis. Then
$$
 [P_4 V^2]/\sqrt H=(1-P)(-w/2+\epsilon),\qquad
 |\epsilon|\le3(1-w)/14 .
 \tag{3}
$$
Indeed the paired levels are the strings of multiplication by $\omega$ from primitive degree $2l$, i.e. the kernel of removal of $\omega$ at that degree. With $P_4$ fixed, the first two positive-level relative factors are $1/2,3/14$ and subsequent ones are smaller. Distinct levels are orthogonal for this bilinear pairing. The negative sign is the nearest-orbit sign in [B, An upper bound on removal]: the positive real eigenspace of the primitive level-one pairing is tangent to the special unitary orbit, and real orthogonality forces the negative space. The argument works for every $P>0$; it uses no extremality of $W$ beyond the choice of nearest basis.

For $P\ge1/2$, expand $[W^3]$. The term linear in $V$ vanishes and $|P-3w(1-P)/2|\le P$. Since $|[V^3]|\le\sqrt H\|V\|^3$, we have
$$
 c\le g(P)=\sqrt P(9/14+5P/14)+(1-P)^{3/2}.
$$
On $[1/2,24/25]$ this is convex: $g''(P)=(15P-9)/(56P^{3/2})+3/(4\sqrt{1-P})>0$. Both endpoint values are below $39/40$. For $P>24/25$, put $q=1-P$. Then
$$
 c\le(1-q/2)(1-5q/14)+q/5\le1-13q/20,
$$
as needed.

Suppose some $W$ has $P\le24/25$ and $c\ge39/40$. Maximize $c$ on this closed part of the unit sphere; $P$ is continuous by compactness of the basis space. The boundary $P=24/25$ is excluded by the preceding estimate, so this is a local maximum on the whole unit sphere. Taking the derivative in arbitrary complex orthogonal directions and rephasing the maximum gives
$$
 [W^2 A]=\lambda\langle W,A\rangle,\quad
 F=\|W^2\|^2=\lambda^2\ge F_*=(39/40)^2H=8281/880,\quad
 \rho_W=I/3 .
 \tag{4}
$$
Here $\lambda=[W^3]>0$, and $\rho_W$ is the one-body reduction. The middle identity follows by taking the functional norm. For the last, testing on projection onto occupation of an orbital counts that orbital in one of three equal positions.

We must have $P<1/8$. Indeed $P\ge1/2$ has been excluded at this maximum. If $1/8\le P\le1/2$, (4) tested on the nearest $P_4$, taking moduli and using (3), gives
$$
 c\sqrt P\le \max\{P+3(1-P)/14,\ (1-3P)/2\}.
$$
Divided by $\sqrt P$, both terms are less than $39/40$: the first is convex in $\sqrt P$ so test its endpoints, and the second is decreasing.

## Moment contradiction

Write $R_j=W_jW_j^*$ for the split $(W_j)_{I,J}=\langle e_I e_J,W\rangle$ on increasing subsets of sizes $j,8-j$, and $L_A$ for exterior multiplication. In an orthonormal eigenbasis $g$ of $R_2$, denote the eigenvalues by $u=\|L_g^*W\|^2$. In paired coordinates for $g$ with nonnegative weights summing to $S$, the estimates of [B] give
$$
 u S^2\le24+12P,\qquad u\le2S^2/9+1/3 .
$$
For the first, retain the eigenvector $g$ in the removal norm squared for $\omega/\sqrt{12}$ in these coordinates. The top squared lowering factor is $3$ with weight at most $P$, and the remaining factors are at most $2$. For the second, let $J,K$ sum the weights and squared weights over whole pairs in a determinant drawn with probabilities given by $W$. Weighted Cauchy–Schwarz in the removal, as in [B], gives $u\le\mathbb E[(S-J)J+K]$. Each joint occupation is at most $1/3$ by (4), so $\mathbb E J\le S/3,\mathbb E K\le1/3$ and the bound follows by concavity. Therefore
$$
 u(u-1/3)\le17/3,\qquad 0\le u<64/25.
$$

With $p_j=\operatorname{Tr}(R_j^2)$ the moment estimates before the tangent comparison of [B] are
$$
 F\sum\frac{u^2}{u+1/3}\le 6F-8+4p_2-p_3,\qquad
 p_3\ge56^2/2024+(9/5)(p_2-28^2/276).
$$
To see that they apply here, set $h_g=L_g^*W$. By (4),
$\lambda u=|[(gW)(h_g W)]|\le\sqrt{u+1/3}\,\|h_g W\|$.
The sum of the last squared norms is $6\|W^2\|^2-8+4p_2-p_3$ by the determinant identities in [B] at $\rho_W=I/3$. The second estimate is the Hilbert–Schmidt bound from contracting $R_3$ to $6R_2$ after subtracting the scalar parts. These steps require only (4), not global optimality.

Hence $\sum f(u)\le M(F)$, where
$$
 f(u)=F u^2/(u+1/3)-(11/5)u^2,\qquad
 M(F)=6F-8-56^2/2024+(9/5)\,28^2/276.
$$
With $h=1/14$ we have
$$
 f(u)-f(h)-(u-h)f'(h)
 =(u-h)^2\left(\frac{F}{(1+3h)^2(u+1/3)}-\frac{11}5\right).
$$
The parenthesis is at least $11369/1970980$ by using $F_*$ and $64/25$. But the sum of the tangents minus $M(F)$ is
$$
 276 f(h)+(28-276h)f'(h)-M(F),
$$
an increasing affine function of $F$ with value $634917/6230840$ at $F_*$. This is impossible, proving (1).

# A bilinear gap in 22 orbitals

Set $K=245/33=3H/4$. Fix a unit six-form $A$ in $\mathbb C^{22}$. The symmetric bilinear form
$$
 b(U,V)=[AUV]/\sqrt K
$$
on eight-forms has norm at most one by [A]. We claim for all unit inputs
$$
 |b(U,V)|^2\le1-\frac{79}{1600}(1-|\langle U,V\rangle|^2).
 \tag{5}
$$
If $|b(V,V)|\le39/40$ for every unit $V$, the bilinear norm is at most $39/40$ by polarization and the parallelogram identity. This suffices for (5). Otherwise choose a unit $V$ above this threshold. Extend by two orthonormal orbitals $e,f$ and set
$$
 W=ef A/\sqrt3+\sqrt{2/3}\,V .
$$
This is a unit eight-form in 24 orbitals with $|[W^3]|/\sqrt H=|b(V,V)|$: the only contributing term has one copy of $ef A$. Thus its squared nearest overlap exceeds $24/25$.

Write $r$ for the maximum absolute overlap of $A$ with $P_3$ in 22 orbitals. We show the absolute overlap of $W$ with any paired $P_4$ in 24 orbitals is at most $(r+2)/3$. Indeed up to phases the two-form defining that $P_4$ can be written
$$
 \omega=e(\alpha f+\beta u)+(-\beta f+\alpha u)v+\omega_0,\qquad
 \alpha,\beta\ge0,\quad \alpha^2+\beta^2=1
$$
with orthonormal internal orbitals $u,v$ and a sum $\omega_0$ of ten pairs on the remaining internal space. To check this, the skew coefficient matrix of $\omega$ is unitary. Pair $e$ with its partner given by contraction, writing this unit partner as $\alpha f+\beta u$ after changing a phase of $f$. Their orthogonal complement still has a unitary skew matrix. Pair the orthogonal combination $-\beta f+\alpha u$ in it with its partner $v$. This also works when a coefficient vanishes.

The coefficient of $ef$ in $P_4$ is
$$
 \frac{\alpha\omega_0^3/6+uv\,\omega_0^2/2}{\sqrt{495}} .
$$
This is $1/\sqrt3$ times the convex combination of the normalized third powers of $\pm\omega_0+uv$ with weights $(1\pm\alpha)/2$, since $\binom{11}3=165$. The component avoiding both orbitals has norm at most $\sqrt{2/3}$ by occupation $1/3$ at $e$. This proves the overlap bound, whence $r>3\sqrt{24/25}-2>14/15$.

In a nearest basis for $A$, restrict one argument of $b$ to the orthogonal complement of the paired line $P_4$ in 22 orbitals. The resulting norm is at most
$$
 (4/7)r+\sqrt{1-r^2}\le 8/15+\sqrt{29}/15<9/10.
$$
Indeed split off the $P_3$ coefficient of $A$. Its term uses the first relative factor $4/7$ and smaller higher factors from [A, Distance to a paired power], and the remainder uses the full trilinear bound. The displayed function decreases for $r\ge14/15$.

For orthonormal $U_1,U_2$, it follows that $|b(U_1,U_1)|+|b(U_2,U_2)|\le1+9/10$. Rephase so both diagonals are nonnegative. Apply a two-by-two unitary change of basis to the first arguments, and the conjugate change to the second, preserving the sum by bilinearity. Choose the first new argument perpendicular to $P_4$, which is one linear constraint.

For arbitrary unit $U,V$, rephase to have $s=\langle U,V\rangle\ge0$. If $s<1$, use the normalized sum and difference as the two orthonormal vectors. Then
$$
 |b(U,V)|\le s+\frac{1-s}{2}(1+9/10)=1-(1-s)/20 .
$$
Indeed the two diagonal coefficients in the polarization have absolute values $(1+s)/2,(1-s)/2$. Squaring and using convexity of the square gives an upper bound $1-(1-s^2)/20$ for the squared modulus, enough for (5). At $s=1$ the full norm bound suffices.

# An intermediate odd dimension

In 23 orbitals let $J$ be the maximum squared volume product for unit $X,Y,Z$ of degrees $6,8,9$. At a maximum,
$$
 \rho_X+\rho_Y+\rho_Z=I .
$$
This uses no parity assumption: equality in Cauchy–Schwarz in each slot makes the corresponding linear functional the volume coefficient times inner product against that maximizing form. Sum the three tests on projections onto occupation of a given orbital.

Choose an orthonormal basis of orbitals $i$ such that the occupations in $X,Y,Z$ are simultaneously $6/23,8/23,9/23$ in every direction of the basis. Only the first two Hermitian matrices have to be made flat. For completeness, subtract their scalar parts. The joint values of two Hermitian quadratic forms on the complex unit sphere are convex: to join two values restrict to the span of the two inputs. In two dimensions the values are affine in
$(2\operatorname{Re}\bar x y,2\operatorname{Im}\bar x y,|x|^2-|y|^2)$
for $|x|^2+|y|^2=1$. This parametrizes the unit sphere in $\mathbb R^3$, whose affine image in $\mathbb R^2$ equals that of the ball by the nonzero kernel of the linear part. Thus the average $(0,0)$ of basis values is attained. Compress to the orthogonal complement of such a vector and repeat, since the remaining traces are still zero.

Let $X_{\bar i},Y_{\bar i}$ denote projections avoiding $i$ and $Z_i=\iota_i Z$ orbital removal. Their squared norms are $17/23,15/23,9/23$. By the $Z$ functional tested on $e_i Z_i$,
$$
 |[X_{\bar i}Y_{\bar i}Z_i]_{i^\perp}|^2=J(9/23)^2.
$$
Apply (5) to the normalized forms in $i^\perp$. Write $s_i$ for the absolute overlap of the normalized $Y_{\bar i}, Z_i$. This gives
$$
 J\le K\frac{17\cdot15}{23\cdot9}
 \left(1-\frac{79}{1600}(1-s_i^2)\right).
$$
Now $\sum_i|\langle Y_{\bar i},Z_i\rangle|^2=\sum_i|\langle Y,Z_i\rangle|^2=\|L_Y^*Z\|^2\le1$ since multiplication by $Y$ on one-forms has norm at most one. Thus the average of $s_i^2$ is at most $23/135$. We conclude
$$
 J\le K\frac{17\cdot15}{23\cdot9}
 \left(1-\frac{79}{1600}(1-23/135)\right)=\frac{980441}{111780}.
$$

Return to 24 orbitals and unit forms $X,Y$ of degrees six and eight. Choose an orbital basis with $\|X_{\bar i}\|^2=18/24$ for every $i$. Projection preserves products, so by the definition of $J$ and counting absent orbitals,
$$
 10\|XY\|^2=\sum_i\|X_{\bar i}Y_{\bar i}\|^2
 \le J\frac{18}{24}\sum_i\|Y_{\bar i}\|^2=J\frac{18\cdot16}{24}.
$$
Maximization proves the first estimate of (2). For $R=F_{255}/(147/22)$, [T, (1)] now gives
$$
 \frac{R(21R-1)}{8R+12}\le\frac{980441/93150}{98/11}.
$$
The left side increases for $R\ge1$ and is strictly larger than this bound at $R=(37/5)/(147/22)$. This proves the second estimate.

# Two six-forms

We give the changes to the proof in [U] to obtain the last bound in (2). In particular the bound on the complementary direction changes; we **do not** use the occupation floor or (4) from [U], which were derived at a different threshold.

Suppose $F_{336}\ge H'=169/20$ and put $L=(980441/93150)/H'=1960882/1574235$. As in [U], take a diagonal maximum $(X,X,Z)$ of degrees $6,6,12$ by polarization. For each member $g$ of an orthonormal eigenbasis of $R_2(X)$ set
$$
 u=\|L_g^*X\|^2,\qquad t=\operatorname{Tr}(\rho_g\rho_X),\qquad d=\|gZ\|^2.
$$
The bounds are
$$
 0\le u\le5/2,\quad
 2t-1\le d\le6-5t,\quad
 d\le L-1+(2-L)t+Lu,\quad d\le t+21/(4u)\ (u>0).
 \tag{6}
$$

Indeed $u$ is bounded by the two-particle theorem [R], $d=2t-1+z$ with $z=\|L_g^* Z\|^2$ by $2\rho_X+\rho_Z=I$, and $F_{336}z=\|X(gX)\|^2\le F_{345}(1-t+u)$ by the slot functional. In paired coordinates for $g$ each ten-subset in the output of $L_g^*Z$ touches at least five of the twelve pairs. Cauchy–Schwarz over at most seven eligible pairs gives $z\le(7/2)\operatorname{Tr}(\rho_g\rho_Z)=7(1-t)$ by joint versus individual occupations. The last bound of (6) is [U, (5)]: its nearest-overlap and weighted removal proof only needs $F_{336}>84/11$ for the strictness at the overlap endpoint. It uses neither the occupation floor nor the value of $L$.

Set $p=\sum u^2$, $v=\operatorname{Tr}\rho_X^2-3/2\ge0$, $f=(u-d/5)^2/d$, using zero at $u=d=0$. The contraction and moment identities [U, (6)–(7)] give
$$
 \begin{aligned}
 \sum u&=15,\qquad \sum d=66,\qquad \sum(t-1/2)=0,\qquad \sum u(t-1/2)=5v,\\
 p&\ge p_0+C v,\quad p_0=1979/264,\quad C=80/63,\qquad
 \sum f\le(3-4v+p)/H'-9/25 .
 \end{aligned}
$$
Here $p_0=(H'+1+400/2024-(4/5)225/276)/(2-4/5)$. These follow by substituting $H'$ for the lower bound on the maximum in [U]; the $X$ functional on $gL_g^*X$ still shows $d=0$ implies $u=0$.

Use row $j=1$ if at most one $u$ is at least $4/3$ and row $j=2$ otherwise. The six scalar coefficients in each row are divided by $10^6$:
$$
 \begin{array}{c|rrrrrr}
 j&b&c&h&k&r&e\\\hline
 1&-98575&11690&11160&122700&240220&-199400\\
 2&-65160&8130&7650&80660&145930&120600
 \end{array}
$$
The check below gives
$$
 f\ge bu+cd+(h-ku)(t-1/2)+ru^2+e\,{\bf1}_{u\ge4/3}.
 \tag{7}
$$
The indicator terms sum to at least $je$ by the two signs. Since $r>1/H'$, summing (7) and subtracting the upper bound on $\sum f$ gives a difference at least
$$
 15b+66c+je+rp_0-(3+p_0)/H'+9/25+
 \left(C(r-1/H')+4/H'-5k\right)v.
$$
Both the constant and the coefficient of $v$ exceed $1/100$ in both rows. This contradiction finishes the proof.

## Scalar certificate

If $u=d=0$ use $t\le1/2$. For $d>0$ write $w=ku-h,\ U=h/k,\ V=(2/5+b)u+ru^2+e\,{\bf1}_{u\ge4/3}$. The gap in (7) is
$$
 u^2/d+(1/25-c)d-V+w(t-1/2).
$$
Using (6) to bound $t$ from above for $w\le0$, and from below for $w\ge0$, bounds this gap below by $u^2/d+A d-B$, with $A>0$ given by the table:
$$
\begin{array}{c|c|c|c}
 &\text{range}& A & B\\\hline
 1 &[0,U] & 1/25-c+w/2 & V\\
 2 &[U,2.0106] & 1/25-c+w/(2-L) & V+wL(1+2u)/(2(2-L))\\
 3 &[2.0104,5/2] & 1/25-c+w & V+w(1/2+21/(4u)).
\end{array}
$$
Use the following polynomial tests, all decimals exact:

* In range 1, $4A-(2/5+b+ru)^2>0$. In range 2 up to $1/2$, $4u^2 A-B^2>0$. Thus AM–GM suffices.
* Above $1/2$ combine the respective lower bounds on $t$ with $d\le6-5t$. In ranges 2 and 3 this gives $d\le D$ for
$$
 D=1+5Lu/(7-L)\quad\text{or}\quad D=1+35/(8u)
$$
respectively. Both $u^2-A D^2$ and $u^2+A D^2-BD$ are positive, so $u^2/d+A d$ decreases up to $D$ and exceeds $B$ there.

For verification subdivide $[U,1/2]$ at
$$
 7/50,\ 3/20,\ 31/200,\ 4/25,\ 17/100,\ 9/50,\ 1/5,\ 3/10 .
$$
Split range 2 above $1/2$ at $4/3$, checking each indicator on its own closed interval. Clear the two range 3 tests by multiplying by $u^2$. For each resulting polynomial $G$ on $[a,b']$, all coefficients of
$$
 (1+s)^N G((a+b's)/(1+s))
$$
are positive. Take $N=2,4$ for the two AM–GM tests, then $3,4$ for the tests using $D$ in ranges 2 and 3 respectively. These expansions suffice including endpoints and give 74 positive coefficients per row (verify345.py). The examples in check345.py test the projections and normalizations separately.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [earlier version](https://github.com/DelicateNorman/pc-90157/tree/0ca40583a5038e70958732d1e9d54398d4bd14df) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [B] [The balanced 24-orbital theorem](https://github.com/DelicateNorman/pc-90157/blob/0ca40583a5038e70958732d1e9d54398d4bd14df/balanced24.pdf); [A] [Sharp 22-orbital results](https://github.com/DelicateNorman/pc-90157/blob/0ca40583a5038e70958732d1e9d54398d4bd14df/sharp22.pdf); [T] [Two ten-forms](https://github.com/DelicateNorman/pc-90157/blob/0ca40583a5038e70958732d1e9d54398d4bd14df/ten24.pdf); [U] [Two six-forms](https://github.com/DelicateNorman/pc-90157/blob/0ca40583a5038e70958732d1e9d54398d4bd14df/upper24.pdf).
