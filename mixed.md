---
title: "Yang pairing for degrees four, six and eight in eighteen orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · the remaining triple (2,3,4) through eighteen orbitals"
---

# Result

Let $V=\mathbb C^{18}$ with increasing determinants orthonormal, inner products linear in the second entry, $[\,\cdot\,]$ the coefficient at a fixed unit volume vector, and multiplication the ordinary exterior product. For an orthonormal basis put
$$
 p_i=e_{2i-1}e_{2i},\qquad
 P_j=\binom9j^{-1/2}\sum_{|I|=j}\prod_{i\in I}p_i .
$$

**Theorem.** For unit complex forms $X,Y,Z$ of degrees $4,6,8$ respectively,
$$
 |[XYZ]|^2\le25/6 .
$$
Equality holds exactly at $(P_2,P_3,P_4)$ in a common orthonormal basis, up to separate phases. Indeed the trial value follows from
$$
 |[P_2P_3P_4]|=\frac{9!}{2!\,3!\,4!\sqrt{\binom92\binom93\binom94}}=\frac5{\sqrt6}.
$$
Permuting the slots gives every cut with these half-degrees in [Q]. Signed conjugate complementation identifies the last slot with the physical state, taking $P_j$ to $P_{9-j}$ up to phase. Thus the squared bound is also the sharp eigenvalue in the binomial trace convention, with the corresponding paired pure-state maximizers as in [E].

We use the balanced bound [B] in the same dimension: multiplication of two unit six-forms has squared norm at most $M^2=100/21$. The new ingredients are a two-dimensional exceptional subspace for this multiplication, a trace estimate that does not require commuting reductions, and a two-variable polynomial inequality. The latter has two short exact checks. No finite sampling of the competing forms is used.

# Notation and transfer at a maximum

Write $L_A$ for multiplication by $A$. Denote by $R_j(A)=A_j A_j^*$ the reduction of $A$ in the determinant basis, where $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ for increasing subsets of sizes $j,\deg A-j$. In particular $\rho_A=R_1(A)$. For a unit $A$, $\operatorname{Tr}R_j(A)=\binom{\deg A}j$. We use the identity from [S, (1)]
$$
 \|AB\|^2=\sum_{j=0}^{\min(\deg A,\deg B)}
 (-1)^j\operatorname{Tr}\big(R_j(A)R_j(B)\big).
 \tag{1}
$$

Let $\lambda$ be the maximum modulus, $F=\lambda^2\ge25/6$. Fix a maximizing triple, phased to give $[XYZ]=\lambda$. As a linear functional of any one slot with the others fixed, the top product is $\lambda$ times inner product with the maximizing vector, e.g.
$$
 [XYW]=\lambda\langle Z,W\rangle.
$$
Inserting the projection onto occupation of any one orbital in the three slots in turn and adding counts every volume term once. Hence
$$
 \rho_X+\rho_Y+\rho_Z=I .
 \tag{2}
$$

Set $K=X_2$, $U=KK^*=R_2(X)$ and $R=R_2(Y)$. On two-forms let $D$ be the sum of the one-orbital actions of $\rho_X$ on the two factors. Thus in an eigenbasis of $\rho_X$, with occupations $n_i$, $D$ is diagonal with entries $n_i+n_j$ for $i<j$. For any unit two-form $g$ put
$$
 \begin{aligned}
 x&=\|L_g^*X\|^2=\langle g,Ug\rangle,\quad
 y=\|L_g^*Y\|^2=\langle g,Rg\rangle,\quad z=\|L_g^*Z\|^2,\\
 t&=\operatorname{Tr}(\rho_g\rho_X)=\langle g,Dg\rangle,\qquad
 a=\|gX\|^2,\quad b=\|gY\|^2,\quad c=\|gZ\|^2.
 \end{aligned}
$$
By (1) and (2), using $\operatorname{Tr}\rho_g=2$,
$$
 a=1+x-t,\qquad b+c=t+y+z.
 \tag{3}
$$
The first equation holds at the operator level: $H=I+U-D$ is the Gram operator of $g\mapsto gX$.

Testing the norming functionals on multiples of $g$ gives
$$
 Fy=\|(gX) Z\|^2\le F a,\qquad
 Fz=\|(gX) Y\|^2\le M^2 a.
 \tag{4}
$$
For example the second norm is the supremum of $|[XY(gW)]|$ over unit six-forms $W$, which is $\lambda\|L_g^*Z\|$. For the first use four-forms $W$ and the $Y$ functional, so $(gX)$ occupies the six-form slot. In particular $R\le H$ and $z\le 8a/7$.

We need $x\le4t$ for **every** two-form of norm one. Put $g=\sum_i r_i p_i$ in an adapted orthonormal basis, $r_i\ge0$, by the two-form decomposition [R]. For each output two-subset in $L_g^* X$, at most eight full pairs can be removed to produce it: at least one pair intersects the output. By Cauchy–Schwarz and summation,
$$
 x\le8\sum_i r_i^2\|L_{p_i}^* X\|^2\le4t.
 \tag{5}
$$
Indeed each of the two orbital occupations in pair $i$ is at least its joint occupation, and $\rho_g$ has $r_i^2$ twice on the diagonal in that basis.

# The two branches

Choose an orthonormal Takagi basis of $K$, so for each basis vector $g$ one has $K\bar g=s g$ with $s\ge0$. This exists by symmetry, as in [E]. In the following inequalities $g$ is any such vector. Then $x=s^2$, $s=\langle g^2,X\rangle$ and
$$
 x\le\|g^2\|^2=2(1-\sum_i r_i^4)\le16/9 .
$$
Equality forces $X$ to be a phased $P_2$ in the adapted basis. Testing the $X$ functional on $g^2$ gives $\lambda s=|[(gY)(gZ)]|\le\sqrt{bc}$. Also $b\le8/3$ by Yang's two-particle theorem [R] for two of eight fermions in eighteen orbitals: the trace-one value is multiplied by $\binom82$. By (3)–(5),
$$
 100s\le20\sqrt6\,\lambda s\le25b+24c
 \le\frac83+24\left(t+\frac{15}7 a\right)
 \le\frac83+\frac{24}7(15+13s^2).
$$
Subtract $100s$ from the last expression to get $4(3s-4)(78s-71)/21$. Thus either $s=4/3$ for some vector, forcing the paired $X$ and $\lambda=5/\sqrt6$, or all $s\le71/78$. We exclude this second branch below.

# Restricting the six-form operator

Consider $k\mapsto Yk$ on six-forms. For unit $v\perp Y$ extract the coefficient of $w^2$ in
$$
 [(Y/\sqrt3+w\sqrt{2/3}\,v)^3].
$$
The polynomial has modulus at most $M$ on the unit circle by [B], so the coefficient $(2/\sqrt3)[Yv^2]$ has modulus at most $M$ by Fourier averaging. Polarizing via $v\pm u$ and the parallelogram identity gives
$$
 |[Yvu]|\le(\sqrt3/2)M\|v\|\|u\|,\qquad v,u\perp Y .
$$
If also $[Y^2v]=0$, the bound holds for arbitrary $u$ by orthogonal projection. Thus the Gram operator of $k\mapsto Yk$ is bounded by $3M^2/4$ as a quadratic form on a subspace of codimension at most two. It is everywhere bounded by $M^2$. Consequently there is an orthogonal projection $\Pi$ of rank at most two such that
$$
 \|Yk\|^2\le(3M^2/4)\|k\|^2+(M^2/4)\|\Pi k\|^2 .
$$
Indeed take the spectral projection above $3M^2/4$: a higher rank would entail a nonzero intersection with the restricted subspace.

Now suppose all $s\le71/78$, and write $\sum_g$ for the sum over our Takagi basis. Applying this estimate in (4) gives
$$
 z\le\frac67a+\epsilon_g,\qquad \epsilon_g=\frac27\|\Pi(gX)\|^2,\qquad
 \sum_g\epsilon_g\le\frac47\|H\|_{\rm op}\le\frac{1879}{2028}.
 \tag{6}
$$
The first sum bound follows by summing the squared norms of the adjoint of $g\mapsto gX$ on an orthonormal basis of the range of $\Pi$. For the second use $a\le1+3x/4$ by (5) and $x\le\|U\|_{\rm op}\le(71/78)^2$ for arbitrary unit $g$.

# A trace bound without simultaneous diagonalization

Put $T_j=\operatorname{Tr}(R_j(X)R_j(Y))$. As $\|XY\|=\lambda$, equation (1) gives
$$
 F=1-T_1+T_2-T_3+T_4\le1-T_1+T_2 .
 \tag{7}
$$
To check the last step put $B_0=L_X^*Y$ and $v_i=L_{\iota_i X}^*Y$ with $\iota_i$ orbital removal. As in [S], $T_3=\sum_i\|v_i\|^2$ and $T_4=\|B_0\|^2$. From $\sum_i(\iota_i X)e_i=-4X$ we get $\sum_i\iota_i v_i=-4B_0$. Pair with $B_0$ and use $\sum_i\|e_i B_0\|^2=16\|B_0\|^2$ to obtain $T_4\le T_3$.

We have $T_2=\operatorname{Tr}(UR)$ and $5T_1=\operatorname{Tr}(DR)$ since each orbital in a six-subset occurs in five pairs. Neither $D$ nor $R$ is assumed diagonal in the Takagi basis. For $\delta>0$ set $C=D+\delta I$. We first claim
$$
 \sum_g\frac{x}{t+\delta}\le\operatorname{Tr}(C^{-1}U)\le\frac{27}2 .
 \tag{8}
$$
The first step uses $\langle g,C^{-1}g\rangle\ge1/\langle g,Cg\rangle$ and $Ug=xg$. For the second, in the orbital eigenbasis of $\rho_X$, let $p_{ij}$ be the joint occupation in $X$. Then
$$
 \operatorname{Tr}(C^{-1}U)
 =\sum_{i<j}\frac{p_{ij}}{n_i+n_j+\delta}
 \le\frac14\sum_{i:n_i>0}\frac1{n_i}\sum_{j\ne i}p_{ij}
 \le\frac{3\cdot18}4 .
$$
Zero occupations give no terms; we used $4/(u+v)\le1/u+1/v$ for positive $u,v$. Thus $\sum_g x/t\le27/2$ with $0/0$ interpreted as zero by (5).

Let $L$ be the positive semidefinite square root of $\tfrac{16}{25}U(I+U)^{-1}$, with eigenvalues $\ell=(4/5)s/\sqrt{1+x}$. Completing a square gives $C\ge2L-LC^{-1}L$. Moreover
$$
 \begin{aligned}
 \operatorname{Tr}(LC^{-1}LR)
 &\le\operatorname{Tr}\big(LC^{-1}L(I+U+\delta I-C)\big)\\
 &\le \tfrac{16}{25}\operatorname{Tr}(C^{-1}U)
 +\delta\operatorname{Tr}(C^{-1}L^2)-\operatorname{Tr}(L^2).
 \end{aligned}
$$
Here $R\le H$ by (4), $L$ commutes with $U$, and $\operatorname{Tr}(LC^{-1}LC)\ge\operatorname{Tr}(L^2)$ by pairing entries $ij,ji$ in an eigenbasis of $C$ and using $c_i/c_j+c_j/c_i\ge2$. The term times $\delta$ vanishes in the limit by $L^2\le(16/25)U$ and (8).

Taking the trace against $R$ in the completed square and letting $\delta$ decrease to zero now yields
$$
 T_2-T_1\le \frac{16}{125}\frac{27}2+
 \sum_g\left[(x-\tfrac25\ell)y-\tfrac15\ell^2\right].
 \tag{9}
$$

# Closing the small branch

Define
$$
 A_0=\frac{163}{500},\qquad B_1=\frac9{40},\qquad C_0=\frac7{20},
 \quad d=\frac{2041}{500}<\frac{10}{\sqrt6}.
$$
For each Takagi vector we have $0\le t\le2$ by the occupation bound and
$$
 ds\le2\lambda s\le b+c=t+y+z
 \le t+\frac{15}7a,\qquad ds\le t+\frac{13}7a+\epsilon_g
$$
by (4) and (6). We use the following scalar estimate verified below:
$$
 (x-\tfrac25\ell)y-\tfrac15\ell^2
 \le -A_0x+B_1\frac{x}{t}+C_0\epsilon_g .
 \tag{10}
$$
Since $\sum_g x=\operatorname{Tr}U=6$, equations (6)–(10) imply
$$
 F\le 1+\left(\frac{16}{125}+B_1\right)\frac{27}2
 -6A_0+C_0\frac{1879}{2028}
 =\frac{2095829}{507000}<\frac{25}6.
$$
This contradicts the paired trial value.

# Exact scalar certificate

Here are the verification details of (10), including a finite procedure using only rational operations. On $0\le s\le71/78$, $0\le t\le2$ set
$$
 \begin{aligned}
 x&=s^2,\quad h=1+x,\quad a=h-t,\\
 f&=ds-t-15a/7,\qquad E=ds-t-13a/7,\\
 P&=(B_1-A_0t)h+16t/125,\\
 Q_{w,r}&=(xP+th C_0w)(h+r^2)-th a\big(x(h+r^2)-16sr/25\big).
 \end{aligned}
$$
On the region $f\le0$, $a\ge0$, $t\ge x/4$, the polynomial check gives $P\ge0$ and **at least one** of
$$
 64/625-xh,\qquad Q_{0,11/10},\qquad Q_{E,11/10},\qquad Q_{E,13/10}
 \tag{11}
$$
nonnegative at each point.

To see why this suffices, if $t=0$ then $x=\ell=0$ and (10) holds. For $t>0$,
$$
 B_1 x/t-A_0x+\ell^2/5=xP/(th)\ge0 .
$$
The claim follows if $x-2\ell/5\le0$, in particular whenever $xh\le64/625$. Otherwise use $0\le y\le a$, $\epsilon_g\ge\max(0,E)$ and
$$
 \frac{2\ell}{5}=\frac{8s}{25\sqrt h}\ge\frac{16sr}{25(h+r^2)}
$$
for $r>0$. Thus any one nonnegative $Q_{w,r}$ in (11), upon dividing by $th(h+r^2)$, proves (10).

**Finite check.** For each of $f,-a,x/4-t,P$ and the four polynomials (11), substitute $s=(71/78)u,\ t=2v$ and write the result as $\sum c_{ij}u^i v^j$. The degrees are at most $(8,2)$. Use the following algorithm (certificate.py).

1. Initialize a $9\times3$ array for each polynomial with entries
$$
 b_{kl}=\sum_{i\le k,\ j\le l} c_{ij}
 \frac{\binom ki\binom lj}{\binom8i\binom2j},\qquad 0\le k\le8,\quad 0\le l\le2 .
$$
These are its Bernstein coefficients: expand the powers in the basis $\binom ni u^i(1-u)^{n-i}$ in each variable by the binomial theorem. The basis functions are nonnegative and sum to one, so the minimum coefficient is a lower bound on the closed box.
2. Stop on a box if one of the first three arrays is strictly positive throughout, or if the fourth is entrywise nonnegative and at least one of the last four is entrywise nonnegative.
3. Otherwise bisect the box, alternating variables starting with $v$. To subdivide a coefficient line of length $n+1$, repeatedly replace it by the averages of neighbors until one value remains. The first entries of successive lines give the left child, and the last entries in reverse order the right child. This is the binomial expansion under substitution of $u/2$ or $(1+u)/2$ in a degree-$n$ Bernstein polynomial, and likewise for $v$. A positive common scaling of any array is immaterial; the code clears denominators and uses sums instead of averages with corresponding powers of two.
4. Applying the stop rule to both children recursively gives 237 terminal boxes and maximum depth 18. There is no box accepted by depth alone.

The independent check interpolation.py instead evaluates the expressions on each box at equally spaced rational points, recovers Bernstein coefficients by exact linear algebra in degrees $(9,3)$, and starts subdivisions in the other variable. It covers the region with 165 verified boxes plus 117 boxes outside the hypotheses.

# Equality

Since the small branch is impossible, every maximizer has $X=P_2$ up to a phase in some paired basis. Fix this slot. In the matrix $[P_2YZ]$ on six-subsets versus eight-subsets a row with $j$ whole pairs, $0\le j\le3$, can use any two of the $3+j$ untouched pairs in the $P_2$ term. Each resulting column has $1+j$ whole pairs, with $2+j$ untouched pairs. Thus the corresponding block has absolute row and column sums $\binom{3+j}2/6$ and $\binom{2+j}2/6$ respectively. Columns with no whole pairs are zero. The operator norm is at most the geometric mean of the two sums in each block by Cauchy–Schwarz. Only the last block can attain $\sqrt{150}/6=5/\sqrt6$.

Up to scalar that block is the incidence matrix of disjoint three- and four-subsets of nine, with positive entries on incidences since entire pairs commute. Its row Gram matrix is irreducible: three-subsets differing by one replacement have a common disjoint four-subset, and replacements connect all rows. Hence the top singular value is simple by Perron–Frobenius, with constant left and right singular vectors by regularity. This gives exactly $Y=P_3,Z=P_4$ up to phases.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and our [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
* [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, companion papers in [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [E] [four-forms](https://github.com/DelicateNorman/pc-90157/blob/f71ea66ff5994587cbe6e4849073a4f0ed043b35/extension.pdf), [S] [mixed reductions](https://github.com/DelicateNorman/pc-90157/blob/c096154bc9f8488129c6a3498a6ce2220d44076c/six.pdf) and [B] [balanced triple](https://github.com/DelicateNorman/pc-90157/blob/1bc1c306053d612b187fc7ffce79eeca3c8f9ddc/balanced.pdf). The bound in [B] is used only in eighteen orbitals.

Together with these results and the known cases with a half-degree equal to one, this covers all positive triples of sum at most nine. The unrestricted problem in [Q] remains open here.
