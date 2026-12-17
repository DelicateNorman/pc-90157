---
title: "Yang pairing for two six-forms in twenty orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · half-degrees (3,3,4)"
---

# Theorem

Use $V=\mathbb C^{20}$, increasing determinants orthonormal, inner product linear in the second argument. Write products for exterior products, brackets for the coefficient of a unit volume vector, and
$$
 p_i=e_{2i-1}e_{2i},\qquad \omega=\sum_{i=1}^{10}p_i,\qquad
 P_j=\frac{\omega^j}{j!\sqrt{\binom{10}j}}
$$
in a common orthonormal basis.

For unit complex forms $X,Y,Z$ of degrees $6,6,8$,
$$
 |[XYZ]|^2\le F_0=35/6 .
$$
Equality holds precisely on simultaneous unitary images of $(P_3,P_3,P_4)$ up to separate phases. This settles the permutations of $(3,3,4)$ in [Q]: the largest eigenvalue is at most $35/6$ for six of twelve and six of fourteen fermions, in the conventions of trace $924$ and $3003$ respectively. The extremal pure states are $P_6$ and $P_7$ up to orbital unitaries and phases. Indeed signed conjugate complementation of one slot gives the physical state and the contraction with the other two slots gives the reduction, as in [T]. Counting partitions gives $|[P_3^2P_4]|=20\sqrt{\binom{10}6}/\binom{10}3=\sqrt{F_0}$.

Two features distinguish this case from the balanced one [B]. The one-orbital occupations at a diagonal maximum are not assumed uniform, and the two-particle reductions on opposite sides need not commute. We first obtain an overlap exclusion, use it to constrain their diagonal values, then sum a scalar inequality over two-particle eigenvectors.

# Setup and the paired levels

Let $\lambda$ be the global maximum modulus, $F=\lambda^2$. For fixed $Z$ a maximizing pair can be taken equal, by $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram identity. Fix **any** maximizing diagonal triple $(X,X,Z)$. In any slot the linear functional with the others fixed is $[X^2Z]$ times the inner product with that maximizer in the first argument. Thus
$$
 \|X^2\|=\|XZ\|=\lambda,\qquad 2\rho_X+\rho_Z=I ,
 \tag{1}
$$
where $\rho$ denotes the one-body reduction. Indeed inserting an orbital occupation projection in turn in each slot counts every term in the volume once, for every unit orbital.

We recall the paired-level calculation from [L], giving details to fix signs and normalization. In the chosen basis let $L$ be multiplication by $\omega$, $\Lambda=L^*$, and call elements of $\ker\Lambda$ primitive. Since $[\Lambda,L]=10-d$ in degree $d$ by the pair insertion/removal identity, the maps
$$
 U_{j,l}p=\frac{L^{j-l}p}{(j-l)!\sqrt{\binom{10-2l}{j-l}}}
$$
send primitive forms of degree $2l$ isometrically to degree $2j$, for $0\le l\le\min(j,10-j)$. Their images form an orthogonal decomposition. In fact
$\Lambda L^r p=r(11-2l-r)L^{r-1}p$,
which proves the norm formula and vanishing at $r=11-2l$. Orthogonality follows by moving powers to the opposite slot as adjoints. Splitting into the range of $L$ and the kernel of $\Lambda$ recursively gives spanning; there are no primitives above degree ten by the commutator. Level zero is the paired line.

Take volume oriented to this basis, and write $\tau=[\,\cdot\,]/\sqrt{F_0}$ on products. With $i,j,k$ a permutation of $3,3,4$, the form $\tau(A B P_k)$ for the slots $i,j$ vanishes between unequal levels: move all powers of $\omega$ to the factor of higher primitive degree, exceeding its string length. On level $l$ it equals
$$
 R_{ij,l} C_l(p,q),\qquad
 R_{ij,l}^2=\prod_{b=0}^{l-1}\frac{(i-b)(j-b)}{(10-i-b)(10-j-b)},
 \quad C_l(p,q)=\left[pq\frac{\omega^{10-2l}}{(10-2l)!}\right].
 \tag{2}
$$
This follows by substituting the two normalizations and cancelling factorials, with $R_{ij,l}$ positive. The symmetric bilinear form $C_l$ is unitary: raising a primitive to the top of its string with this factorial is isometric, and volume pairing there is a signed permutation into the dual, annihilating all nonprimitive components in the opposite slot by the same vanishing rule.

# A nearest-pair exclusion

Choose the basis maximizing $|\langle P_3,X\rangle|$ and rephase $X$ so that $X=\sqrt{P}\,P_3+H$ with $H\perp P_3$ and $P\in[0,1]$. The letter $P$ without subscript denotes the squared overlap. We claim that
$$
 P=1\qquad\text{or}\qquad P<1/4 .
 \tag{3}
$$

First we justify a sign. If the level-one part of $H$ is $U_{3,1}p$, then $C_1(p,p)=-\|p\|^2$. Indeed, on primitive two-forms, $\operatorname{Re}C_1$ is represented for the real inner product by a conjugate-linear isometric involution. Its two real eigenspaces have equal dimension $\binom{20}2-1=189$ (multiplication by $\mathrm i$ interchanges them). The positive space is the tangent to the $SU(20)$ orbit of $\omega$. To see this, for a traceless skew-Hermitian generator let $\omega(t)$ be the orbit curve and $v=\omega'(0)$. It is primitive since $\langle\omega,v\rangle$ is the generator's trace. Differentiate the constant $[\omega(t)^{10}]/10!$ twice to obtain
$$
 C_1(v,v)=-\langle\omega,\omega''(0)\rangle,\qquad
 \operatorname{Re} C_1(v,v)=\|v\|^2 ,
$$
using the constant norm. The tangent has dimension $399-210=189$: ordering odd then even orbitals, the stabilizing skew-Hermitian generators have blocks $(B,C;-\overline C,\overline B)$ with $B^*=-B$ and $C^T=C$, from differentiating preservation of the skew matrix of $\omega$. The dimensions are $100+110$. The tangent of $P_3$ is the image of this positive space by $U_{3,1}$ up to a real scalar from differentiation. Nearest-point orthogonality therefore puts $p$ in the negative space, giving the sign since $|C_1(p,p)|\le\|p\|^2$.

Assume $1/4\le P<1$ and set $w=\|p\|^2/(1-P)$, $Q=|\langle P_4,Z\rangle|$. Apply the norming equations in the $Z$ and $X$ slots with $P_4,P_3$, respectively. Since $\lambda\ge\sqrt{F_0}$, (2) gives
$$
 \begin{aligned}
 Q&\le|\tau(X^2P_4)|\le
 |P-\tfrac37 w(1-P)|+\tfrac17(1-w)(1-P),\\
 \sqrt P&\le|\tau(P_3 X Z)|\le
 \sqrt P Q+\sqrt{r(1-P)(1-Q^2)},\qquad r=(2+8w)/35.
 \end{aligned}
$$
Here $R_{33,1}=3/7$, $R_{33,2}=1/7$, and $R_{34,1}^2=2/7$, $R_{34,2}^2=2/35$, with higher levels smaller. The second estimate uses Cauchy–Schwarz across the nonzero levels. As $Q<1$, we get $P(1-Q)\le r(1-P)(1+Q)$.

If the expression inside the absolute value on the first line is nonnegative, $Q\le P+c(1-P)$ with $c=(1-4w)/7$. Substitution gives $P(1-c)(1-r)\le r(1+c)$, impossible because
$$
 (1-c)(1-r)-4r(1+c)=(96w^2-140w+134)/245>0 .
$$
Otherwise $Q\le 3(1-P)/7-P\le1/14$. Even with $P=1/4$, $Q=1/14$, $r=2/7$ the left side of $P(1-Q)\le r(1-P)(1+Q)$ exceeds the right by $1/392$, and these are the most favorable endpoints. This proves (3).

# Two constraints on purities

Use the split matrix $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ on increasing subsets of sizes $j,\deg A-j$. Let $R_j(A)=A_j A_j^*$, so $R_1(A)=\rho_A$ and $\langle g,R_j(A)g\rangle=\|L_g^*A\|^2$ with $L_g$ multiplication by $g$. Put $R_j=R_j(X)$ and
$$
 v=\|\rho_X-\tfrac3{10}I\|_{\rm HS}^2,\qquad
 p=\operatorname{Tr}R_2^2,\qquad q=\operatorname{Tr}R_3^2 .
$$
We have $\operatorname{Tr}\rho_X^2=9/5+v$. The split identity [S, (1)] gives
$$
 \|AB\|^2=\sum_{j=0}^{\min(\deg A,\deg B)}(-1)^j\operatorname{Tr}(R_j(A)R_j(B)).
$$
Apply this to $X^2$. Opposite split sizes have equal purities by signed transposition, so
$$
 F=2-2(9/5+v)+2p-q .
 \tag{4}
$$

As in [B] let $C$ remove one orbital on both sides of an operator and $D$ insert one:
$C(A)=\sum_i a_i A a_i^*$, $D(A)=\sum_i a_i^* A a_i$, with $a_i$ removal of orbital $i$. Then $C^*=D$ for the Hilbert–Schmidt inner product, $CD-DC=20-2j$ on operators in degree $j$, and $C(R_j)=(7-j)R_{j-1}$ by counting occurrences. The commutator follows from $a_i a_l^*=\delta_{il}-a_l^*a_i$. Also $C(I_j)=(21-j)I_{j-1}$, where $I_j$ denotes the identity in degree $j$.

Set $A=\rho_X-3I/10$. The orthogonal decompositions by degree of origin are
$$
 R_2=\tfrac{15}{190}I_2+\tfrac5{18}D A+B,\qquad
 R_3=\tfrac{20}{1140}I_3+\tfrac{10}{153}D^2 A/2+\tfrac14 D B+E ,
$$
where $CA=CB=CE=0$. Verify the coefficients by applying $C$ and using the commutator. Orthogonality follows by moving powers of $D$ across the inner product. The squared norms of $DA,D^2 A/2,DB$ are $18v,153v,16\|B\|_{\rm HS}^2$ respectively. Therefore
$$
 q\ge\frac{400}{1140}+\frac{100}{153}v+
 \left(p-\frac{225}{190}-\frac{25}{18}v\right),\qquad
 p\ge\frac{33}5+\frac{43}{34}v ,
 \tag{5}
$$
the latter by (4) and $F\ge35/6$.

Let $g$ run over an orthonormal eigenbasis of $R_2$ with eigenvalues $u$. Define
$$
 t=\operatorname{Tr}(\rho_g\rho_X),\quad z=\|L_g^*Z\|^2,\quad
 d=\|gZ\|^2=2t-1+z .
$$
The last expression follows from (1) and the split formula since $\operatorname{Tr}\rho_g=2$. We have
$$
 \sum u=15,\quad \sum u^2=p,\quad \sum d=66,\quad
 \sum t=114,\quad \sum u(t-3/5)=5v .
 \tag{6}
$$
Indeed $d$ is a diagonal entry of the two-body reduction of the normalized twelve-form complementary to $Z$, by the volume pairing. Equivalently the sum counts the $\binom{12}2$ insertions into any occupied eight-subset. For $t$ take the diagonal of the sum of the one-orbital actions of $\rho_X$ on the two factors. Its trace is $19\cdot6$, and its trace against $R_2$ is $5\operatorname{Tr}\rho_X^2$ because each orbital of a six-subset occurs in five pairs. No simultaneous diagonalization is used.

For $h=L_g^*X$ the norming equation yields
$$
 \lambda u=|[(gZ)(hX)]|\le\sqrt d\,\|hX\|.
$$
Hence $d=0$ implies $u=0$; take $u^2/d=0$ there. The sum of $R_j(h)$ over the basis is $\binom{6-j}2R_j$ for $j\le4$, by changing to the determinant basis and counting two-subsets in the complement, as in [B, (6)]. Thus
$$
 F\sum u^2/d\le15-10(9/5+v)+7p-3q=9/5-4v+p+3F .
$$
With $f(u,d)=(u-d/5)^2/d$ (zero at the origin), (6) gives
$$
 F\sum f(u,d)\le9/5-4v+p-9F/25 .
 \tag{7}
$$

# Restrictions in each two-particle direction

Assume henceforth $P<1/4$. We claim
$$
 \begin{aligned}
 0\le u&\le12/5,\quad
 d\ge 2t-1,\qquad d\le u+t,\qquad d\le6-5t,\\
 u+d&\le \frac{297}{40u}+\frac32 t\qquad(u>0).
 \end{aligned}
 \tag{8}
$$

The first bound is Yang's two-particle theorem [R] on six fermions in twenty orbitals, with trace 15. We have $d\ge2t-1$ since $z\ge0$. By the norming equation in the $Z$ slot, $\lambda\sqrt z=\|X(gX)\|\le\lambda\|gX\|$ (the degrees on the right are six and eight). Therefore $z\le1-t+u$, proving $d\le u+t$.

Choose an adapted basis $g=\sum_i r_i p_i$ with $r_i\ge0$ and $\sum_i r_i^2=1$ [R, Lemma 5.7]. The basis here depends on $g$ and need not attain the nearest overlap. For each output determinant in $L_g^*Z$ at most seven whole pairs can be removed to produce it, since its six orbitals touch at least three pairs. Cauchy–Schwarz and summation give
$$
 z\le7\sum_i r_i^2\|L_{p_i}^*Z\|^2
 \le (7/2)\operatorname{Tr}(\rho_g\rho_Z)=7(1-t),
$$
since each of the two orbital occupations dominates joint occupation. This proves $d\le6-5t$.

Let $S=\sum_i r_i$ and let $n_i$ be the **mean** of the two orbital occupations in pair $i$ in $X$. Set $J=\sum_i r_i n_i$. By (1), $0\le n_i\le1/2$, so $0\le J\le S/2$. Since $g$ is an eigenvector,
$$
 u S^2/10\le\|L_{\omega/\sqrt{10}}^* X\|^2\le7/5+P\le33/20 .
 \tag{9}
$$
The first inequality retains just the $g$ contribution. For the second, the level decomposition in this adapted basis gives squared lowering factors $(3-l)(8-l)/10$, by the commutator formula. The top value is $12/5$ on the paired line, the others at most $7/5$. Its squared overlap with $X$ is at most $P$ by choice of the original nearest basis.

Here is a weighted removal estimate. For a unit form $A$ of degree at least two, draw an occupied determinant with probability given by its squared coefficient. Let $W$ be the sum of $r_i$ over its whole pairs and $V_0$ the sum of $r_i^2$ over the same pairs. Then
$$
 \|L_g^*A\|^2\le\mathbb E\big[(S-W)W+V_0\big].
 \tag{10}
$$
Indeed, for each output subset $I$, use Cauchy–Schwarz to bound the squared contraction by
$$
 \left(\sum_{i:p_i\text{ disjoint from }I}r_i\right)
 \sum_{j:p_j\text{ disjoint from }I} r_j |A_{I\cup p_j}|^2 ,
$$
identifying $p_i$ here with its index pair. When the input determinant is fixed and $j$ is a whole pair in it, the first sum is at most $S-W+r_j$. Summing gives (10), with no pairing assumption on $A$.

For $A=X$ the means of $W,V_0$ are at most $J,t/2$. The concavity of $b\mapsto b(S-b)$ and its monotonicity up to $S/2$ imply $u\le J(S-J)+t/2$. For $A=Z$ the means are at most $S-2J,1-t$ by (1), so
$$
 d\le t+K(S-K),\qquad K=\min(S-2J,S/2).
$$
If $J\le S/4$ the two quadratic terms add to at most $7S^2/16$. Otherwise they sum to $3SJ-5J^2\le9S^2/20$. Thus $u+d\le9S^2/20+3t/2$, proving (8) by (9).

# Summation and contradiction

For clarity set
$$
 (\alpha,\beta,\eta,\kappa,\sigma)
 =\frac1{100000}(137,-4510,1658,15130,22770).
$$
The scalar lemma below shows that throughout (8), with $d\ge0$ and $d=0$ only allowed for $u=0$,
$$
 f(u,d)\ge \alpha+\beta u+(\eta-\kappa u)(t-3/5)+\sigma u^2 .
 \tag{11}
$$
By (6) its sum is at least $190\alpha+15\beta-5\kappa v+\sigma p$. But (7) requires the sum to be at most
$$
 \frac6{35}(9/5-4v+p)-9/25 ,
$$
using $F\ge35/6$ and nonnegativity of $9/5-4v+p$ from (7). Subtracting this upper bound from the lower gives, by $\sigma>6/35$ and (5), at least
$$
 \frac{331}{50000}+\frac{907}{2380000}v>0 .
$$
This contradiction rules out $P<1/4$.

# Scalar lemma

Here are short rational checks of (11). Set
$$
 w=\kappa u-\eta,\qquad V_0=\alpha+(2/5+\beta)u+\sigma u^2 .
$$
The desired gap for $d>0$ is
$$
 u^2/d+d/25-V_0+w(t-3/5).
$$
For $d=u=0$, $t\le1/2$ suffices since $\eta/10>\alpha$. Put $u_0=\eta/\kappa$, $K=297/40$. In each row the gap is at least $u^2/d+A d-B$:
$$
 \begin{array}{c|c|c|c}
 & \text{range}& A & B\\ \hline
 1&[0,u_0]&1/25+w/2 &V_0+w/10\\
 2&[u_0,20117/10000]&1/25+w &V_0+w(u+3/5)\\
 3&[20116/10000,12/5]&1/25+2w/3 & V_0+w(3/5-2u/3+2K/(3u)).
 \end{array}
$$
These follow respectively from $t\le(d+1)/2$ for $w\le0$, and $t\ge d-u$ or $t\ge2(d+u-K/u)/3$ for $w\ge0$. All three $A$ are positive.

* Row 1 up to $1/2000$: $-B>0$. For the remainder of row 1 and row 2 up to $1/2$, $4u^2 A-B^2>0$, so use AM–GM.
* For row 2 from $1/2$ on, use $D=1+5u/6$; for row 3 use $D=(18-10u+10K/u)/13$. In each case $0<d\le D$ by combining the respective lower bound on $t$ with $d\le6-5t$. Both $u^2-A D^2$ and $u^2+A D^2-BD$ are positive. Thus $u^2/d+Ad$ is decreasing up to $D$ and exceeds $B$ there.

To verify the polynomial signs just used, multiply both row 3 expressions by $u^2$ to clear denominators. On the intervals for $4u^2A-B^2$, subdivide row 1 at $1/25$ and row 2 at $4/25,1/5,1/4$; no further subdivisions are needed. On each indicated interval $[l,r]$ every resulting polynomial $G$ has **all positive coefficients** after the change
$$
 (1+s)^{\deg G}G((l+rs)/(1+s)).
$$
This proves positivity including both endpoints (the leading coefficient is $G(r)$). For direct verification the coefficient at $s^j$ from a term $c_i u^i$ in degree $n$ is
$$
 c_i\sum_{k=0}^i \binom ik l^{i-k}r^k\binom{n-i}{j-k}
$$
with out-of-range entries zero. The accompanying script verifies these low-degree signs exactly.

# Equality and sources

By (3) we must have $P=1$. Thus $X$ is paired, and the norming condition implies $Z$ is its normalized conjugate complement after squaring, i.e. a phased $P_4$. This settles every diagonal maximizer. For an arbitrary maximizing triple polarize the two six-forms as in the setup. Equality in the parallelogram estimate implies each nonzero normalized sum or difference yields a diagonal maximizer with the same $Z$. Hence $Z$ is paired. With $Z=P_4$ fixed, (2) gives a simple top singular value on the paired line since $R_{33,l}<1$ for $l\ge1$. This forces both inputs to be the indicated $P_3$ up to phases.

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and our [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [L] The [paired levels](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c040409583e10d9d30d4baf6e349c70fb1002ce3/yang/local.md) and [earlier balanced overlap test](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c040409583e10d9d30d4baf6e349c70fb1002ce3/yang/balanced.md).
* [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, preceding [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [T] [contraction and complementation](https://github.com/DelicateNorman/pc-90157/blob/401c13ea5a8e85de5c7e21ca47eac34f09631554/proof.pdf), [S] [split identity (1)](https://github.com/DelicateNorman/pc-90157/blob/401c13ea5a8e85de5c7e21ca47eac34f09631554/six.pdf), [B] [balanced case in eighteen orbitals](https://github.com/DelicateNorman/pc-90157/blob/401c13ea5a8e85de5c7e21ca47eac34f09631554/balanced.pdf).

The argument covers the stated half-degrees only. No general solution in twenty orbitals is claimed.
