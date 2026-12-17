---
title: "The balanced Yang bound in 24 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · half-degrees (4,4,4)"
---

# Theorem

Let $X,Y,Z$ be arbitrary complex unit eight-forms on $\mathbb C^{24}$. Take increasing determinants orthonormal, use ordinary exterior multiplication and let brackets extract the coefficient of a unit volume vector. Then
$$
 |[XYZ]|^2\le F_0=\frac{980}{99}.
$$
All maximizing triples are three copies, up to separate phases, of
$$
 P_4=\frac{\omega^4}{4!\sqrt{\binom{12}4}},\qquad
 \omega=\sum_{i=1}^{12} e_{2i-1}e_{2i}
$$
in a common orthonormal basis. Indeed $|[P_4^3]|=\binom84/\sqrt{\binom{12}4}$ by counting. In [Q] this is the sharp largest eigenvalue for eight of sixteen fermions at trace $\binom{16}8=12870$. Signed conjugate complementation of the third factor identifies it with the pure state and the first two slots with its split matrix; hence the maximizing pure states are precisely the normalized eighth powers of $\omega$ up to phase and basis change.

The argument combines symmetric reduction [B] with the eight-form moments [A]. The two-particle spectral bound $3$ alone is insufficient for the tangent estimate below. We lower it at a putative nonpaired maximum using distance to the paired orbit.

# Diagonal reduction

Write $F$ for the maximum squared modulus, $\lambda=\sqrt F$. Recall the reduction in [B]. Among maximizing triples choose one maximizing the sum of squared absolute pairwise overlaps. For any nonproportional pair $A,B$, rephase to have $r=\langle A,B\rangle\ge0$ and write $A=\alpha U+\beta W$, $B=\alpha U-\beta W$ with $U,W$ orthonormal and $\alpha,\beta>0$ of squares $(1\pm r)/2$. Since $AB=\alpha^2 U^2-\beta^2 W^2$, replacing the pair by $U,U$ or $W,W$ still gives a maximizing triple. The average of the two new overlap scores with weights $\alpha^2,\beta^2$ exceeds the old score by $1-r^2$: the sum of overlaps with the third slot is preserved on average. This contradicts the choice, so a diagonal maximizer exists.

Fix any maximizing diagonal input $X$, phased so $[X^3]=\lambda$. Use inner product linear in the second entry. Let $L_g$ denote multiplication by $g$, $R_j=X_jX_j^*$ for the split $(X_j)_{I,J}=\langle e_I e_J,X\rangle$ on increasing subsets of sizes $j,8-j$. By norm attainment,
$$
 [X^2H]=\lambda\langle X,H\rangle,\qquad \|X^2\|^2=F,\qquad R_1=I/3 .
 \tag{1}
$$
Indeed if $H$ is the projection of $X$ onto occupation of a given unit orbital, each volume term contains that orbital exactly once in three symmetric slots. This gives occupation $1/3$ in every direction.

# An upper bound on removal at a nonpaired maximum

Choose the basis giving largest $P=|\langle P_4,X\rangle|^2$. We first show $P=1$ or $P<1/4$. The paired-level argument of [A, Distance to a paired power] applies with twelve pairs. Here are the constants and sign. With $L=L_\omega$, $[L^*,L]=12-d$ in degree $d$, so degree eight splits orthogonally into the levels
$$
 U_l p=\frac{L^{4-l}p}{(4-l)!\sqrt{\binom{12-2l}{4-l}}},
 \quad L^*p=0,\quad \deg p=2l,\qquad 0\le l\le4.
$$
The commutator gives isometries by successive lowering, and splitting into $\operatorname{ran}L$ and $\ker L^*$ recursively gives the decomposition. Level zero is the paired line. With volume oriented to the basis, $[P_4 Y Z]/\sqrt{F_0}$ vanishes across levels and on level $l$ is
$$
 \left(\prod_{s=0}^{l-1}\frac{4-s}{8-s}\right)
 C_l(p,q),\qquad C_l(p,q)=\left[p q\frac{\omega^{12-2l}}{(12-2l)!}\right].
$$
Indeed, raising the higher primitive degree beyond the top of its string gives zero on unequal levels. On equal levels substitution gives the factor, and the rise with the displayed factorial is isometric to the top of the string. Thus $C_l$ is unitary symmetric by complementary pairing.

Suppose $1/4\le P<1$. Rephasing $X$ for this calculation, write $X=\sqrt P P_4+U_1p+H$ with $H$ on levels at least two. Then $C_1(p,p)=-\|p\|^2$. To see this, the real part of $C_1$ on primitive two-forms has positive and negative real eigenspaces of dimension $\binom{24}2-1=275$ each, by unitary congruence to the identity. The $SU(24)$ tangent to $\omega$ is the positive space. For a tangent $v=\omega'(0)$, $\langle\omega,v\rangle=0$ by tracelessness, and differentiating the constant $[\omega(t)^{12}]/12!$ and the constant norm twice gives
$\operatorname{Re} C_1(v,v)=-\operatorname{Re}\langle\omega,\omega''(0)\rangle=\|v\|^2$.
The tangent dimension is $575-(144+156)=275$ since the infinitesimal stabilizer has a skew-Hermitian and a complex symmetric block of size twelve [T]. Differentiating the paired power transports this space by a real multiple of $U_1$. Nearest-point orthogonality places $p$ in the negative space, proving the sign.

Put $w=\|p\|^2/(1-P)$. The first two nonconstant factors are $1/2,3/14$ and all later ones are smaller. Taking moduli in (1) with $H$ there set to $P_4$, and using $F\ge F_0$, gives
$$
 \sqrt P\le |P-w(1-P)/2|+3(1-w)(1-P)/14 .
$$
If the signed argument is nonnegative, this requires $\sqrt P/(1+\sqrt P)\le3/14$, contradicting $\sqrt P\ge1/2$. Otherwise the right side is at most $(1-P)/2-P\le1/8$. This proves the exclusion.

Assume $P<1/4$. For each unit eigenvector $g$ of $R_2$, with eigenvalue $u=\|L_g^*X\|^2$, take its own paired coordinates with coefficients $r_i\ge0$ and $\sum r_i^2=1$ [R, Lemma 5.7]. Put $S=\sum r_i$. In these coordinates the squared norm of removing $\omega/\sqrt{12}$ from $X$ is at least $u S^2/12$ by retaining just the eigenvector $g$. On level $l$ the squared lowering factor is $(4-l)(9-l)/12$ by the commutator. Since the weight on level zero is at most $P$,
$$
 u S^2\le24+12P\le27 .
$$

In a determinant drawn with the probabilities of $X$ in the adapted basis, let $W,V$ sum $r_i,r_i^2$ over its whole pairs. The weighted estimate of [T, (10)] gives
$$
 u\le\mathbb E[(S-W)W+V]\le 2S^2/9+1/3 .
$$
Indeed for each output of removal apply weighted Cauchy–Schwarz with weights $r_i$; on removing pair $i$ the sum of eligible weights is at most $S-W+r_i$. Summing gives the first bound. For the second, each joint occupation is at most $1/3$ by (1), so $\mathbb E W\le S/3$, $\mathbb E V\le1/3$. Use concavity and monotonicity of $b(S-b)$ up to $S/2$. Thus
$$
 u(u-1/3)\le6,\qquad 0\le u<21/8
 \tag{2}
$$
since $(21/8)(21/8-1/3)=385/64$.

# The tangent inequality

Sum over an orthonormal eigenbasis $g$ of $R_2$. Put $p_j=\operatorname{Tr}(R_j^2)$, so $p_1=8/3$, $p_2=\sum u^2$, $\sum u=28$. We detail the moment inequality of [A] in this dimension. For $h_g=L_g^*X$,
$$
 \lambda u=|[(gX)(h_g X)]|\le\sqrt{u+1/3}\,\|h_g X\| .
$$
Indeed test (1) on $g h_g$ and use $\|gX\|^2=1-2/3+u$ by the split formula [A, (1)]. This formula expresses a squared exterior product as the alternating sum of the trace products of the two reductions, starting at degree zero. Furthermore $\sum_g R_j(h_g)=\binom{8-j}2 R_j$ for $j\le6$ by changing to the determinant basis and counting two removed indices. Apply the split formula to $X^2$ and $h_g X$, using $p_{8-j}=p_j$ by signed transposition:
$$
 \begin{aligned}
 F&=2-2p_1+2p_2-2p_3+p_4,\\
 F\sum\frac{u^2}{u+1/3}&\le\sum\|h_g X\|^2
 =28-21p_1+16p_2-13p_3+6p_4\\
 &=6F-8+4p_2-p_3 .
 \end{aligned}
$$

Let $C$ remove one common orbital on the two sides of an operator, $C(A)=\sum_i L_{e_i}^* A L_{e_i}$, and $D=C^*$ in the Hilbert–Schmidt inner product. As in [B], anticommutation gives $CD-DC=24-2j$ at degree $j$, and $C(R_j)=(9-j)R_{j-1}$ by counting. Thus for $A=R_2-(28/276)I$ and $B=R_3-(56/2024)I$, (1) gives $CA=0$, $CB=6A$. Since $\|DA\|_{\rm HS}^2=20\|A\|_{\rm HS}^2$ and $\langle DA,B\rangle_{\rm HS}=6\|A\|_{\rm HS}^2$, Cauchy–Schwarz gives
$$
 p_3\ge56^2/2024+(9/5)(p_2-28^2/276).
$$
Also $\sum u^2/(u+1/3)\ge28^2/(28+276/3)>6$. Subtract $6F$ from the moment inequality and use $F\ge F_0$ to get
$$
 \sum f(u)\le M=6F_0-8-56^2/2024+(9/5)\,28^2/276=9068/165,
 \qquad f(u)=F_0\frac{u^2}{u+1/3}-\frac{11}5u^2.
$$
For $h=1/13$ let $T$ be the tangent line to $f$ there. Direct subtraction gives
$$
 f(u)-T(u)=(u-h)^2
 \left(\frac{F_0}{(1+3h)^2(u+1/3)}-\frac{11}5\right).
$$
On (2) the parenthesis is at least its value $841/93720$ at $21/8$. But
$$
 \sum T(u)-M=276 f(h)+(28-276h) f'(h)-M=99377/74360>0 .
$$
This contradiction proves $P=1$ and $F=F_0$.

# All maximizing triples

For any paired input fixed in one slot, the top singular value of the remaining bilinear form is simple: on positive levels the relative factors above are at most $1/2$. A maximizing triple containing a nonproportional pair, however, has a repeated top singular value upon fixing the third entry, since both members of the pair maximize the same operator norm by symmetry.

As in [B], consider the closed subset of maximizers where some fixed slot gives such a repeated value. It contains no proportional triple by the diagonal classification and simplicity. If nonempty, take a triple maximizing the overlap score in this compact subset. Choose a nonproportional pair. **Its** complementary slot has multiplicity at least two by the preceding argument. Both replacements in the diagonal reduction leave that slot fixed, hence stay in the subset, contradicting maximality of the score. Thus every maximizing triple has the asserted form.

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Lemma 5.7 and Theorem 5.5.
* Zhang and Cui, preceding papers in [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [B] [Balanced six-forms](https://github.com/DelicateNorman/pc-90157/blob/9945ebe1e380984680071d9d77803fde9769011d/balanced.pdf); [T] [Nearest overlap and weighted removal](https://github.com/DelicateNorman/pc-90157/blob/9945ebe1e380984680071d9d77803fde9769011d/twenty.pdf); [A] [Eight-form moment identities](https://github.com/DelicateNorman/pc-90157/blob/9945ebe1e380984680071d9d77803fde9769011d/sharp22.pdf). The proof uses the identities and methods of these papers, not a sharp bound in any other 24-orbital case.

This settles only the balanced triple in 24 orbitals. Other half-degrees and the general dimension problem are not covered by this argument.
