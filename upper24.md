---
title: "A one-orbital projection bound and a six-particle estimate in 24 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · upper bound, not sharpness"
---

# Result

Use ordinary exterior multiplication, increasing determinants orthonormal, inner product linear in the second entry, and brackets for the coefficient of a unit volume vector. Write $F_{abc}$ for the maximum of $|[XYZ]|^2$ over complex unit forms of degrees $2a,2b,2c$ in $\mathbb C^{2m}$ with $m=a+b+c$. There are no pairing restrictions. For $(a,b,c)=(3,3,6)$ we prove
$$
 \frac{84}{11}\le F_{336}<\frac{103}{12}.
 \tag{1}
$$
These are bounds on the maximum possible largest eigenvalue for six of twelve and six of eighteen fermions in 24 orbitals, of traces $924,18564$ respectively, by signed conjugate complementation as in [Q]. The lower bound is the paired trial value $\binom63\binom93/\binom{12}3$. The dimension recurrence [C, (1)] alone gives $F_{336}\le24276/2783$ using $F_{335}=224/33$ from [A]. We do not prove the trial value is optimal.

The additional ingredient is to keep one orbital fixed in the projection argument. This controls every orbital occupation at a putative large maximum. We then transfer the control to individual two-particle eigenvectors.

# Projection with one prescribed orbital

For a form $W$ let $R_j(W)=W_j W_j^*$ where $(W_j)_{I,J}=\langle e_I e_J,W\rangle$ on increasing subsets with $|I|=j, |J|=\deg W-j$. Set $\rho_W=R_1(W)$ and $L_g W=gW$. Then $\langle g,R_j(W)g\rangle=\|L_g^* W\|^2$ for a $j$-form $g$.

Let $N=2m$, $c\ge2$, and take **any** maximizing triple for $F_{abc}$. For any unit orbital $i$ denote its occupations in $X,Y,Z$ by $n_X,n_Y,n_Z$. Then
$$
 (2c-1)F_{abc}\, n_Z
 \le F_{a,b,c-1}\frac{(N-2a-1)(N-2b-1)}{N-1}(1-n_X)(1-n_Y).
 \tag{2}
$$
Indeed the product $XY$ is proportional to the signed conjugate complement of $Z$, so its squared norm after projection away from $i$ is $F_{abc} n_Z$. In $i^\perp$ choose an orthonormal basis $j$ making the squared norms of $X_{\bar i\bar j}$, the projections away from both orbitals, constant. This is possible by applying a normalized Fourier matrix to an orbital eigenbasis of $\rho_{X_{\bar i}}$. The constant is $(N-2a-1)(1-n_X)/(N-1)$ by counting absent orbitals. Projection preserves products, hence
$$
 \|(XY)_{\bar i\bar j}\|^2
 \le F_{a,b,c-1}\|X_{\bar i\bar j}\|^2\|Y_{\bar i\bar j}\|^2.
$$
Sum over $j$, counting the $2c-1$ absent orbitals on the left and $N-2b-1$ for the last factor on the right. This proves (2).

A second fact used below is
$$
 u\rho_g\le\rho_X
 \tag{3}
$$
for any unit form $X$ of even degree at least two, any unit eigenvector $g$ of $R_2(X)$ and its eigenvalue $u$. For $u>0$ let $h=L_g^*X/\sqrt u$. It has norm one and $L_h^*X=\sqrt u g$ by the split eigenvector equation. For orbital removal $\iota_i=L_i^*$,
$\sqrt u\|\iota_i g\|=\|L_h^*\iota_i X\|\le\|\iota_i X\|$
since multiplication by $h$ on one-forms has norm at most one. This proves (3), including the trivial $u=0$ case.

In particular, for $u>0$, if $\rho_X\ge b_0 I$ and $\deg X=2a$, then
$$
 \operatorname{Tr}(\rho_g\rho_X)\le 2b_0+
 \frac{(2a-Nb_0)(a-(N/2-1)b_0)}{u} .
$$
Indeed the largest occupation of a two-form occurs at least twice by [R, Lemma 5.7]. Summing (3) on these two orbitals and using $b_0$ on the remaining $N-2$ gives $u\|\rho_g\|_{\rm op}\le a-(N/2-1)b_0$. Apply this estimate against $\rho_X-b_0 I$ of trace $2a-Nb_0$.

# Reduction at a hypothetical maximum

Take $F=F_{336}\ge H=103/12$. By polarization of the two six-forms we can take a diagonal maximizer $X,X,Z$; indeed $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram identity permit this for fixed $Z$. Phase so $[X^2Z]=\lambda=\sqrt F$. With this triple fixed, each slot functional is $\lambda$ times inner product against its maximizing form by Cauchy–Schwarz. In particular $F=\|X^2\|^2$ and $2\rho_X+\rho_Z=I$, by counting occupation of each orbital once in the volume.

For any occupation $n$ of $X$, (2) now reads
$$
 H(1-2n)\le F(1-2n)\le
 \frac{224}{33}\frac{17^2}{23\cdot11}(1-n)^2 .
$$
Thus $n>4/17$: the ratio $(1-2n)/(1-n)^2$ decreases on $[0,1/2]$, and at $4/17$ the first expression exceeds the last by $5633/567732$.

Write $R_j=R_j(X)$. In an orthonormal eigenbasis $g$ of $R_2$ set
$$
 u=\|L_g^*X\|^2,\qquad t=\operatorname{Tr}(\rho_g\rho_X),\qquad
 d=\|gZ\|^2=2t-1+z,\qquad z=\|L_g^*Z\|^2
$$
by the split formula [A, (1)]. For $u>0$ we have
$$
 t\le T(u)=8/17+42/(289u).
 \tag{4}
$$
This is the preceding corollary of (3) with $N=24,a=3,b_0=4/17$. In the adapted paired coordinates of $g$ write its nonnegative coefficients as $r_i$, $\sum r_i^2=1$ [R].

# Directional and moment bounds

We give the specializations of [T, (2)–(10)] and [C] needed here. We will use
$$
 0\le u\le5/2,\qquad
 2t-1\le d,\qquad d\le L-1+(2-L)t+Lu,\qquad
 d\le t+\frac{21}{4u}\quad(u>0)
 \tag{5}
$$
with $L=(8330/759)/H=33320/26059$. The bound on $u$ is Yang's theorem [R] for two of six at trace 15. By [C, (1)] and $F_{344}=245/33$ from [A],
$$
 F_{345}\le\frac{245}{33}\frac{\binom{18}2\binom{16}2}{\binom{24}2\binom{10}2}
 =8330/759 .
$$
Test the $Z$ functional on $gW$ for unit ten-forms $W$. This gives $Fz=\|X(gX)\|^2\le F_{345}(1-t+u)$, proving the transfer bound.

For the last estimate of (5), let $P$ be the largest squared overlap of $X$ with a normalized paired power $P_3$, where $P_j=\omega^j/(j!\sqrt{\binom{12}j})$ for the equal-weight sum $\omega$ of the twelve orbital pairs of any orthonormal basis. We need $P<1/4$.

Suppose otherwise. $P=1$ is impossible by $F>84/11$. In a nearest basis take $Q=|\langle P_6,Z\rangle|$, and let $w$ denote the fraction of the squared nonconstant part of $X$ in level one of the paired decomposition. We recall the details from [T] and [B]. In degree $2i$ the level $l$ consists of the isometric images
$$
 p\longmapsto \frac{\omega^{i-l}p}{(i-l)!\sqrt{\binom{12-2l}{i-l}}},
 \qquad L_\omega^*p=0,\quad \deg p=2l,\quad 0\le l\le\min(i,12-i).
$$
The commutator $[L_\omega^*,L_\omega]=12-\deg$ gives the decomposition by successive lowering. Holding one slot paired, the bilinear form on the other half-degrees $i,j$ divided by $\sqrt{84/11}$ vanishes between unequal levels and on equal levels is
$$
 R_{ij,l}\left[pq\,\frac{\omega^{12-2l}}{(12-2l)!}\right],\qquad
 R_{ij,l}^2=\prod_{s=0}^{l-1}\frac{(i-s)(j-s)}{(12-i-s)(12-j-s)}
$$
by substitution, with positive factors and volume oriented to the basis. The bracket is unitary symmetric by the isometry to the top of the primitive string. When $X$ is rephased to have positive paired coefficient, its level-one bracket with itself is minus that component's squared norm: the positive real eigenspace for the primitive two-form bracket is tangent to the $SU(24)$ orbit of $\omega$, and the nearest-point condition gives real orthogonality to it. This is the tangent calculation of [B] in the same dimension; changing $P_4$ there to $P_3$ only changes the positive scalar multiplying the level-one map on differentiation.

Test the $Z$ and $X$ slots on $P_6,P_3$. The first two relative factors for $(3,3)$ are $1/3,1/12$, and the first two **squared** factors for $(3,6)$ are $1/3,1/12$; later factors are smaller. As $P-w(1-P)/3\ge0$ and $\lambda>\sqrt{84/11}$, the sign just described and Cauchy–Schwarz give
$$
 Q\le P+c(1-P),\qquad \sqrt P<\sqrt P Q+\sqrt{r(1-P)(1-Q^2)},
 \quad c=(1-5w)/12,\quad r=(1+3w)/12 .
$$
Thus $Q<1$ and $P(1-Q)<r(1-P)(1+Q)$, requiring $P(1-c)(1-r)<r(1+c)$. This is impossible since
$$
 (1-c)(1-r)-4r(1+c)=(1-w)(23-15w)/48\ge0.
$$
Strictness matters at $w=1$.

Return to the adapted coordinates of each $g$, and put $S=\sum_i r_i$. In this basis, removal of $\omega/\sqrt{12}$ from $X$ has squared norm at least $u S^2/12$ by retaining the eigenvector $g$. The squared lowering factors on level $l$ are $(3-l)(10-l)/12$. The top weight is at most $P$, so $u S^2\le18+12P\le21$. On a determinant sampled according to the squared coefficients of $Z$ let $W,V$ be the sums of $r_i,r_i^2$ over its whole pairs. Weighted Cauchy–Schwarz [T, (10)] gives
$$
 z\le\mathbb E[(S-W)W+V]\le S^2/4+1-t .
$$
Indeed after removing a whole pair $i$ the sum of eligible weights in the output is at most $S-W+r_i$, and $\mathbb E V\le\operatorname{Tr}(\rho_g\rho_Z)/2=1-t$ by joint versus individual occupations. This proves (5).

Write $p=\operatorname{Tr}R_2^2$, $q=\operatorname{Tr}R_3^2$, $v=\operatorname{Tr}\rho_X^2-3/2\ge0$. The split formula [A, (1)] and equality of opposite purities by signed transposition give
$$
 F=2-2(3/2+v)+2p-q,\qquad
 q\ge\frac{400}{2024}+\frac{100}{231}v+
 \frac{16}{20}\left(p-\frac{225}{276}-\frac{25}{22}v\right).
$$
For the inequality, let $C$ remove a common orbital on both sides of an operator, $C(A)=\sum_i\iota_i A\iota_i^*$, and $D=C^*$ in the Hilbert–Schmidt product. As in [B], $CD-DC=24-2j$ on degree $j$ and $C(R_j)=(7-j)R_{j-1}$. For $A_1=\rho_X-I/4$ the orthogonal decompositions are
$$
 R_2=\frac{15}{276}I+\frac5{22}DA_1+A_2,\qquad
 R_3=\frac{20}{2024}I+\frac{10}{231}D^2 A_1/2+\frac4{20}D A_2+A_3 .
$$
Applying $C$ verifies $C A_i=0$. Moving the lifts across the inner product gives squared norms of $DA_1,D^2 A_1/2,DA_2$ equal to $22v,231v,20\|A_2\|_{\rm HS}^2$. Drop $\|A_3\|_{\rm HS}^2$ to obtain the inequality. Hence
$$
 p\ge p_0+C_0 v,\qquad p_0=6025/792,\quad C_0=80/63
 \tag{6}
$$
using $F\ge H$.

Summing over the eigenbasis gives
$$
 \sum u=15,\quad\sum d=66,\quad\sum u^2=p,\quad
 \sum(t-1/2)=0,\quad\sum u(t-1/2)=5v.
$$
These follow by counting removed or inserted index pairs and taking traces of the sum of the two orbital actions of $\rho_X$ against $I$ and $R_2$; for the last identity each occupied orbital has five partners.

Put $h_g=L_g^*X$. By the $X$ functional, $\lambda u=|[(gZ)(h_g X)]|\le\sqrt d\|h_g X\|$, so $d=0$ forces $u=0$. By [A, (2)] the sum of $R_j(h_g)$ is $\binom{6-j}2 R_j$ for $0\le j\le4$. Expanding by the split formula gives
$$
 F\sum u^2/d\le\sum\|h_g X\|^2
 =15-10(3/2+v)+7p-3q=3-4v+p+3F .
$$
With $f=(u-d/5)^2/d$, interpreting both quotients as zero at the origin, we conclude
$$
 \sum f\le(3-4v+p)/H-9/25 .
 \tag{7}
$$
Indeed $F(\sum f+9/25)\le3-4v+p$.

# Contradiction and arithmetic certificate

As in [C] we split by an integer count. Let $n$ count the eigenvalues $u\ge4/3$ with multiplicity. Use row $j=1$ if $n\le1$, row $j=2$ if $n\ge2$, with coefficients **divided by one million**:
$$
 \begin{array}{c|rrrrrr}
 j&b&c&h&k&r&e\\\hline
 1&-102958&12413&11053&113710&237158&-195530\\
 2&-64567&8205&7329&71551&135988&134601
 \end{array}
$$
The scalar check below proves
$$
 f\ge bu+cd+(h-ku)(t-1/2)+ru^2+e\,{\bf1}_{u\ge4/3}.
 \tag{8}
$$
On summing, $ne\ge je$ in either row. Subtract the upper bound (7). As $r>1/H$, (6) gives a difference at least $\Delta+\delta v$ where
$$
 \begin{aligned}
 \Delta&=15b+66c+je+rp_0-(3+p_0)/H+9/25,\\
 \delta&=C_0(r-1/H)+4/H-5k .
 \end{aligned}
$$
Both rows have $\Delta>9/10000$, $\delta>1/20$. This contradiction proves (1).

Here are details of the scalar verification using (4)–(5). For $u=d=0$, $t\le1/2$ suffices. For $d>0$ set
$$
 w=ku-h,\qquad U=h/k,\qquad V=(2/5+b)u+ru^2+e\,{\bf1}_{u\ge4/3}.
$$
The gap in (8) is $u^2/d+(1/25-c)d-V+w(t-1/2)$. Use $t\le(d+1)/2$ for $w\le0$; otherwise bound $t$ from below by the respective rearrangements of (5). This gives a lower bound $u^2/d+A d-B$ with $A>0$:

$$
\begin{array}{c|c|c|c}
 &\text{range}& A & B\\\hline
 1 &[0,U] & 1/25-c+w/2 & V\\
 2 &[U,1.9773] & 1/25-c+w/(2-L) & V+wL(1+2u)/(2(2-L))\\
 3 &[1.9772,5/2] & 1/25-c+w & V+w(1/2+21/(4u)).
\end{array}
$$
All displayed decimals are exact. In range 1 check $4A-(2/5+b+ru)^2>0$. In range 2 up to $1/2$ check $4u^2 A-B^2>0$. By AM–GM these suffice, including $u=0$ by nonnegativity. Above $1/2$, (4) and (5) give $d\le D_*$ with
$$
 D_* = L-1+(2-L)T(u)+Lu\quad\text{in range 2},\qquad
 D_* = T(u)+21/(4u)\quad\text{in range 3}.
$$
Check that both $u^2-A D_*^2$ and $u^2+A D_*^2-BD_*$ are positive. Then $u^2/d+A d$ decreases up to $D_*$ and exceeds $B$ there.

For completeness, the following finite coefficient tests verify all the stated signs. Use the polynomial in range 1 on $[0,U]$. Split $[U,1/2]$ at
$$
 7/50,\ 3/20,\ 31/200,\ 4/25,\ 17/100,\ 9/50,\ 1/5,\ 3/10 .
$$
For both tests above $1/2$, clear denominators by multiplying by $u^2$. Split range 2 there at $4/3$, checking the two indicator values on their respective closed intervals. Either range works at the overlap from $1.9772$ to $1.9773$. For each resulting polynomial $G$ on $[a,b']$, expand
$$
 (1+s)^N G\big((a+b's)/(1+s)\big),
$$
with $N=2$ in range 1, $4$ for the second AM–GM test, and $5,4$ for the final tests in ranges 2 and 3 respectively. Every coefficient is positive (82 per row, checked by rational interpolation in verify336.py). This includes the endpoints since the constant and leading coefficients give $G(a),G(b')$.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, preceding papers in [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [T] [Two six-forms in twenty orbitals](https://github.com/DelicateNorman/pc-90157/blob/d4b98eb6ba60b36cafee8bd5e1474fb8c47ac698/twenty.pdf); [C] [Dimension recurrence and comparison](https://github.com/DelicateNorman/pc-90157/blob/d4b98eb6ba60b36cafee8bd5e1474fb8c47ac698/compare22.pdf); [A] [Sharp 22-orbital cases](https://github.com/DelicateNorman/pc-90157/blob/d4b98eb6ba60b36cafee8bd5e1474fb8c47ac698/sharp22.pdf); [B] [Balanced 24-orbital case](https://github.com/DelicateNorman/pc-90157/blob/d4b98eb6ba60b36cafee8bd5e1474fb8c47ac698/balanced24.pdf).

The auxiliary check336.py tests examples only. No numerical optimization or sampling is required for the proof.
