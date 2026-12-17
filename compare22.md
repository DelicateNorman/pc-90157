---
title: "An upper bound and a comparison for Yang pairing in 22 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · bounds, not the full sharp conjecture"
---

# Results

For positive half-degrees $a,b,c$ summing to $m$, let $F(a,b,c)$ denote the maximum of $|[XYZ]|^2$ over complex unit forms of degrees $2a,2b,2c$ on $\mathbb C^{2m}$. Use ordered determinants orthonormal, ordinary exterior multiplication and coefficient extraction at a unit volume vector. This is the binomial trace normalization of [Q]. Write $F_{335}=F(3,3,5)$ and similarly for the other triples in 22 orbitals.

We prove the following **unconditional** bounds:
$$
 \frac{224}{33}\le F_{335}<\frac{157}{20},\qquad
 \frac{245}{33}\le F_{344}\le\frac{325}{33},\qquad
 F_{245}\le\frac{221}{33},\qquad F_{236}\le\frac{680}{121}.
$$
The additional **comparison** is
$$
 F_{335}\ge(32/35)F_{344}
 \quad\Longrightarrow\quad F_{335}=224/33,\quad F_{344}=245/33 .
$$
Under the hypothesis every maximizing triple for $(3,3,5)$ is paired. Equivalently for the values, any strict violation for $(3,3,5)$ forces a strictly greater ratio to the predicted bound for $(3,4,4)$. We do not assert unconditional sharpness in 22 orbitals.

# Dimension reduction

For $c\ge2$ we have
$$
 F(a,b,c)\le F(a,b,c-1)
 \frac{\binom{2m-2a}2\binom{2m-2b}2}{\binom{2m}2\binom{2c}2}.
 \tag{1}
$$
Let $N=2m$ and take unit $X,Y$ as in the definition. Write $X_{\bar i}$ for projection onto determinants avoiding orbital $i$, and $X_{\bar i\bar j}$ for avoidance of both. In an orthonormal basis make $\|X_{\bar i}\|^2$ constant, equal to $(N-2a)/N$. Indeed this is one minus the diagonal of the one-body reduction, so apply the normalized Fourier matrix to an eigenbasis. For each $i$ separately choose a basis $j$ of its orthogonal complement making $\|X_{\bar i\bar j}\|^2$ constant at $(N-2a-1)\|X_{\bar i}\|^2/(N-1)$ by the same argument on $X_{\bar i}$. There is no requirement that the bases for different $i$ agree.

Projection onto the exterior algebra of an orbital subspace preserves products. Thus
$$
 \|(XY)_{\bar i\bar j}\|^2\le F(a,b,c-1)
 \|X_{\bar i\bar j}\|^2\|Y_{\bar i\bar j}\|^2 .
$$
Sum over the indicated $j$ and then $i$. For any $k$-form $W$ this double sum of squared projected norms is $(N-k)(N-k-1)\|W\|^2$ by counting first on $i^\perp$ and then on the original space. Pulling out the constant first factor on the right proves (1); maximizing over a third complementary form simply takes the norm.

Apply (1) to $(3,3,5),(3,4,4),(2,4,5),(2,3,6)$, with previous values $35/6,35/6,5,14/3$ respectively, proved in the twenty-orbital notes below. This gives upper bounds $800/99,325/33,221/33,680/121$. We will improve the first using the second.

# Two applications of the moment bound

There are two settings for the argument, each giving $F=F_{335}\ge H$ and $F_{344}\le L F$:
$$
 \begin{array}{c|cc|l}
 & H & L &\text{assumption}\\\hline
 0 &224/33 & 35/32 & F_{335}\ge(32/35)F_{344}\\
 1 &157/20 & (325/33)/(157/20) & F_{335}\ge157/20.
 \end{array}
$$
In setting 0 we use the paired trial value. In setting 1 we use (1), and the goal is a contradiction.

## Reduction to moments

For the next reduction we specialize the argument of [the twenty-orbital companion](https://github.com/DelicateNorman/pc-90157/blob/efbcf0e9f71f2dffe5ccfd1e0ad55c4058d89407/twenty.pdf) to 11 pairs. We give the changes and verification details. Put $F=F_{335}$, $F_0=224/33$, and choose any maximizing diagonal triple $X,X,Z$ (degrees $6,6,10$), whose existence follows by polarization of the two six-forms. Use the companion's definitions: $L_g$ multiplies by $g$, $R_j(X)=X_j X_j^*$ with split matrix $(X_j)_{I,J}=\langle e_I e_J,X\rangle$ on increasing $j$-subsets against $(6-j)$-subsets. Write $\rho_X=R_1(X)$ and similarly for $Z$. Then $2\rho_X+\rho_Z=I$ by orbital variation, and $X^2$ is proportional to the signed conjugate complement of $Z$. The normalized equal pairing powers give $F\ge F_0$ and $F_{344}\ge245/33$ by counting.

Write $P$ for the squared overlap with the nearest paired three-pair power. In the nearest-pair argument the same sign on level one holds: its positive real tangent dimension is $\binom{22}2-1=230$ since $\dim SU(22)=483$ and the stabilizer dimension is $121+132$. The fixed-slot ratios are $R_{33,1}=3/8$, $R_{33,2}=3/28$, $R_{35,1}^2=5/16$ and $R_{35,2}^2=1/14$. As in (3) of the companion, let $w$ denote the fraction of squared nonconstant mass at level one and $Q$ the absolute overlap of $Z$ with the corresponding paired five-pair power. If $1/4\le P<1$, the single-slot stationarity equations require
$$
 Q\le |P-3w(1-P)/8|+3(1-w)(1-P)/28,\qquad
 P(1-Q)\le r(1-P)(1+Q),\quad r=(1-w)/14+5w/16 .
$$
For nonnegative signed argument the two bounds contradict $(1-c)(1-r)-4r(1+c)=3(729(w-1)^2+343)/6272>0$ with $c=3/28-27w/56$. Otherwise $Q\le1/32$ and the second inequality fails by at least $1/2048$. Therefore $P=1$ or $P<1/4$.

Assume $P<1/4$. For $R_j=R_j(X)$ as in the companion put $p=\operatorname{Tr}R_2^2$, $q=\operatorname{Tr}R_3^2$ and $v=\operatorname{Tr}\rho_X^2-18/11\ge0$. Then
$$
 F=2-2(18/11+v)+2p-q,\qquad
 q\ge400/1540+(100/190)v+(16/18)(p-225/231-25v/20).
$$
These follow from the same split and contraction arguments (4)–(5): the lift factors in degrees one and two are $20,18$, and the squared factor for the divided double lift of a traceless degree-one operator is $\binom{20}2=190$. Hence $p\ge p_0+(121/95)v$ where $p_0=369/55+(9/10)(H-F_0)$.

For each vector of an orthonormal eigenbasis $g$ of $R_2$ let $u$ be its eigenvalue, $t=\operatorname{Tr}(\rho_g\rho_X)$, $d=\|gZ\|^2$. As in (6) and (7), with $f=(u-d/5)^2/d$ (zero if $u=d=0$),
$$
 \sum u=15,\quad \sum d=66,\quad \sum u^2=p,\quad \sum(t-6/11)=0,\quad \sum u(t-6/11)=5v,
$$
$$
 F\sum f\le9-72/11-4v+p-9F/25.
$$
Indeed $d=0$ forces $u=0$ by $\sqrt F u\le\sqrt d\|(L_g^*X)X\|$, and the sum of the squared norms on the right before the $\sqrt d$ weight is $15-10\operatorname{Tr}\rho_X^2+7p-3q$.

The directional inequalities now read
$$
 0\le u\le27/11,\quad 2t-1\le d\le6-5t,\quad
 d\le L-1+(2-L)t+Lu,\qquad
 u+d\le135/(16u)+3t/2\quad(u>0).
$$
The first is Yang's two-particle theorem. Write $z=\|L_g^*Z\|^2$, so $d=2t-1+z$. In the adapted basis the output of removal from $Z$ touches at least four pairs, allowing at most seven removed pairs as before; hence $z\le7(1-t)$. The only use of the bound on the other cut is
$$
 Fz=\|X(gX)\|^2\le F_{344}(1-t+u)\le L F(1-t+u).
$$
For $g$ with nonnegative canonical coefficients summing to $S$, the paired lowering factors in the new dimension give $uS^2\le16+11P\le75/4$. The weighted removal estimate (10) of the companion on $X$ and $Z$ still gives $u+d\le9S^2/20+3t/2$, as required.

# The number of large eigenvalues

Set $\theta=1$ in setting 0, $\theta=7/5$ in setting 1. Let $n$ be the number of eigenvalues $u\ge\theta$ counted with multiplicity. Use row $j=1$ when $n\le1$ and row $j=2$ when $n\ge2$. The coefficients $(a,b,c,h,k,r,e)$ are the last seven entries in the indicated row **divided by $10^6$**:
$$
\begin{array}{cc|rrrrrrr}
 \text{setting}&j& a&b&c&h&k&r&e\\\hline
0&1&640&-99600&9470&15090&160700&316000&-399000\\
0&2&420&-57330&5250&11490&127000&183700&90200\\
1&1&540&-86100&8640&13400&122300&223000&-152000\\
1&2&360&-58500&6270&9000&80200&140900&120600
\end{array}
$$
Here the letters denote only scalar coefficients, not half-degrees.

The scalar verification below gives, in each row,
$$
 f\ge a+bu+cd+(h-ku)(t-6/11)+r u^2+e\,{\bf1}_{u\ge\theta}.
$$
In summing, $ne\ge je$ by the sign of $e$. Subtract the upper bound $(9-72/11-4v+p)/H-9/25$ for $\sum f$ from this summed right side. By $r>1/H$ and the lower bound on $p$ the difference is at least $A_0+B_0v$ with
$$
 \begin{aligned}
 A_0&=231a+15b+66c+rp_0+je-(9-72/11+p_0)/H+9/25,\\
 B_0&=(121/95)(r-1/H)-5k+4/H .
 \end{aligned}
$$
All four rows have $A_0>6/1000$ and $B_0>6/10000$. This contradicts $v\ge0$.

We must have $P=1$, implying $F=F_0$ with the complementary paired $Z$ by the $Z$ norming equation. This is impossible in setting 1 and proves $F<157/20$ unconditionally. In setting 0, for any maximizing triple, polarization still gives such a $Z$ at a diagonal maximizer. With $Z$ fixed its top bilinear singular value is simple by the paired-level calculation (first relative factor $3/8$). Thus every maximizing $(3,3,5)$ triple is paired. The comparison hypothesis and the trial state force the other value $F_{344}=245/33$, without concluding uniqueness there.

# Scalar verification

If $d=u=0$ use $t\le1/2$ and $a-h/22<0$. Otherwise put $w=ku-h$ and $V=a+(2/5+b)u+ru^2+e\,{\bf1}_{u\ge\theta}$. The gap in the scalar certificate is
$$
 u^2/d+(1/25-c)d-V+w(t-6/11).
$$
Set $(l_-,l_+)=(2.0734,2.0735)$ in setting 0 and $(1.9736,1.9737)$ in setting 1, exact terminating decimals. A lower bound for the gap is $u^2/d+A d-B$ as follows:

* $0\le u\le h/k$: use $t\le(d+1)/2$, $A=1/25-c+w/2$, $B=V+w/22$.
* $h/k\le u\le l_+$: use $t\ge(d-Lu-L+1)/(2-L)$, $A=1/25-c+w/(2-L)$, $B=V+w(6/11+(Lu+L-1)/(2-L))$.
* $l_-\le u\le27/11$: use $t\ge2(d+u-135/(16u))/3$, $A=1/25-c+2w/3$, $B=V+w(6/11-2u/3+45/(8u))$.

All $A$ are positive. Put $\delta=j/10000$ in setting 0 and $\delta=(3-j)/10000$ in setting 1. Up to $u=\delta$ we have $-B>0$. From there to $1/2$ use $4u^2 A-B^2>0$ and AM–GM. Above $1/2$ in the second and third ranges respectively, combine the lower bounds on $t$ with $d\le6-5t$ to obtain $d\le D$, where
$$
 D=1+\frac{5L}{7-L}u\quad\text{or}\quad D=(18-10u+675/(8u))/13.
$$
Here $u^2-AD^2>0$ and $u^2+AD^2-BD>0$. Thus $u^2/d+Ad$ is decreasing up to $D$ and exceeds $B$ there.

For a direct check of the polynomial signs, multiply both third-range expressions by $u^2$ to clear denominators. In the second range above $1/2$ split at $\theta$, using each indicator value on its own closed interval. For $4u^2 A-B^2$ insert the cuts
$$
 1/100,1/50,1/40,1/20\quad\text{below }h/k;\qquad
 7/50,3/20,4/25,1/5,3/10\quad\text{above }h/k .
$$
On each resulting interval $[l,b']$, for each polynomial $G$ asserted positive, all coefficients of
$$
 (1+s)^{\deg G}G((l+b's)/(1+s))
$$
are strictly positive. This suffices including endpoints (the leading coefficient tests $b'$). These are degree at most five. The accompanying compare22.py checks this by rational interpolation as in scalar.py: 86 coefficients per row. The bounds do not depend on a floating-point optimization.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). See Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 (in the six-fermion case multiply by $\binom62$ for our trace), Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, preceding papers in the same [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). We use [two six-forms](https://github.com/DelicateNorman/pc-90157/blob/efbcf0e9f71f2dffe5ccfd1e0ad55c4058d89407/twenty.pdf) for the paired levels and contraction arguments, and as input to (1) along with [two eight-forms](https://github.com/DelicateNorman/pc-90157/blob/efbcf0e9f71f2dffe5ccfd1e0ad55c4058d89407/equal8.pdf) and [the mixed twenty-orbital case](https://github.com/DelicateNorman/pc-90157/blob/efbcf0e9f71f2dffe5ccfd1e0ad55c4058d89407/mixed20.pdf). The present comparison is a reduction between open cuts, not a claim that its hypothesis must hold.
