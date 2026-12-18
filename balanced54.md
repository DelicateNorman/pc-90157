---
title: "Sharp balanced Yang pairing in 54 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Let $k=9,\ p=2k=18,\ m=27,\ N=2m=54$. Work over the complex numbers with increasing determinants orthonormal, inner products linear in the second argument and ordinary exterior products. Brackets take the coefficient of unit volume. For arbitrary unit $p$-forms $X_1,X_2,X_3$ we prove
$$
 |[X_1 X_2 X_3]|^2\le f=\binom{18}9^2\bigg/\binom{27}9
   =661232/1311 .
$$
Equality holds exactly for copies of $\omega^9/(9!\sqrt{\binom{27}9})$ in one common orthonormal basis, with separate phases, where $\omega=\sum_{j=1}^{27}e_{2j-1}e_{2j}$.

This gives the sharp largest eigenvalue for eighteen of thirty-six fermions in 54 orbitals at trace $9075135300$ in [Q]. Indeed signed conjugate complementation of the third slot gives the state, and the other two inputs test its split matrix. The maximizing states are normalized powers $\omega^{18}$ up to basis change and phase. The paired value follows by counting ordered partitions of the 27 pairs.

The argument builds on the earlier balanced proofs [B, A]. The new step links two-index and three-index removal. A small error in a two-index estimate would limit the part of the three-particle reduction orthogonal to all lower lifts. We quantify that implication and use four small rational identities to rule out a nonpaired maximum.

# Setup

For a form $Y$ write $Y_i$ for its split with entries $\langle e_I e_J,Y\rangle$ at sizes $i,\deg Y-i$, and put $R_i(Y)=Y_iY_i^*$, $\rho_Y=R_1(Y)$. Write $L_g$ for exterior multiplication by $g$, $\iota_g=L_g^*$, and use the conjugate-linear star $*$ fixed by $[YZ]=\langle *Y,Z\rangle$ in complementary degrees.

Let $F$ be the maximum squared volume. We have $F\ge f$. As in [B, Diagonal maximum and Equality and all triples], it suffices to exclude a nonpaired diagonal maximizer. Briefly, choose a maximizing triple maximizing the sum of squared absolute pairwise overlaps. Write any nonproportional pair after rephasing as $\alpha U\pm\beta V$ for $U,V$ orthonormal, $\alpha,\beta>0$ and $\alpha^2+\beta^2=1$. Replacing the pair by two copies of either $U$ or $V$ preserves maximality by the triangle inequality on $\alpha^2 U^2-\beta^2 V^2$. The overlap sum increases on average with these squared weights. To infer all equality cases, repeat on the closed set of maximizing triples with a multiple largest singular value upon fixing some slot. Fixing the slot opposite a nonproportional pair has this multiplicity by symmetry and keeps it after either replacement. A paired diagonal triple has no such multiplicity by the relative factors below.

Suppose such a nonpaired unit $X$ exists, phased for $[X^3]=\sqrt F$. Norming and occupation in one orbital give
$$
 [X^2Y]=\sqrt F\langle X,Y\rangle,\qquad *(X^2)=\sqrt F X,\qquad \rho_X=aI,\quad a=1/3.
 \tag{1}
$$
Indeed the functional has norm $\sqrt F$, and testing on the part containing any given orbital counts one third of the volume. Write $R_i=R_i(X)$, $q_i=\operatorname{Tr} R_i^2$, $B=R_2$, and $u_1\ge u_2\ge\cdots$ for the eigenvalues of $B$. Thus
$$
 q_0=1,\quad q_1=6,\quad q_{p-i}=q_i,\qquad
 n=\binom N2=1431,\quad \sum u_i=t=\binom p2=153,\quad \sum u_i^2=q_2 .
$$
The reflection uses signed transposition of complementary splits.

# Upper estimates on four eigenvalues

We will use the following bounds under the hypothetical maximum:
$$
 u_1\le H=589/100,\quad u_1+u_2<L=204/25,\quad u_3<33/10,\quad u_4<3 .
 \tag{2}
$$

## Paired overlap and one eigenvector

We recall the estimates from [A, First eigenvalue and Occupation of an eigenvector], giving the dimension changes. The relative factors in the bilinear volume with one slot paired are $\binom{k}j/\binom{2k}j$ on the levels $\omega^{k-j}z$ with $\deg z=2j,\ \iota_\omega z=0$. This follows by the commutator $[\iota_\omega,L_\omega]=m-\deg$ and normalizing the divided powers on each string. The levels are orthogonal. The top is simple, and the first two subsequent factors are $1/2,4/17$.

At the largest absolute paired overlap $x_0$, choose the phase for a real nonnegative paired coefficient. The normalized bracket on the first nonconstant level evaluates to minus that level's squared norm $y$ on the repeated input. Indeed, as in [A], the tangent to the special unitary orbit fills the positive real eigenspace of the primitive two-form bracket $[z w\,\omega^{m-2}/(m-2)!]$. Twice differentiating the fixed top power and norm gives the positive sign; the tangent dimension is $N^2-1-(m^2+m(m+1))=\binom N2-1$. Nearest-point orthogonality gives the negative sign. Testing (1) at the paired power in modulus yields
$$
 x_0\le |x_0^2-y/2|+(4/17)(1-x_0^2-y).
$$
Since $x_0<1$, the two signs give $x_0\le4/13$ or $x_0\le(1-3x_0^2)/2$; in either case $x_0\le1/3$.

Take adapted coordinates [R, Lemma 5.7] for a top eigenvector of $B$ with nonnegative paired weights summing to $s$. At the equal two-form in this basis retain the top eigenvector in the spectral sum. The first two squared lowering factors $(k-j)(m-k-j+1)/m$ differ by one, so
$$
 u_1s^2\le m(19/3-1+1/9),\qquad u_1\le 2s^2/9+1/3 .
$$
For the latter, sample determinants by the squared coefficients of $X$. Write $W,V$ for the sums of weights and squared weights on whole pairs present. Weighted Cauchy–Schwarz at each output of removal gives $u_1\le\mathbb E[W(s-W)+V]$, since the eligible weight sum after removing pair $i$ is at most $s-W$ plus its weight. Apply (1) and concavity, using $\mathbb E W\le s/3,\ \mathbb E V\le1/3$. These estimates imply $u_1<H$.

For any unit eigenvector $g$ with eigenvalue $u\ge1/2$, (3) of [A] gives
$$
 \rho_g\preceq G(u)I,\qquad G(u)=\frac{u+a}{(9/2)u^2-u+1/2}.
 \tag{3}
$$
To check the extended range, write $g=rP+v$ at one adapted pair, $r\ge0$, and set $Z=\iota_P X$ and $Y$ the part avoiding this pair. Put $z=\|Z\|^2\le a$. The eigenvector equation gives $(u-z)r=\langle Y,vZ\rangle$ and $u^2r^2\le a(u-\|\iota_v Z\|^2)$ by the empty and occupied parts of $\iota_g X$. Now $\|Y\|^2\le2a$ and $\|vZ\|^2\le (1-r^2)a+\|\iota_v Z\|^2$ by the split identity [B, (3)]. As $u\ge a$, this gives $3u^2r^2\le u-(u-a)^2r^2/(2a)+a(1-r^2)$, proving (3). The function $G$ is decreasing and convex from $1/2$ onwards by differentiation.

## Two, three and four directions

For each row take orthonormal eigenvectors $g_i$ for the first $D$ eigenvalues and suppose the indicated condition holds:
$$
\begin{array}{c|c|c|c}
 D&\text{condition}& e & y_1\\\hline
 2& u_1+u_2\ge L &163/1000&204/25\\
 3& u_3\ge33/10 &237/1000&99/10\\
 4& u_4\ge3 &352/1000&12
\end{array}
$$
Then $\sum_{i=1}^D u_i\ge y_1$ and $E=\sum_{i=1}^D\rho_{g_i}\preceq eI$. For $D=2$ use $G(H)+G(L-H)<e$ by monotonicity and convexity, and for the other rows $D G(y_1/D)<e$.

Here is the extension of the removal argument [A] with the dependence on $D$. Write $A_i=\iota_{g_i}$, let $G_i$ be the skew coefficient matrix of $g_i$, and put $\Gamma(K)=\sum K_{ij} L_{e_i}\iota_{e_j}$. For any $d$-form $Y$, $d=p,p-1$, use all ordered words $I$ of length $s$ in the $D$ directions, including the empty word at zero. Set
$$
 Y_I=A_{i_1}\cdots A_{i_s}Y,\qquad
 T_s=\sum_{|I|=s}\|Y_I\|^2,\qquad
 E_s=\sum_{|I|=s}\langle Y_I,\Gamma(E)Y_I\rangle .
$$
Since $[A_i,A_j^*]=\delta_{ij}I-\Gamma(G_jG_i^*)$ by anticommutation, applying Cauchy–Schwarz with $\sum_i A_i^*A_i$ at word length $s-1$ gives
$$
 T_s^2\le T_{s-1}(T_s+T_{s+1}-D_s),\qquad
 D_s=\sum_{|I|=s-1}\sum_{i,j}\langle A_iY_I,\Gamma(G_jG_i^*)A_j Y_I\rangle.
$$
Take $\xi$ uniform on the complex unit sphere in dimension $D$, $g=\sum_i \xi_i g_i$, $A=\iota_g$. With $(D)_j=D(D+1)\cdots(D+j-1)$,
$$
 \mathbb E\|A^{s+1}Y\|^2=\frac{(s+1)!}{(D)_{s+1}}T_{s+1},\quad
 \mathbb E\langle A^sY,\Gamma(\rho_g)A^sY\rangle
 =\frac{s!}{(D)_{s+1}}(E_s+sD_s).
$$
Indeed the moment with $j$ coordinates and $j$ conjugates is the sum of matching deltas divided by $(D)_j$, by integrating the independent phases and uniform simplex of squared moduli (equivalently normalize independent circular complex Gaussians). The two marked coordinates of $\rho_g$ are matched together in $s!$ terms, and to the words in $s\cdot s!$ terms, using commutation of removals of degree two.

For $Z=A^s Y$ the estimate $\|AZ\|^2\le(\ell_s/2)\langle Z,\Gamma(\rho_g)Z\rangle$ holds with $\ell_s=m-\lceil d/2\rceil+s+1$. Use paired coordinates: each output leaves at most $\ell_s$ eligible pairs, and each whole pair on an input is counted twice in the one-body expression. Apply Cauchy–Schwarz, with degree below two trivial. Consequently, for $1\le s\le\lfloor d/2\rfloor$,
$$
 T_s^2\le T_{s-1}\big(T_s+c_{d,s}T_{s+1}+E_s/s\big),\qquad
 c_{d,s}=1-\frac{2(s+1)}{s\ell_s}>0 .
$$
In particular $s+1$ in the numerator is independent of $D$.

From $E_s\le (d-2s)eT_s$ obtain $T_s\le B_{d,s} T_{s-1}$ by backward induction, starting just beyond the last step with zero:
$$
 B_{d,\lfloor d/2\rfloor+1}=0,\qquad B_{d,s}=1+c_{d,s}B_{d,s+1}+(d-2s)e/s .
$$
If $T_s=0$ the bound is automatic. For $Y=X$ use $E=\sum v_j v_j^*$, so $E_s=\sum_j T_s(\iota_{v_j}X)$ by commutation. Since $\sum_j\|\iota_{v_j}X\|^2=2Da$, the odd-degree bounds give $E_s\le 2Da\prod_{i=1}^s B_{p-1,i}$. Thus $T_s/T_{s-1}\ge y_s$ for $s=1,\ldots,6$ by forward induction:
$$
 y_{s+1}=\left(y_s-1-\frac{2Da\prod_{i=1}^s B_{p-1,i}}{s\prod_{i=1}^s y_i}\right)/c_{p,s}.
$$
Here are the floors after multiplication by 1000:
$$
\begin{array}{c|rrrrrr|r}
 D&y_1&y_2&y_3&y_4&y_5&y_6&B_{p,6}\\\hline
 2&8160&7091&6243&5441&4638&3813&3772\\
 3&9900&8351&7332&6498&5753&5048&3900\\
 4&12000&9886&8627&7724&7023&6436&4098
\end{array}
$$
All denominators used are positive and $y_6>B_{p,6}$, proving (2) by contradiction.

# Linear quantities and sign certificates

Use the same lifts $\mathcal C,\mathcal D$ as in [B]. They act also between unequal exterior degrees:
$$
 \mathcal C V=\sum_i\iota_{e_i} V L_{e_i},\qquad
 \mathcal D V=\sum_i L_{e_i} V \iota_{e_i}.
$$
These are Hilbert–Schmidt adjoints; $[\mathcal C,\mathcal D]=N-d_1-d_2$ at output and input degrees $d_1,d_2$, by anticommutation. We collect the linear expressions needed:
$$
 S_s=\sum_{i=0}^{p-s}(-1)^i\binom{p-i}s q_i,\qquad
 \theta_i=q_i-\sum_{j<i}\frac{\binom{p-j}{i-j}^2}{\binom{N-2j}{i-j}}\theta_j .
$$
For even $s=0,2,\ldots,p$, recover $\lambda_s$ successively from
$$
 S_s=\sum_{j=0,2,\ldots,s}\binom{p-j}{p-s}\binom{2p-j-s}{p-s}\lambda_j,\qquad
 Z_j=\binom{2p-2j}{p-j}\lambda_j.
$$
Then $F=S_0$, $\theta_i,Z_j\ge0$, and $S_s=\sum_{|I|=s}\|(\iota_{e_I}X)X\|^2$ over increasing subsets. The arguments of [A, (9), (12)] use no dimension restriction here. To recall them:

* The split identity $\|Y Z\|^2=\sum_i(-1)^i\operatorname{Tr}(R_i(Y)R_i(Z))$ and counting choices of $s$ removed indices give $S_s$. The two-copy map $\sum_i L_{e_i}\otimes\iota_{e_i}$ moves one index; its commutator with its adjoint in lowering-raising order is second minus first degree. Split $X\otimes X$ at $(p,p)$ into orthogonal strings starting at $(j,2p-j)$ in the lowering kernel. Their squared weights are $\lambda_j$. Applying the divided raise of order $p-s$ gives total squared norm $S_s$, with the displayed binomial factors by the commutator. Initially both parities are allowed; alternating inversion gives $q_p=\sum(-1)^j\lambda_j=1=\sum\lambda_j$, removing the odd terms.
* $\theta_i$ is the squared norm of the component of $R_i$ in $\ker\mathcal C$. The divided lift of order $i-j$ of a kernel vector in degree $j$ multiplies squared norm by $\binom{N-2j}{i-j}$, and the divided contraction of $R_i$ gives $\binom{p-j}{i-j}R_j$. This gives the recursion by projection [B, (7)].

Set
$$
 h=1/10,\quad \alpha=a^2/(h+a)^2,\quad l=L-3,\quad r=11/2,\quad J=\frac{t^2}{t+na}.
$$
For $l\le z\le H$ put
$$
\begin{aligned}
 W(z)&=q_2-2ht+nh^2-(z-h)^2,\\
 T(z)&=(1-\alpha)t-\alpha h^2 n/a+\alpha\left(\frac{W(z)}{L-z+a}+\frac{(z-h)^2}{z+a}\right),\\
 R(z)&=\frac{S_2-J(F-f)}{f}-T(z).
\end{aligned}
$$
Use the constants
$$
\begin{aligned}
 d(y)&=\frac{a}{(h+a)(y+a)},\quad d_0=d(H),\quad d_1=d(L-H),\quad \delta=3/5,\\
 \beta&=3/2+3\big(h/(h+a)-h d_1\big),\qquad
 P=\frac{66}{4d_0},\qquad K=\frac{18(34/50)^2}{4\delta},\\
 A_0&=G(r)(H-h)^4 d_0^2,\\
 A_1&=G(r)(H-h)^2(d_0^2+d_1^2)+22 d_1^2 G(L-H).
\end{aligned}
$$

The following four expressions are **strictly positive**:
$$
\begin{aligned}
 &-R(l),\qquad -R(r),\qquad (27/500)(337/5-q_2)-R(H),\\
 &(\beta-\delta)\theta_3-P R(H)-K(A_0+A_1 W(r)).
\end{aligned}
 \tag{4}
$$
Here is a rational certificate. Expand each expression on the ordered list
$$
 1,\quad F-f,\quad\theta_9,\quad\theta_{11},\quad\theta_{13},\quad\theta_{15},
 \quad Z_4,\quad Z_6,\quad Z_{12}.
$$
The floors after multiplying the coefficients by $10^7$ are
$$
\begin{array}{r|rrrrrrrrr}
1&1028609&78361&2699&1352&105028&1088698&2895&2299&54851\\
2&160926&94284&796&7778&115250&1221919&4842&1147&3255\\
3&223405&75026&3097&6&102887&1060796&2487&2540&65658\\
4&44666872&16398029&261550&1678056&20845546&160998922&350564&56587&1411480
\end{array}
$$
To reproduce, the expressions are affine in $q_2,\ldots,q_9$. Use the zero vector and eight unit vectors, prepend $1,6$ and complete by reflection. Evaluate the ordered list at each vector as a matrix row, and each expression in (4) as a right-hand column. Solve by exact elimination. The matrix is nonsingular; the floors report only the signs and sizes, not weights to substitute. Positivity follows from the positive constant and all other terms nonnegative.

# What the spectral estimate leaves

Let $W_j g=g X$ (distinguished from the scalar $W(z)$) and
$$
 M_j g=(-1)^j *((\iota_g X)X)/\sqrt F .
$$
These are linear maps from degree $j$ to $p+j$. By (1), moving $g$ across the remaining $p-j$ indices in the volume,
$$
 W_j^* M_j=R_j,\qquad \|M_j\|_{\rm HS}^2=S_j/F .
$$
The split identity gives
$$
 W_2^* W_2=B+aI,\qquad W_3^* W_3=U-R_3,\qquad U=\mathcal D B .
 \tag{5}
$$
In the second equation the scalar term cancels the lift of $aI$ on three indices.

With $\phi(v)=v^2/(v+a)$, Cauchy–Schwarz at the eigenvectors of $B$ gives
$$
 S_2/F\ge\sum \phi(u_i)\ge J,\qquad
 \frac{S_2-J(F-f)}f\ge S_2/F .
$$
Define
$$
 Q_b(v)=(1-\alpha)v-\alpha h^2/a+\alpha(v-h)^2/(b+a).
$$
Direct subtraction gives
$$
 \phi(v)-Q_b(v)=\frac{\alpha(v-h)^2(b-v)}{(b+a)(v+a)} .
 \tag{6}
$$

Let $x=u_1$. If $x\le l$, apply (6) at $b=3$. The total loss beyond 3 is bounded by the loss for a single eigenvalue $l$. Indeed let $D(v)=(v-h)^2(v-3)/(v+a)$ above 3, zero below. This is convex and increasing in the weak sense by differentiation. Put $j=33/10$. Only the top three can contribute. For $x\le L/2$ their sum of losses without the common factor is at most $2D(L/2)+D(j)$. For $L/2\le x\le l$ it is at most
$$
 D(x)+D(L-x)+D(\min(j,L-x)).
$$
This is convex separately on either side of $L-j$, and $D(l)$ exceeds both $2D(L/2)+D(j)$ and $D(L-j)+2D(j)$. Hence $\sum\phi(u_i)\ge T(l)$, contrary to (4).

For $x\ge l$, use $\phi(x)$ at the top and $Q_b$ elsewhere with $b=L-x$, since all other eigenvalues are at most $b$. This yields $\sum\phi(u_i)\ge T(x)$, hence $R(x)\ge0$.

As a function of $\eta=1/(L-x+a)$, $R(x)$ is convex on this interval. Its nonlinear part is
$$
 \alpha((L+2a)\eta-2)\,g(x),\qquad g(x)=(x-h)^2/(x+a).
$$
Dividing its second derivative by $\alpha$ gives $4g'(x)/\eta^3+((L+2a)\eta-2)g''(x)/\eta^4\ge0$. By the first two signs of (4), $x>r$. Applying the endpoint bound on $[r,H]$ and then the third sign gives
$$
 0\le R(x)\le R(H),\quad q_2<337/5,\qquad
 0\le W(x)=\sum_{i>1}(u_i-h)^2\le W(r)<22 .
 \tag{7}
$$

## A residual that can be lifted

For this $x$ and $b=L-x$ define $V$ in the eigenbasis of $B$. Its value on $x$ is $x/(x+a)$ and elsewhere its value on $v$ is the line
$$
 z(v)=h/(h+a)+d(b)(v-h).
$$
This joins $v/(v+a)$ at $h,b$. Thus
$$
 V\succeq (h/(h+a)-h d_1)I+d_0 B .
$$
Indeed both slopes $d(b),d(x)$ lie between $d_0$ and $d_1$ and the lines pass through the same point at $h$.

Set $Y=M_2-W_2 V$ and $\epsilon=\|Y\|_{\rm HS}^2$. From (5) and
$$
 2v z(v)-(v+a)z(v)^2=Q_b(v)+d(b)^2(v-h)^2(b-v)
$$
we get
$$
 \epsilon +d(b)^2\sum_{i>1}(u_i-h)^2(b-u_i)
 = S_2/F-T(x)\le R(H).
 \tag{8}
$$

# The lift from two to three

We use the identity
$$
 \mathcal D M_2=2M_3+\tfrac12 W_3 .
 \tag{9}
$$
For its sign, take an increasing determinant $e_i e_j e_k$ and write $X_{ij}=\iota_{e_i e_j}X$, with $X_{ijk}$ similarly (these subscripts here denote removals). By the product rule,
$$
 \sum_{\rm cyc}\iota_{e_k}(X_{ij}X)=
 2 X_{ijk}X+\tfrac12\iota_{e_i e_j e_k}(X^2).
$$
In fact the left side is $3X_{ijk}X+\sum_{\rm cyc}X_{ij}\iota_{e_k}X$, and removing three from the square gives twice each term of $X_{ijk}X+\sum_{\rm cyc} X_{ij}\iota_{e_k}X$. Applying $-*/\sqrt F$ gives (9): for even degree $Z$, $*(\iota_{e_k}Z)=-e_k(*Z)$, and removing the three in order gives $*(\iota_{e_i e_j e_k}X^2)=-e_i e_j e_k(*X^2)$.

Put $D=W_3^*W_3=U-R_3$. Since $\mathcal D(W_2 V)=W_3\mathcal D V$, (9) gives
$$
 W_3^*\mathcal D Y=2U-D(3I/2+\mathcal D V).
 \tag{10}
$$
Let $A$ be the orthogonal projection of $R_3$ onto $\ker\mathcal C$, so $A$ is Hermitian and $\operatorname{Tr}A^2=\theta_3$. Then $R_3=A+(16/50)U+\mu I$ for some scalar $\mu$: indeed $\mathcal C R_3=16B$, $\mathcal C U=50 B+\mathcal D\mathcal C B$ and $\mathcal C B$ is scalar. Thus $D=(34/50)U-\mu I-A$.

Write $s=\operatorname{Tr}(A^2 U)\ge0$. Take the trace pairing of (10) with $A$, which annihilates the identity and all two-index lifts. As $3I/2+\mathcal D V\succeq\beta I+d_0 U$, we obtain
$$
 \beta\theta_3+d_0 s
 \le \|\mathcal C(W_3 A)\|_{\rm HS}\sqrt{\epsilon}
   +\frac{34}{50}|\operatorname{Tr}(A U\,\mathcal D V)|.
 \tag{11}
$$
This uses only real parts followed by absolute values; $U$ and $\mathcal D V$ need not commute.

## Bounding the lifted error

We claim
$$
 \|\mathcal C(W_3 A)\|_{\rm HS}^2\le66 s.
 \tag{12}
$$
On maps from degree 3 to degree $p+3$, the squared contraction factors on the strings starting at degree $j=0,1,2,3$ are
$$
 (3-j)(N-p-2j-(3-j)+1)=102,66,32,0,
$$
by the same commutator as above, now on rectangular maps. The order-zero space consists of maps $W_3(Z):g\mapsto gZ$ for $p$-forms $Z$: these are the third divided lifts from degree zero. They have squared norm $\binom{36}3\|Z\|^2$ by counting.

For such a map the mixed split identity (polarize [B, (3)]) gives
$$
 \langle W_3(Z),W_3 A\rangle_{\rm HS}
 =-\operatorname{Tr}(A X_3 Z_3^*),
$$
where $X_3,Z_3$ denote split matrices. All terms with fewer than three exchanged indices are lower lifts, orthogonal to $A$. The absolute square is at most $\operatorname{Tr}(A^2 R_3)\binom{18}3\|Z\|^2$ by Cauchy–Schwarz. Hence the left side of (12) is at most
$$
 66\operatorname{Tr}(A^2 D)
 +36\,\frac{\binom{18}3}{\binom{36}3}\operatorname{Tr}(A^2R_3)
 \le 66 s .
$$
In particular the larger factor $102$ has been accounted for.

## The product of two lifts

Center the two operators on two-forms:
$$
 B'=B-hI,\qquad V'=V-hI/(h+a).
$$
Then, with $C_B=\mathcal C((B')^2)$ and $C_V=\mathcal C((V')^2)$, we have
$$
 |\operatorname{Tr}(A U\,\mathcal D V)|^2
 \le 9\theta_3 \operatorname{Tr}(C_B C_V).
 \tag{13}
$$
Indeed centering does not change the pairing with $A$. Put $J_i=L_{e_i}$, $Tz=\sum_i (\iota_{e_i}z)\otimes e_i$ on three-forms. Thus $T^*T=3I$ and $\mathcal D B'=T^*(B'\otimes I)T$. In the product of the two lifts the middle $TT^*$ has blocks $\delta_{ij}I-J_j J_i^*$. The delta term yields $\mathcal D(B'V')$, annihilated by $A$. The remaining blocks $B'J_j J_i^*V'$ have total squared Hilbert–Schmidt norm
$$
 \sum_{ij}\operatorname{Tr}\big(J_j^*(B')^2 J_j J_i^*(V')^2 J_i\big)
 =\operatorname{Tr}(C_B C_V).
$$
Compressing with $T^*,T$ costs at most a factor 3 in norm. Cauchy–Schwarz proves (13).

For an orthonormal eigenbasis $g_i$ of $B$, write $\rho_i=\rho_{g_i}$, $w_i=(u_i-h)^2$, $d_x=d(x)$, $d_b=d(b)$. Then
$$
 C_B=\sum_i w_i\rho_i,\qquad
 C_V=d_x^2 w_1\rho_1+d_b^2\sum_{i>1}w_i\rho_i .
$$
Each $\rho_i$ has trace two. We have $\rho_1\preceq G(r)I$. For $i>1$,
$$
 \rho_i\preceq\big(G(L-H)+b-u_i\big)I.
$$
In fact $G$ on $[1/2,b]$ is below the chord with endpoints $1,G(b)$, whose slope has modulus below one since $b\ge L-H>2$. For smaller arguments use $\rho_i\preceq I$.

Expanding the trace, dividing by two, and applying these bounds gives
$$
\begin{aligned}
 \tfrac12\operatorname{Tr}(C_B C_V)
 &\le G(r)\left(d_x^2 w_1^2+w_1(d_x^2+d_b^2)W(x)\right)\\
 &\quad+d_b^2 W(x)\left(G(L-H)W(x)+\sum_{i>1}w_i(b-u_i)\right)\\
 &\le A_0+A_1 W(r)+22(R(H)-\epsilon).
\end{aligned}
$$
For the last line use (7), (8), $d_b\le d_1$ and monotonicity of $(x-h)^2 d_x$ and $(x-h)^2 d_x^2$ on $[r,H]$.

## Contradiction

In (11) use (12), (13) and the last estimate. Bound the first term by $d_0 s+P\epsilon$, and the second by
$$
 \delta\theta_3+K\big(A_0+A_1 W(r)+22(R(H)-\epsilon)\big)
$$
by completing squares. Since $22K<P$ and $\epsilon\le R(H)$,
$$
 (\beta-\delta)\theta_3\le P R(H)+K(A_0+A_1 W(r)).
$$
This contradicts the fourth strict sign in (4). The nonpaired maximum is excluded, proving the theorem with its equality statement.

The calculations are reproduced by verifybalanced54.py. The independent program replaybalanced54.py uses the string weights as coordinates, the alternating kernel projector, symbolic curvature checks and direct forward products. The operator tests in checkbalanced54.py include nonreal inputs and simplex averages for two, three and four directions.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Conjecture 5.6 and Lemma 5.7. We do not use Conjecture 5.9.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/53648c0b09e0175af760ba24e405edf805fc5207) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Two leading eigenvalues and the 42- and 48-orbital cases](https://github.com/DelicateNorman/pc-90157/blob/53648c0b09e0175af760ba24e405edf805fc5207/balanced48.pdf). [B] [Balanced cases through 36 orbitals](https://github.com/DelicateNorman/pc-90157/blob/53648c0b09e0175af760ba24e405edf805fc5207/balanced36.pdf).
