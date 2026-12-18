---
title: "Rectangular projections and sharp Yang pairing through 42 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · finite-dimensional results"
---

# Theorem

Take $\mathbb C^{2m}$ with the increasing determinants orthonormal, ordinary exterior multiplication and inner product linear in the second entry. Brackets indicate the coefficient of unit volume. For positive $i,j,k$ of sum $m$ let
$$
 F_{ijk}=\max |[ABC]|^2,\qquad
 f_{ijk}=\frac{\binom{i+j}i\binom{i+k}i}{\binom mi}
$$
on arbitrary unit complex inputs of degrees $2i,2j,2k$.

**Theorem.** For $15\le m\le21$ one has $F_{ijk}=f_{ijk}$ in every case. The maximizers consist precisely of
$$
 P_i,\ P_j,\ P_k,\qquad
 P_l=\frac{\omega^l}{l!\sqrt{\binom ml}},\qquad
 \omega=\sum_{s=1}^m e_{2s-1}e_{2s},
$$
in a common orthonormal basis, up to individual phases.

Thus, with the earlier results through 28 orbitals [J], every even cut through 42 orbitals is sharp. In [Q] set $(i,j,k)=(k_{\rm kept},n-k_{\rm kept},m-n)$ in half-degrees. Signed conjugate complementation of the third slot gives an arbitrary unit $2n$-particle state. Maximization over the first two slots computes the squared largest singular value of its split, so $F_{ijk}$ is the sharp largest eigenvalue at trace $\binom{2n}{2i}$. The maximizing states are the normalized pairing powers $P_n$ up to unitary change and phase.

In particular, in 30 orbitals the two bounds of [W] left unresolved there become
$$
 F_{357}=192/13,\qquad F_{456}=252/13 .
$$
The respective trace lists over permutations are $(8008,38760,1961256)$ and $(43758,125970,646646)$. The dimension-independent conjecture is not claimed.

The proof uses the integer data in **cross42.json**, part of this note. Two changes from [W] are central. The overlap of two reductions is also a squared norm of a *rectangular* map. Projecting this map at the opposite end of the split gives new nonnegative rows. Also, in bounding pair addition one can retain a count of empty pairs alongside a weighted estimate. We give these steps explicitly and specify the earlier rows in the dimensions used here.

# Comparison and normalization

Fix $m$ and write $N=2m$. Each ratio $F_{ijk}/f_{ijk}$ is at least one by counting partitions of whole pairs. Include zero entries with maximum and trial one. Triples with a one are known by Yang's two-particle theorem [R], those with two twos by [E], and equal triples by [B]. In each case the paired equality classification holds; once one paired slot is fixed the singular directions at the top are simple by the level factors below.

For the remaining sorted triples
$$
 2\le i\le j\le k,\qquad j\ge3,\qquad i<k,\qquad i+j+k=m
 \tag{1}
$$
we show that a triple with **largest ratio at this $m$** cannot have a nonpaired maximizer. This suffices: if the largest ratio exceeds one, it occurs in (1) and every maximizer there is nonpaired. Once all ratios are one, each case in (1) has largest ratio so the equality assertion follows as well. There is no comparison between different dimensions.

Suppose such a nonpaired maximum exists. Put $F=F_{ijk}$, $f=f_{ijk}$, $R=F/f$. For any even nonnegative degrees of sum $N$ write $\phi(a,b,c)=f_{a/2,b/2,c/2}$, so their squared maximum is at most $R\phi(a,b,c)$. Use the sorted list $D=(2i,2j,2k)$ with repetitions and the increasing list $V$ of distinct degrees. Write $A=X_a,B=X_b,C=X_c$ for an ordering of the inputs.

When two degrees coincide we may take the inputs there identical: at fixed remaining slot, polarization $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram law give a diagonal maximum. Were that triple paired, the fixed slot would be paired and the same simplicity would force the original triple paired too.

Choose phases for $[ABC]=\sqrt F$. For each split define $(A_r)_{I,J}=\langle e_I e_J,A\rangle$ on increasing indices of sizes $r,a-r$, $R_r(A)=A_r A_r^*$, $\rho_a=R_1(A)$. Write $L_g$ for left multiplication and $\iota_g=L_g^*$. Maximization in each slot gives
$$
 [ZBC]=\sqrt F\langle A,Z\rangle,\qquad
 \|AC\|^2=F,\qquad \sum_{b\in D}\rho_b=I.
 \tag{2}
$$
For the last sum, count occupation of an arbitrary unit orbital in the three positions of the volume. For any $r$-form $g$, $r$ even and $r\le a$, (2) by duality gives $F\|\iota_g A\|^2=\|g B C\|^2$. Hence
$$
 f\|\iota_g A\|^2\le\phi(a-r,b+r,c)\|gB\|^2.
 \tag{3}
$$

# Two projections of the same trace

Write $T_s(a,b)=\operatorname{Tr}(R_s(A)R_s(B))$ for $a,b\in V$, using the same input on a self-pair. We use Hilbert–Schmidt geometry on maps from exterior degree $q$ to degree $p$. The common-index contraction and its adjoint lift are
$$
 \mathcal C Y=\sum_t\iota_{e_t}Y L_{e_t},\qquad
 \mathcal D Y=\sum_t L_{e_t}Y\iota_{e_t}.
$$
Anticommutation gives $[\mathcal C,\mathcal D]=N-p-q$ on that space. Denote divided powers by square brackets and orthogonal projection onto $\ker\mathcal C$ by $\Pi$ in each bidegree. For $p+q\le N$,
$$
 \|Y\|^2=\sum_{h=0}^{\min(p,q)}
 \frac{\|\Pi\mathcal C^{[h]}Y\|^2}{\binom{N-p-q+2h}{h}} .
 \tag{4}
$$
Indeed split off the kernel and the range of the lift, then iterate. At distance $h$ from a starting vector $Z$ in the kernel, the commutator gives
$\mathcal C\mathcal D^t Z=t(N-p-q+2h-t+1)\mathcal D^{t-1}Z$.
Thus the divided lift multiplies squared norm by the indicated binomial. Moving lifts across the inner product gives orthogonality of different starting levels. The projected divided contraction recovers the starting component multiplied by that same binomial, proving (4).

For square reductions, (4) and polarization give the earlier positive semidefinite matrix rows **M** $r$. Use increasing indices $a,b\in V$ satisfying $r\le\min(a,b,N-a,N-b)$:
$$
 M_r(a,b)=T_r(a,b)-\sum_{l<r}
 \frac{\binom{a-l}{r-l}\binom{b-l}{r-l}}{\binom{N-2l}{r-l}}M_l(a,b),
 \qquad M_0=T_0 .
$$
These are Gram matrices of $\Pi R_r(A)$ since $\mathcal C^{[r-l]}R_r(A)=\binom{a-l}{r-l}R_l(A)$ by counting. We use $1\le r\le12$.

**Rectangular rows.** For $a<b$ from $V$, define
$$
 Y_s=A_s^*B_s:\ \wedge^{b-s}\longrightarrow\wedge^{a-s},\qquad 0\le s\le a.
$$
Then $\|Y_s\|^2_{\rm HS}=T_s(a,b)$ by cyclicity. But now contraction raises the split index:
$$
 \mathcal C Y_s=(s+1)Y_{s+1}\quad (s<a).
$$
In a matrix entry with remaining indices $J,K$, the summands are
$\overline{\langle e_I e_t e_J,A\rangle}\langle e_I e_t e_K,B\rangle$
for $|I|=s$. Sorting $I,t$ produces the same sign twice; each $(s+1)$-set occurs $s+1$ times. Therefore $\mathcal C^{[h]}Y_s=\binom{s+h}h Y_{s+h}$. Since $a+b\le N$, (4) applies all the way down. The new scalar row **trans** $a,b,s$ is
$$
 Q_s(a,b)=T_s(a,b)-\sum_{l=s+1}^a
 \frac{\binom ls^2}{\binom{N-a-b+2l}{l-s}}Q_l(a,b)
 =\|\Pi Y_s\|^2_{\rm HS}\ge0.
 \tag{5}
$$
For example $T_{a-1}(a,b)\ge a^2 T_a(a,b)/(N+a-b)$. This relates the top two overlaps of two *different* degrees even where the ordinary square projection of a reduction is no longer available at order $a$.

An alternative formula, used to check the recursion, is
$$
 Q_s(a,b)=\sum_{j=0}^{a-s}
 \frac{(-1)^j\binom{s+j}j^2}{\binom{N-a-b+2s+j+1}j} T_{s+j}(a,b).
$$
In fact the projector in bidegree $(p,q)$ is the sum of
$(-1)^j\mathcal D^{[j]}\mathcal C^{[j]}/\binom{N-p-q+j+1}j$.
Applying $\mathcal C$ telescopes by the commutator, while all terms after the first lie in the range of $\mathcal D$.

# Pair caps under the nonpairing hypothesis

For each triple the first array in the certificate gives ten integers. Divide by 1000 and read them as
$$
 \sigma,\quad (\eta_b)_{b\in D},\quad (d_b)_{b\in D},\quad (u_b)_{b\in D}.
$$
Here $\eta_b$ bounds the absolute paired overlap of $X_b$ in any basis, and $d_b,u_b$ bound the squared norms of creation and removal against $X_b$ on unit two-forms, respectively.

## Paired overlap

We recall the proof of [W, Slot estimates] to specify the parameter tests. The commutator $[\iota_\omega,L_\omega]=m-\deg$ gives the orthogonal primitive levels at half-degree $i$. The level $l$ is the isometric copy
$$
 z\mapsto\omega^{i-l}z/\left((i-l)!\sqrt{\binom{m-2l}{i-l}}\right),
 \quad \deg z=2l,\quad\iota_\omega z=0,\quad 0\le l\le\min(i,m-i).
$$
With one slot paired, the volume pairing divided by $\sqrt f$ pairs only equal levels. By substitution and the isometry to the top of the primitive string, the pairing is the unitary symmetric bracket $[zw\,\omega^{m-2l}/(m-2l)!]$ times
$$
 r_{ij,l}=\sqrt{p_{i,l}p_{j,l}},\qquad
 p_{i,l}=\binom il/\binom{m-i}l .
$$
These factors decrease from one on common levels since $i+j<m$.

Maximize the sum of real paired coefficients over fixed-volume bases and phases of product one, allowing different phases on repeated positions. In the positive real eigenspace of the first primitive bracket, the level-one components have weighted sum zero with weights $\sqrt{i(m-i)}$. Indeed the tangent to the special unitary orbit of $\omega$ fills that space: twice differentiating the norm and top power gives the positive sign, and the orbit dimension is $4m^2-1-m(2m+1)=\binom{2m}2-1$, half the real primitive dimension. Differentiating the paired powers gives the weights.

Let $K_l$ have zero diagonal and off-diagonal entries $r_{ij,l}$ on positions. The weights give eigenvalue one for $K_1$. Its two other eigenvalues have sum $-1$, product $2\prod_i p_{i,1}$ and lie in $[-\sigma,0)$ by $\sigma^2-\sigma+2\prod_i p_{i,1}\ge0$ with $\sigma>1/2$. The leading minors of $\sigma I-K_2$ are positive. Thus the sum of real pairings at positive levels is at most $\sigma/2$ times the total squared norm there: use the tangent constraint and the lower bound on $K_1$ for the two real eigenspaces at level one, then $K_2$ on lists of norms thereafter.

The imaginary parts of the three coefficients agree by phase variation. Consequently if $\mu$ is the maximal mean real coefficient, the sum of the real constant-level products is at most $3\mu^2$. Testing the three functionals at their paired powers gives
$$
 3\sqrt R\,\mu\le 3\mu^2+(3\sigma/2)(1-\mu^2).
$$
Thus $\mu\le\sigma/(2-\sigma)$ since $\mu=1$ was excluded (negative means already satisfy the bound). In any fixed-volume basis, choose allowed phases making one coefficient real $x\ge0$ and denote the others by $y,z$. Testing that slot gives $x\le s_1+(1-s_1)\operatorname{Re}(yz)$ with $s_1$ the level-one factor for the other two positions, using $\sqrt{(1-|y|^2)(1-|z|^2)}\le1-\operatorname{Re}(yz)$. If $x\ge\eta_b$, opposite phase changes on those two give a sum at least
$$
 \eta_b+2\sqrt{(\eta_b-s_1)/(1-s_1)}>3\sigma/(2-\sigma),
$$
by $|y+\bar z|\ge2\sqrt{\operatorname{Re}(yz)}$, a contradiction. Fixing volume does not affect absolute overlaps.

## Retaining the empty-pair count

Fix $b=2k$, let $\eta=\eta_b$, and let $d$ be the largest squared creation norm. For a top unit direction $g$, take paired coordinates [R, Lemma 5.7] with nonnegative coefficients $w_t$, $\sum w_t^2=1$, $\sum w_t=S$. Yang's theorem and the test at the equal two-form give
$$
 d\le d_0=\frac{(k+1)(m-k)}m,\qquad d S^2\le m(d_0-1+\eta^2)=Z.
 \tag{6}
$$
Indeed retain $g$ in the spectral expansion of the squared creation norm at $\omega/\sqrt m$. The squared raising factors on $X_b$ are $(k-l+1)(m-k-l)/m$ by the commutator, whose first two differ by one.

Sample the input determinant according to squared coefficients of $X_b$. Write $J$ for the sum of weights on whole occupied pairs, plus half the sum on singly occupied pairs. Let $Q$ be the analogous sum of squared weights. Put $x=\mathbb E J$ and $q=\mathbb E Q$. Then
$$
 x^2\le kq,\qquad d\le 1+Sx-x^2-q,\qquad
 d\le(k+1)(1-q).
 \tag{7}
$$
The first inequality uses weighted Cauchy–Schwarz and Jensen. For the second, at each output apply Cauchy–Schwarz with weights $w_t$ on the possible added pairs. For one input let $O,E,L$ be the sums on whole, empty and single pairs, respectively. The resulting cost is $OE$ plus the sum of squares on empty pairs: adding an empty pair $t$ costs $w_t(O+w_t)$. Now $OE\le J(S-J)$ since $J=O+L/2$, and the empty square sum is at most $1-Q$. Average and use Jensen. For the third estimate, an output has at most $k+1$ whole pairs. Unweighted Cauchy–Schwarz bounds the input cost by $k+1$ times the empty square sum.

For a proposed cap $D'>1$ the old tests suffice if $D'\ge d_0$ or $4(k+1)D'(D'-1)\ge k Z$, by maximizing $1+Sx-(1+1/k)x^2$ and using (6). Otherwise put
$$
 L_*^2=Z/D',\qquad J_*^2=k\big(1-D'/(k+1)\big).
$$
Our additional sufficient test is
$$
 4(k+1)^2J_*^2\le k^2 L_*^2,\qquad L_*^2 J_*^2<k^2.
 \tag{8}
$$
Indeed if $d>D'$ then $S\le L_*$ and $0\le x\le J_*$ by (6)–(7). The quadratic with $S$ replaced by $L_*$ is increasing on this interval. Consequently
$$
 d\le1+L_*J_*-(1+1/k)J_*^2=D'-k+L_*J_*<D',
$$
a contradiction. Apply the tests at $k$ for $d_b$ and at $m-k$ for $u_b$, since signed conjugate complementation interchanges removal and creation and preserves the overlap bound. Test (8) is used in four cases: $(2,3,14),(2,3,15),(2,3,16),(2,4,15)$.

# Linear rows and matrices

The following rows are those of [W], in dimension $N$ with all comparison weights one. Use $e=1$ and a block of nonnegative weights of sum one for each $p\le q$ from $V$, including self-pairs, with indices
$$
 \max(0,p+q-N)\le j\le p,\qquad j\ \text{even if }p=q.
$$
For either order $a,c$ of a block use the following coefficients, zero elsewhere:
$$
\begin{aligned}
 T_i(a,c)=\operatorname{Tr}R_i(A)R_i(C):\quad&
 \sum_{l=0}^i(-1)^l\binom{a-j}l\binom{c-j}l\binom j{i-l},\\
 S_r(a,c)=\sum_{|I|=r}\|A\,\iota_{e_I}C\|^2:\quad&
 \binom{c-j}{c-r}\binom{a+c-j-r}{c-r}.
\end{aligned}
$$
Binomials vanish outside range. As in [D, Linear certificate system], these are the squared string weights for moving an index between copies. The starting degrees $(j,p+q-j)$ explain the dimension cutoff. Applying the divided raise of order $c-r$ yields the second coefficient, and inverting $S_r=\sum_i(-1)^i\binom{c-i}r T_i$ gives the first. On self-pairs $T_p=1$ has coefficients $(-1)^j$, removing odd indices.

Use $F=S_0(2i,2j)$ for the sorted triple $(i,j,k)$. The scalar rows are:

* **one** $a$ and **f** $a,b$: $\sum_{i\in D}T_1(a,i)-ae$ and $S_0(a,b)-F$ for two positions. They vanish by norming.
* **F**: $F-fe\ge0$.
* **tr** $a,b,r,i$: $\phi(a-r,b+r,c) S_{i-r}(b,i)-fT_r(a,i)\ge0$, $r=2,4,6,8,10$, $r\le\min(a,i)$, $i\in V$. Test (3) on the $r$-split columns of $X_i$.

Use the **M** and **trans** rows given above, the latter for $0\le s\le a<b$. For each $b$ remove one occurrence from $D$, calling the remaining two $a\le c$. Use $r=2,4,6,8$ when $r\le a$, $n=(\binom ar,\binom cr)^t$, $d=\binom{N-b}r$. Define
$$
\begin{aligned}
 G&=\begin{pmatrix} S_r(c,a)&x\\x&S_r(a,c)\end{pmatrix},&
 x&=\sum_{l=r}^a(-1)^l\binom lr T_l(a,c),\\
 Z&=\begin{pmatrix}T_r(a,a)&T_r(a,c)&S_{a-r}(b,a)\\
 T_r(a,c)&T_r(c,c)&S_{c-r}(b,c)\\ S_{a-r}(b,a)&S_{c-r}(b,c)&z\end{pmatrix},&
 z&=\sum_{l=0}^{\min(b,r)}(-1)^l\binom{N-b-l}{r-l}S_{b-l}(b,b).
\end{aligned}
$$
Indeed use linear maps on $r$-forms
$$
 Wg=gB,\qquad N_a g=*((\iota_g A)C)/\sqrt F,\qquad
 N_c g=*(A(\iota_g C))/\sqrt F
$$
for signed conjugate complementation $*$. By [J, Maps with a fixed slot] their Hilbert–Schmidt Gram in order $N_a,N_c,W$ is $\mathcal A=\left(\begin{smallmatrix}G/F&n\\ n^t&d\end{smallmatrix}\right)$ and the Gram after applying $W^*$ is $Z$. These identities also hold at $r=6,8$ by [U, Matrix rows]. For the cross term choose $r$ of the $l$ exchanged indices; the sign is $(-1)^l$ since $r$ is even. The last entry uses the split formula on the complementary reduction, contracting the other copy with factor $\binom{N-b-l}{r-l}$. Norming gives $W^*N_i=R_r(X_i)$ for $i=a,c$, and $W^*W=R_r(*B)$. We keep both rows even if the maps coincide.

For $r=4,6,8$ the squared norm of $W$ is at most $R\,\phi(b,r,N-b-r)$ by the largest ratio. Thus the matrix row **P** $b,r$ is positive semidefinite:
$$
 \frac{\phi(b,r,N-b-r)}{f}
 \begin{pmatrix} G&Fn\\Fn^t&Fd\end{pmatrix}-Z .
$$

# Shared third moments

Now use $r=2$. Write $\mathcal D\rho$ for the sum of the two orbital actions. Put
$$
 U_b=R_2(B),\quad H_b=\tfrac12\mathcal D\rho_b,\quad
 D_b=W^*W=I-2H_b+U_b.
$$
Here $D_b$ denotes an operator, distinct from entries of the degree list. For $v=|V|$ use $2v$ operators indexed from 0 in this order:
$$
 E=\left(I,\ (U_b)_{b\in V},\ (H_b)_{b\in V,\ b<\max V}\right).
$$
Expand the omitted $H_b$ by $\sum_{b\in D}H_b=I$, **counting repetitions**, before taking traces. Thus if the omitted entry occurs twice one divides by two. The Gram $K_{ij}=\operatorname{Tr}E_i E_j$ follows from
$$
\begin{aligned}
 &\operatorname{Tr}I=\binom N2,\qquad \operatorname{Tr} U_b=\binom b2,\qquad
 \operatorname{Tr} H_b=(N-1)b/2,\\
 &\operatorname{Tr}(U_a U_b)=T_2(a,b),\qquad
 \operatorname{Tr}(U_a H_b)=(a-1)T_1(a,b)/2,\qquad
 \operatorname{Tr}(H_a H_b)=((N-2)T_1(a,b)+ab)/4 .
\end{aligned}
$$
Indeed contracting $U_a$ gives $(a-1)\rho_a$, and contracting $\mathcal D\rho_b$ gives $(N-2)\rho_b+bI$.

Put $\mathcal L(L)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i L E_j)$ on this real span. Its quadratic form at a real combination $P$ of the operators is $\operatorname{Tr}(P L P)$, nonnegative for $L\succeq0$. The real trilinear expression is symmetric by cyclicity and conjugation, without commutation. When any argument is $I$ use $K$; otherwise assign one common formal variable to each unordered triple of indices from 1 to $2v-1$ with repetitions. There are 35 for distinct degrees, 10 for a repeated degree.

Use the following rows, each the matrix $\mathcal L$ applied to the indicated positive semidefinite operator, with $k=b/2$:
$$
\begin{array}{c|l}
 \text{pos }b,2 & U_b\\
 \text{dc }b & d_b I-D_b\\
 \text{uc }b & u_b I-U_b\\
 \text{us }b & (m+1-k)H_b-U_b\\
 \text{ds }b & (k+1)(I-H_b)-D_b\\
 \text{move }b,a & \phi(a-2,b+2,c)D_b/f-U_a .
\end{array}
$$
For **move** use each distinct choice of the other position's degree $a$, including $a=b$ if repeated. This is (3). The two caps are from (6)–(8). For **us**, in paired coordinates of a unit two-form each output of removal permits at most $m+1-k$ choices of removed pair. Cauchy–Schwarz bounds the squared norm by $m+1-k$ times the sum of squared pair weights times joint occupation. Each joint probability is at most the mean of the two occupations, giving $H_b$ in the bound. Complementation gives **ds**.

Finally let $Y$ consist of the rows of $K$ for $U_a,U_c$, ordered by $a\le c$. Row **inv** $b,2$ is
$$
 \begin{pmatrix}
 (G-(F-f)nn^t/d)/f &Y\\
 Y^t &\mathcal L(D_b)
 \end{pmatrix}\succeq0 .
$$
Take the real Hilbert–Schmidt Gram of $N_a,N_c$ followed by $W E_i$. This gives exactly the displayed matrix with upper block $G/F$. Projection off $W$ gives $J=G-Fnn^t/d\succeq0$, so replacing $J/F$ by $J/f$ can only increase it. There is no inverse or nonsingularity assumption.

# Exact sign certificates

The keys of cross42.json are the sorted triples in (1) separated by hyphens. Each value is an array of the ten parameters followed by the list of terms. The following finite instructions reproduce the proof with rational arithmetic:

1. Check the bounds on $\sigma$, the overlap inequalities and the cap tests. In the overlap comparison put $t=3\sigma/(2-\sigma)$. Check $0<\eta<t$, $4\eta-(t-\eta)^2>0$ and $4-(t-\eta)^2>0$, then square the comparison $4\eta-(t-\eta)^2>s_1(4-(t-\eta)^2)$.
2. Read each term as row name, arguments in order and multiplier. Scalar multipliers are nonnegative integers except for the two kinds of vanishing rows, where either sign is allowed. A list of integers gives the upper triangle in row order of a symmetric matrix multiplier. Check strict positivity of all its pivots in symmetric elimination.
3. Sum the indicated scalar multiples and matrix trace pairings, counting off-diagonal entries twice. Expand in the constant $e=1$, block weights and formal cubic coordinates. Every cubic coefficient vanishes. In each block take the largest weight coefficient and add those maxima to the constant. This gives an upper bound $B$ by nonnegativity and normalization of each block.

Here are the counts, with the last column the floor of the smallest $-B/10^{15}$ at that dimension using the integers as given.

~~~
 N   triples   terms    cubics    weights    floor
30     10        909      275       331      337634
32     13       1142      330       424      230087
34     15       1369      400       529       55564
36     17       1609      470       636      341067
38     20       1931      550       778      678009
40     23       2279      630       923      822225
42     25       2662      725      1083       28609
~~~

Thus every combined expression, nonnegative under the hypothesis of the corresponding test, has a strictly negative upper bound. This proves the theorem.

The search used semidefinite optimization followed by rounding, correction of the cubic coefficients using **pos** and **us** as in [J], and clearing denominators. No numerical optimization is required for verification. Run verifycross.py with Python and assertions enabled. The supplementary replaycross.py uses formal polynomial division, triangular inversion, alternating projectors and signed complementary strings. It compares every weight coefficient up to a constant shift per block, with the compensating change to the constant. The separate checkcross.py exercises complex rectangular maps, paired powers, dimension boundaries and altered certificates.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [earlier materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09): [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/extension.pdf); [B] [Balanced through 36](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/balanced36.pdf) and [42 and 48 orbitals](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/balanced48.pdf); [D] [Reduction in 28 orbitals](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/reduction28.pdf); [U] [Seven values and two bounds](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/upper28.pdf); [J] [Joint cubic traces](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/joint28.pdf); [W] [Weighted comparison](https://github.com/DelicateNorman/pc-90157/blob/cafaea3dfcbe95d5cfa99b0a129bc708ee723d09/weight30.pdf).
