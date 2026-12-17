---
title: "Yang pairing for every even cut in 24 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · exact finite-dimensional result"
---

# Result and reduction

Use ordinary exterior multiplication over $\mathbb C$, increasing determinants orthonormal, inner products linear in the second entry, and brackets for the coefficient of a fixed unit volume. In $24$ orbitals write
$$
 F_{ijk}=\max |[XYZ]|^2,\qquad
 f_{ijk}=\binom{i+j}i\binom{12-j}i/\binom{12}i,\qquad
 R_{ijk}=F_{ijk}/f_{ijk},
$$
where $i+j+k=12$ with positive entries, and the competitors are arbitrary unit forms of degrees $2i,2j,2k$. For the cut of $2i$ out of $2(i+j)$, $F_{ijk}$ is the maximum largest reduction eigenvalue at trace $\binom{2(i+j)}{2i}$ in [Q]: take the state to be the signed conjugate complement of the third factor, then optimize the bilinear split in the first two. The entries can be permuted. Counting partitions shows $R_{ijk}\ge1$, using
$$
 P_i=\frac{\omega^i}{i!\sqrt{\binom{12}i}},\qquad
 \omega=\sum_{s=1}^{12} e_{2s-1}e_{2s}
$$
in a common orthonormal basis.

**Theorem.** $F_{345}=98/11$. All maximizing triples are simultaneous pairing powers up to a unitary change of basis and individual phases. Consequently the five remaining sharp values in this dimension are
$$
\begin{array}{c|ccccc}
 ijk&345&336&237&246&255\\\hline
 F_{ijk}&98/11&84/11&60/11&70/11&147/22
\end{array}
$$
with the same equality description.

Here is the precise input from our earlier comparisons. Put $F=F_{345}$, $F_0=98/11$. By [D, (1)], $R_{336}\le R_{345}$ (if the hypothesis fails then $R_{336}<(35/36)R_{345}$). Thus [M, (3)] gives
$$
 R_{237},\,R_{246},\,R_{255}\ \le R_{345} .
 \tag{1}
$$
If $F=F_0$, then $F_{345}\le (6/5)F_{336}$ already by the trial. Apply [D, (1)], [M, (1)] and [T, (1)] for the other four values and equality cases. All other positive triples start after sorting with one [R], start with two twos [E], or are balanced [B]. This gives all cuts through 24 orbitals using [A] and the preceding smaller cases. No unrestricted dimension theorem is claimed.

Take a maximizing triple $X_6,X_8,X_{10}$ indexed from now on by **actual degree**, phased so the volume coefficient is $\sqrt F$. For any permutation $A,B,C$ of the inputs write $a,b,c$ for their degrees. At fixed $B,C$ the volume functional is $\sqrt F\langle A,\cdot\rangle$ by norming. Thus $\|BC\|^2=F$. Write $R_s(A)=A_s A_s^*$ for the reduction with $(A_s)_{I,J}=\langle e_I e_J,A\rangle$ on increasing indices of sizes $s,a-s$. Testing the three functionals on projections onto occupation of any one orbital counts that orbital once. Hence $\sum_a R_1(X_a)=I$.

Assume the triple is **not** simultaneous pairing powers as above. We will get a contradiction even with $F=F_0$ allowed. The proof first excludes large overlaps in any one slot, then uses this exclusion in a matrix estimate for contractions.

# Simultaneous overlap test

Use bases of fixed volume, which costs nothing for absolute overlaps. We recall the paired levels of [B, U]. In half-degree $i$ the levels are isometric images of primitive $2l$-forms $p$ ($L_\omega^*p=0$, with $L$ for multiplication) under
$$
 p\mapsto \omega^{i-l}p/\left((i-l)!\sqrt{\binom{12-2l}{i-l}}\right),\qquad 0\le l\le i.
$$
The commutator $[L_\omega^*,L_\omega]=12-\deg$ gives the orthogonal decomposition by splitting off kernels of lowering. With one slot paired, the bilinear volume in the other two half-degrees $i,j$, divided by $\sqrt{F_0}$, vanishes between different levels and on a common level is
$$
 r_{ij,l}\left[pq\frac{\omega^{12-2l}}{(12-2l)!}\right],
 \qquad r_{ij,l}^2=\prod_{s=0}^{l-1}\frac{(i-s)(j-s)}{(12-i-s)(12-j-s)} .
$$
These follow by substitution and the isometry to the top of a primitive string. The bracket is unitary symmetric; use the positive square roots. Missing levels contribute zero.

Over these bases and slot phases of product one, maximize $\sum_i x_i$, where $x_i+\mathrm i y_i=\langle P_i,X_{2i}\rangle$, $i=3,4,5$. The maximum exists. Write $\mu=\sum_i x_i/3$. Varying two phases oppositely shows all $y_i$ equal.

For the real part of the level-one bracket, write the primitive vectors as $t_i+n_i$ in its positive and negative real eigenspaces, respectively. We have
$$
 \sum_i\sqrt{i(12-i)}\,t_i=0 .
 \tag{2}
$$
Indeed the tangent vectors $v$ to the $SU(24)$ orbit of $\omega$ are primitive by tracelessness. Twice differentiating constant Pfaffian and constant norm shows $\operatorname{Re}[v^2\omega^{10}/10!]=\|v\|^2$. The tangent fills this positive space: the stabilizer Lie algebra consists in the paired splitting of a skew-Hermitian and a complex symmetric block, of real dimension $144+156$, leaving $575-300=275$ dimensions. This is half the real primitive dimension, as required since multiplication by $\mathrm i$ exchanges signs. See also [B]. Differentiating $P_i$ maps $v$ to level one with factor $\sqrt{\binom{10}{i-1}/\binom{12}i}$. Vanishing of the derivative of the sum gives (2).

Let $K$ have zero diagonal and off-diagonal $r_{ij,1}$. Its eigenvector $(\sqrt{i(12-i)})_i$ has eigenvalue one. The other eigenvalues are $(-1\pm1/\sqrt{21})/2$ by trace and determinant, both negative and greater than $-8/13$. Consequently
$$
 \sum_{i<j}K_{ij}(t_i\cdot t_j-n_i\cdot n_j)
 \le (4/13)\sum_i\|n_i\|^2 .
$$
The same upper coefficient $4/13$ times the sum of squared norms suffices for every higher level by $2uv\le u^2+v^2$: already at level two the three off-diagonal entries are the pairwise products of $\sqrt{1/12},\sqrt{3/14},\sqrt{10/21}$ and every row sum is below $8/13$. Later entries only decrease.

Test each slot on its $P_i$, take real parts, divide by $\sqrt{F_0}$ and add. The level-zero contribution is $\sum_{i<j}(x_i x_j-y_i y_j)\le 3\mu^2$. Therefore
$$
 3\sqrt{F/F_0}\,\mu\ \le\ 3\mu^2+(4/13)\sum_i(1-x_i^2)
 \ \le\ 3\mu^2+(12/13)(1-\mu^2).
$$
Since $\mu=1$ was excluded, this gives $\mu\le4/9$ (automatic for $\mu\le0$).

Now fix **any** basis of this volume and one slot of half-degree $k$. The following table also lists upper bounds $r$ for $r_{ij,1}$ in the other two slots:
$$
\begin{array}{c|ccc}
 k&h_k&r&D_k\\\hline
 3&65/100&60/100&29/10\\
 4&57/100&49/100&31/10\\
 5&52/100&41/100&32/10
\end{array}
$$
We claim $|\langle P_k,X_{2k}\rangle|<h_k$. Otherwise set this coefficient real $x\ge h_k$ by allowed phases. Write $y,z$ for the other two complex coefficients. Testing that slot gives
$$
 x\le \operatorname{Re}(yz)+r\sqrt{(1-|y|^2)(1-|z|^2)}
 \le r+(1-r)\operatorname{Re}(yz).
$$
Varying the last phases oppositely makes $\operatorname{Re}(y+z)=|y+\bar z|\ge 2\sqrt{\operatorname{Re}(yz)}$. But $h_k+2\sqrt{(h_k-r)/(1-r)}>4/3$ in all three rows, contradicting the maximum sum.

# Two-form creation gap

We next prove $\|gB\|^2<D_k$ for $b=2k$ and any unit two-form $g$. Take a top eigenvector of the positive matrix representing this quadratic form in $g$, with eigenvalue $d$. Write $g$ in paired coordinates with nonnegative coefficients $r_i$ by [R], and let $S=\sum r_i$. Test the same matrix at $\omega/\sqrt{12}$ in these coordinates (an overall phase has no effect). Retaining this eigenvector, then using the level decomposition of $B$ (the top squared raising factor is $d_*=(k+1)(12-k)/12$, the next is $d_*-1$), yields
$$
 d S^2/12\le \|(\omega/\sqrt{12})B\|^2 \le d_*-1+h_k^2 .
$$

For a determinant sampled with probabilities the squared coefficients of $B$, let $W$ sum $r_i$ over whole pairs present, and $J,Q$ sum $r_i,r_i^2$ counting each single orbital as half a pair. We have
$$
 d\le\mathbb E\left[W\sum_{i\ {\rm empty}}r_i+
                    \sum_{i\ {\rm empty}}r_i^2\right]
 \le\mathbb E[J(S-J)+1-Q]\le 1+\frac{k S^2}{4(k+1)}.
$$
Indeed apply weighted Cauchy–Schwarz to the addition sum at each output, with weights $r_i$. On adding an empty pair $i$ to the input, the output sum of eligible weights is $W+r_i$. This proves the first inequality, including zero weights. For the middle inequality $W\le J$ and the empty-pair sums are at most $S-J,1-Q$. For the last use $J^2\le kQ$ pointwise and maximize the resulting quadratic.
Combining, $d(d-1)(k+1)/(3k)\le d_*-1+h_k^2$. At $d=D_k$ the left exceeds the right by $19/720,407/7500,57/1250$, respectively, proving the gap.

# Coordinates for the certificate

Here and below $A,B,C$ again denote a permutation of the three forms. In subscripts we also use degrees in place of forms. Write
$$
 T_i(A,C)=\operatorname{Tr}(R_i(A)R_i(C)),\qquad
 S_r(A,C)=\sum_{|I|=r}\|A\iota_I C\|^2,\quad \iota_I=L_{e_I}^* .
$$
For any pair of inputs of degrees $p\le q$, including identical inputs, use nonnegative weights $m_{pqj}$, $0\le j\le p$, of sum one in each pair. In diagonal blocks keep just even $j$; in mixed blocks keep **both** parities. For the two orders $a,c$ of $p,q$ the coefficients of these weights are
$$
 \begin{aligned}
 T_i(a,c):\quad &t_i(j)=\sum_{l=0}^i(-1)^l\binom{a-j}l\binom{c-j}l\binom j{i-l},\\
 S_r(a,c):\quad &s_r(j)=\binom{c-j}{c-r}\binom{a+c-j-r}{c-r}.
 \end{aligned} \tag{3}
$$
Use zero for out-of-range binomials. These are [D, (5)–(6)] with move length $c-r$. In particular $S_0(a,c)=\|AC\|^2$. We recall the derivation to fix conventions.

On the tensor product let $E=\sum L_{e_i}\otimes\iota_i$. By anticommutation $E^*E-EE^*=c-a$ in bidegree $(a,c)$. Split off $\ker E^*$ from $\operatorname{ran} E$ recursively; the squared norms of the orthogonal components of $A\otimes C$ coming from first degree $j$ in $\ker E^*$ give the weights. Indeed on such a starting vector $v$, $E^*E^h v=h(a+c-2j-h+1)E^{h-1}v$. Moving adjoints proves orthogonality, and squaring the norm after applying $E^{c-r}/(c-r)!$ gives the second formula. Exchanging the order gives the same weights, also clear from the symmetric inversion below. Fixing the second output determinant identifies this squared norm with $S_r$. By the split product formula and counting removals in the split columns,
$$
 S_r(a,c)=\sum_i(-1)^i\binom{c-i}r T_i(a,c) .
$$
Triangular inversion gives the first formula of (3), as checked in [D]. At $a=c$ for the same input, $T_a=1$ with coefficient $(-1)^j$, so the odd weights vanish.

For $0\le i\le5$ define symmetric three-by-three matrices (indices in degree order)
$$
 M_i(a,c)=T_i(a,c)-\sum_{l<i}
 \frac{\binom{a-l}{i-l}\binom{c-l}{i-l}}{\binom{24-2l}{i-l}}M_l(a,c).
 \tag{4}
$$
They are positive semidefinite by [D, (7)]: take the Gram matrices of the components of the reductions in the kernel of common-index contraction $\mathcal C(K)=\sum_i\iota_i K\iota_i^*$.
Indeed $\mathcal C R_i(A)=(a-i+1)R_{i-1}(A)$, and $[\mathcal C,\mathcal C^*]=24-2l$ on operators of degree $l$. Thus the divided lift $(\mathcal C^*)^{i-l}/(i-l)!$ of a kernel component has squared norm factor $\binom{24-2l}{i-l}$ and coefficient $\binom{a-l}{i-l}/\binom{24-2l}{i-l}$ in $R_i(A)$ by contracting back. Different starting degrees are orthogonal, giving (4).

We also use two scalar transfers:
$$
 \begin{aligned}
 F_0 T_6(6,8)&\le(7/2) S_0(6,6),\\
 F_0 T_6(6,10)&\le(70/11) S_0(6,6).
 \end{aligned} \tag{5}
$$
For instance $\|L_{X_6}^*X_8\|^2=T_6(6,8)$ and norming the eight-form slot gives $F T_6(6,8)=\|X_6^2 X_{10}\|^2$. Bound the right by $F_{156}\|X_6^2\|^2$ and use $F_{156}=7/2$ [R]. Similarly $F T_6(6,10)=\|X_6^2 X_8\|^2$ and $F_{246}/F\le(70/11)/F_0$ by (1).

# Joint contraction matrices

Take $a<c$ and the remaining degree $b$. We use $r=2,4$, and also $r=1$ when $b=10$. Regard the following maps as matrices on **conjugated** $r$-form inputs, i.e. specify their columns on determinants:
$$
 H_A(I)=(\iota_I A)C/\sqrt F,\quad
 H_C(I)=A(\iota_I C)/\sqrt F,\quad V(I)=\iota_I(AC)/\sqrt F .
$$
Write $P=AC/\sqrt F$, a signed conjugate complement of $B$. Then
$$
 V^*H_A=\overline{R_r(A)},\quad
 V^*H_C=\overline{R_r(C)},\quad
 V^*V=\overline{R_r(P)} .
$$
For the first formula move the removal on $AC$ to multiplication on the second argument. The $(I,J)$ entry becomes $\langle AC,(e_I\iota_J A)C\rangle/F=\langle A,e_I\iota_J A\rangle$ by norming. Similarly for $C$, since $a$ is even. Also $\|V\|_{\rm op}^2=\max_{\|g\|=1}\|g B\|^2$ by complementation.

The Hilbert–Schmidt Gram matrix $Z$ of these three images under $V^*$ has top two-by-two block $(T_r(i,j))_{i,j=a,c}$, with
$$
 Z_{13}=S_{a-r}(b,a),\quad Z_{23}=S_{c-r}(b,c),\quad
 Z_{33}=\sum_{i=0}^r(-1)^i\binom{24-b-i}{r-i}S_{b-i}(b,b).
$$
Indeed $\operatorname{Tr}R_i(P)R_i(W)=S_{\deg W-i}(B,W)$ by summing the creation norm against split columns of $W$. Take $W=P$, $i=r$ and expand $S_{24-b-r}(B,P)$ by (3)'s alternating sum, then use this identity with $W=B$.

The Gram matrix of $H_A,H_C,V$ before applying $V^*$ is
$$
 \mathcal A=\begin{pmatrix}G/F&n\\n^t&d\end{pmatrix},\qquad
 n=\begin{pmatrix}\binom ar\\\binom cr\end{pmatrix},\qquad d=\binom{24-b}r ,
$$
by tracing the three identities. Here
$$
 G_{11}=S_r(c,a),\quad G_{22}=S_r(a,c),\quad
 G_{12}=G_{21}=\sum_{i=r}^a(-1)^i\binom ir T_i(a,c).
 \tag{6}
$$
For clarity we check the cross sign. Write $A_{IJ}=\langle e_I e_J,A\rangle$ and similarly for $C$. In $\langle(\iota_I A)C,A(\iota_I C)\rangle$ group the matched indices in the left and right determinants into blocks $(U,J,K,W)$ and $(U,K,J,W)$, respectively. If $|J|=k$, their sizes in the first order are $a-r-k,k,r+k,c-r-k$. The summand is
$$
 (-1)^{k(r+k)} \overline{A_{IUJ} C_{KW}}\ A_{UK} C_{IJW}.
$$
Here $U$ matches the first factor to the first, $J$ the first to the second, $K$ the second to the first and $W$ the second to the second. For this expansion the individual blocks are increasing and not required to be disjoint across factors: it is the Laplace expansion of the determinant of inner products between the two concatenated lists. Thus repeated indices across factors cancel automatically. Equivalently choose the two splits of the left lists and the two splits of the right lists; each matched minor forces the corresponding increasing blocks equal. The sorting signs within lists are absorbed in the displayed coefficients, leaving the block interchange.

Reorder the $A$ subscripts to $IJU,KU$. The exponent becomes $k(r+k)+(a-r-k)(r+2k)\equiv r+k\bmod 2$. Now sum also over $I$: the combined index $IJ$ of size $i=r+k$ occurs $\binom ir$ times with the same sign, since the sorting sign occurs twice. The remaining sum is precisely $T_i(a,c)$, proving (6).

Put $H=G-Fnn^t/d$, positive semidefinite by projecting off $V$, and $v=(n^t,d)^t$. The following matrices must all be positive semidefinite:
$$
 \begin{aligned}
 Q_{b2}&=D_{b/2}\left(\frac{H\oplus 0}{F_0}+\frac{vv^t}{d}\right)-Z,\\
 Q_{br}&=\frac{\gamma_{br}}{F_0} H-J^t ZJ,\qquad
 J=\begin{pmatrix} I_2\\-n^t/d\end{pmatrix},\qquad r=1,4 .
 \end{aligned} \tag{7}
$$
Here $\gamma_{10,1}=1$ and $\gamma_{6,4},\gamma_{8,4},\gamma_{10,4}$ are respectively $60/11,70/11,147/22$.

Indeed $Z\preceq\|V\|_{\rm op}^2\mathcal A$ by the norm bound on each linear combination of the three maps in Hilbert–Schmidt norm. For $r=2$ use the creation gap, and increase $\mathcal A$ by changing $H/F$ to $H/F_0$ in its decomposition as in (7). For $r=1,4$ apply the congruence by $J$ first, leaving $J^t\mathcal A J=H/F$. At $r=1$ creation has squared norm at most one; at $r=4$ we have $\|V\|_{\rm op}^2\le F_{2,b/2,10-b/2}\le \gamma_{b4}F/F_0$ by (1). This last projection permits using relative comparisons throughout.

# Integer certificate

Take the constant coordinate $e=1$ and the 38 coordinates in (3), in blocks
$$
 (6,6),(6,8),(6,10),(8,8),(8,10),(10,10).
$$
For clarity in forming linear rows, use $F=S_0(6,8)$ everywhere, including in $H$. In (7) multiply the term $vv^t/d$ by $e$. The following lines specify one linear functional of these 39 coordinates.

* Line 1 multiplies the six block sums minus $e$, in order.
* Line 2 multiplies $S_0(6,10)-F$, $S_0(8,10)-F$, then $\sum_c T_1(a,c)-a e$ for $a=6,8,10$ (sum over **all** three degrees).
* Line 3 multiplies the two right sides minus left sides of (5), then $F-F_0e$.
* The next five lines give matrices to pair with $M_1,\ldots,M_5$. The final seven give matrices to pair with $Q_{br}$ in the order
$$
 (8,2),(8,4),(10,1),(10,2),(10,4),(6,2),(6,4).
$$
Each matrix line gives the upper triangle in row order, reflected across the diagonal. Pair by trace of the product, counting off-diagonal terms twice. **Add** all these scalar products. Here are the integers, also in sharp24.txt.

~~~
    -155442629 -2314806938 -2144697144 15253375 -3701646182 -543974733
    -524238523 -79242331 360489765 348313165 311363225
    7919059 6581634 113967652
    177464 -1744626 1567164 17153857 -15409229 13842067
    146497643 -45516122 -48417246 104932217 -61062065 79797727
    68810436 21369611 20601162 6637129 6397605 6168124
    1807065 -4166402 2035241 9606145 -4692494 2292233
    25696947 10010391 1782435 3899750 694267 123695
    72055288 57697086 -27209211 46200095 -21787372 10274648
    23882183 -5448539 1243045
    95943078 -71957307 53967982
    96516458 91605407 -37894376 86944544 -35966277 14878148
    31963501 -12204152 4659734
    6275575 7452650 -3014938 8850675 -3580471 1448459
    1038857 -720218 499315
~~~

This functional must be nonnegative. The first two lines give zero, the third uses positive multipliers, and the twelve integer matrices are positive definite (all leading principal minors are positive). But direct substitution gives constant coefficient
$$
 -119360464845353/2450448
$$
and the **maximum** of the 38 other coefficients is
$$
 -1751703125/1740124386 .
$$
This contradicts nonnegative masses, since $e=1$. The contradiction proves the theorem, including the equality assertion.

To reproduce the finite arithmetic, evaluate the functional on each coordinate vector separately. At the constant vector set all traces and all $S$ to zero. At any mass coordinate set $e=0$, use the two binomial sums (3) for its unordered block and set all other blocks to zero. Form (4) in ascending order, then (6)–(7), using the stated expression for $Z$, and take the indicated dot products. Only integer and rational arithmetic is needed.

The standard-library script verifysharp24.py does these steps and the principal minor tests. A separate SymPy replay, replaysharp24.py, computes the traces by triangular inversion, checks the cross coefficient by a different binomial expression and uses the lifted complement for $Z$. It also checks the scalar thresholds and rejects eight altered certificates. The script checksharp24.py tests complex examples by determinant arithmetic. These auxiliary checks and the exploratory numerical search are not needed for the proof.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/c63074ba9ef481bd1b7326d85a442afbc377e0c9) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp 22-orbital results](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/sharp22.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/extension.pdf); [B] [Balanced 24-orbital theorem](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/balanced24.pdf); [U] [Two six-forms](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/upper24.pdf); [T] [Two ten-forms](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/ten24.pdf); [M] [Two mixed comparisons](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/mixedcuts24.pdf); [D] [Reduction to a single triple](https://github.com/DelicateNorman/pc-90157/blob/c63074ba9ef481bd1b7326d85a442afbc377e0c9/reduction24.pdf).
