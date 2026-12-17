---
title: "Yang pairing for the exterior product of two four-forms in every even dimension"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · extension of the twelve-orbital result"
---

# Result

Let $V=\mathbb C^{2m}$, $m\ge5$. Use the orthonormal ordered determinant basis, inner product linear in the second slot and ordinary exterior multiplication, written by juxtaposition. In a common orthonormal basis put
$$
 p_i=e_{2i-1}e_{2i},\qquad
 P_j=\binom mj^{-1/2}\sum_{|S|=j}\prod_{i\in S}p_i .
$$

**Theorem.** For arbitrary complex unit four-forms $X,Y$,
$$
 \boxed{\displaystyle \|XY\|^2\le F_m=\frac{6(m-2)(m-3)}{m(m-1)}.}
 \tag{1}
$$
Equality holds exactly for $X,Y$ equal up to phases to $P_2$ in a common basis. The sharp upper bound on the largest eigenvalue of the four-particle reduction of eight fermions (trace $70$) is $F_m$, attained exactly on the unitary and phase orbit of $P_4$. This also settles the permutations of the half-degrees $(2,2,m-4)$ in the trilinear version of [Q]. It does not settle all triples.

Indeed $P_2^2=6\sqrt{\binom m4}\,P_4/\binom m2$ by counting splits. The case $m=5$ follows from the two-particle theorem [R] by complementation, and $m=6$ is proved in the companion paper [T]. Our main argument here covers $m\ge7$. The middle-degree estimate of [T] cannot be used directly there. Instead we test stationarity against a square and control a signed third moment by its three lower moments.

# A split identity

For a four-form $X$ write $X_j$ for the matrix with rows indexed by $j$-subsets $I$, columns by $(4-j)$-subsets $J$, and entries $\langle e_I e_J,X\rangle$. Thus $X_{4-j}=(-1)^j X_j^T$. Define $K=X_2$, a complex symmetric matrix, and $\rho=X_1 X_1^*$, the one-particle density of $X$.

For any unit four-form $X$ and arbitrary four-form $H$, we have
$$
 \langle XH,X^2\rangle
 =2\langle H,X\rangle
 -2\operatorname{Tr}(H_1^*\rho X_1)
 +\operatorname{Tr}(H_2^* K K^* K).
 \tag{2}
$$
To see the normalizations, expand the left side by splitting the two factors on the right between the two factors on the left. In a term of split size $j$, the first and second left factors use $(I,J)$ and $(L,M)$ respectively, with $|I|=|M|=j$, $|J|=|L|=4-j$. The two right factors use $(I,L)$ and $(J,M)$. The summand is
$$
 (-1)^{(4-j)^2}\overline{(X_j)_{I,J}}\,
 \overline{(H_{4-j})_{L,M}}\,(X_j)_{I,L}(X_{4-j})_{J,M}.
$$
Here summing without requiring disjointness **between** the two left factors is valid by antisymmetry on the right: for a fixed pair of left determinants, the sum over splits is the coefficient on their ordered concatenation, zero if any index repeats. Equivalently expand the determinants of their pairings with the two right determinants by Laplace expansion. There is one term per split, with the sign for swapping the $J,L$ blocks and the internal signs built into the matrix entries.

Replace $H_{4-j},X_{4-j}$ by the signed transposes of $H_j,X_j$ in this summand; the two transpose signs cancel. The sum at $j$ is $(-1)^j\operatorname{Tr}(H_j^* X_j X_j^* X_j)$. Transposition makes the contributions at $j$ and $4-j$ equal, and $j=0$ gives $\langle H,X\rangle$. This proves (2).

# A norming pair

Let $F$ be the maximum squared norm of $XY$. It is attained with $Y=X$: polarize
$4XY=(X+Y)^2-(X-Y)^2$
and apply the parallelogram identity. For any maximizing diagonal input $X$, the map $H\mapsto XH$ attains its squared operator norm $F$ at $X$. Thus
$$
 \langle XH,X^2\rangle=F\langle H,X\rangle .
 \tag{3}
$$

Take a Takagi factorization
$$
 K=\sum_{\alpha=1}^{\binom{2m}2} s_\alpha v_\alpha v_\alpha^T,\qquad
 s=s_1\ge s_2\ge\cdots\ge0,\qquad g=v_1 ,
$$
with orthonormal two-forms $v_\alpha$. In particular $K\bar g=sg$, $s>0$. This factorization follows by taking a unit vector maximizing $|v^*K\bar v|$ (equal to the operator norm by symmetric polarization), choosing its phase for a nonnegative value and using equality in Cauchy–Schwarz. In an orthonormal basis starting with that vector, unitary congruence separates the first diagonal entry by symmetry. Iterate on the complement.

Choose the orbital basis so $g=\sum_i t_i p_i$ is real with $t_i\ge0$, $\sum_i t_i^2=1$, by the standard two-form decomposition (see [T] or [R, Lemma 5.7]). In fact if $U$ has the new orbitals as columns and $W=\wedge^2 U$, the coordinates change by $K\mapsto W^*K\bar W$ and $v_\alpha\mapsto W^*v_\alpha$. Thus the Takagi equations persist. Write
$$
 G_{ij}=\langle e_i e_j,g\rangle,\quad
 D=\wedge^2G,\quad x=s^2,\quad r=\sum_i t_i^4,\quad
 t=\operatorname{Tr}(\rho GG^*) .
$$
Here $\wedge^2 G$ denotes the matrix of two-by-two minors, not exterior multiplication by $g$. It is real symmetric since $G^T=-G$. We have
$$
 s=\langle g^2,X\rangle,\qquad
 x\le\|g^2\|^2=2(1-r),\qquad 1/m\le r<1.
 \tag{4}
$$
Indeed $\langle g^2,X\rangle=g^*K\bar g$.

We also need a lower bound for $t$. Set $q_i=t_i^2$ and let $P(i)$ denote the sum of squared coefficients of $X$ on determinants containing both orbitals of pair $i$. The $p_i$ coordinate of $Kg=sg$ gives
$$
 x q_i=\left|\sum_{j\ne i} t_j\langle p_i p_j,X\rangle\right|^2
 \le (1-q_i)P(i).
$$
Each orbital of pair $i$ has occupation at least $P(i)$. Since $GG^*$ has entries $q_i$ twice on its diagonal and zero off diagonal,
$$
 t\ge2x\sum_i\frac{q_i^2}{1-q_i}
 \ge\frac{2xr}{1-r}.
 \tag{5}
$$
The last step is Jensen for $u/(1-u)$ with weights $q_i$ and arguments $q_i$.

# The test $H=g^2$

By direct expansion,
$$
 H_1 X_1^*=2s GG^*,\qquad H_2=2(gg^T-D).
 \tag{6}
$$
For the first equation let $\iota_i$ remove orbital $i$ (adjoint to left insertion) and let $L_g$ be left exterior multiplication. The $ij$ entry on the left is $\langle\iota_j X,\iota_i H\rangle$. Now $\iota_i H=2(\iota_i g)g$, $L_g^*X=K\bar g=sg$, and removal commutes with the even operator $L_g^*$. This gives $2s\langle\iota_j g,\iota_i g\rangle$. For the second identity the entry at $(ij,kl)$ of $H_2$ is
$2(G_{ij}G_{kl}-G_{ik}G_{jl}+G_{il}G_{jk})$.

Taking the matrix inner product of $H_2$ with $K$ counts every term of $\langle H,X\rangle$ six times, so $6s=2s-2\operatorname{Tr}(D K)$. Combining (2), (3) and (6), using $\rho=X_1 X_1^*$, yields
$$
 \operatorname{Tr}(D K)=-2s,\qquad
 F=2-4t+2x-\frac{2}{s}\operatorname{Re}\operatorname{Tr}(D K K^* K) .
 \tag{7}
$$
In fact the last trace is real here; taking real parts will let us treat complex Takagi vectors directly.

# A third moment estimate

On the determinant basis $|D|$ is diagonal with entries $t_i t_j$ on the two-orbital determinant drawn from pairs $i,j$, allowing $i=j$. This follows from $D^*D=\wedge^2(G^*G)$. Moreover $Dp_i=t_i^2 p_i$. Define
$$
 w_\alpha=v_\alpha^* |D|v_\alpha,\qquad
 b_\alpha=\operatorname{Re}(v_\alpha^T D v_\alpha).
$$
Then $|b_\alpha|\le w_\alpha$ by real orthogonal diagonalization of $D$ and the triangle inequality, and $b_1=w_1=r$.

For each $\alpha\ge2$ place masses $(w_\alpha-b_\alpha)/2$ at $s_\alpha$ and $(w_\alpha+b_\alpha)/2$ at $-s_\alpha$. Write $M_j$ for the moments of orders $0$ through $3$ of this positive measure on $[-s,s]$. We claim
$$
 \begin{aligned}
 M_0&\le 2m-1-r, & M_1&=s(2+r),\\
 M_2&\le \tfrac32t-xr, &
 M_3&=s^3r-\operatorname{Re}\operatorname{Tr}(D K K^* K).
 \end{aligned}
 \tag{8}
$$

Indeed $\operatorname{Tr}|D|=1+4\sum_{i<j}t_i t_j=2(\sum t_i)^2-1\le 2m-1$, proving the mass bound after deleting the first vector. The odd moments follow from (7) since $KK^*K$ has the same Takagi vectors with cubed singular values. For the second moment,
$$
 M_2+xr=\operatorname{Tr}(|D|KK^*) .
$$
Write $d_i$ for the entry of $GG^*$ at orbital $i$. The diagonal of $KK^*$ at $ij$ is the probability of occupying both orbitals in $X$. Weight it by $\sqrt{d_i d_j}\le(d_i+d_j)/2$ and sum over $i<j$. Each occupied orbital has exactly three partners in each four-subset. The resulting sum is bounded by $\tfrac32\sum_i d_i\rho_{ii}=\tfrac32 t$, proving (8).

Set $h=1/(m-1)$. For each support point $u$ use
$$
 (s-u)(u-hs)^2\ge0.
$$
Integration and (8) give
$$
 \frac{M_3}s\le (1+2h)M_2-(2h+h^2)s M_1+h^2x M_0
 \le(1+2h)(\tfrac32 t-xr)-(2h+h^2)x(2+r)+h^2x(2m-1-r).
$$

# Closing the estimate

Substitute into $F=2-4t+2x-2xr+2M_3/s$ from (7)–(8), and use $m=1+1/h$:
$$
 F\le 2+\big(2-4h-2h^2-4(1+h)^2r\big)x+(6h-1)t .
 \tag{9}
$$
For $m\ge7$ one has $0<h\le 1/6$. The coefficient of $t$ is nonpositive (zero at $m=7$). By (4) and (5), $r\ge h/(1+h)$ and $t\ge 2hx$. Hence
$$
 F\le2+(2-10h+6h^2)x
 \le2+(2-10h+6h^2)\frac{2}{1+h}
 =\frac{6(m-2)(m-3)}{m(m-1)} .
$$
For clarity, the gap between $F_m$ and the right side of (9) is exactly
$$
 (2-10h+6h^2)\left(\frac{2}{1+h}-x\right)
 +4(1+h)^2x\left(r-\frac1m\right)
 +(1-6h)(t-2hx).
$$
The coefficient $2-10h+6h^2$ is decreasing on this interval and at least $1/2$. Thus at equality $x=2/(1+h)$, and (4) forces $r=1/m$ and $X$ proportional to $g^2$. All $t_i$ are equal, so $X$ is a paired $P_2$ up to phase. This argument includes $m=7$ without needing equality in (5). For $m=6$ the sign in (9) would go the other way, which is why we use [T] for that case.

# Equality for two different inputs and for states

Suppose first that $m\ge7$ and $\|XY\|=\sqrt{F_m}$. The inequalities
$$
 4\|XY\|\le\|(X+Y)^2\|+\|(X-Y)^2\|
 \le\sqrt{F_m}\big(\|X+Y\|^2+\|X-Y\|^2\big)=4\sqrt{F_m}
$$
are equalities. At least one of $X\pm Y$ is nonzero. Its normalization is a diagonal maximizer, and its square is parallel to $XY$ by equality in the triangle inequality. In particular $\Psi=XY/\sqrt{F_m}$ is $P_4$ up to phase in some basis.

For a unit eight-form $\Psi$ let $A_{I,J}=\langle e_I e_J,\Psi\rangle$ on increasing four-subsets. Then
$$
 \lambda_{\max}(AA^*)=\max_{\|U\|=\|W\|=1}|\langle UW,\Psi\rangle|^2
 \le F_m,
$$
since the contraction in coefficients is $u^*A\bar w$. The matrix $AA^*$ is the four-particle reduction of trace $\binom84=70$. Any equality state is parallel to some maximizing product $XY$ by Cauchy–Schwarz, and $P_4$ indeed attains equality.

For $\Psi=P_4$ the top singular value of $A$ is simple. To see this, index a row by $I$ having $d$ whole pairs and $4-2d$ single orbitals. For a nonzero entry the column must complete the singles and add $d$ further whole pairs from the $m-4+d$ untouched pairs. This gives blocks $d=0,1,2$ with absolute row and column sums
$$
 \binom{m-4+d}{d}/\sqrt{\binom m4}.
$$
The first two are strictly smaller than the third, which equals $\sqrt{F_m}$. These sums bound the respective operator norms. In the last block all nonzero entries have the same sign: entire pairs commute. Up to scale this is the disjointness matrix on two-subsets of $m$ elements. Its square has strictly positive entries, since even the union of two such subsets leaves at least two unused elements. By Perron–Frobenius the constant vector on the block, i.e. $P_2$ after normalization, spans the top singular space. Hence both $X$ and $Y$ must equal $P_2$ up to phases in this basis. The same conclusions for $m=6$ are in [T].

For any $m\ge5$, signed complementation with conjugation identifies a unit $(2m-8)$-form $Z$ with a unit eight-form $\Psi$ via $[WZ]=\langle\Psi,W\rangle$, where brackets take the unit volume coefficient. This sends $P_{m-4}$ to $P_4$ up to phase. The top-degree product of the three even forms is symmetric under permutations, giving the stated other cuts. For the four-of-eight cut the trace-one answer is $F_m/70$.

# The two-particle endpoint $m=5$

Here is a direct check of this known case [R], including equality. Test $[gXY]$ with a unit two-form $g$ in the paired basis above. It suffices to bound $\|gX\|^2$ by $9/5$. Decompose $X$ by the exact set of singly occupied orbitals. Different sectors stay orthogonal after multiplication by $g$ because single occupations do not change. In a sector with $b$ whole pairs, $b=0,1,2$, there are $4-2b$ singles, leaving $2b+1$ available pairs. Use a unit input $(a_I)$ on the $b$-subsets of these pairs and normalize the available $(t_i)$ to unit norm; this only increases the output norm (zero available weight is trivial). Whole pairs commute past singles. Write
$$
 B=\sum_{|I|=b}|a_I|^2\sum_{i\in I}t_i^2,\qquad
 L=\sum_{|T|=b+1}\left|\sum_{i\in T}t_i a_{T\setminus\{i\}}\right|^2.
$$
The diagonal terms sum to $1-B$. Cauchy–Schwarz gives $L\le(b+1)(1-B)$. Also, in each $T$, abbreviate $a_{T\setminus\{i\}}$ by $a_{-i}$ and bound each cross term by
$$
 2t_i t_j\operatorname{Re}(\overline{a_{-i}}a_{-j})
 \le t_j^2 |a_{-i}|^2+t_i^2|a_{-j}|^2.
$$
This sums to at most $(b+1)B$ for the cross terms, since each $I$ has $b+1$ possible added indices. Thus $L\le1+bB$. Intersecting the two bounds yields $L\le(b+1)^2/(2b+1)$, which reaches $9/5$ only for $b=2$.

At equality $X$ lies entirely in that sector. In every triple $T$ the three quantities $t_i a_{-i}$ agree and also $t_j|a_{-i}|=t_i|a_{-j}|$. Some triple has nonzero output, so its weights are equal and positive and all three coefficients are nonzero. Replacing one index by any outside index, the shared nonzero coefficient and the second equality force the new weight to be positive. The first equality then makes the new triple nonzero too. Since triples are connected by these replacements, all weights are equal and all coefficients agree. Hence $g=P_1$ and $X$ is $P_2$ up to phase. Equality in $|[gXY]|\le\|gX\|$ forces $Y$ to be the conjugate complement of the normalized $gX$ up to phase, again $P_2$. As above this classifies the eight-form as well.

# Sources and scope

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and our [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). The earlier overlap estimate there was local or conditional. Neither an overlap assumption nor a pairing hypothesis on the inputs is used here.
* [T] Zhang and Cui, [The sharp four-particle reduction of eight fermions in twelve orbitals](https://github.com/DelicateNorman/pc-90157/blob/be149724e1907e8b998eed0d8aa2fff5e2ee00cc/proof.pdf), companion proof in this repository, first version of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). We use its $m=6$ theorem, including its equality cases.
* [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7. At $m=5$, permute the top degrees $4,4,2$ to use the two-of-six cut on ten orbitals. Multiply the trace-one answer in Theorem 5.5 by $\binom62$: the result is $9/5=F_5$.
* For comparison see Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 (leading order); and Luo, [On Maximum Norm of Exterior Product and A Conjecture of C.N. Yang](https://arxiv.org/pdf/1409.3931v4), Section 2, Theorems 1 and 2 (restricted classes). See [T] for additional context and references.

All estimates above are analytic. The parameter range in (1) corresponds to $n=4,k=2$ in [Q], or a permutation of the three half-degrees. No claim is made for the remaining general case.
