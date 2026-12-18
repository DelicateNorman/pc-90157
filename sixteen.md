---
title: "Yang pairing for every even cut of fourteen and sixteen fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The result

On $\mathbb C^{2m}$ take ordinary exterior multiplication, increasing determinants orthonormal, and inner products linear in the second variable. In an orthonormal basis put
$$
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},\qquad
 P_j=\omega^j\big/\left(j!\sqrt{\binom mj}\right).
$$

**Theorem.** Let $(r,k)$ be $(3,4),(3,5)$ or $(4,4)$ and let $m>r+k$. For arbitrary unit complex forms of degrees $2r,2k$,
$$
 \|XY\|^2\le f=\binom{r+k}r\binom{m-k}r\bigg/\binom mr. \tag{1}
$$
The maximizers are $P_r,P_k$ in a common basis, up to individual phases. This gives all permutations of $(r,k,m-r-k)$ in [Q].

In particular for $n=7,8$ and **every** $1\le t<n<m$, the sharp upper bound on the largest eigenvalue of the $2t$-particle reduction of $2n$ fermions at trace $\binom{2n}{2t}$ is
$$
 \binom nt\binom{m-n+t}t\bigg/\binom mt ,
$$
with equality exactly on the unitary and phase orbit of $P_n$. Indeed $t=1,2$ follow from [R, Theorem 5.5] and [A]; transpose the split for $t>n/2$. Together with [B] this covers all even cuts through sixteen particles. We do not resolve the general variable-degree conjecture.

**Scope of the new argument.** We prove (1) for every $m\ge28$ by combining two- and four-particle bounds on different removal maps. This range is independent of all finite tables from the earlier work. To obtain the stated theorem for smaller $m$ we use the following previous results, including their equality classifications; see the [index at the preceding version](https://github.com/DelicateNorman/pc-90157/blob/b5e1c66140c2411ae0ca607b142fd3362b5ec340/README.md).

* For $m-r-k=1,2$ use [R] and [A]; for $(3,3,l)$ use [B]. For $m=11$ the other sorted triple is $(3,4,4)$, treated in **sharp22**.
* For $m=12$ use **sharp24** for $(3,4,5)$ and **balanced24** for $(4,4,4)$. For $m=13$ use **sharp26** for $(3,4,6),(3,5,5),(4,4,5)$. For $m=14$ use **upper28** for $(3,4,7),(4,4,6)$ and **joint28** for $(3,5,6)$.
* For $15\le m\le27$ use **cross42**, **cross46**, **cross48**, **cross52**, **cross54**, respectively for $15$–$21$, $22$–$23$, $24$, $25$–$26$, $27$. Neither exception in the first theorem of **cross54** is needed.

# Positions and traces

Assume $m\ge28$. Number the three positions $0,1,2$, with half-degrees $j=(r,k,m-r-k)$ and actual degrees $b=2j$. Write $N=2m$. Maximize the squared absolute coefficient of unit volume in $A_0 A_1 A_2$ over three unit forms of these degrees, obtaining $F$. By signed conjugate complementation $*$ of the last position this equals the maximum in (1); fixing that position first gives the largest squared singular value of the split of $*A_2$, as in [Q]. Volume also explains the permutation assertion. Counting partitions into whole pairs shows $F\ge f>0$ on the trial powers; their complements are the complementary powers up to phase.

In the case $r=k=4$ fix the third position of **any** maximizing triple. By $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram identity, the supremum for this fixed position on unit inputs is attained also on a diagonal pair. For this case take $A_0=A_1$ henceforth, without making any change to $A_2$. We will recover all original maximizers at the end.

Rephase for positive volume. Norming each position at a maximum gives $A_s A_t=\sqrt F\,*A_a$ whenever $s,t,a$ are distinct. For a form $A$ of degree $b_A$ write $A[h]$ for the matrix of $\langle e_I e_J,A\rangle$ with $|I|=h$, $|J|=b_A-h$, and $R_h(A)=A[h]A[h]^*$. Use
$$
 T_h(s,t)=\operatorname{Tr} R_h(A_s)R_h(A_t),\qquad
 S_q(s,t)=\sum_{h=0}^{\min(b_s,b_t)}(-1)^h\binom{b_t-h}q T_h(s,t).
$$
The star on a matrix denotes adjoint. Here $T_0=1$, $T_h(s,s)=T_{b_s-h}(s,s)$ by transposition, and binomials outside their range are zero for nonnegative upper index. By the determinant expansion [A, (2)],
$$
 S_q(s,t)=\sum_{|I|=q}\|A_s(\iota_{e_I} A_t)\|^2,\qquad F=S_0(0,1),
$$
where $\iota_g$ is adjoint to multiplication by $g$. In fact the Laplace expansion of a squared exterior product exchanges $h$ indices with sign $(-1)^h$, yielding $T_h$; for the removals there are $\binom{b_t-h}q$ choices outside the exchanged set.

Occupation of a unit orbital acts as a derivation on the volume product. Pairing each term with volume and using norming gives $\sum_s R_1(A_s)=I$. Consequently these five rows vanish:
$$
 E_s=\sum_{t=0}^2T_1(s,t)-b_s\quad(0\le s\le2),\qquad
 E_3=S_0(0,2)-F,\quad E_4=S_0(1,2)-F .
$$

# Nonnegative projections

We recall the constructions from [A, C]. All pairs $s<t$ here have $b_s\le b_t$ and $b_s+b_t\le N$. Define $w_i(s,t)$ in increasing order of $i=0,\ldots,b_s$ by
$$
 S_i(s,t)=\sum_{h=0}^i\binom{b_t-h}{i-h}
                \binom{b_s+b_t-i-h}{b_s-h} w_h(s,t). \tag{2}
$$
These are nonnegative. Writing $L_g$ for multiplication, set $E=\sum_v L_{e_v}\otimes\iota_{e_v}$. The commutator $[E^*,E]=q-p$ at bidegree $(p,q)$ splits the tensor product into orthogonal strings starting in $\ker E^*$ at $(h,b_s+b_t-h)$. To see this, split off the kernel and the range of $E$ recursively. On a starting vector $V$,
$$
 E^*E^d V=d(b_s+b_t-2h-d+1)E^{d-1}V,
$$
so starts at different levels are orthogonal after lifting to the same bidegree. The squared norms of the components of $A_s\otimes A_t$ are $w_h$: applying $E^{b_t-i}/(b_t-i)!$ multiplies each squared norm by the coefficient in (2), and grouping by the remaining second determinant gives $S_i$. The triangular diagonal is positive.

Define by descending recursion
$$
 Q_h(s,t)=T_h(s,t)-\sum_{i=h+1}^{b_s}
 \frac{\binom ih^2}{\binom{N-b_s-b_t+2i}{i-h}}Q_i(s,t)\ge0.
$$
In ascending order use the matrices on all three positions
$$
 M_h(s,t)=T_h(s,t)-\sum_{i=0}^{h-1}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}} M_i(s,t),
 \qquad 0\le h\le4 .
$$

Indeed on maps from exterior degree $q$ to degree $p$, contraction $\mathcal C Y=\sum_v\iota_{e_v}Y L_{e_v}$ and its adjoint have commutator $[\mathcal C,\mathcal C^*]=N-p-q$. With $\Pi$ the projection onto $\ker\mathcal C$, splitting into lifts as above gives, for $p+q\le N$,
$$
 \|Y\|_{\rm HS}^2=\sum_{i=0}^{\min(p,q)}
 \|\Pi\mathcal C^iY/i!\|_{\rm HS}^2\bigg/\binom{N-p-q+2i}i .
$$
The denominator is the squared norm factor for the divided lift of a kernel vector by $i$ levels, by the commutator. For $Y_h=A_s[h]^*A_t[h]$ we have $\|Y_h\|^2_{\rm HS}=T_h(s,t)$ and $\mathcal C Y_h=(h+1)Y_{h+1}$ by counting split indices. This yields $Q_h=\|\Pi Y_h\|^2_{\rm HS}$, also when the inputs coincide. Likewise $\mathcal C^{h-i}R_h(A_s)/(h-i)!=\binom{b_s-i}{h-i}R_i(A_s)$ gives $M_h$ as the real Gram of $\Pi R_h(A_s)$ by polarization. For $h=2,4$ use the positive semidefinite compression
$$
 J_h=D_h M_h D_h^t,\qquad
 D_h=\begin{pmatrix}-g_1/g_0&1&0\\-g_2/g_0&0&1\end{pmatrix},\quad
 g_s=\binom{j_s}{h/2}\binom{m-j_s}{h/2}.
$$
Index this two-by-two compression by $1,2$.

# Combining two removal orders

Fix the omitted position $a$; let $s<t$ be the other two. Write $p=m-j_a$ and $Z=*A_a=A_s A_t/\sqrt F$. For $h=2,4$ put
$$
 \lambda_h=\binom p{h/2}\binom{j_a+h/2}{h/2}\bigg/\binom m{h/2}.
$$
The inequality $R_h(Z)\preceq\lambda_h I$ follows from [R] for $h=2$ and the four-particle theorem [A] for $h=4$. All uses have $2<p<m$.

Let $P$ be the three-by-three trace matrix at order $h$ on $(A_s,A_t,Z)$. Its first two rows and columns use $T_h$; for the entries involving $Z$ use
$$
 \begin{aligned}
 H_i(y)&=\operatorname{Tr} R_i(A_y) R_i(Z)
         =\sum_{q=0}^i(-1)^q\binom{b_y-q}{i-q}T_q(y,a),\\
 \operatorname{Tr}R_h(Z)^2&=\sum_{i=0}^h(-1)^i\binom{2p-i}{h-i} H_i(a).
 \end{aligned} \tag{3}
$$
In fact $H_i(y)$ is the sum over $(b_y-i)$-index removals of the squared norms of the remaining $i$-forms multiplied by $A_a$: complementation turns that multiplication into contraction on $Z$, up to sign. Thus $H_i(y)=S_{b_y-i}(a,y)$. Apply the same argument to $Z$ in place of $A_y$ for the second line.

Define $v=(\binom{b_s}h,\binom{b_t}h)^t$, $d=\binom{2p}h$, and
$$
 \begin{aligned}
 x&=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),\\
 U&=\begin{pmatrix}S_h(t,s)&x\\ x&S_h(s,t)\end{pmatrix},
 \qquad B=\frac{U-(F-f)vv^t/d}{f}.
 \end{aligned}
$$
Our matrix estimate is
$$
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-\frac{P}{\lambda_h}\succeq0. \tag{4}
$$

To prove (4), consider the conjugate-linear maps on $h$-forms
$$
 B_s g=(\iota_g A_s) A_t/\sqrt F,\qquad
 B_t g=A_s(\iota_g A_t)/\sqrt F,\qquad Wg=\iota_g Z .
$$
Their real Hilbert–Schmidt Gram has upper block $U/F$. For the cross entry expand
$\sum_I\langle(\iota_{e_I} A_s) A_t,A_s(\iota_{e_I} A_t)\rangle$.
In the determinant pairing the left blocks are $(K,L),(M,H)$ and the right blocks $(K,M),(L,H)$, with $|M|=i$, $|L|=i-h$, $|K|=b_s-i$. The swap contributes $(-1)^{i(i-h)}=(-1)^i$. Grouping $(I,L)$ into one exchanged index of size $i$ gives the trace: moving $K$ past $L$ and $M$ in the two $A_s$ entries gives no net sign since $h$ is even. Sorting $(I,L)$ gives the same sign twice, and choosing $I$ inside this block contributes $\binom ih$. This extends the cross calculation in [A] to order four.

For $y=s,t$ use norming in position $y$ (the other input has even degree) to get
$$
 \langle Wg,B_y z\rangle
 =\langle A_y,g(\iota_z A_y)\rangle
 =\langle z,R_h(A_y)g\rangle .
$$
Replacing $B_y,A_y$ by $W,Z$ gives the analogous identity. Thus the last column is $(v^t,d)^t$. Projecting off $W$ gives $U/F-vv^t/d\succeq0$, so
$$
 B-U/F=(F/f-1)(U/F-vv^t/d)\succeq0 .
$$

Writing the maps as matrices acting on conjugate coordinates, left multiplication by the adjoint of the matrix of $W$ sends the three matrices to the transposed reductions. The squared operator norm of that left factor is $\|R_h(Z)\|_{\rm op}\le\lambda_h$. Apply this bound to each real linear combination in Hilbert–Schmidt norm to obtain (4).

We use these consequences:
$$
 \begin{aligned}
 G_a&=(I_2\mid -c)K_2(a)(I_2\mid -c)^t,
    &c&=\left(\binom{j_s}2,\binom{j_t}2\right)^t\bigg/\binom p2 ,\\
 L_a&=z^t K_4(a)z,
    &z&=\left(1,-\frac{\binom{j_s}3 j_t}{j_s\binom{j_t}3},
             \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t .
 \end{aligned} \tag{5}
$$
Index $G_a$ by $0,1$ in the order $s,t$. The vector $z$ annihilates both $(\binom q3)_q$ and $(q\binom q3)_q$ for $q=j_s,j_t,p$. These two cancellations motivate the choice of weights; validity of (5) only uses (4), for any choices of $c,z$.

# The three polynomial identities

The data **sixteen.json** contain integer polynomial multipliers in $u=m-28$, one list per key **34**, **35**, **44**, each polynomial in ascending powers starting at the constant term. The following ordered lists specify the identities completely. For a matrix row use one symmetric multiplier of the same size, listed by its lower triangle in row order (diagonal included). Take the trace pairing, counting off-diagonal entries twice.

For **34** and **35** the rows are:

1. $E_0,E_1,E_2,E_3,E_4,F-f$.
2. For $(s,t)=(0,1),(0,2),(1,2)$ in order, and within each pair $i=1,3,\ldots,b_s-1$ in order, append $w_i(s,t), Q_i(s,t)$ alternating.
3. $L_0,L_1,L_2$.
4. The top left two-by-two block of $M_1$, then $J_2$, then the two scalars $G_0(0,0),G_1(0,0)$, then $G_2,M_3,J_4$ as full matrices.

For **44** every row is scalar. Identify positions $0,1$ in the traces, including in $F=S_0(0,1)$. Use these rows:

1. $E_0,E_2,E_3,F-f$.
2. $w_i(0,2),Q_i(0,2)$ alternating for $i=1,3,5$ in order.
3. $L_0,M_1(0,0),J_2(2,2),G_0(0,0),G_2(0,0),J_4(2,2),Q_3(0,1),M_3(2,2)$.

**Identity and signs.** In each list the sum of the weighted rows is identically zero. Every multiplier from the row $F-f$ onward is strictly positive (positive definite for matrix rows) on $u\ge0$.

Here are finite verification instructions. Work with formal coordinates $1$ and the symmetric traces: on distinct inputs use all $T_i(s,t)$ for $1\le i\le\min(b_s,b_t)$; on a self-pair use $1\le i\le\min(4,j_s)$ and symmetry about $j_s$. In **44** the only distinct inputs are the common eight-form and position 2. Substitute $F=S_0(0,1)$ throughout.

* Compute every row as a vector over $\mathbb Q(u)$ by (2)–(5) and the recursions above. Let $D$ be the monic least common multiple of the reduced denominators of the entries. It has positive constant and no negative coefficient. Multiply the rows by $D$, take the weighted sum and check that all coefficients of all coordinates vanish.
* For each matrix multiplier form the matrix of coefficients at each power from zero to its degree. All its leading principal minors are strictly positive, including for the constant matrix; for scalar rows check each coefficient. These sign tests start at $F-f$. They imply the asserted signs for all $u\ge0$.

The counts and degrees are as follows. Here $d$ is the maximum entry degree after clearing the rows **before** weighting; $e$ is the maximum multiplier degree. Thus only powers through $d+e$ are needed in the cancellation check.

$$
\begin{array}{c|rr|rrr|r}
 (r,k)&\text{multipliers}&\text{coordinates}&\deg D&d&e&\text{minors}\\\hline
 (3,4)&49&32&28&32&70&2390\\
 (3,5)&51&34&34&38&91&3268\\
 (4,4)&18&17&27&31&39&503
\end{array}
$$

**verify16.py** performs these instructions. The construction used polynomial elimination on the coordinate equations and a numerical search over free coefficients. Only the integer polynomials and the displayed rational operations are needed for the proof. In particular no numerical tolerance is used in either test.

# Sharpness and all equality cases

At our chosen maximum the $E$ rows vanish and all other contributions are nonnegative. Hence $F=f$ and in particular $G_2(0,0)=0$. For the matrix case this uses the positive definite multiplier on $G_2\succeq0$.

Apply the norm estimate (4) at $a=2,h=2$ to $B_0-c_0 W$. This map is nonzero since its real inner product with $W$ is
$$
 \binom{2r}2-\binom r2\binom{2p}2\bigg/\binom p2
 =\frac{rk}{p-1}>0,\qquad p=r+k .
$$
A strictly smaller squared operator norm of $W$ than $\lambda_2$ would make the diagonal entry strictly positive. Thus $Z=*A_2$ attains Yang's two-particle bound, so $Z$ and $A_2$ are paired [R]. This also proves pairing of the fixed position for the original, possibly nondiagonal, maximizing pair in **44**.

In the resulting basis the bilinear volume pairing with this fixed $A_2$ has blocks indexed by the number $2i$ of singles in a row determinant (a single occupies one member of a pair). Each column contributing to that row must contain the opposite members of those singles. The $r-i$ row pairs and $k-i$ column pairs must be disjoint and avoid the singles. All nonzero entries have modulus $\binom m{r+k}^{-1/2}$. Each row and column in this block has respectively
$$
 \binom{m-r-i}{k-i},\qquad \binom{m-k-i}{r-i}
$$
nonzero entries. By Cauchy–Schwarz on rows followed by summation, the squared block norm is bounded by their product divided by $\binom m{r+k}$. This equals $f$ at $i=0$ and is strictly smaller otherwise since $m>r+k$.

In the whole-pair block all signs agree. Equality therefore makes the maximizing column vector constant on each row neighborhood. Two $k$-subsets differing by one member have a common disjoint $r$-subset because $m\ge r+k+1$. Such exchanges connect all $k$-subsets, so the column vector is constant up to a common phase. The same holds for the row vector. This proves (1) with full equality classification.

# Alternative checks and sources

**replay16.py** reconstructs the rows by a different computation. Replace mixed traces by weights with sum one, using
$$
 T_i(s,t)=\sum_{j=0}^{b_s} w_j(s,t)
 \sum_{\ell=0}^i(-1)^\ell\binom{b_s-j}\ell\binom{b_t-j}\ell\binom j{i-\ell}.
$$
This is binomial inversion of (2), as in [A, (3)]. For the cross entry $x$ of $U$, substitution gives the coefficient at $j\le h$
$$
 (-1)^j\binom{b_s-j}{h-j}\binom{b_s+b_t-j-h}{b_s-j}
$$
and zero otherwise. Use the alternating projection formula [B, (4) and preceding display] in place of the recursions, and $\sum_i\binom{N-2b_a}{h-i}T_i(a,a)$ for the second line of (3), by binomial convolution with generalized binomials. The change of variables is invertible by (2) and adds at most ten to the cleared degree. The program checks all coordinates at $m=28,\ldots,167$, sufficient since $38+91+10=139$, verifies the signs by permutation sums and rejects 223 altered tables. **check16.py** tests the removal formulas, fourth-order cross term, complementary traces, equality on paired examples and permutations, using Gaussian integers and fractions.

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.
* Zhang and Cui, prior materials for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [A] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/b5e1c66140c2411ae0ca607b142fd3362b5ec340/fourall.pdf); [B] [Two six-forms](https://github.com/DelicateNorman/pc-90157/blob/b5e1c66140c2411ae0ca607b142fd3362b5ec340/sixall.pdf); [C] [Rectangular projections](https://github.com/DelicateNorman/pc-90157/blob/b5e1c66140c2411ae0ca607b142fd3362b5ec340/cross42.pdf). All smaller-dimension proofs cited above are linked in the [same index](https://github.com/DelicateNorman/pc-90157/blob/b5e1c66140c2411ae0ca607b142fd3362b5ec340/README.md).
