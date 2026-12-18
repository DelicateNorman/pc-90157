---
title: "Eight sharp Yang pairing cuts and a reduction to one inequality in 30 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · weighted comparison"
---

# Theorem

Take the ordinary exterior product on $\mathbb C^{30}$, increasing determinants orthonormal and inner product linear in its second argument. Brackets extract the coefficient of unit volume. For positive integer triples $s=(i,j,k)$ of sum 15 use
$$
 F_s=\max |[ABC]|^2,\qquad
 f_s=\frac{\binom{i+j}{i}\binom{i+k}{i}}{\binom{15}{i}},\qquad R_s=F_s/f_s
$$
on arbitrary unit complex forms of degrees $2i,2j,2k$. The order is immaterial. Single-digit entries are sometimes concatenated. Signed conjugate complementation of $C$ gives the equivalent largest reduction eigenvalue in [Q], for $2i$ of $2(i+j)$ particles at trace $\binom{2(i+j)}{2i}$: before squaring, the maximum over $A,B$ is the top singular value of that split.

**Theorem.** The following are sharp values, with the distinct traces for the permutations:
$$
\begin{array}{c|c|r r r}
 s&F_s=f_s&\multicolumn{3}{c}{\text{traces}}\\\hline
 (2,3,10)&44/7&210&10626&230230\\
 (2,4,9)&55/7&495&7315&1562275\\
 (2,5,8)&9&1001&4845&5311735\\
 (2,6,7)&48/5&1820&3060&9657700\\
 (3,3,9)&880/91&924&134596&\\
 (3,4,8)&165/13&3003&74613&735471\\
 (3,6,6)&1008/65&18564&2704156&\\
 (4,4,7)&220/13&12870&319770&
\end{array}
$$
In each row the maximizing triples are exactly $P_i,P_j,P_k$ up to phases in a common orthonormal basis, where
$$
 P_i=\omega^i\big/\left(i!\sqrt{\binom{15}i}\right),\qquad
 \omega=\sum_{t=1}^{15} e_{2t-1}e_{2t}.
$$

For the two other cases not previously settled here we prove
$$
 1\le R_{357}<\frac{1003}{1000},\qquad
 R_{357}\le R_{456}<\frac{53}{50},\qquad
 (f_{357},f_{456})=(192/13,252/13).
 \tag{1}
$$
Equality $R_{357}=R_{456}$ can occur only if both are one, in which case all maximizing triples at 357 are paired as above. Consequently the largest ratio in 30 orbitals is $R_{456}$: it suffices to prove $F_{456}\le252/13$ to obtain **all** the conjectured inequalities in this dimension. We do not prove that last bound.

The eight equalities are unconditional. In particular, together with Yang's two-particle theorem [R] and [E], this covers every 30-orbital triple with a four-form slot. We give the proof using the integer data in **weight30.json**, part of this note.

# Weighted comparison

All $R_s\ge1$ by counting partitions in the paired trial. For a zero entry take maximum and trial both one. The triples with a one have ratio one by [R]; $(2,2,11)$ and $(5,5,5)$ have ratio one by [E] and [B]. The eight rows above and 357 and 456 exhaust the remaining cases up to order.

Use two comparisons:

* **W**: put $h_{357}=1003/1000$, $h_{456}=53/50$ and $h_s=1$ elsewhere.
* **C**: put $h_s=1$ everywhere and test just 357.

For W test each of the ten remaining triples. For each indicated test suppose $s$ maximizes $R_s/h_s$ and admits a nonpaired maximizing triple. Set
$$
 F=F_s,\quad f=f_s,\quad R=R_s,\quad H=h_s,\quad F_*=Hf,\qquad
 \Phi(a,b,c)=f_{s'}\,h_{s'}/H,\quad s'=(a/2,b/2,c/2).
$$
Here $a,b,c$ are even nonnegative degrees of sum 30. We have
$$
 F\ge F_*,\qquad F_{s'}\le R\,\Phi(a,b,c) .
 \tag{2}
$$
The first uses the available ratio one at weight one. The second uses only the comparison being tested; for a permutation of $s$ it is equality.

The certificates below contradict these suppositions. To see why this suffices, first apply W. A largest weighted ratio above one must occur among the ten tests, with a nonpaired maximum, which is impossible. At weighted ratio one, a tie at a weight larger than one would still be nonpaired and is excluded. Every weight-one test now ties at one, so its maximizers must all be paired. This proves the eight sharp results and both strict upper bounds. Next if $R_{357}\ge R_{456}$, then 357 maximizes the unweighted ratio by the eight results. Test C forces pairing, so $R_{357}=R_{456}=1$. This proves (1), including the tie assertion. This argument never treats $53/50$ as a sharp value.

# Slot estimates

Write $D=(2i,2j,2k)$ in increasing order with repetitions, $V$ its list of distinct entries, and $(a,b,c)$ a permutation of $D$. Denote inputs by $A=X_a,B=X_b,C=X_c$. For a repeated degree we can use the same input twice. Indeed for the symmetric bilinear functional at fixed third slot this follows by polarization of the square and the parallelogram law. If the resulting diagonal maximum is paired, the fixed third slot is paired. The top singular spaces of the bilinear form at that slot are then simple by the factors below, so the original triple was also paired.

Choose positive volume coefficient. At a maximum, $[ZBC]=\sqrt F\langle A,Z\rangle$ and similarly in the other slots by norming. Write $R_r(A)=A_r A_r^*$ for the reduction, with $(A_r)_{I,J}=\langle e_I e_J,A\rangle$, $|I|=r$, $|J|=a-r$. Let $\rho_a=R_1(A)$, $L_g X=gX$, $\iota_g=L_g^*$. Then
$$
 \|AC\|^2=F,\quad \sum_{b\in D}\rho_b=I,\qquad
 f\|\iota_g A\|^2\le\Phi(a-r,b+r,c)\|gB\|^2
 \tag{3}
$$
for every even $r\le a$ and $r$-form $g$. Sum occupation of an arbitrary orbital over the three positions for the middle identity. For the last use $F\|\iota_g A\|^2=\|gBC\|^2$ by duality, apply (2) and divide by $R$.

Under nonpairing, let $\eta_b$ be an upper bound on absolute paired overlap in position $b$, and $d_b,u_b$ upper bounds on the squared operator norms of two-form creation and removal against $X_b$. The following table gives $\sigma$ used below and all three lists in position order. Divide each entry after the first column by 1000.

~~~
s       sig    overlap         creation          removal
2-3-10  811    818 744 611     2601 3201 3667    1867 2601 3786
2-4-9   787    822 687 589     2601 3610 3898    1867 3201 3914
2-5-8   773    826 645 586     2601 3806 3973    1867 3667 3978
2-6-7   766    828 614 594     2601 3928 3983    1867 3913 3978
3-3-9   750    725 725 546     3201 3201 3874    2601 2601 3891
3-4-8   706    720 649 520     3201 3585 3938    2601 3201 3944
3-5-7   677    718 588 521     3201 3772 3944    2601 3667 3939
3-6-6   667    718 544 544     3201 3890 3890    2601 3873 3873
4-4-7   637    630 630 495     3573 3573 3932    3201 3201 3926
4-5-6   588    620 554 506     3567 3754 3871    3201 3667 3853
~~~

We detail the dimension changes in [D, Setup and overlap estimates]. At half-degree $i$ the primitive level $l$ consists of
$\omega^{i-l}z/((i-l)!\sqrt{\binom{15-2l}{i-l}})$ for $\deg z=2l,\ \iota_\omega z=0$, $0\le l\le\min(i,15-i)$. These copies are isometric and orthogonal by the commutator $[\iota_\omega,L_\omega]=15-\deg$. With one slot paired, the volume pairing divided by $\sqrt f$ pairs equal levels by the unitary symmetric bracket $[zw\,\omega^{15-2l}/(15-2l)!]$ times
$$
 r_{ij,l}=\sqrt{p_{i,l}p_{j,l}},\qquad
 p_{i,l}=\binom il/\binom{15-i}l .
$$
This follows by substitution and the isometry to the top of a primitive string. These factors decrease from one on the common levels since $i+j<15$.

Maximize the sum of real paired coefficients over fixed-volume bases and phases of product one. In the positive real eigenspace of the first primitive bracket the level-one components have weighted sum zero with weights $\sqrt{i(15-i)}$. Indeed the tangent to the special unitary orbit fills that eigenspace: twice differentiate the norm and top power to obtain the positive sign; the orbit dimension is $899-15\cdot31=434=\binom{30}2-1$. The relative weights follow by differentiating $P_i$. The phase variations have product one and allow different phases even on equal initial inputs.

Let $K_l$ have zero diagonal and off-diagonal $r_{ij,l}$ on the three positions. The weights give the eigenvalue one for $K_1$. The other two eigenvalues have sum $-1$, product $2\prod_i p_{i,1}$ and lie in $[-\sigma,0)$ by $\sigma^2-\sigma+2\prod_i p_{i,1}\ge0$, $\sigma>1/2$. The leading minors of $\sigma I-K_2$ are positive. Thus the sum of real positive-level pairings is at most $\sigma/2$ times the total squared norm on those levels. Use the tangent condition for the positive eigenspace, the lower bound on $K_1$ for the negative space and $K_2$ on lists of norms thereafter.

The imaginary parts of the three coefficients agree by phase variation. Consequently if $\mu$ is the maximal mean real coefficient, the sum of the real constant-level products is at most $3\mu^2$. Testing the three functionals at their paired powers gives
$$
 3\sqrt R\,\mu\le 3\mu^2+(3\sigma/2)(1-\mu^2).
$$
Thus $\mu\le\sigma/(2-\sigma)$ since $\mu=1$ was excluded (negative means already satisfy the bound). In any fixed-volume basis, choose allowed phases making one coefficient real $x\ge0$ and denote the others by $y,z$. Testing that slot gives $x\le s_1+(1-s_1)\operatorname{Re}(yz)$ with $s_1$ the level-one factor for the other two positions, using $\sqrt{(1-|y|^2)(1-|z|^2)}\le1-\operatorname{Re}(yz)$. If $x\ge\eta_b$, opposite phase changes on those two give a sum at least
$$
 \eta_b+2\sqrt{(\eta_b-s_1)/(1-s_1)}>3\sigma/(2-\sigma),
$$
by $|y+\bar z|\ge2\sqrt{\operatorname{Re}(yz)}$, a contradiction. Fixing volume does not affect absolute overlaps.

As in [D, (3)] the top squared creation norm $d$ for $b=2k$ satisfies
$$
 d\le d_0=(k+1)(15-k)/15,\qquad
 4(k+1)d(d-1)\le15 k(d_0-1+\eta_b^2).
$$
The first is [R]. In paired coordinates of a unit top direction, with nonnegative weights of sum $S$, testing at the equal two-form gives $d S^2/15\le d_0-1+\eta_b^2$ by the first two raising factors. Weighted Cauchy–Schwarz on each output of pair addition gives $d\le1+kS^2/(4(k+1))$: if $J,Q$ sum the weights and squared weights on occupied pairs with singletons counted by halves, the cost on each input is bounded by $J(S-J)+1-Q$, and $J^2\le kQ$. This proves the second inequality. For removal use creation on the signed conjugate complement, with $15-k$ and the same overlap bound. The table comparisons are checked rationally.

# Certificate rows on two copies

The formulas below specialize [J] to 30 orbitals with (2) instead of an unweighted comparison. Use $e=1$ and a block of nonnegative weights of sum one for each $p\le q$ from $V$, including self-pairs, with indices
$$
 \max(0,p+q-30)\le j\le p,\qquad j\ \text{even if }p=q.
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

Use $F=S_0(2i,2j)$ for the sorted input triple $(i,j,k)$. The scalar rows are:

* **one** $a$ and **f** $a,b$: $\sum_{i\in D}T_1(a,i)-ae$ and $S_0(a,b)-F$ for two positions. They vanish by norming.
* **F**: $F-F_*e\ge0$.
* **tr** $a,b,r,i$: $\Phi(a-r,b+r,c) S_{i-r}(b,i)-fT_r(a,i)\ge0$, $r=2,4,6,8$, $r\le\min(a,i)$, $i\in V$. Test (3) on the $r$-split columns of $X_i$.

The matrix rows **M** $i$ for $1\le i\le11$ use $a,c\in V$ with $i\le\min(a,c,30-a,30-c)$, in increasing order:
$$
 M_i(a,c)=T_i(a,c)-\sum_{l<i}
 \frac{\binom{a-l}{i-l}\binom{c-l}{i-l}}{\binom{30-2l}{i-l}}M_l(a,c),
 \qquad M_0=T_0.
$$
They are positive semidefinite, being the Gram matrices after projection onto the kernel of common-index contraction. Its commutator with the adjoint lift at degree $l$ is $30-2l$, giving the squared divided-lift factor in the denominator. Divided contraction of a reduction produces the numerator factors. The indicated range keeps each lift on its string.

For each $b$ remove one occurrence from $D$, calling the remaining two $a\le c$. Use $r=2,4,6$ when $r\le a$, $n=(\binom ar,\binom cr)^t$, $d=\binom{30-b}r$. Define
$$
\begin{aligned}
 G&=\begin{pmatrix} S_r(c,a)&x\\x&S_r(a,c)\end{pmatrix},&
 x&=\sum_{l=r}^a(-1)^l\binom lr T_l(a,c),\\
 Z&=\begin{pmatrix}T_r(a,a)&T_r(a,c)&S_{a-r}(b,a)\\
 T_r(a,c)&T_r(c,c)&S_{c-r}(b,c)\\ S_{a-r}(b,a)&S_{c-r}(b,c)&z\end{pmatrix},&
 z&=\sum_{l=0}^{\min(b,r)}(-1)^l\binom{30-b-l}{r-l}S_{b-l}(b,b).
\end{aligned}
$$
Indeed use linear maps on $r$-forms
$$
 Wg=gB,\qquad N_a g=*((\iota_g A)C)/\sqrt F,\qquad
 N_c g=*(A(\iota_g C))/\sqrt F
$$
for signed conjugate complementation $*$. By [J, Maps with a fixed slot] their Hilbert–Schmidt Gram in order $N_a,N_c,W$ is $\mathcal A=\left(\begin{smallmatrix}G/F&n\\ n^t&d\end{smallmatrix}\right)$ and the Gram after applying $W^*$ is $Z$. These identities also hold at $r=6$ by [U, Matrix rows]. For the cross term choose $r$ of the $l$ exchanged indices; the sign is $(-1)^l$ since $r$ is even. The last entry uses the split formula on the complementary reduction, contracting the other copy with factor $\binom{30-b-l}{r-l}$. Norming gives $W^*N_i=R_r(X_i)$ for $i=a,c$, and $W^*W=R_r(*B)$. We keep both rows even if the maps coincide.

For $r=4,6$ the squared norm of $W$ is at most $R\,\Phi(b,r,30-b-r)$ by (2). Thus the matrix row **P** $b,r$ is positive semidefinite:
$$
 \frac{\Phi(b,r,30-b-r)}{f}
 \begin{pmatrix} G&Fn\\Fn^t&Fd\end{pmatrix}-Z .
$$

# Shared third moments

Now use $r=2$. Write $\mathcal D\rho$ for the sum of the two orbital actions. Put
$$
 U_b=R_2(B),\quad H_b=\tfrac12\mathcal D\rho_b,\quad
 D_b=W^*W=I-2H_b+U_b.
$$
Here the subscript in $D_b$ is a degree. For $v=|V|$ use $2v$ operators indexed from 0 in this order:
$$
 E=\left(I,\ (U_b)_{b\in V},\ (H_b)_{b\in V,\ b<\max V}\right).
$$
Expand the omitted $H_b$ by $\sum_{b\in D}H_b=I$, **counting repetitions**, before taking traces. Thus if the omitted entry occurs twice one divides by two. The Gram $K_{ij}=\operatorname{Tr}E_i E_j$ follows from
$$
\begin{aligned}
 &\operatorname{Tr}I=435,\qquad \operatorname{Tr} U_b=\binom b2,\qquad
 \operatorname{Tr} H_b=29b/2,\\
 &\operatorname{Tr}(U_a U_b)=T_2(a,b),\qquad
 \operatorname{Tr}(U_a H_b)=(a-1)T_1(a,b)/2,\qquad
 \operatorname{Tr}(H_a H_b)=(28T_1(a,b)+ab)/4 .
\end{aligned}
$$
Indeed contracting $U_a$ gives $(a-1)\rho_a$, and contracting $\mathcal D\rho_b$ gives $28\rho_b+bI$.

Put $\mathcal L(L)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i L E_j)$ on this real span. Its quadratic form at a real combination $P$ of the operators is $\operatorname{Tr}(P L P)$, nonnegative for $L\succeq0$. The real trilinear expression is symmetric by cyclicity and conjugation, without commutation. When any argument is $I$ use $K$; otherwise assign one common formal variable to each unordered triple of indices from 1 to $2v-1$ with repetitions. There are 35 for distinct degrees, 10 for a repeated degree.

Use the following rows, each the matrix $\mathcal L$ applied to the indicated positive semidefinite operator, with $k=b/2$:
$$
\begin{array}{c|l}
 \text{pos }b,2 & U_b\\
 \text{dc }b & d_b I-D_b\\
 \text{uc }b & u_b I-U_b\\
 \text{us }b & (16-k)H_b-U_b\\
 \text{ds }b & (k+1)(I-H_b)-D_b\\
 \text{move }b,a & \Phi(a-2,b+2,c)D_b/f-U_a .
\end{array}
$$
For **move** use each distinct choice of the other position's degree $a$, including $a=b$ if repeated. This is (3). The two caps are from the table. For **us**, in paired coordinates of a unit two-form each output of removal permits at most $16-k$ choices of removed pair. Cauchy–Schwarz bounds the squared norm by $16-k$ times the sum of squared pair weights times joint occupation. Each joint probability is at most the mean of the two occupations, giving $H_b$ in the bound. Complementation gives **ds**.

Finally let $Y$ consist of the rows of $K$ for $U_a,U_c$, ordered by $a\le c$. Row **inv** $b,2$ is
$$
 \begin{pmatrix}
 (G-(F-F_*)nn^t/d)/F_* &Y\\
 Y^t &\mathcal L(D_b)
 \end{pmatrix}\succeq0 .
$$
Take the real Hilbert–Schmidt Gram of $N_a,N_c$ followed by $W E_i$. This gives exactly the displayed matrix with upper block $G/F$. Projection off $W$ gives $J=G-Fnn^t/d\succeq0$, so replacing $J/F$ by $J/F_*$ can only increase it. There is no inverse or nonsingularity assumption.

# The sign check

In weight30.json each key is the comparison letter followed by the three half-degrees separated by hyphens. Each list gives a row name, its arguments and its multiplier. Sum the scalar rows with the given integers. A list of integers at the end of a matrix row specifies the upper triangle in row order including the diagonal. Use the trace pairing of that symmetric multiplier with the row, so off-diagonal entries count twice.

The following integer and fraction calculations suffice:

1. Check every scalar multiplier is nonnegative except on the two types of vanishing rows, and every matrix multiplier has positive pivots in symmetric elimination. The combined expression is therefore nonnegative under the hypothesis of the test.
2. Expand in the constant $e=1$, the two-copy weights and the formal third moments. All third-moment coefficients vanish.
3. Add to the constant term the largest weight coefficient in each block. This is an upper bound $B$ since the weights in each block are nonnegative and sum to one. The table reports row counts, cancelled cubic coefficients, weight counts and the floor of $-B/10^{18}$ with multipliers exactly as given.

~~~
test       rows    cubes    weights   floor
W2-3-10      81       35      30        539
W2-4-9       81       35      34        500
W2-5-8       81       35      38     133953
W2-6-7       81       35      41       5742
W3-3-9       43       10      18          5
W3-4-8       91       35      40     223051
W3-5-7       91       35      43       5596
W3-6-6       49       10      18        313
W4-4-7       53       10      22        454
W4-5-6      116       35      47      23424
C3-5-7      106       35      43        221
~~~

In particular all eleven bounds are strictly negative. This proves the exclusions and hence the theorem. The primary check verifyweight30.py uses only rational arithmetic. The multipliers were found using semidefinite programming followed by rounding, correcting the cubic coefficients via **pos** and **us** as in [J], and clearing denominators; the search is not a premise of the proof.

The independent replayweight30.py divides a formal cubic polynomial by the variable for $I$, computes projected weights by an alternating projector and uses signed complementary strings. It checks all columns modulo a constant shift per normalized block, including the compensating change of the constant. The separate checkweight30.py tests complex signs, paired reductions, transfer destinations and perturbed certificates.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [preceding version of #2431](https://github.com/DelicateNorman/pc-90157/tree/bc0730d584d41b8145c7d443b4942acc4d623ab7): [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/bc0730d584d41b8145c7d443b4942acc4d623ab7/extension.pdf); [B] [Balanced through 36 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bc0730d584d41b8145c7d443b4942acc4d623ab7/balanced36.pdf); [D] [Earlier reduction in 28 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bc0730d584d41b8145c7d443b4942acc4d623ab7/reduction28.pdf); [U] [Seven values and two bounds](https://github.com/DelicateNorman/pc-90157/blob/bc0730d584d41b8145c7d443b4942acc4d623ab7/upper28.pdf); [J] [Joint cubic traces](https://github.com/DelicateNorman/pc-90157/blob/bc0730d584d41b8145c7d443b4942acc4d623ab7/joint28.pdf).
