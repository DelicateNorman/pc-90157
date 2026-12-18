---
title: "Sharp balanced Yang pairing through 36 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $2\le k\le6$ be an integer, $p=2k$, $N=3p$, and use increasing determinants as an orthonormal basis, with the inner product linear in the second argument. Products are ordinary exterior products; brackets take the coefficient of unit volume.

**Theorem.** For arbitrary complex unit $p$-forms $A,B,C$ in $N$ orbitals,
$$
 |[ABC]|^2\le f=\binom{2k}{k}^2\bigg/\binom{3k}{k}.
$$
Equality holds exactly for copies of
$$
 P_k=\frac{\omega^k}{k!\sqrt{\binom{3k}k}},\qquad
 \omega=\sum_{i=1}^{3k}e_{2i-1}e_{2i}
$$
in one common orthonormal basis, with independent phases.

The new cases beyond our earlier balanced results [B] are
$$
\begin{array}{c|r|r|r|r}
(k,k,k)& N&\text{retained / total particles}&\text{trace}&f\\\hline
(5,5,5)&30&10/20&184756&3024/143\\
(6,6,6)&36&12/24&2704156&10164/221
\end{array}
$$
In the binomial trace convention of [Q] these values are the sharp largest eigenvalues. Indeed, signed conjugate complementation of $C$ gives a unit $2p$-form whose $p$-split, paired with the other inputs, gives the volume in modulus. Taking the squared largest singular value and then maximizing over the state gives the displayed problem. The maximizing states are the normalized powers $\omega^{2k}$ up to basis change and phase. The trial gives $f$ by counting the ordered partitions of $3k$ pairs into three groups of $k$. No restriction to paired competitors or result on unbalanced cuts is used.

The proof keeps the full two-particle estimate of Yang [R]. It uses a quadratic lower estimate with two contact points and a positive combination of squared norms at **odd** orders. This also gives another proof in the smaller balanced cases.

# Diagonal maximum

Write $F$ for the maximum squared volume. By compactness a maximizer exists and $F\ge f$. We recall the argument of [B]. Among maximizers take one with largest sum of squared absolute pairwise inner products. If two slots are not proportional, rephase them to have real nonnegative inner product. Write them as $\alpha U+\beta V,\alpha U-\beta V$ with $U,V$ orthonormal, $\alpha,\beta>0$, $\alpha^2+\beta^2=1$. Their product is $\alpha^2 U^2-\beta^2 V^2$, so replacing them by $U,U$ or $V,V$ still maximizes. With weights $\alpha^2,\beta^2$ the other two squared overlaps sum on average to their previous total, while the replaced pair has squared overlap one. This contradicts the choice.

Fix any diagonal maximizer $X$ and phase it so $[X^3]=\sqrt F$. The slot functional has norm $\sqrt F$ and attains it on $X$. Thus
$$
 [X^2H]=\sqrt F\langle X,H\rangle,\qquad \|X^2\|^2=F.
 \tag{1}
$$
For a form $Z$ let $R_i(Z)=Z_i Z_i^*$ with split $(Z_i)_{I,J}=\langle e_I e_J,Z\rangle$ at sizes $i,\deg Z-i$. Put $R_i=R_i(X)$ and $q_i=\operatorname{Tr}R_i^2$. Project $X$ onto terms containing any given unit orbital and substitute that projection for $H$. The left side is $\sqrt F/3$ since each volume term uses the orbital in exactly one of the three identical slots. Therefore
$$
 R_1=I/3,\qquad q_0=1,\quad q_1=p/3,\quad q_{p-i}=q_i .
 \tag{2}
$$
The last equality uses signed transposition of complementary splits.

# A spectral lower bound

Write $L_g$ for multiplication by $g$. For a unit two-form $g$ in an orthonormal eigenbasis of $R_2$ put $u=\|L_g^*X\|^2$, $h_g=L_g^* X$. Then $u$ is the corresponding eigenvalue. Let
$$
 a=1/3,\quad t=\binom p2,\quad n=\binom N2,\quad
 U=\frac{2k+1}3,\quad h=\frac{k-1}{3(3k-1)}.
$$
Theorem 5.5 in [R], multiplied by $t$ to convert trace one, gives $0\le u\le t(N-p+2)/((p-1)N)=U$. Also $\sum u=t$, $\sum u^2=q_2$.

For clarity the split identity used below is
$$
 \|YZ\|^2=\sum_i(-1)^i\operatorname{Tr}(R_i(Y) R_i(Z)),
 \tag{3}
$$
from zero to the smaller degree. Indeed expand the determinant of pairings of two concatenated lists in the squared norm. Group the permutations by the $i$ indices exchanged in each direction between lists. Move the exchanged indices to the two sides of the join, retaining the internal sorting signs of the splits. Interchanging the blocks contributes $(-1)^{i^2}$; summing over the two unchanged lists and the two exchanged ones gives the trace product. The determinant expansion includes repeated orbitals with total contribution zero. See also [B].

Thus $\|gX\|^2=1-2/3+u=u+a$. Using (1) at $H=g h_g$ gives
$$
 \sqrt F\,u=|[(gX)(h_gX)]|\le\sqrt{u+a}\,\|h_g X\|.
$$
For $0\le i\le p-2$, $\sum_g R_i(h_g)=\binom{p-i}2 R_i$. The sum is invariant under a unitary change of the two-form basis; in the determinant basis each common complementary list of length $p-i$ has that many choices for the two removed indices. Their sorting signs cancel, since they pass the retained lists in pairs. By (3)
$$
 F=\sum_{i=0}^p(-1)^i q_i,\qquad
 S:=\sum_{i=0}^p(-1)^i\binom{p-i}2 q_i
   =\sum_g\|h_gX\|^2\ge F\sum_g\frac{u^2}{u+a}.
 \tag{4}
$$
Use zero for binomials outside their ranges.

Set
$$
 Q(x)=x-a+\frac{a^2}{h+a}-\frac{a^2(x-h)}{(h+a)^2}
       +\frac{a^2(x-h)^2}{(h+a)^2(U+a)},\qquad
 T=\sum_g Q(u).
$$
This uses only $n,t,q_2$ in place of the sums of $1,u,u^2$. Direct subtraction gives
$$
 \frac{x^2}{x+a}-Q(x)=
 \frac{a^2(x-h)^2(U-x)}{(h+a)^2(U+a)(x+a)}\ge0
 \quad(0\le x\le U).
 \tag{5}
$$
The sum on the right of (4) without $F$ is also at least $J=t^2/(t+na)$ by Cauchy–Schwarz. Splitting $F=f+(F-f)$ therefore gives
$$
 S\ge fT+J(F-f).
 \tag{6}
$$

# An identity with nonnegative remainders

Use the following recursion through $i=p-1$:
$$
 \theta_i=q_i-\sum_{j<i}
 \frac{\binom{p-j}{i-j}^2}{\binom{N-2j}{i-j}}\theta_j .
 \tag{7}
$$
These numbers are nonnegative, with $\theta_0=1,\theta_1=0$. Here is the lift argument [B, D]. On operators on exterior powers let
$\mathcal C(H)=\sum_s L_{e_s}^* H L_{e_s}$ and let $\mathcal D$ be its Hilbert–Schmidt adjoint. Counting gives $\mathcal C R_i=(p-i+1)R_{i-1}$. Anticommutation gives $\mathcal C\mathcal D-\mathcal D\mathcal C=N-2j$ on operators in degree $j$: the terms with both indices moved cancel, leaving $N$ copies minus the two degree counts.

For $A_j$ in the kernel of $\mathcal C$, lowering $\mathcal D^s A_j/s!$ for $s>0$ gives $(N-2j-s+1)\mathcal D^{s-1} A_j/(s-1)!$. Thus recursively
$$
 R_i=\sum_{j\le i}
 \frac{\binom{p-j}{i-j}}{\binom{N-2j}{i-j}}
 \frac{\mathcal D^{i-j}}{(i-j)!} A_j,\qquad \mathcal C A_j=0.
$$
Indeed subtract the terms with $j<i$ and apply the lowering rule to see that the remainder is in the kernel. Moving lifts across the inner product gives orthogonality and squared norm multiplier $\binom{N-2j}{i-j}$ for each divided lift. This proves (7) with $\theta_i=\|A_i\|_{\rm HS}^2$.

For each row below, the key identity is
$$
 fT+b(F-f)-S=\sum_{j=3,5,\ldots,p-1} c_j\theta_j .
 \tag{8}
$$

$$
\begin{array}{c|r|r|rrrrr}
 k& b&J-b&c_3&c_5&c_7&c_9&c_{11}\\\hline
 2&0&9/7&1/3\\
 3&2&31/22&13/22&5/2\\
 4&5&23/15&395/442&121/169&84/13\\
 5&5&215/38&10178/12213&120505/914736&3555/472&31255/708\\
 6&11&110/23&881924/3485075&78036/600875&749008/1131735&67501/6137&116896/1805
\end{array}
$$

To check (8), both sides are affine in $q_2,\ldots,q_k$ by (2). Use the zero vector and the $k-1$ unit vectors in these coordinates. For each, prepend $1,p/3$ and reflect by $q_{p-i}=q_i$. Evaluate (4), sum the quadratic in (5) using $n,t,q_2$, then use (7). This verifies all entries by rational operations; the checks are also supplied in verifybalanced36.py. The signs are only needed for the displayed rows.

# Equality and all triples

By (6) and (8),
$$
 0\le \sum c_j\theta_j\le -(J-b)(F-f)\le0 .
$$
As $J>b$, we have $F=f$. Equality in (5) at each eigenvalue is necessary by (4) and (8). Hence every eigenvalue is $h$ or $U$. Since $t=U+(n-1)h$ and $U>h$, precisely one is $U$. The equality statement in Yang's two-particle theorem [R] makes $X$ a paired power.

With a paired power fixed in one slot, the opposite bilinear form has simple top singular value. To see this, use the paired determinant basis. A row indexed by a determinant with $r$ whole pairs touches $2k-r$ pairs, so there are $\binom{k+r}k$ choices for the fixed slot and a unique complementary column for each. Such columns have $r$ whole pairs too. The absolute row and column sums give a strict bound below $\sqrt f$ for $r<k$. At $r=k$ the matrix, up to phase and scale, is the disjointness matrix of $k$-subsets of $3k$ pairs. Its square has all entries positive since two subsets leave at least $k$ pairs. Perron–Frobenius gives simplicity.

Finally a maximizing triple with two nonproportional slots gives a multiple largest singular value on fixing the remaining slot, since the two inputs both maximize in the first position by symmetry. The set of maximizing triples with such multiplicity for at least one fixed slot is closed and contains no proportional triple by the preceding paragraph. If nonempty, maximize the overlap score there. Applying the two replacements from the diagonal argument to any nonproportional pair keeps the complementary slot fixed with its multiplicity. This gives the same contradiction, proving the assertion for all triples.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/f510b68ba10896bf05f933dc80bf4df2252b3ecb) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [B] [Balanced six-forms](https://github.com/DelicateNorman/pc-90157/blob/f510b68ba10896bf05f933dc80bf4df2252b3ecb/balanced.pdf) and [balanced eight-forms](https://github.com/DelicateNorman/pc-90157/blob/f510b68ba10896bf05f933dc80bf4df2252b3ecb/balanced24.pdf). [D] [Uniform occupations for six-forms](https://github.com/DelicateNorman/pc-90157/blob/f510b68ba10896bf05f933dc80bf4df2252b3ecb/uniform6.pdf), lift and purity identities.
