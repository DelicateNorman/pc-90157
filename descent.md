---
title: "One-orbital descent for Yang pairing and a sharp cut in 28 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Write $F_k(n)$ for the maximum of $\|XY\|^2$ on unit complex $2k$-forms in $n$ orbitals, $n\ge4k$. Use ordinary exterior multiplication, increasing determinants orthonormal, and the inner product linear in the second argument. Brackets take the coefficient of an oriented unit volume. A paired power on $2m$ orbitals means
$$
 P_j^{(m)}=\frac{\omega^j}{j!\sqrt{\binom mj}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
in some orthonormal basis. All statements about common bases allow separate overall phases.

**Theorem.** For every integer $k\ge1$,
$$
 F_k(6k-2)\ \le\ F_k(6k-1)\ =\ \tfrac34 F_k(6k). \tag{1}
$$
The identity, including its reverse inequality, requires no pairing conjecture. In particular, the sharp paired value at $6k$ implies the sharp paired value at $6k-2$ as well as the value at $6k-1$:
$$
 F_k(6k-2)=F_k(6k-1)
 =\frac{\binom{2k}k\binom{2k-1}k}{\binom{3k-1}k}
 =\frac34\frac{\binom{2k}k^2}{\binom{3k}k}. \tag{2}
$$
If, in addition, every maximizing diagonal cubic in $6k$ orbitals is paired, then for $k\ge2$ the only maximizing $X,Y$ in (2) are two copies of $P_k^{(3k-1)}$ in a common $6k-2$ dimensional subspace. In the odd ambient dimension one orbital is unused.

Our balanced results [B] give both hypotheses for $2\le k\le12$. Thus the triples of half-degrees $(k-1,k,k)$ in $6k-2$ orbitals are sharp throughout this range, in **every** order. The table gives the cases starting at 28 orbitals. The odd column is an additional exterior-product result.

$$
\begin{array}{c|rr|r|rr}
 k&6k-2&6k-1&\text{value}&\binom{4k}{2k}&\binom{4k-2}{2k}\\\hline
5&28&29&2268/143&184756&43758\\
6&34&35&7623/221&2704156&646646\\
7&40&41&122694/1615&40116600&9657700\\
8&46&47&1254825/7429&601080390&145422675\\
9&52&53&165308/437&9075135300&2203961430\\
10&58&59&59676188/70035&137846528820&33578000610\\
11&64&65&199372719/103385&2104098963720&513791607420\\
12&70&71&295429043/67425&32247603683100&7890371113950
\end{array}
$$

In [Q] the value is the sharp largest eigenvalue. The last two columns are the traces for $2k$ of $4k$ and $2k$ of $4k-2$ particles, respectively, with the latter trace also for $2k-2$ of $4k-2$. Indeed the third slot in the volume product represents a state by signed conjugate complementation, and the first two test its split matrix. Thus in the even dimensions in the table the only maximizing states are the corresponding normalized powers of the pairing form, up to basis and phase. In particular the case $(4,5,5)$ is settled, leaving only $(3,5,6)$ in 28 orbitals in our work [D].

# The exact identity

By duality,
$$
 F_k(n)=\max |[AXY]|^2,\quad
 \deg A=n-4k,\quad\deg X=\deg Y=2k,
$$
with unit inputs. At fixed $A$ the last two slots give a symmetric bilinear form. Its norm equals the maximum modulus on diagonal pairs: use $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram identity.

At $n=6k$ we may take all three slots identical. Here is a short proof to specify exactly what is needed. Among maximizing triples take one maximizing the sum of squared moduli of pairwise overlaps. If two members are not proportional, rephase them to have real nonnegative overlap and write them as $\alpha U\pm\beta V$ with $U,V$ orthonormal, $\alpha,\beta>0$, $\alpha^2+\beta^2=1$. Their product is $\alpha^2U^2-\beta^2V^2$. Both replacements by equal pairs $U,U$ and $V,V$ must maximize by the triangle inequality. With probabilities $\alpha^2,\beta^2$ the squared overlap sum with the remaining slot is unchanged on average, whereas the replaced pair's squared overlap becomes one. This contradicts the choice.

Fix a unit orbital $e$ and take its complement $H=e^\perp$ in $\mathbb C^{6k}$. A unit $2k$-form has the orthogonal decomposition
$$
 Z=\sqrt{1-t}\,X+\sqrt t\,eA,\qquad
 X\in\bigwedge^{2k}H,\quad A\in\bigwedge^{2k-1}H,
 \qquad 0\le t\le1,
$$
with unit $X,A$ when present. Conversely these data are free. Since $X^3=0$ on $H$, $(eA)^2=0$ and the two summands commute,
$$
 |[Z^3]|^2=9t(1-t)^2 |[AX^2]_H|^2 . \tag{3}
$$
The scalar factor is maximized uniquely at $t=1/3$ with value $4/3$; its deficit from $4/3$ is $(4/3)(1-3t)^2(1-3t/4)$. Maximizing each factor independently proves the equality of (1). Its inequality is the isometric inclusion.

For completeness, the paired trial at $6k-2$ has squared value (2) by counting partitions of $3k-1$ pairs into groups of sizes $k-1,k,k$. Thus when the paired trial maximizes at $6k$, the endpoints of (1) coincide. One can see the even-dimensional inequality directly as well: if $A$ now has degree $2k-2$ in $6k-2$ orbitals, take two fresh orbitals $e,f$ and use
$$
 Z=\sqrt{2/3}\,X+ef A/\sqrt3 .
$$
This is the two-orbital lift used for a stability estimate at $k=4$ in [S]. Here (3) is the more general statement, since its odd $A$ need not be divisible by any orbital.

# Equality

Assume the paired value and the diagonal equality hypothesis at $6k$, and let $k\ge2$. For any maximizing diagonal pair in $H$ take the complementary unit form $A$ so that $|[AX^2]_H|^2=F_k(6k-1)$. Equivalently start with any such maximizing $A,X$. Formula (3) at $t=1/3$ makes $Z$ a maximizing cubic, so $Z$ is paired.

In a paired representation of $Z$ we may always start with the prescribed orbital $e$. Indeed the skew coefficient matrix of $\omega$ is unitary, so $f=\iota_e\omega$ is a unit orbital orthogonal to $e$, and $\iota_f\omega=-e$ by skew symmetry and equality in the norm bound. Hence $\omega=ef+\omega_0$, where $\omega_0$ is an equal pairing on $K=\{e,f\}^\perp$ by repeating the argument. Comparing the two orthogonal summands in
$$
 P_k^{(3k)}=\sqrt{2/3}\,P_k^{(3k-1)}
            +\sqrt{1/3}\,ef P_{k-1}^{(3k-1)}
$$
shows that $X$ is the paired power on $K$ and $A$ is $f$ times the lower power there. Conversely these data attain (2).

For an arbitrary maximizing $A,X,Y$ in $H$, fixed-slot polarization produces a maximizing diagonal pair for this same $A$. Thus $A$ has the stated form. Its factor $f$ projects the two other inputs onto $K$, and at equality both projections must preserve norm. On $K$, fix $P_{k-1}^{(3k-1)}$. We check simplicity of the top singular value on the other two slots:

* In the paired determinant basis, a row with $r$ whole pairs touches $2k-r$ of the $3k-1$ pairs. The fixed slot can use $\binom{k-1+r}{k-1}$ subsets and each leaves a unique column, also with $r$ whole pairs. All nonzero entries have the same modulus. For $r<k$ the absolute row and column sums therefore give a strictly smaller bound than the whole-pair row sum.
* On the whole-pair block the matrix, up to phase and scale, is the disjointness matrix on $k$-subsets of $3k-1$ pairs. The entries on disjoint subsets are positive since pairs commute. The constant vector attains the row sum. The square is irreducible: any two $k$-subsets differing by one exchange have union of size $k+1$, leaving $2k-2\ge k$ pairs for a common neighbor. Single exchanges connect all $k$-subsets. Perron--Frobenius gives simplicity of the largest eigenvalue of the square, hence of the top singular value.

It follows that both inputs are on the paired line. In $6k-2$ orbitals embed into $H$ by adjoining one orbital $f_0$. Equality still holds, so the common paired power is supported on $K$. Its one-body matrix is $k/(3k-1)$ times the projection onto $K$, by counting (a single exchange cannot connect two distinct unions of pairs). Since $f_0$ is absent, its line is exactly the kernel. Thus $K$ is the original space, and taking the signed conjugate complement of $X Y$ gives the lower paired power in the remaining slot.

The restriction on $k$ in the equality argument matters: at $k=1$ a pair of complementary unit determinants in four orbitals attains one without lying on the same line.

The proof is analytic. The accompanying checkdescent.py checks the constants by independent partition counts, the two split traces, polarization and the cubic coefficient on sparse complex examples, and the decomposition for a prescribed orbital after a complex rotation.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157), [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816) and Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Conjecture 5.6. The odd dimension in (1) is an auxiliary result.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/78bb8a21d07357fb199a91a585877589ff4b9f16) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [B] Balanced cases [through 36](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced36.pdf), [42 and 48](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced48.pdf), [54](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced54.pdf), [60](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced60.pdf), [66](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced66.pdf), [72](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced72.pdf) orbitals, with the [72-orbital certificate data](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/balanced72.json). These proofs do not use the result here.
* [S] [Stability and three bounds](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/stability24.pdf), section on the bilinear gap in 22 orbitals. [D] [Seven sharp values and two bounds in 28 orbitals](https://github.com/DelicateNorman/pc-90157/blob/78bb8a21d07357fb199a91a585877589ff4b9f16/upper28.pdf).
