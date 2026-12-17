---
title: "The sharp four-particle reduction of eight fermions in twelve orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · partial result"
---

# Statement

Use complex exterior powers with ordered Slater determinants orthonormal and the inner product linear in its **second** slot. Juxtaposition denotes exterior multiplication. Let $V=\mathbb C^{12}$ and let $[\,\cdot\,]$ extract the coefficient of the fixed unit volume vector.

**Theorem.** For any three unit four-forms $X,Y,Z$,
$$
 |[XYZ]|\le \sqrt{12/5}.
 \tag{1}
$$
Equality holds precisely when, up to separate phases, the three inputs all equal
$$
 P=\frac{1}{\sqrt{15}}\sum_{1\le i<j\le6}p_i p_j,\qquad
 p_i=e_{2i-1}e_{2i},
 \tag{2}
$$
in one common orthonormal basis.

Equivalently, $\|XY\|^2\le12/5$ on unit inputs. Every pure unit state of eight fermions in twelve orbitals has four-particle reduced density matrix of largest eigenvalue at most $12/5$ in the convention of trace $\binom84=70$; equality holds only for a normalized fourth power of an equal-weight pairing form, up to unitary change of orbitals and phase.

This proves the case $(m,n,k)=(6,4,2)$ of [Q], the first triple not covered by having one of $k,n-k,m-n$ equal to one. The result is global and includes arbitrary complex inputs. It does not settle all dimensions and degrees.

# The diagonal maximum

Let $M$ denote the maximum in (1), i.e. of its left side. It exists by compactness. In a basis of volume phase one, counting the ordered partitions of six pairs into groups of two gives
$$
 [P^3]=\frac{90}{15^{3/2}}=\sqrt{12/5} .
$$

**Symmetric reduction.** We recall the argument in [Q, balanced case]. Among maximizing triples choose one maximizing the sum of squared absolute pairwise inner products. If two entries $x,y$ are not proportional, rephase so $\langle x,y\rangle=r\in[0,1)$ and write
$$
 x=\alpha u+\beta v,\quad y=\alpha u-\beta v,\qquad
 \alpha^2=(1+r)/2,\quad\beta^2=(1-r)/2
$$
with $\alpha,\beta>0$ and $u,v$ orthonormal. For the third entry $z$,
$[xyz]=\alpha^2[uuz]-\beta^2[vvz]$
by symmetry. Both new triples $(u,u,z),(v,v,z)$ must maximize the modulus. Their weighted average overlap score with weights $\alpha^2,\beta^2$ exceeds the original score by $1-r^2$, since the terms with $z$ average to the old ones. This contradicts the choice. Thus there is a maximizing triple $(X,X,X)$.

**Two exact identities at a diagonal maximizer.** Put $\lambda=[X^3]$, $|\lambda|=M$. Since $h\mapsto[X^2 h]$ has norm $M$ and attains that norm at $X$,
$$
 [X^2 h]=\lambda\langle X,h\rangle\qquad(h\in\wedge^4 V).
 \tag{3}
$$
For any unit orbital $e$, let $N_e$ project onto determinants containing $e$ in a basis starting with $e$. In each disjoint triple contributing to the volume, $e$ occurs exactly once. Thus $3[X^2 N_e X]=[X^3]$, and (3) yields
$$
 \langle X,N_e X\rangle=1/3
 \quad\text{for every unit orbital }e .
 \tag{4}
$$
This is a statement about the optimizer, not an assumption of unitary symmetry on it.

**A two-form adapted to $X$.** Consider the complex symmetric bilinear form
$$
 B(g,h)=\langle X,gh\rangle,\qquad g,h\in\wedge^2 V ,
$$
and let $s$ be its norm on unit inputs. It is attained on a diagonal pair $(g,g)$: polarize with $g+h,g-h$, using the parallelogram identity to bound every unit-pair value by the diagonal supremum. With $L_g$ exterior multiplication by this unit $g$ we have
$$
 |\langle X,g^2\rangle|=s=\|L_g^* X\|.
 \tag{5}
$$
Indeed the functional $h\mapsto B(g,h)$ has norm at most $s$ and attains this modulus at $g$.

The matrix of $B$ has size $\binom{12}2=66$ and squared Frobenius norm $\binom42=6$, since each squared determinant coefficient of $X$ occurs six times. Its operator norm is $s$ (complex conjugation of a unit test vector is a bijection). Hence $s^2\ge1/11$.

Use an orthonormal basis in which $g=\sum_i t_i p_i$, $t_i\ge0$, $\sum t_i^2=1$. For completeness, maximize $|\langle g,ef\rangle|$ over orthonormal pairs. If $g\ne0$ the maximum is positive; varying $e$ or $f$ into any orthogonal direction with arbitrary phase gives zero cross coefficients between the chosen plane and its orthogonal complement. Rephase and repeat on the complement, padding with zero blocks. Now
$$
 s^2\le\|g^2\|^2=4\sum_{i<j}t_i^2 t_j^2
 =2(1-\sum_i t_i^4)\le5/3 .
 \tag{6}
$$
Equality throughout requires $t_i=1/\sqrt6$ for every $i$ and $X$ proportional to $g^2$.

**Closing the bound.** The pair creation and removal identity in this basis is
$$
 L_g^*L_g-L_g L_g^*=
 \sum_{i=1}^6 t_i^2(I-N_{e_{2i-1}}-N_{e_{2i}}).
$$
Indeed operations on disjoint pairs commute (two sign changes per moved orbital), and removal after insertion minus insertion after removal on one pair gives $1,0,-1$ for occupancy zero, one, two. Use (4) in this **adapted** basis and (5) to get
$$
 \|gX\|^2=\tfrac13+s^2.
$$
But $gX$ is a six-form in twelve dimensions. Complementary determinant indices give a signed permutation, so $|[(gX)^2]|\le\|gX\|^2$. Thus (3) with $h=g^2$ gives
$$
 M s=|[X^2g^2]|=|[(gX)^2]|\le\tfrac13+s^2.
 \tag{7}
$$
This is the key use of the middle degree. Put $b=\sqrt{5/3}$, $a=1/\sqrt{15}$. Then $ab=1/3$, $a+b=\sqrt{12/5}$ and
$$
 a<1/\sqrt{11}\le s\le b.
$$
Consequently $(s-a)(s-b)\le0$, i.e. $s^2+1/3\le\sqrt{12/5}\,s$. This proves (1). Since the paired example attains it, every maximizing diagonal triple requires $s=b$. The equality conditions in (6) prove precisely (2) on the diagonal.

# All equality cases

We include the distinction between existence of a diagonal maximum and classification of arbitrary maximizing triples.

First, the bilinear form $(x,y)\mapsto[xyP]$ has a simple top singular value $M$. To see this, fix a determinant index $I$ of size four, and let $d_I$ be the number of whole pairs in it. The row has $\binom{2+d_I}{2}$ entries of magnitude $1/\sqrt{15}$: choose any two of the $2+d_I$ empty pairs for the term of $P$ and the remaining four indices are forced. The column has the same number of whole pairs as the row. Thus the blocks $d_I=0,1$ have norm at most $3/\sqrt{15}$ by the row and column sums. On $d_I=2$ the matrix up to a common phase is $1/\sqrt{15}$ times the adjacency matrix on two-subsets of six, joined if disjoint. There are no relative signs because entire pairs commute. This matrix has row sum $6/\sqrt{15}=M$; its square has all entries positive since any two two-subsets have a common disjoint two-subset. The top singular value is therefore simple by Perron–Frobenius. The same holds for all rotated and rephased copies by unitarity.

If a maximizing triple has two nonproportional inputs, the bilinear form obtained by fixing the third has a multiple top singular value: by symmetry **both** inputs are norm-maximizing in the first slot of that bilinear form. In the compact set of maximizing triples consider those for which at least one of the three fixed-slot bilinear forms has a multiple top singular value. This subset is closed by continuity and contains no proportional triple by the preceding paragraph and the diagonal classification. Thus it is exactly the set of nonproportional maximizing triples.

If that subset is nonempty, maximize the overlap score there and apply the symmetric reduction once more to a nonproportional pair. Both replacement triples still fix the same third entry, so remain in the subset by the multiplicity just proved. The same strict score improvement is impossible. This completes the classification.

# Returning to the density matrix

For a unit $\Psi\in\wedge^8 V$, put $A_{I,J}=\langle e_I e_J,\Psi\rangle$ on ordered four-subsets. Then
$$
 \lambda_{\max}(AA^*)=\max_{\|X\|=\|Y\|=1}|\langle XY,\Psi\rangle|^2 .
$$
Indeed the contraction is $x^*A\bar y$ in coefficients. The trace is $70$ by counting the splits. There is a unique unit four-form $Z$ satisfying $[WZ]=\langle\Psi,W\rangle$ for all eight-forms $W$, by signed complementation and conjugation. Thus the claimed bound and equality condition follow from (1)–(2). In the paired basis the complements of unions of two pairs are unions of four pairs with no sign changes. Consequently $\Psi$ at equality is, up to phase,
$$
 \frac{1}{\sqrt{15}}\sum_{|S|=4}\prod_{i\in S}p_i .
$$
Conversely this state attains the bound by taking $X=Y=P$. In the trace-one convention the sharp eigenvalue is $(12/5)/70=6/175$.

# Context

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and our [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816), especially the [diagonal reduction and overlap test](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/c040409583e10d9d30d4baf6e349c70fb1002ce3/yang/balanced.md). The overlap test there did not exclude a better distant maximizer. Here the adapted two-form in (5) and the complementary-degree estimate (7) give the global conclusion without a closeness assumption.
* Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Table 1 (the numerical experiment for $d=12,N=8,K=4$), Theorem 5.5, Conjecture 5.6 and Lemma 5.7; [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8, on the leading asymptotics and the distinction from exact optimality.
* Carlen, Lieb and Reuvers, [Entropy and entanglement bounds for reduced density matrices of fermionic states](https://arxiv.org/pdf/1403.3816v3), Theorem 2.7 and Corollary 3.7 (trace-one comparison); Luo, [On Maximum Norm of Exterior Product and A Conjecture of C.N. Yang](https://arxiv.org/pdf/1409.3931v4), Section 2 and Theorems 1 and 2 (restricted classes).

The proof does not depend on a numerical optimization or a finite verification.
