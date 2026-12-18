---
title: "Yang pairing for the six-particle cut of eighteen fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

On $\mathbb C^{2m}$ take ordinary exterior multiplication and increasing determinants orthonormal. Let $m\ge10$. For arbitrary complex unit forms $X,Y$ of degrees six and twelve, respectively,
$$
 \|XY\|^2\le f=84\,\frac{(m-6)(m-7)(m-8)}{m(m-1)(m-2)} .
$$
Only normalized powers of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ in a common orthonormal basis attain equality, up to separate phases. This gives all permutations of $(3,6,m-9)$ and the sharp largest eigenvalue of the six-particle reduction of eighteen fermions at trace $\binom{18}6=18564$ in [Q], with only paired equality. For eighteen particles the eight-particle cut, equivalently the ten-particle cut, is not settled in general here.

We use two earlier arguments from the same submission, [A] for the removal matrices and [C] for an exclusion estimate on the pair spectrum. When $m\le14$, the remaining half-degree is $m-9\le5$; use the two- and four-particle theorems, the two-six-form result and [A] as appropriate. For $15\le m\le27$ use the finite comparisons **cross42**, **cross46**, **cross48**, **cross52** and **cross54** in the [previous index](https://github.com/DelicateNorman/pc-90157/blob/4610ef0cd8e754fbab0074235381e411d6b8b3e2/README.md); the two exceptions to the first theorem of **cross54** do not occur. Assume $m\ge28$ henceforth.

# Common setup

Use **sixteen** [A] from “Positions and traces” through (5) with $(r,k)=(3,6)$. These steps use only $r,k\ge3$, $r\le k\le m-r-k$, the two- and four-particle bounds and norming; none of the numerical tables of [A] are used for $m\ge28$. The half-degrees are $j=(3,6,m-9)$ at positions $0,1,2$, and $b=2j$. Maximize the squared absolute volume of the product over all unit inputs $A_0,A_1,A_2$, and choose phases for positive volume. Denote the maximum by $F$. By complementation and norming this gives the required product maximum and the sharp eigenvalue at the trace above. Counting whole pairs gives $F\ge f$. The goal is to rule out a maximizing triple other than simultaneous pairing powers.

Here is the row convention for both certificates. With $T_i(s,t)=\operatorname{Tr}R_i(A_s)R_i(A_t)$ and $R_i$ the row Gram of the split at $i$, use 36 formal coordinates:
$$
 1;\quad T_i(s,s),\ \ 1\le i\le\min(4,j_s);\qquad
 T_i(s,t),\ \ 0\le s<t\le2,\ \ 1\le i\le b_s .
$$
Use $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$ and $F=\sum_i(-1)^i T_i(0,1)$. In [A] the five rows $E_0,\ldots,E_4$ vanish, $F-f,w_i,Q_i,L_a$ are nonnegative, and $M_h,J_h,G_a,K_h(a)$ are positive semidefinite whenever used below.

For a matrix row list its symmetric multiplier by lower triangle in row order, including the diagonal. Use the trace pairing, counting the off-diagonal twice. Write $M_1'$ for the principal submatrix on positions 0 and 1. Write $\mathcal W$ for the following 24 scalar rows: for $(s,t)=(0,1),(0,2),(1,2)$ in order, and within each pair $i=1,3,\ldots,b_s-1$ in order, append $w_i(s,t),Q_i(s,t)$ alternating.

# One identity for every $m\ge30$

Use the following ordered list:
$$
 \begin{aligned}
 &E_0,E_1,E_2,E_3,E_4,\quad F-f,\quad\mathcal W,\quad L_0,L_1,L_2,\\
 &M_1',\quad J_2,\quad G_0,G_1,G_2,\quad M_3,\quad J_4 .
 \end{aligned}
$$
Here we use the **full** two-by-two matrix $G_a$ of [A, (5)] for all three choices of $a$.

The 57 integer polynomials under key **36** of **tail36.json**, each given in ascending powers of $u=m-30$, make the weighted sum identically zero. All multipliers from $F-f$ onward are strictly positive or positive definite on $u\ge0$. These are finite polynomial checks:

* Form the rows using the recursions of [A] over $\mathbb Q(u)$. The monic least common multiple of all reduced denominators has degree 39 with positive constant and no negative coefficients. After clearing it, all entries have degree at most 43 and all multipliers degree at most 98. Expand through degree 141 and check zero in every coordinate.
* For a scalar multiplier or the first leading principal minor of a matrix multiplier, multiply by $(u+30)^3$. Use the larger leading principal minors unchanged. All these polynomials have positive constant and no negative coefficients (4,707 nonzero coefficients in total). The factor is positive; it avoids imposing a false coefficient sign on the unmodified polynomial multiplying $w_5(0,1)$.

Thus $F=f$ and $G_2=0$. As in [A, Sharpness], for $p=9$ the first map difference has real inner product $rk/(p-1)=9/4$ with the removal map of $*A_2$. Equality in the squared norm bound therefore forces $*A_2$ to attain Yang's two-particle bound. Thus $A_2$ is paired; the whole-pair block argument in [A] forces $A_0,A_1$ to be paired in the same basis, since $m>9$. This proves the theorem in this range.

# The two remaining cases: 56 and 58 orbitals

The preceding sign test is used only from 30 onward. For $m=28,29$ assume a **nonpaired maximizing triple** exists. We sharpen the two-particle cap $\lambda_2$ of [A, (4)] for omitted positions $a=0,1$ only. Divide each entry after $m$ by 1,000:
$$
 \begin{array}{c|rrrrr}
 m & \sigma &\eta_0&\eta_1&d_0&d_1\\\hline
 28&835&862&750&3550&5420\\
 29&842&868&760&3570&5480
 \end{array}
$$

**Verification of the caps.** Use [C, Pair caps under the nonpairing hypothesis]. The tests there use only a nonpaired maximum with $F\ge f$, not the maximality of its ratio over other triples. For $i=0,1,2$ set $v_i=\binom{j_i}2/\binom{m-j_i}2$. Check
$$
 \tfrac12<\sigma<1,\quad
 \sigma^2-\sigma+2\prod_i\frac{j_i}{m-j_i}>0,\quad
 \sigma^2>v_0v_1,\quad
 \sigma^3>\sigma\sum_{i<t}v_i v_t+2v_0v_1v_2 .
$$

Fix $a=0,1$, let $i,t$ be the other positions, put $q=j_a,\ \eta=\eta_a,\ d=d_a$ and $y=3\sigma/(2-\sigma)$. Check
$$
 0<\eta<y,\qquad
 4\eta-(y-\eta)^2>
 \sqrt{\frac{j_i j_t}{(m-j_i)(m-j_t)}}\left(4-(y-\eta)^2\right)>0 .
$$
The left numerator is positive, so one can square. By the paired overlap argument of [C], in any basis the absolute overlap of $A_a$ with the normalized $q$-th pairing power is then below $\eta$. Specifically the first four tests put the maximal sum of the three real paired coefficients, with volume and phase product fixed, at most $y$. An overlap of size at least $\eta$ would give a larger sum by varying the opposite phases on the other positions.

Now put
$$
 D=\frac{(q+1)(m-q)}m,\qquad
 L=\frac{m(D-1+\eta^2)}d,\qquad J=q\left(1-\frac d{q+1}\right).
$$
For each table entry direct substitution gives
$$
 1<d<D,\qquad 4(q+1)^2 J\le q^2 L,\qquad LJ<q^2 .
$$
These are [C, (8)]. To recall the implication, if the largest squared pair creation norm $d'$ on $A_a$ exceeded $d$, the sum $S$ of canonical coefficients of the top unit two-form would satisfy $S^2\le L$ by [C, (6)]. By [C, (7)] the mean occupied weight $x$, counting singles with half weight, satisfies $x^2\le J$ and $d'\le1+Sx-(1+1/q)x^2$. With $S$ replaced by $\sqrt L$ the quadratic is increasing up to $\sqrt J$, so $d'\le d-q+\sqrt{LJ}<d$. By complementation the resulting creation cap $d$ is a removal cap on $*A_a$.

**Finite identities.** In $K_2(a)$ and hence $G_a$ replace $\lambda_2$ by $d_a$ for $a=0,1$. Leave $a=2$ and all order-four caps unchanged. Use
$$
 \begin{aligned}
 &E_0,E_1,E_2,E_3,E_4,\quad F-f,\quad 1,\quad\mathcal W,\quad M_1',M_2,M_3,M_4,\\
 &G_0,K_4(0),\quad G_1,K_4(1),\quad G_2,K_4(2).
 \end{aligned}
$$
Use the **uncompressed** three-by-three matrices $M_2,M_4,K_4(a)$. The 79 integers in **fin36.json** under each key **28**, **29** give zero as the weighted sum in each of the 36 coordinates. Check by rational substitution; from $F-f$ onward every scalar multiplier and every leading principal minor of every matrix multiplier is positive. Thus the term at the constant row $1$ is strictly positive while all others are nonnegative, a contradiction. No nonpaired maximizing triple exists, completing the proof.

# Checks and sources

**verify36.py** checks the rational cap tests, the two finite certificates and the polynomial proof, including all signs. **replay36.py** uses the transfer coordinates, alternating contractions, polarization of the Gram quadratic forms and the alternative complementary trace from [A, Alternative checks]. The coordinate substitution adds at most 12 to the cleared degree, so the 154 checks at $m=30,\ldots,183$ suffice since $141+12=153$. For an independent sign check on integer arguments it computes the forward differences at zero of every unmodified leading minor (including the scalars) through a degree bound. These are the coefficients in the basis $\binom ui$; all are nonnegative with positive constants. It also checks the two finite identities in the new coordinates and rejects 215 perturbed entries. **check36.py** compares cap hypotheses at higher numerical precision and runs direct complex examples with the exterior code of [A]. The decimal tests are supplementary.

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). Yang's two-particle theorem in Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5.
* Zhang and Cui, prior materials for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [A] [Every even cut of fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/4610ef0cd8e754fbab0074235381e411d6b8b3e2/sixteen.pdf); [C] [Rectangular projections and sharp Yang pairing through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4610ef0cd8e754fbab0074235381e411d6b8b3e2/cross42.pdf). Also the [four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/4610ef0cd8e754fbab0074235381e411d6b8b3e2/fourall.pdf) and [two six-forms](https://github.com/DelicateNorman/pc-90157/blob/4610ef0cd8e754fbab0074235381e411d6b8b3e2/sixall.pdf).
