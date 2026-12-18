---
title: "All even reductions except the middle one for twenty-four fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

**Theorem.** Take $2m$ orbitals, $m>12$, and an even cut $2r$ with $1\le r\le11$, $r\ne6$. For every complex unit twenty-four-form $\Psi$,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{12}r\binom{m-12+r}r\bigg/\binom mr .
$$
Equality holds precisely at $P_{12}$ up to phase and unitary change of basis, where
$$
 P_s=\frac{\omega^s}{s!\sqrt{\binom ms}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}.
$$
Here products are exterior products, increasing determinants are orthonormal, and the reduction in [Q] is the split matrix $(\langle e_I e_J,\Psi\rangle)_{|I|=2r,|J|=24-2r}$ times its adjoint. Thus the trace is $\binom{24}{2r}$. We use the inner product linear in the second entry. No hypothesis of pairing is imposed on the competitors.

By transposition it suffices to take $1\le r\le5$. Use [R,F,H,E] respectively for the first four. For $r=5$ the bound is $792\binom{m-7}5/\binom m5$ at trace 1961256. Use the volume formulation: at half-degrees $j=(5,7,l)$ with $l=m-12$, maximize the squared modulus of the coefficient of unit volume in $A_0A_1A_2$, with the $A_i$ arbitrary complex unit forms of degrees $b_i=2j_i$. Denote the maximum by $F$ and the paired value by
$$
 f=f_j=\frac{\prod_i (m-j_i)!}{m!\prod_i j_i!}.
$$
The three powers $P_{j_i}$ attain $f$ by counting. We show that these are the only maximizers up to a common basis change and separate phases. This gives the claimed result, since fixing $A_2$ and maximizing over $A_0,A_1$ gives the squared top singular value of the split of $*A_2$, for signed conjugate complementation $*$, and $*P_l$ agrees with $P_{12}$ up to phase.

For $13\le m\le27$ use [P]; the two exceptions of the initial 54-orbital theorem do not include $(5,7,15)$. For $m\ge651$ use [C, Theorem 2]. It remains to prove the assertion at $28\le m\le650$. The half-degrees $(6,6,m-12)$ are not used.

# Comparisons at a nonpaired maximizer

Suppose a maximizing triple is not simultaneously paired. We have $F\ge f$; phase the triple for positive volume. By norming and the derivation of volume by an orbital occupation [A],
$$
 A_s A_u=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
with $s,u,a$ distinct in the first formula. As in [A], on two-forms use
$$
 U_i=R_2(A_i),\qquad D_i=R_2(*A_i)=I+U_i-2L_i ,
$$
where $L_i$ is half the sum of the actions of $R_1(A_i)$ on the two orbitals. Hence $L_2=I-L_0-L_1$.

Move one pair from position $i$ to position $a$ only in the following three ways, using the cited sharp value $f_{j'}$ at the resulting triple:

| Move | $j'$ | Reference |
|:---|:---|:---|
| $0\to1$ | $(4,8,l)$ | [E] |
| $0\to2$ | $(4,7,l+1)$ | [E] |
| $1\to2$ | $(5,6,l+1)$ | [C], [B] |

For any two-form $g$, let $\iota_g$ denote the adjoint of multiplication by $g$. With remaining slot $v$, norming gives
$$
 f\|\iota_g A_i\|^2\le F\|\iota_g A_i\|^2
 =\|gA_aA_v\|^2\le f_{j'}\|g A_a\|^2
 = f_{j'}\|\iota_g(*A_a)\|^2 .
$$
Consequently
$$
 U_i\preceq\alpha_{ia}D_a,\qquad
 \alpha_{ia}=\frac{j_i(m-j_i+1)}{(j_a+1)(m-j_a)}. \tag{1}
$$

For each consecutive $m$ the corresponding decompressed line of **steps57.jsonl.gz** is
$$
 [4,m,b,V,W_0,d_0',J,y].
$$
The 4 denotes the highest order of removal used in the matrix tests. Read the four integers in $V$ divided by $10^9$ as $\sigma,\eta_0,\eta_1,\eta_2$, and the six rational pairs in $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$. Check the strict overlap conditions and the cap tests of [A, Caps at order two, (4)] at $q=j_i$ and $q=m-j_i$ with the same $\eta_i$, respectively. Since the assumed maximizer is not simultaneously paired, [A] gives
$$
 D_i\preceq d_i I,\qquad U_i\preceq u_i I .
$$
These caps are also used in the next estimate.

# A finite spectral test with the improved cap

Let $x=b/10$, $c=d_2$, $p=\binom{12}2/\binom m2$. The extra scalar inequality is
$$
 (c-p)^2(c-x)+\operatorname{Tr}\big[(D_2-p I)^2(xI-D_2)\big]\ge0 . \tag{2}
$$
Here $D_2$ is the two-particle reduction of $*A_2$, of degree 24. The constant uses the improved cap $c$, not the paired eigenvalue.

We give the verification because [C, Lemma] is stated only for $m\ge651$. We use its single-mode bound $h(d)=1/(4(d-1))$ for $d>x>1$ and the first-step estimate in its proof, both valid here: the single-mode calculation needs only $d>1$, and
$$
 \beta_t=1-\frac{2(t+1)}{t(m-11+t)}\in(0,1)\quad(2\le t\le12).
$$
Use the actual recurrence of [G] at $q=12$, with $A_{13}=B_{13}=0$,
$$
 A_t=1+\beta_t A_{t+1},\qquad B_t=\frac{2(12-t)}t+\beta_t B_{t+1},\qquad t=12,\ldots,2 .
$$
For the $s$ eigenvalues $d'_i>x$ counted with multiplicity, [C, Keeping the diagonal at the first step] gives for $s\ge2$
$$
 \sum_{i=1}^s d'_i\le 1+A_2+\big[B_2+22(1-1/s)\big]\sum_{i=1}^s h(d'_i).
$$
Check $1<x<c$ and check strict positivity of all three coefficients in powers of $s-2$ of
$$
 s[c+(s-1)x-1-A_2]-[s(B_2+22)-22]\big[h(c)+(s-1)h(x)\big]. \tag{3}
$$
If the sum of the eigenvalues above $x$ exceeded $c+(s-1)x$, the secant of the decreasing convex function $h$ on $[x,c]$ would bound the sum of $h(d'_i)$ by $h(c)+(s-1)h(x)$. Thus (3) rules this out. The sum of the positive excesses over $x$ is at most $c-x$, also for $s=0,1$ by the cap. This proves (2) because $p<1<x$ and $(d'_i-p)^2\le(c-p)^2$.

# A positive combination

The rows are those of [B, The finite check] with $k=7$, threshold $t=f$, moves as in (1), the six caps above and an extra scalar at the end. We use the proofs in [A,B] and specify the full list to remove any ambiguity. In particular there are no weighted moves.

Use $N=2m$,
$$
 T_h(s,u)=\operatorname{Tr} R_h(A_s) R_h(A_u),\qquad
 S_h(s,u)=\sum_{i=0}^{\min(b_s,b_u)}(-1)^i\binom{b_u-i}h T_i(s,u),
$$
with $T_0=1$ and self symmetry $T_h(s,s)=T_{b_s-h}(s,s)$. The exterior norm expansion gives $F=S_0(0,1)$.

## Order of the rows

1. Use the five vanishing equations $\sum_u T_1(s,u)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F$ and $S_0(1,2)-F$. Append $F-t$ and 1.
2. For $(s,u)=(0,1),(0,2),(1,2)$ in order, append $w_i,Q_i$ alternating for increasing **odd** $1\le i<b_s$. Use the full triangular definitions of [A] before selecting the odd indices. These are squared projection norms since $b_s\le b_u$ and $b_s+b_u\le N$.
3. Append the square projection Grams $M_h$ of [A] in order for $h=1,2,3,4$, keeping only positions 0 and 1 at order one and all three otherwise. Each order is at most every $b_i$ and $N-b_i$.

Next take $a=0,1,2$ in order with $s<u$ the remaining positions and $p=m-j_a$. At $h=2$ then 4 let $v_i=\binom{b_i}h$ for $i=s,u$, $v=(v_s,v_u)^t$, $d=\binom{2p}h$ and
$$
 G=\begin{pmatrix}S_h(u,s)&z\\z&S_h(s,u)\end{pmatrix},\quad
 z=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,u),\qquad
 B=\frac{G-(F-t)vv^t/d}{t}.
$$
With $P$ the order-$h$ trace Gram on $A_s,A_u,*A_a$ by the complement formulas of [A], use
$$
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda,
 \qquad \lambda=\begin{cases}d_a&h=2,\\ f_{(2,j_a,p-2)}&h=4.\end{cases}
$$
Indeed for $Wg=gA_a,\ N_s g=*((\iota_gA_s)A_u)/\sqrt F,\ N_u g=*(A_s(\iota_g A_u))/\sqrt F$, the real Hilbert–Schmidt Gram of $N_s,N_u,W$ has leading block $G/F$ and last column $(v^t,d)^t$. Applying $W^*$ gives the reductions with Gram $P$ by norming. We have $\|W\|^2\le\lambda$ by the caps or [F]. As in [B], projection off $W$ gives
$$
 B-G/F=(F/t-1)(G/F-vv^t/d)\succeq0.
$$
Thus $K_h(a)$ is positive semidefinite. At order two append its compression by rows $(1,0,-c_s),(0,1,-c_u)$ with $c_i=\binom{j_i}2/\binom p2$. At order four append the entire matrix.

## Joint and cubic rows

Use $E=(I,U_0,U_1,U_2,L_0,L_1)$ with trace formulas and the 35 real cubic traces of [A, Shared cubics]. They are symmetric by cyclicity and conjugation. Replace the nonidentity entries of $E$ by
$$
 U_i-\frac{\binom{j_i}2}{\binom m2}I\quad(i=0,1,2),\qquad
 L_i-\frac{j_i}m I\quad(i=0,1)
$$
respectively to form $E'$. Write $\mathcal L_V(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(V_i Z V_j)$ for either list $V$. Use the centered $U_2$ itself, as in [E].

For each $a$ in order, $s<u$ as above and $q=j_a$, append the following:

1. At order two use the eight-by-eight matrix
$$
 \begin{pmatrix} B&Y\\Y^t&\mathcal L_E(D_a)\end{pmatrix}
$$
with $Y$ the two rows of $\mathcal L_E(I)$ for $U_s,U_u$. This is the Gram of $N_s,N_u$ followed by the six $WE_i$, with upper block increased by $B-G/F$ [A]. Take the congruence changing the first two entries to $N_i-c_i W$ for $i=s,u$, and the last six to $W E'_i$ as in [B]. Use this transformed matrix.
2. Append $\mathcal L_{E'}$ of each of
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a .
$$
3. For each move to $a$ in the table append $\mathcal L_{E'}(\alpha_{ia}D_a-U_i)$ in order.

All of these matrices are positive semidefinite by [A] and (1). In particular the two majorants involving $L_a$ come from the two-particle removal count and its complementary version. The sandwich trace of a positive operator against any real combination of the test operators is nonnegative.

Finally append (2) as one scalar row. Expand $D_2=-I+U_2+2L_0+2L_1$ in the same coordinates.

## Contradiction and verification

Index from zero and multiply the entries of $y$ whose indices are **not** in $J$ by $d_0'$. Use these integers as multipliers in the order given, reading matrix multipliers by lower triangles, row by row, then reflecting. Use trace products with off-diagonal terms counted twice.

The exact checks are the following. Leave the five equation multipliers unrestricted. Check positivity for all other scalar multipliers and positive definiteness for every matrix multiplier. Check that the total weighted sum has zero coefficient on every one of the 82 coordinates: 1, the 34 mixed traces $T_h(s,u)$ with $s<u$ and $1\le h\le b_s$, self traces through order four at each position, and the 35 cubics. This is impossible on the assumed maximizer, since trace products of positive semidefinite matrices are nonnegative and the multiplier on 1 is strictly positive.

Thus every maximizing triple is simultaneously paired. This proves the theorem.

# Reproduction

Run the three scripts with assertions enabled, keeping **steps57.jsonl.gz** compressed. Numerical optimization is not required.

* **verifysteps57.py** checks the overlap inequalities, the six caps and the three coefficients in (3) per case. There are 623 records with 576 multipliers each. Across all records it checks 358,848 multipliers, 121,485 positive scalars or leading minors and 51,086 vanishing coefficients.
* **replaysteps57.py** uses the transfer coordinates and complementary cubic generators of [B], scalar polarization and reverse pivots. It computes (2) by expanding the trace polynomial, uses products instead of the backward recurrence, and tests (3) at each integer $s$ from 2 through $\lfloor 276/x\rfloor$. This suffices since $\operatorname{Tr}D_2=276$.
* **checksteps57.py** tests all 1,869 moves, checks 6,853 inequalities at 80-digit precision, checks 12,677 rejections of altered inputs and multiplies paired powers directly in small dimensions. It verifies the first-step commutator on complex inputs of degrees 22 and 24; reversing the crossed matrix order gives a different result in both tests.

Use Python 3.12, with optional gmpy2 for the replay.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/ridge.pdf), Theorem 1.
* [E] [Eight out of twenty-two, twenty-four and twenty-six](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/band789.pdf).
* [P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/README.md), including all cuts through 52 orbitals.
* [G] [The spectral estimate](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/spectrum.pdf).
* [B] [Twenty-two fermions through 1300 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/cut56.pdf).
* [C] [The Yang pairing bound for every even reduction of twenty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/7b096a6280261c04c19c3495fd82167dc6c3f379/close56.pdf).
