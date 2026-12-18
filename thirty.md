---
title: "Yang pairing at every even cut of thirty fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Let $m>15$. For a complex unit thirty-form $\Psi$ on $2m$ orbitals take its split matrix $A_{I,J}=\langle e_I e_J,\Psi\rangle$ at $|I|=2r$, $|J|=30-2r$. Use exterior multiplication, orthonormal increasing determinants and inner product linear in the second entry. Put
$$
 B_{m,r}=\max_\Psi\lambda_{\max}(A A^*),\qquad
 f_{m,r}=\binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
The trace is $\binom{30}{2r}$ as in [Q].

For **every $m>15$ and $1\le r\le14$**,
$$
 1\le B_{m,r}/f_{m,r}<103/100 .
$$
For $16\le m\le27$ or **$52\le m\le120$**, we have $B_{m,r}=f_{m,r}$ and the maximizing states are exactly
$$
 P_{15}=\frac{\omega^{15}}{15!\sqrt{\binom m{15}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1} e_{2i},
$$
up to unitary change of basis and phase.

The new exact interval here is 104 through 240 orbitals. The finite calculations also give $B_{m,r}/f_{m,r}<101/100$ at the 29 points of (1). Exact optimality in all dimensions is not established.

# Simultaneous comparison

Use transposition to assume $r\le7$. For $r=1,2,3$ the sharp value and characterization hold in all allowed dimensions by [R,F,S]. Use [P] for $16\le m\le27$; in particular at $m=27$ the triple has a position of half-degree twelve, so neither initial exception of [P] applies.

For $j=(r,15-r,m-15)$ let $F_j$ be the maximum squared absolute volume coefficient of the product of unit forms $A_0 A_1 A_2$ in degrees $b_i=2j_i$. The order of the three half-degrees does not affect the maximum or the trial
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Counting pair splittings gives $f_j$ on the common powers $P_{j_i}$. Optimizing in the first two slots at fixed last input is the squared largest singular value of the split of $*A_2$ for signed conjugate complementation $*$. Hence $F_j=B_{m,r}$, $f_j=f_{m,r}$, and each maximizing state gives a last input.

Fix $m$ and take $r$ with the largest ratio $F_j/f_j$ among $r=4,5,6,7$, as in [J]. Write $F=F_j$, $f=f_j$. We will exclude a maximizing triple not simultaneously paired up to phases when $F\ge t$ for a specified $t\ge f$. At $t=f$ this proves the sharp claim with equality: if the largest ratio is greater than one, a maximizing triple at the selected ratio cannot be paired. If the largest ratio equals one, all four cuts tie by the trial, so **each** is eligible for the same argument. When $t>f$, ruling out such triples proves $F<t$ for the selected cut.

Take such a triple, phased to positive volume. Write $R_h$ for the split times its adjoint at order $h$ on any input. Norming each slot and using orbital occupations as derivations on volume [A] give
$$
 A_s A_u=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
with $s,u,a$ distinct in the first equality.

Use all $m=28,\ldots,120$ and the following list $\mathcal L$:
$$
 \begin{gathered}
 128,134,140,147,155,164,174,185,197,211,227,246,268,295,315,\\
 350,390,440,500,560,620,700,800,935,1130,1430,1950,3000,6000 .
 \end{gathered}\tag{1}
$$
Put $t=f(1+\delta/100000)$ for the selected cut. The choices are
$$
\begin{array}{c|c|r}
m&r&\delta\\\hline
28,\ldots,51&4,5,6&1000\\
28,\ldots,51&7&3000\\
52,\ldots,120&4,5,6,7&0\\
\mathcal L&4,5,6,7&1000
\end{array}
$$
For $28\le m\le51$ we seek the common strict bound $103/100$. Its failure would imply $F\ge t$ at the selected cut, whichever row applies. For $m$ in the list (1), the same argument excludes a largest ratio of $101/100$ or more.

## Allowed comparisons

Move $d$ pairs, $d=1,2,3$, from $s$ to $a$ for each arrow in the list
$$
 0\to1,\qquad0\to2,\qquad1\to0,\qquad1\to2 .
$$
Let $j'$ be the new triple and $u$ the remaining position. For any $2d$-form $g$ and $\iota_g$ adjoint to multiplication by $g$,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_u\|^2\le F_{j'}\|g A_a\|^2=F_{j'}\|\iota_g(*A_a)\|^2.
$$
Thus use
$$
 R_{2d}(A_s)\preceq\alpha R_{2d}(*A_a),\qquad
 \alpha=
 \begin{cases}
 f_{j'}/f & a<2,\ j_s-d\ge4,\\
 c' f_{j'}/t & \text{otherwise}.
 \end{cases}\tag{2}
$$
In the second case use $c'=1$ with just two exceptions:
$$
 c'=201/200\quad(a=2,\ d=1,\ m>315),\qquad
 c'=501/500\quad(a=2,\ d=2,\ m>500).
$$
To justify all these choices:

* Between 0 and 1 the two changed entries sum to 15. If $j_s-d\ge4$, both are at least four, so the ratio at $j'$ is at most $F/f$ by the choice of cut, including when the move just permutes them. If $j_s-d\le3$, [R,F,S] give $F_{j'}=f_{j'}$. This reasoning does not require the unchanged entry to be the largest.
* Moving to 2 leaves the other two entries summing to $15-d$. At sum 14 use the exact result through $m=315$ of [C] and then the fourteen auxiliary bounds of [J] at precisely the second line of (1). At sum 13 use [E] through $m=500$ and then its ten auxiliary bounds at precisely the last ten points of (1). At sum 12 use [L]. Thus $F_{j'}\le c'f_{j'}$ and $F\ge t$ suffice.

In particular no result about another dimension with thirty particles is required to justify (2).

# The spectral calculation at degree thirty

Use the caps from [A, Caps at order two] under the nonpairing hypothesis and $F\ge f$. Write $d_i,u_i$ for the caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$ respectively, with the same overlap parameter in the two orientations. We give the spectral test for $D=D_2$ since $Z=*A_2$ now has degree thirty. Write $c=d_2$, $p=210/[m(m-1)]$, $g(z)=1/[4(z-1)]$ and let $y$ be the specified threshold. Start at $a_{16}=c_{16}=0$ and for $t=15,\ldots,2$ put
$$
 \beta_t=1-\frac{2(t+1)}{t(m-14+t)},\quad
 a_t=1+\beta_t a_{t+1},\qquad c_t=\frac{2(15-t)}t+\beta_t c_{t+1}.
$$
Check $0<\beta_t<1$, $1<y<c\le15(m-14)/m$ and positivity of the three coefficients in powers of $s-2$ of
$$
 s[c+(s-1)y-1-a_2]-[s(c_2+28)-28]\,[g(c)+(s-1)g(y)] .
$$
These checks imply
$$
 (c-p)^2(c-y)+\operatorname{Tr}\big[(D-pI)^2(yI-D)\big]\ge0 . \tag{3}
$$

Indeed take the $s$ eigenvalues $\lambda_i>y$ of $D$ with orthonormal unit modes $v_i$, and put $e=\sum_i g(\lambda_i)$. We use the argument of [B, One eigenvector; Keeping the diagonal at the first step], not its dimension-specific constants. The single-mode proof requires only $\lambda_i>1$ and gives $R_1(v_i)\preceq g(\lambda_i)I$. Let $T_t$ be the sum of squared norms of all ordered words of $t$ removals $\iota_{v_i}$ applied to $Z$. Then $T_1=\sum_i\lambda_i$ and $T_2\le(a_2+c_2 e)T_1$ by [G, A bound for simultaneous removals], whose induction uses $m-15+t+1$ here.

For $s\ge2$ retain the first commutator step of [G, (6)] separately. The diagonal terms of the subtracted sum are nonnegative. Each crossed term is bounded in modulus by $28 w_i w_j$, $w_i=\sqrt{\lambda_i g(\lambda_i)}$, because a one-body action on the remaining 28 particles has norm at most 28 times the single-particle norm. Thus
$$
 T_1^2\le T_1+T_2+28\sum_{i\ne j}w_i w_j
 \le T_1+T_2+28(1-1/s)eT_1
$$
by Cauchy--Schwarz twice. If the excess above $y$ exceeded $c-y$, we would have $T_1>c+(s-1)y$ and $e\le g(c)+(s-1)g(y)$ by the chord bound for decreasing convex $g$ on $[y,c]$. Dividing by $T_1>0$ contradicts the checked polynomial. Counts zero and one use only the cap. This proves (3) since $p<1<y$ and $(\lambda_i-p)^2\le(c-p)^2$ for eigenvalues above $y$.

# Exact positive combinations

Keep **thirty.jsonl.gz** compressed. For each $m=28,\ldots,120$ and each $m$ in (1), in increasing order, it has four JSON lines for $r=4,5,6,7$ in that order:
$$
 [r,m,b,\delta,V,W_0,D',J,y'] .
$$
Use $y=b/10$ in the preceding test (this $b$ is separate from the degrees $b_i$). Use $V/10^9$ for $(\sigma,\eta_0,\eta_1,\eta_2)$ and the six rational pairs of $W_0$ for $d_0,d_1,d_2,u_0,u_1,u_2$. Check the overlap conditions of [A] and its tests (4) for $j_i$ and $m-j_i$ with the same $\eta_i$.

Use the unreduced list in [J, Positive combinations], based on [W, Projection and trace notation; Matrices], with the current degrees, threshold $t$, factors (2) and final row (3). We recall the row order to fix all changes. With $T_h(s,u)=\operatorname{Tr} R_h(A_s)R_h(A_u)$, set $S_0(s,u)=\sum_i(-1)^iT_i(s,u)$.

1. Take the three equations $\sum_u T_1(s,u)-b_s=0$ for $s=0,1,2$, then $S_0(0,2)-F=S_0(1,2)-F=0$ with $F=S_0(0,1)$. Append $F-t$ and 1.
2. For each of $(0,1),(0,2),(1,2)$ append all mixed transfer and rectangular rows $w_i,Q_i$ alternating from zero through the smaller degree. Next in arrow order take (2) at $d=2,3$ and within each trace right minus left against $R_{2d}(A_i)$ for $i=0,1,2$.
3. Append the square projection Gram $M_1$ on $0,1$, then full $M_h$ for $2\le h\le6$. These orders are at most both the degree and complementary degree of each slot. For each omitted index $a$ in order take compressed $K_2(a)$ and full $K_4(a),K_6(a)$ with caps $d_a$ and the sharp four- and six-particle estimates [F,S], respectively.
4. For each $a$ in order take the joint Gram, then the five sandwich matrices of [W, Matrices] and the comparisons $\alpha D_a-U_s$ for $d=1$ into $a$ in arrow order. Append (3).

Use $B_t=[G-(F-t)vv^t/D]/t$ throughout the removal and joint Grams, where $v$ is the column of the two binomial coefficients and $D=\binom{2m-b_a}h$ as in [W]. The enlargement relative to $G/F$ is $(F/t-1)(G/F-vv^t/D)\succeq0$ by projection.

Multiply entries of $y'$ outside the zero-based index set $J$ by $D'$. Use these integers in row order, reading lower triangles row by row and reflecting. The first five multipliers are unrestricted. Each subsequent scalar multiplier and all leading principal minors of matrix multipliers are strictly positive. With trace products counting off-diagonals twice, the weighted sum vanishes in each coordinate: 1, $30+2r$ mixed traces of positive orders, self traces through $\min(r,6),6,6$ and 35 real cubics. Here are the counts per record:
$$
 \begin{array}{c|rrrr}
 r&4&5&6&7\\\hline
 \text{multipliers}&699&703&707&711\\
 \text{strict signs}&288&292&296&300\\
 \text{zero coefficients}&90&93&96&98
 \end{array}
$$
Since each summand is nonnegative and the constant row contributes strictly positively, we have the required contradiction. This proves the exact interval and the bounds at all listed points.

# Comparison beyond 240 orbitals

For $4\le r\le7$, let $a=2r$, $b=30-2r$ and $V_N$ be the maximum squared norm of the product of unit forms of degrees $a,b$ in $N$ orbitals, even or odd. Then $V_{2m}=B_{m,r}$. As in [J, Intervening dimensions and the limit], for $N>30$
$$
 (N-30)V_N\le\frac{(N-a)(N-b)}N V_{N-1}.
$$
Indeed at an optimizing pair use the Fourier basis relative to an eigenbasis of the first one-particle reduction. Deleting any orbital is multiplicative and leaves the first squared norm $1-a/N$. The sum of the second projected squared norms is $N-b$. Each product determinant survives $N-30$ deletions.

Multiplication from $2q+1$ through $2m$ yields the factor
$$
 \prod_{i=0}^{a-1}\frac{2q-i}{2q-i-b}\frac{2m-i-b}{2m-i}.
$$
The even $i$ give $f_{m,r}/f_{q,r}$. Hence
$$
 \frac{B_{m,r}}{f_{m,r}}
 \le\frac{B_{q,r}}{f_{q,r}}\frac{H_r(q)}{H_r(m)},\qquad
 H_r(z)=\prod_{i=1,3,\ldots,a-1}\frac{2z-i}{2z-i-b}.
$$
Each factor of $H_r$ decreases to one. Prepend 120 to (1), taking $c_{120}=1$ and $c_q=101/100$ at the other points. For consecutive $q,q'$ and each $r$, integer multiplication verifies
$$
 c_q H_r(q)<\frac{103}{100}H_r(q'-1).
$$
Use 1 instead of $H_r(q'-1)$ at the final point $q=6000$. The largest of these 120 endpoint or limiting bounds occurs at $r=7,q=155$ and lies strictly between $1.029946$ and $1.029947$. This proves the uniform bound.

# Reproduction

Use Python 3.10 or later with assertions enabled in the repository directory. Keep **thirty.jsonl.gz** compressed. The standard library suffices; gmpy2 is optional.

* **verifythirty.py** tests the identities in raw traces and cubics with integer elimination for positivity. **replaythirty.py** uses mixed transfer weights, complementary cubic generators, polarization, reverse elimination and ratios from sorted triples. It checks the spectral estimate by expanded products at each integer count $2\le s\le\lfloor435/y\rfloor$, sufficient since $\operatorname{Tr}D=435$.
* **checkthirty.py** tests move coefficients on disjoint determinants, rows on paired spectra with ordinary caps and threshold $f$, the commutator at degree 30 on a complex input and rejection of altered records and coverage. **projectthirty.py** checks the auxiliary lists, individual orbital factors and limiting products.
* Keep **verifytwelve28.py**, **replaytwelve28.py**, **verifyjointbound28.py**, **verifyextend26.py** and **verifyrange26.py** for imports. The underlying 26- and 28-particle proofs are used as theorems; see [E,J] for their checks.

There are 488 records and 344,040 multipliers. In the two bases the checks give 143,472 strict signs and 45,994 zero coefficients. The dimension comparison uses 46,808 individual orbital steps.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/fourall.pdf).
* [S] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/ridge.pdf), Theorem 1.
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/exact66.pdf).
* [B] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/all28.pdf).
* [C] [Every even cut of 26 and 28 through 630 orbitals](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/range630.pdf).
* [E] [Every even cut of 26 through 1000 orbitals and ten auxiliary bounds](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/extend26.pdf).
* [G] [Simultaneous pair removal](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/spectrum.pdf).
* [P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/cross54.pdf) and [index](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/README.md), including all cuts through 52 orbitals.
* [J] [Joint comparison at 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/8eb081ce6afcba850bb5eec368da6eac0b22e566/jointbound28.pdf).
