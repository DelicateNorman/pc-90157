---
title: "Unequal cuts of 32 fermions without the middle cut"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Results

Use the normalization of [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [#1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). For a unit complex 32-form $Z$ in $2m$ orbitals write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for increasing index sets of sizes $h,32-h$. Products denote wedges, increasing determinants are orthonormal, and the inner product is linear in its second entry. Thus the trace is $\binom{32}h$.

**Theorem.** For $m>16$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))=
 \binom{16}r\binom{m-16+r}r\bigg/\binom mr
$$
in each of the following cases:
$$
\begin{array}{c|l}
 r&\text{half-dimension}\\\hline
 5,11 &17\le m\le27\ \text{or}\ m\ge33\\
 6,10 &17\le m\le27\ \text{or}\ m\ge42 .
\end{array}
$$
All maximizers are normalized sixteenth powers of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ up to phase and orbital unitaries, with no restriction on competitors.

The new cases at $r=5$ are $33\le m\le45$, and at $r=6$ they are $42\le m\le45$. We use [T] through $m=27$, [K] from $m=46$ and transposition. This does not settle all cuts in any of the new dimensions. We first close the comparison at the 10/22 split, then use that result for 12/20. In particular neither calculation assumes the 14/18 or 16/16 bound in these dimensions.

# A one-direction comparison

At one of the new $(r,m)$ take $j=(r,16-r,m-16)$ and $b_i=2j_i$. Write $F_j$ for the largest squared absolute volume coefficient of $A_0 A_1 A_2$ for unit forms of degrees $b_i$, and
$$
 f_j=\prod_{i=0}^2(m-j_i)!\bigg/\left(m!\prod_{i=0}^2 j_i!\right).
$$
For fixed $A_2$ the maximum over the first two inputs is the top eigenvalue of the split of $Z=*A_2$ in the theorem, for signed conjugate complementation. Thus every maximizing state arises. Write $F=F_j,\ f=f_j$. Common normalized pairing powers give $f$, the right side of the theorem. In particular $F\ge f$ without any comparison to another cut.

Suppose a maximizing triple is not simultaneously paired up to phases. Use positive volume. The slot equations and paired overlap and two-body cap tests of [A] apply: fixing two inputs gives a linear functional of norm $\sqrt F$, attaining that norm at the other input. These tests require maximization only for the current triple. We give their parameters below.

For a move of $l=1,2,3$ pairs from $s$ to $a$, let $j'$ be the new triple, $t$ the unchanged position. Use only
$$
 (s,a)=(0,1),\ (0,2),\ (1,2).
$$
In all of these moves $F_{j'}=f_{j'}$:

* A move to position 2 leaves the first two half-degrees summing to $16-l\le15$, covered by [C].
* A move from 0 to 1 at $r=5$ leaves a first half-degree of 4, 3 or 2, covered respectively by [E] since $m\le45<51$, and by the six- and four-particle results cited in [T].
* A move from 0 to 1 at $r=6$ leaves 5, 4 or 3. Use the **preceding step at the very same $m$** for 5, and the preceding references for 4 and 3.

Consequently for any $2l$-form $g$, with $\iota$ adjoint multiplication, the slot equation gives
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2
 \le f_{j'}\|g A_a\|^2=f_{j'}\|\iota_g(*A_a)\|^2 .
$$
Thus we may use
$$
 R_{2l}(A_s)\preceq(f_{j'}/f) R_{2l}(*A_a),
 \qquad
 \frac{f_{j'}}f=
 \frac{\binom{j_s}l\binom{m-j_s+l}l}{\binom{j_a+l}l\binom{m-j_a}l}.
$$
There is no move from 1 to 0. This is the change allowing the proof to work in the indicated order. The self-product of the first input has sum $2r\le12$ in half-degrees, so [C] applies there too.

# Finite certificates

Use the row definitions and proofs of [T, Positive combinations, Finite interval] with the changes below. For clarity we specify the complete ordering, parameters and bounds. The integer file **asym32.jsonl.gz** has 17 lines $[r,m,e,V,W,D',J,Y]$, increasing first in $m$, then in $r$. We use
$$
\begin{array}{c|c|r|r|r|r}
 r&m&e&|Y|&\text{pivots}&\text{coordinates}\\\hline
 5&33,\ldots,41&50&786&366&110\\
 5&42,\ldots,45&49&786&366&110\\
 6&42&50&792&370&112\\
 6&43,\ldots,45&49&792&370&112
\end{array}
$$

Write $D_i=R_2(*A_i)$, $U_i=R_2(A_i)$. Use $V/10^9$ for $\sigma,\eta_0,\eta_1,\eta_2$ and the numerator-denominator pairs $W$ for the caps on $D_0,D_1,D_2,U_0,U_1,U_2$, in order. Check [A, Caps at order two] at these values. These parameters include a cap $d$ on $D_2=R_2(Z)$. With $x=e/10$ the finite spectral test of [T, Excess at degree 32] applies. Specifically start $a_{17}=B_{17}=0$, and descend from $i=16$ through 2:
$$
 c_i=1-\frac{2(i+1)}{i(m-15+i)},\qquad
 a_i=1+c_i a_{i+1},\qquad B_i=2(16-i)/i+c_i B_{i+1}.
$$
Check $0<c_i<1$, $1<x<d\le16(m-15)/m$ and positivity of the three coefficients in powers of $s-2$ of
$$
 s[d+(s-1)x-1-a_2]-[s(B_2+30)-30]
 \left[\frac1{4(d-1)}+\frac{s-1}{4(x-1)}\right].
$$
This excludes a violation of $\sum_j(\lambda_j(D_2)-x)_+\le d-x$ with $s\ge2$ modes as in [T]; one mode uses the cap. The restoration count $m-15+i$ only uses that the output after $i+1$ removals meets at least $15-i$ pairs when nonzero. In particular this argument does not need $m\ge56$. The second program checks each integer $s=2,\ldots,\lfloor496/x\rfloor$ instead, sufficient since $\operatorname{Tr}D_2=496$.

In [T]'s notation $T_h(i,j)=\operatorname{Tr}R_h(A_i)R_h(A_j)$ and $S_h(i,j)=\sum_q(-1)^q\binom{b_j-q}h T_q(i,j)$, summing through $\min(b_i,b_j)$. Thus $F=S_0(0,1)$.

1. Use the five equations $\sum_j T_1(i,j)-b_i=0$ for $i=0,1,2$ and $S_0(i,2)-F=0$ for $i=0,1$, in order. Take $F-f$ and $1$, then alternating mixed transfer weights and rectangular projections $w_h,Q_h$ through the smaller degree for each of $01,02,12$.
2. In the three move directions listed above, use $h=2l=4,6$ and trace the operator difference, right minus left, against $R_h(A_i)$ in order $i=0,1,2$. This gives 18 scalar rows. Then take $f_{(r,r,m-2r)}-S_0(0,0)$.
3. Use self weights $w_h$ at all even indices from zero through degree on $A_0,A_1,Z$, then square projections $M_h(Z,Z)$ from $2j_1+1$ through 32. Use double complementation as in [T]: $T_h(2,2)=\sum_{i=0}^h\binom{2m-64}{h-i}\operatorname{Tr} R_i(Z)^2$. Here $m>32$.
4. Use $M_1$ on 0,1; $M_h$ on all three for $2\le h\le2r$; then on 1,2 through $2j_1$. For $a=0,1,2$ take compressed $K_2(a)$ and full $K_4(a),K_6(a)$ as in [T]. The cap at order two is that on $D_a$; the higher charges $\binom{m-j_a}l\binom{j_a+l}l/\binom ml$, $l=2,3$, use the known four- and six-particle results for **all three** choices of omitted slot.
5. Use the three full cubic groups of [T]: the centered joint Gram of size eight, five sandwiches of size six and then the size-six sandwiches for the one-pair moves **into** position $a$ from the specified list, in increasing donor order. Thus there are zero, one and two such final sandwiches respectively.
6. Finish with the scalar
$$
 (d-p)^2(d-x)+\operatorname{Tr}[(D_2-pI)^2(xI-D_2)],\qquad
 p=\frac{240}{m(m-1)}.
$$
It is nonnegative by the excess bound since $p<x$ and $(\lambda-p)^2\le(d-p)^2$ above $x$.

Multiply the entries of $Y$ outside the zero-based index set $J$ by $D'>0$. The first five entries are unrestricted. Read each remaining lower triangle by rows and reflect it. Check strict positivity of each resulting multiplier (positive definite for matrices) and pair by trace with the corresponding row or matrix, counting off-diagonal entries twice. The sum is identically zero: every coefficient including the constant cancels. Since the scalar 1 has a strictly positive multiplier, this contradicts the existence of the postulated triple.

Hence every maximizing triple is simultaneously paired and the paired trial gives the maximum. This proves both the value and the equality assertion, first for $r=5$, then for $r=6$.

# Checks

Use Python 3.10 or later with assertions enabled and the earlier scripts in the same directory. Keep the data compressed. The second calculation can use gmpy2.

~~~sh
python3 -B verifyasym32.py
python3 -B replayasym32.py
python3 -B checkasym32.py
~~~

The first calculation uses raw traces. It omits the direction $1\to0$ explicitly. The second uses transfer weights and complementary cubic coordinates and omits an inter-slot move at short sum 16 when it would increase the minimum half-degree. The integer tests use opposite elimination orders. Both calculations give 13386 multipliers, 6238 positive pivots and 1878 zero coefficients.

The controls evaluate 13386 entries on paired inputs using ordinary two-body caps. They check 357 move comparisons on disjoint determinants, recomputing the ratios by sorting the new triples, and 187 differences in the cap tests at 95 decimal digits. They reject 410 corrupted records or coverage lists, including wrong dimensions and cutoffs, truncated vectors and unit changes in selected multipliers. The search for the multipliers used numerical semidefinite optimization and rational correction. No numerical optimization is needed for verification.

# References

Zhang and Cui, earlier parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps at order two](https://github.com/DelicateNorman/pc-90157/blob/c146ec718c938fd787932583d51ee65ec0b16e16/six231.pdf).
* [C] [The theorem through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/c146ec718c938fd787932583d51ee65ec0b16e16/complete30.pdf).
* [E] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c146ec718c938fd787932583d51ee65ec0b16e16/band8.pdf).
* [T] [Thirty-two fermions: comparison and full row definitions](https://github.com/DelicateNorman/pc-90157/blob/c146ec718c938fd787932583d51ee65ec0b16e16/thirtytwo.pdf).
* [K] [All even cuts of 32 fermions from 92 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c146ec718c938fd787932583d51ee65ec0b16e16/kernel32.pdf).
