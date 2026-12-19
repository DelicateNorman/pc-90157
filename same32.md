---
title: "Polarization and the even Yang cuts of 32 fermions from 108 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge54$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

It remains to prove the two cases $m=54,55$ to reach this threshold, since [O] gives the result for $m\ge56$. At 32 fermions the smaller range $17\le m\le27$ is also known [T]. This leaves $28\le m\le53$ for the all-cut assertion. The general question remains open.

We use the finite certificate system of [T] with one new scalar in the middle cut. This scalar can be negative on general triples. We first show why the two inputs in that cut can be chosen to coincide without changing the state whose equality case is at issue.

# Selecting the maximizing cut and its inputs

Use half-degrees $j=(r,16-r,m-16)$ and denote by $F_j$ the largest squared absolute volume of $A_0\wedge A_1\wedge A_2$ for unit forms of degrees $2j_i$. The paired trial gives
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}
 =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
For a paired last input the squared maximum over the other two is exactly $f_j$: after division by $\sqrt{f_j}$ the paired level has factor one, and each higher common primitive level $l$ has squared factor $\binom rl\binom{16-r}l/[\binom{m-r}l\binom{m-16+r}l]<1$ by the paired overlap formula used in [A].

Norming the first two factors at fixed $A_2$ gives the top squared singular value of $Z[2r]$ for $Z=*A_2$, with $*$ signed conjugate complementation [T]. Thus we may fix any maximizing $Z$ first. Take the phase of the volume positive.

By transposition and the two-, four- and six-particle results in [T] we need only $4\le r\le8$. Take **any** cut with maximal $F_j/f_j$ among those five. We have $F_j\ge f_j$. If some maximizing $Z$ there is not a pairing power up to phase and orbital unitaries, fix it. No triple for this $Z$ is simultaneously paired.

At $r=8$ write $B(X,Y)$ for the volume of $X\wedge Y\wedge A_2$. This is complex bilinear and symmetric since the input degree is even. Set $M=\max_{\|X\|=1}|B(X,X)|$. For unit inputs,
$$
 4|B(X,Y)|\le |B(X+Y,X+Y)|+|B(X-Y,X-Y)|
 \le M(\|X+Y\|^2+\|X-Y\|^2)=4M .
$$
Thus at this cut we can choose **the same** unit form for $A_0,A_1$, using a common phase for positive volume. This leaves $A_2$ fixed, and the resulting triple is still an unrestricted maximum. All norming and stationarity conditions for independent variations continue to hold.

Writing $T_h(s,t)=\operatorname{Tr}(R_h(A_s)R_h(A_t))$, we therefore have at $r=8$
$$
 T_{16}(0,1)-1=|\langle A_0,A_1\rangle|^2-1=0. \tag{1}
$$
This is the only extra row. Specifically it is the **negative** of the usual overlap deficit. In the mixed transfer weights $w_s$ for the two equal degrees, $T_{16}(0,1)=\sum_{s=0}^{16}(-1)^s w_s$ by the full-transfer formula in [T], and $\sum_s w_s=1$. So the same row in the second calculation is $-2\sum_{s\ \mathrm{odd}}w_s$.

# Ten finite certificates

Use [T, Comparing cuts at the same dimension; Excess at degree 32; Positive combinations, Finite interval], with $m$ now 54 or 55. Here are the hypotheses needed to use those rows.

* Transfers of pairs between the two short inputs use the maximal ratio or a known cut. Transfers of $l>0$ pairs from a short input to the last leave the short sum $16-l\le15$, so [C] applies. In detail, at a move from $s$ to $a$ with remaining position $t$ and target $j'$, norming gives
$$
 F_j\|\iota_g A_s\|^2=\|g\wedge A_a\wedge A_t\|^2
 \le F_{j'}\|g\wedge A_a\|^2
 \le F_j(f_{j'}/f_j)\|g\wedge A_a\|^2
$$
  for any $2l$-form $g$, with $\iota_g$ adjoint multiplication. When $j_s-l=1$ one may instead bound the product by inserting a unit two-form against $A_t$; use $d_t/f_j$ as in [T]. The short self-product bound for $A_0$ uses $2r\le14$ and is included **only** for $r<8$. The order-four and order-six reduction bounds use the corresponding general results cited in [T].
* Use the caps of [A, Caps at order two]. The overlap exclusion applies to the selected triple since it is a nonpaired global maximum with $F_j\ge f_j$. Write $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. Each record specifies $\sigma,\eta_0,\eta_1,\eta_2$ by dividing $V$ by $10^9$, and rational numerator-denominator pairs $W$ for the upper bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order. Verify the overlap tests and occupation parabolas anew at each record, including both orientations of the particle complement.
* Put $d=d_2$ for the cap on $D=D_2$, $x=e/10=49/10$, and $p=240/[m(m-1)]$. Check the three strict coefficient signs in [T, Excess at degree 32], using powers of $s-2$ for the count $s$ of eigenvalues exceeding $x$. This gives $\sum_i(\lambda_i(D)-x)_+\le d-x$. Consequently the last scalar is nonnegative:
$$
 (d-p)^2(d-x)-\operatorname{Tr}[(D-pI)^2(D-xI)]\ge0 .
$$
  Indeed below $x$ the trace summands are nonpositive, and above $x$ the squared factor is at most $(d-p)^2$.

Read **same32.jsonl.gz** as lines $[r,m,e,V,W,D',J,Y]$ in order of increasing $m$, then increasing $r$ within each $m$. Use exactly the finite row order in [T] with (1) inserted **immediately after** $F_j-f_j$ and the scalar $1$ when $r=8$. Thus it is at zero-based position 7. In particular the move rows, the self projections on $Z$ computed by double complementation, and the full cubic groups of [T] keep their order. There is no use of the asymptotic interval argument of [T].

At each position in $J$ use the corresponding integer from $Y$; elsewhere multiply by $D'>0$. The first five multiply equalities and are unrestricted. The rest are grouped by lower triangles, by rows; reflect and pair by trace so off-diagonal entries count twice. With (1) treated as a scalar block, every multiplier after the first five is positive definite. Check that the weighted sum is zero in every coordinate, including the constant. Counts **per dimension** are
$$
\begin{array}{c|rrrr}
 r&|Y|&\text{positive blocks}&\text{strict pivots}&\text{coordinates}\\\hline
 4&807&212&374&108\\
 5&813&216&378&110\\
 6&819&220&382&112\\
 7&825&224&386&114\\
 8&831&228&390&116
\end{array}
$$
Thus the ten records contain 8190 multipliers, 2200 positive definite blocks, 3820 strict pivots and 1120 exact cancellations. The integer identities were obtained by numerical semidefinite search and rational correction. Verification needs no numerical solver.

The scalar $1$ contributes strictly positively while every other term is nonnegative or zero. This contradicts the identity and excludes a nonpaired maximizing $Z$ at the selected cut. The largest ratio cannot exceed one: otherwise no paired state, which has the trial value, could attain it. Now all five ratios equal one by the paired lower bound. Apply the same argument with any of them selected, including ties. This proves the asserted equality characterization as well as the bound.

# Reproduction and controls

Use Python 3.10 or later with assertions enabled. Retain the earlier files beside these scripts. The raw proof uses the standard library; gmpy2 can accelerate the independent replay.

~~~sh
python3 -B verifysame32.py
python3 -B replaysame32.py
python3 -B checksame32.py
~~~

The first verifier uses the raw trace rows from **verifycut32.py**, inserting $T_{16}(0,1)-1$. The second uses **replaycut32.py**, with transfer weights, complementary cubic coordinates, the odd-weight version of (1) and reversed elimination. It also compares the excess estimate at the possible integer counts independently.

The controls evaluate 8190 entries on paired states with ordinary caps. They test 280 move expressions on disjoint determinants and 110 cap differences at 95-digit precision. They reject 246 alterations or omissions including sign reversal, switching dimensions, changing multipliers of (1) and deleting that row. They check complex polarization on 25 examples in the span of two disjoint 16-determinants. On these determinants the normalized volume against a fixed complementary determinant has the form $x_0 y_1+x_1 y_0$. Its maximum is one. The two different coordinate vectors attain it but give $-1$ in (1); taking both vectors to be $(1,i)/\sqrt2$ attains the same maximum and gives zero in (1). Thus the selection step really is needed for this row.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [O] [Orbital removals and the threshold of 112 orbitals](https://github.com/DelicateNorman/pc-90157/blob/092049c297732786cd5a1901c717a99ab0baa888/orbital32.pdf).
