---
title: "Every even cut of 26 and 28 fermions through 630 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Take $n=13$ or $14$, $n<m$ and $1\le r<n$. For a unit form $\Psi$ of degree $2n$ over $\mathbb C^{2m}$ let $R_h(\Psi)=A A^*$ with $A_{I,J}=\langle e_I e_J,\Psi\rangle$, $|I|=h$, $|J|=2n-h$. Use the exterior product, orthonormal increasing determinants and the inner product linear in the second entry. Write
$$
 B_{n,r}(m)=\max_\Psi\lambda_{\max}(R_{2r}(\Psi)),\qquad
 f_{n,r}(m)=\binom nr\binom{m-n+r}r\bigg/\binom mr .
$$
The trace is $\binom{2n}{2r}$, as in [Q].

**For $m\le315$ we have $B_{n,r}(m)=f_{n,r}(m)$.** The maximizing states are precisely the pairing powers
$$
 P_n=\frac{\omega^n}{n!\sqrt{\binom mn}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
up to phase and unitary change of basis. In addition, for every $m>14$ and every allowed $r$,
$$
 B_{14,r}(m)<\frac{47}{40} f_{14,r}(m).
$$
We do not settle exact optimality in general beyond 630 orbitals.

The previous results [U,W] give the sharp claim up to $m=176$. By transposition assume $r\le n/2$. At $177\le m\le315$ all cases with $r\le5$ are covered by [T] for $n=13$ and Yang's theorem [R], [F,S] and [E,H] for $n=14$ (the eight- and ten-particle theorems reach $m=355,315$, respectively). We prove the three remaining statements in this order:
$$
\begin{array}{c|c|r|l}
 n&r&\text{trace}&f_{n,r}(m)\\\hline
 13&6&9657700&1716\binom{m-7}6/\binom m6\\
 14&6&30421755&3003\binom{m-8}6/\binom m6\\
 14&7&40116600&3432\binom{m-7}7/\binom m7
\end{array}
$$

# Three finite calculations

For each row take $k=n-r,\ l=m-n,\ j=(r,k,l)$, $N=2m$ and $b_i=2j_i$ for $i=0,1,2$. Write $F$ for the maximum squared absolute volume coefficient of the product $A_0 A_1 A_2$ of unit forms of those degrees. Put
$$
 f=f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}= f_{n,r}(m).
$$
Counting pair splittings gives $f$ for the common pairing powers. For fixed $A_2$, optimizing in the other slots gives the squared largest singular value of the split at $2r$ of $Z=*A_2$, with $*$ signed conjugate complementation. Hence $B_{n,r}(m)=F\ge f$, and any maximizing state gives a last slot. When $r=k$, the polarization identity and parallelogram law for the symmetric bilinear product at that fixed last slot allow taking $A_0=A_1$ [W]. It suffices to show simultaneous pairing of all maximizing triples under consideration, with this restriction at $r=k$.

Assume such a triple is not simultaneously paired and choose phases giving positive volume. We use the row definitions and lemmas of [W, Comparisons on a maximizing triple through Matrices] at threshold $f$ and largest removal order $H=6$. We specify all changes and check the dimension-dependent hypotheses. In particular
$$
 A_s A_t=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,t,a$ in the first relation. They follow by norming and orbital occupation, also for a diagonal triple attaining the unrestricted maximum.

## Moves

Move $d$ pairs from $s$ to $a$ to obtain $j'$. For the moves used below,
$$
 R_{2d}(A_s)\preceq \alpha R_{2d}(*A_a),\qquad
 \alpha=\frac{f_{j'}}{f}
 =\frac{\binom{j_s}d\binom{m-j_s+d}d}{\binom{j_a+d}d\binom{m-j_a}d}. \tag{1}
$$
Indeed for a $2d$-form $g$ and remaining index $t$, norming gives $F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le F_{j'}\|g A_a\|^2$, with $\iota_g$ adjoint to multiplication. Use $F_{j'}=F$ on permutations, otherwise $F_{j'}=f_{j'}$ as justified next. For $d=1$ this yields matrix tests, and for $d=2,3$ we trace the difference against the indicated reductions as in [W, (3)].

* For $(6,7,l)$ use $0\to1,0\to2,1\to0,1\to2$, each for $d=1,2,3$. In the third move $d=1$ is a permutation. Between 0 and 1 the other outcomes have a half-degree at most three or the two smaller half-degrees $(4,9),(5,8)$. Use [R,F,S,T]. Moving to 2 leaves the two smaller entries summing to $10,11,12$, covered by [I,J,L].
* For $(6,8,l)$ use the same list except **omit** $1\to0$ at $d=1$; at $d=2$ that move is a permutation. The other outcomes between 0 and 1 use [R,F,S,E,H]. Moving to 2 leaves a sum of $11,12,13$, covered by [J,L,T] and the just-proved $(6,7,m-13)$.
* For $(7,7,l)$ use $0\to1,0\to2$, each for $d=1,2,3$. Moving to 1 uses the preceding $(6,8,l)$, then [H,E]. Moving to 2 uses the same results for sums $11,12,13$ as in the previous case.

## Common input and tests

Use one decompressed JSON line per $m$ in increasing order, from 177 through 315 inclusive:
$$
\begin{array}{c|l|l}
(r,k)&\text{file}&\text{record}\\\hline
(6,7)&\text{range26.jsonl.gz}&[6,m,43,c,V,W_0,D',J,y']\\
(6,8)&\text{range28-6.jsonl.gz}&[6,m,45,V,W_0,D',J,y']\\
(7,7)&\text{range28-7.jsonl.gz}&[m,45,V,W_0,D',J,y']
\end{array}
$$
Here $c=0$ for $m\le230$, $c=1$ otherwise. Divide $V$ by $10^9$ for $(\sigma,\eta_0,\eta_1,\eta_2)$. The six rational pairs of $W_0$ are the caps $d_0,d_1,d_2,u_0,u_1,u_2$. Use [A, Caps at order two, (4)] with $q=j_i,m-j_i$ respectively and the same $\eta_i$. The strict overlap hypotheses hold in every record and apply since the triple is not simultaneously paired and $F\ge f$. Thus $D_i=R_2(*A_i)\preceq d_i I$, $U_i=R_2(A_i)\preceq u_i I$.

Use [T, (2)--(3)] at $n=13$, [H, Input and spectral row] at $n=14$, with degree $2n$ on $Z$. Explicitly set $d=d_2$, $p=n(n-1)/(m(m-1))$, $y=43/10,45/10$ respectively and $g(x)=1/[4(x-1)]$. From $a_{n+1}=c_{n+1}=0$ run
$$
 \beta_i=1-\frac{2(i+1)}{i(m-n+i+1)},\quad
 a_i=1+\beta_i a_{i+1},\quad c_i=2(n-i)/i+\beta_i c_{i+1},\quad i=n,\ldots,2.
$$
Check $1<y<d\le n(m-n+1)/m$ and positive coefficients in powers of $s-2$ of
$$
 s[d+(s-1)y-1-a_2]-[s(c_2+2n-2)-(2n-2)]\,[g(d)+(s-1)g(y)] .
$$
These tests imply the positive excess of the spectrum of $D_2$ above $y$ sums to at most $d-y$; they need no large-dimension hypothesis. Since $p<1$, the last scalar row is
$$
 (d-p)^2(d-y)+\operatorname{Tr}\big[(D_2-pI)^2(yI-D_2)\big]\ge0. \tag{2}
$$

## Rows for twelve out of twenty-six

Apply [W, The split into twelve and sixteen] with the degrees now $12,14,N-26$, using the following precise list. In particular use all mixed projections and, when $c=1$, extra self projections on $Z$.

1. With $T_h(s,t)=\operatorname{Tr}R_h(A_s)R_h(A_t)$ and $S_0(s,t)=\sum_i(-1)^iT_i(s,t)$ take the three equations $\sum_t T_1(s,t)-b_s=0$, then $S_0(0,2)-F=S_0(1,2)-F=0$, where $F=S_0(0,1)$. Append $F-f$ and 1.
2. Use [W, Projection and trace notation]: on $(0,1),(0,2),(1,2)$ append $w_i,Q_i$ alternating for every $i$ from zero through the smaller degree. For each move in list order append (1) traced against $R_{2d}(A_i)$ at $d=2,3$, within each at $i=0,1,2$. Use right minus left, giving 24 rows.
3. Only for $c=1$, form
$$
 T_h^*=\sum_{i=0}^h\binom{52-N}{h-i}T_i(2,2),\qquad
 T_{26-h}^*=T_h^*,\qquad 0\le h\le13 .
$$
These are the self traces of $Z$, using falling-factorial binomials also for negative upper arguments. Indeed the double complement formula of [W] has coefficient at $T_i(2,2)$ given by extracting degree $h-i$ in
$(1+x)^{26-i}(1-x/(1+x))^{b_2-i}=(1+x)^{52-N}$.
Apply the transfer and square projection formulas of [W] with both degrees 26. Append the $w_i^*$ at even $i=0,2,\ldots,26$, then $M_i^*$ at every $i=7,\ldots,26$. All are nonnegative, and $26\le N-26$.
4. Append $M_1$ on $0,1$, then full $M_h$ at orders 2 through 6. For each omitted index $a=0,1,2$ take compressed $K_2(a)$ and full $K_4(a),K_6(a)$. The removal bounds at these three orders use $d_a$ and the two theorems [F,S] respectively.
5. For each $a$ use the joint Gram followed by the five sandwich matrices of [W, Matrices] and the additional sandwiches of $\alpha D_a-U_s$ for $d=1$ moves into $a$, in list order. Append (2).

This gives 699 multipliers for $c=0$, 733 for $c=1$. The coordinates are 1, the 38 positive-order mixed traces, self traces through $6,6,6+7c$ respectively, and the 35 real cubics of [W]. Thus there are $92+7c$ coordinates.

## Rows at both cuts of twenty-eight

Take the two lists of [W, The split into twelve and sixteen; The split into two fourteens] **unchanged** at $H=6$. Indeed (1) is justified above throughout the extended interval, the other removal bounds use only $d_a$ and [F,S], and the cap and spectral tests were rechecked for every dimension. The diagonal identity $Q_{13}(0,2)=0$ in [W] uses $N+b_0-b_2=42$ and differentiation of $A_0^3$, independent of $m$. The extra self projections there use degree 28 with $28\le N-28$. These are the same 94 and 46 coordinates as before.

## Contradiction

Multiply the entries of $y'$ outside the zero-based index set $J$ by $D'$. Read the resulting integers in row order; for matrices read the lower triangle row by row and reflect. The first five multipliers (four for the diagonal case) are free. All remaining scalar multipliers and leading principal minors of matrix multipliers are strictly positive. The weighted sum, using trace products so off-diagonals count twice, vanishes identically in the indicated coordinates. Here are the exact verification counts over 139 records in each row:
$$
\begin{array}{c|r|r|r}
 (r,k)&\text{multipliers}&\text{strict signs}&\text{zero coefficients}\\\hline
 (6,7)&100051&42922&13383\\
 (6,8)&94798&39754&13066\\
 (7,7)&42534&25437&6394
\end{array}
$$
In each calculation cap tests II and III of [A] occur 417 times each. Every summand is nonnegative and the constant row contributes strictly positively. This contradiction, applied in the stated order, proves the finite result including all equality cases.

# Uniform comparison for 28 fermions

By [R,F,S,E,H] and transposition we need only $r=6,7$. Take $k=14-r$, $a=2r$, $b=2k$. Let $V_N$ maximize the squared norm of the exterior product of unit forms of degrees $a,b$ in $N$ orbitals, even or odd. For $N>28$, as in [H],
$$
 (N-28)V_N\le\frac{(N-a)(N-b)}N V_{N-1}.
$$
Indeed at a maximizing pair choose a Fourier basis relative to an eigenbasis of the first one-body reduction. Deleting each orbital in turn gives first squared norms $1-a/N$, and second squared norms summing to $N-b$. Deletion commutes with exterior multiplication and each product determinant survives $N-28$ deletions.

Define
$$
 H_r(x)=\prod_{i=1,3,\ldots,a-1}\frac{2x-i}{2x-i-b}.
$$
Multiply the inequalities for $631\le N\le 2m$, $m>315$. The result telescopes, with even indices giving the ratio of the pairing values:
$$
 \frac{V_{2m}}{V_{630}}
 \le \prod_{i=0}^{a-1}\frac{630-i}{630-i-b}\frac{2m-i-b}{2m-i}
 =\frac{f_{14,r}(m)}{f_{14,r}(315)}\frac{H_r(315)}{H_r(m)} .
$$
Since $V_{2m}=B_{14,r}(m)$, $H_r(m)>1$ and
$$
 H_6(315)=\frac{5678635666125}{4859100276173},\qquad
 H_7(315)=\frac{233581213733275}{199223111323093}
$$
are both below $47/40$, the finite result implies the claimed comparison.

# Reproduction

Use Python 3.10 or later with assertions enabled. Keep the three data files compressed. Run the following scripts in the repository directory; the standard library suffices, with optional gmpy2 acceleration in the replays.

* **verifyrange26.py**, **verifyrange28.py** expand raw traces with rational arithmetic and test leading minors by integer elimination.
* **replayrange26.py**, **replayrange28.py** use mixed transfer weights, complementary cubic generators, polarization and reverse elimination. In the extra calculation at degree 26 use even self transfer weights of $Z$ as coordinates, as for degree 28 in [W]. Odd starts vanish by reversal. The replay reconstructs the original self traces of $A_2$ by convolution with $(1+x)^{N-52}$ through order 13. It checks the spectral inequality separately at all possible integer counts $s\ge2$ allowed by the trace.
* **checkrange.py** checks the moves, 4,587 inequalities at 80-digit precision and 11,945 entries on the paired trial with ordinary caps. It tests complex crossed removals at orders four and six and rejects 9,548 altered inputs. **projectrange.py** verifies the two-step projection identities by polynomial expansion and both terminal constants.

The degree-28 scripts import the row and arithmetic routines of **verifytwelve28.py**, **replaytwelve28.py**, **verifydiag28.py** and **replaydiag28.py** of [W]. The controls also use **checktwelve28.py** and **checkdiag28.py**. Interval coverage is checked by the new scripts. Numerical search choices, including changing row scales using a trial solution at $m=250$, are not inputs to the proof.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/fourall.pdf).
* [S] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/ridge.pdf), Theorem 1.
* [U] [Twelve out of twenty-six](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/cuts67.pdf).
* [E] [Eight out of twenty-eight](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/eight28.pdf).
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/exact66.pdf).
* [H] [Ten out of twenty-eight](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/ten28.pdf).
* [I] [Every even cut of twenty](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/strip67.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/all28.pdf).
* [T] [Ten out of 26 in every allowed even dimension](https://github.com/DelicateNorman/pc-90157/blob/19f00d3213d8c3ac6b0bdc4f31734ab2da57d954/ten26.pdf).
