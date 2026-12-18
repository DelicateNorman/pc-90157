---
title: "A joint bound within two per cent of Yang pairing for 28 fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

For $m>14$, $1\le r\le13$ and complex unit forms $\Psi$ of degree 28 on $2m$ orbitals, let $B_{m,r}$ be the maximum of $\lambda_{\max}(R_{2r}(\Psi))$. We use the normalization of [Q]: $R_h(V)=A A^*$, $A_{I,J}=\langle e_I e_J,V\rangle$ at $|I|=h$, $|J|=\deg V-h$, with orthonormal increasing determinants, exterior multiplication and inner product linear in the second entry. Thus the trace is $\binom{28}{2r}$ for the reduction in the theorem.

For **every** allowed $m,r$,
$$
 1\le \frac{B_{m,r}}{f_{m,r}}<\frac{51}{50},
 \qquad f_{m,r}=\binom{14}r\binom{m-14+r}r\bigg/\binom mr.
$$
The new upper bound replaces $47/40$ in [C]. The lower bound is attained as a trial value by the normalized fourteenth power of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$. The equality theorem of [C] gives ratio one for $m\le315$; the present result does not establish exact optimality in general beyond that interval.

By transposition take $r\le7$. The ratios for $r=1,2,3$ are one by [R,F,S]. We treat **all four** remaining cuts together. The point of selecting the largest ratio is that the comparison which moves one pair from the larger of the two factors to the smaller is available even when the new split has not yet been estimated individually.

# A simultaneous comparison

We first show $B_{m,r}/f_{m,r}<201/200$ for $r=4,5,6,7$ at each of the following half-dimensions:
$$
 350,\ 390,\ 440,\ 500,\ 560,\ 620,\ 700,\ 800,\ 935,\ 1130,\ 1430,\ 1950,\ 3000,\ 6000. \tag{1}
$$
Fix one $m$ on this list. For positive half-degrees $j_i$ summing to $m$ let $F_j$ be the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ on triples of unit forms of degrees $b_i=2j_i$, and set
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
The order of entries does not affect either number. The trial of normalized pairing powers in a common basis gives $f_j$ by counting. For $j=(r,14-r,m-14)$ we have $f_j=f_{m,r}$ and $F_j=B_{m,r}$ by maximizing in the first two positions at fixed $*A_2$, using signed conjugate complementation.

Select an $r$ in the set of four that maximizes $B_{m,r}/f_{m,r}$. Write $k=14-r$, $l=m-14$, $j=(r,k,l)$ and $F=F_j,\ f=f_j$. Suppose
$$
 F\ge t,\qquad t=\frac{201}{200}f .
$$
Take a maximizing triple, phased to positive volume. It cannot be simultaneously paired. Keep all three positions distinct, **even when $r=k$**. As in [A,W], norming and orbital occupation give $A_s A_u=\sqrt F\,*A_a$ for distinct $s,u,a$, and $\sum_i R_1(A_i)=I$.

## All moves used

For each $s\to a$ in the list $0\to1,0\to2,1\to0,1\to2$ take $d=1,2,3$ pairs from $s$ to $a$ and call the new triple $j'$. For the remaining position $u$ and any $2d$-form $g$, norming gives
$$
 F\|\iota_g A_s\|^2=\|g A_a A_u\|^2
 \le F_{j'}\|g A_a\|^2=F_{j'}\|\iota_g(*A_a)\|^2,
$$
where $\iota_g$ is adjoint to multiplication by $g$. Write $x\le y\le z$ for the sorted entries of $j'$. Then
$$
 R_{2d}(A_s)\preceq \alpha R_{2d}(*A_a),\qquad
 \alpha=\frac{f_{j'}}{f}
 \begin{cases}
  1 & x+y=14,\ x\ge4,\\
  1002/1005 & (x,y)=(6,7),\ m>500,\\
  200/201 & \text{otherwise}.
 \end{cases}\tag{2}
$$
Indeed:

* Between 0 and 1 the smaller two entries sum to 14. If $x\ge4$, the new ratio is at most the selected ratio $F/f$; this includes permutations. If $x\le3$, use [R,F,S] and $F\ge t$.
* Moving to 2 leaves $x+y=14-d$. Sums 11 and 12 are exact by [J,L]. At sum 13, use [T] unless $(x,y)=(6,7)$. In that case apply [E] for $m\le500$. At **each** larger $m$ of (1), [E, Certificate tests] gives $F_{j'}/f_{j'}<501/500$ by an auxiliary certificate there. Dividing by $201/200$ gives $1002/1005$. The weaker global bound in [E] would not justify using this factor.

Thus (2) is available for whichever of the four cuts was selected. It does not rely on the conclusion at another point of (1).

# Positive combinations

Use **jointbound28.jsonl.gz**. For each $m$ of (1) there are four records in order $r=4,5,6,7$, one JSON line each:
$$
 [r,m,b,500,V,W_0,D',J,y'] .
$$
The 500 denotes excess in units of $1/100000$; $b=45$ for $m=350,390$, then 46. Use $V/10^9$ for $(\sigma,\eta_0,\eta_1,\eta_2)$ and the six rational pairs of $W_0$ for $d_0,d_1,d_2,u_0,u_1,u_2$. The cap tests [A, (4)] with the overlap conditions there are valid under our nonpairing hypothesis and $F\ge f$. Apply them at $j_i,m-j_i$ with the same $\eta_i$ to obtain
$$
 D_i=R_2(*A_i)\preceq d_i I,\qquad U_i=R_2(A_i)\preceq u_i I.
$$
Use the spectral test of [W, Common tests] at $y=b/10$, $d=d_2$, $p=182/[m(m-1)]$ on the twenty-eight-form $*A_2$. Namely require $1<y<d\le14(m-13)/m$ and the three strict signs from the recurrence in [W]. These checks give the nonnegative scalar
$$
 (d-p)^2(d-y)+\operatorname{Tr}[(D_2-pI)^2(yI-D_2)] . \tag{3}
$$

Use the projections, matrices and proofs of [W, Projection and trace notation; Matrices] with largest removal order six. Take the **unreduced** list from [W, The split into twelve and sixteen] with actual degrees $2r,2k,2l$, the moves (2), and threshold $t$. More explicitly, with $T_h(s,u)=\operatorname{Tr} R_h(A_s)R_h(A_u)$ and $S_0(s,u)=\sum_i(-1)^iT_i(s,u)$:

1. Take the five equations $\sum_u T_1(s,u)-b_s=0$ at $s=0,1,2$, then $S_0(0,2)-F=S_0(1,2)-F=0$, with $F=S_0(0,1)$. Append $F-t$ and 1.
2. For $(0,1),(0,2),(1,2)$ append $w_i,Q_i$ alternating at every $i$ from zero through the smaller degree. Take the moves (2) in the stated order, within each $d=2,3$, then $i=0,1,2$. Append the trace of right minus left against $R_{2d}(A_i)$, giving 24 scalars.
3. Use $M_1$ on $0,1$ then full $M_h$ at $h=2,\ldots,6$. These orders do not exceed the degrees or their complements. For each omitted index $a=0,1,2$ take compressed $K_2(a)$, then full $K_4(a),K_6(a)$ with caps $d_a$ and the sharp four- and six-particle bounds [F,S], respectively.
4. For each $a$ take the joint Gram, the five sandwiches of [W, Matrices] and then the sandwiches for the $d=1$ moves into $a$ in list order. Finish with (3).

In all the removal and joint Grams use
$$
 B_t=[G-(F-t)vv^t/D]/t,
$$
where $v$ is the column of binomial coefficients of the two remaining degrees and $D=\binom{2m-b_a}h$ as in [W]. Indeed $B_t-G/F=(F/t-1)(G/F-vv^t/D)\succeq0$ by projection and $F\ge t$. The real cubic traces use the same six operators as in [W], namely the identity, $U_0,U_1,U_2$ and the two half-lifts of the first two one-body reductions. No repeated-input identities are used at $r=7$.

Multiply entries of $y'$ outside the zero-based index set $J$ by $D'$. Read the resulting integers in row order, taking lower triangles row by row and reflecting. Leave the first five multipliers unrestricted. The other scalar multipliers and all leading principal minors of matrix multipliers are strictly positive. The weighted sum with trace products, counting off-diagonals twice, vanishes coefficient by coefficient. Coordinates are 1, the $28+2r$ mixed traces of positive orders, self traces through $\min(r,6),6,6$ and the 35 cubics. The counts **per record** are
$$
 \begin{array}{c|rrrr}
 r&4&5&6&7\\\hline
 \text{multipliers}&695&699&703&707\\
 \text{strict signs}&284&288&292&296\\
 \text{zero coefficients}&88&91&94&96
 \end{array}
$$
All summands are nonnegative while the constant row contributes strictly positively. The contradiction applies to every possible choice of the maximizing cut, proving the claim on (1).

# Intervening dimensions and the limit

Use the one-orbital deletion argument of [C, Uniform comparison for 28 fermions], with $a=2r,\ b=28-2r$ now for all four values of $r$. For even or odd $N>28$, let $V_N$ be the maximum squared product norm on unit forms of degrees $a,b$ in $N$ orbitals. Then
$$
 (N-28)V_N\le\frac{(N-a)(N-b)}{N}V_{N-1}.
$$
Indeed at a maximizing pair take the Fourier basis relative to an eigenbasis of the first one-particle reduction. Deleting any one orbital is multiplicative and gives first squared norm $1-a/N$. Summing the second squared norms gives $N-b$, while each product determinant survives $N-28$ deletions.

Here $V_{2m}=B_{m,r}$. As in [C], multiplication from $2q+1$ through $2m$ and cancellation of the even factors against the pairing ratio gives
$$
 \frac{B_{m,r}}{f_{m,r}}
 \le\frac{B_{q,r}}{f_{q,r}}\frac{H_r(q)}{H_r(m)},\qquad
 H_r(x)=\prod_{i=1,3,\ldots,a-1}\frac{2x-i}{2x-i-b}.
$$
Each factor decreases to one. Prepend 315 to (1) and put $c_{315}=1$, $c_q=201/200$ at all subsequent points. For each consecutive $q,q'$ and each $r$ check
$$
 c_q H_r(q)<\frac{51}{50} H_r(q'-1).
$$
For the last point $q=6000$ use 1 instead of $H_r(q'-1)$. There are 60 comparisons. The largest resulting ratio bound occurs at $r=7$ on the interval $350\le m\le389$ and is
$$
 \frac{3711330462744279570529774503935047}{3639387084578842965454888557375000}<1.019769 .
$$
This completes the proof.

# Reproduction

Use Python 3.10 or later with assertions enabled in the repository directory. Keep **jointbound28.jsonl.gz** compressed. The standard library suffices, with optional gmpy2 for the replay.

* **verifyjointbound28.py** checks all 56 records in raw traces. **replayjointbound28.py** uses transfer weights, complementary cubic generators, polarization, ratios from the actual sorted triples and reverse elimination. Both verify 39,256 multipliers, 16,240 strict signs and 5,166 zero coefficients.
* **checkjointbound28.py** tests 1,568 comparisons on disjoint determinants, 616 inequalities at 90 digits and all 39,256 entries on paired trials at ordinary caps and threshold $f$. It checks 1,760 rejections including omissions of individual cuts. **projectjointbound28.py** compares the products with 45,368 single-orbital steps grouped in pairs, and checks all four limits.
* Keep the imported **verifytwelve28.py**, **replaytwelve28.py**, **verifyextend26.py** and **verifyrange26.py** in the same directory. This calculation uses [E] as a theorem; see [E] to check its certificates separately.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/fourall.pdf).
* [S] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/ridge.pdf), Theorem 1.
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/exact66.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/all28.pdf).
* [T] [Ten out of 26 in every allowed even dimension](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/ten26.pdf).
* [C] [Every even cut of 26 and 28 through 630 orbitals](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/range630.pdf).
* [E] [Every even cut of 26 through 1000 orbitals and ten auxiliary bounds](https://github.com/DelicateNorman/pc-90157/blob/01e6a058dd3fd788ff9fb3c12e84899a30c55c63/extend26.pdf).
