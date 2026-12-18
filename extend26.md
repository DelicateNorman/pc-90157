---
title: "Every even cut of 26 fermions through 1000 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Let $m>13$ and let $\Psi$ be any complex unit twenty-six-form on $2m$ orbitals. As in [Q], take orthonormal increasing determinants, exterior multiplication, and $R_h(\Psi)=A A^*$ for $A_{I,J}=\langle e_I e_J,\Psi\rangle$, $|I|=h$, $|J|=26-h$, inner product linear in the second entry. For $1\le r\le12$ put
$$
 B_{m,r}=\max_{\Psi}\lambda_{\max}(R_{2r}(\Psi)),\qquad
 f_{m,r}=\binom{13}r\binom{m-13+r}r\bigg/\binom mr .
$$
The trace is $\binom{26}{2r}$. Then
$$
 1\le\frac{B_{m,r}}{f_{m,r}}<\frac{101}{100}.
$$
For **every $m\le500$** the ratio is one, and the only maximizing states are
$$
 P_{13}=\frac{\omega^{13}}{13!\sqrt{\binom m{13}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
up to phase and unitary change of basis.

Only the split into twelve and fourteen needs work: all other even cuts are known in every allowed even dimension [T]. Use transposition to take $r=6$, trace 9657700, and write
$$
 f=f_{m,6}=1716\binom{m-7}6/\binom m6.
$$
The sharp result and equality cases through $m=315$ are from [C]. We do not establish sharpness at this cut beyond $m=500$.

# Certificate tests

Let $j=(6,7,m-13)$, $b_i=2j_i$ and $F$ be the maximum squared absolute volume coefficient on triples $A_0,A_1,A_2$ of unit forms of degrees $b_i$. Thus $F=B_{m,6}$ by the singular-value characterization at $*A_2$ with signed conjugate complementation $*$. The common pairing powers $P_{j_i}$ attain $f$ by counting the splittings.

For each listed $m$ set $t=f(1+\delta/100000)$. We rule out a maximizing triple with $F\ge t$ that is not simultaneously paired. For $\delta=0$ this proves the claimed equality, since any maximizing state can be used as $*A_2$. For $\delta>0$ it implies $F<t$ since paired triples have $F=f<t$.

Use the 195 records of **extend26.jsonl.gz**, one JSON line per $m$ in increasing order, each
$$
 [m,b,\delta,V,W_0,D',J,y'] .
$$
Here $b$ encodes a spectral threshold, not a slot degree. The parameters are
$$
 \begin{array}{c|r|r}
 m&\delta& b\\\hline
 316,\ldots,500&0&43\\
 560,620,700&200&43\\
 800,935,1130,1430,1950,3000,6000&200&44
 \end{array}
$$

## Rows and comparison factors

We use the row formulas and proofs in [C, Three finite calculations], specifically **Rows for twelve out of twenty-six** with $c=1$ at every dimension. Thus the removal orders stop at six, but self projections of $Z=*A_2$ extend to 26. Keep the five equations, the constant 1, all mixed and self projection rows, and the row order. We detail the tests and changes; in particular not every comparison can be improved by the factor $f/t$.

Fix a maximizing triple as above, phased to positive volume. For distinct $s,a,u$, norming gives $A_a A_u=\sqrt F\,*A_s$. Consider moving $d$ pairs from $s$ to $a$ to get $j'$, with $d=1,2,3$ for each of the moves
$$
 0\to1,\qquad 0\to2,\qquad 1\to0,\qquad 1\to2 .
$$
On $2d$-forms $g$, by complementation and the product bound with the new degrees,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_u\|^2
 \le F_{j'}\|g A_a\|^2= F_{j'}\|\iota_g(*A_a)\|^2
$$
for $\iota_g$ adjoint to multiplication by $g$. Here $F_{j'}$ is the maximum squared volume coefficient at $j'$.

For $s=1,a=0,d=1$ the new triple is a permutation, so $F_{j'}=F$. In every other case $F_{j'}=f_{j'}=\prod_i (m-j'_i)!/(m!\prod_i j'_i!)$. Indeed moves between 0 and 1 leave a half-degree at most five with the two smaller entries summing to thirteen. This uses [T]. Moving to 2 leaves the sum ten, eleven or twelve, covered by [I,J,L]. None of these comparisons requires an upper cutoff on $m$.

Use $R_{2d}(A_s)\preceq\alpha R_{2d}(*A_a)$, with
$$
 \alpha=1\quad\text{on the permutation},\qquad
 \alpha=\frac{f_{j'}}t=
 \frac{\binom{j_s}d\binom{m-j_s+d}d}
 {\binom{j_a+d}d\binom{m-j_a}d}
 \frac{100000}{100000+\delta}\quad\text{otherwise}.
$$
This specifies all four sandwich comparisons at order two and all 24 scalar traces at orders four and six in [C].

Replace the scalar $F-f$ by $F-t$. As in [W, Matrices], use the removal Gram with upper block $G/F$ and final column $(v^t,D)^t$, where $v_i=\binom{b_i}h$ for the two remaining slots and $D=\binom{2m-b_a}h$ at omitted slot $a$. Replace that upper block throughout the removal and joint tests by
$$
 B_t=\frac{G-(F-t)vv^t/D}{t}.
$$
Indeed $B_t-G/F=(F/t-1)(G/F-vv^t/D)\succeq0$ by projection off the last column's map. The order-four and order-six removal bounds remain valid by the unrestricted four- and six-particle theorems used in [C].

Use $V/10^9$ and the six rational pairs of $W_0$ exactly as in [C, Common input and tests]. The overlap and cap tests of [A] apply also when $\delta=200$: we are testing a nonpaired maximum with $F\ge t\ge f$. For $d_2$ the cap on $D_2=R_2(Z)$, take $y=b/10$ and $p=156/[m(m-1)]$. Check the recurrence and the three strict coefficient signs there for $n=13$, as well as $1<y<d_2\le13(m-12)/m$. By [T, (2)--(3)] these imply the same last scalar row
$$
 (d_2-p)^2(d_2-y)+\operatorname{Tr}[(D_2-pI)^2(yI-D_2)]\ge0.
$$

## Exact contradiction

Multiply entries of $y'$ outside the zero-based index set $J$ by $D'$. Use the resulting 733 integers in row order, with lower triangles row by row for matrices and trace products counting off-diagonals twice. The first five equation multipliers are unrestricted. All remaining scalar multipliers and leading principal minors of the matrix multipliers are positive. The weighted sum vanishes identically in the 99 trace and cubic coordinates of [C]. Thus the nonnegative summands add to zero, impossible because the constant 1 has strictly positive multiplier. This proves the finite assertions.

# Dimension comparison

We give the projection argument of [U] to specify exactly how the ten auxiliary bounds are used. Let $V_N$ denote the maximum squared product norm in $N$ orbitals, even or odd, for unit forms of degrees 12 and 14. Then $V_{2m}=B_{m,6}$ and for $N>26$,
$$
 (N-26)V_N\le\frac{(N-12)(N-14)}{N}V_{N-1}.
$$
At a maximizing pair take the Fourier basis relative to an eigenbasis of the first one-particle reduction. The projection deleting a single orbital is multiplicative and leaves the first squared norm $1-12/N$. Summing over the deleted orbital gives $N-14$ for the second projected squared norms and $(N-26)V_N$ for the projected product squared norms, by counting determinants.

For $m\ge a\ge500$, multiply from $2a+1$ through $2m$. The factors telescope to
$$
 \prod_{i=0}^{11}\frac{2a-i}{2a-14-i}\frac{2m-14-i}{2m-i}.
$$
The even $i$ give $f_{m,6}/f_{a,6}$. Thus
$$
 \frac{B_{m,6}}{f_{m,6}}
 \le\frac{B_{a,6}}{f_{a,6}}\frac{H(a)}{H(m)},\qquad
 H(x)=\prod_{i=1,3,5,7,9,11}\frac{2x-i}{2x-14-i}.
$$
Each factor in $H$ decreases to one. For the list consisting of 500 followed by the ten auxiliary dimensions above, check by integer multiplication for each consecutive $a,b$ that
$$
 (100000+\delta_a)H(a)<101000H(b-1).
$$
Use 1 in place of $H(b-1)$ at the last point $a=6000$. These checks prove the strict ratio bound. The largest factor after division by $100000H(b-1)$ is between $1.0099301$ and $1.0099302$, on the interval starting at 1430.

# Reproduction

Use Python 3.10 or later with assertions enabled, from the repository directory. Keep **extend26.jsonl.gz** compressed. The standard library suffices; gmpy2 is optional.

* **verifyextend26.py** uses the raw traces, rational arithmetic and integer elimination. **replayextend26.py** uses the transfer coordinates of [C], reverse elimination, polarization, complementary cubic generators and independent move ratios from the new triples. It checks the spectral comparison at every count from two through $\lfloor325/y\rfloor$. Both check 142,935 multipliers, 62,790 strict signs and 19,305 zero coefficients. Tests II and III in [A, (4)] each occur 585 times.
* **checkextend26.py** tests 5,460 comparisons, 2,145 inequalities at 90 digits and 11,728 entries on the paired trial using ordinary caps and threshold $f$. There are 4,350 rejections of altered inputs, including a check of the permutation normalization at every auxiliary point. **projectextend26.py** compares 10,980 individual orbital steps, grouped in pairs, with the endpoint factors and verifies the limit by the full product.
* Keep **verifyrange26.py**, **replayrange26.py** and **checktwelve28.py** in the same directory, along with **verifytwelve28.py** and **replaytwelve28.py**, as these supply imported routines. No earlier data files are read in this calculation.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/six231.pdf).
* [U] [Twelve out of twenty-six](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/cuts67.pdf).
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/exact66.pdf).
* [I] [Every even cut of twenty](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/strip67.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/all28.pdf).
* [T] [Ten out of 26 in every allowed even dimension](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/ten26.pdf).
* [C] [Every even cut of 26 and 28 through 630 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ce98f8d973af5dbbb5969e39b96076a3639ca7db/range630.pdf).
