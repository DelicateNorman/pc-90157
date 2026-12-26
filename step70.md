---
title: "All even cuts of 42 fermions in 70 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** For complex unit $2n$-forms $Z$ on $\mathbb C^{70}$,
$$
 \max_Z\lambda_{\max}(Z[2k]Z[2k]^*)=
 \binom nk\binom{35-n+k}k\bigg/\binom{35}k,\qquad 1\le k<n\le21 .
$$
Here $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for increasing determinants of sizes $h,2n-h$ with ordinary exterior product. In particular the trace is $\binom{2n}{2k}$. Equality for all cuts represented by the four triples in the table, including permutations, requires and is attained by normalized powers of $\sum_{i=1}^{35}e_{2i-1}e_{2i}$ up to phase and orbital unitaries.

This partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) uses as lemmas the [70-orbital induction C](https://github.com/DelicateNorman/pc-90157/blob/69b328dfac12e129e17d334172291800ebecc549/cut70.pdf), the [weighted comparisons E](https://github.com/DelicateNorman/pc-90157/blob/363e8b0f1a6ebf774b8fcd9a1e95bf2c7cfa5476/extend70.pdf) and [the two projections M](https://github.com/DelicateNorman/pc-90157/blob/549213528b2465b46c1ef4f76c92b1bb5ee4ef1d/middle70.pdf). M completed $n\le20$. We sharpen its projection loss and choose the penalties separately before combining the three tests.

For $j=(k,n-k,35-n)$ up to permutation, the maximum squared absolute volume coefficient of three unit forms $X_i$ of degrees $2j_i$ gives the maximum for every such cut by norming and complementation. Every maximizing state extends to a maximizing triple. Write $F$ for this maximum and $f$ for the paired trial. The primitive decomposition in C gives the equality classification once any one position is paired. Suppose there is a maximizing triple with no paired position. In row 24 polarize the last two positions at fixed $X_0$ by $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram law. This produces another maximum with $X_1=X_2$ and the same nonpaired first form. Choose phases for positive volume.

Continue rows 0–23 in the order of C, E and M. All decimals in this proof are exact.
$$
\begin{array}{c|c|c|ccc|r}
 i&j&f&P&b_0&x_0&\#\\\hline
24&(7,14,14)&19883880/9889&.475&.570&1.29&8\\
25&(8,13,14)&2485485/899&.447&.561&1.17&7\\
26&(9,12,14)&9174815/2697&.412&.588&1.12&9\\
27&(10,11,14)&3387624/899&.390&.596&1.10&13
\end{array}
$$
A move of one to three pairs with sorted destination $u$ is admitted exactly when $(u_2,-u_0)\ge(14,-j_0)$ lexicographically. Permutations preserve $F$, and the other admitted destinations are earlier, so that the comparison ratio is at most $f(u)/f$. Self-product bounds used at half-degree eight or below are earlier as well. These four rows exhaust the new cases. Indeed for $n=21$ the two smaller half-degrees sum to less than 21 unless the other two entries besides 14 are both at most 14, in which case the smaller is between 7 and 10.

# Projection and penalty choices

For each omitted position $a$ keep the notation of C, (1)–(6), using $N=N_2$ as in M. The following are the weight and penalty vectors in position order.
$$
\begin{array}{c|c|c|l}
 i&\gamma&\lambda&\text{comparison}\\\hline
24&(1,1,2)&(.31,.31,.31)&\text{E, as in row 17 with new weights}\\
25&(1,1,2)&(.25,.25,.25)&\text{C, ordinary bound}\\
26&(1,2,6)&(.34,.34,.34)&\text{sharpened M}\\
27&(2,3,8)&(.50,.50,.25)&\text{sharpened M}
\end{array}
$$
Use the lower bound $b$ on
$$
 \frac1f\sum_{a=0}^2\gamma_a
 \left[Z_{a,4}+\lambda_a\left(Z_{a,2}+(n'-2)k_1^2 Z_{a,1}\right)\right] .
$$
Here $n',k_1$ are recomputed from the other two positions for each term. The error estimate in C is a separate Cauchy inequality at each position. It permits every positive $\lambda_a$, with $4/\lambda_a$ in the univariate penalty and $\lambda_a$ in the final tangent and in the combination above. These choices do not change the common feasible domain (3) of C. With trace coordinates index the weight and penalty by $a$ directly. In transfer coordinates for a pair $s<t$ use $a=3-s-t$.

For rows 26 and 27, M gives a lower bound on the squared norm removed by projecting off the group of remaining columns. In its notation this removed norm squared is at least
$$
 \frac{(2\sqrt D-\Omega\sqrt d\,q)_+^2}{N-d}
 \ \ge\ B_1(q)=\frac{4d_-}{N-d_-}\left(H_*-q^2-\frac12\Omega H_*\right).
$$
Indeed $D=d(H_*-q^2)$ and $2q\sqrt{H_*-q^2}\le H_*$. Expand the lower bound using $(u-v)_+^2\ge u^2-2uv$ for nonnegative $u,v$. When the bracket is positive use monotonicity of $d/(N-d)$, and otherwise use nonnegativity. This halves the allowance for the mixed term in M.

Consequently use M with $B_1$ in place of $B$, that is, in C, (8), set $E_0=0$ and bound the loss from above by the maximum of
$$
\begin{aligned}
 &r^2(H_*-q^2)\left[2j_*+\frac{4\tau^2}{\lambda_a}
 \left((j_*q+\Omega\sqrt{H_*})^2+\tbinom{p+4}2 e^2-B_1(q)\right)\right]\\
 &\hspace{10mm}-2r q^2 C_0+4r\tau\Omega(x_+/d_- - c_-)\sqrt{H_*}\,q
\end{aligned}
$$
for $0\le q\le\sqrt{H_*}$. As in M the last term absorbs the first-column error. In rows 24, 26, 27 use the increased $x_-$ and the factor $N/(N-d_-)$ on the final tangent of (8) as in E. In row 25 the direct computation uses the original $x_-$, the transfer replay uses the permitted increased $x_-$, and both use the original error term and tangent.

Two rational checks upper bound the univariate losses on subdivisions of $[0,3.1]$. The direct one uses 12,400 equal pieces in rows 26 and 27 and 3,100 in rows 24 and 25. Use left endpoints for the positive part of $H_*-q^2$ and the negative quadratic term. Use right endpoints for the linear term and the increasing bracket, positive already at zero. The second uses quartic Bernstein coefficients on 192, 96 or 32 pieces for the sharpened, E and ordinary cases respectively. As in M, the polynomial majorization after rounding radicals up is required only through $\sqrt{H_*}$. Apply the two affine minimizations on the common product of simplices in C. The parameters $r,\eta,\beta$ in each comparison are the last nine entries of its floor data in three groups divided by $10^4$.

# Exact comparisons

Use **stepparams70.py** and the four groups in **step70.json.gz** in table order, with the same data format as E. Row 25 uses the scaling of E, row 20, and the other three use that of E, row 17. The mean cap is $H=\sum_i j_i(36-j_i)/105-b_0$. Outside pair counts run from zero through 19 except in row 25, where they stop at six. All rows use the four norming trees at counts 1 to 4 with targets **prefix70** divided by 100. Use basic comparisons elsewhere. Only row 24 shares the paired charge on outside degree two, between the last two equal positions in both kinds of comparisons. Its scalar equality is $T_{12,28}-1=0$.

Use the following consecutive closed intervals starting at zero in each row. A star means $H$. The lower endpoint for each square comparison is the preceding upper endpoint.
$$
\begin{array}{r|r|r|r}
 i&H'&x&b\\\hline
24&7.125&1.39&-\\
 &7.228&1.29&23.167\\
 &*&1.29&25.087\\\hline
25&7.22&1.30&-\\
 &*&1.17&18.8\\\hline
26&6.990&1.52&-\\
 &7.255&1.26&30.437\\
 &7.372&1.15&37.195\\
 &*&1.12&40.745\\\hline
27&6.911&1.59&-\\
 &7.193&1.32&48.487\\
 &7.316&1.21&58.692\\
 &7.374&1.15&63.659\\
 &7.404&1.12&66.143\\
 &7.421&1.11&67.474\\
 &7.430&1.10&68.244\\
 &*&1.10&68.656
\end{array}
$$
The first five records of each row certify the three purity caps and the two mean caps. The remaining records follow interval order. Use the comparison rows in E with the indicated changes to the square inequality after mixed transfer and rectangular projection terms. Keep the global parameters for the common third-order estimate and the local parameters for the last mean bounds. Both coordinate systems verify exact cancellation of all coefficients with positive prices and positive definite blocks apart from the five free equations. The positive price on one then contradicts nonnegativity at the supposed maximum. This proves the result by induction.

With assertions enabled, run from the repository root

~~~sh
python3 -B verifystep70.py
python3 -B replaystep70.py
python3 -B checkstep70.py
~~~

Each of the first two computations verifies 13 lower bounds and 37 terminal records, with 33,042 entries, 9,377 blocks, 15,881 positive pivots and 4,827 cancelled coordinates. Optional checks **stationstep70.py**, **sparsestep70.py** and **auditstep70.py** test the stationary points, moves, prefixes and nonlinear estimates. The earlier verification commands remain available.
