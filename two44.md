---
title: "Even noncentral cuts of 44 fermions in 70 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Sharp values

**Theorem.** For a complex unit exterior form $Z$ of degree 44 in 70 orbitals and $1\le k\le21$, $k\ne11$, the sharp bound is
$$
 \lambda_{\max}(Z[2k]Z[2k]^*)\le
 \binom{22}k\binom{13+k}k\bigg/\binom{35}k.
$$
The matrix entry at increasing determinants $I,J$ of sizes $2k,44-2k$ is $\langle e_I e_J,Z\rangle$, with ordinary exterior product. Thus the trace is $\binom{44}{2k}$. In particular the maxima at 18/26 and 20/24 are $9450980/2697$ and $10868627/2697$. Equality in these two cases and all their triple permutations requires and is attained by normalized powers of $\sum_{i=1}^{35}e_{2i-1}e_{2i}$ up to orbital unitaries and phase.

This partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) leaves two sorted triples at 70 orbitals, $(11,11,13)$ and $(11,12,12)$. In particular the theorem excludes 22/22. We continue the [42-particle proof S](https://github.com/DelicateNorman/pc-90157/blob/bf6be510fb54bc1492b0ac68b51eb712226d5a8b/step70.pdf), using its lemmas and conventions, including the preceding papers C, E and M. We supply the parameters and rational certificates for the next two steps.

As in S the sharp value is the maximum $F$ of the squared absolute volume coefficient of three unit forms of half-degrees $j=(k,22-k,13)$, unchanged under permutation. This follows by norming the matrix on both sides and complementing the remaining form. Each maximizing state extends to a maximizing triple. If the largest entry exceeds 13, the other two sum to at most 21 and S gives the bound. Otherwise for $k\le11$ we have $k\ge9$. The new rows, sorted as in S with indices continuing from zero, are as follows. All decimals are exact and $f$ denotes the paired trial.
$$
\begin{array}{c|c|c|ccc|r}
 i&j&f&P&b_0&x_0&\#\\\hline
28&(9,13,13)&9450980/2697&.415&.585&1.10&8\\
29&(10,12,13)&10868627/2697&.390&.596&1.06&10
\end{array}
$$
Allow a move of one to three pairs precisely when the sorted destination $u$ satisfies $(u_2,-u_0)\ge(13,-j_0)$ lexicographically. For either row the destination is then a permutation or a previously established case, so the ratio is at most $f(u)/f$. The second row can use the first one. Neither row uses a self-product comparison at half-degree eight or below.

By the primitive decomposition in C it suffices to rule out a maximizing triple with no paired position. In row 28 at fixed first position one may assume $X_1=X_2$. Indeed the other two have even degree 26, and applying the volume functional to $4XY=(X+Y)^2-(X-Y)^2$ and using the parallelogram law gives a repeated unit form attaining the same maximum. The first position stays nonpaired. Use the equality $T_{12,26}-1=0$ and share the paired charge on outside degree two between these last two positions as in row 24 of S. Row 29 uses neither change.

# Exact comparisons

Apply the sharpened projection estimate $B_1$ of S, Section 2, to both rows with the following parameters in omitted-position order. In pair coordinates $s<t$ the index is $3-s-t$.
$$
\begin{array}{c|c|c}
 i&\gamma&\lambda\\\hline
28&(1,2,5)&(.50,.50,.25)\\
29&(2,3,8)&(.34,.34,.34)
\end{array}
$$
Use the convention of S, rows 26 and 27, for the increased lower endpoint $x_-$, tangent factor $N/(N-d_-)$, separate penalties and two affine minimizations. Thus the direct calculation uses 12,400 pieces on $[0,3.1]$ for each univariate loss and the second uses quartic Bernstein coefficients on 192 pieces. The triples of $r,\eta,\beta$ are the last nine integers of each floor record divided by $10^4$.

Use **params44.py** and **two44.json.gz** with the scaling of S, row 27. Outside pair counts run from zero through 19. Use the four norming trees at counts 1 through 4 with targets **prefix70** divided by 100 and basic estimates elsewhere. The first five records per row give the three purity caps and two mean caps. The remaining records use consecutive closed intervals beginning at zero with upper endpoints $H'$ below. A star is $H=\sum_i j_i(36-j_i)/105-b_0$. For each indicated lower bound $b$ on the weighted sum in S use the preceding endpoint as the lower limit.
$$
\begin{array}{r|r|r|r}
 i&H'&x&b\\\hline
28&7.137&1.38&-\\
 &7.421&1.11&33.838\\
 &*&1.10&41.138\\\hline
29&6.913&1.59&-\\
 &7.173&1.34&46.623\\
 &7.335&1.19&56.256\\
 &7.427&1.10&63.528\\
 &*&1.06&68.146
\end{array}
$$

Each calculation verifies six weighted lower bounds and 18 terminal records with 16,418 entries, 4,716 blocks, 7,938 positive pivots and 2,414 cancelled coordinates. In both coordinate systems the free equations, positively priced scalar inequalities and positive definite block multipliers cancel all coefficients exactly. The strictly positive price on one gives the contradiction at the supposed maximum, as in S. This completes the two induction steps.

Run at the repository root with assertions enabled.

~~~sh
python3 -B verifytwo44.py
python3 -B replaytwo44.py
python3 -B checktwo44.py
~~~

The third command tests altered inputs. Optional checks **stationtwo44.py**, **sparsetwo44.py** and **audittwo44.py** test stationary points, admissible moves, prefix comparisons and nonlinear estimates.
