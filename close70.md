---
title: "Sharp Yang pairing for every even cut in 70 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** In 70 complex orbitals, for all integers $1\le k<n<35$,
$$
 \max_{\|Z\|=1,\ Z\in\bigwedge^{2n}\mathbb C^{70}}
   \lambda_{\max}(Z[2k]Z[2k]^*)=
 \binom nk \binom{35-n+k}k\bigg/\binom{35}k .
$$
Here increasing determinants are orthonormal and $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for ordered index sets of sizes $h,2n-h$ with ordinary exterior product. In particular the trace is $\binom{2n}{2k}$. The new cases include 22/22 at 44 particles and 22/24 at 46 particles. In these cases and all their triple permutations, equality requires and is attained by the normalized power of $\sum_{i=1}^{35}e_{2i-1}e_{2i}$ up to phase and orbital unitary.

This is a partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/). We close one dimension. We use the [noncentral 44-particle result](https://github.com/DelicateNorman/pc-90157/blob/fdd01638f4d4065547ccbfceedbeec3475015ab7/two44.pdf) and its inputs, especially the [induction C](https://github.com/DelicateNorman/pc-90157/blob/69b328dfac12e129e17d334172291800ebecc549/cut70.pdf) and [sharpened comparisons S](https://github.com/DelicateNorman/pc-90157/blob/bf6be510fb54bc1492b0ac68b51eb712226d5a8b/step70.pdf). We add a reduction of the trace and transfer calculations on repeated forms.

As in C, norming both sides of the matrix and using signed conjugate complementation on $Z$ gives the maximum squared absolute volume coefficient $F$ of a product of unit forms $X_i$ of half-degrees $j=(k,n-k,35-n)$. Any maximizing state extends to a maximizing triple. All factors have even degree, so any permutation gives the same maximum. Normalized pairing powers in a common frame give $f=\prod_i(35-j_i)!/(35!\prod_i j_i!)$.

Sort in increasing order and use positions $0,1,2$. When $j_2\ge14$ the first two entries sum to at most 21, covered by S. For $j_2=13$ the preceding paper leaves only $(11,11,13)$. The only possible smaller maximum entry is 12, requiring $(11,12,12)$. This leaves two induction steps. Their parameters in the notation of S are as follows, with exact decimals.
$$
\begin{array}{c|c|c|ccc|r}
i&j&f&P&b_0&x_0&\#\\\hline
30&(11,11,13)&94853472/22475&.365&.606&1.05&14\\
31&(11,12,12)&295429043/67425&.365&.605&1.03&8
\end{array}
$$
Use the one-, two- and three-pair comparisons of C exactly for sorted destinations $u$ with $(u_2,-u_0)\ge(j_2,-j_0)$ lexicographically. In row 30 this excludes only the single-pair moves from position 2 to either other position. In row 31 all destinations are allowed. The ratio bound $f(u)/f$ uses induction for earlier cases and permutation symmetry for the same case.

# Reduction on the diagonal

Suppose a nonpaired maximizing triple exists. No one position can be paired, by the primitive decomposition of C, Section 2. Indeed on fixing a paired form, the primitive factors for the two remaining half-degrees $a,b$ are
$$
 \left(\frac{\binom a l\binom b l}{\binom{35-a}l\binom{35-b}l}\right)^{1/2}
$$
relative to the paired value in amplitude. For $l>0$ these are strictly less than one since $a+b<35$. Thus reaching even the trial value would require both other inputs in the paired lines.

Keep the unequal-degree input fixed. The volume coefficient is a symmetric complex bilinear form in the two remaining inputs $A,B$. If the largest absolute diagonal value on unit inputs is $D$, then $4AB=(A+B)^2-(A-B)^2$ bounds the absolute coefficient for unit $A,B$ by
$$
        D(\|A+B\|^2+\|A-B\|^2)/4=D .
$$
Consequently a maximum is attained with the other two forms identical. The fixed form is still nonpaired. We can arrange positive volume by its phase. Write $s,t$ for the repeated positions and $a$ for the remaining position.

The scalar constraint $T_{st,2j_s}=1$ from C can now be used in a stronger form. At every order $h$ the two matrices $R_h(X_s)$ and $R_h(X_t)$ coincide. Thus for $T_{uv,h}=\operatorname{Tr}(R_h(X_u)R_h(X_v))$,
$$
 T_{ss,h}=T_{st,h}=T_{tt,h},\qquad T_{as,h}=T_{at,h}.
$$
The trace calculation substitutes these identities before matching coefficients. In the transfer calculation the mixed weights for $s,t$ are the self weights of $s$, vanishing at odd indices. The two other pairs have identical weights when put in the same degree order. This also follows from the triangular transfer expansion in C, since the degrees and all the trace coefficients agree. We identify the self weights of $s$ and $t$. The three-factor trace variables in the joint Grams can retain separate names. Cancellation for these variables separately is sufficient even if their actual values satisfy further identities.

# Certificate details

Use the inequalities and record order of C with the sharpened comparison $B_1$ and separate penalties of S, Section 2. Here are the weights and penalties indexed by omitted position. For a pair $u<v$ use position $3-u-v$.
$$
\begin{array}{c|c|c}
i&\gamma&\lambda\\\hline
30&(10,10,19)&(.47,.47,.32)\\
31&(1,1,1)&(.50,.50,.50)
\end{array}
$$
Use the increased $x_-$ and the tangent factor $N/(N-d_-)$ as in S, row 27. For each univariate loss use 49,600 equal pieces on $[0,3.1]$ in row 30 and 12,400 in row 31. The second calculation uses quartic Bernstein coefficients on 192 pieces for each. The last nine entries of the floor parameters divided by $10^4$ give $r,\eta,\beta$ in three groups as in S.

Use **closeparams70.py** and **close70.json.gz** with the scaling of S, row 27. In both rows outside pair counts run from zero through six. Use the norming trees at counts 1 through 4 with targets **prefix70** divided by 100 and basic comparisons elsewhere. At outside degree two use only the charge of the position itself, even on the repeated pair. The first five records in each row certify three purity caps and two mean caps. Repeated positions have the same purity test.

The remaining records use consecutive closed intervals starting at zero with upper endpoints $H'$ as shown. A star means $H=\sum_i j_i(36-j_i)/105-b_0$. Each lower bound $b$ on the weighted sum in S uses the preceding endpoint as the lower limit.
$$
\begin{array}{r|r|r|r}
i&H'&x&b\\\hline
30&6.898&1.61&-\\
 &7.203&1.31&170.253\\
 &7.335&1.19&208.698\\
 &7.405&1.12&227.380\\
 &7.438&1.09&237.811\\
 &7.457&1.07&242.861\\
 &7.468&1.06&245.816\\
 &7.476&1.06&247.530\\
 &*&1.05&248.790\\\hline
31&6.948&1.56&-\\
 &7.328&1.19&15.496\\
 &*&1.03&19.631
\end{array}
$$

Both calculations verify ten weighted lower bounds and 22 terminal records with 20,810 entries, 6,092 blocks, 10,126 positive pivots and 1,796 cancelled coordinates. The coordinate counts per record are 82 and 81 respectively. Each identity combines the five free equations with positively priced scalar inequalities and positive definite block multipliers. All coefficients cancel exactly after the reductions in Section 2. The positive price on one contradicts the inequalities at the supposed maximum. This completes the induction, covering 102 unordered triples and all 561 ordered choices of $n,k$.

Run from the repository root with assertions enabled.

~~~sh
python3 -B verifyclose70.py
python3 -B replayclose70.py
python3 -B checkclose70.py
~~~

The third command tests altered inputs and equivalent purity records. Additional tests **stationclose70.py**, **sparseclose70.py** and **auditclose70.py** check stationary points, moves, prefix comparisons and nonlinear estimates.
