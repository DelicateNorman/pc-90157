---
title: "Sharp Yang pairing through 38 fermions in 70 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** On $\mathbb C^{70}$ the maximum over all complex unit $2n$-forms of the largest eigenvalue of their $2k$-particle reduction is
$$
             \binom nk\binom{35-n+k}k\bigg/\binom{35}k
$$
for $1\le k<n\le19$. At $n=20$ this also holds for every $1\le k<20$ except possibly $k=10$. The six new triples below, including all permutations, have equality only on normalized powers of $\sum_{i=1}^{35}e_{2i-1}e_{2i}$ in some orthonormal basis, up to phase. The reduction is $Z[2k]Z[2k]^*$ of trace $\binom{2n}{2k}$, with $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ on increasing determinants, $|I|=h$, $|I|+|J|=2n$. Products are ordinary exterior products.

The new 18/20 and 18/22 values are respectively $100922965/37758$ and $58718816/18879$. This is a partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/). We use as lemmas the [70-orbital comparisons](https://github.com/DelicateNorman/pc-90157/blob/69b328dfac12e129e17d334172291800ebecc549/cut70.pdf) of [#9375](https://github.com/OpenRSI-Foundation/physics-commons/issues/9375), hereafter [C]. All equation numbers refer to [C]. We specify every change to the comparisons and give the finite data in this version of the repository.

# Order of proof

For $j=(j_0,j_1,j_2)$ with sum 35 let $F$ be the maximum squared absolute volume coefficient of three unit forms $X_i$ of degrees $p_i=2j_i$. The paired trial gives
$$
                 f=\frac{\prod_i(35-j_i)!}{35!\prod_i j_i!}.
$$
By norming and complementation this maximum gives the reduction problem for every permutation $(k,n-k,35-n)$ of $j$. Each maximizing state can be completed to a maximizing triple. If one slot is paired, the primitive-level singular factors in [C, Induction on three degrees] imply that $F=f$ and all three slots are paired in the same frame. We exclude any maximum without this property, including a tie. Set the phases for positive volume. In row 18 polarize the last two slots for fixed $X_0$. The identity $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram law give another maximum with $X_1=X_2$. Its first slot remains nonpaired.

For positive triples in sorted order use the through-30 result and the minimum-half-degree-at-most-four cases cited in [C]. For the remaining triples use increasing $(j_0+j_1,j_0)$, with rows 0 through 16 from [C]. Continue with this table. The last column counts terminal certificates.
$$
\begin{array}{c|c|r|rrr|r}
 i&j&f&1000P&1000b_0&100x_0&\#\\\hline
17&(9,10,16)&100922965/37758&440&578&126&11\\
18&(5,15,15)&1767456/2387&630&432&146&1\\
19&(6,14,15)&441864/341&545&481&135&6\\
20&(7,13,15)&1767456/899&480&530&127&8\\
21&(8,12,15)&16514667/6293&440&557&120&8\\
22&(9,11,15)&58718816/18879&412&587&118&13
\end{array}
$$
These rows finish short sum 19 and go through the penultimate case at short sum 20. In particular all required comparisons after moving one to three pairs from slot $a$ to slot $c$ go either to a permutation or to an earlier case. Indeed we admit the move exactly when the sorted destination $u$ has $(u_2,-u_0)\ge(j_2,-j_0)$ lexicographically. For a permutation the actual maxima agree. Otherwise $F_u=f(u)$ and $F\ge f$, so in either case the comparison uses ratio $f(u)/f$.

The self-product bounds for either of the first two slots are used only at half-degree at most eight. At eight use row 3 of [C]. All higher removal caps at orders four and six concern a triple with a slot two or three. The largest input degree in these six rows is 32, so no complement change of self traces is needed. In row 18 the equal-slot scalar identity is $T_{12,30}-1=0$, with $T_{st,h}=\operatorname{Tr}(R_h(X_s)R_h(X_t))$.

# Spectral inputs

Keep the notation and order of **cutparams70.py** in [C]. File **extra70.py** appends six rows. File **extend70.json.gz** gives just the six new groups $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ in that order. The first four fields use [C, The spectrum of the mean], giving the overlap bound $P$, the bounds on the individual order-two matrices, and for the mean $B=\sum_i R_2(X_i)/3$ with eigenvalues $y_i$ the estimates
$$
 \xi=\max y_i < H=\sum_i j_i(36-j_i)/105-b_0,
 \qquad \sum_i(y_i-x_0)_+\le H-x_0.
$$
Here and at each smaller upper endpoint $H'$ use the orbital inequality of [C] with the corresponding threshold $x$.

Use outside pair counts $d=0,\ldots,19$ in rows 17 and 22 and $d=0,\ldots,6$ otherwise. For each row use the four norming trees at $d=1,2,3,4$, with targets **prefix70** divided by 100 and the same three-factor coupling and derivative bounds as in [C]. At every other listed $d$ use the basic comparison. In particular none of the six rows shares the paired charge of one slot with a different slot, even after polarization. The common coefficient bound and the prefix bounds give the required strict inequality by the least concave majorant calculation of [C]. Both verifiers round the prefix bounds outwards.

Except in row 18, first use five records, one for each upper bound in **params** on $\operatorname{Tr}R_2(X_i)^2$ in slot order and on $V,R$ of [C, A common bound for the third-order test]. These tests use $H,x_0$ and no fourth-order floor. They give the caps before using (9). Use the entries $K,m_i,a,c$ and the eight scaled tangent parameters exactly as in [C]. In particular $K>H$. The odd-order squared trace bounds use the same list as [C], now only up to order 33. Row 18 uses a single record without the common third-order bound.

# Weighting the three fourth-order comparisons

The new feature is to weight the three projection inequalities separately. For the lower endpoint $l$ of a later interval suppose $\xi\ge l$. For each omitted slot $i$ take the other two positions $s<t$ and form $Z_{i,j}$ and $k_1$ as in [C, Cancelling the odd components], with $n'=p_s+p_t$. Replace (7) by
$$
 \sum_{i=0}^2 \gamma_i L_i^*/f\ \ge\ b,\qquad
 L_i^*=Z_{i,4}+\lambda\big(Z_{i,2}+(n'-2)k_1^2 Z_{i,1}\big).
$$
The parameters are
$$
 \begin{array}{c|c|c}
 \text{row}&\gamma&\lambda\\\hline
 17&(1,1,5)&31/100\\
 20,21&(1,1,2)&1/4\\
 22&(4,7,21)&34/100 .
 \end{array}
$$
To justify the change, the two perpendicular error terms in [C, Orthogonality at one column] are bounded by Cauchy with any $\lambda>0$. In (6) this gives both the factor $4/\lambda$ in $D_*(q)$ and the factor $\lambda$ on the last tangent. The inequality there holds for each slot before summing. The common variables of (3) are the three slot expectations of the leading mode and the three one-body overlaps. After applying the individual affine bounds (8), positive linear combination keeps the lower bound valid on this common domain.

In rows 17 and 22 apply the following improvements from row 12 of [C]. They use no equal-slot assumption. In the local notation of (8), if $x=v y_s+(1-v)y_t$, use
$$
 x_-=vU_s+(1-v)U_t-\max(v,1-v)(\sum_j U_j-3l)
$$
because the nonnegative deficits sum to at most $\sum U_j-3l$. Use $E_0=2\tau\Omega H_*(x-c_-d)$ by $D\le H_*d$, $b_*=x/d-c>0$ and $c\ge c_-$. Finally the square in (5) has coefficient $\lambda N_2/(N_2-d)$, so lower bound this by $\lambda N_2/(N_2-d_-)$ before taking the tangent. Multiply the last term in (8) by the same factor $N_2/(N_2-d_-)$ relative to its original expression. Use the ordinary bounds in rows 20 and 21.

For each lower endpoint the remaining nine integers in **floors** give the three triples of tangent parameters divided by $10^4$. Form (8) with the above choices and minimize the weighted sum over the product of simplices in [C]. It suffices to test the twelve vertex pairs. The procedure relaxes the domain only after obtaining the affine functions. In the direct bound for the univariate loss use 6,200 equal pieces of $[0,3.1]$ in row 22 and 3,100 otherwise. On each piece use its left endpoint for the two negative quadratic terms, clipping $H_*-q^2$ below at zero, and its right endpoint for the increasing $D_*(q)$. The independent calculation uses quartic Bernstein bounds with 96 pieces for rows 17 and 22 and 32 otherwise. In the transfer replay the weight for the pair $s,t$ is $\gamma_{3-s-t}$.

# Closed intervals and certificates

Each row below gives successive upper ends $H'$, thresholds $x$ and floors $b$. The intervals start at zero, include their endpoints and use the preceding upper end as $l$ whenever a floor is present. A final star means $H$. All decimals are exact.

$$
\begin{array}{r|r|r|r}
 i&H'&x& b\\\hline
17&6.954&1.55&-\\
  &7.148&1.37&20.563\\
  &7.217&1.30&23.697\\
  &7.245&1.27&24.956\\
  &7.257&1.26&25.490\\
  & *&1.26&25.725\\\hline
18& *&1.46&-\\
19& *&1.35&-\\\hline
20&7.15&1.36&-\\
  &7.24&1.28&21.2\\
  & *&1.27&22.8\\\hline
21&7.16&1.35&-\\
  &7.29&1.23&17.9\\
  & *&1.20&19.8\\\hline
22&6.978&1.53&-\\
  &7.201&1.31&105.255\\
  &7.283&1.24&122.619\\
  &7.319&1.20&129.932\\
  &7.335&1.19&133.313\\
  &7.342&1.18&134.849\\
  &7.345&1.18&135.528\\
  & *&1.18&135.818
\end{array}
$$
In **ranges** divide nonzero ends by 1000 in rows 17 and 22 and by 100 otherwise, and divide thresholds by 100. The ends in **floors** use the same units as **ranges**. Divide floor values by 1000 in rows 17 and 22 and by 10 otherwise.

Read $\mathcal R$ exactly as in [C, Exact comparisons and induction]. Each record consists of a positive denominator, zero-based index list and integer entries. Multiply the entries outside the list by the denominator. Use the five equations from one-body norming and the equality of the three squared products, then $F-f$, the constant one and any equal-slot identity. Follow the row order of [C], inserting the weighted inequality minus $b$ after the mixed transfer weights and rectangular projections in precisely those intervals with a floor. In the records after the five preliminary tests, (9) still uses the global thresholds. The last mean sandwich and cubic use the local $H',x$.

For each of the 47 records the first five multipliers are free. The remaining scalars and lower-triangular arrays interpreted as symmetric prices are strictly positive or positive definite. Both coordinate systems give zero in every coefficient after summation, with off-diagonals counted twice. This contradicts the positive price on the constant one, since all remaining terms except the five equations are nonnegative at the supposed maximum. Induction proves that the paired trial gives equality with the stated rigidity.

# Reproduction

From the repository root in this revision, with Python 3.10 or later and assertions enabled, run

~~~sh
python3 -B verifyextend70.py
python3 -B replayextend70.py
python3 -B checkextend70.py
~~~

The first two check the six additional triples, including the prefix tests and all sixteen lower bounds. Each gives 40,941 entries, 11,530 blocks, 19,588 positive pivots and 5,949 coordinates. The third tests paired spectra and move ratios and rejects 1,528 alterations. To repeat the input checks from [C], run **verifycut70.py**, **replaycut70.py** and **checkcut70.py** separately. Optional checks **stationextra70.py**, **sparseextra70.py** and **auditextend70.py** include the earlier rows. They check the scalar estimates by critical points and subdivision, test the move and coupling enumeration and sample the nonlinear inequalities, respectively.
