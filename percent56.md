---
title: "A one-percent bound for every even split of 34 fermions in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $N$-form $Z$ in $\mathbb C^{56}$ let $R_h(Z)=Z[h]Z[h]^*$ with entries of the split matrix $Z[h]$ given by $\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=N-h$. Use ordinary exterior multiplication, orthonormal increasing determinants and inner product linear in $Z$. Write $M(N,h)=\max_Z\lambda_{\max}(R_h(Z))$. In the normalization of [Q], the trace is $\binom Nh$.

**Theorem.** For $1\le k<17$ put $f_k=\binom{17}k\binom{11+k}k/\binom{28}k$. Then
$$
 f_k\le M(34,2k)<\frac{101}{100} f_k .
$$
For $k\notin\{8,9\}$ equality holds on the left. For the remaining split and its complementary formulations we prove
$$
 \frac{285532}{483}\le M(N,h)<\frac{7209683}{12075}.
$$
$$
\begin{array}{rr|r}
 N & h & \operatorname{Tr} R_h\\\hline
 34&16,18&2203961430\\
 38&16,22&22239974430\\
 40&18,22&113380261800
\end{array}
$$
The upper endpoint is exactly 1.01 times the lower endpoint. We do not prove sharpness of the lower endpoint in this table. This is a finite estimate. Compare [F] for the leading-order asymptotics.

**Reduction.** Put $m=28$. For $j=(j_0,j_1,j_2)$ of sum $m$ write $F_j$ for the maximum squared modulus of the volume coefficient of $A_0 A_1 A_2$ on unit forms of degrees $2j_i$. The normalized powers of $\sum_{a=1}^m e_{2a-1} e_{2a}$ attain
$$
 f(j)=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Signed conjugate complementation and norming the split give $M(34,2k)=F_{(k,17-k,11)}$ [A]. By symmetry take $k\le8$. Up to $k=5$, the two smallest entries sum to at most 16, so [L] applies. Use [B] for $k=6$ and [A] for $k=7$. For $k=8$ the three choices of complementary position give exactly the table. It therefore suffices to prove $F_j<1.01 f(j)$ at $j=(8,9,11)$.

# A contradiction at the upper endpoint

Write $f=f(j)$, $F=F_j$ and $b=101 f/100$. Suppose $F\ge b$. Choose a maximizing triple. Since $b>f$, the triple cannot be simultaneously paired. Use the norming equations of [A], in particular $\sum_i R_1(A_i)=I$. Let $U_i=R_2(A_i)$, $D_i=R_2(*A_i)$, $U=\sum_i U_i/3$. The certificate **percent56.json.gz** has the order $[\mathcal T,\mathcal B,W,D',J',Y']$ of [A]. We specify the modifications. Decimals are rational.

## Permitted moves

To move $q$ pairs from $a$ to $c$, set $j'=j+q(e_c-e_a)$. By [A, The exact linear comparison],
$$
 R_{2q}(A_a)\preceq r R_{2q}(*A_c),\qquad
 r=\begin{cases}
 1 & j'\text{ a permutation of }j,\\
 f(j')/b & \text{otherwise}
 \end{cases}\tag{1}
$$
for the following moves only. In the second case each destination is covered by [L], [B] or [A], so $F_{j'}/F\le f(j')/b$. In the first case use the identity $F_{j'}=F$. The denominator $b$ must not be used to discount these permutation moves.
$$
\begin{array}{c|l|l}
 q & a\to c & \text{permutations among them}\\\hline
 1 & 01,02,10,12 & 10\\
 2 & 01,02,10,12,21 & 21\\
 3 & 01,02,10,12,20,21 & 20
\end{array}
$$
Here $ac$ denotes $a\to c$. In particular the one-pair moves from position 2 are absent.

## Leading eigenvalue

Use [A, Leading mode] with
$$
 \sigma=.569273096,\quad \eta=(.595,.560,.504),\quad P=.37.
$$
The spectral parameters are
$$
 H=6.5-.548=744/125,\qquad \tau=19/21,\qquad x=6/5.
$$
The tests for $W$ use cases II, II, II, III, III, III of [S, (4)]. The simultaneous overlap tree has 60 null leaves and 584 quadratic tests, including all endpoint and level checks of [A,I]. This bounds the sum of squared paired amplitudes by $P$ in every frame. The direction argument uses at most $m+1-8=21$ available pairs. Hence for a unit eigenmode $g$ at $u\ge x$,
$$
 R_1(g)\preceq G(u)I,\qquad G(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Both $G$ and $uG$ decrease on this ray as verified by polynomial expansion.

Assume the largest eigenvalue $u$ is at least $H$. Write $w_i$ for its decreasing nonnegative canonical pair coefficients times $\sqrt u$. For $d=0,\ldots,6$ let $n=m-d$ and $g_n$ be the normalized sum of the first $n$ pairs. Then
$$
 \left(\sum_{i=1}^n w_i\right)^2\le n\langle g_n,U g_n\rangle .
$$
We strengthen the prefix test [E] with four one-pair comparisons on this same active space. Apply (1) with the **weaker** coefficients $r_{ac}=f(j')/f=j_a(29-j_a)/((j_c+1)(28-j_c))$, which still equal one for a permutation. In row $d$ of $\mathcal B$ divide the 14 integers by $10^8$ to get
$$
 (A'_0,A'_1,A'_2,C',Z_0,Z_1,Z_2,W'_0,W'_1,W'_2,
    e_{01},e_{02},e_{10},e_{12}) .
$$
The last ten numbers are nonnegative. In slot $i$ at outside particle count $v$ put $t=j_i-v/2$. For active primitive degree $l$ the lowering and raising factors squared are
$$
 g=\frac{(t-l/2)(n+1-t-l/2)}n,\qquad g^+=g+1-2t/n .
$$
For every such component check
$$
 g\le A_i'+vC'+J_{ivl}
 +\sum_{ac}e_{ac}\left(\mathbf1_{i=a}g-\mathbf1_{i=c}r_{ac}g^+\right).
$$
Here $J=0$ unless $l=0$. On that line let $B=\binom nt/\binom{28}{j_i}$. Add $B\sum Z_s$ for $v\in\{0,2d\}$, or $BZ_i$ for $v=2$ outside that set. Also add $BW_i'$ for $v\in\{0,2,2d\}$, once. These are the paired-line charges of [E]. Their total expectation is at most $P\sum Z_i+\sum\eta_i^2 W_i'$ by averaging outside phases and choosing canonical coordinates on the outside two-form in one slot at a time.

The move terms sum to a nonpositive quantity by (1) tested at $g_n$. The total expected outside count is $2d$. Thus the squared prefix sum is at most
$$
 \frac n3\left(\sum A_i'+2dC'+P\sum Z_i+\sum\eta_i^2W_i'\right).
$$
The inequality off the paired line is affine in $g$. The direct check uses lower endpoint $\max(0,2t/n-1)$. The upper endpoint is $t(n+1-t)/n$ minus $1$ for even $v$, or minus $1/2+1/(4n)$ for odd $v$. Including the paired line gives 378 tests. The replay checks 1183 primitive components explicitly. Using also the prefix bounds $i\sqrt{HG(H)}$ for all $i$, both concave majorants of [A] have increments with squared sum below $H-.001$. Summation by parts contradicts $u\ge H$.

## Remaining spectrum and terminal comparison

Apply [A, (2)] unchanged. For $s\ge2$ modes above $x$, write $T$ for the sum of their eigenvalues. Use $G(x)<.27$. With $r=s-2$ and $h=T-H-(s-1)x$, the coefficients of the lower bound on left minus right in the order $1,r,h,r^2,h^2,rh$ are
$$
 \frac{76327}{984375},\quad \frac{33401}{39375},\quad \frac{1074}{875},
 \quad \frac{521}{4200},\quad \frac9{56},\quad \frac7{20}.
$$
Hence $h<0$. The independent check tests the threshold and derivative for all 1539 possible counts. Including the leading bound gives [A, (3)] at $p=119/1134$.

Use the terminal comparison of [A] with these changes.

* Replace $F-f$ by $F-b$ and use $b$ for the lower bound in every removal Gram and joint Gram. Specifically, with $G_0,v,d_0$ the unscaled upper block, column and last diagonal of [S, (5)], take
$$
 (G_0-Fvv^t/d_0)/b+vv^t/d_0 .
$$
   This dominates $G_0/F$ because $G_0-Fvv^t/d_0$ is positive semidefinite by projection and $F\ge b$. The upper caps at orders four and six are unchanged in form and use [L].
* For two and three pairs use the table above, ordered first by $ac$ and then by $q$, against each of the three reductions. For one pair, within each cubic group order by donor at each destination. Use (1) exactly. The self-square bound at position zero uses $f(8,8,12)$ by [L].
* Use self projections at 19 through 22 on the last input and square projection Grams at one on the first two, at 2 through 16 on all three and at 17 and 18 on the last two. End with the uncentered mean sandwich and the cubic row of [A] at the new $H,p$.

Both calculations give 855 entries, 228 positive definite blocks, 397 positive pivots and 114 exact cancellations. As in [A] this is impossible since the constant one has a strictly positive multiplier. This proves the strict upper bound.

# Reproduction

Keep the previous modules and compressed certificate in place. Run Python 3.10+ with assertions enabled.

~~~sh
python3 -B verifypercent56.py
python3 -B replaypercent56.py
python3 -B checkpercent56.py
~~~

The controls use the paired trial with the lower bound reset to $f$ and the paired caps restored. They check six spectra, 855 trial rows and 37 move quantities on disjoint determinants, and reject 58 perturbations.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467) and [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/185950ad14b777471f8df386d271ab89ba05d631/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/185950ad14b777471f8df386d271ab89ba05d631/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/185950ad14b777471f8df386d271ab89ba05d631/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/185950ad14b777471f8df386d271ab89ba05d631/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/185950ad14b777471f8df386d271ab89ba05d631/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/185950ad14b777471f8df386d271ab89ba05d631/edges30.pdf).
