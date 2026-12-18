---
title: "Yang pairing for 32 fermions from 700 orbitals onward"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge350$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

For 32 particles our new range is $350\le m<800$, adding 450 even dimensions. The proof below includes $m=800$, overlapping [G]. Combined with [T,G] we have all even cuts of 32 particles at $17\le m\le27$, $56\le m\le69$ and $m\ge350$. The all-cut gaps at this particle count are $28\le m\le55$ and $70\le m\le349$. The general conjecture [Q] remains open.

We split the argument only when the central cut has largest ratio to the paired trial. A first certificate excludes nonpaired maximizers there at sufficiently high one-body purity. For low purity, centering a one-body action gives a stronger bound on the two-body spectrum. This is the only case requiring that bound.

# Comparing cuts

Use [T, Comparing cuts at the same dimension] at a fixed $350\le m\le800$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
$$
 f_j=\prod_i(m-j_i)!\bigg/\left(m!\prod_i j_i!\right).
$$
By maximizing in the first two positions with $Z=*A_2$ fixed this is the volume formulation of the problem, with $*$ signed conjugate complementation. Use transposition and the established two-, four- and six-particle bounds cited in [T]. Take any $4\le r\le8$ with largest ratio $F_j/f_j$ among these five cuts. Suppose a maximizing triple there is not simultaneously paired. Take positive volume.

All comparisons of [T, Unbounded interval] are valid: moves between the two short positions use this choice of cut or the solved two-, four- and six-particle cases. Moves of $h/2$ pairs into the last position leave the short half-degrees summing to $16-h/2\le15$, so [C] applies. Likewise each higher removal matrix used there with omitted short position $a$ has $j_a+h/2\le15$. No self cap for two copies at half-degree eight is used.

Use the same order-two caps as in [T]. Write $D=R_2(Z)$, $\rho=R_1(Z)$, $P=\operatorname{Tr}\rho^2$, and take
$$
 d=16-240/m-330/m^2 .
$$
Then $15<d<16$ by monotonicity, and $512/m\le P\le32$. For the decreasing eigenvalues of $D$ we have
$$
 \sum_i(\lambda_i-5)_+\le d-5. \tag{1}
$$
To justify (1) on the present interval, use the degree-32 excess calculation of [T] with $x=5$. Recheck all its scalar hypotheses, including the nonpairing caps of [A] with $\sigma=1-11/(2m)$ and $\eta_2=1-14/m$. In particular the complementary test III uses $J=16(16-d)/15$ and $L=m(16(m-15)/m-1+\eta_2^2)/d$. Verify $L>4J$, $LJ<256$ and the three signs for the quadratic in the eigenvalue count in [T]. In all 49 tests per cut the numerator and denominator of each strictly positive difference have nonnegative coefficients with positive constant on substituting $m=350+x$. The test of $d>15$ replaces the earlier lower bound on $d$.

Write $\Delta=P-512/m=\|\rho-(16/m)I\|_{\rm HS}^2$ and $\epsilon=1/100$. We will use six systems of rows:
$$
 \begin{array}{c|c|c|c}
 r&\text{condition}&\text{strict row}&\text{spectral cutoff}\\\hline
 4,5,6,7&\text{none}&1&5\\
 8&\Delta>\epsilon&\Delta-\epsilon&5\\
 8&\Delta\le\epsilon&1&8/5
 \end{array}
$$
For the first two lines (1) is enough. In the third, the small value of $\Delta$ applies only to this maximizing triple, never to the competing cuts used for a move. The split therefore does not change the maximum comparison.

# A conditional bound on the two-body spectrum

We prove for **any** unit $32$-form on $2m$ orbitals, $350\le m\le800$, that
$$
 D\preceq d I,\quad \Delta\le\epsilon
 \quad\Longrightarrow\quad
 \sum_j(\lambda_j-y)_+\le d-y,\qquad y=8/5 . \tag{2}
$$
Here the same $d$ as above is used. In our application $D\preceq dI$ follows from (1), including when all eigenvalues are at most five.

## Centered one-body costs

Suppose (2) fails under its hypotheses. Take the $s$ eigenvalues above $y$ with corresponding orthonormal eigenforms $g_j$. There are at least two and fewer than 310 by the trace $496$. Write $d_0=d(350)$ and $\mu=16/350$. By violation,
$$
 T_1=\sum_{j=1}^s\lambda_j>d+(s-1)y\ge d_0+(s-1)y .
$$
Write $E=\sum_{j=1}^s R_1(g_j)$. We use
$$
 \operatorname{Tr} E=2s,\qquad E\preceq c\rho,\qquad
 c=\min\{31/y,\ 1/d_0+(s-1)/y\}. \tag{3}
$$
Indeed the eigenvector estimates of [T] give $\lambda_j R_1(g_j)\preceq\rho$ and $\sum_j\lambda_jR_1(g_j)=31\rho$ when summed over a complete eigenbasis. For the first, contract the eigenvector equation at a unit orbital and use Cauchy with the one- and two-particle removals of $Z$; exterior multiplication by a unit orbital has norm one. The second is the partial trace identity. Sum the decreasing upper chord for $1/t$ on $[y,d]$ using the strict inequality at the **actual** $d$. The sum of the $s$ reciprocals is at most $1/d+(s-1)/y$, proving (3).

Let $\Gamma(E)$ denote the sum of the one-body actions. On degree $l$ it is bounded above by
$$
 \gamma(l)I,\qquad \gamma(l)=c(l\mu+\sqrt{l\epsilon}).
$$
Apply (3) and sum the largest $l$ eigenvalues of $\rho$, pairing $\rho-(16/m)I$ with a rank-$l$ projection. At degree 32 we need a more precise initial cost. Write $E_0=\operatorname{Tr}(E\rho)$, $J=c\epsilon$ and take
$$
 E_0\le q_0=\min\left\{c(32\mu+\epsilon),\
                  \frac{(\sqrt J+\sqrt{J+8s\mu})^2}{4}\right\}.
$$
The first bound follows from (3). For the second, $\operatorname{Tr}(E^2)\le cE_0$ since $E,c\rho-E$ are positive semidefinite. By Hilbert–Schmidt Cauchy on the centered one-body matrix, $E_0\le2s\mu+\sqrt{J E_0}$. Solve this quadratic in $\sqrt{E_0}$.

## Ordered removal words

We specialize the finite argument of [S,W] to the active forms, now all with weight one. On a form $V$ of degree 31 or 32 write $V_I$ for the result of the ordered word $I$ in the commuting removals $L_j=\iota_{g_j}$ (adjoints of exterior multiplication). Set
$$
 T_i(V)=\sum_{|I|=i}\|V_I\|^2,\qquad
 E_i(V)=\sum_{|I|=i}\langle V_I,\Gamma(E)V_I\rangle.
$$
At $V=Z$ these extend $T_1,E_0$ above. For $1\le i\le\lfloor\deg(V)/2\rfloor$, put
$$
 h_i=1-\frac{2(i+1)}{i(800-15+i)}.
$$
Then
$$
 T_i^2\le T_{i-1}(T_i+h_iT_{i+1}+E_i/i). \tag{4}
$$
In fact use [W, (4)] with $M=800$. For clarity, Cauchy on the words of length $i-1$ and commuting removals past their adjoints give $T_i^2\le T_{i-1}(T_i+T_{i+1}-D'_i)$, with the crossed term
$$
 D'_i=\sum_{|I|=i-1,j,k}
 \langle L_jV_I,\Gamma(G_kG_j^*)L_k V_I\rangle ,
$$
where $G_j=g_j[1]$. For a standard complex Gaussian combination $u=\sum_j z_jg_j$ and $L=\iota_u$, matching indices gives $\mathbb E\|L^{i+1}V\|^2=(i+1)!T_{i+1}$. The expected one-body action of $R_1(u)$ on $L^iV$ is $i!(E_i+iD'_i)$ by matching the two marked coefficients together or into opposite words [S]. Each output of one more removal touches at least $15-i$ pairs in canonical coordinates when the removal is possible. For each output use Cauchy on at most $800-15+i$ possible restored pairs. Since the action counts every whole pair twice, $2(i+1)T_{i+1}\le(800-15+i)(E_i+iD'_i)$. This also holds for an impossible removal. Substitution proves (4).

Put $B_{16}=0$ and for $i=15,\ldots,1$ put
$$
 B_i=1+h_iB_{i+1}+\gamma(31-2i)/i .
$$
On degree 31 this gives $T_i\le B_i T_{i-1}$ by backward induction in (4), using $E_i\le\gamma(31-2i)T_i$. A zero mass propagates. Diagonalize $E$ and apply these bounds to each one-orbital removal of $Z$. Such a removal commutes with all the $L_j$; sum with the eigenvalues of $E$ to obtain $E_i(Z)\le B_iE_{i-1}(Z)$.

On $Z$ start with $t_1=d_0+(s-1)y$. For $i=1,\ldots,16$ set
$$
 q_i=\min\{\gamma(32-2i), B_i q_{i-1}/t_i\},\qquad
 t_{i+1}=(t_i-1-q_i/i)/h_i .
$$
Positivity through $t_{17}$ yields a contradiction. Indeed $T_0=1$ and $T_1>t_1$. One obtains $E_i/T_i\le q_i$ and $T_{i+1}/T_i\ge t_{i+1}$ successively from the odd bound and (4) divided by $T_{i-1}T_i$. This contradicts $T_{17}=0$.

## Exact recursion check

Check the 309 counts $s=2,\ldots,310$ (including one superfluous endpoint). For $S=10^9$ bound each square root from above by $(1+\lfloor S\sqrt x\rfloor)/S$, and round $\gamma,B_i,q_i$ ($i\ge1$) up to multiples of $1/S$, $t_{i+1}$ down. Start with $t_1$ exact and the displayed bound $q_0$ with the indicated root convention. All upper bounds are monotone in the costs and decrease with increasing denominator bounds, while $t_{i+1}$ increases with $t_i$ and decreases with $q_i$. The minimum $St_{17}$ is 717642893. This finishes (2).

The independent calculation expands the odd recurrence as a sum of products of the $h_i$, with the sharper estimate
$$
 \gamma(l)=c\left(l\mu+\sqrt{l(1-l/1600)\epsilon}\right)
$$
by subtracting the scalar part of the rank-$l$ projection, whose centered squared norm is $l(1-l/(2m))$. It tests the upper root for $E_0$ by squaring with sign checks and propagates all earlier costs with products of the $B_i$. Indeed, for $k\le i$,
$$
 \frac{E_i}{T_i}\le\frac{E_k}{T_k}\prod_{j=k+1}^i\frac{B_j}{t_j}.
$$
Take the minimum over $q_0$ at zero and the action bound at each $k>0$. Using dyadic upper bounds on roots and rounding down the $t_{i+1}$ at scale $2^{42}$ gives minimum $2^{42}t_{17}$ of 3158649913481.

# Polynomial identities for six systems

Take the rows of [T, Positive combinations: Unbounded interval] in the order specified there, including the two one-pair moves between the first two positions. Make just the following replacements.

* In the case $r=8$, $\Delta>\epsilon$, replace the scalar row $1$ by $\Delta-\epsilon$, using $\Delta=T_1(2,2)-2(m-16)^2/m$ by complementation. Here $T_1(2,2)$ is the self trace of the last input, not the mass of removal words.
* In each case, with $x$ from the first table and $v=240/[m(m-1)]$, use as the last row
$$
 (d-v)^2(d-x)-\operatorname{Tr}[(D-vI)^2(D-xI)] .
$$

This is nonnegative by (1) at $x=5$ and by (2) at $x=8/5$: discard the nonpositive terms in the trace and bound each remaining squared factor by $(d-v)^2$. There is no additive purity cost in the last row. In particular, in the low-purity system the upper bound on $\Delta$ is used only for (2).

Each line in the two compressed files is $[r,\text{case},Y]$ with integer polynomials in $m$ in increasing coefficient order. **split32a.json.gz** contains the three plain systems $r=4,5,6$, **split32b.json.gz** contains plain $r=7$, high $r=8$ and low $r=8$, in order. Read the lower triangle of each multiplier by rows and reflect for the trace pairing: off-diagonal entries count twice. Multipliers of the first five equations are unrestricted.

As in [W], verify that the common denominator of the rows is positive (translate by 350) and that after clearing it, the combination vanishes identically in every coordinate. For each multiplier block $B$ after the equations let $D'=\max_{i,j}\deg B_{ij}$. By integer elimination verify that every coefficient matrix through degree $D'$ of
$$
 (1+x)^{D'} B\left(\frac{350+800x}{1+x}\right)
$$
is positive definite. For $x\ge0$ this gives positivity up to the right endpoint; the coefficient of $x^{D'}$ verifies the right endpoint itself.

$$
\begin{array}{cl|rrrrr}
 r&\text{case}&|Y|&\max\deg Y&\text{blocks}&\text{identities}&\text{sign matrices}\\\hline
 4&\text{plain}&241&239&102&92&22283\\
 5&\text{plain}&255&229&114&97&23960\\
 6&\text{plain}&263&236&120&100&26283\\
 7&\text{plain}&271&311&126&102&37286\\
 8&\text{high}&278&256&131&104&31823\\
 8&\text{low}&278&325&131&104&40862
\end{array}
$$

All rows after the equations are positive semidefinite on their indicated cases and each has a positive definite multiplier. The strict scalar row gives a strictly positive contribution, contradicting the identity even for the high system without an explicit constant row. This excludes a nonpaired maximizing triple at any selected cut. A largest ratio above one would require such a triple, so the largest ratio equals one. As the paired trial works at every cut, all five cuts now qualify for the same argument, including ties. Thus every maximizing state is paired by the last-position formulation. This proves both directions of the equality assertion.

# Reproduction

Use Python 3.10 or later with assertions, python-flint and preferably gmpy2. Keep the two archives compressed and the earlier programs for imports. In the repository root run

~~~sh
python3 -B verifysplit32.py
python3 -B replaysplit32.py
python3 -B checksplit32.py
python3 -B checksplitstates.py
~~~

The first program uses **splitmoment32.py** and verifies all polynomial identities symbolically in raw traces. The second uses **replaysplitmoment32.py**, homogeneous Horner at the reversed endpoints and elimination from the opposite corner. In transfer coordinates with complementary cubics it checks all 451 integer half-dimensions, 270149 coordinates in total. The row generators **v32spec.py** and **r32spec.py** accept the new cutoff and zero cost as keyword arguments, retaining the previous defaults.

The third program tests the unsquared cap conditions, the earlier count test at cutoff five, and paired inputs with the ordinary and strict caps. In the high system, a paired input has $\Delta-\epsilon=-1/100$, so this value is checked separately from the nonnegative rows with ordinary caps. The 251 rejections include interchanged cases, a changed boundary, an identity error vanishing at $350$, and a sign error preserving the identity and endpoint signs, from multiplying by $(m-668)^2-2$.

The last program uses exact equality and perturbation examples at the purity boundary. Let $m=2t^2$ with $14\le t\le20$. Take a superposition of paired states on two disjoint sets of $t^2$ pairs each, with squared amplitudes $p,1-p$. There are no cross terms in the one- and two-body reductions. With $p=1/2+t/320$ we get
$$
 \Delta=(2048/m)(p-1/2)^2=1/100.
$$
Check these seven cases and $p\pm10^{-12}$, including the spectral row whenever (2) applies. Uniform pairing on all orbitals has $\Delta=0$ but violates the nonpairing cap; omitting the cap in (2) would be incorrect.

The search began by estimating how much purity a putative extremizer could have under the other matrix constraints. This led to the separate high-purity certificate. The numerical estimates and fitted values between sample points are not hypotheses of the proof.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [S] [Simultaneous removals and Gaussian matching](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/spectrum.pdf).

* [W] [Finite removal factors, the weighted recurrence and interval signs](https://github.com/DelicateNorman/pc-90157/blob/845d7742892cde2351ecb237e304e81cae47b93f/window32.pdf).

* [G] [The previous range from 1600 orbitals](https://github.com/DelicateNorman/pc-90157/blob/53426f79d97744e366599f7e65bdbdd9dafc5217/bridge32.pdf).
