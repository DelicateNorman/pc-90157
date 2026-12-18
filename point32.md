---
title: "Yang pairing for 32 fermions from 440 orbitals onward"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge220$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

At 32 particles, [G] covers $m\ge350$. Here we prove the closed interval $220\le m\le350$, adding 130 even dimensions. Thus [T,G] and this result cover every even cut at $17\le m\le27$, $56\le m\le69$ and $m\ge220$. The all-cut gaps at 32 particles are $28\le m\le55$ and $70\le m\le219$. The general conjecture [Q] is open.

We use a different set of bounds for the middle cut. The nonpairing assumption gives improvements on **both** short inputs and both complements. This allows a wider low-purity case than in [G]. For the matrix argument we give integer multipliers separately for every half-dimension, so no interpolation or sampling inference is needed.

# Selection and moves

Use [T, Comparing cuts at the same dimension] at a fixed $220\le m\le350$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
$$
 f_j=\prod_i(m-j_i)!\bigg/\left(m!\prod_i j_i!\right).
$$
By maximizing in the first two positions with $Z=*A_2$ fixed this is the volume formulation of the problem, with $*$ signed conjugate complementation. Use transposition and the established two-, four- and six-particle bounds cited in [T]. Take any $4\le r\le8$ with largest ratio $F_j/f_j$ among these five cuts. Suppose a maximizing triple there is not simultaneously paired. Take positive volume.

All comparisons of [T, Unbounded interval] are valid: moves between the two short positions use this choice of cut or the solved two-, four- and six-particle cases. Moves of $h/2$ pairs into the last position leave the short half-degrees summing to $16-h/2\le15$, so [C] applies. Likewise each higher removal matrix used there with omitted short position $a$ has $j_a+h/2\le15$. No self cap for two copies at half-degree eight is used.

More explicitly, with $F=F_j$ and $f=f_j$, at a move $j\to j'$ of $l$ pairs from $s<2$ to $a\ne s$,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le F_{j'}\|g A_a\|^2
 \le (f_{j'}/f) F\|\iota_g (*A_a)\|^2
$$
for $g$ of degree $2l$, $t$ the remaining position. We use $f_{j'}/f$ unchanged, even where a separate eigenvalue cap improves.

# Caps for a nonpaired maximum

Write $D_i=R_2(*A_i)$, $U_i=R_2(A_i)$, $D=D_2$, $\rho=R_1(Z)$ and $\Delta=\operatorname{Tr}\rho^2-512/m$. Use caps
$$
 d_i=(j_i+1)(m-j_i)/m-\alpha_i/m^2,\qquad
 u_i=j_i(m-j_i+1)/m-\beta_i/m^2
$$
on $D_i,U_i$, respectively, and put $d=d_2$. Our choices for the overlap test [A] and these losses are
$$
\begin{array}{c|c|c|c|c}
 r & m(1-\sigma)& (m(1-\eta_i))_{i=0}^2& \alpha &\beta\\\hline
 4,5,6,7&11/2&(-,-,14)&(0,0,330)&(0,0,0)\\
 8&8&(10,10,21)&(150,150,600)&(130,130,0)
\end{array}
$$
A dash means no overlap estimate is required. With no loss one uses the ordinary two-body bound. With a loss, apply [A, Caps at order two] in the following orientations:

* On $D_0,D_1$ at $r=8$, take $q=8$ and test II.
* On $U_0,U_1$ at $r=8$, take $q=m-8$ and test III.
* On $D_2$ at every cut, take $q=m-16$ and test III.

Here are details of the signs. Put $o_i=j_i/(m-j_i)$, $p_i=\binom{j_i}2/\binom{m-j_i}2$. Check
$$
 1/2<\sigma<1,\quad \sigma^2-\sigma+2\prod o_i>0,\quad
 \sigma^2>p_0p_1,\quad \sigma^3>\sigma\sum_{i<j}p_ip_j+2\prod p_i .
$$
With $Y=3\sigma/(2-\sigma)$ check for each specified $\eta_a$ and the remaining positions $s,t$,
$$
 0<\eta_a<\min(1,Y),\quad
 4\eta_a-(Y-\eta_a)^2>\sqrt{o_so_t}\,[4-(Y-\eta_a)^2]>0 .
$$
Square only after checking signs. This gives the overlap bounds for each input and its complement as in [A]. For a cap $w=d_a$ or $u_a$ in the indicated orientation set
$$
 b=m-q,\qquad H=(q+1)b/m,\qquad L=m(H-1+\eta_a^2)/w .
$$
Check $1<w<H$, strengthening the lower bound to $14<w$ for $D_2$. In the notation of [A, (4)], check
$$
\begin{array}{ll}
 \mathrm{II}: & J=q(1-w/(q+1))>0,\quad 4(q+1)^2J<q^2L,\quad LJ<q^2,\\
 \mathrm{III}: & J=b(b-w)/(b-1)>0,\quad 4J<L,\quad LJ<b^2.
\end{array}
$$
In particular $D\preceq dI$ with $14<d<16$. A lower bound of 15, used on the previous interval, would fail at $m=220$.

# Two cutoffs

Write $\lambda_i$ for the eigenvalues of $D$. We need
$$
 \sum_i(\lambda_i-x)_+\le d-x . \tag{1}
$$
At $x=5$ we use [T, Excess at degree 32]. Namely put $a_{17}=B_{17}=0$ and for $i=16,\ldots,2$ put
$$
 h_i=1-\frac{2(i+1)}{i(m-15+i)},\quad a_i=1+h_i a_{i+1},\quad
 B_i=2(16-i)/i+h_i B_{i+1}.
$$
Check $0<h_i<1$ and that the three coefficients in powers of $s-2$ of
$$
 s[d+(s-1)x-1-a_2]-[s(B_2+30)-30]\left[\frac1{4(d-1)}+\frac{s-1}{4(x-1)}\right]
$$
are positive. This excludes a violation with any $s\ge2$ eigenvalues above five by the chord and crossed-action bounds there. A single eigenvalue is covered by $d$. Including the cap tests above, this takes 49 signs for each $r<8$ and 81 for $r=8$. In every test the reduced numerator and denominator of the positive difference have nonnegative coefficients and positive constant after substituting $m=220+z$.

At $r=8$, put $\epsilon=1/25$. If $\Delta\le\epsilon$, we can take **$x=2$**. Here are the argument and all changes in constants in [G]. This estimate assumes only $D\preceq dI$ and the specified bound on $\Delta$ for the unit state $Z$, with $d=16-240/m-600/m^2$.

## Centered one-body costs

Put $y=2$ and suppose (1) fails at $x=y$. Take the $s$ eigenvalues above $y$ with corresponding orthonormal eigenforms $g_j$. There are at least two by the cap, and fewer than 248 by the trace $496$. Write $d_*=16-240/220-600/220^2$ and $\mu=16/220$. By violation,
$$
 T_1=\sum_{j=1}^s\lambda_j>d+(s-1)y\ge d_*+(s-1)y .
$$
Write $E=\sum_{j=1}^s R_1(g_j)$. We use
$$
 \operatorname{Tr} E=2s,\qquad E\preceq c\rho,\qquad
 c=\min\{31/y,\ 1/d_*+(s-1)/y\}. \tag{2}
$$
Indeed the eigenvector estimates of [T] give $\lambda_j R_1(g_j)\preceq\rho$ and $\sum_j\lambda_jR_1(g_j)=31\rho$ for a complete eigenbasis in the latter identity. For the first, contract the eigenvector equation at a unit orbital and use Cauchy with the one- and two-particle removals of $Z$; exterior multiplication by a unit orbital has norm one. The second is the partial trace identity. Sum the decreasing upper chord for $1/t$ on $[y,d]$ using the strict inequality at the **actual** $d$. The sum of the $s$ reciprocals is at most $1/d+(s-1)/y$, proving (2).

Let $\Gamma(E)$ denote the sum of the one-body actions. On degree $l$ it is bounded above by
$$
 \gamma(l)I,\qquad \gamma(l)=c(l\mu+\sqrt{l\epsilon}).
$$
Apply (2) and sum the largest $l$ eigenvalues of $\rho$, pairing $\rho-(16/m)I$ with a rank-$l$ projection. At degree 32 we need a more precise initial cost. Write $E_0=\operatorname{Tr}(E\rho)$, $J=c\epsilon$ and take
$$
 E_0\le q_0=\min\left\{c(32\mu+\epsilon),\
                  \frac{(\sqrt J+\sqrt{J+8s\mu})^2}{4}\right\}.
$$
The first bound follows from (2). For the second, $\operatorname{Tr}(E^2)\le cE_0$ since $E,c\rho-E$ are positive semidefinite. By Hilbert–Schmidt Cauchy on the centered one-body matrix, $E_0\le2s\mu+\sqrt{J E_0}$. Solve this quadratic in $\sqrt{E_0}$.

## Ordered removal words

We specialize the finite argument of [S,W] to the active forms, now all with weight one. Reset $h_i,B_i$ for this part. On a form $V$ of degree 31 or 32 write $V_I$ for the result of the ordered word $I$ in the commuting removals $L_j=\iota_{g_j}$ (adjoints of exterior multiplication). Set
$$
 T_i(V)=\sum_{|I|=i}\|V_I\|^2,\qquad
 E_i(V)=\sum_{|I|=i}\langle V_I,\Gamma(E)V_I\rangle.
$$
At $V=Z$ these extend $T_1,E_0$ above. For $1\le i\le\lfloor\deg(V)/2\rfloor$, put
$$
 h_i=1-\frac{2(i+1)}{i(350-15+i)}.
$$
Then
$$
 T_i^2\le T_{i-1}(T_i+h_iT_{i+1}+E_i/i). \tag{3}
$$
In fact use [W, (4)] with $M=350$. For clarity, Cauchy on the words of length $i-1$ and commuting removals past their adjoints give $T_i^2\le T_{i-1}(T_i+T_{i+1}-D'_i)$, with the crossed term
$$
 D'_i=\sum_{|I|=i-1,j,k}
 \langle L_jV_I,\Gamma(G_kG_j^*)L_k V_I\rangle ,
$$
where $G_j=g_j[1]$. For a standard complex Gaussian combination $u=\sum_j z_jg_j$ and $L=\iota_u$, matching indices gives $\mathbb E\|L^{i+1}V\|^2=(i+1)!T_{i+1}$. The expected one-body action of $R_1(u)$ on $L^iV$ is $i!(E_i+iD'_i)$ by matching the two marked coefficients together or into opposite words [S]. Each output of one more removal touches at least $15-i$ pairs in canonical coordinates when the removal is possible. For each output use Cauchy on at most $350-15+i$ possible restored pairs. Since the action counts every whole pair twice, $2(i+1)T_{i+1}\le(350-15+i)(E_i+iD'_i)$. This also holds for an impossible removal. Substitution proves (3).

Put $B_{16}=0$ and for $i=15,\ldots,1$ put
$$
 B_i=1+h_iB_{i+1}+\gamma(31-2i)/i .
$$
On degree 31 this gives $T_i\le B_i T_{i-1}$ by backward induction in (3), using $E_i\le\gamma(31-2i)T_i$. A zero mass propagates. Diagonalize $E$ and apply these bounds to each one-orbital removal of $Z$. Such a removal commutes with all the $L_j$; sum with the eigenvalues of $E$ to obtain $E_i(Z)\le B_iE_{i-1}(Z)$.

On $Z$ start with $t_1=d_*+(s-1)y$. For $i=1,\ldots,16$ set
$$
 q_i=\min\{\gamma(32-2i), B_i q_{i-1}/t_i\},\qquad
 t_{i+1}=(t_i-1-q_i/i)/h_i .
$$
Positivity through $t_{17}$ yields a contradiction. Indeed $T_0=1$ and $T_1>t_1$. One obtains $E_i/T_i\le q_i$ and $T_{i+1}/T_i\ge t_{i+1}$ successively from the odd bound and (3) divided by $T_{i-1}T_i$. This contradicts $T_{17}=0$.

## Exact recursion check

Check the 247 counts $s=2,\ldots,248$ (including one superfluous endpoint). For $S=10^9$ bound each square root from above by $(1+\lfloor S\sqrt x\rfloor)/S$, and round $\gamma,B_i,q_i$ ($i\ge1$) up to multiples of $1/S$, $t_{i+1}$ down. Start with $t_1$ exact and the displayed bound $q_0$ with the indicated root convention. All upper bounds are monotone in the costs and decrease with increasing denominator bounds, while $t_{i+1}$ increases with $t_i$ and decreases with $q_i$. The minimum $St_{17}$ is 683619439. This finishes (1) for the low-purity case.

The independent calculation expands the odd recurrence as a sum of products of the $h_i$, with the sharper estimate
$$
 \gamma(l)=c\left(l\mu+\sqrt{l(1-l/700)\epsilon}\right)
$$
by subtracting the scalar part of the rank-$l$ projection, whose centered squared norm is $l(1-l/(2m))$. It tests the upper root for $E_0$ by squaring with sign checks and propagates all earlier costs with products of the $B_i$. Indeed, for $k\le i$,
$$
 \frac{E_i}{T_i}\le\frac{E_k}{T_k}\prod_{j=k+1}^i\frac{B_j}{t_j}.
$$
Take the minimum over $q_0$ at zero and the action bound at each $k>0$. Using dyadic upper bounds on roots and rounding down the $t_{i+1}$ at scale $2^{42}$ gives minimum $2^{42}t_{17}$ of 3025809193640.

# Six systems at each integer half-dimension

Use the five steps of [T, Positive combinations: Unbounded interval] in order, with these specifications.

* Use $d_a$ for $K_2(a)$, including the compressed Gram, and in the compression vectors of the joint Gram. Use $d_a I-D_a$ and $u_a I-U_a$ with the same caps in the cubic groups. The bounds at orders four and higher are unchanged. Include **both** one-pair moves between the short slots, as well as the two into the last slot.
* The scalar row following the alternating odd-index rows, and the cutoff in the last row, are as follows:
$$
 \begin{array}{c|c|c|c}
 r&\text{case}&\text{strict row}&x\\\hline
 4,5,6,7&\text{plain}&1&5\\
 8&\text{high: }\Delta>1/25&\Delta-1/25&5\\
 8&\text{low: }\Delta\le1/25&1&2
 \end{array}
$$
Here $\Delta=T_1(2,2)-2(m-16)^2/m$ by complementation, with $T_1(2,2)$ denoting the self trace of the last input. The split concerns only the selected maximizing triple, with no restriction on competing cuts.
* Use $v=240/[m(m-1)]$ and take as the last scalar
$$
 (d-v)^2(d-x)-\operatorname{Tr}[(D-vI)^2(D-xI)] .
$$
This is nonnegative by (1) since $v<x$ and on terms with $\lambda_i>x$ we have $(\lambda_i-v)^2\le(d-v)^2$. There is no additive purity term.

**Data.** Read the compressed JSON lines in the order of the table below, with $m=220,\ldots,350$ in increasing order within each group. The first three groups form **point32a.json.gz** and the last three form **point32b.json.gz**. Each record is
$$
 [r,\text{case},m,H,I,Y].
$$
Here $H$ is a positive integer and $I$ a list of distinct zero-based indices containing $0,\ldots,4$. Set $w_i=Y_i$ on $I$, $w_i=H Y_i$ elsewhere. This packing just saves a common factor. The length of $I$ comes from a compressed search basis, not the number of coordinates to verify.

Take the $w_i$ in row order. The first five multiply equations and are unrestricted. Read each remaining block by rows of the lower triangle and reflect, pairing by trace (off-diagonal entries count twice). Check positive definiteness by integer elimination, including strict positivity on every scalar. Check that the weighted sum vanishes in **every** coordinate at this $m$, including the constant. The following counts are per half-dimension.
$$
 \begin{array}{cl|rrrr}
 r&\text{case}&|Y|&|I|&\text{blocks}&\text{coordinates}\\\hline
 4&\text{plain}&241&79&102&92\\
 5&\text{plain}&255&84&114&97\\
 6&\text{plain}&263&87&120&100\\
 7&\text{plain}&271&89&126&102\\
 8&\text{high}&278&91&131&104\\
 8&\text{low}&278&91&131&104
 \end{array}
$$
In total there are 786 records, 207766 integer multipliers, 94844 positive definite blocks and 78469 zero coordinates. The search used numerical semidefinite optimization followed by rational correction. No optimizer output or between-node estimate is taken as evidence of a sign.

All rows after the equations are positive semidefinite on their indicated cases and each has a positive definite multiplier. The strict scalar row gives a strictly positive contribution, contradicting the identity even for the high system without an explicit constant row. This excludes a nonpaired maximizing triple at any selected cut. A largest ratio above one would require such a triple, so the largest ratio equals one. As the paired trial works at every cut, all five cuts now qualify for the same argument, including ties. Thus every maximizing state is paired by the last-position formulation. This proves both directions of the equality assertion.

# Reproduction and controls

Use Python 3.10 or later with assertions enabled, python-flint and preferably gmpy2. Keep the data compressed and retain earlier programs for imports. From the repository root run

~~~sh
python3 -B verifypoint32.py
python3 -B replaypoint32.py
python3 -B checkpoints32.py
python3 -B checkpointstates32.py
~~~

The first program uses **pointmoment32.py** and the raw trace rows in **v32spec.py**. Clear their common denominator, checking positivity by translation by 220 before evaluation. The second program uses **replaypointmoment32.py** and reconstructs the rows separately in transfer weights and complementary cubic coordinates in **r32spec.py**. It checks all 786 records, using the other corner for elimination. The two generators retain their earlier defaults; the stronger caps are enabled only at the middle cut for this calculation.

The third program checks the unsquared scalar inequalities and the original parabolas of [A] at 100-digit precision, and all possible counts above five by rational arithmetic in every dimension here. It checks 15860 paired entries with ordinary and strict caps, including the high-case row $-1/25$ on a paired input. The 283 rejected tests include wrong scales and index sets, missing and duplicate records, changed coefficients and cases, a changed threshold, using the previous caps at the central cut, and changing all signs while preserving cancellation.

The last program checks the threshold on an explicit family. Put $m=2t^2$, $t=11,12,13$. Use two disjoint sets of $t^2$ pairs, and superpose their paired 32-particle states with squared amplitudes $p,1-p$. The one- and two-body reductions have no cross terms. At $p=1/2+t/160$,
$$
 \Delta=(2048/m)(p-1/2)^2=1/25 .
$$
Check these three equalities, six perturbations $p\pm10^{-12}$, and the low-case excess and spectral row whenever applicable. Also test pairing on subsets and on the entire space. The latter has zero centered purity but violates the nonpairing cap: removing that hypothesis from the conditional estimate would be incorrect.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [S] [Simultaneous removals and Gaussian matching](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/spectrum.pdf).

* [W] [Finite removal factors, the weighted recurrence and interval signs](https://github.com/DelicateNorman/pc-90157/blob/845d7742892cde2351ecb237e304e81cae47b93f/window32.pdf).

* [G] [The preceding interval from 700 orbitals and the centered purity argument](https://github.com/DelicateNorman/pc-90157/blob/a484095a00d51ef9722d16e4818076680169d940/split32.pdf).
