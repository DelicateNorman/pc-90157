---
title: "Yang pairing for 32 fermions from 7,200 orbitals onward"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge3600$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

The theorem adds $3600\le m\le39999$ to [T]. Together with that paper, this leaves $28\le m\le55$ and $70\le m\le3599$ outside the all-cut result at 32 fermions. This is a partial result for [Q]. The argument uses the row identities of [T], a stronger weighted estimate and five new polynomial certificates.

# The maximum and its spectrum

Use [T, Comparing cuts at the same dimension] at this $m$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
$$
 f_j=\prod_i(m-j_i)!\bigg/\left(m!\prod_i j_i!\right).
$$
By maximizing in the first two positions with $Z=*A_2$ fixed this is the volume formulation of the problem, with $*$ signed conjugate complementation. Use transposition and the established two-, four- and six-particle bounds cited in [T]. Take any $4\le r\le8$ with largest ratio $F_j/f_j$ among these five cuts. Suppose a maximizing triple there is not simultaneously paired. Take positive volume.

All comparisons of [T, Unbounded interval] are valid: moves between the two short positions use this choice of cut or the solved two-, four- and six-particle cases. Moves of $h/2$ pairs into the last position leave the short half-degrees summing to $16-h/2\le15$, so [C] applies. Likewise each higher removal matrix used there with omitted short position $a$ has $j_a+h/2\le15$. No self cap for two copies at half-degree eight is used.

Use the same order-two caps as in [T]. Write $D=R_2(Z)$, $\rho=R_1(Z)$, $P=\operatorname{Tr}\rho^2$, and take
$$
 d=16-240/m-330/m^2,\quad d_0=16-240/3600-330/3600^2,\quad y=27/10 .
$$
Then $15<d_0\le d<16$ by monotonicity, and $512/m\le P\le32$. For the decreasing eigenvalues of $D$ we have
$$
 \sum_i(\lambda_i-5)_+\le d-5. \tag{1}
$$
To justify (1) at the smaller endpoint, use the degree-32 excess calculation of [T] with $x=5$. Recheck all its scalar hypotheses, including the nonpairing caps of [A] with $\sigma=1-11/(2m)$ and $\eta_2=1-14/m$. In particular the complementary test III uses $J=16(16-d)/15$ and $L=m(16(m-15)/m-1+\eta_2^2)/d$. Verify $L>4J$, $LJ<256$ and the three signs for the quadratic in the eigenvalue count in [T]. In all 49 tests per cut the numerator and denominator of each strictly positive difference have nonnegative coefficients with positive constant on substituting $m=3600+x$. The test of $d>15$ replaces the earlier lower bound on $d$; the lower bound $d_0$ is used in the next section.

# The weighted estimate

We prove, under just (1) and the stated bounds on $m,d$, that for $0\le v\le y$,
$$
 \operatorname{Tr}[(D-vI)^2(D-yI)]\le (d-v)^2(d-y)+300(P-512/m). \tag{2}
$$
This extends (W) of [T] to $m\ge3600$ and $d_0\le d\le16$.

## A bound specific to the leading mode

Let $g_j$ be an orthonormal eigenbasis of $D$, so that $\|\iota_{g_j}Z\|^2=\lambda_j$ with $\iota$ adjoint multiplication. Recall from [T] the operator inequalities and sum rule
$$
 \lambda_j R_1(g_j)\preceq \rho,\qquad
 \sum_j\lambda_j R_1(g_j)=31\rho.
$$
We need one more estimate:
$$
 \operatorname{Tr}\rho R_1(g_1)\le\frac{2(16-\lambda_1)}{15}. \tag{3}
$$
In canonical coordinates write $g_1=\sum_i b_i e_{2i-1}\wedge e_{2i}$ with $\sum b_i^2=1$ and $b_i\ge0$. Sample a determinant according to the squared moduli in $Z$ and let $q_i$ count the occupied orbitals of the $i$th pair. Then $u=\tfrac12\operatorname{Tr}\rho R_1(g_1)=\sum_i b_i^2\mathbb E[q_i]/2$.

Each output determinant in $g_1 Z$ contains at most 17 whole pairs. By Cauchy on every output and summing,
$$
 \|g_1 Z\|^2\le 17\sum_i b_i^2\Pr(q_i=0)\le17(1-u).
$$
The pair commutator gives $\|g_1 Z\|^2=\lambda_1+1-2u$; indeed different pair operators commute and the same-pair commutator is one minus the two occupation operators. Hence $\lambda_1\le16-15u$, proving (3), also when singly occupied pairs are present. This is the removal part of the complementary cap argument [A], without an overlap test.

## Recursion with two distinct weight bounds

Use [T, Weighted recursions]. Suppose $0\le w_j\le z\le1$, and $w_j\le a\le z$ after the first mode. For $L_j=\sqrt{w_j}\,\iota_{g_j}$ write $E=\sum_j w_j R_1(g_j)$. On any $b$-form $V$, write $V_I$ for the result of the ordered removal word $I$. Denote by $T_i$ the sum of $\|V_I\|^2$ over words of length $i$, and by $E_i$ the analogous sum of expectations of the one-body action of $E$. With $C_i=\sum_{|I|=i-1,j}w_j\|L_j V_I\|^2$,
$$
 \begin{aligned}
 T_i^2&\le T_{i-1}(C_i+T_{i+1}+E_i/i),\\
 C_i&\le\min\{zT_i,\ aT_i+(z-a)\lfloor(b-2i+2)/2\rfloor T_{i-1}\}.
 \end{aligned}
$$
The first estimate is the commutator and Gaussian matching in [T, (A)]. For the second bound separate the first mode and use $w_1\le1$ inside $\|L_1 V_I\|^2$, with squared removal norm at most half the degree rounded down. This distinguishes the maximum weight from the bound on all the others.

Given $P\le P_+$ and $E\preceq c\rho$, take $\gamma(l)=c\min(l,\sqrt{lP_+})$ to bound the action on degree $l$: sum the $l$ largest eigenvalues of $c\rho$ and use Cauchy and the occupation cap one. On degree 31 use $B_{16}=0$ and for $i=15,\ldots,1$ put
$$
 u_i=a+B_{i+1}+\gamma(31-2i)/i,\qquad
 B_i=\min\{z+u_i-a,\,(u_i+\sqrt{u_i^2+4(z-a)(16-i)})/2\}.
$$
These bound $T_i\le B_iT_{i-1}$ by the two quadratic inequalities. On $Z$ this implies $E_i\le B_i E_{i-1}$, by expanding in one-orbital removals in the eigenbasis of $E$ and commuting them through every word.

To show $T_1(Z)\le t_1$, choose $q_0\ge\operatorname{Tr}E\rho$ and set for $i=1,\ldots,16$,
$$
 q_i=\min\{\gamma(32-2i),B_i q_{i-1}/t_i\},\qquad
 t_{i+1}=t_i-\min\{z,a+(z-a)(17-i)/t_i\}-q_i/i .
$$
When every $t_i$ through $t_{17}$ is positive, a violation would imply $T_i/T_{i-1}\ge t_i$ and $E_i/T_i\le q_i$ successively, starting with $T_0=1$. Indeed divide the inequality for $T_i^2$ by $T_{i-1}T_i$. This contradicts $T_{17}=0$.

## Low purity

For $P\le17/25$ take the $s$ modes above $y$, all of weight one, omitting the others. If $s\le1$, (2) follows from the cap $\lambda_1\le d$ in (1). Otherwise $2\le s\le183$ by the trace $\binom{32}{2}=496$. Use
$$
 z=a=1,\quad c=\min(31,s)/y,\quad
 P_+=17/25,\quad q_0=cP_+,\quad t_1=d_0+(s-1)y .
$$
The bounds $R_1(g_j)\preceq\rho/\lambda_j$ and the sum rule give $E\preceq c\rho$. As in [T], also minimize $\gamma(l)$ with $ls/[4(y-1)]$ by the single-mode estimate. The recursion, with positivity verified below, gives $\sum_{j=1}^s\lambda_j\le t_1\le d+(s-1)y$, hence $\sum_j(\lambda_j-y)_+\le d-y$. Each squared factor above $y$ is at most $(d-v)^2$, giving (2).

## High purity

For $P\ge17/25$, take all the modes and use
$$
 w_j=\frac{\lambda_j(\lambda_j-y)_+}{d(d-y)} ,\qquad
 H=d_0(d_0-y),\qquad V(t)=t(t-y)_+/H .
$$
Split $\lambda_1$ into seven closed intervals $[L,U]$ by consecutive endpoints
$$
 0,\ 15,\ 15.8,\ 15.88,\ 15.90,\ 15.92,\ 15.94,\ 16
$$
(exact decimals). Since $\lambda_1+\lambda_2\le d+5\le21$ by (1), use
$$
 z=\min(1,V(U)),\qquad a=V(\min(21/2,21-L,U)).
$$
These give the two weight bounds and $0<a\le z$. Split
$(\lambda-y)_+\le(5-y)+(\lambda-5)_+$ as in [T]. Using the sum rule and individual bounds,
$$
 d(d-y) E\preceq31(5-y)\rho+\sum_j(\lambda_j-5)_+\rho,
 \qquad E\preceq c\rho,\quad c=[31(5-y)+11]/H.
$$
Take $q_0=cP_+$, but for $L>5$ also minimize with
$$
 \frac{[31(5-y)+16-L]P_+ + 2(U-5)U(16-L)/15}{H}. \tag{4}
$$
Indeed keep the leading term of the excess sum before applying the individual bounds. Its cost in $d(d-y)\operatorname{Tr}E\rho$ is at most $(U-5)U\,2(16-L)/15$ by (3). The other excesses sum to at most $d-\lambda_1\le16-L$ by (1). This is why splitting the leading eigenvalue is useful even when the cap itself does not improve.

At each $[L,U]$ and each $j=68,\ldots,3199$ take
$$
 P_-=j/100,\quad P_+=(j+1)/100,\quad P_-\le P\le P_+,\qquad
 t_1=d_0+\frac{300(P_--512/3600)}{16(16-y)} .
$$
This suffices because $P_-\ge17/25>512/3600$, so
$$
 \sum_j\lambda_j^2(\lambda_j-y)_+
 =d(d-y)T_1(Z)\le d(d-y)t_1
 \le d^2(d-y)+300(P-512/m).
$$
On $\lambda_j>y$ one has $(\lambda_j-v)^2/\lambda_j^2\le(1-v/d)^2$. Discarding nonpositive terms now gives (2).

## Exact rounding

For $S=10^8$ use $(1+\lfloor S\sqrt x\rfloor)/S$ as an upper bound for each $\sqrt x$. Round $\gamma$, $B_i$ and $q_i$ for $i\ge1$ upward to multiples of $1/S$ and $t_{i+1}$ downward. Initialize $q_0,t_1$ exactly. All upper recursions are increasing in the costs and decreasing in the positive denominator bounds. The $t$ recursion increases with the previous $t_i$ and decreases with $q_i$, so rounding preserves the inequalities. The minima of $St_{17}$ are $13680553$ for the 182 low-purity counts and $13948922$ for the 21924 high-purity boxes.

# Exact polynomial argument

Apply [T, Positive combinations: Unbounded interval] with the above $d$ and the same centered cubic row, the right side of (2) minus the left with $v=240/[m(m-1)]$. In the notation there $P-512/m=T_1(2,2)-2(m-16)^2/m$ by complementation of the one-body matrix. Here $T_1(2,2)$ denotes the self trace, not a word mass.

Use all five steps and row order of that section, including the two one-pair moves between the first two positions. The common positive row denominator is verified after translation by 3600. The five lines of **front32.json.gz** are $[r,Y]$, increasing in $r$, integer polynomials in ascending powers of $m$. Read the lower triangles by rows, reflect and pair by trace. The multipliers on the first five equations are unrestricted.

Check that the combination is identically zero by multiplying out over the integers after clearing denominators. For each remaining multiplier block $B$ let $D_i=\deg B_{ii}\ge0$, $D'=\max_iD_i$, $\delta_i=D'-D_i$. If all $\delta_i$ are even, translate the entries
$m^{(\delta_i+\delta_j)/2}B_{ij}(m)$ by $m=3600+x$.
Otherwise set $m=t^2$ and translate $t^{\delta_i+\delta_j}B_{ij}(t^2)$ by $t=60+x$. Verify degree at most $D'$ or $2D'$ respectively, with all coefficient matrices up to that degree positive definite. These are invertible diagonal congruences, so the checks prove strict positivity for the entire interval. In particular $t$ need not be an integer.

$$
\begin{array}{c|rrrrr}
 r&|Y|&\max\deg Y&\text{blocks}&\text{identities}&\text{sign matrices}\\\hline
 4&241&233&102&92&22721\\
 5&255&277&114&97&30712\\
 6&263&246&120&100&28618\\
 7&271&265&126&102&32730\\
 8&278&242&131&104&30893
\end{array}
$$

The row proofs in [T] give nonnegative terms, with the constant row contributing strictly positively. This contradicts the identity. Since a ratio larger than one could only be attained by a nonpaired triple, the largest ratio is one. The paired trial gives this at every cut. Thus every tested cut qualifies for the same argument, excluding all nonpaired maximizers at each. Every maximizing state supplies a last position via complementation, and the trial gives sufficiency.

# Reproduction

Use Python 3.10 or later with assertions, python-flint and preferably gmpy2. In the repository root leave **front32.json.gz** compressed and keep the earlier programs for imports.

~~~sh
python3 -B verifyfront32.py
python3 -B replayfront32.py
python3 -B checkfront32.py
python3 -B checkmodes32.py
~~~

The first uses **frontmoment32.py** for the rational recursion and **v32spec.py** for the rows. It checks every polynomial identity symbolically. The independent **replaymoment32.py** uses mass bounds with products from earlier steps, $S=10^{10}$ and purity intervals of width $1/125$ starting at $85/125=17/25$. The second program uses this calculation and checks signs after translating each monomial, eliminating from the opposite corner. It reconstructs 220275 coordinates using transfers and complementary cubics at $m=3600,\ldots,4040$ and $10000,40000,10^6,10^{10}$, independently of the symbolic calculation. These samples are not used to infer positivity between nodes.

The controls check paired examples, including with the strict nonpairing cap substituted, unsquared cap conditions, each possible count for the old cutoff at sample dimensions and 190 corruptions. The last program tests (3) on complex inputs by direct operations on determinants and checks the paired normalization separately. In discovery we first tested the stronger leading-mode estimate on a coarser grid. The high-purity recursion needed a finer division near the upper end of the spectrum. Fits for the polynomial multipliers used the earlier separate scalings for third and fourth self traces, and extra rescaling of scalar rows. The numerical fits are not part of the sign argument.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).
