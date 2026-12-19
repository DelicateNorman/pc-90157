---
title: "Occupation and partial sums of a pair mode: Yang's conjecture for 32 fermions from 102 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge51$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

Here we prove the missing boundary $m=51$; [F] gives $m\ge52$. With $17\le m\le27$ from [T], the gap for the all-cut assertion at 32 particles is now $28\le m\le50$. The general question is open.

We use [F]'s paired overlap bound to control partial sums of the canonical coefficients of a single two-body mode. On a state with sufficiently uniform one-body occupation, three different bounds on its leading eigenvalue follow by comparing two estimates of each partial sum. This replaces a spectral split by a split on one-body purity.

# Conditional eigenvalue bounds

Fix $m=51$. Let
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad \mu=16/m,\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/m,
 \quad d(h)=16-240/m-h/m^2 .
$$
Assume that in every orbital basis the absolute overlap of $Z$ with the unit paired form of half-degree 16 is at most $\eta=19/51$. For each of
$$
 (h,\gamma)=(835,0.55),\ (895,0.41),\ (940,0.30)
$$
we prove
$$
 \Delta\le\gamma\quad\Longrightarrow\quad \lambda_{\max}(D)<d(h). \tag{1}
$$
All decimals are exact. Assume the contrary with $\lambda=\lambda_{\max}(D)\ge d=d(h)>10$. Choose a unit eigenvector in canonical coordinates
$$
 g=\sum_{i=1}^m a_i P_i,\qquad P_i=e_{2i-1}\wedge e_{2i},\qquad
 a_1\ge\cdots\ge a_m\ge0,\qquad S_n=\sum_{i=1}^n a_i.
$$

## A coefficient and its occupation

Use $\iota$ for adjoint exterior multiplication. For one pair $P_i$ abbreviate $a=a_i$, $g=aP_i+v$ and write
$$
 Z=P_i X+S+Y,\qquad z=\|X\|^2,\qquad p=z+\|S\|^2/2 .
$$
Here $X,Y$ avoid both orbitals and $S$ has exactly one of them. Products denote wedges. Thus $p$ is the mean of the two orbital occupations. The eigenvector equation gives $\operatorname{Re}\langle X,\iota_g Z\rangle=\lambda a$. We adapt the direction estimate of [C] to one eigenvector, retaining this coordinate equation.

Put $\tau=1-2/(m-15)=17/18$. Then
$$
 \|v X\|^2\le (1-a^2)z+\tau\|\iota_v X\|^2 .
$$
Indeed the commutator of removal and creation by $v$ gives the right side with coefficient one instead of $\tau$ and subtracts the expectation of the summed one-body action of $R_1(v)$. On each determinant in $X$ this action counts the squared coefficients of $v$ twice on whole pairs and once on singles. In $\iota_v X$, each output has 28 particles among $m-1$ pairs. Thus at most $m-15$ pairs can be restored. Cauchy on each such sum gives $\|\iota_v X\|^2$ at most $(m-15)/2$ times the expectation just described.

As $\lambda a-az=\operatorname{Re}\langle vX,Y\rangle$ and $\|Y\|^2=1-2p+z\le1-p$, we have
$$
 (\lambda-p)^2 a^2\le(1-p)\|vX\|^2 .
$$
The parts of $\iota_g Z$ using both and neither distinguished orbital have squared norms $\|\iota_v X\|^2$ and at least $\lambda^2 a^2/p$, respectively, when $p>0$. This follows by testing the second part against $X$ of squared norm $z\le p$. Combining gives
$$
 a^2\left[\frac{(\lambda-p)^2}{1-p}+\frac{\tau\lambda^2}{p}+p\right]
 \le p+\tau\lambda \qquad(0<p<1).
$$
At $p=0,1$ we have $a=0$ by the coordinate equation and $\lambda>1$. Divide by $\lambda$. The bracket divided by $\lambda$ is increasing in $\lambda$, since its derivative is $(1-p/\lambda^2)/(1-p)+\tau/p>0$, and the other side decreases. Therefore
$$
 a_i^2\le f_d(p_i),\qquad
 f_d(p)=\frac{N(p)}{B(p)}
 =\frac{(p+\tau d)p(1-p)}
 {d^2[\tau+(1-\tau)p]-(2d-1)p^2} . \tag{2}
$$
The denominator is positive by concavity and its endpoint values. Here and below $p_i$ is the mean for pair $i$.

## First estimate of the sums

For $1\le n\le m$ write
$$
 P=\min\left\{\frac{16}{n},\ \mu+\frac1n\sqrt{\frac{\gamma n(m-n)}{2m}}\right\}.
$$
We also allow the root to be rounded upward. The mean of $p_1,\ldots,p_n$ is at most $P$. Indeed $\sum_i p_i=16$ and $\sum_i(p_i-\mu)^2\le\Delta/2$ by averaging the diagonal of $\rho$. Use Cauchy with the centered indicator of the first $n$ entries. The indices are ordered by the $a_i$, with no monotonicity assumption on the $p_i$.

When $P\le12/25$, verify $f_d'(P)>0$ and the tangent inequality
$$
 f_d(p)\le f_d(P)+f_d'(P)(p-P)\qquad(0\le p\le1).
$$
For the latter multiply the difference (right minus left) by $B(p)$. This gives a cubic or lower polynomial with a double zero at $P$, positive at both endpoints by exact substitution. The remaining factor has degree at most one and is positive throughout. By (2) and Cauchy,
$$
 S_n\le n\sqrt{f_d(P)}.
$$
When $P>12/25$ use $S_n\le n/\sqrt{4(d-1)}$ by the single-eigenvector bound of [B].

## Second estimate from the first $n$ pairs

Use this for $47\le n\le m$. Put
$$
 C_n=16-240/n,\quad
 r_n=\binom n{16}/\binom m{16},\qquad
 b_n=\begin{cases}1-30/n& n<m,\\1&n=m.\end{cases}
$$
Let $Q_n$ be the normalized sixteenth power of $\omega_n=\sum_{i=1}^n P_i$. Its squared overlap $q$ with $Z$ satisfies $r_n q\le\eta^2$: give the remaining pairs independent uniform phases in the full paired power and average the squared overlap. The term not using those pairs contributes $r_n q$ and all other surviving terms are nonnegative. For $n=m$ this just uses the hypothesis.

For removal by $\omega_n/\sqrt n$ the leading squared singular value on degree 32 is $C_n$, with unique leading input $Q_n$ up to phase. Every other squared singular value is at most $C_n-b_n$. To see this, separate the determinants on the outside orbitals. At outside count $w$ a primitive string with $l$ raises has primitive degree $32-w-2l$, and the squared lowering factor is
$$
 l(n-31+w+l)/n,\qquad 0\le l\le\lfloor(32-w)/2\rfloor
$$
by the pair commutator [C]. For $w=0$ the first two values in decreasing order are $C_n,C_n-1$. For $w\ge1$ the largest is at $w=2,l=15$, giving $15-210/n$. Indeed an odd $w$ is bounded by the next even one at the same $l$, and the maximum on even counts decreases as $w$ increases. At $n=m$ there is no outside sector.

Keeping the top eigenvector of $D$ in the test on $\omega_n$ yields
$$
 d S_n^2\le\langle\omega_n,D\omega_n\rangle
 \le n[C_n-b_n(1-q)]
 \le n[C_n-b_n(1-\eta^2/r_n)] . \tag{3}
$$
The gap is charged only on the mass off the leading line.

## Comparing the bounds

Take the smaller available upper bound at each $n$, then the minimum over indices at least $n$ since $S_n$ is nondecreasing. Write $U_n$ for these bounds, with $U_0=0$. Find nonnegative decreasing $v_i$ such that $\sum_{i\le n}v_i\ge U_n$. Set $a_{m+1}=0$. Then
$$
 1=\sum_i a_i^2=\sum_i(a_i-a_{i+1})S_i
 \le \sum_i a_i v_i\le\sqrt{\sum_i v_i^2}.
$$
Here are the values of $\sum_i v_i^2$ rounded upward to nine decimals in two calculations.
$$
\begin{array}{r|r|r|r}
 h&\gamma&\text{tangents}&\text{concavity}\\\hline
 835&0.55&0.998193642&0.998193642\\
 895&0.41&0.999053163&0.999053162\\
 940&0.30&0.998416382&0.998416382
\end{array}
$$
Each is strictly below one, proving (1). These finite computations use exact rationals and the following rules.

* For the first method replace each root $\sqrt{x}$ by $(1+\lfloor R\sqrt{x}\rfloor)/R$ with $R=10^{10}$, using $\sqrt{1/[4(d-1)]}$ for the crude bound. Use the tangent tests as above. Start with differences of $U_n$ and whenever two successive blocks have increasing average, merge them. Use the final block averages for $v_i$. Directly check their order, nonnegativity and every partial sum constraint.
* The replay uses $R=2^{42}$ and rounds the square roots for the mean occupation and first estimate after moving the exterior factors inside. It proves $f_d''<0$ instead: the numerator of $-f_d''$ over $B^3$ has degree at most five. Substitute $p=u/(1+u)$ and multiply by $(1+u)^5$. Interpolate at $u=0,\ldots,5$ and verify positive coefficients. Check $f_d'(12/25)>0$ as well. It enumerates all primitive factors in (3). Starting with $V_0=0$ take $v_{i+1}=\max_{n>i}(U_n-V_i)/(n-i)$ and $V_{i+1}=V_i+v_{i+1}$, again checking the required inequalities.

# Full comparison at $m=51$

As in [S,F], take half-degrees $j=(r,16-r,m-16)$ and the maximal squared volume $F$ over triples of unit inputs $A_i$ of these half-degrees. For fixed $A_2$ the maximum over $A_0,A_1$ is the top squared singular value for $Z=*A_2$ with signed conjugate complementation. Write $f$ for the paired trial, the right side of the theorem. A paired $Z$ gives largest value exactly $f$ [S].

Use transposition and the known two-, four- and six-particle results cited in [T]. Take any $4\le r\le8$ maximizing $F/f$ among these five cuts. If some nonpaired $Z$ maximizes there, keep it fixed. At $r=8$ choose equal first inputs by symmetric bilinear polarization as in [S]. This still gives an unrestricted maximizing triple for the same $Z$.

At the middle cut, [F, (1)] applies with $k=8$ and $51\ge6k$. Thus the respective absolute paired overlaps are bounded by $35/51,35/51,19/51$ in every orbital basis. By complementing the last input, $Z$ satisfies the hypothesis on the overlap in (1). At the other cuts use the sum-of-overlaps argument of [A] as in [T]. Use [A]'s tests I, II, III to check the initial caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. In particular $D=D_2$.

Write $d_0$ for the initial cap on $D$. Use the following cases and **final** caps $d$ on $D$, with shared endpoints included. Here $x$ is the spectral cutoff.
$$
 \begin{array}{c|c|c|c|c}
 r&\text{case}&\Delta&d&x\\\hline
 4,5,6,7&-&\text{all}&d_0&4.9\\
 8&\mathrm A&[0.55,\infty)&d_0&5\\
 8&\mathrm B&[0.41,0.55]&d(835)&5\\
 8&\mathrm C&[0.30,0.41]&d(895)&5\\
 8&\mathrm D&[0,0.30]&d(940)&5
 \end{array}
$$
The last three caps follow from (1). A positive lower endpoint $\alpha$ gives the additional scalar
$$
 \operatorname{Tr}R_1(Z)^2-512/51-\alpha\ge0 . \tag{4}
$$
No purity restriction is imposed on the triples attaining the other cuts.

Take the finite rows of [T] with the middle-cut equality of [S], in the order in [S]. Specifically $T_{16}(0,1)-1=0$ immediately follows $F-f$ and $1$ at $r=8$. Comparisons between short positions are justified by maximality of the ratio (or solved cuts). A transfer of $l>0$ pairs to the last position leaves a short sum $16-l\le15$ covered by [C]. Use the self-product bound on input 0 only for $r<8$. Keep the move factors and use the final $d$ in the matrix rows involving the cap on $D$. Check the excess test at each $d,x$ in [T, Excess at degree 32], including positivity of the count polynomial coefficients in powers of $s-2$. This gives
$$
 \sum_i(\lambda_i(D)-x)_+\le d-x,
$$
so at $p=240/[m(m-1)]$ the spectral row
$$
 (d-p)^2(d-x)-\operatorname{Tr}[(D-pI)^2(D-xI)]
$$
is nonnegative since $0<p<x<d$. Append (4) **after** this row exactly in A, B, C.

# Data and verification

Read **major32.jsonl.gz** as lines $[b,r,m,e,V,W,D',J,Y']$. First take $r=4,5,6,7$ with dash label $b$, then $r=8$ in order A through D. Use $x=e/10$.

* At $r<8$, $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ as in [S]. At $r=8$, use $V=(0,35,35,19)$ with denominator 51 and unused first entry. The pairs $W$ give numerators and denominators of the **initial** bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order.
* Take integer multipliers from $Y'$, multiplying the entries outside the zero-based index set $J$ by $D'>0$. The first five multiply equations and are unrestricted. Read lower triangles by rows, reflect and pair by trace, with off-diagonals counted twice. Check positive definiteness by integer elimination (including positivity on scalar rows), then exact cancellation of every coefficient including the constant.

Counts per record:
$$
 \begin{array}{c|c|r|r|r|r}
 r&\text{case}&|Y'|&\text{blocks}&\text{pivots}&\text{coordinates}\\\hline
 4&-&807&212&374&108\\
 5&-&813&216&378&110\\
 6&-&819&220&382&112\\
 7&-&825&224&386&114\\
 8&\text{A, B, C (each)}&832&229&391&116\\
 8&\mathrm D&831&228&390&116
 \end{array}
$$
In total there are 6591 multipliers, 1787 positive definite blocks, 3083 positive pivots and 908 zero coordinates. The search used numerical semidefinite optimization with rational correction; only exact checks are needed to use these certificates.

The identities are impossible for a nonpaired maximum since the scalar $1$ contributes strictly positively and the other contributions are zero or nonnegative. A maximal ratio greater than one would require a nonpaired maximizing $Z$. Hence the largest ratio equals one; all five ratios equal one by the trial. Now each cut can be selected, which also proves the equality assertion.

## Reproduction and controls

Use Python 3.10+ with assertions enabled. Keep earlier scripts beside the new files for imports and keep the data compressed. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifymajor32.py
python3 -B replaymajor32.py
python3 -B checkmajor32.py
~~~

The first verifier uses **majorbound32.py** and raw trace coordinates. The second uses **replaymajorbound32.py**, transfer weights and complementary cubic coordinates, with opposite elimination pivots. For (4) the transfer expression for the one-body purity is the sum of the self weights on $Z$ times $i-(32-i)^2$ at even indices $i$ from 0 to 32 [T].

The controls include 6588 paired entries using ordinary caps and omitting the three conditional rows (4), 224 determinant move checks, 68 high-precision cap differences, 170 rejections and ten complex examples for the local argument with singles. To test both sides of the three purity thresholds, superpose the paired state and a determinant with 32 singles. There are no one-body cross terms. With determinant probability $u$, $\Delta=32(1-\mu)u^2$. Test $u^2$ at each threshold divided by $32(1-\mu)$ and at changes of $\pm10^{-12}$, including both cases at equality. These are tests of interval membership, not examples of nonpaired maxima.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [B] [Bound on the coefficients of a two-body mode](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/close56.pdf).

* [S] [Polarization and the finite certificates at 108 and 110 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/same32.pdf).

* [F] [Paired overlap on two frames and the threshold of 104 orbitals](https://github.com/DelicateNorman/pc-90157/blob/75f8df4a4c4ce7e90dc836559ec8fa8e7e7761fc/frame32.pdf).
