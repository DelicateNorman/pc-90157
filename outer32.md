---
title: "A two-particle projection outside the active orbitals: Yang pairing for 32 fermions from 100 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge50$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $m=50$ here, since [M] gives $m\ge51$. With $17\le m\le27$ from [T], the gap for the all-cut assertion at 32 particles is now $28\le m\le49$. The general question is open.

Our new step sharpens the partial-sum estimate of [M]. In a projection onto a paired power on the first $n$ pairs, we also retain a two-form on the remaining orbitals. This improves the estimate when only a few pairs are omitted.

# Conditional eigenvalue bounds

Fix $m=50$. Let
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad \mu=16/m,\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/m,
 \quad d(h)=16-240/m-h/m^2 .
$$
Assume that in every orbital basis the absolute overlap of $Z$ with the unit paired form of half-degree 16 is at most $\eta=18/50$. For each of
$$
 (h,\gamma)=(910,0.700),\ (990,0.520),\ (1060,0.405),\ (1100,0.330),\ (1140,0.245)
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

## The local estimate

The coefficient estimate [M, (2)] uses only $\lambda\ge d>1$, $m>17$ and the degree. Use it here with $\tau=1-2/(m-15)=33/35$ and $p_i$ the mean occupation of the two orbitals in $P_i$:
$$
 a_i^2\le f_d(p_i),\qquad
 f_d(p)=\frac{(p+\tau d)p(1-p)}
 {d^2[\tau+(1-\tau)p]-(2d-1)p^2} . \tag{2}
$$
Write $B(p)$ for the denominator, positive on $[0,1]$ by concavity and the endpoint values. For $g=a_iP_i+v$ and $Z=P_i X+S+Y$ split by both, one or neither occupied, the term $\|\iota_v X\|^2$ in the creation estimate has coefficient $\tau$. Restoring a pair to a 28-particle determinant among $m-1$ pairs allows at most $m-15$ choices. The eigenvector equation still gives $\operatorname{Re}\langle X,\iota_g Z\rangle=\lambda a_i$, so the derivation of [M] applies.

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

## Retaining the outside two-form

Let $46\le n\le50$ and $b=m-n$. Take $\omega_n=\sum_{i\le n}P_i$ on the active orbitals and write $Q_j$ for its normalized $j$-th power. Split $Z$ by the number $w$ of particles outside these orbitals. In the sector with $w=2i$ let $Y_i$ be the outside form obtained by projection onto the line of $Q_{16-i}$ in the active space. Put
$$
 y_i=\|Y_i\|^2,\qquad r_i=\binom n{16-i}\bigg/\binom m{16},\qquad
 I_b=\{0,1,b\}\cap\{0,\ldots,b\} .
$$
We have
$$
 \sum_{i\in I_b} r_i y_i\le\eta^2 . \tag{3}
$$
The set convention matters: in particular when $b=1$, the two-form and the top outside degree coincide.

To prove (3), keep the active basis but when $b>0$ choose **a new outside basis** putting $Y_1$ in canonical pair form [Q]. If it is zero any basis works. In that basis let the new pairs be $P'_j$, $1\le j\le b$. Give them independent random signs $\epsilon_j$. The full normalized sixteenth power with these pairs is
$$
 \sum_{J\subseteq\{1,\ldots,b\}}\sqrt{r_{|J|}}
  \left(\prod_{j\in J}\epsilon_j\right)
  Q_{16-|J|}\wedge\bigwedge_{j\in J} P'_j .
$$
The squared absolute overlap with $Z$ is at most $\eta^2$ for **each** choice of signs, since changing a pair sign is an orbital unitary. Average to eliminate the mixed terms. At $i=0,b$ the entire outside space in that sector is one-dimensional; at $i=1$ the pair determinants capture the entire squared norm of $Y_1$ by the choice of basis. Retain just those terms. This proves (3), a single-state application of the projection method in [C, A common diagonal for all prefixes]. No rotation of the active pairs was used.

For $\iota_{\omega_n/\sqrt n}$, use the orthogonal primitive strings in each outside sector [C,M]. With $w$ outside and $l$ raises the primitive degree is $32-w-2l$, so the squared lowering factor and the cost in (3) are
$$
 G(w,l)=\frac{l(n-31+w+l)}n,\qquad
 L(w,l)=
 \begin{cases}
 r_i & w=2i,\ i\in I_b,\ l=16-i,\\
 0 & \text{otherwise}.
 \end{cases}
$$
Indeed (3) counts precisely the indicated active paired components. The squared masses over all components sum to one. For each $n$ choose the following nonnegative $t_n$:
$$
 \begin{array}{c|ccccc}
 n&46&47&48&49&50\\\hline
 t_n&3.35&2.23&1.50&1.02&1
 \end{array}
$$
Test $D$ on the **original** $\omega_n$. Its inner product with the original $g$ in modulus is $S_n$. Retain the leading mode for the lower bound, then use (3) for the upper bound:
$$
 d S_n^2\le\langle\omega_n,D\omega_n\rangle
 \le n\left[t_n\eta^2+\max_{w,l}\{G(w,l)-t_n L(w,l)\}\right] . \tag{4}
$$
Use $0\le w\le2b$, $0\le l\le\lfloor(32-w)/2\rfloor$. In particular the outside basis used in deriving (3) does not need to be canonical for $g$.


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
 910&0.700&0.997572232&0.997572231\\
 990&0.520&0.997366291&0.997366291\\
 1060&0.405&0.997975880&0.997975879\\
 1100&0.330&0.998293676&0.998293675\\
 1140&0.245&0.998622284&0.998622283
\end{array}
$$
Each is strictly below one, proving (1). These finite computations use exact rationals and the following rules.

* For the first method replace each root $\sqrt{x}$ by $(1+\lfloor R\sqrt{x}\rfloor)/R$ with $R=10^{10}$, using $\sqrt{1/[4(d-1)]}$ for the crude bound. Use the tangent tests as above. Start with differences of $U_n$ and whenever two successive blocks have increasing average, merge them. Use the final block averages for $v_i$. Directly check their order, nonnegativity and every partial sum constraint.
* The replay uses $R=2^{42}$ and rounds the square roots for the mean occupation and first estimate after moving the exterior factors inside. It proves $f_d''<0$ instead: the numerator of $-f_d''$ over $B^3$ has degree at most five. Substitute $p=u/(1+u)$ and multiply by $(1+u)^5$. Interpolate at $u=0,\ldots,5$ and verify positive coefficients. Check $f_d'(12/25)>0$ as well. For (4) it uses the largest and second largest values at even outside count $2i$, namely $a(n+1-a)/n$ and one less with $a=16-i$. At odd count $2i+1$ it uses $(a-1)(n+1-a)/n$. These suffice since $G$ increases in $l$ and only the even maximum can be charged. It evaluates $r_i$ by the ratio of falling factorials $(16)_i(34)_{b-i}/(50)_b$. Starting with $V_0=0$ take $v_{i+1}=\max_{n>i}(U_n-V_i)/(n-i)$ and $V_{i+1}=V_i+v_{i+1}$, again checking the required inequalities.

# Full comparison at $m=50$

As in [S,F], take half-degrees $j=(r,16-r,m-16)$ and the maximal squared volume $F$ over triples of unit inputs $A_i$ of these half-degrees. For fixed $A_2$ the maximum over $A_0,A_1$ is the top squared singular value for $Z=*A_2$ with signed conjugate complementation. Write $f$ for the paired trial, the right side of the theorem. A paired $Z$ gives largest value exactly $f$ [S].

Use transposition and the known two-, four- and six-particle results cited in [T]. Take any $4\le r\le8$ maximizing $F/f$ among these five cuts. If some nonpaired $Z$ maximizes there, keep it fixed. At $r=8$ choose equal first inputs by symmetric bilinear polarization as in [S]. This still gives an unrestricted maximizing triple for the same $Z$.

At the middle cut, [F, (1)] applies with $k=8$ and $50\ge6k$. Thus the respective absolute paired overlaps are bounded by $34/50,34/50,18/50$ in every orbital basis. By complementing the last input, $Z$ satisfies the hypothesis on the overlap in (1). At the other cuts use the sum-of-overlaps argument of [A] as in [T]. Use [A]'s tests I, II, III to check the initial caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. In particular $D=D_2$.

Write $d_0$ for the initial cap on $D$. Use the following cases and **final** caps $d$ on $D$, with shared endpoints included. Here $x$ is the spectral cutoff.
$$
 \begin{array}{c|c|c|c|c}
 r&\text{case}&\Delta&d&x\\\hline
 4,5,6,7&-&\text{all}&d_0&4.9\\
 8&\mathrm A&[0.700,\infty)&d_0&5\\
 8&\mathrm B&[0.520,0.700]&d(910)&5\\
 8&\mathrm C&[0.405,0.520]&d(990)&5\\
 8&\mathrm D&[0.330,0.405]&d(1060)&5.1\\
 8&\mathrm E&[0.245,0.330]&d(1100)&5.1\\
 8&\mathrm F&[0,0.245]&d(1140)&5.1
 \end{array}
$$
The last five caps follow from (1). A positive lower endpoint $\alpha$ gives the additional scalar
$$
 \operatorname{Tr}R_1(Z)^2-512/50-\alpha\ge0 . \tag{5}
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
is nonnegative since $0<p<x<d$. Append (5) **after** this row exactly in A through E.

# Data and verification

Read **outer32.jsonl.gz** as lines $[b,r,m,e,V,W,D',J,Y']$. First take $r=4,5,6,7$ with dash label $b$, then $r=8$ in order A through F. Use $x=e/10$.

* At $r<8$, $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ as in [S]. At $r=8$, use $V=(0,34,34,18)$ with denominator 50 and unused first entry. The pairs $W$ give numerators and denominators of the **initial** bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order.
* Take integer multipliers from $Y'$, multiplying the entries outside the zero-based index set $J$ by $D'>0$. The first five multiply equations and are unrestricted. Read lower triangles by rows, reflect and pair by trace, with off-diagonals counted twice. Check positive definiteness by integer elimination (including positivity on scalar rows), then exact cancellation of every coefficient including the constant.

Counts per record:
$$
 \begin{array}{c|c|r|r|r|r}
 r&\text{case}&|Y'|&\text{blocks}&\text{pivots}&\text{coordinates}\\\hline
 4&-&807&212&374&108\\
 5&-&813&216&378&110\\
 6&-&819&220&382&112\\
 7&-&825&224&386&114\\
 8&\text{A through E (each)}&832&229&391&116\\
 8&\mathrm F&831&228&390&116
 \end{array}
$$
In total there are 8255 multipliers, 2245 positive definite blocks, 3865 positive pivots and 1140 zero coordinates. The search used numerical semidefinite optimization with rational correction; only exact checks are needed to use these certificates.

The identities are impossible for a nonpaired maximum since the scalar $1$ contributes strictly positively and the other contributions are zero or nonnegative. A maximal ratio greater than one would require a nonpaired maximizing $Z$. Hence the largest ratio equals one; all five ratios equal one by the trial. Now each cut can be selected, which also proves the equality assertion.

## Reproduction and controls

Use Python 3.10+ with assertions enabled. Keep earlier scripts beside the new files for imports and keep the data compressed. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifyouter32.py
python3 -B replayouter32.py
python3 -B checkouter32.py
~~~

The first verifier uses **outerbound32.py** and raw trace coordinates. The second uses **replayouterbound32.py**, transfer weights and complementary cubic coordinates, with opposite elimination pivots. For (5) the transfer expression for the one-body purity is the sum of the self weights on $Z$ times $i-(32-i)^2$ at even indices $i$ from 0 to 32 [T].

The controls include 8250 paired entries using ordinary caps and omitting the five conditional rows (5), 280 determinant move checks, 80 high-precision cap differences, 218 rejections and ten complex examples for the local argument with singles. To test both sides of the five purity thresholds, superpose the paired state and a determinant with 32 singles. There are no one-body cross terms. With determinant probability $u$, $\Delta=32(1-\mu)u^2$. Test $u^2$ at each threshold divided by $32(1-\mu)$ and at changes of $\pm10^{-12}$, including both cases at equality. These are tests of interval membership, not examples of nonpaired maxima.

There are also 31 sign patterns in the checks of (3), using all $b=0,\ldots,4$ and explicit complex integer coefficients on the outside pair determinants. For $b=0,1$ counting a coincident degree twice would violate the averaged inequality in the examples.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [B] [Bound on the coefficients of a two-body mode](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/close56.pdf).

* [S] [Polarization and the finite certificates at 108 and 110 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/same32.pdf).

* [F] [Paired overlap on two frames and the threshold of 104 orbitals](https://github.com/DelicateNorman/pc-90157/blob/75f8df4a4c4ce7e90dc836559ec8fa8e7e7761fc/frame32.pdf).

* [M] [Local occupation and partial sums at 102 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2683f3ac4e2580cc5a5c2c89a564aaeb380293c9/major32.pdf).
