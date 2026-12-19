---
title: "Two weights for the leading pair mode: Yang pairing for 32 fermions from 98 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge49$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $m=49$ here. Together with [O] for $m\ge50$ and [T] for $17\le m\le27$, this leaves $28\le m\le48$ for the all-cut assertion at 32 particles. The general question is open.

In the last few partial sums of an eigenvector, the estimate in [O] based on the first $n$ pairs alone loses too much. We test on the sum of those pairs plus a smaller multiple of all remaining pairs. Two distinct overlap estimates then enter the same quadratic form. The resulting bounds on partial sums depend on the **total** coefficient sum. We keep this parameter through the comparison.

# Conditional estimates

Fix $m=49$ and write
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad \mu=16/m,\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/m,
 \quad d(h)=16-240/m-h/m^2.
$$
Suppose the absolute overlap of $Z$ with the normalized sixteenth pairing power is at most $\eta$ in every orbital basis. We will prove
$$
 \Delta\le\gamma\quad\Longrightarrow\quad\lambda_{\max}(D)<d(h) \tag{1}
$$
for the following parameters (decimals exact):

* $\eta=0.606151630$, $(h,\gamma)=(500,0.300)$;
* $\eta=17/49$, the nine pairs $(h,\gamma)$ in the comparison table below.

Assume to the contrary that $\Delta\le\gamma$ and $\lambda=\lambda_{\max}(D)\ge d=d(h)>10$. Take a unit eigenvector in canonical form [Q]:
$$
 g=\sum_{i=1}^m a_i P_i,\qquad P_i=e_{2i-1}\wedge e_{2i},\qquad
 a_1\ge\cdots\ge a_m\ge0,\qquad S_n=\sum_{i\le n}a_i,\quad T=S_m.
$$
Let $p_i$ be the mean of the two orbital occupations in pair $i$. Then
$$
 \sum_i p_i=16,\qquad \sum_i(p_i-\mu)^2\le\Delta/2,\qquad
 T^2\le L=\frac{544-49(1-\eta^2)}d . \tag{2}
$$
The second inequality follows by using just the diagonal of $\rho-\mu I$ and averaging each pair. For the third, test $D$ on $\omega=\sum P_i$. Retaining $g$ gives at least $dT^2$. Removal by $\omega$ has top squared singular value $16(m-15)=544$ on degree 32, on the paired line, and next value $15(m-16)=495$ by the primitive strings [A,C]. This proves (2).

## The case $h=500$

Put $x=\sum a_i p_i$ and $z=\sum a_i^2 p_i$. By [A, Caps at order two, test III before the last substitution], applied to removal on $Z$,
$$
 d\le16-15z,\qquad d\le Tx-x^2+z .
$$
These are the occupied-weight inequalities on the complement of the last input, with singles counted by halves. By centered Cauchy,
$$
 x\le \mu T+\sqrt{0.15(1-T^2/49)}.
$$
This increases up to $\sqrt L$ since $L/49<256/(256+49\cdot0.15)$. At that endpoint the bound is below $2.32$. But $2.32<\sqrt L/2$ and
$$
 2.32\sqrt L-2.32^2+(16-d)/15<d,
$$
a contradiction. The first verifier rounds roots up as below. Independently, use $T\le s=6.86232$, $t=0.085$ and $V=0.185$ in
$x\le\mu T+[t+V(1-T^2/49)/t]/2$ by the arithmetic-geometric mean inequality. This increases up to $s$, giving $x<2.326<s/2$ and $2.326(s-2.326)<16(d-1)/15$.

## Initial bounds for the other nine cases

Take $\eta=17/49$. For $1\le n<49$ use [M, (2)] and [O, First estimate of the sums] with the dimension changed. Explicitly, with $\tau=1-2/(m-15)=16/17$,
$$
 a_i^2\le f_d(p_i),\qquad
 f_d(p)=\frac{(p+\tau d)p(1-p)}
 {d^2[\tau+(1-\tau)p]-(2d-1)p^2}.
$$
The proof uses $m-15$ possible ways at most to restore a pair to a 28-particle determinant among $m-1$ pairs, and the eigenvector equation. By (2) and Cauchy on a centered indicator, the mean of the first $n$ occupations is bounded by
$$
 P=\min\left\{\frac{16}n,\ \mu+\frac1n\sqrt{\frac{\gamma n(m-n)}{2m}}\right\}.
$$
For $P\le12/25$ use $S_n\le n\sqrt{f_d(P)}$. Indeed the tangent has positive slope there and majorizes $f_d$ on $[0,1]$, so average and apply Cauchy. For $P>12/25$ use $S_n\le n/\sqrt{4(d-1)}$ from [B]. No ordering of the $p_i$ is assumed.


# Testing two weights at once

Take $b=m-n$ from 2 to 8 and write $\omega_n=\sum_{i\le n} P_i$, $\omega'_b=\sum_{i>n}P_i$. We use the 19 rows $[b,i,A,B,W]$ in **price49.json**. Set
$$
 y=i/20,\quad \alpha=A/1000,\quad \beta=B/1000,\quad U=W/10^6 .
$$
All have $0<y<1$ and $\alpha,\beta\ge0$. Write $K$ for the positive operator on degree 32 obtained by removing $\omega_n+y\omega'_b$ and then multiplying by it. We claim
$$
 d\big[(1-y)S_n+yT\big]^2
 \le\langle Z,KZ\rangle\le U . \tag{3}
$$
The lower bound again retains $g$ when testing $D$.

## Two projections

Write $N=\binom{49}{16}$ and let $\Pi$ project onto the normalized full pairing power in the **original** basis of $g$. Define a positive operator $E$ as follows. On outside degree $2l$ for $l\in\{0,1,b\}$ take the orthogonal projection onto the active paired line of half-degree $16-l$, tensored with the identity on the entire outside degree, and multiply by $\binom n{16-l}/N$. Use zero on all other sectors. Then
$$
 \langle Z,EZ\rangle\le\eta^2,\qquad \langle Z,\Pi Z\rangle\le\eta^2.
$$
The first is [O, (3)] with the same proof for $b\le8$. In detail, project the outside-degree-two sector of $Z$ onto the active paired line. In the outside space choose new pairs putting the resulting two-form in canonical coordinates. Change their signs independently in the full normalized pairing power. For each sign choice the squared absolute overlap is at most $\eta^2$. Averaging eliminates mixed terms between distinct outside pair subsets. Each subset of size $l$ contributes the squared projection onto the active paired line and that outside determinant times $\binom n{16-l}/N$. This captures all of the projected two-form by construction, and the endpoint outside degrees are one-dimensional. Dropping the other terms gives the bound. Since $E$ uses the identity on those outside degrees, it is unchanged by this change of basis. The second bound is direct. We need no common optimizing basis for the two estimates.

We verify
$$
 H=\big[U-(\alpha+\beta)\eta^2\big]I-K+\alpha E+\beta\Pi\succ0 . \tag{4}
$$
Testing on $Z$ now proves (3).

## Exact finite test for (4)

Use orthogonal primitive strings separately on the $n$ and $b$ pairs **in the original basis**. For $q$ pairs let $L_q$ multiply by the sum of those pairs. The commutator $[L_q^*,L_q]$ acts on degree $w$ by $q-w$. From a unit primitive vector $X$ of degree $u$ (killed by $L_q^*$), the vectors $L_q^j X/j!$ have squared norms $\binom{q-u}j$ and for $j>0$ lower to their predecessors with factor $q-u-j+1$. This follows by commuting once for each raise. Orthogonality follows by lowering, and the strings span by splitting each degree into the kernel of lowering and the image of raising. Nonzero primitive vectors require $u\le q$ by the commutator. Thus singles and arbitrary nonpaired components are included.

For active and outside primitive degrees $u,v$, enumerate
$$
 0\le u\le32,\quad 0\le v\le b,\quad
 u+v\le32,\quad u+v\ \text{even},\qquad R=(32-u-v)/2 .
$$
Use $R-j$ active raises and $j$ outside raises, $0\le j\le\min(R,b-v)$. All these active indices fit since $n\ge41$ and $u+R\le32$. In orthonormal coordinates set
$$
 s_j^2=(R-j)(n-u-R+j+1),\qquad t_j^2=j(b-v-j+1),
 \qquad M_j=\binom{n-u}{R-j}\binom{b-v}j .
$$
For each choice of the two primitive vectors the block is the same. The nonnegative lowering coefficients give
$$
 K_{jj}=s_j^2+y^2 t_j^2,\qquad K_{j,j+1}=K_{j+1,j}=y s_j t_{j+1},
$$
all other entries zero: only neighboring inputs lower to a common index, and the two operations have even degree. The diagonal $E$ has entry $\binom n{R-j}/N$ when $u=0$ and $2j+v\in\{0,2,2b\}$, zero otherwise. Only $u=v=0$ sees $\Pi$, with entries $\sqrt{M_jM_k}/N$ by the binomial expansion. These operators preserve each block.

Apply congruence by $\operatorname{diag}\sqrt{M_j}$. The off-diagonal of $K$ becomes $y M_j(R-j)(b-v-j)$ and the nonzero block of $\Pi$ has entries $M_jM_k/N$. Multiply by $10^6\cdot49^2 N$ and check all pivots by fraction-free elimination. The second verifier instead builds the Gram matrix of removal on divided powers. The $j$-th input lowers to index $j$ if $R>j$ with coefficient $n-u-R+j+1$, and to $j-1$ if $j>0$ with coefficient $y(b-v-j+1)$. The output at index $k$ has squared basis norm $\binom{n-u}{R-1-k}\binom{b-v}k$. Use rational elimination from the opposite end. Both tests give 1602 blocks with 5026 strictly positive pivots, without counting primitive multiplicities.


# Comparing the partial sums on an interval

By (2), $0\le T\le\sqrt L$. For each $1\le n<49$ take the horizontal upper bound from the initial estimate and, for each matching row of (3), the line
$$
 S_n\le\frac{\sqrt{U/d}-yT}{1-y}.
$$
Take also $S_0=0$, $S_{49}=T$. At each $n$ let $U_n(T)$ be the minimum of the bounds at indices **at least** $n$; this is valid because the sums increase. We construct nonnegative decreasing $v_i$ whose partial sums dominate $U_n(T)$, with squared norm strictly below one. This is impossible, since with $a_{50}=0$,
$$
 1=\sum_{i=1}^{49}(a_i-a_{i+1})S_i\le\sum_{i=1}^{49}a_i v_i
 \le\sqrt{\sum_{i=1}^{49}v_i^2}.
$$
The following table gives upper bounds on $\sum v_i^2$, rounded up to nine decimals. All calculations after choosing the data use rational arithmetic.

$$
\begin{array}{r|r|r|r|r|r}
 h&\gamma&\text{points}&\text{interpolation}&\text{cells}&\text{interval bound}\\\hline
 950&0.850&279&0.995047788&8&0.999852191\\
 1080&0.650&279&0.997304972&9&0.999695280\\
 1150&0.520&278&0.998418944&12&0.999824142\\
 1180&0.465&277&0.998928063&14&0.999944470\\
 1210&0.415&277&0.999587256&22&0.999961543\\
 1225&0.370&277&0.999743643&28&0.999978530\\
 1240&0.320&277&0.999876248&39&0.999988293\\
 1250&0.270&277&0.999966535&65&0.999989604\\
 1260&0.200&277&0.999736832&18&0.999966708
\end{array}
$$

For precision $D_0$ replace each root $\sqrt x$ by $(1+\lfloor D_0\sqrt x\rfloor)/D_0$, including the upper endpoint for $T$. For the crude estimate round $\sqrt{1/[4(d-1)]}$ up. In each calculation the positive denominator of $f_d$ follows by concavity and endpoint values.

**Interpolation.** Use $D_0=10^{10}$. Check the tangent slope at each applicable $P$. Multiplying the tangent difference by the denominator gives a polynomial of degree at most three with a double root at $P$ and positive values at 0 and 1, verified directly. Hence it is nonnegative on the entire interval. For $T$ use both endpoints and **all** intersections of nonparallel lines in range, including different indices, horizontal bounds and the line $T$ itself. On every consecutive span all $U_n$ are affine. At each point start with differences of the $U_n$ and merge successive blocks with increasing averages until none remain. Repeat each average over its block. Check order, nonnegativity and all prefix inequalities. Linearly interpolating these vectors preserves the required inequalities, and convexity bounds the squared norm by the larger endpoint value.

**Independent interval test.** Use $D_0=2^{42}$ and move the factors $1/n$ in $P$ and $n$ in the initial estimate inside the respective roots. As in [O], verify $f_d'(12/25)>0$ and strict concavity on $[0,1]$: the numerator of $-f_d''$ over the cubed denominator has degree at most five; substitute $p=u/(1+u)$, multiply by $(1+u)^5$ and interpolate at $0,\ldots,5$, obtaining positive coefficients. On a closed cell $[a,b]$ use the decreasing lines at $a$ (round up to the grid) and bound the total by $b$. After taking the suffix minima, start at index zero and repeatedly take the largest secant slope to a later point, reaching the furthest maximizing point. Check the resulting slopes and all intermediate sums. Accept the cell if the squared norm is below $0.99999$; otherwise split at the midpoint rounded down to the grid, including this point on both sides. The finite cell counts above certify termination. This finishes (1).

# Full comparison at $m=49$

As in [S,F], take half-degrees $j=(r,16-r,m-16)$ and the maximal squared volume $F$ over triples of unit inputs $A_i$ of these half-degrees. For fixed $A_2$ the maximum over $A_0,A_1$ is the top squared singular value for $Z=*A_2$ with signed conjugate complementation. Write $f$ for the paired trial, the right side of the theorem. A paired $Z$ gives largest value exactly $f$ [S].

Use transposition and the known two-, four- and six-particle results cited in [T]. Take any $4\le r\le8$ maximizing $F/f$ among these five cuts. If some nonpaired $Z$ maximizes there, keep it fixed. At $r=8$ choose equal first inputs by symmetric bilinear polarization as in [S]. This still gives an unrestricted maximizing triple for the same $Z$.

At the middle cut, [F, (1)] applies with $k=8$ and $49\ge6k$. Thus the respective absolute paired overlaps are bounded by $33/49,33/49,17/49$ in every orbital basis. By complementing the last input, $Z$ satisfies the hypothesis on the overlap in (1). At the other cuts use the sum-of-overlaps argument of [A] as in [T]; in particular at $r=7$ the bound $0.606151630$ holds on the last overlap, also for $Z$ by complementation. Use [A]'s tests I, II, III to check the initial caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. In particular $D=D_2$.

Write $d_0$ for the initial cap on $D$. Use the following cases and **final** caps $d$ on $D$, with shared endpoints included. Here $x$ is the spectral cutoff.
$$
 \begin{array}{c|c|c|c|c}
 r&\text{case}&\Delta&d&x\\\hline
 4,5,6&-&\text{all}&d_0&4.9\\
 7&\mathrm P&[0.300,\infty)&d_0&4.9\\
 7&\mathrm Q&[0,0.300]&d(500)&4.9\\
 8&\mathrm A&[0.850,\infty)&d_0&5\\
 8&\mathrm B&[0.650,0.850]&d(950)&5\\
 8&\mathrm C&[0.520,0.650]&d(1080)&5.1\\
 8&\mathrm D&[0.465,0.520]&d(1150)&5.1\\
 8&\mathrm E&[0.415,0.465]&d(1180)&5.1\\
 8&\mathrm F&[0.370,0.415]&d(1210)&5.1\\
 8&\mathrm G&[0.320,0.370]&d(1225)&5.1\\
 8&\mathrm H&[0.270,0.320]&d(1240)&5.1\\
 8&\mathrm I&[0.200,0.270]&d(1250)&5.1\\
 8&\mathrm J&[0,0.200]&d(1260)&5.1
 \end{array}
$$
The caps in Q and B through J follow from (1). A positive lower endpoint $\alpha$ gives the additional scalar
$$
 \operatorname{Tr}R_1(Z)^2-512/49-\alpha\ge0 . \tag{5}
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
is nonnegative since $0<p<x<d$. Append (5) **after** this row exactly in P and A through I.

# Data and verification

Read **blend32.jsonl.gz** as lines $[b,r,m,e,V,W,D',J,Y']$. First take $r=4,5,6$ with dash label $b$, then $r=7$ in order P, Q and $r=8$ in order A through J. Use $x=e/10$.

* At $r<8$, $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ as in [S]. At $r=8$, use $V=(0,33,33,17)$ with denominator 49 and unused first entry. The pairs $W$ give numerators and denominators of the **initial** bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order.
* Take integer multipliers from $Y'$, multiplying the entries outside the zero-based index set $J$ by $D'>0$. The first five multiply equations and are unrestricted. Read lower triangles by rows, reflect and pair by trace, with off-diagonals counted twice. Check positive definiteness by integer elimination (including positivity on scalar rows), then exact cancellation of every coefficient including the constant.


Counts per record:
$$
 \begin{array}{c|c|r|r|r|r}
 r&\text{case}&|Y'|&\text{blocks}&\text{pivots}&\text{coordinates}\\\hline
 4&-&807&212&374&108\\
 5&-&813&216&378&110\\
 6&-&819&220&382&112\\
 7&\mathrm P&826&225&387&114\\
 7&\mathrm Q&825&224&386&114\\
 8&\text{A through I (each)}&832&229&391&116\\
 8&\mathrm J&831&228&390&116
 \end{array}
$$
In total there are 12409 multipliers, 3386 positive definite blocks, 5816 positive pivots and 1718 zero coordinates, separate from (4). The search used numerical semidefinite optimization with rational correction; only exact checks are needed to use these certificates.

The identities are impossible for a nonpaired maximum since the scalar $1$ contributes strictly positively and the other contributions are zero or nonnegative. A maximal ratio greater than one would require a nonpaired maximizing $Z$. Hence the largest ratio equals one; all five ratios equal one by the trial. Now each cut can be selected, which also proves the equality assertion.

## Reproduction and controls

Use Python 3.10+ with assertions enabled. Keep earlier scripts beside the new files for imports and keep the data compressed. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifyblend32.py
python3 -B replayblend32.py
python3 -B checkblend32.py
~~~

The first verifier uses **blendbound32.py** and raw trace coordinates. The second uses **replayblendbound32.py**, transfer weights and complementary cubic coordinates, with opposite elimination pivots. For (5) the transfer expression for the one-body purity is the sum of the self weights on $Z$ times $i-(32-i)^2$ at even indices $i$ from 0 to 32 [T].

The controls include 12399 paired entries using ordinary caps and omitting the ten conditional rows (5), 420 determinant move checks, 115 high-precision cap differences, 344 rejections and ten complex examples for the local argument with singles. To test both sides of the ten purity thresholds (30 tests), superpose the paired state and a determinant with 32 singles. There are no one-body cross terms. With determinant probability $u$, $\Delta=32(1-\mu)u^2$. Test $u^2$ at each threshold divided by $32(1-\mu)$ and at changes of $\pm10^{-12}$, including both cases at equality. These are tests of interval membership, not examples of nonpaired maxima.

We check 511 sign patterns for the outside projection at $b=0,\ldots,8$, including controls for coincident degrees. Direct exterior arithmetic tests 39 divided powers in small strings, including singles, with complex input coefficients. For (4) both programs reject reducing each $U$ by $0.1$, making the second price negative or setting $y=1$ (114 rejections). The first candidate table lacked the two rows with $y=1/20$. For $h=1210,\gamma=0.415$ a preliminary search over crossings only within each prefix missed a violation of the required norm test. Both methods reject that 17-row table (two further checks). Failure of this auxiliary test would not disprove the pairing conjecture.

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
* [O] [Projection on outside degree two and the threshold of 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4607e0fc16866db26ceaf33a996da894a4e8df34/outer32.pdf).
