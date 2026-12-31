---
title: "Six more sharp Yang pairing triples in 72 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement and notation

This partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) uses our preceding [72-orbital proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/9673). All files cited by bare filename outside this directory are in the repository root. The comparison proofs cited below are part of the argument.

In the exterior algebra of $\mathbb C^{72}$ give the increasing determinants norm one and make them orthogonal. Use the inner product linear in its second slot. For a unit $2n$-form $Z$, set $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for increasing indices of lengths $h$ and $2n-h$ and set $R_h(Z)=Z[h]Z[h]^*$. Thus $\operatorname{Tr}R_h(Z)=\binom{2n}h$.

**Theorem.** For $1\le k<n\le36$ with $\min(k,n-k,36-n)\le6$, and also when $(k,n-k,36-n)$ is a permutation of $(7,12,17)$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2k}(Z))
 =\binom nk\binom{36-n+k}k\bigg/\binom{36}k .
$$
The new cases are the permutations of the six triples in the two tables below, with 33 ordered cuts in total. For those triples all maximizers are normalized powers of $\omega=\sum_{i=1}^{36}e_{2i-1}e_{2i}$ up to a phase and an orbital unitary. The statement at $n=36$ is immediate by expanding the single full determinant. For the other cases use the inputs and induction below.

# Three further triples in 72 orbitals

Use the conventions and dimension-dependent comparison identities of **cut72.md**, including its proof inputs. We index the new assertions by $r$, the smallest half-degree. For $r=5,6,7$ take
$$
 j=(r,19-r,17),\qquad p_i=2j_i,\qquad
 f(j)=\frac{\prod_i (36-j_i)!}{36!\prod_i j_i!}
     =\frac{\binom{17+r}r\binom{19}r}{\binom{36}r}.
$$
The claim is that for any permutation $(a,b,c)$ of $j$,
$$
 \max_{\deg Z=2(a+b),\ \|Z\|=1}
       \lambda_{\max}(R_{2a}(Z))=f(j),
$$
with equality precisely for normalized powers of a common pairing form up to phase and an orbital unitary. In particular the new unordered cuts at 38 particles are $10/28$, $12/26$ and $14/24$. The two further unordered cuts at 38 particles with smaller half-degree greater than seven, $16/22$ and $18/20$, lie outside this claim.

## Order of proof and permitted moves

Let $F$ be the maximum squared modulus of the volume coefficient of three unit forms of degrees $p_i$. Norming the product at each slot and taking signed conjugate complements gives the displayed spectral maximum for each permutation. Every maximizing state extends to a maximizing triple. Common pairing powers attain $f(j)$ by expansion. Suppose a triple attaining $F\ge f(j)$ fails to consist of pairing powers in one frame, including a possible tie. The singular values with one paired slot in **cut70.md**, *Induction on three degrees*, with $35$ replaced by $36$, imply that none of its factors is paired. All three degrees are distinct. No polarization or identification of coordinates between slots is used.

Induct on $r=5,6,7$ in order. We use the short-cut theorems for smallest half-degree at most four, the through-32 result of **full32.md**, and the unequal cuts of **cut72.md**. For $1\le q\le3$, write $u=j+q(e_b-e_a)$ for a move from slot $a$ to slot $b$. The permitted moves are exactly those for which sorting $u$ gives an earlier triple in increasing order of $(u_0+u_1,u_0)$ or a permutation of $j$. They have the following explicit description.

* $0\to1$ gives $(r-q,19-r+q,17)$ with first entry smaller by $q$. The destination is a short cut or a preceding row of this proof.
* $0\to2$ and $1\to2$ give largest entry $17+q$. At $q=1$ the other two half-degrees sum to 18 and their minimum is at most seven. These cuts are covered even with the $18/18$ exception in **cut72.md**. At $q=2$ their sum is 17. At $q=3$ it is 16.
* At $r=5$, $q=3$ the move $2\to1$ gives $(5,17,14)$, a permutation. For every other move out of slot 2 the largest entry falls below 17. Moving $1\to0$ keeps the largest entry at 17 but strictly increases the smallest since $19-r-q>r$ throughout.

Consequently the number of ordered moves at each of $q=1,2$ is three, and at $q=3$ it is four for $r=5$ and three otherwise. The ratio used in the removal inequality is
$$
 R_{2q}(X_a)\preceq\frac{f(u)}{f(j)}R_{2q}(*X_b),\qquad
 \frac{f(u)}{f(j)}
 =\frac{\binom{j_a}q\binom{36-j_a+q}q}
        {\binom{j_b+q}q\binom{36-j_b}q}.
$$
Indeed for a test form $z$ of degree $2q$ and the remaining position $c$,
$F\|\iota_z X_a\|^2=\|zX_bX_c\|^2\le F_u\|zX_b\|^2$.
For a permutation $F_u=F$, so the ratio is one without assuming sharpness in the current row. Otherwise $F_u=f(u)$ by the stated inputs and induction. The prefix comparisons use $q=1,2$, the one-pair sandwiches use $q=1$ and the higher rows use $q=2,3$.

The only self-product upper bound required is
$\|X_0^2\|^2\le f(r,r,36-2r)$, since $4r\le28$. The multiplication bounds at removal orders four and six use the short-cut triples $(j_i,q,36-j_i-q)$ for $q=2,3$. The order-two caps come from the overlap and occupation comparisons. Thus no case here needs sharpness of the 36-particle $18/18$ cut.

## Spectral and moment parameters

Use the comparison formulas of **cut72.md** at $m=36$ with the actual degrees above. Write $P$ for the cap on the sum of squared paired amplitudes in a common frame. Put
$$
 H=\frac{\sum_i j_i(37-j_i)}{108}-b_0,\qquad
 \tau=1-\frac2{37-r}.
$$
The global parameters, with exact decimals, are
$$
\begin{array}{c|r|r|ccc|r}
 r & f(j)&\sum_i j_i(37-j_i)&P& b_0 &x_0&\#\\\hline
 5&3249/4&822&.650&.404&1.52&1\\
 6&174363/124&838&.570&.456&1.43&6\\
 7&323817/155&850&.505&.492&1.36&8
\end{array}
$$
Use basic prefixes at $d=0,5,6$ outside pairs and the four norming trees at $d=1,2,3,4$. The upper bounds on the squared prefix sums for the trees are
$$
 \begin{array}{c|rrrr}
 r&1&2&3&4\\\hline
 5&243.90&238.96&230.65&217.31\\
 6&248.09&243.38&234.57&221.56\\
 7&251.01&246.42&237.20&224.76
 \end{array}
$$
Write $B_i=R_2(X_i)$ and let $y_1\ge y_2\ge\cdots$ be the eigenvalues of $B=(B_0+B_1+B_2)/3$. The prefix comparison at $H$ gives $y_1<H$. For $(H',x)=(H,x_0)$ and for each local pair below, use the orbital comparison of **cut72.md** with the same $\tau$ to get
$$
 y_1\le H'\quad\Longrightarrow\quad\sum_i(y_i-x)_+\le H'-x.
$$
This second comparison is made separately at each endpoint.

Use both particle and vacancy cutoffs in each active space of $36-d$ pairs. The separate paired charges of **cut72.md** apply. For each listed upper endpoint $H'$ and threshold $x$, the mean eigenvalue tests require $p_*<x\le H'$ with $p_*=\sum_i\binom{j_i}2/(3\binom{36}2)$. This holds since $p_*\le3\binom{17}2/(3\binom{36}2)<1$ and all the thresholds lie strictly between one and two while the endpoints exceed seven.

The last slot now has degree $34<36$, so its shorter representative is $X_2$ itself. For its self traces use $a_{34-h}=a_h$ directly. In contrast the self traces of the degree-38 hole form $*X_2$ entering a removal Gram are $\sum_i\binom4{h-i}a_i$, by the two-copy formula with $72-2\cdot34=4$. Mixed traces use the original degrees. The last self projections run from $p_1+1$ to 34, and the even self weights include order 34.

For $r=5$ there is one record at $(H,x_0)$ with no case row. For the other two rows use the following parameters in the notation of **cut70.md**, *A common bound for the third-order test*, with the dimensional substitutions of **cut72.md**.
$$
\begin{array}{c|c|rrr|rr|rrr|rr}
 r&K&b_0^*&b_1^*&b_2^*&V_*&R_*&m_0&m_1&m_2&a&c\\\hline
 6&7.31&30&131&232&65&73&100&684&1343&25&1.97\\
 7&7.38&39&118&241&70&98&147&579&1368&24&1.97
\end{array}
$$
Here $K>H$ in both rows. The global comparison $J\le a+cR$ uses $x_0$, $h=.11$ and $L=71h^2+11(1/3-2h)$ since $\max_i p_i=34$. The odd degrees $p_i+1$ required for the contraction bounds are $(13,27,35)$ and $(15,25,35)$ respectively. The contraction denominators still use 68 and 69, the scalar subtraction in $J$ is $2/36$ times the sum of the squared weights, and the centered variance uses $p_i-20$. The common shift by 20 is allowed because the centered one-body matrices sum to zero.

In each of these two rows the first five records separately exclude reaching the three caps on $\operatorname{Tr}B_i^2$, then $V_*$ and $R_*$. Each uses $(H,x_0)$ with no fourth-order floor. The later records may therefore use the common third-order inequality with those caps. For $r=6$ there is just one such record on $[0,H]$. For $r=7$ the three closed intervals and local data are
$$
 \begin{array}{c|c|c|c}
 \text{lower}&H'&x&\text{floor}\\\hline
 0&7.194&1.53&-\\
 7.194&7.346&1.39&33.681\\
 7.346&H&1.36&37.284
 \end{array}
$$
The two floors use the sharpened projection of **step70.md**, Section 2, with omitted-slot weights $(1,2,5)$ and penalties $(.40,.40,.30)$. Use the lower endpoint for each floor and the upper endpoint for each local spectral test. In particular at omitted degree $p=34$, $H_*=(p/2+2)(35-p/2)/36=342/36<3.1^2$. The rounded upper bounds on the three creation norms squared are $(6.348,8.439,9.151)$, and those on the removal norms squared are $(5.750,8.124,9.108)$. The two local floor comparisons and the common third-order comparison have different hypotheses. The latter always uses the global moment bound.

## Certificate conventions

The comparison functions use table indices $4,5,6$ for $r=5,6,7$ respectively. These are storage locations, with all three triples and comparison parameters supplied by the new data. Index 6 selects the sharpened projection and the thousandth units on its endpoints and floors. The threshold units remain hundredths. An upper endpoint stored as zero denotes $H$. Each terminal record uses the price convention in **cut72.md**. The five equality multipliers are free. The remaining scalar and matrix prices are positive and positive definite respectively. Exact cancellation includes the constant, on which the price of the positive constant row is strictly positive. This gives a contradiction on each tested case. The cases exhaust every possible nonpaired maximizer, including ties.

# Completing the cases with smallest half-degree five or six

Continue the argument with the three rows below, in order. The table uses the same notation as before. The middle column $s$ gives $\sum j_i(37-j_i)$, so $H=s/108-b_0$.
$$
 \begin{array}{c|r|r|ccc|r}
 j&f(j)&s&P&b_0&x_0&\#\\\hline
 (5,15,16)&18411/22&826&.640&.416&1.50&1\\
 (6,14,16)&92055/62&844&.560&.464&1.38&6\\
 (6,15,15)&515508/341&846&.550&.470&1.37&6
 \end{array}
$$
These include the cuts $10/30$ and $12/28$ at 40 particles, and $12/30$ at 42 particles. The same equality statement holds for all permutations. For the last row fix the first factor, which is nonpaired in the contradiction argument, and polarize the two degree-30 factors by $4XY=(X+Y)^2-(X-Y)^2$. By the parallelogram law and the definition of the maximum there is a diagonal maximizer. Work with this triple, choosing the phases for positive volume. In particular the scalar $\operatorname{Tr}(R_{30}(X_1)R_{30}(X_2))-1$ vanishes. Use the separate paired charges as in the unequal rows. This remains valid when a pair of inputs coincides.

For the first two rows use all moves from position 0 to 1 or 2 of one through three pairs. All destinations have smallest entry at most four except the one-pair moves from $(6,14,16)$, which give $(5,15,16)$ and $(5,14,17)$. A move from 1 to 2 gives a largest half-degree of at least 17 with smallest half-degree at most six. The row with largest entry 17 is covered above, and at largest entry at least 18 the cited preceding results apply. A move from 2 to 1 is permitted starting at $q=j_2-j_1$, which gives a permutation, and at larger $q$ again gives a largest entry of at least 17. Moves to 0 increase the smallest degree or decrease the largest degree and do not pass the order test.

For $(6,15,15)$ use the same moves from 0 to either other slot and all moves between 1 and 2. From 0 the only destination outside the short cuts is $(5,15,16)$ up to order. Between the two equal degrees the sorted destinations are $(6,14,16),(6,13,17),(6,12,18)$. A move to 0 increases the smallest entry with unchanged maximum. Hence induction is valid in every case. The same self-product and multiplication inputs apply as before. The last self degree is now 32, 32 or 30, so in the hole self trace use upper binomial argument 8, 8 or 12 respectively.

The four tree bounds in the same order are
$$
 \begin{array}{c|rrrr}
 j&1&2&3&4\\\hline
 (5,15,16)&245.08&240.28&231.51&218.36\\
 (6,14,16)&249.95&245.10&235.84&223.02\\
 (6,15,15)&250.39&245.65&236.24&223.56
 \end{array}
$$
Use $H'=H$, $x=x_0$ throughout, with no fourth-order floors. In the first row omit the case term. For the other two rows use the following global parameters, first proving the five caps in the order already given.
$$
 \begin{array}{c|rrr|rr|rrr|rr}
 K&b_0^*&b_1^*&b_2^*&V_*&R_*&m_0&m_1&m_2&a&c\\\hline
 7.36&30&150&202&65&85&100&806&1142&24&1.92\\
 7.37&30&175&175&70&98&100&954&954&24&1.92
 \end{array}
$$
Take the maximum particle degree to be 32 or 30 respectively in the formula for $L$. Use the odd bounds at degrees $(13,29,33)$ and $(13,31,31)$. All remaining parameters and prices are in the second archive in the same format.

# Additional verification of the comparisons

## Repeated degree in $(6,15,15)$

At fixed nonpaired first slot, volume is a symmetric complex bilinear form $L$ in the last two slots. For unit maximizers $Y,Z$ one has
$$
 4\sqrt F\le |L(Y+Z,Y+Z)|+|L(Y-Z,Y-Z)|
 \le\sqrt F(\|Y+Z\|^2+\|Y-Z\|^2)=4\sqrt F.
$$
A nonzero term therefore gives a normalized diagonal maximizer. Phases can be adjusted in the first position alone. A paired slot in this new triple would force the first slot paired by the singular-value comparison, a contradiction. This permits the extra scalar $T_{12,30}-1=0$ because $R_{30}$ is then the same rank-one orthogonal projector in both slots. It needs no special price sign. Keeping even a positive price works. All other comparisons may continue treating the two slots as separate. The identities are evaluated on the actual diagonal triple, and need only vanish on that triple. In particular there is no requirement to identify the two sets of formal variables or double the outside-two paired charge.

## Trace and transfer comparison

For a slot $i$ put $p=2j_i$ and $A_h=\operatorname{Tr}(R_h(X_i)^2)$. We have $p\le34<36$ throughout. Use $A_h=A_{p-h}$ by transposing the flattening. The mixed hole trace against $X_s$ is
$$
 \sum_{l=0}^h(-1)^l\binom{p_s-l}{h-l} T_{si,l}.
$$
This also follows by taking transfer order $p_s-h$ in the replay definition. For the hole self trace, apply the identity a second time. At fixed $l$ the generating function for the coefficient of $A_l$ becomes
$$
 \sum_{k\ge l}(-1)^{k+l}\binom{p-l}{k-l}z^k(1+z)^{72-p-k}
 =z^l(1+z)^{72-2p}.
$$
Thus the upper argument in the last-slot hole transform is 4 for the first three triples and 8, 8, 12 for the next three. It does not enter the particle self trace. For $(6,15,15)$ both larger slots have the argument 12. Since $p_1=p_2=30$ the tail of single-slot primitive comparisons at $p_1<h\le p_2$ is empty. The two-by-two primitive comparisons at $p_0<h\le p_1$ still apply, with possibly dependent primal columns.

The overlap replay tests levels through 15. For all six sorted triples $j_1\le15$, leaving at most one nonempty slot above 15. Any such higher level has only the positive diagonal term. In the direct calculation the level-two matrix suffices for higher levels, since each active diagonal is proportional to $\binom{36-j_i}l/\binom{j_i}l$, nondecreasing in $l$ while that level is present. Restrict to principal submatrices as levels disappear.

## Independent exact odd-degree bound

For the eight odd degrees in the two tables the contraction bound has an elementary check. Use the transfer polynomials of **cut70.pdf**, Contraction costs. Put $d=n-j$ and $X=d(d+1)$ for odd $j=1,3,\ldots,n$. Then $d$ is even and
$$
 \begin{aligned}
 P_1&=n-X,\\
 P_3&=\binom n3-X\binom{n-1}2
         +\frac{X(X-2)}4(n-2)-\frac{X(X-2)(X-6)}{36}.
 \end{aligned}
$$
One obtains these by expanding $\sum_a(-1)^a\binom da^2\binom{n-d}{h-a}$ at $h=1,3$. Subtracting the value at $d=0$ from $P_3+\lambda(P_1-n^2/72)$ gives
$$
 \frac X{36}\left[-X^2+(9n-10)X-18n(n-2)-12-36\lambda\right].
$$
For each listed $n$ the admissible $X$ closest to the vertex $(9n-10)/2$ is shown below. Direct substitution gives zero inside the brackets at these points. Thus on the full allowed list the maximum is attained also at $d=0$, with value $\binom n3+\lambda n(72-n)/72$.
$$
 \begin{array}{c|rrrrrrrr}
 n&13&15&25&27&29&31&33&35\\
 6\lambda&24&49&198&228&234&239&335&407\\
 X&42&72&110&110&110&156&156&156
 \end{array}
$$
For a two-body cap $b_i^*$ and mixed cap $m_i$ define
$$
 D_i=432m_i^2-b_i^*(432\binom n3+(6\lambda)n(72-n)).
$$
Substitution gives the following positive values in slot order, so the squared mixed caps strictly exceed the products of the two-body caps and the odd transfer bounds.
$$
 \begin{array}{c|rrr}
 j&D_0&D_1&D_2\\
 (6,13,17)&61200&292572&931208\\
 (7,12,17)&35343&126612&19463\\
 (6,14,16)&61200&93852&195174\\
 (6,15,15)&61200&188537&188537
 \end{array}
$$

# Scope

For a sorted triple $(a,b,c)$ of sum 36 with $a\le6$, it remains only to consider $a=5,6$ and $c\le17$ after using the earlier results. Indeed the excluded middle split in the earlier proof has $a=9$. Now $c\ge\lceil(36-a)/2\rceil$, so the possible largest entries are 16 and 17 for $a=5$, and 15 through 17 for $a=6$. The two tables cover every one of these cases. They also give $(7,12,17)$. There are five triples of distinct degrees and one with two equal degrees, giving 33 new ordered cuts.


# Certificates and dependencies

Use the comparison inputs of **cut72.pdf**. In particular use its cited **full32.pdf**, **joint68.pdf**, **range66.pdf**, **cut70.pdf**, **step70.pdf** and their references. For the separate fourth-order comparison apply the sharpened version in **step70.pdf** with the dimensional substitutions spelled out in **cut72.pdf**. The equal-degree argument above concerns the two input slots of degree 30 only. The later [central step](https://github.com/OpenRSI-Foundation/physics-commons/issues/15654) is independent of these six triples.

In this directory **checks.py** loads the exact parameters at the three reusable indices for each batch. The two proofs of the price cancellations use the particle and transfer coordinates of the preceding proof. The first batch has 15 records and the second has 13. Together the two sets have 24,016 price entries, 6,680 matrix blocks, 11,457 positive pivots and 3,466 coordinates to cancel, counted once per record. Lower triangle prices are decoded as in **cut72.pdf**. Both scalar comparison routines and the separate stationary-point test place the two fourth-order lower bounds strictly above 33.681 and 37.284 respectively. No displayed floating-point diagnostic is used as a proof input.

In the second batch **fastforms.py** constructs the six-dimensional overlap matrices directly. With integer common scale $m$, scaled coefficient vector $h$ and unscaled $q$ as in the script, polarization of $(h\cdot z)(q\cdot z)$ contributes $hq^t+qh^t$. A squared term contributes twice its diagonal coefficient, and the real and imaginary parts of a complex product give respectively the opposite signs and equal signs of the two corresponding cross terms. Inactive coordinates have the same artificial positive unit term as in **replayinner30.py**. The matrix is checked by symmetric fraction-free elimination in reverse coordinate order with strictly positive pivots and exact divisions. When fewer than two factors are active only positive diagonal terms remain. The direct overlap calculation in **verifycut72.py** is unchanged.
