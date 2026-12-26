---
title: "Yang pairing in 60 orbitals within eight parts per thousand"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior products on $\mathbb C^{60}$, increasing determinants orthonormal, and inner product linear in the second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ with $|I|=h$, $|J|=2n-h$. Write $R_h(Z)=Z[h]Z[h]^*$ and $M(2n,h)=\max_Z\lambda_{\max}(R_h(Z))$. The trace is $\binom{2n}h$. There is no pairing restriction on the competitors.

**Theorem.** For every $1\le k<n<30$,
$$
 f_{n,k}\le M(2n,2k)<\frac{126}{125} f_{n,k},\qquad
 f_{n,k}=\binom nk\binom{30-n+k}k\bigg/\binom{30}k .
$$
The lower endpoint is exact except possibly at the three splits in the second row below. A split $a/b$ denotes $2n=a+b$ and $2k=a$ or $b$.
$$
\begin{array}{c|l|c}
 \text{half-degrees}&\text{splits}&\text{conclusion}\\\hline
 (8,11,11)&16/22,\ 22/22&M=16275324/16675\\
 (9,10,11)&18/20,\ 18/22,\ 20/22&10850216/10005\le M<455709072/416875
\end{array}
$$
For the first row equality requires a normalized power of
$\omega=\sum_{i=1}^{30}e_{2i-1}e_{2i}$ up to phase and orbital unitaries. In the second row the interval applies to one common maximum. We leave its exact value open. This is a partial result for [Q]. Compare [F] for the leading asymptotics.

## Scope and order of proof

For positive half-degrees $j=(j_0,j_1,j_2)$ summing to 30 set
$$
 F_j=\max_{\|A_i\|=1}\left|[A_0 A_1 A_2]\right|^2,\qquad
 f(j)=\frac{\prod_i(30-j_i)!}{30!\prod_i j_i!},
 \quad\deg A_i=2j_i .
$$
Brackets extract the unit volume coefficient. Signed conjugate complementation is defined by $\langle *A,B\rangle=[AB]$. Norming both sides of the split and taking $*Z$ in the remaining position gives $M(2n,2k)=F_{(k,n-k,30-n)}$. Every maximizing state extends to such a maximizing triple. The corresponding $f(j)=f_{n,k}$ is attained by taking the three normalized pairing powers in one common frame, by counting partitions of the 30 pairs. Complementation preserves this family.

Sort the triples. If the two smallest entries sum to at most 16, apply [L]. For sums 17 and 18 apply [N] and [W] respectively. The remaining triples have all entries at most 11. Subtracting each from 11 gives a partition of 3 into at most three parts. Thus they are precisely the two rows above and $(10,10,10)$, settled by [B]. This accounts for all 75 sorted triples.

We prove the two rows in order. The argument uses the mean comparison, weighted lifting estimate and linear certificates of [W]. We give the modifications explicitly, especially the use of a strict upper endpoint in **both** the spectral and final comparisons. Positions, parameter rows and certificate indices start at zero. All decimals are exact.

# A comparison at a prescribed endpoint

In the first row suppose that a maximizing triple is not simultaneously paired up to phases. Here $A_1,A_2$ may be taken equal by polarization, keeping $A_0$ fixed. Indeed use $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law. A paired fixed input would force both original equal-degree inputs onto their paired lines, since the primitive factors after division by $\sqrt{f(j)}$ are $\binom{11}l/\binom{19}l<1$ for $l>0$ [W]. Thus the diagonal maximum is still nonpaired.

In the second row assume $F_j\ge(126/125)f(j)$. Such a triple is automatically nonpaired. In the respective rows put
$$
 \gamma=1,\ 126/125,\qquad F=F_j,\quad f=f(j),\quad f_0=\gamma f .
$$
In either case $F\ge f_0$. After adjusting phases the norming and one-body relations of [W] give $A_sA_t=\sqrt F\,*A_i$ for distinct $s,t,i$ and $\sum_iR_1(A_i)=I$.

## Transfers

For distinct positions $a,c$ and $q=1,2,3$ put $j'=j+q(e_c-e_a)$. Use every destination proved earlier or equal to the current triple after sorting. In the first row omit moves to $(9,10,11)$. In the second row all moves are available. The counts in order of $q$ are $(4,4,6)$ and $(6,6,6)$ respectively. We use
$$
 R_{2q}(A_a)\preceq d_{acq}R_{2q}(*A_c),\quad
 d_{acq}=\begin{cases}
 1&\text{if }j'\text{ permutes }j,\\
 f(j')/f_0&\text{otherwise}.
 \end{cases}\tag{1}
$$
Indeed for any $2q$-form $g$, with $t$ the remaining position and $\iota_g$ adjoint multiplication,
$$
 F\|\iota_g A_a\|^2=\|g A_c A_t\|^2\le F_{j'}\|g A_c\|^2 .
$$
For permutations $F_{j'}=F$, while in every other allowed case $F_{j'}=f(j')$. In particular one must keep coefficient one for the moves from 10 to 9 and from 11 to 10 at $q=1$ and from 11 to 9 at $q=2$ in the second row. The move from 11 to 9 at $q=1$ uses [B].

## Mean spectrum

With $U=\sum_iR_2(A_i)/3$ and decreasing eigenvalues $y_i$, we have
$$
 y_1<H=\sum_i j_i(31-j_i)/90-b,\qquad
 \sum_i(y_i-x)_+\le H-x .\tag{2}
$$
Use [W, Mean spectrum] with the following data from **cuts38.json.gz**, in order of $r=j_0$. In each group $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$, divide the four integers in $v$ by $10^9$ to obtain $\sigma$ and $\eta$. The three paired amplitudes in a common frame are bounded by $\eta_i$ and the sum of their squares by $P$ using $\mathcal T$. The six caps in $W_*$ are for $R_2(*A_i)$ then $R_2(A_i)$, passing cases II, II, II, III, III, III as in [W].
$$
\begin{array}{c|c|c|c|rr|rr}
 r&\sigma&\eta&P&\text{null}&\text{tests}&b&x\\\hline
8&.578947370&(.618,.525,.525)&.395&39&371&.585&1.09\\
9&.543355500&(.573,.541,.513)&.345&89&825&.791&1.23
\end{array}
$$

For clarity, use $\tau=1-2/(31-r)$ and
$G(y)=(1/3+\tau y)/(1/2-y+(3/2+3\tau)y^2)$.
If $y_1\ge H$, the descending canonical pair coefficients of a top mode multiplied by $\sqrt{y_1}$ are at most $\sqrt{HG(H)}$ each. The square of the sum of their first $n'=30-d$ terms is at most the mean removal expectation on the corresponding unnormalized pairing sum [W].

Use $\mathcal B$ for $d=0,\ldots,6$. In the basic comparisons of [W,Y] with outside count $w$, primitive degree $l$, $z=j_i-(w+l)/2$ and $t=n'-l-z$, the gain is $z(t+1)$. The move price now multiplies
$$
 \frac{\mathbf1_{i=a}\binom zq\binom{t+q}q
 -\mathbf1_{i=c}d_{acq}\binom tq\binom{z+q}q}{\binom{n'}q}.
$$
Use four mass and outside prices, six paired charges, then all eight or twelve moves for $q=1,2$ in increasing $(q,a,c)$ order. Divide by $10^9$. There are 609 and 1281 basic checks, respectively.

Only in the first row replace $d=1,2,3,4$ by norming trees, exactly as in [W] with this $j,f,P,\eta$ and the same grids, tangents and divisors. These have the following caps on the squares of prefix sums, with 40 extra derivative prices at $d=2,3$ only.
$$
\begin{array}{c|rrrr}
 d&1&2&3&4\\\hline
 \text{cap}&179.72&175.93&167.41&157.03\\
 \text{leaves}&13&22&10&1\\
 \text{pivots}&1209&3234&1950&237
\end{array}
$$
The squared increments of the least concave nondecreasing majorant of the resulting prefix bounds sum to less than $H-.002$ in both rows. Summation by parts against the decreasing coefficients and Cauchy contradict $y_1\ge H$. For the excess bound apply the orbital inequality of [W] unchanged at the present $H,x,\tau$. The first check verifies the value and derivative for two modes and all six polynomial coefficients for three or more. The replay uses the individual counts up to $\binom{60}2$. This proves (2).

# Lifting and final comparisons

Apply [W, Weighted lifting] with **coeffs38.txt** in the same column order. The first three rows belong to $(8,11,11)$ and the next nine to $(9,10,11)$. In each group of three use positions 0, 1 and 2 respectively. For a position $X=A_i$ of degree $p$, write $B=R_2(X)$ and
$$
 V=\operatorname{Tr}(B-hI)^2,\qquad R=\operatorname{Tr}[(B-hI)^2(KI-B)] .
$$
The caps above ensure $B\preceq KI$. We use [W, (6)] only after establishing $V\le V_*$ and $R\le R_*$ for that parameter row. The odd degrees $p+1$ are 17, 19, 21 and 23, all in [W]. Each scalar comparison is checked again with its own constants by rational intervals and Bernstein coefficients, including both endpoints below the cutoff in [W, (5)].

## Normalization of the Grams

Keep $\sqrt F$ in every actual norming and removal map. Use $f_0$ in place of $f$ in the lower bound $F-f_0$, the scaled removal Grams, the joint Grams and the error majorant in [W]. To verify the direction, let $G_0$ be the unscaled two-map Gram numerator at order $h'$ in [Y,W], $v$ the vector of the two binomials $\binom{2j_s}{h'},\binom{2j_t}{h'}$ and $D=\binom{60-p}{h'}$. Projection off multiplication by $X$ gives $G_0-Fvv^t/D\succeq0$. Thus
$$
 \frac{G_0-(F-f_0)vv^t/D}{f_0}-\frac{G_0}{F}
 =\left(\frac1{f_0}-\frac1F\right)
  \left(G_0-\frac F D vv^t\right)\succeq0 .
$$
This adds a positive semidefinite block with the other entries unchanged, also after compression. At order two apply the same inequality to the all-ones vector and divide by four for the squared error in [W, (6)]. All other terms of that row are unchanged. In particular the two weighted product bounds concern the input alone. The paired trial values for unrelated multiplication bounds retain their original normalization.

## Certificate order

Use [W, Cases and exact certificates] with (1), (2) and the changes just described.

* After the five equations, $F-f_0$ and one, insert the diagonal equality $\operatorname{Tr}(R_{22}(A_1)R_{22}(A_2))-1$ only in the first row. Use the mixed weights and rectangular projections as in [W].
* Include the order-two and order-three pair transfers in donor, destination, pair count and test position order. Then take the upper bound $f(j_i,j_i,30-2j_i)-\|A_i^2\|^2$ in position 0 only for the first row. In the second row take it in all three positions in order. These three bounds use [W], [B] and the just-proved first row respectively.
* Take the even self weights, last self projections through degree 22 above $2j_1$, square projection Grams, compressed order-two and full order-four and order-six removal Grams, centered joint Grams and trace sandwiches in the order of [W]. The higher multiplication bounds use $j_i+3\le14$ and [L]. The one-pair sandwiches use (1).
* Insert the case rows below. End with the mean sandwich at $H$ and the cubic bound from (2) as in [W].

For $r=8$ use the group starting at parameter row 0. For $r=9$ use successive groups starting at 3, 6 and 9. For each group test positions 0, 1 and 2 in turn. In each position insert $V-V_*$ then $R-R_*$ in **separate** records. Each test is preceded by the three lifts of the immediately preceding group if there is one. A record excludes the case that its test is nonnegative. This establishes both hypotheses of each lift before use. Finish each triple with one record using just its last three lifts as case rows.

For $[D',J',Y']$ in $\mathcal R$ multiply the entries of $Y'$ outside $J'$ by $D'$. The first five prices are unrestricted. Use lower triangles with off-diagonal products counted twice. The per-record counts are
$$
\begin{array}{r|r|rrrr}
 r&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
8&6&872&237&410&120\\
8&1&874&239&412&120\\
9&6&927&250&433&122\\
9&12&930&253&436&122\\
9&1&929&252&435&122
\end{array}
$$
Every coefficient including the constant cancels. The terms after the equations are nonnegative with a strictly positive price on one. The resulting contradiction first excludes a nonpaired maximum at $(8,11,11)$, then excludes $F\ge(126/125)f$ at $(9,10,11)$. This proves the theorem.

## Reproduction

Use Python 3.10+ with assertions enabled. Leave the compressed file, parameters and earlier modules in place. The first two commands include the scalar checks. The next two run them separately. The last two check coverage, dependencies, the exception for permutations, spectra and altered certificates. gmpy2 is optional for speed.

~~~sh
python3 -B verifycuts38.py
python3 -B replaycuts38.py
python3 -B verifyproducts38.py
python3 -B replayproducts38.py
python3 -B checkplan38.py
python3 -B checkcuts38.py
~~~

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier results and references therein.

* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/e1e79a41bfa984819e2e475befea667ff4741249/full32.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/e1e79a41bfa984819e2e475befea667ff4741249/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/e1e79a41bfa984819e2e475befea667ff4741249/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/e1e79a41bfa984819e2e475befea667ff4741249/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
* [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/e1e79a41bfa984819e2e475befea667ff4741249/balanced60.pdf).
* [W] [Every even cut of 36 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/e1e79a41bfa984819e2e475befea667ff4741249/cuts36.pdf), [#8741](https://github.com/OpenRSI-Foundation/physics-commons/issues/8741).
