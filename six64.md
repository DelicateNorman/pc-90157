---
title: "Yang's six-particle bound: 45 remaining pairs and a uniform factor below 1.0055"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The bound

For $3<n<m$ in [Q] define
$$
 \Lambda(n,m)=\max_{\|\Psi\|=1}\lambda_{\max}(\gamma_\Psi^{(6)}),\quad
 f=\binom n3\binom{m-n+3}3\bigg/\binom m3,\qquad
 k=\min(n-3,m-n),\quad l=m-3-k .
$$
Here $\Psi$ is any complex $2n$-fermion state on $2m$ orthonormal orbitals, and the reduction has trace $\binom{2n}6$.

**Theorem.** Use the following table of integers $e(m,k)$, beginning in each row at $k_0$ and increasing $k$ by one. Take zero everywhere else.
$$
\begin{array}{c|r|rrrrrrrrr}
 m & k_0 &\multicolumn{9}{c}{e(m,k_0),\,e(m,k_0+1),\ldots}\\
 \hline
 29&11&20&180&260\\
 30&11&160&320&440\\
 31&10&0&140&290&450&550\\
 32&10&0&102&223&363&481\\
 33&10&0&100&200&320&450&550\\
 34&10&0&100&200&300&400&500\\
 35&9&0&0&50&120&220&320&450&540\\
 36&9&0&0&30&90&160&250&350&450\\
 37&9&0&0&0&40&90&160&230&310&360\\
 38&9&0&0&0&10&40&60\\
 39&9&0&0&0&0&0\\
\end{array} \tag{1}
$$
Then
$$
 \frac{\Lambda(n,m)}{f}
 \begin{cases}
 =1 & e(m,k)=0,\\
 \in[1,1+e(m,k)/100000) & e(m,k)>0 .
 \end{cases} \tag{2}
$$
In particular $\Lambda(n,m)<(2011/2000)f$ **for all** $3<n<m$. There are just 45 positive entries, all in $29\le m\le38$ with $k\ge11$. The exact six-particle bound therefore holds for every admissible particle count from **78 orbitals** onward, through 56 orbitals, and in every even dimension at the six-particle cuts with $4\le n\le13$.

The 64 listed positions are exactly the possible exceptions in [S]. This note proves exact optimality at the 19 explicitly printed zeros and a strict upper estimate at each other position. A positive entry is not evidence against exact optimality. We do not claim uniqueness or resolve the general conjecture.

# Weighted comparison

Use the notation and lemmas of [S] throughout, in particular its reduction to three arbitrary unit forms with half-degrees $j$ and squared volume maximum $F_j$. Let $f_j=\prod_i(m-j_i)!/(m!\prod_i j_i!)$ and $R(j)=F_j/f_j$. The common normalized pairing powers give $R(j)\ge1$. For $j=(3,k,l)$, $R(j)=\Lambda(n,m)/f$ with the correspondence above. All permutations are equivalent by signed conjugate complementation.

At fixed $m$ compare all nonnegative triples summing to $m$ whose least entry is at most three. Define
$$
 w(j)=1+e(m,k)/100000
$$
if the sorted entries are $(3,k,l)$, and $w(j)=1$ when the least entry is smaller. For a triple outside (1) in the comparison, $R(j)=1$ by [S] and its references, including the two- and four-particle bounds, or directly by duality if an entry is zero.

If (2) fails, some listed triple has $R(j)/w(j)>1$, or has $R(j)/w(j)=1$ with $w(j)>1$. Take a maximizer of the weighted ratio, choosing one with $w(j)>1$ if the maximum equals one. It is listed, and in both situations $R(j)>1$. Write it as $(3,k,l)$ and put
$$
 F=F_j,\qquad F_*=w(j) f_j,\qquad
 F\ge F_*,\qquad F_{j'}\le F\,\frac{w(j') f_{j'}}{F_*} \tag{3}
$$
for every triple $j'$ in this comparison. This includes ties, which is why (2) has a strict endpoint for positive entries.

Choose any norming triple at positive volume. Since $F>f_j$, it is not simultaneously paired up to phases. The order-two caps in [S] apply unchanged: their overlap argument uses $R(j)\ge1$, not a bound on any neighboring triple.

Use the rows in **Certificate rows** of [S] in exactly the given order, with the following changes.

1. The sixth scalar row is $F-F_*$, followed as before by the constant $1$.
2. For both the scalar and cubic moves, admit $j'$ exactly when $\min_i j'_i\le3$. Replace every move factor $f_{j'}/f_j$ by $w(j')f_{j'}/F_*$. Indeed the proof of [S, (3)] uses $F\|\iota_g A_s\|^2\le F_{j'}\|g A_t\|^2$; now apply (3) here.
3. In the removal rows [S, (5)] and the eight-by-eight cubic blocks take
$$
 B=\frac{G-(F-F_*)vv^t/d}{F_*}.
$$
This is valid since $B-G/F=(F/F_*-1)(G/F-vv^t/d)\succeq0$. Leave the caps in [S, (5)] unchanged. The order-six row at $a=0$ uses the earlier $(3,3,m-6)$ theorem as before.
4. At $a=1,2$ keep [S, (6)] with divisor **$f_j$**, not $F_*$. The operator norm squared there is bounded by $F$ itself since the degrees reproduce the current triple. In particular, the positive matrix before the final compression is
$$
 \frac{1}{f_j}\left(\begin{pmatrix}G&Fv\\Fv^t&Fd\end{pmatrix}-P\right).
$$
There is no use of (2) to justify this bound.

All remaining scalar and matrix inequalities in [S] are unchanged. Thus every row after the first five vanishing rows is nonnegative or positive semidefinite.

# Certificate check

Read **six64.jsonl.gz** as gzip-compressed JSON Lines, in order of increasing $m$ and then $k$ within (1). Each line has the format $[k,l,V,W,Y]$ of [S]: $V/10^9$ gives $\sigma$ and the three overlap bounds, $W$ lists the three creation then three removal caps as numerator-denominator pairs, and $Y$ gives the integer multipliers. Matrix multipliers are symmetric with lower triangles listed in row order. Use the trace pairing, counting off-diagonal entries twice.

Check signs and expand in the $63+2k$ formal coordinates of [S]. The exact counts are:

* All parameter tests pass. The three cap tests [S, (4)], taken in order, give 50, 156 and 178 successes respectively.
* The 44,412 multipliers give 18,556 strictly positive scalar or leading-minor tests after the first five rows of each record.
* The weighted sum vanishes in all 5,598 coordinates over the 64 cases.

The positive term on the constant row $1$ contradicts this identity. This proves (2).

**verify64.py** implements the check over the rationals. **replay64.py** uses sorted triples to assign weights, reconstructs the identities in transfer and complementary coordinates as in [S], and eliminates the matrix multipliers from the opposite end. **check64.py** checks the coverage and permutations, tests 704 inequalities at 80 digits and verifies 788 rejections, including changes of a neighbor's weight alone. These last tests are supplementary. Semidefinite optimization and orthogonalization were used only to find candidates; the given integers suffice.

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157), [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816), and Reuvers, [Conjecture 5.6](https://arxiv.org/pdf/1711.07943v3).
* [S] Zhang and Cui, [The six-particle Yang bound outside 64 possible exceptions](https://github.com/DelicateNorman/pc-90157/blob/73d89a6c55fdebf1624c448517e59912e903ba0b/six231.pdf) and [preceding proofs](https://github.com/DelicateNorman/pc-90157/blob/73d89a6c55fdebf1624c448517e59912e903ba0b/README.md) for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). The comparison uses the weighted strategy of our [54-orbital argument](https://github.com/DelicateNorman/pc-90157/blob/73d89a6c55fdebf1624c448517e59912e903ba0b/cross54.pdf).
