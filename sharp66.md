---
title: "Sharp Yang pairing at half-degrees (10,11,12) in 66 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The three cuts

**Theorem.** Let $Z$ be a complex unit $2n$-form on $\mathbb C^{66}$ with increasing determinants orthonormal. Choose $2k,2n-2k$ to be either order of $20,22$ or $20,24$ or $22,24$. The maximum over $Z$ of the largest eigenvalue of its $2k$-particle reduction, at trace $\binom{2n}{2k}$, is
$$
 f=\frac{66457573}{26970} .
$$
Equality holds precisely for unit normalizations of $\omega^n$ up to phase in an orthonormal basis, where $\omega=\sum_{i=1}^{33} e_{2i-1}\wedge e_{2i}$.

This replaces the upper factor $2007/2000$ in row 19 of [P] by one. It gives 88 exact triples out of 91, or 481 of 496 ordered choices of $(n,k)$. The three triples still bounded here only by [P] are $(9,10,14),(9,11,13),(10,10,13)$. The result is partial for the general conjecture [Q,R].

## Setup and dependence on prior bounds

Use [P] throughout, including its normalization, split identity and formulas (1) through (8). For a triple $j$ of positive integers summing to 33, let $F_j$ be the maximum squared volume coefficient of a product of three complex unit forms of degrees $2j_i$. Put
$$
 f(j)=\frac{\prod_i (33-j_i)!}{33!\prod_i j_i!}.
$$
Take $j=(10,11,12)$ and $F=F_j$. We have $f(j)=f$ and $f\le F<2007f/2000$ by paired counting and [P]. Norming the split gives this same maximum for all six ordered choices in the theorem. Every maximizing $Z$ occurs by complementation in such a volume maximizer [P, Volume and order of proof].

Suppose some maximizing triple $(X_0,X_1,X_2)$ is not paired in one common basis up to phases, including a possible tie. Use $B_i=R_2(X_i)$ in binomial trace units and $B=\sum_i B_i/3$. In the removal estimates the lower endpoint is now $f_0=f$. The following inputs from [P] are valid at this endpoint.

* The overlap tree, all seven prefix tests and the individual spectral bounds in row 19 apply. The tree comparisons use the paired denominator $f$ in this row. Every prefix move goes to a permutation or a previously sharp triple. In fact the other three exceptional factors are all larger than $2007/2000$ and were excluded in [P]. The prefix tests use no later moment bounds.
* Consequently for the decreasing eigenvalues $y_i$ of $B$, with $t=y_1$, we have
$$
 H=757/99-.614,\quad x=1.06,\qquad t<H,\quad \sum_i(y_i-x)_+\le H-x.
$$
For a unit eigenmode at $u\ge1/3$ its one-body matrix of trace two is bounded by $G(u)I$, where
$$
 G(u)=\frac{1/3+11u/12}{1/2-u+17u^2/4}.
$$
This is [P, Mean spectrum] with $\tau=11/12$.
* We use no conditional purity or moment bounds from the assumption $F\ge 2007f/2000$ in [P]. We establish all of them afresh below.

## Extra comparisons

In the final system use **all** ordered moves of one, two or three pairs, including moves to nonsharp destinations. If $j'=j+q(e_c-e_a)$, put $g(j')=1$ except on permutations of $(9,10,14),(9,11,13),(10,10,13)$ where the factors are $203/200,201/200,103/100$ respectively. Use
$$
 R_{2q}(X_a)\preceq g(j')\frac{f(j')}{f}R_{2q}(*X_c).
$$
Indeed norming gives the coefficient $F_{j'}/F$ as in [P, (1)]. It is exactly one on permutations of the current triple. For other destinations use [P] and $F\ge f$. Thus $g(j)=1$ here uses only permutation symmetry.

In addition to $2007f/2000-F\ge0$ insert three self-product inequalities
$$
 \|X_i\wedge X_i\|^2\le g(u_i)f(u_i),\qquad u_i=(j_i,j_i,33-2j_i).
$$
The two equal arguments are a permitted choice in the variational maximum $F_{u_i}$. The three factors are $103/100,1,1$. The second uses the balanced theorem [B] and the last uses row 18 of [P]. Neither uses sharpness at the current triple.

# A bound with the first eigenmode separated

In [P, Removing the scalar part of the crossing], write
$$
 K=7.04,\quad h=.11,\quad v_i=(y_i-h)^2,\quad
 V=\sum_i v_i,\quad R=\sum_i (K-y_i)v_i .
$$
Let $\sigma_i$ denote the one-body matrix of eigenmode $i$. Put
$$
 Z_0=\operatorname{Tr}\left(\sum_i v_i\sigma_i\right)^2,\qquad
 J= Z_0-\frac{2}{33}\sum_i v_i^2 .
$$
Here $J$ is the squared Hilbert--Schmidt norm after projecting off the one-particle identity in [P]. We show that
$$
 V\le55,\quad R\le38 \quad\Longrightarrow\quad J\le15+2.7R. \tag{1}
$$
All decimals are rational. We use stage four of the table below. For **any subset** of modes, with partial sums $v,r$ of $V,R$, respectively, the corresponding partial $Z_0$ is at most
$$
 2(av^2+2bvr+cr^2)+2v\max(0,L-Dv),\tag{2}
$$
where $a=.03396,\ b=.00238,\ c=.01152,\ D=.03382$ and
$L=65h^2+(23/3)(.36-2h)$. Indeed in [P, (4)] the scalar bound on each pair is unchanged. The auxiliary positive sum $C_0$ over the subset is bounded by the full $C_0\preceq LI$, and its trace is at most $2v$. Summing over just the subset gives (2). The same scalar checks as in [P] verify these coefficients.

If $t\le5.5$, then $R\ge1.54V$. The affine bound [P, (3)] for (2) on the full set, with the fourth moment subtraction of [P], gives
$$
 J\le261+3.736(V-55)+1.399(R-38)-\tfrac2{33}(47.16V-12R).
$$
The coefficient of $V$ is positive. Inserting $V\le R/1.54$ gives (1).

Now let $5.5\le t\le H$. Write $w=(t-h)^2,\ \rho=(K-t)w,\ v=V-w,\ r=R-\rho,\ \delta=t-x$. Each other eigenvalue is at most $H+x-t$, by the excess bound, so $0\le\delta v\le r\le38-\rho$. In particular $v<9$ and $L-Dv>0$. The first mode contributes at most $2G(t)w^2$ to $Z_0$ on the diagonal and at most $4G(t)wv$ across the two off-diagonal rectangles, since every $\sigma_i$ has trace two. Apply (2) to the other modes and keep only the first fourth power in the subtraction. This gives
$$
\begin{aligned}
 J&\le 2(G(t)-1/33)w^2+(4G(t)w+2L)v\\
 &\qquad +2((a-D)v^2+2bvr+cr^2)\\
 &\le 2(G(t)-1/33)w^2+
 r\left\{\frac{4G(t)w+2L}{\delta}
 +2(38-\rho)\left(\frac{a-D}{\delta^2}+\frac{2b}{\delta}+c\right)\right\}.
\end{aligned}
$$
Here $a-D=.00014>0$. The first term is at most $15+2.7\rho$, and the braces are at most $2.7$. For an exact short check subtract each expression from its claimed upper bound. Multiply the first gap by the denominator of $G$, and the second by that denominator times $\delta^2$. Both are polynomials of degree at most seven. On $t=5.5+1.54z$, $0\le z\le1$, the minimum degree-seven Bernstein coefficients are respectively
$$
 17809287467187/62500000000,\qquad 62853456552953/117187500000 .
$$
The replay interpolates the polynomials at the eight points $z=i/7$, then converts each power $z^j$ using coefficients $\binom ij/\binom7j$. The direct check instead uses 1540 rational intervals, discarding only intervals with $\rho>38$ throughout. This proves (1).

# Certificate and conclusion

Follow [P, Exact certificates] with row 19 at $f_0=f$, using the modified moves above. After the two- and three-pair move rows insert the upper bound on $F$ and the three self-product rows, in that order. Keep all other blocks in the same order, including the one-pair comparisons with their modified factors. The multiplication bounds for removal Grams through order six are unchanged.

Here are the successive five caps on $\operatorname{Tr} B_i^2,V,R$ and the three resulting contraction bounds. Letters indicate stages.
$$
\begin{array}{c|rrr|rr|rrr}
 & b_0^*&b_1^*&b_2^*&V_*&R_*&m_0&m_1&m_2\\\hline
 A&103&123&140&85&221&398&512&628\\
 B&78&94&110&62&85&346&448&557\\
 C&71&86&98&57&51&330&429&526\\
 D&68&81&95&55&38&323&416&517
\end{array}
$$
In **sharptables66.py** each stage gives $100K$, the five caps, three contraction bounds, $(S,1000s_V,1000s_R)$, the eight parameters of [P, A common primitive test] times $10^5$, and $(100s,10^5a,10^5b,10^5c,10^5D)$ of [P, (4)]. Use [P, (8)] as written for A through C. In D take $\Psi=15+2.7R$ in that formula by (1), keeping the tabulated affine data for the small-$t$ proof only. The contraction, variance and error terms are unchanged.

The 21 price records in **sharp66.json.gz** are in the encoding of [P]. For each stage five records separately exclude reaching each cap. Stage A uses no common test. Stages B through D use only the preceding stage's common test together with the cap under examination. The last record uses the common test of D alone among the additional tests. Cases 0 through 4 and 20 each have 955 prices and 455 positive pivots. Cases 5 through 19 each have 956 and 456. Both calculations check the 131 cancellations in each case and all 9570 positive pivots. Since one has a strictly positive price and all the terms after the equations are nonnegative, cancellation is impossible under the tested assumptions. The last record therefore excludes the supposed nonpaired maximum, proving the theorem.

For reproduction use Python 3.10 or later with assertions enabled. Run **verifysharp66.py** and **replaysharp66.py** for the two exact calculations and **checksharp66.py** for controls. Both verifiers also check the inherited row 19 spectral data. To verify the earlier upper bounds run **verifyall66.py** and **replayall66.py** as described in [P].

# References

[Q] Physics Commons PC-90157, issue 1816, finite even Yang pairing.

[R] R. Reuvers, *An algorithm to explore entanglement in small systems*, arXiv:1711.07943v3, Conjecture 5.6 and Lemma 5.7.

[P] X. Zhang and Z. Cui, *Yang pairing in 66 orbitals with four remaining triples and a uniform 3 percent bound*, **all66.pdf**, submission 8917 and references therein.

[B] X. Zhang and Z. Cui, balanced case in 66 orbitals, **balanced66.pdf**.
