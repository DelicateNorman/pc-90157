---
title: "The six-particle Yang bound in every even dimension"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem and scope

For integers $3<n<m$, let $\Psi$ be a complex unit $2n$-form on $\mathbb C^{2m}$. Use the ordinary exterior product, orthonormal increasing determinants and inner product linear in the second entry. For any form $X$ put
$$
 X[h]_{I,J}=\langle e_I e_J,X\rangle,\qquad R_h(X)=X[h]X[h]^*,\qquad |I|=h,\quad |J|=\deg X-h.
$$

**Theorem.** At trace $\binom{2n}6$ one has
$$
 \max_{\|\Psi\|=1}\lambda_{\max}(R_6(\Psi))=
 \frac{\binom n3\binom{m-n+3}3}{\binom m3}. \tag{1}
$$
The normalized power $P_n=\omega^n/(n!\sqrt{\binom mn})$ of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ attains this value. No pairing restriction is imposed on competitors.

Equivalently, (1) is the maximum of $\|XY\|^2$ on unit inputs of degrees $6,2n-6$. Indeed, maximizing the squared absolute coefficient of volume on three unit forms of half-degrees $j=(3,n-3,m-n)$ first in the last position gives this exterior norm; fixing that position gives the squared top singular value of the split of its signed conjugate complement. The extremal value is unchanged by permuting the three positions, and the common paired powers give the right hand side by counting. Thus, with [P] and Yang's theorem, this proves the exact value in [Q] whenever **any** of the three positive half-degrees is at most three. We do not claim general uniqueness or settle the unrestricted problem at larger cuts.

Our preceding result [S] reduces (1) to 64 pairs. Here we bound the sum of the excesses of the two-particle eigenvalues above a threshold. The resulting inequality in the second and third moments rules out a violation in every remaining case. The new proof treats all 64 directly, including those subsequently settled by weighted comparison [W]; it does not assume [W]. We use [S] and the earlier proofs it cites as parts of the proof.

# A spectral estimate for arbitrary inputs

Let $X$ be any unit $2q$-form, $1<q<m$, and set $U=R_2(X)$ with eigenvalues $d_i$. Suppose $U\preceq cI$. Put
$$
 g(d)=\frac{d+1}{(2d-1)^2},\qquad
 b_t=1-\frac{2(t+1)}{t(m-q+t+1)}\qquad(1\le t\le q).
$$
We require $0<b_t<1$ in what follows. Define $A_{q+1}=B_{q+1}=0$ and, working downwards,
$$
 A_t=1+b_t A_{t+1},\qquad B_t=\frac{2(q-t)}t+b_t B_{t+1},\qquad A=A_1,\quad B=B_1 .
$$

**Lemma.** Suppose $1<x<c$ and
$$
 B g(x)<x,\qquad A+B\big(g(c)+g(x)\big)<c+x . \tag{2}
$$
Then
$$
 \sum_i (d_i-x)_+\le c-x,\qquad
 \operatorname{Tr}\big[(U-\mu I)^2(U-xI)\big]\le (c-\mu)^2(c-x), \tag{3}
$$
where $\mu=\binom{2q}2/\binom{2m}2$. The second conclusion follows immediately from the first, since $\mu<1<x$ and terms below $x$ are nonpositive. We prove the first in three steps.

## One eigenvector without a uniform occupation hypothesis

For a unit eigenvector $u$ of $U$ at $d>1$, we claim
$$
 R_1(u)\preceq g(d)I. \tag{4}
$$
Use canonical pair coordinates [R]. Write $u=rP+v$ at one pair $P$, $r\ge0$, with $v$ supported outside that pair. The eigenvalues of $R_1(u)$ are the squared coefficients $r^2$, each twice. Let $\iota_a$ be adjoint to multiplication by $a$. Write $Z=\iota_P X$, $Y$ for the part of $X$ avoiding both orbitals of $P$, $z=\|Z\|^2$, and $w=\iota_u X$. Then
$$
 \|Y\|^2\le1-z,\qquad \|w\|^2=d,\qquad \langle w,Z\rangle=dr .
$$
The last two relations follow from the split and eigenvector equation. The part of $w$ avoiding the pair equals $rZ+\iota_v Y$; its part containing the whole pair is $P\iota_v Z$. Single occupations are allowed. Thus
$$
 (d-z)r=\langle Y,vZ\rangle,\qquad
 d^2r^2\le z(d-\|\iota_v Z\|^2).
$$
In particular $r=0$ when $z=0$ or $1$. For $0<z<1$, the exterior norm expansion for a two-form gives
$$
 \frac{(d-z)^2 r^2}{1-z}\le\|vZ\|^2
 =(1-r^2)z-\operatorname{Tr}R_1(v)R_1(Z)+\|\iota_v Z\|^2
 \le(1-r^2)z+d-d^2r^2/z .
$$
After clearing factors,
$$
 \big(d^2-(2d-1)z^2\big)r^2\le(d+z)z(1-z).
$$
Now $d^2-(2d-1)z^2\ge d^2-(2d-1)z\ge(2d-1)^2 z(1-z)$, the last difference being $(d-(2d-1)z)^2$. This proves (4).

## A bound for simultaneous removals

Take $s$ orthonormal two-forms $u_i$ such that $E=\sum_i R_1(u_i)\preceq eI$. We show that
$$
 \sum_{i=1}^s\|\iota_{u_i}X\|^2\le A+Be. \tag{5}
$$
We give the argument of [B, Two-direction removal] and [C, The linear tests] in Gaussian form to specify all factors. Set $L_i=\iota_{u_i}$, $H=\sum_i L_i^*L_i$. For the skew coefficient matrices $G_i=u_i[1]$, put
$$
 \Gamma(K)=\sum_{a,b} K_{ab}e_a\wedge\iota_{e_b}.
$$
Then
$$
 [L_i,L_j^*]=\delta_{ij}I-\Gamma(G_j G_i^*).
$$
Indeed, moving the two removals across the two creations gives the scalar from both contractions and the negative one-body action from the four single contractions, with factor $1/4$ when both skew matrices are summed over ordered indices. Also the $L_i$ commute.

For each ordered word $I$ of length $t$ in these operators let $X_I=L_{i_1}\cdots L_{i_t}X$; the empty word gives $X$. Set
$$
\begin{aligned}
 T_t&=\sum_{|I|=t}\|X_I\|^2,\qquad
 E_t=\sum_{|I|=t}\langle X_I,\Gamma(E)X_I\rangle,\\
 D_t&=\sum_{|I|=t-1}\sum_{i,j}
       \langle L_iX_I,\Gamma(G_jG_i^*) L_j X_I\rangle .
\end{aligned}
$$
Thus $T_0=1$, $T_{q+1}=0$ and $E_t\le2(q-t)eT_t$. Cauchy–Schwarz on the lists of $X_I,HX_I$ with $|I|=t-1$, followed by the commutator, gives
$$
 T_t^2\le T_{t-1}\sum_{|I|=t-1}\|HX_I\|^2
 = T_{t-1}(T_t+T_{t+1}-D_t). \tag{6}
$$
The cross terms in $D_t$ cannot be discarded.

For any two-form $u$ and $(2q-2t)$-form $Z$, put $p=m-q+t+1$. In pair coordinates for $u$,
$$
 \|\iota_u Z\|^2\le \tfrac p2\langle Z,\Gamma(R_1(u))Z\rangle .
$$
Indeed each output determinant touches at least $q-t-1$ pairs, so at most $p$ pairs can be restored. Cauchy–Schwarz bounds the cost at each input by $p$ times the squared weights on whole occupied pairs. Each such weight is counted twice by the one-body action. At $t=q$ the removal vanishes.

Use $u=\sum_i z_i u_i$ with independent standard complex Gaussian $z_i$, normalized by $\mathbb E|z_i|^2=1$. Put $L=\iota_u=\sum_i\bar z_i L_i$. Then
$$
 \begin{aligned}
 \mathbb E\|L^{t+1}X\|^2&=(t+1)!\,T_{t+1},\\
 \mathbb E\langle L^t X,\Gamma(R_1(u)) L^t X\rangle
 &= t!\,(E_t+tD_t).
 \end{aligned}
$$
In fact each moment is the sum over matchings of conjugate and unconjugated coordinates with like indices, by phase invariance and $\mathbb E|z_i|^{2a}=a!$. For the squared norm, commuting removals give the same sum for all permutations. In the second line $R_1(u)=\sum_{i,j}z_j\bar z_i G_jG_i^*$. Matching the two marked factors together gives $t!$ copies of $E_t$; matching them to opposite words gives $t^2(t-1)!$ copies of $D_t$ with the indicated index order.

Apply the preceding count at $Z=L^tX$ and take expectations. We obtain $E_t+tD_t\ge 2(t+1)T_{t+1}/p$. Substitution in (6) gives
$$
 T_t^2\le T_{t-1}\left[\left(1+\frac{2(q-t)e}{t}\right)T_t+b_t T_{t+1}\right].
$$
Backward induction yields $T_t\le(A_t+B_t e)T_{t-1}$: the assertion is automatic at $T_t=0$, and otherwise insert the bound at $t+1$ and cancel $T_t$. At $t=1$ this is (5).

## Total excess

For the first inequality in (3), let $s$ count all $d_i>x$. For $s=0,1$ the bound is immediate. Otherwise, if the inequality fails, these $s$ eigenvalues in $(x,c]$ sum to more than $c+(s-1)x$. Since $g$ is decreasing and convex on this interval (write $2g(d)=(2d-1)^{-1}+3(2d-1)^{-2}$), summing its chord from $x$ to $c$ gives
$$
 \sum_{d_i>x}g(d_i)\le g(c)+(s-1)g(x).
$$
For their orthonormal eigenvectors apply (4) and then (5). It follows that
$$
 \sum_{d_i>x}d_i\le A+B\big(g(c)+(s-1)g(x)\big)< c+(s-1)x .
$$
The strict inequality holds at $s=2$ by (2) and the left side of the comparison of affine bounds increases more slowly with $s$ by the other test in (2). This contradiction proves the lemma.

# Proof of the theorem

For a nonnegative triple $j$ of sum $m$, denote the maximal squared volume on unit inputs $X_i$ of degrees $2j_i$ by $F_j$. The paired value is
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
We use [S, Theorem and Restricting the comparison], including the preceding results summarized there. The exact value for least entry one or two follows from the two- and four-particle theorems. A zero gives ratio one by duality. For triples $(3,k,l)$, $k\le l$, [S] proves $F_j=f_j$ except possibly on the following list ($l=m-3-k$):
$$
\begin{array}{c|rrrrrrrrrrr}
 m&29&30&31&32&33&34&35&36&37&38&39\\\hline
 \min k&11&11&10&10&10&10&9&9&9&9&9\\
 \max k&13&13&14&14&15&15&16&16&17&14&13
\end{array} \tag{7}
$$
These intervals are inclusive. In detail, [P] covers $m\le27$ and $k\le6$. The scalar identity [D, Theorem 2] leaves at most 295 pairs after those results. The 231 integer certificates in [S] handle the rest outside (7), using only the restricted moves of that proof.

Suppose (1) fails. At an offending $m$, take a triple maximizing $F_j/f_j$ over **all** triples of least entry at most three. Its ratio exceeds one, so it must be a case in (7). Use $j=(3,k,l)$ in this order, write $F=F_j,\ f=f_j$ and choose a maximizing triple of inputs at positive volume. It cannot be simultaneously paired up to phases since $F>f$.

Use the rational cap tests of [S, Caps at order two]. In particular its removal caps $u_i$ give $U_i=R_2(X_i)\preceq u_i I$. Those tests use the norming equations, $F\ge f$, and exclusion of simultaneous pairing. They do not impose a bound on other ratios.

Take the full list in [S, Certificate rows] in its stated order with just the following two changes:

* For both the scalar and cubic moves use the new comparison set: admit the moved triple $j'$ exactly when $\min j'\le3$. Indeed $F_{j'}\le F f_{j'}/f$, which is precisely what the proof of [S, (3)] needs. The order-six removal blocks [S, (6)] use the bound $F$ itself as before.
* **After the scalar moves and before the square projections**, insert two scalar rows, $i=1,2$ in order. For position $i$ take $q=j_i$, $c=u_i$, and $x=c h_i/100$ from the data. Check $1<x<c$, $0<b_t<1$ and (2). Set $\mu=\binom{2q}2/\binom{2m}2$. The new row is
$$
 (c-\mu)^2(c-x)+(x-\mu)\operatorname{Tr}(U_i-\mu I)^2
              -\operatorname{Tr}(U_i-\mu I)^3. \tag{8}
$$
It is nonnegative by (3). No new coordinates are required: the second moment uses the self trace at order two, and the third uses one of the 35 common cubics of [S].

The first five rows vanish, the next two are $F-f$ and $1$, and all rows after the first five are nonnegative or positive semidefinite. There are no comparison weights.

## Exact finite identities

Read **spectrum.jsonl.gz** as gzip-compressed JSON Lines, in increasing $m$ and then increasing $k$ in (7). Each record has the form $[k,l,V,W,H,Y]$. As in [S], $V$ divided by $10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ and $W$ contains the rational pairs of numerators and denominators for $d_0,d_1,d_2,u_0,u_1,u_2$. The array $H$ gives the two integers $h_1,h_2$ in (8). The integers $Y$ are the multipliers in row order; for matrices read the lower triangle including the diagonal by rows and use the trace product, counting off-diagonals twice.

Check the parameters as above. The three cap tests [S, (4)] in order give 50, 156 and 178 successes. For all 64 records, both thresholds pass the lemma's hypotheses. Check positivity of all scalar multipliers after the first five and of the leading principal minors for every matrix multiplier. Expand the weighted sum of the rows in the $63+2k$ coordinates of [S] and check it is identically zero. In total there are 44,540 integer multipliers, 18,684 strict signs and 5,598 zero coefficients.

The weighted sum at our maximizer would be strictly positive by the term on the constant $1$ and nonnegativity of all remaining contributions. This contradicts the identities and proves (1).

# Verification

**verifyspectrum.py** carries out the rational instructions. Search used numerical semidefinite optimization with orthogonalization and exact linear correction; only rational verification is needed.

**replayspectrum.py** uses transfer coordinates, alternating projections, complementary cubic coordinates and reverse integer elimination as in [S]. For (8) it uses the raw cubic and quadratic with coefficients $-1$ and $x+2\mu$ and constant $(c-x)(c-\mu)^2-\mu^2(\mu+x)\binom{2m}2$. Instead of the backward recursion and slope test it sums the products of the $b_t$ forward and tests each $s$ from two to $\lfloor\binom{2q}2/x\rfloor$ (12,700 counts). Larger counts are impossible by the trace.

**checkspectrum.py** verifies the partition of the 295 cases, all cut permutations, 704 inequalities in 80-digit arithmetic and 862 rejections of wrong thresholds, parameters or multipliers and malformed lengths. It tests the eigenvector calculation on three nonuniform complex examples with singles. For spans of two, three and four modes it expands all ordered words and checks the crossed commutator against direct multiplication, and the Gaussian averages by collecting monomials. These tests are supplementary.

# References

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157), [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
* [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7. For comparison with the asymptotic problem see [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8.
* Zhang and Cui, earlier work for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [S] [The six-particle Yang bound outside 64 possible exceptions](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/six231.pdf) (row formulas and reduction); [D] [Scalar identity and quadrants](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/wide.pdf); [P] [Earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/README.md), including [four-particle reductions](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/fourall.pdf), [two six-forms](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/sixall.pdf), [fourteen and sixteen particles](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/sixteen.pdf) and [six of eighteen](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/sixby12.pdf).
* Same authors. [B] [Two leading eigenvalues](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/balanced48.pdf); [C] [Simultaneous removal estimates in 50 and 52 orbitals](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/cross52.pdf); [W] [Weighted six-particle comparison](https://github.com/DelicateNorman/pc-90157/blob/3da7253287c13a39d003f57aaaf93c3f284051ad/six64.pdf).
