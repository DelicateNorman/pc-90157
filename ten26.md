---
title: "The ten-particle reduction of twenty-six fermions in every even dimension"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** For $m>13$, on arbitrary complex unit twenty-six-forms in $2m$ orbitals, at every even cut $2r$ with $1\le r\le12$ and $r\notin\{6,7\}$,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le\binom{13}r\binom{m-13+r}r\bigg/\binom mr .
$$
Equality occurs precisely at
$$
 P_{13}=\frac{\omega^{13}}{13!\sqrt{\binom m{13}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. This paper does not settle the split into twelve and fourteen particles.

Use ordinary exterior products, orthonormal increasing determinants and inner product linear in the second slot. For a form $V$ of degree $b$ put $R_h(V)=V[h]V[h]^*$, where $V[h]_{IJ}=\langle e_I e_J,V\rangle$ for $|I|=h$, $|J|=b-h$. Thus the reduction in the theorem has trace $\binom{26}{2r}$ as in [Q]. By transposition it suffices to take $r\le5$. For $r=1,2,3,4$ use [R,F,H,E], respectively.

We prove the new case $r=5$, at trace 5311735. Write $l=m-13$ and $j=(5,8,l)$, and let $F$ be the largest squared absolute volume coefficient of $A_0 A_1 A_2$ for complex unit forms of degrees $b_i=2j_i$. Write
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!},\qquad
 f=f_{(5,8,l)}=1287\binom{m-8}5\bigg/\binom m5 .
$$
The common powers $P_{j_i}$ attain $f$ by counting. For fixed last slot the maximum over the first two is the squared top singular value of the ten-particle split of $*A_2$, for signed conjugate complementation $*$. We will prove $F=f$ and simultaneous pairing of every maximizing triple, which implies the theorem. At $14\le m\le27$ use [P], since $(5,8,14)$ is not one of the two exceptions of the initial 54-orbital result.

For $m\ge28$ take a maximizing triple, phased to positive volume. Norming each slot and applying any orbital occupation as a derivation on volume [A] gives
$$
 A_sA_t=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
with $s,t,a$ distinct in the first equation. On two-forms let $L_i$ be half the sum of the actions of $R_1(A_i)$ on the two orbitals, so $L_2=I-L_0-L_1$. Write $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)=I-2L_i+U_i$.

Use just the following moves of one pair from slot $i$ to slot $a$, in order:

| Move | New half-degrees $j'$ | Sharp value from |
|:---|:---|:---|
| $0\to1$ | $(4,9,l)$ | [E] |
| $0\to2$ | $(4,8,l+1)$ | [E] |
| $1\to2$ | $(5,7,l+1)$ | [S] |

For any two-form $g$ let $\iota_g$ be adjoint to multiplication by $g$. With remaining slot $v$, use
$$
 f\|\iota_g A_i\|^2\le F\|\iota_g A_i\|^2
 =\|g A_a A_v\|^2\le f_{j'}\|g A_a\|^2=f_{j'}\|\iota_g(*A_a)\|^2.
$$
Thus
$$
 U_i\preceq\alpha_{ia}D_a,\qquad
 \alpha_{ia}=f_{j'}/f=\frac{j_i(m-j_i+1)}{(j_a+1)(m-j_a)} . \tag{1}
$$
The reverse move $1\to0$ would require the $(6,7,l)$ problem and is not used.

# Spectral estimates at degree 26

For any unit twenty-six-form $Z$ put
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad P=\operatorname{Tr}\rho^2,\qquad
 c=13(m-12)/m,\quad p=\frac{156}{m(m-1)}.
$$
Let $\lambda_i$ be the eigenvalues of $D$; they sum to 325 and are at most $c$ by [R]. We use the simultaneous pair removal estimates of [C,X]. We give the parameters and the changes to those proofs.

## Excess above a higher threshold

Suppose $D\preceq dI$, $1<y<d\le c$. Define $A_{14}=B_{14}=0$ and for $t=13,\ldots,2$
$$
 \beta_t=1-\frac{2(t+1)}{t(m-12+t)},\qquad
 A_t=1+\beta_t A_{t+1},\qquad B_t=\frac{2(13-t)}t+\beta_t B_{t+1}.
$$
Here $0<\beta_t<1$. For $s\ge2$ eigenvalues above $y$, counted with multiplicity, [C, One eigenvector, Keeping the diagonal at the first step] gives
$$
 \sum_{\lambda_i>y}\lambda_i\le
 1+A_2+(B_2+24-24/s)\sum_{\lambda_i>y}h(\lambda_i),
 \qquad h(z)=1/(4(z-1)).
$$
Indeed the eigenvector estimate there requires only $\lambda_i>1$, and the estimate of the first crossed term uses the remaining particle number 24. Here $A_2$ denotes the recurrence value, not a slot of the triple. If the following polynomial has positive coefficients in powers of $s-2$,
$$
 s[d+(s-1)y-1-A_2]-[s(B_2+24)-24]\big[h(d)+(s-1)h(y)\big], \tag{2}
$$
then
$$
 \sum_i(\lambda_i-y)_+\le d-y,\qquad
 \operatorname{Tr}[(D-pI)^2(D-yI)]\le(d-p)^2(d-y). \tag{3}
$$
For if the excess bound fails, the sum above $y$ exceeds $d+(s-1)y$, so the secant of the decreasing convex function $h$ bounds its sum by $h(d)+(s-1)h(y)$, contradicting (2). Counts 0 and 1 need only the cap. The trace bound follows since $p<1<y$.

For every $m\ge400$ we can take $d=c$, $y=22/5$. To verify this, let
$$
 \bar A_t=(14-t)(m-13+t)/m,\qquad B=\sum_{t=1}^{13}2(13-t)/t=785633/13860 .
$$
Then $\bar A_t-1-\beta_t\bar A_{t+1}=2(13-t)/(tm)$ and $1+\bar A_2=c+24/m$. Each prefix product of the $\beta_t$ starting at 2 of length at most 11 is at least $1-33/390>9/10$. Thus
$$
 \bar A_2-A_2\ge\frac{2}{m}\frac9{10}(B/2-12)>24/m .
$$
Use $1+A_2\le c$, $B_2+24\le B$ and $c\ge1261/100$. It suffices that
$$
 s(s-1)y-(sB-24)\big[h(1261/100)+(s-1)h(y)\big]
$$
be positive. Its coefficients, in ascending powers of $s-2$, are
$$
 166620767/547109640,\qquad 1357294901/1094219280,\qquad 218747/942480 .
$$

## A lower threshold with a purity correction

For $m\ge400$ we claim
$$
 \operatorname{Tr}[(D-pI)^2(D-4I)]
 \le(c-p)^2(c-4)+100\left(P-\frac{338}m\right). \tag{4}
$$
The correction is nonnegative since $\operatorname{Tr}\rho=26$. Let $s$ now count eigenvalues above 4, relabeled first. For $s=0,1$ use the cap alone. Otherwise $2\le s\le81$. Put $P_s^*=(85+8(s-1))/100$.

If $P\ge P_s^*$, put $g(z)=(z-p)^2(z-4)$. It is increasing and convex on $[4,c]$. Use $g(z)\le g(y)$ through $y=22/5$ and its secant up to $c$ thereafter. By (3) the sum of the positive terms is at most $g(c)+(s-1)g(y)$. This suffices since $g(y)\le y^2(y-4)<8$ and $338/m<85/100$.

If $P<P_s^*$ take the corresponding orthonormal eigenvectors $v_i$ and $E=\sum_{i=1}^s R_1(v_i)$. Then
$$
 E\preceq e I,\quad e=s/12,\qquad E\preceq\frac{\min(25,s)}4\rho . \tag{5}
$$
The first is the single eigenvector bound $R_1(v_i)\preceq h(\lambda_i)I$ of [C]. Contracting one common index in $4\sum_i v_i v_i^*\preceq D$ gives the coefficient $25/4$ as in [X]. To see the other coefficient, let $w_i=\iota_{v_i} Z$. For any unit orbital $a$ the eigenvector equation gives, in any orthonormal basis $(e_b)$,
$$
 \lambda_i^2\|\iota_a v_i\|^2
 =\sum_b|\langle e_b w_i,\iota_a Z\rangle|^2
 \le \|w_i\|^2\|\iota_a Z\|^2
 =\lambda_i\|\iota_a Z\|^2 .
$$
Indeed contraction onto $ae_b$ evaluates the eigenvector equation in that direction; multiplication of an orbital by $w_i$ has norm at most $\|w_i\|$ by extending that orbital to a basis. Thus $\lambda_i R_1(v_i)\preceq\rho$, giving (5).

For words $J$ of length $t$ in the commuting removals $\iota_{v_i}$ let $Z_J$ be the result of the removals. Use
$$
 T_t=\sum_{|J|=t}\|Z_J\|^2,\qquad E_t=\sum_{|J|=t}\langle Z_J,\Gamma(E)Z_J\rangle ,
$$
where $\Gamma(E)$ sums the one-body actions. The empty word gives $T_0=1$ and $E_0=\operatorname{Tr}E\rho$. The even and odd argument [X, (4) and following] gives
$$
 T_t^2\le T_{t-1}(T_t+T_{t+1}+E_t/t),\qquad E_t\le \gamma_t E_{t-1}\quad(1\le t\le13),
$$
where $\gamma_{13}=0$, $\gamma_t=1+\gamma_{t+1}+(25-2t)e/t$ for $t=12,\ldots,1$. Indeed the second inequality propagates the first applied to each single contraction in degree 25, where the one-body cost after $t$ pair removals is at most $(25-2t)e$ times the corresponding mass.

If $\sum_{i=1}^s\lambda_i>c+4(s-1)$, start with
$$
 r_1=1261/100+4(s-1),\quad a_0=1,\quad u_0=\min(25,s)P_s^*/4 .
$$
For $t=1,\ldots,13$ take
$$
 a_t=a_{t-1}r_t,\qquad u_t=\gamma_t u_{t-1},\qquad
 r_{t+1}=\frac1{10000}\left\lfloor10000\left(r_t-1-\frac{u_t}{t a_t}\right)\right\rfloor .
$$
All $r_t$ through $r_{14}$ are positive for each of the 80 counts, by direct rational calculation; the least $r_{14}$ is $10669/5000$ at $s=2$. Since $E_0=\operatorname{Tr}E\rho\le u_0$ by (5) and $T_1>r_1$, the bounds and downward rounding give $E_t\le u_t$, $T_t\ge a_t$ and $T_t/T_{t-1}\ge r_t$ inductively: the next ratio is at least the previous ratio minus $1+E_t/(tT_t)$. This contradicts $T_{14}=0$. Hence the total positive excess above 4 is at most $c-4$, giving (4) also for smaller purity.

# The finite interval

For $28\le m\le399$ suppose there is a maximizing triple which is not simultaneously paired. We exclude it with an exact positive combination. We use [A, Caps at order two and Certificate rows] and [S, A positive combination], including the definitions and proofs of the rows there. We specify the complete changes to [S].

Each successive decompressed line of **steps58.jsonl.gz** is $[H,m,b,V,W_0,d_0',J,y']$, with
$$
 H=6\quad(28\le m\le79),\qquad H=4\quad(80\le m\le399).
$$
Read $V/10^9$ as $(\sigma,\eta_0,\eta_1,\eta_2)$ and the six rational pairs of $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$. Apply the overlap and cap tests of [A, (4)] at $q=j_i$ and $q=m-j_i$, respectively, with the same $\eta_i$, to obtain
$$
 D_i\preceq d_i I,\qquad U_i\preceq u_i I.
$$
These tests use the nonpairing hypothesis and $F\ge f$. Take $y=b/10$ and $d=d_2$ in (2); the required strict coefficient signs and $1<y<d\le c$ hold in every record. Use $Z=*A_2$ in (3), so $D=D_2$.

Use [S] at $j=(5,8,m-13)$, with threshold $f$ and the three moves of (1). More explicitly:

1. Use the same five equations, then $F-f$, then 1. Append $w_i,Q_i$ alternating for increasing odd $1\le i<b_s$ at each pair $(s,t)=(0,1),(0,2),(1,2)$ in turn. Here $b_s\le b_t$, $b_s+b_t\le2m$. Use $M_h$ for $1\le h\le H$, on positions 0 and 1 for $h=1$ and all three positions otherwise.
2. For each omitted position $a=0,1,2$ append the same compressed $K_2(a)$, the full $K_4(a)$, and if $H=6$ the full $K_6(a)$. The latter uses the identical removal formula of [S] with $h=6$ and $\lambda=f_{(3,j_a,m-j_a-3)}$, valid by [H] for the order-six multiplication operator. All degrees here satisfy $h\le b_i,2m-b_i$.
3. For each $a$ in order use the same centered joint and cubic rows of [S]: its eight-by-eight congruence, then its five six-by-six tests, then the six-by-six tests for moves into $a$ from (1), in table order. These use the centered $U_2$, as in [S].
4. Append the final scalar $(d-p)^2(d-y)+\operatorname{Tr}[(D_2-pI)^2(yI-D_2)]$ by (3). It uses only the same traces, since $D_2=-I+U_2+2L_0+2L_1$.

Multiply each entry of $y'$ whose zero-based index does not belong to $J$ by $d_0'$. The resulting integers are multipliers, using row order and lower triangles row by row for matrix multipliers. In trace products count off-diagonals twice. In each record the sum vanishes identically in the trace coordinates. There are 36 mixed traces, 35 real cubics and the constant, plus the self traces at each position through order $H$, with self symmetry identifying order six with order four on the ten-form. Thus the coordinate count is 89 at $H=6$ and 84 at $H=4$. The first five multipliers are free; every subsequent multiplier is strictly positive or positive definite. The strictly positive contribution of the constant row makes this impossible at a nonpaired maximizer. Thus $F=f$ and every maximizing triple is simultaneously paired.

# The interval $m\ge400$

Here work on any maximizing triple. Use the ordinary caps $u_i=j_i(m-j_i+1)/m$, $d_i=(j_i+1)(m-j_i)/m$ from [R]. Take **the rows of [C, Rows of the identity]** in their exact order before the final scalar, setting $k=8$, $l=m-13$, and using only the moves in (1). No comparison by a joint maximum ratio is needed. To specify this different list precisely:

* Use the five equations and $F-f$, then the odd $w_i,Q_i$ in the same order as in the finite interval. Do not append a constant row.
* Use $M_1$ on positions 0 and 1, the compressed $M_2$, all of $M_3$ and the compressed $M_4$ as in [C]. Then for each $a$ take the compressed $K_2(a)$ and the single quadratic form on $K_4(a)$ there.
* For each $a$ in order, take the four-dimensional joint compression, the two-dimensional test on $U_a$, the four three-dimensional tests and then the three-dimensional tests for moves into $a$ from (1), in table order. In particular the third centered two-body operator in [C] uses the **complement** $D_2$.
* With $Z=*A_2$, $D=D_2$, append the nonnegative scalar from (4):
$$
 (c-p)^2(c-4)+\operatorname{Tr}[(D_2-p I)^2(4I-D_2)]
 +100\left(T_1(2,2)-\frac{b_2^2}{2m}\right).
$$
Here $T_1(2,2)=\operatorname{Tr}R_1(A_2)^2$, not a removal word sum. Since $R_1(*A_2)=I-R_1(A_2)$, subtracting the scalar part gives the same squared norm in either orientation.

The decompressed **tail58.json.gz** contains 199 polynomial multipliers in $m$, in the indicated order, constant coefficient first in each list, empty for zero. Reflect lower triangles as above. In the same 84 coordinates as at $H=4$ the sum is identically zero over the rational function field. In each multiplier matrix after the five equations, substitute $m=400+z$. The constant coefficient is positive definite and all higher coefficients are positive semidefinite, with scalars treated as one-dimensional. Thus each multiplier is positive definite on the entire interval and every nonnegative scalar row must vanish. In particular $F=f$.

For $(s,t)=(0,1)$ or $(0,2)$ the ten vanishing odd projection rows $w_i,Q_i$ determine all ten $T_i(s,t)$ with $T_0=1$. Indeed their determinants in those coordinates are quotients of coprime polynomials of degrees $(13,13)$ and $(15,40)$ respectively; in all four polynomials the constant after substitution is nonzero and all coefficients have its weak sign. Thus both trace lists agree with those of the paired trial, itself now a maximizer and subject to the same identity. By [H, Rigidity from mixed traces, Lemma] all maximizing triples are simultaneously paired. This finishes the proof.

# Reproduction

Use Python 3.12 with assertions enabled, python-flint 0.9.0 for symbolic arithmetic and SymPy 1.14.0 and NumPy for supplementary tests. The replays allow optional gmpy2. Leave the data compressed.

* **verifysteps58.py** checks all 372 records in the original traces. There are 216,576 multipliers, 74,064 positive scalars or leading minors and 31,508 zero coefficients. The values of $10y$ are 45 through $m=32$, 44 through $m=49$, then 43. **replaysteps58.py** rebuilds the rows in mixed transfer weights and complementary generators as in [S], verifies move ratios from the actual triples, and checks (2) at every possible integer count allowed by the trace.
* **verifytail58.py** checks the spectral constants, the two determinants, 7,744 coefficient matrices and the identity over rational functions. The row denominator has degree 54 and the cleared entries have degree at most 58. The denominators in the original definitions are nonzero by their formulas. The highest multiplier degree is 125.
* **replaytail58.py** uses the other coordinates of [C], scalar polarization and reverse elimination. It also propagates the odd-degree estimate without rounding. The transfer change adds at most 16 degrees and the cubic change has constant coefficients. Thus the cleared identity has degree at most $125+58+16=199$. The replay checks all 84 coefficients at 200 points starting at 400, and 8,694 sign matrices by forward differences. This basis is nonnegative on the nonnegative integers.
* **checksteps58.py** and **checktail58.py** add move checks, 4,092 high-precision inequalities, 7,732 rejections of modified inputs and independent determinant checks using six even weights as in [C]. They also test paired powers, complex commutators, disjoint products and the two contractions of (5) on a complex input. These are supplementary.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/ridge.pdf), Theorem 1.
* [E] [Eight out of twenty-two, twenty-four and twenty-six](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/band789.pdf).
* [P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/README.md), including all cuts through 52 orbitals.
* [C] [The Yang pairing bound for every even reduction of twenty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/close56.pdf).
* [S] [The ten-particle split of 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/steps57.pdf).
* [X] [Every even reduction of 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/d41752f18bb4778a07d923c03a6b73b8740d2d31/exact66.pdf).
