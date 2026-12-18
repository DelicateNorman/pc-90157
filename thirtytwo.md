---
title: "Yang pairing for thirty-two fermions in two new ranges"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

Let $\Psi$ be a unit $32$-form on $\mathbb C^{2m}$, with increasing determinants orthonormal, inner product linear in its second argument and ordinary exterior multiplication. For a $b$-form $A$ write, with $|I|=h$ and $|J|=b-h$,
$$
 A[h]_{I,J}=\langle e_I\wedge e_J,A\rangle,\quad
 R_h(A)=A[h]A[h]^* .
$$

**Theorem.** For $1\le r<16$, if $17\le m\le27$, $56\le m\le69$ or $m\ge40000$, then
$$
 \max_{\|\Psi\|=1}\lambda_{\max}(R_{2r}(\Psi))
 =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
The trace in this convention is $\binom{32}{2r}$ as in [Q]. All maximizers are
$P_{16}$ up to orbital unitaries and phase, where
$$
 \omega=\sum_{i=1}^m e_{2i-1}\wedge e_{2i},\qquad
 P_j=\omega^j/(j!\sqrt{\binom mj}).
$$
No constraint on the type of the competing state is imposed.

The range through $m=27$ is already proved in [U]. The two additional ranges are **112 to 138 orbitals** and **at least 80000 orbitals**, even only. The proof uses [T], covering all even cuts through thirty particles in all allowed even dimensions. This does not settle all dimensions at 32 particles or the general conjecture. A new ingredient for the unbounded interval is a weighted pair-removal estimate. It lowers the cubic spectral cutoff from $5$ to $27/10$ at an explicit cost in one-body purity.

# Comparing cuts at the same dimension

Fix $m$ in either new range. For nonnegative triples summing to $m$, write $F_j$ for the maximum squared modulus of the volume coefficient in the product of three unit forms $A_i$ of degrees $b_i=2j_i$. Let $*$ be signed conjugate complementation in the chosen volume basis. The trial value on common pairing powers is
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
These quantities are symmetric. At $j=(r,16-r,m-16)$, norming the first two positions for fixed $*A_2=\Psi$ gives the top squared singular value of $\Psi[2r]$, hence the two quantities are the left and right sides in the statement. Every maximizing state occurs as such a last input after complementation [T,A].

Use transposition and [R,F,H] for cuts with $\min(r,16-r)\le3$. Choose any $r=4,5,6,7,8$ attaining the largest $F_j/f_j$ among these five. Put $F=F_j,f=f_j$. Suppose a maximizing triple is not simultaneously paired up to phases. Take positive volume. Norming and the one-body derivation on volume [A] imply
$$
 A_s A_t=\sqrt F\,*A_a,\qquad
 \sum_i R_1(A_i)=I
$$
for distinct $s,t,a$. The proof does not need equal inputs at the middle cut.

For a move of $l$ pairs from $s\in\{0,1\}$ to another position $a$, with new triple $j'$, use
$$
 R_{2l}(A_s)\preceq (f_{j'}/f) R_{2l}(*A_a).
$$
Indeed $F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le F_{j'}\|g A_a\|^2$ for every $2l$-form $g$, with $\iota_g$ adjoint multiplication. Complementation gives $\|g A_a\|=\|\iota_g(*A_a)\|$. For $a=2$ the other entries after the move sum to $16-l\le15$; use [T]. For $a<2$ use the selection of $r$ or a solved cut, including permutations. Thus $F_{j'}/F\le f_{j'}/f$ without assuming sharpness of any open neighbor.

At order two set $U_i=R_2(A_i),D_i=R_2(*A_i)$. Denote the caps on $D_i,U_i$ by $d_i,u_i$, respectively. On the finite interval apply [A, Caps at order two] with $\sigma,\eta_0,\eta_1,\eta_2$ equal to $V/10^9$ and the rational pairs of $W$ giving the upper eigenvalue bounds on the three $D_i$, then the three $U_i$. For the unbounded interval use ordinary bounds $(j_i+1)(m-j_i)/m$ and $j_i(m-j_i+1)/m$, except that we decrease the one on $D_2$ by $330/m^2$. For this improvement use
$$
 \sigma=1-11/(2m),\qquad \eta_2=1-14/m
$$
in [A], including its complementary test III. For the polynomial tests here and below substitute $m=10000+x$ in numerator and denominator of each required strictly positive difference, and check a positive constant and nonnegative higher coefficients. The overlap tests only need $F\ge f$ and the nonpairing assumption.

# Excess at degree 32

Write $Z=*A_2$, $D=D_2$, $d$ its above cap and $p=240/[m(m-1)]$. On the finite interval let $x=e/10$ from the data, on the unbounded interval $x=5$. In both cases
$$
 \sum_i(\lambda_i(D)-x)_+\le d-x . \tag{1}
$$

Here are the details of the degree change in [B]. Set $a_{17}=B_{17}=0$ and descend from $i=16$ to $2$ using
$$
 h_i=1-\frac{2(i+1)}{i(m-15+i)},\qquad
 a_i=1+h_i a_{i+1},\qquad B_i=2(16-i)/i+h_i B_{i+1}.
$$
Check $0<h_i<1$, $1<x<d\le16(m-15)/m$ and positivity of all coefficients in powers of $s-2$ of
$$
 s[d+(s-1)x-1-a_2]-[s(B_2+30)-30]\,[g(d)+(s-1)g(x)],\quad
 g(z)=\frac{1}{4(z-1)} .
$$
If (1) failed, there would be $s\ge2$ modes above $x$ with sum $T_1>d+(s-1)x$. Put $e'=\sum_{j=1}^s g(\lambda_j)$. By convexity and the negative slope of the chord, $e'\le g(d)+(s-1)g(x)$. The single-mode estimate [B, One eigenvector] gives $R_1(g_j)\preceq g(\lambda_j)I$ for the corresponding unit modes $g_j$. For ordered removals with these modes [S, (6) and following] gives $T_2\le(a_2+B_2 e')T_1$ with eligible pair count $m-16+i+1$. At the first step retain the diagonal as in [B], bounding each crossed one-body action on the remaining 30 particles by 30 times its one-particle norm. With $w_j=\sqrt{\lambda_j g(\lambda_j)}$ we obtain
$$
 T_1^2\le T_1+T_2+30\sum_{i\ne j} w_i w_j
 \le T_1+T_2+30(1-1/s)e'T_1 .
$$
This contradicts the polynomial test. On the finite interval use the immediate consequence
$$
 (d-p)^2(d-x)+\operatorname{Tr}[(D-pI)^2(xI-D)]\ge0
$$
since above $x$ each squared factor is at most $(d-p)^2$. For the unbounded interval we now derive a stronger row.
# A weighted moment inequality for pair removals on 32 fermions

Let $Z$ be a complex unit $32$-form on $2m$ orbitals with $m\ge10000$.
Use the unnormalized reductions, $D=R_2(Z)$, $\rho=R_1(Z)$ and $P=\operatorname{Tr}\rho^2$.
Take $639/40\le d\le16$ and suppose
$$
 \sum_i(\lambda_i-5)_+\le d-5,
$$
where $\lambda_i$ are the eigenvalues of $D$ in decreasing order.
Put $y=27/10$ and $0\le v\le y$. Then
$$
 \operatorname{Tr}[(D-vI)^2(D-yI)]
 \le (d-v)^2(d-y)+300(P-512/m). \tag{W}
$$
Here $P\in[512/m,32]$ by the trace and the single-orbital occupation bound. In our application $v=240/[m(m-1)]$. Only the hypothesis at 5 and the size of the particle space are used.

## Weighted recursions

Use any finite orthonormal family $g_j$ of two-forms with weights $w_j\in[0,1]$, all except possibly the first at most $a\in(0,1]$. Write
$L_j=\sqrt{w_j}\,\iota_{g_j}$,
$E=\sum_j w_j R_1(g_j)$, $H=\sum_j L_j^*L_j$.
For any input $V$ of degree $b$, form $V_I$ by the ordered word $I$ in the commuting $L_j$, and write
$$
 T_i=\sum_{|I|=i}\|V_I\|^2,\quad
 E_i=\sum_{|I|=i}\langle V_I,\Gamma(E)V_I\rangle,\quad
 C_i=\sum_{|I|=i-1,j}w_j\|L_j V_I\|^2 .
$$
The symbol $\Gamma$ denotes the one-body action summed over particles.
For $1\le i\le\lfloor b/2\rfloor$,
$$
 T_i^2\le T_{i-1}(C_i+T_{i+1}+E_i/i),\qquad
 C_i\le\min\{T_i,aT_i+(1-a)\lfloor(b-2i+2)/2\rfloor T_{i-1}\}. \tag{A}
$$

Indeed the commutator and Gaussian average of [S, (6) and following] work with the two-forms $\sqrt{w_j}g_j$. In the Cauchy estimate with $HV_I$ the scalar part of $[L_j,L_k^*]$ is $w_j\delta_{jk}$, giving $C_i$ rather than $T_i$. With $G_j$ the skew coefficient matrix of $\sqrt{w_j}g_j$, the subtracted term is
$$
 D_i'=\sum_{|I|=i-1,j,k}
 \langle L_j V_I,\Gamma(G_kG_j^*) L_k V_I\rangle .
$$
For independent standard complex Gaussians $z_j$ and $u=\sum_j z_j\sqrt{w_j}g_j$, the expectation of the one-body action of $R_1(u)$ on $\iota_u^i V$ is $i!(E_i+iD_i')$, by Gaussian matching: pairing the two factors in $R_1(u)$ with each other gives $i!$ copies of $E_i$; pairing each into the opposite word gives $i^2(i-1)!$ copies of $D_i'$. Positivity gives the first bound. For the second, separate the first mode. For a unit two-form on degree $p$ the squared norm of removal is at most $\lfloor p/2\rfloor$: use its canonical pair basis and Cauchy on the sum over pairs for each output; each input determinant contains at most that many whole pairs. This argument includes odd degrees.

Assume $E_0(Z)=\operatorname{Tr} E\rho\le cP$, $E\preceq c\rho$, and let $\gamma(l)$ bound the norm of $\Gamma(E)$ on degree $l$. For $P\le P_+$ one can take
$$
 \gamma(l)=c\min\{l,\sqrt{lP_+}\}
$$
by diagonalizing $\rho$ and adding its largest $l$ eigenvalues.

Apply (A) on degree 31. Set $B_{16}=0$ and descend from $i=15$ to 1 using
$$
 u_i=a+B_{i+1}+\gamma(31-2i)/i,\qquad
 B_i=\min\{1+u_i-a,\,(u_i+\sqrt{u_i^2+4(1-a)(16-i)})/2\}.
$$
Then $T_i(V)\le B_i T_{i-1}(V)$: the first term uses $C_i\le T_i$, and the second solves the quadratic from the other bound in (A). A zero mass propagates. Diagonalize $E$ and commute each one-orbital removal through the words. Summation over the eigenbasis with the eigenvalues of $E$ as weights gives $E_i(Z)\le B_i E_{i-1}(Z)$ for $1\le i\le16$.

To exclude $T_1(Z)>t_1$ set $z_0=cP_+$ and iterate, for $i=1,\ldots,16$,
$$
 z_i=\min\{\gamma(32-2i),B_i z_{i-1}/t_i\},\qquad
 t_{i+1}=t_i-\min\{1,a+(1-a)(17-i)/t_i\}-z_i/i .
$$
Here $T_0=1$. As long as the $t_i$ stay positive, $T_i/T_{i-1}\ge t_i$ and $E_i/T_i\le z_i$ by (A): divide the first inequality there by $T_{i-1}T_i$ and apply the upper bound on $C_i/T_i$. Thus $t_{17}>0$ contradicts $T_{17}=0$.

## Eigenvector weights and interval checks

For an orthonormal eigenbasis $g_j$ we have
$$
 \lambda_j R_1(g_j)\preceq \rho,\qquad
 \sum_j\lambda_j R_1(g_j)=31\rho .
$$
For the first inequality contract the eigenvector equation for $D$ on one orbital: the result before division by $\lambda_j$ is contraction of the one-orbital removal of $Z$ against $\iota_{g_j}Z$ on the remaining 30 indices, and the resulting norm is bounded by the product of the norms (dualize the output against a unit one-form; wedging by it has norm one). For $\lambda_j=0$ the inequality is immediate. The second follows by counting the choices of the other contracted index.

If $P\le 3/5$, take the $s$ modes above $y$, all with weight 1. Counts 0 and 1 use just the cap. Otherwise $2\le s\le183$ by $\operatorname{Tr}D=496$. Take $c=\min(31,s)/y$, $a=1$, $P_+=3/5$. Also take the minimum of $\gamma(l)$ with $ls/[4(y-1)]$ using the single-mode bound [B]. Use $t_1=639/40+(s-1)y$. This proves $\sum(\lambda_i-y)_+\le d-y$ and hence (W).

For $P\ge3/5$ use all modes with
$$
 w_j=\frac{\lambda_j(\lambda_j-y)_+}{d(d-y)} .
$$
These weights are in $[0,1]$ since $\lambda_j\le d$. The hypothesis at 5 gives $\lambda_2\le(d+5)/2\le21/2$. Hence, with $d_0=639/40$, use
$$
 a=\frac{(21/2)(21/2-y)}{d_0(d_0-y)},\qquad
 c=\frac{31(5-y)+11}{d_0(d_0-y)} .
$$
Indeed split $(\lambda-y)_+\le(5-y)+(\lambda-5)_+$. The sum rule gives the first term and the individual bounds give the second:
$$
 d(d-y)E\preceq 31(5-y)\rho+\sum_j(\lambda_j-5)_+\rho
 \preceq [31(5-y)+11]\rho .
$$
For $j=60,\ldots,3199$ take
$$
 P_-=j/100,\quad P_+=(j+1)/100,\qquad
 t_1=d_0+\frac{300(P_--512/10000)}{16(16-y)}.
$$
This shows $T_1\le d+300(P-512/m)/[d(d-y)]$ throughout the closed interval. Since $d(d-y)T_1=\sum_j\lambda_j^2(\lambda_j-y)_+$, discarding negative terms and using $(\lambda-v)^2/\lambda^2\le (1-v/d)^2$ above $y$ gives (W).

For the rational computation use $S=10^8$. Round each square root of $x$ up by $(1+\lfloor S\sqrt x\rfloor)/S$. Round the resulting bounds $\gamma,B_i,z_i$ up to multiples of $1/S$, and each new $t_{i+1}$ down to such a multiple. Only $t_1,z_0$ are initialized exactly. The minima of $t_{17}$ on the two lists are $75404059/S$ and $21736223/S$.

# Positive combinations

Use [W, Inequalities at a maximum] for the row definitions and proofs, with the current degrees and caps; also [E] for the self projections and [A] for the full cubic groups. We detail the selections. Put
$$
 T_h(i,j)=\operatorname{Tr} R_h(A_i) R_h(A_j),\quad
 S_h(i,j)=\sum_{q=0}^{\min(b_i,b_j)}(-1)^q\binom{b_j-q}h T_q(i,j).
$$
Here $T_0=1$, $T_h(i,i)=T_{b_i-h}(i,i)$, $F=S_0(0,1)$. Use equations in the order $\sum_j T_1(i,j)-b_i$ for $i=0,1,2$ then $S_0(i,2)-F$ for $i=0,1$. Use mixed pairs $01,02,12$ in that order, recursive mixed transfer weights $w_h$, rectangular projection norms $Q_h$, square projection Grams $M_h$ and removal Grams $K_h(a)$ exactly as in [W]. The removal Gram uses the leading block $[G-(F-f)\nu\nu^t/D_0']/f$ of [W]. The operator cap there at order two is the cap on $D_a$; for order $h>2$ use
$$
 \binom{m-j_a}{h/2}\binom{j_a+h/2}{h/2}\bigg/\binom m{h/2}.
$$
Orders four and six use [F,H]. Higher orders use only $a<2$ and $h<2j_{1-a}$, so that $h/2+j_a\le15$ and [T] suffices. The two- and four-particle compressions are the ones displayed in [W]. Use the one-pair comparisons from every other short position $i\in\{0,1\}$ into $a$, in increasing donor order, for the final sandwiches in each cubic group.

## Finite interval

The 70 lines of **cuts32.jsonl.gz** are $[r,m,e,V,W,D',J,Y]$, increasing first in $m$ and within each $m$ in $r$.

1. Append to the five equations $F-f$ and $1$, then the mixed $w_h,Q_h$ alternating from zero through the smaller degree for each pair.
2. In order $0\to1,0\to2,1\to0,1\to2$, take the moves at $h=4,6$ and trace the operator difference (right minus left) against $R_h(A_i)$ for $i=0,1,2$. When $j_s-h/2=1$, use the stronger coefficient $d_t/f$ with $d_t$ the upper cap on $D_t$: norm the degree-$(2m-2)$ product $g A_a A_t$ by inserting a unit two-form $z$ and use $\|z A_t\|^2\le d_t$ on the unchanged input.
3. **Only if $r<8$**, append $f_{(r,r,m-2r)}-S_0(0,0)$, valid by [T]. Take self $w_h$ on $A_0,A_1,Z$ in order, even indices from zero through degree, then $M_h(Z,Z)$ from $2j_1+1$ through 32. As in [E], use
$$
 T_h(2,2)=\sum_{i=0}^h\binom{2m-64}{h-i}\operatorname{Tr} R_i(Z)^2
$$
   by double complementation. Use self reversal on $Z$.
4. Take $M_1$ on 0,1, then $M_h$ on all positions from two through $2r$, then on 1,2 from $2r+1$ through $2j_1$ (empty at $r=8$). For $a=0,1,2$ take compressed $K_2(a)$ followed by full $K_4(a),K_6(a)$. Take the three **full** cubic groups of [E] (centered joint Gram of size eight, five sandwiches of size six, then the one-pair sandwiches of size six). End with the finite spectral row following (1).

Multiply entries of $Y$ outside zero-based $J$ by $D'$. Read the resulting integer multipliers as the lower triangle by rows in each matrix block and reflect. The five equations have unrestricted coefficients. All other multipliers, including scalars, are positive definite by integer elimination. The trace pairing, counting off-diagonal entries twice, gives zero in every coordinate including the constant. There are 57,316 entries, 26,726 strict signs and 7,840 zero coefficients.

## Unbounded interval

Here use **tail32.json.gz**, five lines $[r,Y]$ in increasing $r$, each entry of $Y$ an integer polynomial in $m$ in ascending coefficient order. Use the same multiplier conventions, with no denominator step.

1. Append $F-f$ after the equations, then $w_h,Q_h$ alternating on increasing **odd** indices through the smaller degree for each mixed pair. Append $1$.
2. Set $\mathcal H_s=\{h\text{ even}:4\le h<b_s,\ \min(h,b_s-h)\le2r\}$ for $s=0,1$. For each such $s$, for increasing $h\in\mathcal H_s$, use the move $s\to2$ at order $h$ tested against $R_h(A_i)$ for $i=0,1$ subject to $h\le b_i$. Use the ordinary coefficient $f_{j'}/f$ throughout.
3. Take the square projection Grams on $0,1$ at order one, on all positions at orders two through four, and on $0,1$ at orders five through $2r$. Compress at all even orders as in [W].
4. For $a=0,1,2$ take, if $a<2$, the first diagonal of $K_h(a)$ for increasing $h\in\mathcal H_{1-a}$, then for every $a$ the two-by-two compression of $K_2(a)$ and scalar compression of $K_4(a)$.

5. Take the three **compressed** cubic groups of [W] with the one-pair moves specified above (as in [D]). Finally take right minus left of (W) with $v=p$, using $P-512/m=T_1(2,2)-2j_2^2/m$ since $R_1(Z)=I-R_1(A_2)$. The cap $d=16(m-15)/m-330/m^2$ satisfies $639/40<d<16$.

For each cut clear the common positive denominator of the rows (check positivity by translation as for the scalar caps). Multiply by $Y$ and check zero identically in each coordinate. For each multiplier block $B$ after the first five equations, let $d_i=\deg B_{ii}$, $d'=\max_i d_i$, $e_i=d'-d_i$. Check $d_i\ge0$. As in [D], balance degrees by a diagonal congruence.

* If all $e_i$ are even take $H_{ij}(m)=m^{(e_i+e_j)/2} B_{ij}(m)$. Check degree at most $d'$ and every coefficient matrix of $H(40000+z)$ through degree $d'$ positive definite.
* Otherwise set $m=t^2$ and take $H_{ij}(t)=t^{e_i+e_j} B_{ij}(t^2)$. Check degree at most $2d'$ and every coefficient matrix of $H(200+z)$ through degree $2d'$ positive definite. This covers all real $t\ge200$.

These checks imply positive definiteness throughout, including the left endpoint. Exact counts are:
$$
\begin{array}{c|rrrrr}
 r&|Y|&\max\deg Y&\text{blocks}&\text{identities}&\text{sign matrices}\\\hline
 4&241&233&102&92&22721\\
 5&255&211&114&97&22858\\
 6&263&209&120&100&23993\\
 7&271&242&126&102&29717\\
 8&278&247&131&104&31568
\end{array}
$$

Thus in either range the postulated maximizer gives a sum of nonnegative terms, with strictly positive contribution from the constant row, in a zero identity. This is a contradiction. If the largest ratio were greater than one its maximizer would be nonpaired. Hence all ratios are one by the pairing trial. Every tested cut now qualifies as a largest ratio, so applying the same argument at each rules out any nonpaired maximizer. Complementing the last slot proves the classification for states.

# Verification and limits

Use Python 3.10 or later with assertions enabled, python-flint for polynomial arithmetic and preferably gmpy2 for transfer checks. Keep the repository's earlier imports and all proof data compressed.

~~~sh
python3 -B verifycut32.py
python3 -B replaycut32.py
python3 -B checkcut32.py
python3 -B verifytail32.py
python3 -B replaytail32.py
python3 -B checktail32.py
python3 -B weightedcheck32.py
~~~

The raw calculation uses trace coordinates and one-body lifts. The replay uses transfer weights and the first two complementary reductions as cubic generators, obtains matrix entries by polarization, translates monomials individually, and eliminates from the opposite corner. It checks the unbounded identities at 445 half-dimensions per cut, from 40000 to 40440 and at 42000, 50000, $10^6$, $10^{10}$, in addition to the symbolic identities in the first program. No inference from finitely many sample signs is needed.

The moment check **p16spec.py** is invoked by the polynomial verifier. The independent **repweight.py** uses the product of odd bounds from each possible earlier step, larger rounding denominator and 4,020 high-purity intervals of width $1/128$, starting at $76/128<3/5$. The controls check paired rows with ordinary caps, disjoint determinants for the finite moves and corrupted certificates. The test of (A) uses complex forms in degrees 31 and 32, unequal squared mode norms, and a six-particle check of Gaussian matching by a finite quadrature.

In discovery, higher transfer orders alone did not fill the gaps. Bounding the new cubic by a square-trace estimate was too expensive in purity. The weighted version retains a coefficient below one on every mode but the first in the scalar part of the commutator. For the polynomial search we scaled the third and fourth self traces in complementary coordinates separately. Fits on sparse grids could pass at the nodes and fail between them. The proof uses only the final exact checks above.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, earlier parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [U] [Every cut through 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/tangent54.pdf).

* [T] [Every cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/complete30.pdf).

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/fourall.pdf).

* [H] [Six-particle theorem and rigidity](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/ridge.pdf).

* [A] [Caps and full cubic groups](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/six231.pdf).

* [B] [One eigenvector and first step](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/close56.pdf).

* [S] [Simultaneous pair removals](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/spectrum.pdf).

* [E] [Full lists and self projections](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/edges30.pdf).

* [W] [Definitions and compressed groups](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/window30.pdf).

* [D] [Simultaneous choice of cut and degree balancing](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/tail30.pdf).
