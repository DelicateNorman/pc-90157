---
title: "Two more intervals for Yang pairing at every even split of thirty fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $\Psi$ be a complex unit thirty-form on $2m$ orbitals, $1\le r<15<m$. With orthonormal increasing determinants, ordinary exterior multiplication and inner product linear in the second argument, let $R_h(V)=V[h]V[h]^*$, where $V[h]_{I,J}=\langle e_I e_J,V\rangle$ at $|I|=h,\ |I|+|J|=\deg V$.

**Theorem.** If $m\le30$ or $m\ge48$, then
$$
 \max_\Psi\lambda_{\max}(R_{2r}(\Psi))=
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
The trace is $\binom{30}{2r}$ as in [Q]. The only maximizers are $P_{15}$ up to unitary change of basis and phase, with $P_k=\omega^k/(k!\sqrt{\binom mk})$ and $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$. There is no pairing restriction on competing states.

Use [T] for $16\le m\le27$ and [D] for $m\ge52$. The **new cases** are
$$
 m=28,29,30,\qquad m=48,49,50,51 .
$$
The all-cut assertion at 30 fermions still has a gap at $31\le m\le47$. We use two additional inequalities for the mean of three two-particle reductions on the lower interval and more projection matrices on both intervals.

# Comparisons

Fix one of the seven new half-dimensions. Use the volume formulation of [T,D]. Write $F_j$ for the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ over unit inputs of degrees $b_i=2j_i$, $\sum j_i=m$, and $f_j=\prod_i(m-j_i)!/(m!\prod_i j_i!)$. Common pairing powers give $f_j$. For $j=(r,15-r,m-15)$ maximize first over $A_0,A_1$: this gives the squared largest singular value of the split of $*A_2$ for signed conjugate complementation $*$. Thus $F_j$ and $f_j$ are the left and right sides of the theorem. Each maximizing state supplies a last input.

Use transposition and [R,F,S] to leave $r=4,5,6,7$. At $m\le30$ use [E] for $r=4$ as well. Choose any remaining $r$ with largest ratio $F_j/f_j$ at this $m$ and put $F=F_j,\ f=f_j$. Suppose a maximizing triple is not simultaneously paired up to phases. Take positive volume. By norming and the one-body derivation on volume [A],
$$
 A_s A_u=\sqrt F\, *A_a,\qquad
 \sum_i\rho_i=I,\qquad \rho_i=R_1(A_i),
$$
where $s,u,a$ are distinct.

Use $U_i=R_2(A_i),\ D_i=R_2(*A_i)$ and apply [A, Caps at order two] as in [T] with $F\ge f$. These tests use the numbers $V/10^9=(\sigma,\eta_0,\eta_1,\eta_2)$ and the six rational pairs of $W$ giving $d_0,d_1,d_2,u_0,u_1,u_2$ in the data below. They prove
$$
 |\langle P_{j_i},A_i\rangle|<\eta_i\quad\text{in every basis},\qquad
 D_i\preceq d_i I,\quad U_i\preceq u_i I .
$$

Move $l=1,2,3$ pairs in each of the directions $0\to1,0\to2,1\to0,1\to2$, writing $s\to a$ for the move and $j'$ for the result. We have
$$
 R_{2l}(A_s)\preceq\alpha R_{2l}(*A_a),\qquad
 \alpha=\begin{cases}d_u/f & j_s-l=1,\\ f_{j'}/f &\text{otherwise},\end{cases} \tag{1}
$$
where $u$ is the unchanged slot. Indeed, for any $2l$-form $g$ and the adjoint $\iota_g$ of multiplication by $g$,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_u\|^2\le F_{j'}\|g A_a\|^2,
 \qquad \|g A_a\|=\|\iota_g(*A_a)\|.
$$
Moves into 2 leave the short entries summing to at most 14; use [U]. Between 0 and 1 use the choice of ratio or a previously settled cut. Thus $F_{j'}/F\le f_{j'}/f$. In the first case of (1) the product $g A_a A_u$ has degree $2m-2$. To norm it insert a unit two-form $z$ into the volume product and group $z A_u$ together. Its squared norm is at most $d_u$ because $A_u$ is the original fixed input. This proves the stronger comparison without any cap on a different maximizing triple.

# A mean-spectrum bound for $m=28,29,30$

This section is used only on the lower interval, with $5\le r\le7$. Write
$$
 U=\tfrac13\sum_i U_i,\qquad x=49/20,\qquad H=h_*/10000,\qquad P=p_*/100.
$$
We prove, for the eigenvalues $\lambda_i$ of $U$ in decreasing order,
$$
 \lambda_1\le H,\qquad \sum_i(\lambda_i-x)_+\le H-x. \tag{2}
$$
These are removal eigenvalues; the mean creation eigenvalues in [M] are larger by $1/3$.

## Simultaneous overlaps and directions

We first check $\sum_i|\langle P_{j_i},A_i\rangle|^2\le P$ in every common basis. As in [M, Simultaneous overlaps], let $z_i$ be the three coefficients, with phases chosen for positive volume and the basis fixed to unit volume. Put $a_i=|z_i|$, $T=3\sigma/(2-\sigma)$ and $R_i'=j_s j_t/[(m-j_s)(m-j_t)]$, $s,t$ the other positions. Then
$$
\begin{aligned}
 a_i^2+\min(0,a_s^2a_t^2-R_i'(1-a_s^2)(1-a_t^2))
 &\le 2\operatorname{Re}(z_0 z_1 z_2)\\
 &\le\min(2a_0a_1a_2,\ a_i[(T-a_i)^2-a_s^2-a_t^2]).
\end{aligned}
$$
Indeed the slot test gives
$|\sqrt{F/f}\,\overline{z_i}-z_s z_t|^2\le R_i'(1-a_s^2)(1-a_t^2)$,
giving the lower bound after division by $\sqrt{F/f}\ge1$. Making $z_i$ nonnegative and optimizing the other two opposite phases gives the upper bound from the maximal real sum estimate in [A,M].

Use the box test of [M], rounding $\sigma,\eta_i$ up to thousandths. Start with $0\le a_i\le\eta_i$. For each subbox accept if the sum of squared upper endpoints is at most $P$. Otherwise test the lower bounds at the lower endpoints. For the upper bounds use the upper endpoints in the product, and evaluate the square bracket at lower endpoints and multiply by the endpoint giving the larger product. This is valid since $\eta_i<T$ and the lower bounds increase in the arguments. Discard if any lower bound exceeds any upper bound. Bisect the remaining boxes in cyclic coordinate order. All tests terminate by depth 45.

For a unit eigenvector $g$ of $U$ at $u\ge x$, put
$$
 \tau=1-\frac2{m+1-r},\qquad
 G(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
We have $R_1(g)\preceq G(u)I$ by the direction estimate of [M] with the following count. After removing a coordinate pair and then a two-form on the other $m-1$ pairs, the component from $A_i$ has $2j_i-4$ particles left, so at most $m+1-j_i\le m+1-r$ pairs are eligible. This is the count used to form $\tau$; in particular it also works for $r=5$. The direct sum input $(A_i/\sqrt3)_i$ still has one-body matrix $I/3$. On $u\ge x$, $G$ is decreasing and convex and $uG(u)$ is decreasing: check positivity of the denominator and the numerators of $-G',G'',-(uG)'$ by expanding in $u-x$.

## Partial sums of pair weights

Suppose $\lambda_1\ge H>x$. Put its unit eigenvector in paired coordinates with nonnegative coefficients and multiply them by $\sqrt{\lambda_1}$ to get $w_1\ge\cdots\ge w_m$. Thus $w_i^2\le HG(H)$ for each $i$. For $d=0,\ldots,6$, put $n=m-d$, let $\omega_n$ use the first $n$ pairs, and retain the top term in the spectral expansion:
$$
 \left(\sum_{i=1}^n w_i\right)^2\le
 \langle\omega_n,U\omega_n\rangle
 =\frac n3\sum_{i=0}^2\|\iota_{\omega_n/\sqrt n}A_i\|^2. \tag{3}
$$
We adapt [L, Mean spectrum on active pairs]. Let $p_{iw}$ be the squared mass of $A_i$ with $w$ particles outside these $n$ pairs. We have $\sum_w p_{iw}=1$ and $\sum_{i,w}w p_{iw}=2d$ by the one-body identity. For even $w$ write $y_{iw}$ for the part of this squared mass on the active paired line of half-degree $j_i-w/2$, summed over all outside determinants, and write
$B_{iw}=\binom n{j_i-w/2}/\binom m{j_i}$.

Counting each valid index only once, for each $s=0,1,2$ use
$$
 J_s=\sum_i\sum_{w\in\{0,2d\}} B_{iw}y_{iw}
      +\mathbf1_{d>1}B_{s2}y_{s2}\le P,\qquad
 I_s=\sum_{w\in\{0,2,2d\}}B_{sw}y_{sw}\le\eta_s^2 .
$$
As in [L], choose a basis outside the active pairs putting the two-form in the $s$-th paired-line component at $w=2$ in paired coordinates. Average the full squared overlaps over independent phases on each outside pair. Different paired subsets do not interfere. Retain all the vacuum and top terms, and for $s$ the full outside two-particle term. Apply the sum bound and individual bound respectively. The left sides are independent of the auxiliary bases.

For each $i$ and $0\le w\le\min(2d,2j_i)$ set
$t=j_i-w/2$, $M=t(n+1-t)/n$. The squared lowering factors on the active primitive levels of degree $b$ are $l(n-b+1-l)/n$ with $2l+b=2t$. Thus for odd $w$ they are bounded by $M-1/2-1/(4n)$, for even $w$ by $M-1$ off the paired line and by $M$ on it.

For each $d$, divide the ten integers of the row $\mathcal B_d$ by $10^7$ to obtain $(A_0',A_1',A_2',C,Z_0,Z_1,Z_2,W_0',W_1',W_2')$. Check $Z_i,W_i'\ge0$. Majorize the factors above by $A_i'+w C$, adding on the paired line the coefficient of $y_{iw}$ in $\sum_s(Z_s J_s+W_s' I_s)$. For example at $w=2$, $d>1$, the addition is $B_{i2}(Z_i+W_i')$. This gives the bound on (3)
$$
 \frac n3\left(\sum_i A_i'+2dC+P\sum_i Z_i+\sum_i \eta_i^2 W_i'\right).
$$

Start the upper bounds on the partial sums at $i\sqrt{HG(H)}$. At $i=m-d$ also take the minimum with the square root of the last display. Round roots upward by using $(1+\lfloor10^8\sqrt z\rfloor)/10^8$ for $\sqrt z$. Decrease each bound to the smallest of it and the bounds to its right. Take the least concave majorant of the resulting bounds including the origin, and let $v_i$ be its successive increments. Check they are nonnegative, decreasing in the weak sense, and bound the partial sums as required. Then
$$
 \lambda_1=\sum_i w_i^2\le\sum_i v_i^2<H .
$$
Indeed sum by parts against the decreasing nonnegative $w_i+v_i$. The last strict inequality is verified with margin exceeding $0.0015$. This contradicts the assumption and proves the first assertion of (2).

## Simultaneous removals

Use [M, The linear tests] in removal units, with **four** linear steps. For $s=2,\ldots,30$ put $h_s=H$ for $s<30$ and $h_{30}=x$; set
$e=G(h_s)+(s-1)G(x)$.
Suppose the first $s$ eigenvalues are at least $x$ with sum at least $h_s+(s-1)x$. The chord bound for $G$ gives $E=\sum_{j=1}^s R_1(g_j)\preceq eI$ on the corresponding orthonormal modes. Write $t_i=\operatorname{Tr}(E\rho_i)$ so $\sum_i t_i=2s$.

For $k=j_i$ and $p=2k,2k-1$ start $B_{p,\lfloor p/2\rfloor+1}=0$ and descend:
$$
 c_l=1-\frac{2(l+1)}{l(m+1-k+l)},\qquad
 B_{p,l}=1+c_l B_{p,l+1}+(p-2l)e/l .
$$
These coefficients $c_l$ are positive. For any form $Y$ of degree $p$ write $T_l(Y)$ for the sum of squared norms over ordered words of $l$ removals in the modes, and $E_l(Y)$ for the corresponding sum of expectations of the one-body action of $E$. The commutator and sphere average [M, (3)] give
$$
 T_l^2\le T_{l-1}(T_l+c_l T_{l+1}+E_l/l),\qquad T_l\le B_{p,l}T_{l-1}.
$$
The count after $l+1$ removals is at most $m+1-k+l$ eligible pairs in both parities. The second inequality follows using $E_l\le(p-2l)eT_l$. Since single removals commute with pair removals, decomposing $E$ into rank-one terms as in [M] also gives
$E_l(A_i)\le t_i\prod_{q=1}^l B_{2k-1,q}$.

Use the four entries of $\mathcal Y_{s,i}$ divided by $10^6$ for $y_l$, $l=1,\ldots,4$. From $a_5=B_{2k,5}, b_5'=0$ descend through $l=4,\ldots,1$:
$$
 Q_l=2y_l-1-c_l a_{l+1},\quad a_l=y_l^2/Q_l,\qquad
 b_l'=\frac{\left(\prod_{q=1}^l B_{2k-1,q}\right)/l+c_l b_{l+1}'}{Q_l}.
$$
Check $Q_l>0$. Completing the square as in [M] gives $T_l(A_i)\le a_l T_{l-1}(A_i)+b_l't_i$ by downward induction. But the data give
$$
 \sum_{j=1}^s\lambda_j
 \le\frac{\sum_i a_1(j_i)+2s\max_i b_1'(j_i)}{3}
 < h_s+(s-1)x .
$$
The strict gap exceeds $0.18$. At $s=30$ this proves $\lambda_{30}<x$. Taking $s$ equal to the number above $x$ if at least two proves (2); otherwise use $\lambda_1\le H$.

# Exact identities

The compressed file **edges30.jsonl.gz** has one array per case, by increasing $m$ then $r$:
$$
 [r,m,b,V,W,h_*,p_*,\mathcal B,\mathcal Y,D',J,Y] .
$$
On the upper interval $h_*,p_*$ are zero, $\mathcal B,\mathcal Y$ empty. On the lower interval use increasing order $d=0,\ldots,6$ and $s=2,\ldots,30$, $i=0,1,2$, respectively.

Use [T, Exact positive combinations] at threshold $f$, i.e. no ratio surcharge, with (1). We spell out the changes in row order, using the definitions of $T_i(s,t),S_h(s,t), w_i,Q_i,M_i,K_h$ in [W] and the **full** joint groups of [T].

1. Use the three one-body equations, then $S_0(0,2)-F$, $S_0(1,2)-F$ with $F=S_0(0,1)$. Append $F-f$ and $1$. For mixed pairs $01,02,12$ use all $w_i,Q_i$ alternating from zero through the smaller degree. Next use the 24 traces of (1) at orders four and six against the reductions of all three slots in the order of [T].
2. Append $f_{(r,r,m-2r)}-S_0(0,0)$, nonnegative since $2r\le14$ [U]. Put $B=A_2$ for $m\le30$ and $B=*A_2$ otherwise. In order $A_0,A_1,B$, take all self transfer weights $w_i$ on the input paired with itself, for even $i$ from zero through its degree. Odd weights vanish by reversal [P]. Then take $M_h(B,B)$ for $2j_1<h\le\deg B$.
3. Take the square projection Grams $M_h$ on $0,1$ at $h=1$, on all three slots through $2r$ starting at two, then on $1,2$ through $2j_1$. Use the original inputs even if $B=*A_2$. All orders are within the participating degrees and complements. For $m>30$ one uses
$$
 T_h(2,2)=\sum_{i=0}^h\binom{2m-60}{h-i}
                     \operatorname{Tr} R_i(B)^2
$$
   by the double complement formula [P] with degree 30. Identify self traces by reversal about half the degree on $A_0,A_1,B$.
4. For $a=0,1,2$ append the compressed $K_2(a)$ then full $K_4(a),K_6(a)$ as in [T]. For each $a$ take next the joint Gram and five sandwich matrices with the centering of [T; P, Matrices], then the one-pair comparisons into $a$ from the other short inputs. Append [T, (3)] at threshold $b/10$ and recheck its spectral tests.
5. Only for $m\le30$ append the real trace sandwich
$$
 \big[\operatorname{Re}\operatorname{Tr} E_i(HI-U)E_j\big]_{i,j=0}^5,\qquad
 E=(I,U_0,U_1,U_2,L_0,L_1),
$$
   where $L_i$ is half the one-body action of $\rho_i$ on the two-particle space. Here use **no centering**. Finally take
$$
 (H-\mu)^2(H-x)+\operatorname{Tr}[(U-\mu I)^2(x I-U)],
 \qquad \mu=\frac{\sum_i\binom{j_i}2}{3\binom m2}.
$$
   The matrix is positive semidefinite by (2). The scalar is nonnegative because $\mu<x$ and the cost above $x$ is bounded by $(H-\mu)^2\sum_i(\lambda_i-x)_+$.

Use the entries of $Y$ as integers, multiplying each one with zero-based index **outside** $J$ by $D'$. Read lower triangles by rows, reflect and pair by trace, counting off-diagonals twice. The first five multipliers are free. All subsequent multipliers are positive definite, including scalars, by exact elimination. Their combination with the equations vanishes identically, including all trace and real cubic coordinates. This is impossible at a nonpaired maximizing triple because of the strictly positive contribution of the constant row.

The highest ratio is therefore one, since a larger value could not occur on the trial orbit. Then every tested cut qualifies for the same proof, excluding nonpaired maximizers at each. Complementing the last input yields the claimed classification for states.

# Reproduction

Use Python 3.10 or later with assertions enabled. Optional gmpy2 accelerates the transfer calculation. Keep **mean48.py**, **verifytwelve28.py** and **replaytwelve28.py** for imports.

~~~sh
python3 -B verifyedges30.py
python3 -B replayedges30.py
python3 -B checkedges30.py
~~~

The 25 records have 20,298 multipliers, 9,304 sign checks and 2,675 zero coefficients. The first program also tests 2,641 terminal boxes and 1,317 outside sectors. The second uses longest-edge bisection and unrounded caps (2,441 boxes), enumerates the active primitive degrees, reconstructs the concave envelope by maximal slopes, and uses determinant recurrences for the four linear steps. It independently forms the identities using transfer weights for mixed and self terms, complementary cubics, polarization and reverse elimination. The third tests paired spectra with ordinary caps, disjoint determinants for (1), the cap inequalities at 95-digit precision and 256 corruptions.

In discovery, extra individual projection rows extended the upper interval but did not settle the lower cases. We tested additional fourth-order moments and occupation estimates. The useful improvement was to bound the mean operator rather than just its three summands, using the partial sums (3), individual as well as simultaneous overlap tests and four linear steps. A first phase bound for the 10/20 cut in 60 orbitals did not pass subdivision. The final proof uses $P=1.10$ there. Semidefinite optimization was used to find candidates, not to certify their signs.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/six231.pdf).

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/fourall.pdf).

* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/ridge.pdf), Theorem 1.

* [T] [Earlier intervals for 30 fermions and the strict 3% bound](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/thirty.pdf).

* [U] [All even cuts through 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/complete28.pdf) and [index of the earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/README.md).

* [D] [All even cuts from 104 orbitals onward](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/tail30.pdf).

* [E] [Eight-particle bound through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/band8.pdf).

* [P] [Removal matrices, centering and self transfers](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/all28.pdf).

* [W] [Thirty fermions in 104 to 1000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/window30.pdf).

* [M] [Mean spectrum criterion and phase boxes](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/cross52.pdf).

* [L] [Mean spectrum on active pairs](https://github.com/DelicateNorman/pc-90157/blob/56215025f1571cd6cac91ce85b762b3ffc0c56bc/tangent54.pdf).
