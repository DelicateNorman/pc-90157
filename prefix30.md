---
title: "All partial sums of pair weights and five more dimensions for thirty fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $\Psi$ be a complex unit thirty-form on $2m$ orbitals, $1\le r<15<m$. With orthonormal increasing determinants, ordinary exterior multiplication and inner product linear in the second argument, let $R_h(V)=V[h]V[h]^*$, where $V[h]_{I,J}=\langle e_I e_J,V\rangle$ at $|I|=h,\ |I|+|J|=\deg V$.

**Theorem.** If $m\le35$ or $m\ge44$, then
$$
 \max_\Psi\lambda_{\max}(R_{2r}(\Psi))=
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
The trace is $\binom{30}{2r}$ as in [Q]. The only maximizers are $P_{15}$ up to unitary change of basis and phase, with $P_k=\omega^k/(k!\sqrt{\binom mk})$ and $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$. There is no pairing restriction on competing states.

For $m\le34$ or $m\ge48$ this follows from [V]. We prove the additional cases
$$
 m=35,\ 44,\ 45,\ 46,\ 47.
$$
This leaves eight half-dimensions $36\le m\le43$ for the all-cut result at thirty particles. The general conjecture is still open.

# Reduction

Fix one of the five new half-dimensions. Use the volume formulation of [T,D]. Write $F_j$ for the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ over unit inputs of degrees $b_i=2j_i$, $\sum j_i=m$, and $f_j=\prod_i(m-j_i)!/(m!\prod_i j_i!)$. Common pairing powers give $f_j$. For $j=(r,15-r,m-15)$ maximize first over $A_0,A_1$: this gives the squared largest singular value of the split of $*A_2$ for signed conjugate complementation $*$. Thus $F_j$ and $f_j$ are the left and right sides of the theorem. Each maximizing state supplies a last input.

Use transposition, [R,F,S] and the eight-particle theorem [E] to leave $r=5,6,7$. Choose any remaining $r$ with largest ratio $F_j/f_j$ at this $m$ and put $F=F_j,\ f=f_j$. Suppose a maximizing triple is not simultaneously paired up to phases. Take positive volume. By norming and the one-body derivation on volume [A],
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

For $l=1,2,3$ and $s=0,1$, move $l$ pairs from $s$ to any other position $a$, obtaining $j'$. We have
$$
 R_{2l}(A_s)\preceq (f_{j'}/f) R_{2l}(*A_a).
$$
In fact, writing $u$ for the remaining position, for any $2l$-form $g$ the norming relations give
$$
 F\|\iota_g A_s\|^2=\|g A_a A_u\|^2\le F_{j'}\|g A_a\|^2,
 \qquad\|g A_a\|=\|\iota_g(*A_a)\|.
$$
Here $\iota$ denotes adjoint multiplication. We have $F_{j'}/f_{j'}\le F/f$ by the choice of cut for moves between the first two positions (or a settled cut), and by [U] for moves to position 2 (the first two then sum to at most 14). There are no moves from position 2.

# A split by one-body purity

Use the centered purity of the last input,
$$
 \Delta=\operatorname{Tr}\big(\rho_2-(j_2/m)I\big)^2
 =\operatorname{Tr}R_1(B)^2-450/m,\qquad B=*A_2.
$$
Indeed $R_1(B)=I-\rho_2$, with trace 30. The eigenvalues are in $[0,1]$ by the single-orbital occupancy bound, so $0\le\Delta\le30$.

Use the split of [V]. For $r=5,6$ take the entire interval $[0,30]$. At $r=7$, work on **each** closed interval $\alpha\le\Delta\le\gamma$ given by consecutive endpoints below, dividing each integer by 1000.
$$
 \begin{array}{c|l}
 m&\text{endpoints}\\\hline
 35&0,\ 30,\ 60,\ 80,\ 110,\ 150,\ 250,\ 800,\ 30000\\
 44&0,\ 75,\ 165,\ 256,\ 437,\ 800,\ 30000\\
 45&0,\ 150,\ 325,\ 500,\ 30000\\
 46&0,\ 150,\ 500,\ 30000\\
 47&0,\ 150,\ 300,\ 30000 .
 \end{array}
$$
Only the selected maximizing triple is subject to this condition. In particular the comparisons above do not require the optimizing triples at the other cuts to be in the same interval.

Use the lower endpoint when positive by appending the nonnegative row
$$
 T_1(2,2)-2j_2^2/m-\alpha=\Delta-\alpha
$$
in the trace notation of [B]. The upper endpoint restricts the number of particles outside a subspace. For any rank-$2d$ orthogonal projection $Q$ we have
$$
 \operatorname{Tr}(Q\rho_2)\le
 L_d:=\frac{2dj_2}{m}+\sqrt{\frac{2d(m-d)}m\gamma}. \tag{1}
$$
Indeed subtract the scalar parts of both matrices and apply trace Cauchy--Schwarz, using $\operatorname{Tr}(Q-(d/m)I)^2=2d(m-d)/m$.

# Conditional mean spectrum

Use this section at $(m,r)=(35,6)$ and at $r=7$ except for the final interval at each dimension. Write $U=\tfrac13\sum_i U_i$. We show
$$
 \lambda_1\le H,\qquad\sum_i(\lambda_i-x)_+\le H-x \tag{2}
$$
for its decreasing eigenvalues. Below we give $100P$ and the successive lists of $10000H$ and $100x$ in interval order. At $r=6$ the single entry is for the entire interval.
$$
\begin{array}{cc|r|l}
 m&r&100P&10000H\\\hline
35&6&70&67709\\
35&7&68&66817,\ 66916,\ 66968,\ 67027,\ 67096,\ 67191,\ 67499\\
44&7&99&74486,\ 74826,\ 74968,\ 75203,\ 75746\\
45&7&102&75459,\ 75745,\ 76014\\
46&7&105&76120,\ 76700\\
47&7&108&76750,\ 77013
\end{array}
$$
For $m=35$ use $100x=262$ at $r=6$, and $261,261,260,260,259,259,257$ at $r=7$. For $m=44,45,46,47$ use respectively $100x=291,294,298,301$ throughout.

First use [I, A simultaneous overlap test beyond half dimension] with the new $m,j,P$ and the supplied trees. These tests prove in every common basis
$$
 \sum_i |\langle P_{j_i},A_i\rangle|^2<P.
$$
They use only norming, nonpairing, $F\ge f$ and the stated individual caps. In particular take the first-level tangent multiplier with divisor 18, on the maximum of the sum of squared moduli. Bisect the closed intervals with initial upper overlap endpoints $\lceil1000\eta_i\rceil/1000$. Check both phase endpoints and all 27 coefficients as in [I]; the direct second check covers the entire phase arc by a quadratic vertex test.

For clarity on higher levels, $j_2>m/2$ as before, the largest present level is 15, and $j_i+j_k<m$ for distinct positions. The off-diagonal factors from level two to a common level $l>2$ have squares at most $g_i g_k$ for $g_i=(j_i-2)/(m-j_i-2)$ by the consecutive binomial ratios. Check $\sum_{i<k}g_i g_k<1$. Thus these factors, with diagonal one, give a positive definite matrix by the determinant test [I]. This justifies extension from the first two level tests; the independent check also tests all levels directly.

## Occupation of the omitted orbitals

For a unit eigenvector $g$ of $U$ at $u\ge x$, put
$$
 \tau=1-\frac2{m+1-r},\qquad
 G(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
We have $R_1(g)\preceq G(u)I$ by the direction estimate of [M] with the following count. After removing a coordinate pair and then a two-form on the other $m-1$ pairs, the component from $A_i$ has $2j_i-4$ particles left, so at most $m+1-j_i\le m+1-r$ pairs are eligible. This is the count used to form $\tau$; in particular it uses only the smallest of the three half-degrees. The direct sum input $(A_i/\sqrt3)_i$ still has one-body matrix $I/3$. On $u\ge x$, $G$ is decreasing and convex and $uG(u)$ is decreasing: check positivity of the denominator and the numerators of $-G',G'',-(uG)'$ by expanding in $u-x$.

Suppose $\lambda_1\ge H>x$. Put its unit eigenvector in paired coordinates with nonnegative coefficients and multiply them by $\sqrt{\lambda_1}$ to get $w_1\ge\cdots\ge w_m$. Thus $w_i^2\le HG(H)$ for each $i$. For $d=0,\ldots,m-1$, put $n=m-d$, let $\omega_n$ use the first $n$ pairs, and retain the top term in the spectral expansion:
$$
 \left(\sum_{i=1}^n w_i\right)^2\le
 \langle\omega_n,U\omega_n\rangle
 =\frac n3\sum_{i=0}^2\|\iota_{\omega_n/\sqrt n}A_i\|^2. \tag{3}
$$
We adapt [L, Mean spectrum on active pairs]. In the next estimates round each $\eta_i$ up to thousandths. Let $p_{iw}$ be the squared mass of $A_i$ with $w$ particles outside these $n$ pairs. We have $\sum_w p_{iw}=1$ and $\sum_{i,w}w p_{iw}=2d$ by the one-body identity. By (1) applied to the omitted orbitals,
$$
 \sum_w w p_{2w}\le L_d.
$$

The change from [V] is to use **every** nonempty initial set of pairs, even when $n<j_i$. Counts must then be restricted on both sides:
$$
 \max(0,2j_i-2n)\le w\le\min(2d,2j_i). \tag{4}
$$
Indeed $0\le 2j_i-w\le 2n$ and $0\le w\le 2d$. This is the entire feasible range, including $n=1$, where the active degree is only $0,1$ or $2$. An impossible sector contributes zero throughout; it is omitted before evaluating binomial coefficients.

For even $w$ write $y_{iw}$ for the part of this squared mass on the active paired line of half-degree $j_i-w/2$, summed over all outside determinants, and write
$B_{iw}=\binom n{j_i-w/2}/\binom m{j_i}$.

Counting each valid index only once, for each $s=0,1,2$ use
$$
 J_s=\sum_i\sum_{w\in\{0,2d\}} B_{iw}y_{iw}
      +\mathbf1_{d>1}B_{s2}y_{s2}\le P,\qquad
 I_s=\sum_{w\in\{0,2,2d\}}B_{sw}y_{sw}\le\eta_s^2 .
$$
At $d=1$ the outside two-particle term is already the top term. At $d=0$ these are the overlap bounds themselves. For $d>0$, as in [L], choose a basis outside the active pairs putting the two-form in the $s$-th paired-line component at $w=2$ in paired coordinates. Average the full squared overlaps over independent phases on each outside pair. Different paired subsets do not interfere. Retain all the vacuum and top terms, and for $s$ the full outside two-particle term. Apply the sum bound and individual bound respectively. The left sides are independent of the auxiliary bases.

For each $i$ and $w$ in (4) set
$t=j_i-w/2$, $M=t(n+1-t)/n$. The squared lowering factors on the active primitive levels of degree $b$ are $l(n-b+1-l)/n$ with $2l+b=2t$. Thus for odd $w$ they are bounded by $M-1/2-1/(4n)$, for even $w$ by $M-1$ off the paired line and by $M$ on it.

For each $d$, divide the eleven integers of the row $\mathcal B_d$ by $10^7$ to obtain
$$
 (A_0',A_1',A_2',C,Z_0,Z_1,Z_2,W_0',W_1',W_2',Z').
$$
Check $Z_i,W_i',Z'\ge0$. Majorize the factors above by $A_i'+w C+\mathbf1_{i=2}wZ'$, adding on the paired line the coefficient of $y_{iw}$ in $\sum_s(Z_s J_s+W_s' I_s)$. For example at $w=2$, $d>1$, the addition is $B_{i2}(Z_i+W_i')$. This gives the bound on (3)
$$
 \frac n3\left(\sum_i A_i'+2dC+Z'L_d+P\sum_i Z_i+\sum_i \eta_i^2 W_i'\right).
$$

Start the upper bounds on the partial sums at $i\sqrt{HG(H)}$. At $i=m-d$ also take the minimum with the square root of the last display. Starting with the root in (1), round roots upward by using $(1+\lfloor10^8\sqrt z\rfloor)/10^8$ for $\sqrt z$. Decrease each bound to the smallest of it and the bounds to its right. Take the least concave majorant of the resulting bounds including the origin, and let $v_i$ be its successive increments. Check they are nonnegative, decreasing in the weak sense, and bound the partial sums as required. Then
$$
 \lambda_1=\sum_i w_i^2\le\sum_i v_i^2<H .
$$
Indeed sum by parts against the decreasing nonnegative $w_i+v_i$. The last strict inequality is verified with margin exceeding $0.00014$. This contradicts the assumption and proves the first assertion of (2).

## Simultaneous removals

Use [M, The linear tests] in removal units, with **five** linear steps. For $s=2,\ldots,60$ put $h_s=H$ for $s<60$ and $h_{60}=x$; set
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

Use the five entries of $\mathcal Y_{s,i}$ divided by $10^6$ for $y_l$, $l=1,\ldots,5$. From $a_6=B_{2k,6}, b_6'=0$ descend through $l=5,\ldots,1$:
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
The strict gap exceeds $0.0023$. At $s=60$ this proves $\lambda_{60}<x$. Taking $s$ equal to the number above $x$ if at least two proves (2); otherwise use $\lambda_1\le H$.

# Exact identities

Read **prefix30.jsonl.gz** in increasing order of $m$, then $r$, then $\alpha$. Each line is
$$
 [r,m,b,V,W,h_*,p_*,\mathcal B,\mathcal Y,D',J,Y,\text{tree},a_*,c_*,x_*].
$$
Use $\alpha=a_*/1000,\gamma=c_*/1000$. In the twenty mean cases $h_*=10000H,\ p_*=100P,\ x_*=100x$, with rows of $\mathcal B$ at $d=0,\ldots,m-1$ and $\mathcal Y$ ordered by $s=2,\ldots,60$, then $i=0,1,2$. In the fourteen other cases set $h_*=p_*=x_*=0$ and use empty $\mathcal B,\mathcal Y$ and tree.

Use the exact identities of [V] with the indicated mean cutoffs, using a lower purity row whenever the lower endpoint is positive. The order is as follows [B,T,W,P].

1. Use the three one-body equations, then $S_0(0,2)-F$, $S_0(1,2)-F$ with $F=S_0(0,1)$. Append $F-f$ and $1$. For mixed pairs $01,02,12$ use all $w_i,Q_i$ alternating from zero through the smaller degree. Next use the 24 traces of the pair moves at orders four and six against the reductions of all three slots in the order of [T].
2. Append $f_{(r,r,m-2r)}-S_0(0,0)$, nonnegative since $2r\le14$ [U]. Put $B=*A_2$. In order $A_0,A_1,B$, take all self transfer weights $w_i$ on the input paired with itself, for even $i$ from zero through its degree. Odd weights vanish by reversal [P]. Then take $M_h(B,B)$ for $2j_1<h\le\deg B$.
3. Take the square projection Grams $M_h$ on $0,1$ at $h=1$, on all three slots through $2r$ starting at two, then on $1,2$ through $2j_1$. Use the original inputs in these Grams. All orders are within the participating degrees and complements. Use
$$
 T_h(2,2)=\sum_{i=0}^h\binom{2m-60}{h-i}
                     \operatorname{Tr} R_i(B)^2
$$
   by the double complement formula [P] with degree 30. Identify self traces by reversal about half the degree on $A_0,A_1,B$.
4. For $a=0,1,2$ append the compressed $K_2(a)$ then full $K_4(a),K_6(a)$ as in [T]. For each $a$ take next the joint Gram and five sandwich matrices with the centering of [T; P, Matrices], then the one-pair comparisons into $a$ from the other short inputs. Append [T, (3)] at threshold $b/10$ and recheck its spectral tests.
5. Only in the mean cases append the real trace sandwich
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

6. If $\alpha>0$, append $\Delta-\alpha$, even when step 5 is absent.

Use the entries of $Y$ as integers, multiplying each one with zero-based index **outside** $J$ by $D'$. Read lower triangles by rows, reflect and pair by trace, counting off-diagonals twice. The first five multipliers are free. All subsequent multipliers are positive definite, including scalars, by exact elimination. Their combination with the equations vanishes identically, including all trace and real cubic coordinates. This is impossible at a nonpaired maximizing triple because of the strictly positive contribution of the constant row.

The highest ratio is therefore one, since a larger value could not occur on the trial orbit. Then every tested cut qualifies for the same proof, excluding nonpaired maximizers at each. Complementing the last input yields the claimed classification for states.

# Reproduction

Use Python 3.10 or later with assertions enabled in the repository root, keeping preceding programs for imports. The second check optionally uses gmpy2.

~~~sh
python3 -B verifyprefix30.py
python3 -B replayprefix30.py
python3 -B checkprefix30.py
~~~

Two exact checks give 28,011 multipliers, 12,883 sign tests and 3,710 cancellations. Counting repeated uses, the trees have 96 null and 751 nontrivial leaves. The first check tests 38,195 outside sectors via (4). The second starts instead with active degrees $0,\ldots,2n$, checks that the remaining particles fit in the omitted orbitals, enumerates the possible primitive degrees, also bounds the outside count by $2d$, and uses transfer weights, complementary cubics and polarization. To adjust the cutoff from [I], the change of the last scalar in step 5 is
$$
 (x-49/20)\left(\operatorname{Tr}(U-\mu I)^2-(H-\mu)^2\right).
$$
Compute $\operatorname{Tr} U^2$ from raw traces in the first calculation, and from the first column of the sandwich in the second. The second also uses $\operatorname{Tr}R_1(B)^2=-900+\sum_s s(61-s)w_s(B,B)$ by the self transfer formula [P].

The third check uses ordinary caps and no lower purity condition on paired examples, tests the pure determinant move comparisons, checks (1) at equality on two-block one-body matrices and checks rejection of 616 changes, including 204 interval and coverage errors and tests on the shortest prefix. Linear and semidefinite solvers were used only to find candidates.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/six231.pdf).

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/fourall.pdf).

* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/ridge.pdf), Theorem 1.

* [T] [Earlier intervals for 30 fermions and the strict 3% bound](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/thirty.pdf).

* [U] [All even cuts through 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/complete28.pdf) and [index of the earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/README.md).

* [D] [All even cuts from 104 orbitals onward](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/tail30.pdf).

* [E] [Eight-particle bound through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/band8.pdf).

* [P] [Removal matrices, centering and self transfers](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/all28.pdf).

* [W] [Thirty fermions in 104 to 1000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/window30.pdf).

* [M] [Mean spectrum criterion and phase boxes](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/cross52.pdf).

* [L] [Mean spectrum on active pairs](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/tangent54.pdf).

* [B] [Preceding intervals and exact row lists](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/edges30.pdf).

* [C] [Primitive factors and paired overlaps](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/cross42.pdf).

* [I] [Tangent bounds and every cut of thirty fermions in 62 and 64 orbitals](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/inner30.pdf).

* [V] [Purity intervals and conditional mean spectrum](https://github.com/DelicateNorman/pc-90157/blob/47036a44114c4fc60743452bb80c4782648a4210/purity30.pdf).
