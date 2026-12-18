---
title: "Yang pairing for thirty fermions in 62 and 64 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $\Psi$ be a complex unit thirty-form on $2m$ orbitals, $1\le r<15<m$. With orthonormal increasing determinants, ordinary exterior multiplication and inner product linear in the second argument, let $R_h(V)=V[h]V[h]^*$, where $V[h]_{I,J}=\langle e_I e_J,V\rangle$ at $|I|=h,\ |I|+|J|=\deg V$.

**Theorem.** If $m\le32$ or $m\ge48$, then
$$
 \max_\Psi\lambda_{\max}(R_{2r}(\Psi))=
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
The trace is $\binom{30}{2r}$ as in [Q]. The only maximizers are $P_{15}$ up to unitary change of basis and phase, with $P_k=\omega^k/(k!\sqrt{\binom mk})$ and $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$. There is no pairing restriction on competing states.

For $m\le30$ and $m\ge48$ this follows from [B]. Here we prove it for $m=31,32$. This leaves fifteen values $33\le m\le47$ for the all-cut assertion at particle number thirty. We do not claim the general conjecture.

# Reduction

Fix one of the two new half-dimensions. Use the volume formulation of [T,D]. Write $F_j$ for the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ over unit inputs of degrees $b_i=2j_i$, $\sum j_i=m$, and $f_j=\prod_i(m-j_i)!/(m!\prod_i j_i!)$. Common pairing powers give $f_j$. For $j=(r,15-r,m-15)$ maximize first over $A_0,A_1$: this gives the squared largest singular value of the split of $*A_2$ for signed conjugate complementation $*$. Thus $F_j$ and $f_j$ are the left and right sides of the theorem. Each maximizing state supplies a last input.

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

# A simultaneous overlap test beyond half dimension

Use this section only for $r=6,7$. We show, in **every** common basis,
$$
 \sum_i|\langle P_{j_i},A_i\rangle|^2<P,\qquad
 P=\begin{cases}
  16/25 &(m,r)=(32,6),\\
  29/50 &\text{otherwise}.
 \end{cases} \tag{1}
$$
The distinction from [L] is that $j_2>m/2$. Its individual scaling factors grow, so we give a joint comparison of levels.

Choose a basis maximizing the left side by compactness, adjusting its volume by a common phase. Rephase each input to have nonnegative paired coefficient $x_i$. Write the volume coefficient divided by $\sqrt f$ as $\lambda(u+iv)$ with $\lambda=\sqrt{F/f}\ge1$, $u^2+v^2=1$, $v\ge0$ (conjugate the inputs in this basis if necessary). In the orthogonal primitive decomposition [C,L] take the level $l$ component to be
$$
 \frac{\omega^{j_i-l} Z_{il}}{(j_i-l)!\sqrt{\binom{m-2l}{j_i-l}}},
 \quad \deg Z_{il}=2l,\quad\iota_\omega Z_{il}=0.
$$
For $1\le l\le\min(j_i,m-j_i)$ put
$$
 p_{il}=\binom{j_i}l/\binom{m-j_i}l,\qquad Y_{il}=\sqrt{p_{il}}Z_{il}.
$$
Use zero vectors outside this range. At each level, take orthonormal coordinates making the unitary symmetric bracket $[ZW\omega^{m-2l}/(m-2l)!]$ the bilinear dot product. For $i,s,t$ distinct we have
$$
 \sum_{l>0}\|Z_{il}\|^2=1-x_i^2,\qquad
 \sum_{l>0}Y_{sl}\cdot Y_{tl}=\lambda(u+iv)x_i-x_s x_t .
$$
The second identity tests the norming functional at $P_{j_i}$: the bracket pairs only equal levels, with factors $\sqrt{p_{sl}p_{tl}}$ by [C, Paired overlap]. The real tangent constraint is
$$
 \sum_i (m-j_i)x_i\operatorname{Re}Y_{i1}=0 .
$$
Indeed the special unitary variations of $\omega$ fill the real first primitive space [C,L]. Differentiating $P_{j_i}$ gives the level-one lift times $\sqrt{j_i(m-j_i)/(m(m-1))}$. Differentiating the objective now gives the identity, even at zero overlaps.

## Joint level comparison

Use a leaf with real coefficients $(a_i,b_i,c_i,q,\beta)$ as specified below, $a_i>0$, $\beta\ge0$, $q\in\mathbb R^6$. For three complex numbers $z_i$ write $y=(\operatorname{Re}z,\operatorname{Im}z)$. Check positivity at $l=1,2$ of
$$
 \sum_i\left(\frac{a_i}{p_{il}}|z_i|^2+
 b_i\operatorname{Re}(z_s z_t)+c_i\operatorname{Im}(z_s z_t)\right)
 +{\bf1}_{l=1}(q\cdot y)\sum_i\frac{(m-j_i)x_i} {18}\operatorname{Re} z_i . \tag{2}
$$
The divisor 18 just normalizes the free multiplier. Use all eight corners of the $x$ box for $l=1$, sufficient by affinity.

For $l\ge3$, restrict to present positions. Substitute $z_i=\sqrt{p_{il}}\,w_i$ in (2). In these $w$ coordinates the diagonal blocks are unchanged from level two, while each off-diagonal block on $i,j$ is multiplied by
$$
 h_{ij}=\sqrt{p_{il}p_{jl}/(p_{i2}p_{j2})}.
$$
For $g_i=(j_i-2)/(m-j_i-2)$ we have $h_{ij}^2\le g_i g_j$, since the factor at the next step after level $a$ is
$$
 \frac{(j_i-a)(j_j-a)}{(m-j_i-a)(m-j_j-a)}<1
$$
in the squared product, by $j_i+j_j<m$. Check $\sum_{i<j}g_i g_j<1$. Thus the matrix with diagonal one and off-diagonals $h_{ij}$ is positive definite: in size three its determinant is $1-\sum h_{ij}^2+2h_{01}h_{02}h_{12}>0$, and smaller sizes are immediate. Take real unit vectors with this Gram matrix. The new form is the sum, over their coordinates, of the restricted level-two form in $w$ coordinates with each $w_i$ multiplied by the corresponding coordinate of vector $i$. This proves positivity on every level without any comparison of $p_{2l}$ alone.

Sum (2) with the coordinates of $Y_{il}$ for $z_i$; the tangent term vanishes. If (1) fails, add the nonnegative $\beta(\sum x_i^2-P)$ to obtain
$$
 0\le C+\lambda L,\qquad
 C=\sum_i(a_i(1-x_i^2)-b_i x_s x_t)+\beta(\textstyle\sum x_i^2-P),
 \quad L=\sum_i(b_i u+c_i v)x_i .
$$

## Rational boxes

Write $(u,v)=(2t,1-t^2)/(1+t^2)$, $-1\le t\le1$ (here $t$ is a phase parameter). Start with $x_i\in[0,\lceil1000\eta_i\rceil/1000]$. Read the tree in preorder. An integer $0,1,2,3$ means bisect the designated coordinate of $(x_0,x_1,x_2,t)$, using both closed halves, lower first. At a null leaf check that the squared upper endpoints sum to less than $P$ for the first three coordinates. Every other leaf gives 16 integers in groups $a,b,c,q,\beta$ with lengths $3,3,3,6,1$. Check (2) and the stated signs. At both endpoints of the phase interval check $L<0$ by linear maximization, and $C+L<0$ using all 27 combinations replacing $(x_i,x_i^2)$ over $[A,B]$ by
$$
 (A,A^2),\qquad ((A+B)/2,AB),\qquad (B,B^2).
$$
This works by separate affinity in the pairs: at $x_i=A+h(B-A)$ the coefficients are $(1-h)^2,2h(1-h),h^2$. The phase intervals tested have length at most one, so the arcs are shorter than a semicircle (angular speed at most two). Each phase on an arc is a nonnegative combination of the endpoints with coefficients summing to at least one by the triangle inequality. Thus $L$ is at most the larger negative endpoint value at each $x$, contradicting $0\le C+\lambda L$. This proves (1).

# Mean spectrum

Apply [B, A mean-spectrum bound] with (1) and **five** linear steps. We give the parameters and verification details to make the dimension changes explicit. For $r=6,7$ put
$$
 U=\tfrac13\sum_i U_i,\qquad x=49/20,\qquad H=h_*/10000 .
$$
The removal eigenvalues $\lambda_i$ of $U$ in decreasing order satisfy
$$
 \lambda_1\le H,\qquad \sum_i(\lambda_i-x)_+\le H-x. \tag{3}
$$
The values of $h_*$ in order $(m,r)=(31,6),(31,7),(32,6),(32,7)$ are
$$
 62708,\quad 63095,\quad 64281,\quad 64457 .
$$
For a unit eigenvector $g$ of $U$ at $u\ge x$, put
$$
 \tau=1-\frac2{m+1-r},\qquad
 G(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
We have $R_1(g)\preceq G(u)I$ by the direction estimate of [M] with the following count. After removing a coordinate pair and then a two-form on the other $m-1$ pairs, the component from $A_i$ has $2j_i-4$ particles left, so at most $m+1-j_i\le m+1-r$ pairs are eligible. This is the count used to form $\tau$; in particular it uses only the smallest of the three half-degrees. The direct sum input $(A_i/\sqrt3)_i$ still has one-body matrix $I/3$. On $u\ge x$, $G$ is decreasing and convex and $uG(u)$ is decreasing: check positivity of the denominator and the numerators of $-G',G'',-(uG)'$ by expanding in $u-x$.

## Partial sums of pair weights

Suppose $\lambda_1\ge H>x$. Put its unit eigenvector in paired coordinates with nonnegative coefficients and multiply them by $\sqrt{\lambda_1}$ to get $w_1\ge\cdots\ge w_m$. Thus $w_i^2\le HG(H)$ for each $i$. For $d=0,\ldots,6$, put $n=m-d$, let $\omega_n$ use the first $n$ pairs, and retain the top term in the spectral expansion:
$$
 \left(\sum_{i=1}^n w_i\right)^2\le
 \langle\omega_n,U\omega_n\rangle
 =\frac n3\sum_{i=0}^2\|\iota_{\omega_n/\sqrt n}A_i\|^2. \tag{4}
$$
We adapt [L, Mean spectrum on active pairs]. In the next estimates round each $\eta_i$ up to thousandths. Let $p_{iw}$ be the squared mass of $A_i$ with $w$ particles outside these $n$ pairs. We have $\sum_w p_{iw}=1$ and $\sum_{i,w}w p_{iw}=2d$ by the one-body identity. For even $w$ write $y_{iw}$ for the part of this squared mass on the active paired line of half-degree $j_i-w/2$, summed over all outside determinants, and write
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

For each $d$, divide the ten integers of the row $\mathcal B_d$ by $10^7$ to obtain $(A_0',A_1',A_2',C,Z_0,Z_1,Z_2,W_0',W_1',W_2')$. Check $Z_i,W_i'\ge0$. Majorize the factors above by $A_i'+w C$, adding on the paired line the coefficient of $y_{iw}$ in $\sum_s(Z_s J_s+W_s' I_s)$. For example at $w=2$, $d>1$, the addition is $B_{i2}(Z_i+W_i')$. This gives the bound on (4)
$$
 \frac n3\left(\sum_i A_i'+2dC+P\sum_i Z_i+\sum_i \eta_i^2 W_i'\right).
$$

Start the upper bounds on the partial sums at $i\sqrt{HG(H)}$. At $i=m-d$ also take the minimum with the square root of the last display. Round roots upward by using $(1+\lfloor10^8\sqrt z\rfloor)/10^8$ for $\sqrt z$. Decrease each bound to the smallest of it and the bounds to its right. Take the least concave majorant of the resulting bounds including the origin, and let $v_i$ be its successive increments. Check they are nonnegative, decreasing in the weak sense, and bound the partial sums as required. Then
$$
 \lambda_1=\sum_i w_i^2\le\sum_i v_i^2<H .
$$
Indeed sum by parts against the decreasing nonnegative $w_i+v_i$. The last strict inequality is verified with margin exceeding $0.0015$. This contradicts the assumption and proves the first assertion of (3).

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
The strict gap exceeds $0.028$. At $s=60$ this proves $\lambda_{60}<x$. Taking $s$ equal to the number above $x$ if at least two proves (3); otherwise use $\lambda_1\le H$.

# Exact identities

Read **inner30.jsonl.gz** by increasing $m=31,32$, then $r=5,6,7$. Each line is
$$
 [r,m,b,V,W,h_*,p_*,\mathcal B,\mathcal Y,D',J,Y,\text{tree}].
$$
At $r=5$ omit the mean and joint overlap tests ($h_*=p_*=0$, empty $\mathcal B,\mathcal Y$ and tree). Otherwise $P=p_*/100$, with rows of $\mathcal B$ at $d=0,\ldots,6$ and $\mathcal Y$ ordered by $s=2,\ldots,60$, then $i=0,1,2$.

Use [B, Exact identities] with the self traces for $m>30$, the mean rows precisely for $r=6,7$, threshold $f$ and the comparisons above. The following order uses the definitions in [T,W,P].

1. Use the three one-body equations, then $S_0(0,2)-F$, $S_0(1,2)-F$ with $F=S_0(0,1)$. Append $F-f$ and $1$. For mixed pairs $01,02,12$ use all $w_i,Q_i$ alternating from zero through the smaller degree. Next use the 24 traces of the pair moves at orders four and six against the reductions of all three slots in the order of [T].
2. Append $f_{(r,r,m-2r)}-S_0(0,0)$, nonnegative since $2r\le14$ [U]. Put $B=*A_2$. In order $A_0,A_1,B$, take all self transfer weights $w_i$ on the input paired with itself, for even $i$ from zero through its degree. Odd weights vanish by reversal [P]. Then take $M_h(B,B)$ for $2j_1<h\le\deg B$.
3. Take the square projection Grams $M_h$ on $0,1$ at $h=1$, on all three slots through $2r$ starting at two, then on $1,2$ through $2j_1$. Use the original inputs in these Grams. All orders are within the participating degrees and complements. Use
$$
 T_h(2,2)=\sum_{i=0}^h\binom{2m-60}{h-i}
                     \operatorname{Tr} R_i(B)^2
$$
   by the double complement formula [P] with degree 30. Identify self traces by reversal about half the degree on $A_0,A_1,B$.
4. For $a=0,1,2$ append the compressed $K_2(a)$ then full $K_4(a),K_6(a)$ as in [T]. For each $a$ take next the joint Gram and five sandwich matrices with the centering of [T; P, Matrices], then the one-pair comparisons into $a$ from the other short inputs. Append [T, (3)] at threshold $b/10$ and recheck its spectral tests.
5. Only for $r=6,7$ append the real trace sandwich
$$
 \big[\operatorname{Re}\operatorname{Tr} E_i(HI-U)E_j\big]_{i,j=0}^5,\qquad
 E=(I,U_0,U_1,U_2,L_0,L_1),
$$
   where $L_i$ is half the one-body action of $\rho_i$ on the two-particle space. Here use **no centering**. Finally take
$$
 (H-\mu)^2(H-x)+\operatorname{Tr}[(U-\mu I)^2(x I-U)],
 \qquad \mu=\frac{\sum_i\binom{j_i}2}{3\binom m2}.
$$
   The matrix is positive semidefinite by (3). The scalar is nonnegative because $\mu<x$ and the cost above $x$ is bounded by $(H-\mu)^2\sum_i(\lambda_i-x)_+$.

Use the entries of $Y$ as integers, multiplying each one with zero-based index **outside** $J$ by $D'$. Read lower triangles by rows, reflect and pair by trace, counting off-diagonals twice. The first five multipliers are free. All subsequent multipliers are positive definite, including scalars, by exact elimination. Their combination with the equations vanishes identically, including all trace and real cubic coordinates. This is impossible at a nonpaired maximizing triple because of the strictly positive contribution of the constant row.

The highest ratio is therefore one, since a larger value could not occur on the trial orbit. Then every tested cut qualifies for the same proof, excluding nonpaired maximizers at each. Complementing the last input yields the claimed classification for states.

# Reproduction

Use Python 3.10 or later with assertions enabled from the repository root. Keep the preceding programs there for imports. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifyinner30.py
python3 -B replayinner30.py
python3 -B checkinner30.py
~~~

The six records give 4,930 multipliers, 2,260 sign checks and 648 zero coefficients. The first program checks 54 null leaves, 392 other leaves and 588 outside sectors. The second tests levels 2 through 15 directly on the present positions, padding missing coordinates by isolated positive diagonal terms. It constructs matrices by polarization and checks their characteristic coefficients. Including the eight first-level corners per leaf gives 8,624 forms. It reconstructs the phase polynomials by interpolation, checking endpoints and interior vertices after clearing denominators. It also enumerates active primitive levels, uses maximal slopes and a determinant recurrence for the spectral bounds, and verifies the identities in transfer and complementary cubic coordinates.

The third program checks tangent signs, the level factors by multinomial counts, the paired spectra with ordinary caps, 168 determinant entries, 66 cap differences at 95-digit precision and 106 corruptions. Semidefinite and linear optimizations were used for discovery only.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/six231.pdf).

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/fourall.pdf).

* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/ridge.pdf), Theorem 1.

* [T] [Earlier intervals for 30 fermions and the strict 3% bound](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/thirty.pdf).

* [U] [All even cuts through 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/complete28.pdf) and [index of the earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/README.md).

* [D] [All even cuts from 104 orbitals onward](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/tail30.pdf).

* [E] [Eight-particle bound through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/band8.pdf).

* [P] [Removal matrices, centering and self transfers](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/all28.pdf).

* [W] [Thirty fermions in 104 to 1000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/window30.pdf).

* [M] [Mean spectrum criterion and phase boxes](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/cross52.pdf).

* [L] [Mean spectrum on active pairs](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/tangent54.pdf).

* [B] [Preceding intervals and exact row lists](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/edges30.pdf).

* [C] [Primitive factors and paired overlaps](https://github.com/DelicateNorman/pc-90157/blob/bfdb70b6a93e859b39beee03bb01ebd1d6548b3c/cross42.pdf).
