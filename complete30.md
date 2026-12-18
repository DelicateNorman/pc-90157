---
title: "Yang pairing through thirty fermions: the last five dimensions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $\Psi$ be a complex unit thirty-form on $2m$ orbitals, $1\le r<15<m$. With orthonormal increasing determinants, ordinary exterior multiplication and inner product linear in the second argument, let $R_h(V)=V[h]V[h]^*$, where $V[h]_{I,J}=\langle e_I e_J,V\rangle$ at $|I|=h,\ |I|+|J|=\deg V$.

**Theorem.** For every $m>15$ and $1\le r<15$,
$$
 \max_\Psi\lambda_{\max}(R_{2r}(\Psi))=
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
The trace is $\binom{30}{2r}$ as in [Q]. The only maximizers are $P_{15}$ up to unitary change of basis and phase, with $P_k=\omega^k/(k!\sqrt{\binom mk})$ and $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$. There is no pairing restriction on competing states.

Together with [U], this proves the finite even conjecture [Q] **through thirty fermions**. It does not settle the conjecture for general particle number. The new cases here are precisely the five dimensions $2m=74,76,78,80,82$. For orientation the earlier proofs of the complementary ranges at thirty particles are:

$$
\begin{array}{c|l}
 m&\text{reference}\\\hline
 16,\ldots,27 &\text{[T]}\\
 28,29,30,\ 48,49,50,51 &\text{[B]}\\
 31,32 &\text{[I]}\\
 33,34 &\text{[V]}\\
 35,\ 44,45,46,47 &\text{[J]}\\
 36,\ 42,43 &\text{[O]}\\
 52,53,\ldots &\text{[D] including [W]}
\end{array}
$$

Two estimates make the difference here. We assign six times the weight to one of the three squared overlaps. We bound the components of that input with exactly two occupied or exactly two missing orbitals outside an active subspace. We also impose the comparison between neighboring cuts on that very subspace.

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

Use the split of [V,J,O]. For $r=5,6$ take $[0,30]$. At $r=7$ work on each closed interval $\alpha\le\Delta\le\gamma$ given by consecutive endpoints below, dividing by 1000:
$$
 \begin{array}{c|l}
 m&\text{endpoints}\\\hline
 37,38,39&0,\ 80,\ 260,\ 800,\ 1000,\ 30000\\
 40,41&0,\ 80,\ 260,\ 800,\ 30000 .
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

We need this section only for $r=7$, and then only before the last purity interval at each $m$. Write $\lambda_j$ for the decreasing eigenvalues of $U=\tfrac13\sum_i U_i$. We will show
$$
 \lambda_1\le H,\qquad \sum_j(\lambda_j-x)_+\le H-x. \tag{2}
$$
Use these constants in interval order:
$$
\begin{array}{c|r|l|l}
m&100P&10000H&100x\\\hline
37&97 &68288,\ 68415,\ 68598,\ 68640 &272,\ 271,\ 269,\ 269\\
38&104&69177,\ 69328,\ 69575,\ 69596 &275,\ 274,\ 272,\ 272\\
39&108&69992,\ 70166,\ 70437,\ 70492 &279,\ 278,\ 276,\ 275\\
40&116&70807,\ 71002,\ 71317 &282,\ 281,\ 279\\
41&126&71609,\ 71824,\ 72198 &286,\ 284,\ 281
\end{array}
$$

## A weighted tangent test

For $\theta=(1,1,6)$ we prove in **every** common basis
$$
 \sum_i\theta_i|\langle P_{j_i},A_i\rangle|^2<P . \tag{W}
$$
Apply [I] with the following changes, including the weight on the tangent and on the constant part of the leaf inequality.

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
 \sum_i \theta_i(m-j_i)x_i\operatorname{Re}Y_{i1}=0 .
$$
Indeed the special unitary variations of $\omega$ fill the real first primitive space [C,L]. Differentiating $P_{j_i}$ gives the level-one lift times $\sqrt{j_i(m-j_i)/(m(m-1))}$. Differentiating the weighted objective now gives the identity, even at zero overlaps.

## Joint level comparison

Use a leaf with real coefficients $(a_i,b_i,c_i,q,\beta)$ as specified below, $a_i>0$, $\beta\ge0$, $q\in\mathbb R^6$. For three complex numbers $z_i$ write $y=(\operatorname{Re}z,\operatorname{Im}z)$. Check positivity at $l=1,2$ of
$$
 \sum_i\left(\frac{a_i}{p_{il}}|z_i|^2+
 b_i\operatorname{Re}(z_s z_t)+c_i\operatorname{Im}(z_s z_t)\right)
 +{\bf1}_{l=1}(q\cdot y)\sum_i\frac{\theta_i(m-j_i)x_i} {18}\operatorname{Re} z_i . \tag{T}
$$
The divisor 18 just normalizes the free multiplier. Use all eight corners of the $x$ box for $l=1$, sufficient by affinity.

For $l\ge3$, restrict to present positions. Substitute $z_i=\sqrt{p_{il}}\,w_i$ in (T). In these $w$ coordinates the diagonal blocks are unchanged from level two, while each off-diagonal block on $i,j$ is multiplied by
$$
 h_{ij}=\sqrt{p_{il}p_{jl}/(p_{i2}p_{j2})}.
$$
For $g_i=(j_i-2)/(m-j_i-2)$ we have $h_{ij}^2\le g_i g_j$, since the factor at the next step after level $a$ is
$$
 \frac{(j_i-a)(j_j-a)}{(m-j_i-a)(m-j_j-a)}<1
$$
in the squared product, by $j_i+j_j<m$. Check $\sum_{i<j}g_i g_j<1$. Thus the matrix with diagonal one and off-diagonals $h_{ij}$ is positive definite: in size three its determinant is $1-\sum h_{ij}^2+2h_{01}h_{02}h_{12}>0$, and smaller sizes are immediate. Take real unit vectors with this Gram matrix. The new form is the sum, over their coordinates, of the restricted level-two form in $w$ coordinates with each $w_i$ multiplied by the corresponding coordinate of vector $i$. This proves positivity on every level without any comparison of $p_{2l}$ alone.

Sum (T) with the coordinates of $Y_{il}$ for $z_i$; the tangent term vanishes. If (W) fails, add the nonnegative $\beta(\sum_i\theta_i x_i^2-P)$ to obtain
$$
 0\le C+\lambda L,\qquad
 C=\sum_i(a_i(1-x_i^2)-b_i x_s x_t)+\beta(\textstyle\sum_i\theta_i x_i^2-P),
 \quad L=\sum_i(b_i u+c_i v)x_i .
$$

## Rational boxes

Write $(u,v)=(2t,1-t^2)/(1+t^2)$, $-1\le t\le1$ (here $t$ is a phase parameter). Start with $x_i\in[0,\lceil1000\eta_i\rceil/1000]$. Read the tree in preorder. An integer $0,1,2,3$ means bisect the designated coordinate of $(x_0,x_1,x_2,t)$, using both closed halves, lower first. At a null leaf check that the squared upper endpoints with weights $1,1,6$ sum to less than $P$ for the first three coordinates. Every other leaf gives 16 integers in groups $a,b,c,q,\beta$ with lengths $3,3,3,6,1$. Check (T) and the stated signs. At both endpoints of the phase interval check $L<0$ by linear maximization, and $C+L<0$ using all 27 combinations replacing $(x_i,x_i^2)$ over $[A,B]$ by
$$
 (A,A^2),\qquad ((A+B)/2,AB),\qquad (B,B^2).
$$
This works by separate affinity in the pairs: at $x_i=A+h(B-A)$ the coefficients are $(1-h)^2,2h(1-h),h^2$. The phase intervals tested have length at most one, so the arcs are shorter than a semicircle (angular speed at most two). Each phase on an arc is a nonnegative combination of the endpoints with coefficients summing to at least one by the triangle inequality. Thus $L$ is at most the larger negative endpoint value at each $x$, contradicting $0\le C+\lambda L$. This proves (W).

## A direction bound with occupations

For clarity we recall the common diagonal argument of [O]. Here the symbols for pair coordinates are local to the mean spectrum calculation.

Suppose $u=\lambda_1\ge H$. Put a unit eigenvector $g$ in paired coordinates [R], with nonnegative coefficients in decreasing order. Focus on a single coordinate, writing $g=aP_0+v$ with $P_0$ the corresponding unit pair and $v$ using neither of its orbitals. For each slot write
$$
 A_i=P_0 Z_i+S_i+Y_i,
$$
where $S_i$ uses one of the two orbitals in each term, and $Z_i,Y_i$ avoid both. Put
$$
 z_i=\|Z_i\|^2,\quad p_i=z_i+\|S_i\|^2/2,\quad
 c_i=\operatorname{Re}\langle Z_i,\iota_g A_i\rangle,\quad u_i'=\|\iota_g A_i\|^2.
$$
Thus $p_i$ is the average of the two diagonal entries of $\rho_i$, and
$$
 \sum_i p_i=1,\qquad \sum_i c_i=3ua,\qquad \sum_i u_i'=3u .
$$
The middle equality uses the real part of the $P_0$ coordinate of $Ug=ug$.

Let $\tau=1-2/(m+1-r)$. As in [M, Direction estimate],
$$
 \|vZ_i\|^2\le(1-a^2)z_i+\tau\|\iota_v Z_i\|^2 .
$$
Indeed after removing a pair from $Z_i$, at most $m+1-j_i\le m+1-r$ pairs are eligible on the remaining $m-1$ pairs. Cauchy--Schwarz at each output thus bounds $\|\iota_v Z_i\|^2$ by $(m+1-r)/2$ times the expectation of the one-body action of $R_1(v)$ in $Z_i$, counting both orbitals of each occupied pair. Apply the commutator of adjoint multiplication and multiplication by $v$.

We have $c_i-az_i=\operatorname{Re}\langle vZ_i,Y_i\rangle$ and $\|Y_i\|^2=1-2p_i+z_i\le1-p_i$. The components of $\iota_g A_i$ using both and neither of the distinguished orbitals have squared norms $\|\iota_v Z_i\|^2$ and at least $c_i^2/p_i$, respectively. For $t_i=c_i-ap_i$ this gives
$$
 \frac{(t_i)_+^2}{1-p_i}+\tau\frac{c_i^2}{p_i}
 \le (1-a^2)p_i+\tau u_i'. \tag{3}
$$
Indeed $(t_i)_+\le |c_i-az_i|$. At $p_i=0$ we have $c_i=t_i=0$; at $p_i=1$ we have $c_i=a,\ t_i=0$. Interpret $0/0$ terms as zero.

Set
$$
 q(p)=\frac{p(1-p)}{\tau+(1-\tau)p},\qquad Q=\sum_i q(p_i).
$$
Expand $c_i=ap_i+t_i$ in (3), and use $\sum_i t_i=a(3u-1)$. The sum of the quadratic terms in $t_i$ is at least
$$
 \sum_{0<p_i<1}\frac{(t_i)_+^2}{q(p_i)}
 \ \ge\ \frac{a^2(3u-1)^2}{Q}
$$
by Cauchy--Schwarz when $Q>0$. If $Q=0$ then $a=0$. Rearranging gives
$$
 ua^2\le f_u(Q),\qquad
 f_u(Q)=\frac{u(1+3\tau u)Q}{[1+\tau(6u-1)]Q+(3u-1)^2}.
$$
We have $0\le Q\le3/(4\tau)<1$. On this domain $f_u(Q)\le f_H(Q)$: for $Q>0$, after clearing the squared denominator and dividing out $Q$, the derivative in $u$ has numerator
$$
 1+(1-\tau)Q+6\tau[1+(1-\tau)Q]u+
 [3\tau(6\tau Q-6)-9]u^2
 \le 2+12u-9u^2<0
$$
for $u\ge H\ge2$. The function $f_H$ is increasing and concave in $Q$. Since $q''(p)=-2\tau/(\tau+(1-\tau)p)^3$, we obtain
$$
 \sqrt u\,a\le\psi(p_2),\qquad
 \psi(y)=\sqrt{f_H(Q(y))},\qquad Q(y)=q(y)+2q((1-y)/2).
$$
Here $Q(y)$ bounds $Q$ by averaging the first two occupations. By composition of increasing concave functions with a concave argument, $\psi$ is concave and maximized at $1/3$.

## A common diagonal for all prefixes

For pair $j$ let $w_j$ be its coefficient in $g$ times $\sqrt u$, so $w_1\ge\cdots\ge w_m\ge0$. Let $\delta_j$ be the average occupation $p_2$ of that pair minus $j_2/m$, and set
$$
 S_n=\sum_{j=1}^n w_j,\qquad \delta^{(n)}=\sum_{j=1}^n\delta_j.
$$
Taking diagonals in the purity bound and averaging in pairs gives
$$
 \sum_j\delta_j=0,\qquad\sum_j\delta_j^2\le\gamma/2,\qquad
 |\delta^{(n)}|\le\sqrt{\frac{n(m-n)}{2m}\gamma}.
$$
The last estimate follows by subtracting $n/m$ from the indicator of the first $n$ pairs before applying Cauchy--Schwarz.

For each $1\le n\le m$ let $d=m-n$ and let $R_n$ be the last square root rounded upward. We use $\operatorname{up}(z)=(1+\lfloor10^8\sqrt z\rfloor)/10^8$ to upper bound $\sqrt z$. We give two support inequalities of the form
$$
 S_n\le C_n-\beta_n(R_n+\delta^{(n)}),\qquad \beta_n\ge0. \tag{4}
$$
The bracket is nonnegative. For either support, the slope magnitude $\beta_n$ may thus be rounded **down**.

**First support.** By concavity, $S_n\le n\psi(j_2/m+\delta^{(n)}/n)$. Take
$$
 y=\max(1/3,j_2/m-R_n/n),\qquad
 M=\operatorname{up}(f_H(Q(y))),\qquad
 C_n=nM,\qquad \beta_n=-\frac{(f_H\circ Q)'(y)}{2M}.
$$
At $y=1/3$ this is just the maximum bound. Otherwise use the tangent to $\psi$ at $y$, decreasing the slope magnitude by replacing $\psi(y)$ by $M$ in its denominator. We always have $y<1$.

**Second support.** For $d=0,\ldots,m-1$, put $n=m-d$, let $\omega_n$ use the first $n$ pairs, and retain the top term in the spectral expansion:
$$
 \left(\sum_{i=1}^n w_i\right)^2\le
 \langle\omega_n,U\omega_n\rangle
 =\frac n3\sum_{i=0}^2\|\iota_{\omega_n/\sqrt n}A_i\|^2. \tag{5}
$$
We adapt [L, Mean spectrum on active pairs]. Let $p_{iw}$ be the squared mass of $A_i$ with $w$ particles outside these $n$ pairs. We have $\sum_w p_{iw}=1$ and $\sum_{i,w}w p_{iw}=2d$ by the one-body identity. Keeping the exact signed deviation in (1) for the omitted orbitals,
$$
 \sum_w w p_{2w}=2dj_2/m-2\delta^{(n)}.
$$

As in [J], use **every** nonempty initial set of pairs, even when $n<j_i$. Counts must then be restricted on both sides:
$$
 \max(0,2j_i-2n)\le w\le\min(2d,2j_i). \tag{6}
$$
Indeed $0\le 2j_i-w\le 2n$ and $0\le w\le 2d$. This is the entire feasible range, including $n=1$, where the active degree is only $0,1$ or $2$. An impossible sector contributes zero throughout; it is omitted before evaluating binomial coefficients.

For even $w$ write $y_{iw}$ for the part of this squared mass on the active paired line of half-degree $j_i-w/2$, summed over all outside determinants, and write
$B_{iw}=\binom n{j_i-w/2}/\binom m{j_i}$.

For $z=2$ and $z=2d-2$ use two inequalities
$$
 J(z):=\sum_i\theta_i\sum_{w\in\{0,2d\}} B_{iw} y_{iw}
      +{\bf1}_{d>1}\theta_2 B_{2z} y_{2z}\le P . \tag{7}
$$
Use only feasible indices from (6), counting each index once. At $d=0$ this is (W). At $d=1$ the two distinguished counts are already included as endpoints. At $d=2$ the two inequalities are identical; their prices add.

Here is why (7) holds. Fix the active pairs. At each feasible even outside count, projection onto the active paired line gives an outside $w$-form with squared norm $y_{iw}$. In the expansion of a full paired power, every outside subset of $w/2$ pairs contributes the active unit paired power with coefficient $\sqrt{B_{iw}}$. Give each outside pair an independent uniform phase, and average (W). The squared projections onto different outside pair subsets then add without interference. At $w=0,2d$ all the outside mass on the active paired line contributes, since the outside space at either endpoint is one-dimensional.

At $d>1$ and $z=2$, choose the outside basis putting the outside two-form at position 2 in paired coordinates [R, Lemma 5.7]. Hence its entire squared norm contributes. At $z=2d-2$ do this for its signed conjugate complement on the outside space. Complementing each resulting pair gives a product of all the other pairs, so again the entire squared norm contributes. In each case discard the other nonnegative terms. The two applications may use **different** outside bases: all the retained quantities are invariant under those changes of basis. This proves (7).

**Charging moves in the active space.** Let $g_n=\omega_n/\sqrt n$. On an active primitive string of primitive degree $b$ and raising index $l$ in outside sector $w$ of input $i$, put $t=j_i-w/2$, so $2l+b=2t$. By the pair commutator, the squared lowering and raising factors at $g_n$ are
$$
 G_-=\frac{l(n-b+1-l)}n,\qquad G_+=\frac{(l+1)(n-b-l)}n=G_-+1-2t/n .
$$
Thus the expectation of $U_i$ at $g_n$ is the sum of $G_-$ times the squared masses of the components. The expectation of $D_i$ is the corresponding sum using $G_+$. Indeed exterior multiplication by $g_n$ acts inside the active space and its squared norm on $A_i$ equals the squared lowering norm on $*A_i$.

For $s=0,1$ apply the one-pair move to position 2 at $g_n$:
$$
 \langle g_n,(U_s-c_sD_2)g_n\rangle\le0,\qquad
 c_s=\frac{j_s(m-j_s+1)}{(j_2+1)(m-j_2)} . \tag{8}
$$
These comparisons use cuts of twenty-eight fermions by [U].

For each $d$, divide the nine integers of $\mathcal B_d$ by $10^8$ to obtain
$$
 A'_0,A'_1,A'_2,C,Z,E_0,E_1,L,L'.
$$
Check $Z,E_0,E_1,L,L'\ge0$. For every sector and level verify
$$
\begin{aligned}
 G_-&\le A'_i+wC+{\bf1}_{i=2}wZ\\
 &\quad +\sum_{s=0,1}E_s\big({\bf1}_{i=s}G_- -{\bf1}_{i=2}c_sG_+\big)
       +{\bf1}_{b=0}T_{iw} ,
\end{aligned} \tag{9}
$$
where $T_{iw}$ is the coefficient of $y_{iw}$ in $LJ(2)+L'J(2d-2)$, zero if absent.

In detail $b=0$ occurs only at even $w$ and gives $G_-=M:=t(n+1-t)/n$. Off this line both sides are affine in $G_-$. Test the endpoints of the interval
$$
 \max(0,2t/n-1)\le G_-\le
 \begin{cases}
 M-1 & w\ \text{even},\\
 M-1/2-1/(4n) & w\ \text{odd},
 \end{cases}
$$
when nonempty. This suffices because $G_+\ge0$ and
$M-G_-=b(2n+2-b)/(4n)$, with $b\le n$ and $b$ of the same parity as $w$.

Sum (9) against the squared masses in all inputs. The terms with $E_s$ sum to nonpositive quantities by (8). Use (7) for the last term, then multiply by $n/3$ in (5). The upper bound on $S_n^2$ becomes
$$
 \frac n3\left(\sum_i A_i'+2dC+Z(2dj_2/m-2\delta^{(n)})+P(L+L')\right).
$$
Call this bound $N_n$ when $\delta^{(n)}=-R_n$. It is otherwise $N_n-(2nZ/3)(\delta^{(n)}+R_n)$. We obtain (4) with
$$
 C_n=\operatorname{up}(N_n),\qquad \beta_n=\frac{n Z}{3C_n}
$$
by the square root tangent at $C_n^2$, using $C_n^2\ge N_n$.

**Using the same occupations.** At each $n$ take the support with smaller $C_n$, the first in a tie. Round $\beta_n$ down to multiples of $10^{-8}$. For calculating the majorant only, replace each $C_n$ by the minimum of the bounds from $n$ to $m$, since $S_n$ is nondecreasing. Take the least concave majorant of these bounds including the origin. Check that its successive increments $v_n$ are nonnegative, weakly decreasing and majorize $w$ in the sense of partial sums. Since $w$ and $v$ are both decreasing and nonnegative, summation by parts gives
$$
 u=\sum w_j^2\le\sum v_j w_j\le\sum v_j^2.
$$

For another upper bound put $v_{m+1}=0$, $h_n=v_n-v_{n+1}$, and $\ell_j=\sum_{n\ge j}h_n\beta_n$. Use the **original** $C_n$ in (4). We have
$$
\begin{aligned}
 \sum v_j w_j&=\sum h_n S_n\\
 &\le\sum_n h_n(C_n-\beta_n R_n)-\sum_j \ell_j\delta_j\\
 &\le\sum_n h_n(C_n-\beta_n R_n)+
 \sqrt{\tfrac\gamma2\sum_j (\ell_j-\bar\ell)^2},\qquad
 \bar\ell=\tfrac1m\sum_j \ell_j .
\end{aligned}
$$
This is Cauchy--Schwarz on the single centered diagonal, rather than separately for each $\delta^{(n)}$. The smaller of the two bounds (rounding the last square root upward) is below $H$ by more than $0.00014$ in all mean cases. This contradicts $u\ge H$.

## Simultaneous removals

For this part the original direction estimate [M] suffices. At any eigenvalue $t\ge x$, the same calculation as (3) gives
$$
 R_1(g)\preceq G(t)I,\qquad G(t)=\frac{1/3+\tau t}{1/2-t+(3/2+3\tau)t^2},
$$
since $Q\le 3q(1/3)$. Check by expansion at $x$ that $G$ is decreasing and convex as in [J]. Use [M, The linear tests] in removal units, with **five** linear steps. For $s=2,\ldots,60$ put $h_s=H$ for $s<60$ and $h_{60}=x$; set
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
The strict gap exceeds $0.00097$. At $s=60$ this proves $\lambda_{60}<x$. Taking $s$ equal to the number above $x$ if at least two proves (2); otherwise use $\lambda_1\le H$.

# Exact identities

Read **complete30.jsonl.gz** in increasing order of $m$, then $r$, then $\alpha$. Each line is
$$
 [r,m,b,V,W,h_*,p_*,\mathcal B,\mathcal Y,D',J,Y,\text{tree},a_*,c_*,x_*].
$$
Use $\alpha=a_*/1000,\gamma=c_*/1000$. In the eighteen mean cases $h_*=10000H,\ p_*=100P,\ x_*=100x$, with rows of $\mathcal B$ at $d=0,\ldots,m-1$ and $\mathcal Y$ ordered by $s=2,\ldots,60$, then $i=0,1,2$. In the fifteen other cases set $h_*=p_*=x_*=0$ and use empty $\mathcal B,\mathcal Y$ and tree.

Use the exact identities of [O,V] with the indicated mean cutoffs, using a lower purity row whenever the lower endpoint is positive. The order is as follows [B,T,W,P].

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
python3 -B verifycomplete30.py
python3 -B replaycomplete30.py
python3 -B checkcomplete30.py
~~~

Two exact checks give 27,153 multipliers, 12,492 sign tests and 3,600 cancellations. Counting repeated uses, the trees have 187 null and 1,218 nontrivial leaves. The first check tests 31,869 outside sectors via (6). The second starts instead with active degrees $0,\ldots,2n$, checks that the remaining particles fit in the omitted orbitals, enumerates the possible primitive degrees, and uses transfer weights, complementary cubics and polarization. It uses unrounded individual caps in the active tests and rounds roots with denominator $10^{10}$. For the first support in (4), it decreases the slope magnitude using the lower rounded root in the logarithmic derivative formula for $\psi$. It computes the cost variance by pairwise differences. To adjust the cutoff from [I], the change of the last scalar in step 5 is
$$
 (x-49/20)\left(\operatorname{Tr}(U-\mu I)^2-(H-\mu)^2\right).
$$
Compute $\operatorname{Tr} U^2$ from raw traces in the first calculation, and from the first column of the sandwich in the second. The second also uses $\operatorname{Tr}R_1(B)^2=-900+\sum_s s(61-s)w_s(B,B)$ by the self transfer formula [P].

The third check uses ordinary caps and no lower purity condition on paired examples, tests the pure determinant move comparisons, checks (1) at equality on two-block one-body matrices and checks rejection of 762 changes, including 198 interval and coverage errors and tests on the shortest prefix. There are also 1,368 checks of directional supports, endpoints and paired examples. There are 46,665 direct checks of raising and lowering coefficients using binomial counts. The negative controls also include deleting a positive price in (9). Linear and semidefinite solvers were used only to find candidates.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/six231.pdf).

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/fourall.pdf).

* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/ridge.pdf), Theorem 1.

* [T] [Earlier intervals for 30 fermions and the strict 3% bound](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/thirty.pdf).

* [U] [All even cuts through 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/complete28.pdf) and [index of the earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/README.md).

* [D] [All even cuts from 104 orbitals onward](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/tail30.pdf).

* [E] [Eight-particle bound through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/band8.pdf).

* [P] [Removal matrices, centering and self transfers](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/all28.pdf).

* [W] [Thirty fermions in 104 to 1000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/window30.pdf).

* [M] [Mean spectrum criterion and phase boxes](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/cross52.pdf).

* [L] [Mean spectrum on active pairs](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/tangent54.pdf).

* [B] [Preceding intervals and exact row lists](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/edges30.pdf).

* [C] [Primitive factors and paired overlaps](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/cross42.pdf).

* [I] [Tangent bounds and every cut of thirty fermions in 62 and 64 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/inner30.pdf).

* [V] [Purity intervals and conditional mean spectrum](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/purity30.pdf).

* [J] [All partial sums of pair weights](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/prefix30.pdf).

* [O] [Shared occupation bounds in 72, 84 and 86 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c4acdb385156d79c89512c2d6bc737d66b6c81e9/joint30.pdf).
