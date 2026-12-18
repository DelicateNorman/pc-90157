---
title: "An exact regime for Yang pairing at arbitrary even cut order"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Results

Work in $\mathbb C^{2m}$ with increasing determinants orthonormal and ordinary exterior products. Let $r,k,l$ be positive integers of sum $m$. Put
$$
 f=\binom{r+k}r\binom{r+l}r\bigg/\binom mr,\qquad
 c_r=\max_{1\le h\le 2r}h^2(2r+1-h).
$$

**Theorem 1.** For $l>r$ and
$$
 c_r\left(\frac1{2k}+\frac1{2(l-r)}\right)\le\frac1{64}, \tag{1}
$$
the maximum of $\|XY\|^2$ over arbitrary complex unit forms of degrees $2r,2l$ equals $f$. It suffices to have $k\ge64c_r$ and $l-r\ge64c_r$. This is a finite exact result for every cut order $2r$, with no pairing assumption on the inputs and no error term. It includes growing $r$: $c_r\le4(2r+1)^3/27$ by ordinary maximization.

For $2n$ particles, keeping $2r$ of them, apply the theorem with $\{k,l\}=\{n-r,m-n\}$ and $l$ the larger. Indeed maximize the squared absolute coefficient of volume in a product of three unit forms of degrees $2r,2k,2l$. Maximizing in any one position is signed conjugate complementation, so all permutations give the same sharp value. Fixing one position first gives the squared largest singular value of the split of its complement. Thus the bound in [Q] is sharp at trace $\binom{2n}{2r}$ when (1) holds. For fixed $r$ this gives exact optimality once both the remaining particle count and the number of holes are sufficiently large. Compare the leading-order result [R2, Theorem 8].

**Theorem 2.** For $r=3$ the same conclusion holds if $k\ge u,\ l\ge v$ for **any** column in this table:
$$
 \begin{array}{c|rrrrrrrrrrrr}
 u&7&8&9&10&11&12&13&14&15&16&17&18\\
 v&160&66&44&35&29&26&24&22&20&19&18&18
 \end{array} \tag{2}
$$
Consequently, together with our previous results [P], the six-particle bound in [Q] holds for **all** $3<n<m$ when $m\ge170$ (at least 340 orbitals). In fact, sort $k\le l$. For $k\le6$ use [P] and the two-particle theorem. If $7\le k<18$ then $l=m-3-k$ reaches the indicated threshold, and for $k\ge18$ use the last column. Also [P] covers $m\le27$. This leaves at most 295 pairs in the six-particle problem: for each $7\le k\le17$ take $\max(k,25-k)\le l<v(k)$, with $v(k)$ from (2).

In both theorems the paired powers in a common basis attain $f$. We prove the bound, not uniqueness of these optimizers. The general finite conjecture [R1, Conjecture 5.6] remains open here. Theorem 1 requires no coefficient data and neither theorem uses the numerical certificates of [P]; those are used for the stated combined coverage.

# Two trace vectors

Here $a=2r$, $b=2l$, $N=2m$. Let $A[i]$ denote the matrix of $\langle e_I e_J,A\rangle$ at $|I|=i$, for increasing indices of total length $\deg A$. Set $R_i(A)=A[i]A[i]^*$ (inner product linear in the second entry). Write $*$ on forms for signed conjugate complementation. For $0\le h\le a$ put
$$
 T_h=\operatorname{Tr}R_h(X)R_h(Y),\qquad
 U_h=\operatorname{Tr}R_h(X)R_h(*Y).
$$

Then $T_0=U_0=1$ and
$$
 U_i=\sum_{h=0}^i(-1)^h\binom{a-h}{i-h}T_h,\qquad U_a=\|XY\|^2. \tag{3}
$$
Indeed summing $\|(\iota_{e_J}X)Y\|^2$ over $|J|=a-i$ gives $U_i$ by complementation, where $\iota_g$ is adjoint to multiplication by $g$. Multiplication by an $i$-form on $Y$ has the same norm as removal of that form on $*Y$. The removed columns of $X$ give $R_i(X)$ when their outer products are summed. For the other expression expand the squared exterior product by the Laplace expansion of the determinant pairing. Exchanging $h$ indices between the two factors contributes $(-1)^{h^2}$ times the trace product of their $h$-splits: the blocks $(K,L),(M,H)$ on the left are paired with $(K,M),(L,H)$ on the right, with $|L|=|M|=h$. For the removals there are $\binom{a-h}{a-i}$ choices in the unexchanged part of the original first factor, and the signs from sorting those indices occur twice. This gives (3); see also [P, Four-particle theorem, (2)].

For a vector $V$ indexed by $0,\ldots,a$ define
$$
 Q_h^{(p)}(V)=\sum_{j=0}^{a-h}
 \frac{(-1)^j\binom{h+j}h^2}{\binom{2p+2h+j+1}j}\,V_{h+j}.
$$
We use the following facts:
$$
 Q_h^{(k)}(T)\ge0,\qquad Q_h^{(l-r)}(U)\ge0. \tag{4}
$$
Both vanish for every odd $h$ on the paired trial. We give the transfer proof, including the vanishing argument.

## Transfers and paired contact

Let $B$ be $*Y$ or $Y$, with degree $c=a+2p$ ($p=k$ or $l-r$), and let $V=T$ or $U$ respectively. Thus $V_i=\operatorname{Tr}R_i(X)R_i(*B)$. Regard $X\otimes B$ as a form in two copies of $\mathbb C^N$ of bidegree $(a,c)$, using first-copy orbitals before second-copy ones. Let $E$ be the derivation taking each second-copy orbital to its first-copy counterpart and killing the first copy. Its adjoint $F$ does the reverse. The commutator $[F,E]$ is the second degree minus the first. Consequently the orthogonal decomposition into strings starts at vectors $v\in\ker F$ of bidegree $(s,a+c-s)$, $0\le s\le a$:
$$
 F E^d v=d(a+c-2s-d+1) E^{d-1}v .
$$
Indeed split off $\ker F$ and $\operatorname{im} E$ recursively in the indicated bidegrees. The formula follows by commuting $F$ past $E$, and gives orthogonality for different starts upon moving the powers across inner products.

Let $w_s(X,B)$ be the squared norms of the components starting at $s$. Applying $F^i/i!$ multiplies these squared norms by $\binom{a-s}i\binom{c-s+i}i$ by the displayed recurrence. On the other hand, the coefficient of $t^i$ under the substitution $e_j^{(1)}\mapsto e_j^{(1)}+t e_j^{(2)}$ is $F^i/i!$ applied to the tensor. At a fixed remaining first-copy determinant $J$, the second-copy form is $(\iota_{e_J}X)B$. This gives the sum of squared products after $a-i$ removals in (3), with $Y$ replaced by $B$. Thus
$$
 V_i=\sum_{s=0}^a\binom{a-s}i\binom{c-s+i}i w_s(X,B)
     =\sum_{h=i}^a \frac{\binom hi^2}{\binom{2p+2h}{h-i}}\,q_h,
 \qquad q_h=\binom{2p+2h}h w_{a-h}(X,B). \tag{5}
$$

The inverse is $q_h=Q_h^{(p)}(V)$. To check, the coefficient of $q_{h+n}$ in the latter expression is $\binom{h+n}h^2$ times
$$
 \sum_{j=0}^n
 \frac{(-1)^j\binom nj^2}
 {\binom{x+j+1}j\binom{x+2n}{n-j}},\qquad x=2p+2h .
$$
This is one for $n=0$. For $n>0$ the sum is $n!(x+1)!/(x+2n)!$ times the alternating binomial sum of $(x+n+j)!/(x+1+j)!$, a polynomial of degree $n-1$ in $j$, so it vanishes. This proves (4).

For contact put $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ and $P_d=\omega^d/(d!\sqrt{\binom md})$ in the chosen orthonormal basis. Take $X=P_r$, $Y=P_l$. Their squared product norm is $f$ by counting and $*Y=P_{m-l}$ up to phase. In two copies write $x,z$ for the corresponding two-forms $\omega$ on the first and second copy, and $y=Ez$. Directly
$$
 Ex=Fz=0,\quad Ez=Fx=y,\quad Ey=2x,\quad Fy=2z .
$$
These even forms commute. First work in the formal polynomial ring with these derivations. In homogeneous degree $d$, a basis is
$$
 E^j\left(z^{d-2s}(y^2-4xz)^s\right),\qquad
 0\le s\le\lfloor d/2\rfloor,\qquad 0\le j\le 2d-4s .
$$
Indeed the starting polynomials are killed by $F$, with first degree $2s$ for the bidegrees $(2,0),(1,1),(0,2)$ of $x,y,z$. The same commutator recurrence shows independence in each bidegree by applying the highest occurring power of $F$ first. The count is $\binom{d+2}2$.

Now substitute the actual two-forms. Substitution intertwines $E,F$, so $x^r z^{c/2}$ has only even starts even if some strings map to zero. The paired tensor is proportional to this monomial. Since $a$ is even, (5) proves the asserted odd vanishing in both cases.

# Proof of Theorem 1

We construct positive multipliers on the odd rows of (4) by a perturbation argument. The estimates below are uniform in the number of rows.

## Normalization and leading terms

Let
$$
 \tau=\frac1{2k}+\frac1{2(l-r)},\qquad \varepsilon=c_r\tau,\qquad
 \alpha=\frac1{2k\tau},\quad\beta=\frac1{2(l-r)\tau}.
$$
Thus $\alpha+\beta=1$ and $\varepsilon\le1/64$. Define $s_0=1$ and
$$
 \frac{s_h}{s_{h-1}}=
 \begin{cases}
 a-h+1,& h\text{ odd},\\
 1/(h^2\tau),& h\text{ even}.
 \end{cases}
$$
Use formal coordinates $v_h=T_h/s_h$, writing $A_i=v_{2i}$ for $0\le i\le r$ and $B_i=v_{2i+1}$ for $0\le i<r$. Let $D$ be the matrix of (3) in this scaling, so $(Dv)_h=U_h/s_h$. Let $\mathcal P_\theta$ send a scaled vector $v$ to the odd rows
$$
 (\mathcal P_\theta v)_i=Q_{2i+1}^{(p)}((s_h v_h)_h)/s_{2i+1},\qquad
 \theta=1/(2p\tau),\quad p=k\ \text{or}\ l-r .
$$
The notation $\mathcal P_\beta^+$ means append to $\mathcal P_\beta$ the last coordinate row $v\mapsto A_r$ at index $r$.

Our two row systems and their leading approximations are
$$
 \begin{array}{c|cc}
       &\text{actual}&\text{leading}\\\hline
 R &\mathcal P_\alpha&R^0_i=B_i-\alpha A_{i+1}\\
 S &\mathcal P_\beta^+ D&S^0_i=A_i-B_i-\beta A_{i+1}
 \end{array}\quad(0\le i<r),\qquad S^0_r=A_r .
$$
The last actual row $S_r$ is the objective $U_a/s_a$. At leading order,
$\sum_{i<r}R_i^0+\sum_{i\le r}S_i^0=A_0$.

Assign level $\lfloor h/2\rfloor$ to coordinate $h$ and level $i$ to row $i$ of $R,S$ or $\mathcal P_\theta$. For a matrix with these levels use the weighted column norm
$$
 \|M\|_*=\max_j\sum_i 2^{|\operatorname{lev}(i)-\operatorname{lev}(j)|}|M_{ij}|.
$$
The triangle inequality for level distances gives submultiplicativity.

## Two elementary matrix estimates

Define $D^0$ to give $A_i$ at even indices and $A_i-B_i$ at odd indices. Let $\mathcal P_\theta^0$ give $B_i-\theta A_{i+1}$, retaining the unchanged last row if appended. These matrices give precisely the leading systems above. We claim
$$
 \|D-D^0\|_*\le 3.1\varepsilon,\qquad
 \|D\|_*\le 2+2\varepsilon,\qquad
 \|\mathcal P_\theta-\mathcal P_\theta^0\|_*\le 3\theta^2\varepsilon . \tag{6}
$$

For a column of $D$, moving down by $j$ places gives an absolute entry equal to the product of $j$ successive factors
$$
 (a-h+1)s_{h-1}/s_h
$$
at the indices $h$ entered, divided by $j!$. Including the level weights, the factors are one at odd indices and at most $2\varepsilon$ at even indices. Starting at an even column, terms at distances zero and one agree with $D^0$ and the tail is at most $2\varepsilon\sum_{j\ge2}1/j!<2\varepsilon$. Starting at an odd column, the diagonal agrees and the tail is at most
$$
 2\varepsilon+\varepsilon+(2\varepsilon)^2\sum_{j\ge3}1/j!
 \le 3.1\varepsilon .
$$
This gives the first two bounds, also at truncated endpoints.

In an odd row indexed by $h=2i+1$ before reindexing, the absolute entry of $\mathcal P_\theta$ at column $h+j$ is bounded by the product of
$$
 t^2 s_t/(2p\,s_{t-1}),\qquad t=h+1,\ldots,h+j ,
$$
divided by $j!$, using $\binom{2p+2h+j+1}j\ge(2p)^j/j!$. The weighted factors are $2\theta$ for an even $t$, and at most $\theta\varepsilon$ for an odd $t$. For $j=0$ there is no error. For $j=1$ the exact entry is $-\theta\,2p/(2p+2h+2)$, so the weighted error is at most $2\theta^2\varepsilon$, since $2h+2\le2a\le a^2\le c_r$.

In an odd column the remaining distances are even and contribute at most $2\theta^2\varepsilon\sum_{j\ge2}1/j!$. In an even column the remaining distances are odd, at least three, and contribute at most $4\theta^3\varepsilon\sum_{j\ge3}1/j!$, since each further pair costs at most $2\theta^2\varepsilon\le1$. The sums from two and three are less than $3/4$ and $1/4$ respectively. This proves (6), also with the appended row.

## Positivity by continuation

Since the leading $\mathcal P_\beta^+$ has norm at most $1+2\beta\le3$, (6) gives
$$
 \begin{aligned}
 \tfrac54\|R-R^0\|_*+\|S-S^0\|_*
 &\le \left[\tfrac{15}4\alpha^2+3(2+2\varepsilon)\beta^2+3(3.1)\right]\varepsilon\\
 &<\tfrac14.
 \end{aligned} \tag{7}
$$
Indeed $\alpha^2+\beta^2\le1$ and the bracket is less than 16. For $S$ use the change in the first factor times the actual $D$, then the leading first factor times $D-D^0$.

Interpolate each of $R,S$ linearly from its leading to its actual matrix, with parameter $t\in[0,1]$. Seek multipliers $x_i$ for $R_i$ and $y_i$ for $S_i$, fixing $y_r=1$, so that their combined row vanishes on **every column except** $A_0$. These are $2r$ linear equations in $2r$ unknowns. At $t=0$ their unique solution has all multipliers one. Consider the closed region
$$
 \tfrac34 y_i\le x_i\le\tfrac54 y_i,\qquad
 \tfrac12 y_i\le y_{i+1}\le 2 y_i\qquad (0\le i<r).
$$
It is compact with all entries positive, since $y_r=1$.

At any solution in the region, the contribution from deviations from leading order in a column of level $j$ has magnitude less than $y_j/4$, by (7) and $y_i\le2^{|i-j|}y_j$. Thus the columns $B_i$ and $A_{i+1}$ respectively imply
$$
 |x_i-y_i|<y_i/4,\qquad
 |y_{i+1}-\alpha x_i-\beta y_i|<y_{i+1}/4 .
$$
The second gives $3/5<y_{i+1}/y_i<5/3$ using the first and $\alpha+\beta=1$. Every solution in the region is therefore interior. At such a solution the system is nonsingular: a nonzero null direction would give a line of solutions meeting the boundary. The set of parameters admitting a solution in the region is now both closed by compactness and relatively open by invertibility and interiority. Since it contains zero, it contains one.

For the actual matrices we have proved
$$
 \sum_{i<r}x_i R_i+\sum_{i<r} y_i S_i+U_a/s_a=\text{constant}\cdot A_0 .
$$
For unit forms $A_0=1$. Evaluation on the paired powers gives constant $f/s_a$, since all the odd rows vanish there. The remaining terms on the left besides $U_a/s_a$ are nonnegative by (4), proving Theorem 1.

# Six particles: proof of Theorem 2

We use an exact scalar identity in two variables instead of the uniform perturbation estimate. Set $a=6$ and abbreviate $w_j=w_j(X,Y)$, $Q_j=Q_j^{(k)}(T)$. The six rows on the right of
$$
 f T_0-U_6=y_1 w_1+y_2 Q_1+y_3 w_3+y_4 Q_3+y_5 w_5+y_6 Q_5 \tag{8}
$$
are nonnegative by (4)–(5). The following finite instructions give the rational functions $y_i(k,l)$, verify the identity and prove strict positivity throughout the union of quadrants (2).

1. Work in the seven formal coordinates $T_0,\ldots,T_6$. Compute $U$ by (3) and the $Q_j$ by the alternating formula above. Compute $w_0,\ldots,w_6$ by triangular substitution in
$$
 U_{6-i}=\sum_{j=0}^i\binom{6-j}{i-j}
                   \binom{2l+6-i-j}{6-j} w_j,\qquad 0\le i\le6 ,
$$
which is (5) with $B=Y$.
2. Solve (8) for the coefficients at $T_0,\ldots,T_5$ over $\mathbb Q(k,l)$ by elimination in the displayed order. All six successive pivots are nonzero in the function field. Check all seven equations, including the unused one, by substitution.
3. Take each reduced fraction with integer numerator and denominator, relatively prime as a pair in $\mathbb Z[k,l]$, with positive leading denominator coefficient in lexicographic order $k,l$. For each column of (2) substitute $k=u+x,\ l=v+y$ in all twelve polynomials. All have positive constants and no negative coefficients. In particular the denominators are nowhere zero on these quadrants; we need not divide by the elimination pivots after specialization.

The following table gives the total degrees and counts of nonzero terms before translation.
$$
 \begin{array}{c|rrrrrr}
 & y_1&y_2&y_3&y_4&y_5&y_6\\\hline
 \deg\text{ numerator}&15&12&14&12&13&12\\
 \deg\text{ denominator}&9&9&9&10&9&11\\
 \text{numerator terms}&63&48&52&54&42&58\\
 \text{denominator terms}&42&42&42&49&42&56
 \end{array}
$$
This proves (8) with the stated signs and hence the sharp upper bound. The instructions in **verifywide.py** use exact polynomial arithmetic. **wide.json** gives the six numerator-denominator pairs; triples $[i,j,c]$ denote terms $c k^i l^j$.

# Independent checks

**replaywide.py** uses the weights $w_s$ as coordinates and computes
$$
 T_i=\sum_{s=0}^6 w_s\sum_{j=0}^i
 (-1)^j\binom{6-s}j\binom{2l-s}j\binom{s}{i-j},
 \qquad U_6=\binom{2l+6}6 w_0 .
$$
For the first formula use (3) twice (the signed binomial transform is an involution) and (5), or expand $\sum_h U_h(-t)^h(1+t)^{6-h}$ and use Vandermonde's identity. Recover $Q_h$ by descending substitution in (5).

The change to weights has degree at most six and is invertible by (3) and (5). To bound the degree of the cleared identity in these coordinates, use all six denominators of the $y_i$ (total 57), the degree-three denominator of $f$ and the three products of consecutive factors from the alternating formulas for $Q_1,Q_3,Q_5$ (degrees five, three and one). Each such product is the longest denominator in its sum up to constants. Replacing a multiplier denominator by its numerator adds at most six. Thus $57+3+9+6+6=81$ bounds the total degree. The program checks (8) on the 3,403 nodes $k=18+i,l=18+j$ for integers $i,j\ge0$ with $i+j\le81$, sufficient by triangular binomial interpolation. It checks 11,976 forward differences for the translated signs in the basis $\binom xi\binom yj$ and rejects changes to all twelve polynomials.

**checkwide.py** tests complement traces, triangular inversion and paired contact on ten direct exterior products, then (6) at the boundary and with unequal parameters for nine orders, all in exact arithmetic. It also solves 27 normalized dual systems exactly and verifies strict multiplier ratios and the paired constant. These examples are supplementary; Theorem 1 does not rest on finite sampling.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
* [R1] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6. [R2] Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5 and Theorem 8.
* [P] Zhang and Cui, [earlier materials for #2431](https://github.com/DelicateNorman/pc-90157/blob/5974d17b96fd6baa5604d65e37aa38629e17437d/README.md): [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/5974d17b96fd6baa5604d65e37aa38629e17437d/fourall.pdf), [Two six-forms](https://github.com/DelicateNorman/pc-90157/blob/5974d17b96fd6baa5604d65e37aa38629e17437d/sixall.pdf), [Fourteen and sixteen particles](https://github.com/DelicateNorman/pc-90157/blob/5974d17b96fd6baa5604d65e37aa38629e17437d/sixteen.pdf), [Six-particle cut of eighteen](https://github.com/DelicateNorman/pc-90157/blob/5974d17b96fd6baa5604d65e37aa38629e17437d/sixby12.pdf), [Eighteen particles](https://github.com/DelicateNorman/pc-90157/blob/5974d17b96fd6baa5604d65e37aa38629e17437d/eighteen.pdf) and finite comparisons through 54 orbitals in the index. The projection and transfer methods here develop the ones in those notes.
