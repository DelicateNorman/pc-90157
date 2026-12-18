---
title: "Yang pairing for all even cuts of eighteen fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

On $\mathbb C^{2m}$ take increasing determinants orthonormal, ordinary exterior multiplication and the inner product linear in the second variable. Let $m\ge10$. For arbitrary unit complex forms $X,Y$ of degrees eight and ten respectively,
$$
 \|XY\|^2\le f=126\,\frac{\binom{m-5}4}{\binom m4}. \tag{1}
$$
The maximizers are precisely $P_4,P_5$ in a common orthonormal basis, up to separate phases, where
$$
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},\qquad P_j=\frac{\omega^j}{j!\sqrt{\binom mj}} .
$$

Thus the largest eigenvalue of the eight-particle reduction of eighteen fermions at trace $\binom{18}8=43758$ has sharp upper bound (1) in [Q], with only paired equality. Together with Yang's two-particle theorem [R], the four-particle theorem [F], the six-particle cut of eighteen [B] and transposition, this proves the assertion in [Q] at **every** even cut of eighteen particles. Including the preceding results [A] and those cited there, for all $1\le t<n<m$ with $n\le9$,
$$
 \max_{\|\Psi\|=1}\lambda_{\max}\left(\gamma^{(2t)}_\Psi\right)
 =\frac{\binom nt\binom{m-n+t}t}{\binom mt}
$$
at trace $\binom{2n}{2t}$, with maximizers the unitary and phase orbit of $P_n$. We do not settle the unrestricted problem for larger particle numbers.

The new proof has two parts. At large $m$ we add projections at orders five and six to the previous polynomial method. For intermediate $m$ we use the six-particle bounds on **three different forms** and a sharper exclusion using the complementary nine-pair position.

For $10\le m\le27$ use earlier results as follows. In the trilinear volume formulation the half-degrees are $(4,5,m-9)$ in any order. For $m=10,11$ use [R, F]; for $m=12,13$ use [A] at $(3,4,5),(4,4,5)$ respectively; for $m=14$ use [D] at $(4,5,5)$. For $15\le m\le27$ the previous comparisons **cross42**, **cross46**, **cross48**, **cross52**, **cross54** in the [index](https://github.com/DelicateNorman/pc-90157/blob/c5bb7b1fc0712415f1e5e542e6eef91db05cdf6f/README.md) apply with the same equality cases. Neither exception in the first theorem of **cross54** occurs. The rest of the argument assumes $m\ge28$.

# Trace rows

We use the derivations in [A, Positions and traces through (5)] as part of this proof. We specify the rows and extensions to higher order here. Write $j=(4,5,m-9)$, $b_s=2j_s$, $N=2m$. Maximize the squared absolute coefficient of volume in the product of unit forms $A_s$ of degrees $b_s$ at positions $s=0,1,2$. Denote this maximum by $F$ and choose phases for positive volume. Ordered determinant complementation with the permutation sign and conjugation is denoted by $*$. Maximizing in the third position gives the maximum in (1); fixing it first gives the squared largest singular value of the split of $*A_2$. Paired powers give $F\ge f$ by counting. Norming each position gives $A_s A_t=\sqrt F\,*A_a$ for distinct positions and $\sum_s R_1(A_s)=I$ by applying the occupation of a unit orbital as a derivation to volume.

Use $R_i(A)=A[i]A[i]^*$ where the split has entries $\langle e_I e_J,A\rangle$ at $|I|=i$. Define
$$
 T_i(s,t)=\operatorname{Tr} R_i(A_s)R_i(A_t),\qquad
 S_q(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}q T_i(s,t).
$$

Here $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$ by transposition and $F=S_0(0,1)$. Use the five vanishing rows
$$
 E_s=\sum_t T_1(s,t)-b_s\quad(0\le s\le2),\qquad
 E_3=S_0(0,2)-F,\qquad E_4=S_0(1,2)-F .
$$
For each pair $s<t$ use the nonnegative transfer weights and rectangular projections of [A], computed by increasing and decreasing triangular substitution respectively:
$$
 \begin{aligned}
 S_i(s,t)&=\sum_{h=0}^i\binom{b_t-h}{i-h}\binom{b_s+b_t-i-h}{b_s-h} w_h(s,t),\\
 T_i(s,t)&=\sum_{h=i}^{b_s}
 \frac{\binom hi^2}{\binom{N-b_s-b_t+2h}{h-i}} Q_h(s,t).
 \end{aligned}
$$
In the row lists let $\mathcal W$ denote 26 scalar rows. For $(s,t)=(0,1),(0,2),(1,2)$ in order, and within each pair $i=1,3,\ldots,b_s-1$ in order, append $w_i(s,t), Q_i(s,t)$ alternating.

For $0\le h\le8$ use the positive semidefinite matrix
$$
 M_h(s,t)=T_h(s,t)-\sum_{i=0}^{h-1}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}} M_i(s,t).
$$
As in [A], this is the real Gram matrix of the $R_h$ projected onto the kernel of common-index contraction. The argument applies also for $5\le h\le8$: the matrix bidegree is $(h,h)$ with $2h\le N$, and $h\le b_s$ for every position. Use a prime to restrict to positions $0,1$.

For even $h=2,4,6$ write $g_s=\binom{j_s}{h/2}\binom{m-j_s}{h/2}$. Let $J_h$ be the compression of $M_h$ by the rows $e_s^t-(g_s/g_0)e_0^t$ for $s=1,2$, using coordinate unit vectors. Index the compressed matrix by $1,2$. At order six we only use $J_6(1,1)$, a combination of the entries of $M_6'$.

# Removal estimates

Fix an omitted position $a$, let $s<t$ be the other positions, and put $p=m-j_a$. For $h=2,4,6$ we have $R_h(*A_a)\preceq\lambda_h I$, with
$$
 \lambda_h=\binom p{h/2}\binom{j_a+h/2}{h/2}\bigg/\binom m{h/2}.
$$
At orders two and four this follows from [R] and [F]. At order six the three half-degrees are $(3,j_a,p-3)$. Thus for $a=0,1$ apply [A] to $(3,4,m-7),(3,5,m-8)$; for $a=2$ apply [B] to $(3,6,m-9)$. These earlier theorems do not require (1).

Define $v=(\binom{b_s}h,\binom{b_t}h)^t,\ d=\binom{2p}h$, and
$$
 x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),\qquad
 U=\begin{pmatrix}S_h(t,s)&x\\ x&S_h(s,t)\end{pmatrix},
 \qquad B=\frac{U-(F-f)vv^t/d}{f}.
$$
Let $P$ be the order-$h$ trace matrix on $(A_s,A_t,*A_a)$, using
$$
 \begin{aligned}
 H_i(y)&=\operatorname{Tr}R_i(A_y)R_i(*A_a)
     =\sum_{l=0}^i(-1)^l\binom{b_y-l}{i-l}T_l(y,a),\\
 \operatorname{Tr}R_h(*A_a)^2&=\sum_{i=0}^h(-1)^i\binom{2p-i}{h-i}H_i(a).
 \end{aligned}
$$
Use the matrix
$$
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda_h\succeq0 . \tag{2}
$$
For clarity, this is [A, (4)] applied also at $h=6$. Let $\iota_g$ be adjoint to multiplication by $g$. On $h$-forms take the conjugate-linear maps
$$
 B_s g=(\iota_g A_s)A_t/\sqrt F,\qquad B_t g=A_s(\iota_g A_t)/\sqrt F,\qquad Wg=\iota_g(*A_a).
$$
Their real Hilbert–Schmidt Gram has upper block $U/F$. The determinant expansion of [A] for the cross term swaps blocks of lengths $i-h$ and $i$, retaining sign $(-1)^i$ because $h$ is even; one chooses the $h$ removed indices among the $i$ exchanged ones. Thus at $h=6$ it gives exactly the displayed $x$. Norming gives $\langle Wg,B_y z\rangle=\langle z,R_h(A_y)g\rangle$, and likewise for $W$ and $*A_a$. The last column is therefore $(v^t,d)^t$.

Projecting off $W$ gives $U/F-vv^t/d\succeq0$, so replacing $U/F$ by $B$ increases the Gram by a positive semidefinite block, since $F\ge f$. In conjugate coordinates left multiplication by the adjoint of the matrix of $W$ takes the three maps to the transposed reductions. Its squared operator norm is bounded by $\lambda_h$; applying this to all real linear combinations gives (2).

Use $K_h(a)$ in the displayed order, with indices $0,1,2$. As in [A, (5)], put
$$
 \begin{aligned}
 G_a&=(I_2\mid -c)K_2(a)(I_2\mid -c)^t,
 & c&=\left(\binom{j_s}2,\binom{j_t}2\right)^t\bigg/\binom p2,\\
 L_a&=z^t K_4(a)z,
 & z&=\left(1,-\frac{\binom{j_s}3 j_t}{j_s\binom{j_t}3},
             \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t .
 \end{aligned}
$$

# All $m\ge320$

Throughout the certificates, a symmetric multiplier is given by its lower triangle in row order, diagonal included. Use trace pairings, counting off-diagonals twice. Use formal coordinates $1$, all $T_i(s,t)$ for $s<t,1\le i\le b_s$, and the self traces through orders $4,5,4$ respectively. Use self symmetry and $T_0=1$, with $F=S_0(0,1)$ throughout.

Take the following ordered list:
$$
 \begin{aligned}
 &E_0,E_1,E_2,E_3,E_4,\quad F-f,\quad \mathcal W,\quad L_0,L_1,L_2,\\
 &M_1',\quad J_2,\quad G_0,G_1,G_2,\quad M_3,\quad J_4,\quad M_5(1,1),\quad J_6(1,1).
 \end{aligned}
$$

**Polynomial identity.** The 61 integer polynomials under key **45** of **tail45.json**, listed in ascending powers of $u=m-320$ beginning at degree zero, give zero as the weighted sum of these rows. From $F-f$ onward the multipliers are positive or positive definite at $u\ge0$.

Here are finite verification instructions. Form the rows over $\mathbb Q(u)$ by the preceding formulas. The monic least common multiple of their reduced entry denominators has degree 34 with positive constant and no negative coefficients. Multiply the rows by this polynomial. The cleared entries have degree at most 38; the multipliers have degree at most 105. Expand the weighted sum through degree 143 and check zero in each of the 40 coordinates. For each scalar multiplier from $F-f$ onward and each leading principal minor of each matrix multiplier, check positive constant and no negative coefficients in $u$ (5,453 nonzero coefficients in total).

It follows that $F=f$ and $G_2=0$, since each summand is nonnegative and the multiplier on $G_2$ is positive definite. For $a=2,h=2,p=9$ the first difference $B_0-c_0 W$ has real inner product $4\cdot5/(9-1)=5/2$ with $W$. Thus the bound on the squared norm of $W$ must be attained; otherwise (2) would be strict on that direction. By [R] the form $*A_2$ is paired. The whole-pair block argument of [A, Sharpness and all equality cases] now applies with $r=4,k=5$ since $m>9$. Hence all positions are paired in that same basis up to phase.

# The interval $28\le m\le319$

Assume a maximizing triple exists which is not simultaneously paired. We will sharpen the three caps at order **two** under this assumption and obtain a contradiction. No maximality of a ratio across different triples is needed.

For each $m$ the corresponding line of **fin45.jsonl** is $[m,V,Y]$. The seven integers of $V$ divided by $10^6$ are
$$
 \sigma,\quad \eta_0,\eta_1,\eta_2,\quad d_0,d_1,d_2.
$$
We show that the $d_a$ are valid upper bounds on the largest eigenvalues of $R_2(*A_a)$.

## Overlap exclusion

Apply the paired overlap argument of [C, Pair caps under the nonpairing hypothesis]. Put $o_i=j_i/(m-j_i)$ and $v_i=\binom{j_i}2/\binom{m-j_i}2$. The rational tests are
$$
 \tfrac12<\sigma<1,\qquad \sigma^2-\sigma+2\prod_i o_i>0,\qquad
 \sigma^2>v_0v_1,\qquad \sigma^3>\sigma\sum_{i<t}v_i v_t+2v_0v_1v_2 .
$$
For $a=0,1,2$ let $s,t$ be the remaining positions and $y=3\sigma/(2-\sigma)$. Check
$$
 0<\eta_a<\min(1,y),\qquad
 4\eta_a-(y-\eta_a)^2>\sqrt{o_s o_t}\left(4-(y-\eta_a)^2\right)>0
$$
by checking signs before squaring. These imply $|\langle P_{j_a},A_a\rangle|<\eta_a$ in every orthonormal basis. Indeed the first four tests bound the maximal sum of real paired coefficients by $y$ over fixed-volume bases and phases of product one [C]. A coefficient of modulus at least $\eta_a$ gives, by norming and choosing the other phases, a sum at least
$$
 \eta_a+2\sqrt{(\eta_a-\sqrt{o_s o_t})/(1-\sqrt{o_s o_t})}>y,
$$
contradicting the bound.

## Creation and complementary removal

Fix $a$, put $q=j_a,\ \eta=\eta_a,\ d_*=d_a$ and
$$
 D=\frac{(q+1)(m-q)}m,\qquad L=\frac{m(D-1+\eta^2)}{d_*}.
$$
Check $1<d_*<D$. Suppose $d'>d_*$ is the largest squared creation norm $\|g A_a\|^2$ on unit two-forms, attained at $g$. By complementation it is also the largest eigenvalue of $R_2(*A_a)$. Take a basis in which $g$ has nonnegative canonical pair coefficients $w_i$ with $\sum_i w_i^2=1$, and put $S=\sum_i w_i$. Then $S^2\le L$ by [C, (6)]: retaining this top eigenvector when testing creation at $\omega/\sqrt m$ gives $d'S^2/m\le D-1+\eta^2$, since the first drop of the squared raising factor is one.

For any unit $2n$-form $V$, sample a determinant according to its squared coefficients in these coordinates. Let $x$ be the mean sum of the weights $w_i$ on occupied pairs, with half weight on singles. Let $z$ be the analogous mean with $w_i^2$. Recall [C, (7)]:
$$
 x^2\le n z,\qquad
 \|g V\|^2\le 1+Sx-x^2-z,\qquad
 \|g V\|^2\le(n+1)(1-z). \tag{3}
$$
The first follows by Cauchy–Schwarz and Jensen. For the middle bound apply weighted Cauchy–Schwarz to the possible added pairs in each output. For an input with occupied and empty whole-pair weight sums $O,E$, the cost is $OE$ plus the sum of squared weights on empty pairs. With $X$ the input weight including half singles, $OE\le X(S-X)$. Average and use Jensen. The last bound uses the unweighted count of at most $n+1$ possible whole pairs in the output.

**Positions 0 and 1.** Apply (3) to $A_a$. Check
$$
 J=q\left(1-\frac{d_*}{q+1}\right),\qquad
 4(q+1)^2 J\le q^2 L,\qquad LJ<q^2.
$$
Thus $x^2\le J$. The upper bound $1+\sqrt L\,x-(1+1/q)x^2$ is increasing up to $\sqrt J$ and there equals $d_*-q+\sqrt{LJ}<d_*$, impossible.

**Position 2.** Here $q=m-9$. Apply (3) instead to $V=*A_2$, with $n=9$. We have $d'=\|\iota_g V\|^2$ and
$$
 \|g V\|^2-d'=1-2z.
$$
This follows by anticommutation: creation on one pair commutes with removal on another, and on the same pair the commutator of removal and creation is one minus the two orbital occupations. Consequently
$$
 d'\le n-(n-1)z,\qquad d'\le Sx-x^2+z.
$$

Set $P_*=(n-d_*)/(n-1)$ and $J=nP_*$. Check $4J\le L$ and $LJ<n^2$. Now $z\le P_*$ and $x^2\le J$, so the second upper bound gives
$$
 d'\le\sqrt L\,x-x^2+P_*
 \le\sqrt{LJ}-J+P_*
 =d_*-n+\sqrt{LJ}<d_* .
$$
The middle inequality uses monotonicity on $[0,\sqrt J]$. This contradiction proves the last cap as well.

## Finite certificates

In $G_a$ use $d_a$ in place of $\lambda_2$ for each position. No other order changes. Define $V_a$ as the first diagonal entry of $K_6(a)$ if $a=0,1$, and the full three-by-three matrix $K_6(2)$ if $a=2$. Extend the formal coordinates above by $T_5(2,2),T_6(2,2)$, giving 42 coordinates. Use this ordered list:
$$
 \begin{aligned}
 &E_0,E_1,E_2,E_3,E_4,\quad F-f,\quad 1,\quad\mathcal W,\\
 &M_1',\quad M_2,M_3,M_4,M_5,M_6,\quad M_7',M_8',\\
 &G_0,L_0,V_0,\quad G_1,L_1,V_1,\quad G_2,L_2,V_2 .
 \end{aligned}
$$
For each $m=28,\ldots,319$ the 92 integers of $Y$ are the multipliers. Substitute the rational entries and check all 42 coordinates of the weighted sum are zero. Starting at $F-f$ every scalar multiplier and every leading principal minor of every matrix multiplier is strictly positive. These checks and all parameter tests above hold in all 292 cases. But the term on the constant row $1$ is then strictly positive while every other term is nonnegative. Thus no nonpaired maximizing triple exists. This finishes (1) and the classification.

# Verification and references

**verify45.py** checks the parameters, signs and identities above by exact arithmetic. The search used semidefinite optimization for candidate coefficients and rational elimination. No floating-point bound is needed for the proof.

**replay45.py** reconstructs the rows using transfer weights, alternating projections, the binomial convolution for the complementary purity and polarization of scalar Gram inequalities, as in [A, Alternative checks]. It checks the 292 finite cases, then the polynomial identity at $m=320,\ldots,473$. The transfer change adds at most ten to the cleared degree, so $38+105+10=153$ makes these 154 checks sufficient. It also checks the signs of the polynomials on the integer ray by forward differences (5,457 Newton coefficients with nonnegative entries and positive constants). It rejects 353 altered certificates.

**check45.py** rechecks the unsquared thresholds in 80-digit arithmetic, checks the order-six cut permutations, tests (3) and the commutator on complex examples with singles, and computes the sixth-order removal cross term by exterior products. These are supplementary tests.

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, earlier proofs for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [A] [All even cuts of fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/c5bb7b1fc0712415f1e5e542e6eef91db05cdf6f/sixteen.pdf); [B] [Six-particle cut of eighteen](https://github.com/DelicateNorman/pc-90157/blob/c5bb7b1fc0712415f1e5e542e6eef91db05cdf6f/sixby12.pdf); [C] [Rectangular projections](https://github.com/DelicateNorman/pc-90157/blob/c5bb7b1fc0712415f1e5e542e6eef91db05cdf6f/cross42.pdf); [D] [One-orbital descent](https://github.com/DelicateNorman/pc-90157/blob/c5bb7b1fc0712415f1e5e542e6eef91db05cdf6f/descent.pdf); [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/c5bb7b1fc0712415f1e5e542e6eef91db05cdf6f/fourall.pdf).
