---
title: "Even reductions of twenty-two fermions: exact through 1300 orbitals and a uniform comparison"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

For integers $m>11$, $1\le r\le10$ put
$$
 T_{m,r}=\max_{\|\Psi\|=1}\lambda_{\max}(R_{2r}(\Psi)),\qquad
 f_{m,r}=\binom{11}r\binom{m-11+r}r\bigg/\binom mr .
$$
Here $\Psi$ is a complex twenty-two-form on $2m$ orbitals. We use ordinary exterior multiplication, denoted by juxtaposition, and orthonormal increasing determinants. In [Q] the split matrix at order $h$ has entries $\langle e_I e_J,\Psi\rangle$ for $|I|=h$, $|J|=22-h$, including the sign. Multiplying by its adjoint gives $R_h(\Psi)$, of trace $\binom{22}h$.

**Theorem.** For every such $m,r$,
$$
 1\le T_{m,r}/f_{m,r}<1.0061.
$$
If $m\le650$ or $r\notin\{5,6\}$ the ratio is **one**. In these exact cases the maximizing states are precisely
$$
 P_{11}=\omega^{11}/(11!\sqrt{\binom m{11}}),\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
up to phase and unitary change of basis. The exact value at $r=5,6$ above 1300 orbitals remains open.

By transposition it is enough to consider $r\le5$. For $1\le r\le4$ use the previous theorems [R,F,H,E] respectively. We prove the new assertions for $r=5$, with trace 646646 and paired value $462\binom{m-6}5/\binom m5$.

For any positive triple $j$ summing to $m$, let $F_j$ be the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ on arbitrary unit inputs of degrees $b_i=2j_i$. Put
$$
 f_j=\frac{\prod_i (m-j_i)!}{m!\prod_i j_i!}.
$$
The ordering does not matter. The trial of normalized powers $P_{j_i}$ of a common pairing form attains $f_j$ by counting. Maximizing in the last slot gives the squared norm of the exterior product of the other inputs. Fixing the last slot and maximizing in the first two gives the squared largest singular value of the corresponding split of $*A_2$, with $*$ signed conjugate complementation. Thus for $j=(5,6,m-11)$,
$F_j=T_{m,5}$ and $f_j=f_{m,5}$, and simultaneous pairing yields the stated equality classification. For $12\le m\le27$ use [P]: the exceptions in the first theorem at $m=27$ are $(5,11,11)$ and $(8,9,10)$, neither of which occurs here.

# Dimension comparison

For $N\ge22$, even or odd, write $B_N$ for the maximum squared norm of the product of unit forms of degrees 10 and 12 on $N$ orbitals. By the hyperplane argument of [B],
$$
 (N-22) B_N\le\frac{(N-10)(N-12)}N B_{N-1}\quad(N>22).
$$
Indeed for a maximizing pair $X,Y$ take the Fourier basis in an eigenbasis of $R_1(X)$, so every diagonal entry is $10/N$. For each basis orbital $i$ denote by $\pi_i$ projection to the forms avoiding it. Then $\|\pi_i X\|^2=1-10/N$ and
$\|\pi_i(XY)\|^2\le B_{N-1}(1-10/N)\|\pi_i Y\|^2$ by multiplicativity of this projection. Summing uses the fact that a determinant of degree $h$ avoids $N-h$ orbitals. No simultaneous diagonal condition on $Y$ is needed.

For $m\ge b\ge12$ multiply these bounds through all $2b<N\le2m$. This gives the factor
$$
 \prod_{i=0}^9\frac{2b-i}{2b-12-i}\frac{2m-12-i}{2m-i}.
$$
The even indices give $f_{m,5}/f_{b,5}$. Consequently
$$
 \frac{B_{2m}}{f_{m,5}}\le \frac{B_{2b}}{f_{b,5}}\frac{H(b)}{H(m)},
 \qquad H(t)=\prod_{i=1,3,5,7,9}\frac{2t-i}{2t-12-i}. \tag{1}
$$
Each factor of $H(t)$ decreases to one.

For $28\le m\le650$ we prove paired equality at $(5,6,m-11)$ directly. For each larger $m$ in the table, write $j(k)=(5,k,m-5-k)$ and use **three** thresholds
$$
 t_k=(1+e_k/100000) f_{j(k)}\quad(k=6,7,8).
$$
We will prove $F_{j(k)}<t_k$ for all three.

| $m$ | $e_6$ | $e_7$ | $e_8$ |
|:---|---:|---:|---:|
| 747, 854, 997, 1198, 1500, 2007, 3034 | 100 | 500 | 3000 |
| 6225 | 200 | 900 | 5500 |
| 10000 | 300 | 1400 | 7000 |

Starting with $(b,e_6)=(650,0)$, if $b'$ is the next dimension parameter in the table then
$$
 (100000+e_6)H(b)<100610 H(b'-1);
$$
for the last entry the same comparison holds with 1 in place of $H(b'-1)$. These are rational checks. Thus (1) proves the uniform comparison including every integer between tested points and the entire remaining interval. We do not use a conjecture in any odd dimension.

# Weighted comparison at a fixed dimension

At each $28\le m\le650$ take just $k=6$, $e_6=0$. At each larger tested dimension take the three columns above. In either case choose a tested $k$ maximizing
$$
 R=F_{j(k)}/t_k,
$$
and suppose $R\ge1$. In the exact case require also that there is a maximizing triple which is not simultaneously paired. This includes every possible violation, since paired inputs have squared value $f_j$. In that case use such a triple; in the other case use any maximizing triple at the chosen $k$. We derive a contradiction.

Write $j=j(k)$, $l=m-5-k$, $t=t_k$, $F=F_j$. After phase adjustment the top coefficient is $\sqrt F$. The norming relations [A] are
$$
 A_s A_u=\sqrt F\, *A_a,\qquad\sum_i R_1(A_i)=I
$$
for distinct $s,u,a$ in the first equation. Use $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)=I-2L_i+U_i$, where $L_i$ is half the sum of the one-body actions of $R_1(A_i)$ on the two orbitals. Thus $L_2=I-L_0-L_1$.

Move one unit from $i$ to $a$ to obtain $j'$. Only use the following rows, in order of recipient then donor. Write $t'=f_{j'}(1+e'/100000)$ with $e'$ as given here.

| Move | Condition | $j'$ up to order | $e'$ |
|:---|:---|:---|:---|
| $1\to0$ | $k=6$ | $(5,6,l)$ | $e_6$ |
| $0\to1$ | always | $(4,k+1,l)$ | 0 |
| $2\to1$ | $k+1$ tested at this $m$ | $(5,k+1,l-1)$ | $e_{k+1}$ |
| $0\to2$ | always | $(4,k,l+1)$ | 0 |
| $1\to2$ | $k=6$ | $(5,5,l+1)$ | 0 |
| $1\to2$ | $k=7,8$ | $(5,k-1,l+1)$ | $e_{k-1}$ |

Then $F_{j'}\le R t'$ by maximality in the tested family, or by $R\ge1$ and the eight-particle theorem [E] ($k+1\le9$) or the ten-out-of-twenty theorem [M]. For a two-form $g$, with $\iota_g$ adjoint to multiplication and $v$ the remaining position,
$$
 F\|\iota_g A_i\|^2=\|g A_a A_v\|^2
 \le R t'\|g A_a\|^2=R t'\|\iota_g(*A_a)\|^2 .
$$
Cancel $R$ to get
$$
 U_i\preceq \alpha_{ia} D_a,\qquad
 \alpha_{ia}=\frac{t'}t
 =\frac{j_i(m-j_i+1)}{(j_a+1)(m-j_a)}
    \frac{100000+e'}{100000+e_k}. \tag{2}
$$
In particular the first move has ratio one, even when $e_6>0$, because it only exchanges positions. The estimates for $k=7,8$ need not be as sharp as the estimate for $k=6$.

# The finite check

We use the trace, projection and Gram identities in [A, Certificate rows], [B, Fixed dimensions] and [E, Certificates] as parts of this proof. Here are the complete row choices. Every decompressed line of **cut56.jsonl.gz** gives $m$ followed by one record for each tested $k$ in increasing order. A record is
$$
 [4,m,e_k,V,W_0,d_0',J,y] .
$$
The first entry indicates a top order of four for the matrix tests.

* For $e_k=0$, use the nonpairing assumption. Interpret the four integers in $V$ divided by $10^9$ as $\sigma,\eta_0,\eta_1,\eta_2$, and the six numerator-denominator pairs in $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$. Check the strict overlap conditions and cap tests (4) of [A] at $q=j_i$ and $q=m-j_i$ with the same $\eta_i$, respectively. Thus $D_i\preceq d_i I$ and $U_i\preceq u_i I$ since we have a nonpaired norming triple with $F\ge f_j$.
* For $e_k>0$ both lists are empty; use the ordinary caps
$d_i=(j_i+1)(m-j_i)/m$ and $u_i=j_i(m-j_i+1)/m$ by [R].

Use $N=2m$,
$$
 T_h(s,u)=\operatorname{Tr} R_h(A_s) R_h(A_u),\qquad
 S_h(s,u)=\sum_{i=0}^{\min(b_s,b_u)}(-1)^i\binom{b_u-i}h T_i(s,u),
$$
with $T_0=1$ and self symmetry $T_h(s,s)=T_{b_s-h}(s,s)$. The exterior norm expansion gives $F=S_0(0,1)$.

## Order of the rows

1. Use the five vanishing equations $\sum_u T_1(s,u)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F$ and $S_0(1,2)-F$. Append $F-t$ and 1.
2. For $(s,u)=(0,1),(0,2),(1,2)$ in order, append $w_i,Q_i$ alternating for increasing **odd** $1\le i<b_s$. Use the full triangular definitions of [A] before selecting the odd indices. These are squared projection norms since $b_s\le b_u$ and $b_s+b_u\le N$.
3. Append the square projection Grams $M_h$ of [A] in order for $h=1,2,3,4$, keeping only positions 0 and 1 at order one and all three otherwise. Each order is at most every $b_i$ and $N-b_i$.

Next take $a=0,1,2$ in order with $s<u$ the remaining positions and $p=m-j_a$. At $h=2$ then 4 let $v_i=\binom{b_i}h$ for $i=s,u$, $v=(v_s,v_u)^t$, $d=\binom{2p}h$ and
$$
 G=\begin{pmatrix}S_h(u,s)&x\\x&S_h(s,u)\end{pmatrix},\quad
 x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,u),\qquad
 B=\frac{G-(F-t)vv^t/d}{t}.
$$
With $P$ the order-$h$ trace Gram on $A_s,A_u,*A_a$ by the complement formulas of [A], use
$$
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda,
 \qquad \lambda=\begin{cases}d_a&h=2,\\ f_{(2,j_a,p-2)}&h=4.\end{cases}
$$
Indeed for $Wg=gA_a,\ N_s g=*((\iota_gA_s)A_u)/\sqrt F,\ N_u g=*(A_s(\iota_g A_u))/\sqrt F$, the real Hilbert–Schmidt Gram of $N_s,N_u,W$ has leading block $G/F$ and last column $(v^t,d)^t$. Applying $W^*$ gives the reductions with Gram $P$ by norming. We have $\|W\|^2\le\lambda$ by the caps or [F]. As in [B], projection off $W$ gives
$$
 B-G/F=(F/t-1)(G/F-vv^t/d)\succeq0.
$$
Thus $K_h(a)$ is positive semidefinite. At order two append its compression by rows $(1,0,-c_s),(0,1,-c_u)$ with $c_i=\binom{j_i}2/\binom p2$. At order four append the entire matrix.

## Joint and cubic rows

Use $E=(I,U_0,U_1,U_2,L_0,L_1)$ with trace formulas and the 35 real cubic traces of [A, Shared cubics]. They are symmetric by cyclicity and conjugation. Replace the nonidentity entries of $E$ by
$$
 U_i-\frac{\binom{j_i}2}{\binom m2}I\quad(i=0,1,2),\qquad
 L_i-\frac{j_i}m I\quad(i=0,1)
$$
respectively to form $E'$. Write $\mathcal L_V(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(V_i Z V_j)$ for either list $V$. Use the centered $U_2$ itself, as in [E].

For each $a$ in order, $s<u$ as above and $q=j_a$, append the following:

1. At order two use the eight-by-eight matrix
$$
 \begin{pmatrix} B&Y\\Y^t&\mathcal L_E(D_a)\end{pmatrix}
$$
with $Y$ the two rows of $\mathcal L_E(I)$ for $U_s,U_u$. This is the Gram of $N_s,N_u$ followed by the six $WE_i$, with upper block increased by $B-G/F$ [A]. Take the congruence changing the first two entries to $N_i-c_i W$ for $i=s,u$, and the last six to $W E'_i$ as in [B]. Use this transformed matrix.
2. Append $\mathcal L_{E'}$ of each of
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a .
$$
3. For each move to $a$ in the table append $\mathcal L_{E'}(\alpha_{ia}D_a-U_i)$ in order.

All of these matrices are positive semidefinite by [A] and (2). In particular the two majorants involving $L_a$ come from the two-particle removal count and its complementary version. The sandwich trace of a positive operator against any real combination of the test operators is nonnegative.

## Contradiction and verification

Index from zero and multiply the entries of $y$ whose indices are **not** in $J$ by $d_0'$. Use these integers as multipliers in the order given, reading matrix multipliers by lower triangles, row by row, then reflecting. Use trace products with off-diagonal terms counted twice.

The exact checks are the following. Leave the five equation multipliers unrestricted. Check positivity for all other scalar multipliers and positive definiteness for every matrix multiplier. Check that the total weighted sum has zero coefficient on every one of the $68+2k$ coordinates: 1, the $20+2k$ mixed traces $T_h(s,u)$ with $s<u$ and $1\le h\le b_s$, self traces through order four at each position, and the 35 cubics. This is impossible on the assumed maximizer, since trace products of positive semidefinite matrices are nonnegative and the multiplier on 1 is strictly positive.

For the exact dimensions this excludes a nonpaired maximizer at or above the paired value, proving the value and all equality cases. At the nine larger dimensions this excludes even a tie at the largest threshold ratio $R\ge1$. This proves all the claims used in (1).

Run the three scripts with assertions enabled, keeping the data compressed.

* **verifycut56.py** checks the original equations, the 623 exact records and the 27 weighted records, together with (1) at successive endpoints and at infinity. The totals are 386,154 multipliers, 128,754 strict signs by scalars and leading principal minors, and 52,054 zero coefficients.
* **replaycut56.py** reconstructs the rows in mixed transfer weights and complementary cubic coordinates as in [A,B], uses opposite elimination, polarizes scalar quadratic forms and tests positive definiteness from the other end. It obtains move factors from the changed triples instead of formula (2) and iterates the one-orbital bound through 20,000 orbitals before checking the limiting factor.
* **checkcut56.py** makes 2,600 move checks, tests 6,853 inequalities at 80-digit precision, checks 12,719 rejections of corrupted data or coverage, and tests projections on complex forms and paired products directly in small dimensions. These are supplementary.

The checks use Python 3.12; gmpy2 is optional for the transfer calculation. No numerical search or optimizer is needed for verification.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/ridge.pdf), Theorem 1.
* [B] [Twenty fermions through 1500 orbitals](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/twenty46.pdf).
* [E] [Eight out of twenty-two, twenty-four and twenty-six](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/band789.pdf).
* [M] [Ten out of twenty](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/middle55.pdf).
* [P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/359259532844cb7339c5b326e84c356ac7313120/README.md), including all cuts through 52 orbitals.
