---
title: "Even reductions of twenty fermions: equality through 1500 orbitals and a uniform bound"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Work over the complex numbers. Give increasing determinants norm one and use ordinary exterior multiplication, denoted by juxtaposition. For a unit twenty-form $\Psi$ on $2m$ orbitals, let $R_h(\Psi)$ be the product of the split matrix at $h$ with its adjoint, of trace $\binom{20}h$. The split entries are the coefficients on $e_I e_J$ with $|I|=h$, $|J|=20-h$, including the exterior sign. Write
$$
 F_{m,r}=\max_{\|\Psi\|=1}\lambda_{\max}(R_{2r}(\Psi)),\qquad
 f_{m,r}=\binom{10}r\binom{m-10+r}r\bigg/\binom mr .
$$

**Theorem.** Let $m>10$, $1\le r\le9$ be integers. Then
$$
 1\le F_{m,r}/f_{m,r}<1.0084.
$$
If $m\le750$ or $r\notin\{4,6\}$ the ratio is **one** and the maximizing states are exactly
$$
 P_{10}=\omega^{10}/(10!\sqrt{\binom m{10}}),\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. For $m>750$ at $r=4,6$ the exact value is left open.

By transposition it suffices to consider $r\le5$. Use the preceding two-, four-, six- and ten-particle results [R,F,S,M] and the eight-particle result through $m=50$ [B,S]. It remains to treat
$$
 j=(4,6,m-10),\quad m\ge51,\qquad
 f=f_{m,4}=210\binom{m-6}4\bigg/\binom m4 .
$$

For any positive integer triple $j$ summing to $m$, let $F_j$ be the maximum squared modulus of the volume coefficient $[A_0 A_1 A_2]$ on unit inputs of degrees $b_i=2j_i$. The trial with normalized powers $P_{j_i}$ of the same pairing form has squared value
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}
$$
by counting. For the triple above, $f_j=f$, and $F=F_j=F_{m,4}$ is also the largest squared product norm of unit forms of degrees 8 and 12. Indeed, maximizing in the last slot gives this norm, while fixing it first gives the squared largest singular value of the split of $\Psi=*A_2$, where $*$ is signed conjugate complementation. In particular, simultaneous pairing of all maximizing triples implies the equality statement for the original states and for all permutations of this triple.

# Dimension comparison

Let $B_N$ be the largest squared product norm for the same two degrees in $N$ orbitals, including odd $N$. For $N>20$,
$$
 (N-20)B_N\le \frac{(N-8)(N-12)}{N} B_{N-1}. \tag{1}
$$
Take maximizing unit inputs $X,Y$. Diagonalize $R_1(X)$ and then take the discrete Fourier basis, so its diagonal is $8/N$ everywhere by the trace. For each basis element $i$ let $\pi_i$ project exterior powers onto the forms avoiding $i$. Then $\|\pi_iX\|^2=1-8/N$. For any form $Z$ of degree $s$,
$\sum_i\|\pi_i Z\|^2=(N-s)\|Z\|^2$ by counting. Apply this to $XY$ and use
$$
 \|\pi_i(XY)\|^2=\|(\pi_i X)(\pi_i Y)\|^2
 \le B_{N-1}(1-8/N)\|\pi_iY\|^2.
$$
Summing proves (1), with no condition on the diagonal for $Y$.

Write $R_m=B_{2m}/f_{m,4}$. For $m\ge b\ge 11$ the product of the bounds in (1) for $2b<N\le2m$ is
$$
 \prod_{s=0}^7\frac{2b-s}{2b-12-s}\frac{2m-12-s}{2m-s}.
$$
The even $s$ give $f_{m,4}/f_{b,4}$, so
$$
 R_m\le R_b\,H(b)/H(m),\qquad
 H(t)=\prod_{s=1,3,5,7}\frac{2t-s}{2t-12-s}. \tag{2}
$$
Each factor decreases to one.

We prove $R_b=1$ with paired equality for $51\le b\le750$. For $b>750$ in the following table we prove $R_b<1+e/10^5$. The first data column repeats the last exact case.
$$
\begin{array}{c|rrrrrrrrrr}
 b&750&1012&1364&1927&2453&3155&4120&5938&9393&20568\\
 e&0&220&320&570&620&660&660&690&700&715
\end{array}
$$
For each column with next half-dimension $b'$ the rational comparison
$$
 (100000+e)H(b)<100840 H(b'-1)
$$
holds; for the last column replace $H(b'-1)$ by 1. These nine finite comparisons and one limit comparison, also checked by the verifier, give the theorem by (2).

# Fixed dimensions

Use a record $(m,e)$, taking $e=0$ for the full exact range $51\le m\le750$. Put
$$
 t=f(1+e/10^5).
$$
Assume $F\ge t$, and for $e=0$ assume also that a maximizing triple exists which is not simultaneously paired. Choose such a maximizer when $e=0$, otherwise any maximizer, and adjust phase to positive volume $\sqrt F$. We give a contradiction for every record. Since paired inputs attain $f$, at $e=0$ this proves both the sharp value and all cases of equality: a value strictly above $f$ would also require a nonpaired maximizer.

We use [A, Caps at order two and Certificate rows], with the following precise choices and changes. Norming each input and applying an orbital occupation to volume as a derivation gives
$$
 A_s A_u=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,u,a$ in the first equality. All three positions remain distinct. On two-forms write $U_i=R_2(A_i)$, $D_i=R_2(*A_i)=I-2L_i+U_i$ where $L_i$ is half the sum of the one-body actions of $R_1(A_i)$. Thus $L_2=I-L_0-L_1$.

## Bounds used

* For $e=0$ use [A, Caps at order two] on the nonpaired maximizer. The hypotheses there apply to unrestricted half-degrees: the norming relations hold, $F\ge f$, and nonpairing, not strict inequality of values, is assumed. Use the four integers of $V$ divided by $10^9$ as $\sigma,\eta_0,\eta_1,\eta_2$ and the six numerator-denominator pairs of $W_0$ as caps $d_i$ for $D_i$ followed by $u_i$ for $U_i$, in increasing order of $i$. Check the strict overlap tests and (4) of [A], first for $q=j_i$ then for $q=m-j_i$ with the same $\eta_i$.
* For $e>0$ both lists are empty. Use only the ordinary two-particle theorem:
$$
 d_i=(j_i+1)(m-j_i)/m,\qquad u_i=j_i(m-j_i+1)/m.
$$

For $i\in\{0,1\}$ and $a\ne i$ let $j'$ move one unit from $i$ to $a$. With $l=m-10$ the only sorted triples so obtained are
$$
 (3,7,l),\quad (3,6,l+1),\quad (5,5,l),\quad (4,5,l+1).
$$
Their exact maxima are $f_{j'}$ by [S,M,E]. In particular the move from 6 to 4 is available by the ten-particle theorem. For any two-form $g$, with $\iota_g$ adjoint to multiplication by $g$ and $v$ the remaining position, complementation gives
$$
 F\|\iota_g A_i\|^2=\|g A_a A_v\|^2\le f_{j'}\|g A_a\|^2.
$$
Thus
$$
 U_i\preceq(f_{j'}/t)D_a. \tag{3}
$$
No move from position 2 is made.

## Row specification

Here are all rows in order. Use $N=2m$, $T_h(s,u)=\operatorname{Tr} R_h(A_s)R_h(A_u)$, $T_0=1$, and
$$
 S_h(s,u)=\sum_{i=0}^{\min(b_s,b_u)}(-1)^i\binom{b_u-i}h T_i(s,u).
$$
Then $F=S_0(0,1)$ by the exterior norm formula. We use self symmetry $T_h(s,s)=T_{b_s-h}(s,s)$.

1. Take the five vanishing rows $\sum_u T_1(s,u)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F$ and $S_0(1,2)-F$. Append $F-t$ and $1$.
2. For $(s,u)=(0,1),(0,2),(1,2)$ in turn, append $w_i(s,u),Q_i(s,u)$ alternating for increasing **odd** $1\le i<b_s$. These are the transfer and rectangular squared norms of [A, Scalars], using the full triangular definitions there before selecting indices. Here $b_s\le b_u$ and $b_s+b_u\le N$.
3. Use the square projection Grams $M_h$ of [A, Square projections and removal] for $h=1,2,3,4$ in order, keeping just positions 0 and 1 at $h=1$. The orders do not exceed any $b_i$ or $N-b_i$.

Next take omitted positions $a=0,1,2$ in order. Write $s<u$ for the remaining positions, $p=m-j_a$, and take $h=2$ then 4. At each order use [A, (5)], with the following modification. Set
$$
 v=(\tbinom{b_s}h,\tbinom{b_u}h)^t,\quad d=\binom{2p}h,\quad
 G=\begin{pmatrix} S_h(u,s)&x\\x&S_h(s,u)\end{pmatrix},
 \qquad x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,u).
$$
Use $P$ the order-$h$ trace Gram on $A_s,A_u,*A_a$ with the complement expansion in [A]. Set
$$
 B=\frac{G-(F-t)vv^t/d}{t},\qquad
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda,\quad
 \lambda=\begin{cases}
 d_a & h=2,\\
 f_{(2,j_a,p-2)} & h=4 .
 \end{cases}
$$

Indeed, let $Wg=gA_a$, $N_sg=*((\iota_g A_s)A_u)/\sqrt F$, $N_ug=*(A_s(\iota_g A_u))/\sqrt F$. By [A] the Gram before increasing its upper block is that of $N_s,N_u,W$ with upper block $G/F$; applying $W^*$ on the left gives Gram $P$. The squared operator norm of $W$ is at most $\lambda$ by the caps or [F]. Projecting off $W$ therefore gives
$$
 B-G/F=(F/t-1)(G/F-vv^t/d)\succeq0.
$$
This proves positivity of $K_h(a)$ at our threshold. The four-particle bound in $\lambda$ is unchanged.

* For $h=2$ append $(I_2\mid-c)K_2(a)(I_2\mid-c)^t$, with $c_i=\binom{j_i}2/\binom p2$ for $i=s,u$.
* For $h=4$ append $z^t K_4(a)z$ as in [T], where $x_0=j_s$, $y_0=j_u$ and
$$
 z=\left(1,-\frac{y_0\binom{x_0}3}{x_0\binom{y_0}3},
            \frac{(y_0-x_0)\binom{x_0}3}{x_0\binom p3}\right)^t .
$$

## Shared third moments

Use [A, Shared cubics], including its trace formulas at order two. For clarity define
$$
 E=(I,U_0,U_1,U_2,L_0,L_1),\qquad
 E'=\left(I,\left(U_i-\frac{\binom{j_i}2}{\binom m2}I\right)_{i=0}^2,
                 \left(L_i-\frac{j_i}m I\right)_{i=0}^1\right).
$$
For either list $V_*$ use $\mathcal L_{V_*}(Z)_{\alpha\beta}
=\operatorname{Re}\operatorname{Tr}((V_*)_\alpha Z(V_*)_\beta)$. The cubic coordinates are the real traces on all unordered triples from entries 1 to 5 of $E$ (identity indexed 0), with repetitions. They are symmetric by conjugation and cyclicity.

For each $a=0,1,2$, with $s<u$ as above, append in this order:

1. At $h=2$ take
$$
 \begin{pmatrix} B&Y\\Y^t&\mathcal L_E(D_a)\end{pmatrix}
$$
where $Y$ consists of rows $s+1,u+1$ of $\mathcal L_E(I)$. This is the Gram of $N_s,N_u$ followed by the six $W E_i$, increased in the leading block by $B-G/F$; use $W^*N_i=U_i$ for $i=s,u$. Apply the congruence changing the first two entries to $N_i-c_i W$ and the remaining entries to $WE'_i$ (use $W=WE_0$). Use this **transformed** matrix as the row, transforming the added block too.
2. With $q=j_a$ append $\mathcal L_{E'}$ of each operator in order:
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a.
$$
3. For $i=s,u$ in turn, only if $i\ne2$, append
$\mathcal L_{E'}((f_{j'}/t)D_a-U_i)$ from (3).

These are positive semidefinite by [A] and (3): the two one-body majorants in item 2 follow by counting possible pairs in a two-particle removal and applying the same argument to the complement. Testing a positive operator on the right by any real combination of the $E'_i$ and taking the trace of the sandwich preserves positivity.

# Finite contradiction

Each line of **twenty46.jsonl.gz** after decompression is the list
$[m,e,V,W_0,d_0',J,y]$. Number the 575 entries of $y$ starting at 0. Leave those indexed by $J$ unchanged and multiply **all others** by the positive integer $d_0'$. The resulting integers are multipliers in the row order above. Read each matrix multiplier by its lower triangle, row by row; take the trace product, counting off-diagonal terms twice.

The following exact checks suffice. Verify the parameters and coverage as specified above. Leave five equation multipliers free. Check positivity of every remaining scalar multiplier and positive definiteness of each symmetric matrix multiplier by leading principal minors. Expand the weighted sum as a linear combination of

* 1 and the 28 mixed $T_i(s,u)$ with $s<u$ and $1\le i\le b_s$;
* the 12 self traces of positive order through $4,4,4$ respectively;
* the 35 cubic coordinates above.

All 76 coefficients vanish. This is impossible: the trace product of positive semidefinite matrices is nonnegative, and the multiplier on $1$ is strictly positive. This completes the argument.

**verifytwenty46.py** checks this with integer and rational arithmetic. Over the 709 records there are 407,675 integer multipliers, 133,292 strict signs and 53,884 zero coefficients. Of the 4,200 tightened cap tests, 2,100 use II and 2,100 use III in [A, (4)]. The other 54 caps use the ordinary theorem.

**replaytwenty46.py** checks the identities in mixed transfer weights instead of mixed traces, using the binomial transformations in [A, Exact contradiction and checks]. It polarizes quadratic forms, uses $D_0,D_1$ in place of $L_0,L_1$ as formal generators, and takes integer Schur complements starting at the opposite end. It also checks the cap parameters and iterates (1) one dimension at a time to the last anchor, then tests the limiting factor there.

**checktwenty46.py** checks all 2,836 moves by factorial ratios, 7,700 inequalities at 80-digit precision, 14,228 rejections of altered inputs and interval lists, complex exterior projection examples in 21 through 24 orbitals, and paired trials at $m=10,11,12$. These are supplemental. Run the three files with Python 3.12 and assertions enabled; gmpy2 is optional for the replay. Neither the numerical discovery search nor a numerical feasibility decision is needed.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/six231.pdf).
* [T] [Fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/sixteen.pdf), (5).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/fourall.pdf).
* [S] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/ridge.pdf), Theorem 1.
* [B] [Eight particles through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/band8.pdf).
* [E] [Eighteen fermions](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/eighteen.pdf).
* [M] [Ten particles out of twenty](https://github.com/DelicateNorman/pc-90157/blob/6a2fe2c86022c8f2dea1f071fdfdf4268a894d9a/middle55.pdf).
