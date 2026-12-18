---
title: "The Yang pairing bound at every even cut of 28 fermions through 352 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** For $15\le m\le176$, $1\le r\le13$ and every complex unit twenty-eight-form $\Psi$ in $2m$ orbitals,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{14}r\binom{m-14+r}r\bigg/\binom mr .
$$
At each such cut the maximizing states are exactly
$$
 P_{14}=\frac{\omega^{14}}{14!\sqrt{\binom m{14}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. We use exterior multiplication, orthonormal increasing determinants and the inner product linear in the second argument. Write $R_h(V)=V[h]V[h]^*$, with split entries $\langle e_I e_J,V\rangle$ at $|I|=h$, $|J|=\deg V-h$. Thus the trace in the theorem is $\binom{28}{2r}$ as in [Q]. The two new cuts in this proof are not settled here beyond 352 orbitals.

By transposition we may take $r\le7$. Use [R,F,H,E,T] for $r=1,2,3,4,5$ respectively. Hence we need the following two cases, **in this order**:
$$
\begin{array}{c|r|l}
 r & \text{trace} & \text{maximum}\\\hline
 6&30421755&3003\binom{m-8}6/\binom m6\\
 7&40116600&3432\binom{m-7}7/\binom m7
\end{array}
$$
For half-degrees $j=(r,14-r,l)$, $l=m-14$, write $F$ for the largest squared absolute volume coefficient of $A_0 A_1 A_2$ on unit forms of degrees $b_i=2j_i$. For any such triple of half-degrees summing to $m$ set
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
The common pairing powers $P_{j_i}$ attain $f_j$ by counting. Here $f_j$, abbreviated $f$, is the value in the table. For fixed last slot the maximum over the first two is the squared top singular value of the split at $2r$ of $*A_2$ for signed conjugate complementation $*$. Thus $F$ is the desired maximum and a maximizing state supplies a maximizing triple. It suffices to force the last slot to be paired.

For $15\le m\le27$ use [P]. The two exceptions in the initial 54-orbital result are neither $(6,8,13)$ nor $(7,7,13)$. In the rest of the paper $28\le m\le176$.

# Comparisons on a maximizing triple

When $r=7$, fix the last input of any maximizing triple. If the largest absolute value on identical unit inputs in the first two positions is $s$, polarization bounds the modulus on unit $V,W$ by
$$
 s(\|V+W\|^2+\|V-W\|^2)/4=s .
$$
Here the product of two fourteen-forms is symmetric. Thus we may take $A_0=A_1=X$, $A_2=Y$ for this cut, without changing the last input. We call this the diagonal case.

For each cut in turn suppose that a maximizing triple (diagonal for $r=7$) is not simultaneously paired. We derive a contradiction. With phases chosen for positive volume, norming each slot separately and applying orbital occupations as derivations on volume [A] give
$$
 A_s A_u=\sqrt F\,*A_a,\qquad\sum_i R_1(A_i)=I,
$$
with $s,u,a$ distinct in the first identity. In particular these are identities of the unrestricted maximum also in the diagonal case. On two-forms set
$$
 U_i=R_2(A_i),\qquad D_i=R_2(*A_i)=I-2L_i+U_i ,
$$
where $L_i$ is half the sum of the actions of $R_1(A_i)$ on the two orbitals. Then $L_2=I-L_0-L_1$.

Use $H=10$ for $r=6$ and $28\le m\le39$; **otherwise $H=6$**. This is the largest order in the removal matrices. For a move of $d$ pairs from $s$ to $a$, $h=2d\le H$, let $j'$ be the new triple. With remaining position $u$ and $g$ an $h$-form, norming gives
$$
 F\|\iota_g A_s\|^2=\|gA_a A_u\|^2
 \le F_{j'}\|gA_a\|^2=F_{j'}\|\iota_g(*A_a)\|^2 ,
$$
where $\iota_g$ is adjoint to multiplication by $g$. We will therefore use
$$
 R_h(A_s)\preceq \alpha R_h(*A_a),\qquad \alpha=f_{j'}/f . \tag{1}
$$

For $r=6$ take the moves in the following table, with the stated cutoff $2d\le H$.

| Move | $d$ | New half-degrees |
|:---|:---|:---|
| $0\to1$ | 1 through 5 | $(6-d,8+d,l)$ |
| $0\to2$ | 1 through 5 | $(6-d,8,l+d)$ |
| $1\to0$ | 2 through 5 | $(6+d,8-d,l)$ |
| $1\to2$ | 1 through 5 | $(6,8-d,l+d)$ |

The third row at $d=2$ just permutes positions: use $F_{j'}=F$, $\alpha=1$. In every other row $F_{j'}=f_{j'}$ and $F\ge f$. Indeed a half-degree at most three is covered by [R,F,H]. If the two smallest sum to at most thirteen use [I,J,L,U] for sums ten through thirteen, respectively (the thirteen-pair case is available up to the present endpoint). This leaves $(4,10,l)$ and $(5,9,l)$ up to order, covered by [E,T]. We do **not** use the move from 1 to 0 at $d=1$.

For $r=7$ use just $0\to1$ and $0\to2$, each for $d=1,2,3$. The former gives $(7-d,7+d,l)$, using successively the **just-proved** case $r=6$, then [T,E]. The latter gives $(7-d,7,l+d)$ with the two smallest summing to at most thirteen. This proves (1) in the order required.

# Common tests

In increasing $m$, one decompressed JSON line per dimension, the two data sets have formats
$$
 \begin{array}{ll}
 \text{twelve28.jsonl.gz}\ (r=6):&[H,m,b,V,W_0,D',J,y'],\\
 \text{diag28.jsonl.gz}\ (r=7):&[m,b,V,W_0,D',J,y'] .
 \end{array}
$$
Read $V/10^9$ as $(\sigma,\eta_0,\eta_1,\eta_2)$ and the six numerator-denominator pairs of $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$. Use the strict overlap and cap tests [A, Caps at order two, (4)] at $q=j_i$ and $q=m-j_i$ respectively with the same $\eta_i$. These use the nonpairing assumption and $F\ge f$. Thus
$$
 D_i\preceq d_i I,\qquad U_i\preceq u_i I .
$$

We use the degree-28 spectral argument of [T, Input and spectral row] unchanged. This applies in the **whole** range here: $*A_2$ has degree 28 for both cuts. Put $d=d_2$, $y=b/10$, $p=182/[m(m-1)]$, $g(x)=1/[4(x-1)]$. Start with $a_{15}=c_{15}=0$ and for $i=14,\ldots,2$ set
$$
 \beta_i=1-\frac{2(i+1)}{i(m-13+i)},\quad
 a_i=1+\beta_i a_{i+1},\quad c_i=2(14-i)/i+\beta_i c_{i+1}.
$$
Check $1<y<d\le14(m-13)/m$ and positivity of all three coefficients in powers of $s-2$ of
$$
 s[d+(s-1)y-1-a_2]-[s(c_2+26)-26]\,[g(d)+(s-1)g(y)] .
$$
By [T] the sum of positive excesses of eigenvalues of $D_2$ above $y$ is at most $d-y$. Since $p<1$ this gives the final scalar row for both systems:
$$
 (d-p)^2(d-y)+\operatorname{Tr}[(D_2-pI)^2(yI-D_2)]\ge0. \tag{2}
$$

## Projection and trace notation

The proofs of the rows in [A, Certificate rows], [W, Transfers and paired contact] and [S, A positive combination] are used here. Set $N=2m$,
$$
 T_i(s,t)=\operatorname{Tr}R_i(A_s)R_i(A_t),\qquad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Then $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$ and $F=S_0(0,1)$. For $a=b_s\le c=b_t$, $a+c\le N$, the transfer weights $w_i$ and rectangular projection rows $Q_i$ on this pair are given by
$$
 \begin{aligned}
 S_h(s,t)&=\sum_{i=0}^h\binom{c-i}{h-i}\binom{a+c-h-i}{a-i}w_i,\\
 T_h(s,t)&=\sum_{i=h}^a\binom ih^2 Q_i\bigg/\binom{N-a-c+2i}{i-h}.
 \end{aligned}
$$
Determine them for all $0\le h\le a$ before selecting any subset. Both lists are nonnegative since they are squared norms, possibly scaled. For any pair use the square projection Grams
$$
 M_h(s,t)=T_h(s,t)-\sum_{i<h}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}}M_i(s,t),
 \qquad M_0(s,t)=1 .
$$
These are Gram entries after projection off common-index lifts. All uses have $h$ at most both the degree and its complement at each included position.

For moves with $d\ge2$, trace (1) against $R_h(A_i)$, giving the nonnegative scalar
$$
 \alpha S_{b_i-h}(a,i)-T_h(s,i),\qquad h=2d, \tag{3}
$$
where $a$ is again the receiving position. Indeed the complement trace is $S_{b_i-h}(a,i)$ by [A,T].

## Matrices

For an omitted position $a$ write $s<t$ for the other two. For even $2\le h\le H$, use $K_h(a)$ from [S] with threshold $f$. Explicitly, let $v=(\binom{b_s}h,\binom{b_t}h)^t$, $D=\binom{N-b_a}h$, $z=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t)$ and
$$
 G=\begin{pmatrix}S_h(t,s)&z\\z&S_h(s,t)\end{pmatrix},\qquad
 B=\frac{G-(F-f)vv^t/D}{f},\qquad
 K_h(a)=\begin{pmatrix}B&v\\v^t&D\end{pmatrix}-P/\lambda .
$$
Here $P$ is the order-$h$ trace Gram on $A_s,A_t,*A_a$ by [A]. The real Hilbert–Schmidt Gram of the two removal maps and multiplication by $A_a$ has leading block $G/F$ and last column $(v^t,D)^t$. Applying the adjoint of that multiplication on the left gives Gram $P$ by norming. Projection off the multiplication map gives $B-G/F=(F/f-1)(G/F-vv^t/D)\succeq0$. Hence it suffices to bound the squared multiplication norm by $\lambda$.

Use $d_a$ at order two and $f_{(h/2,j_a,m-j_a-h/2)}$ otherwise. Orders four and six follow from [F,H]. At eight and ten we have only $r=6$ and $28\le m\le39$: eight follows from [H] and ten uses $(5,6,m-11),(5,8,m-13),(5,l,9)$, respectively, by [L,U,T]. Compress $K_2(a)$ by the two rows $(1,0,-c_s),(0,1,-c_t)$ with $c_i=\binom{j_i}2/\binom{m-j_a}2$.

At order two take the joint Gram and the sandwich matrices of [S, Joint and cubic rows] using $E=(I,U_0,U_1,U_2,L_0,L_1)$. Thus the joint Gram, with leading block increased to $B$, uses the same removal maps followed by the multiplication map composed with each element of $E$. Use the congruence in [S] subtracting $c_i$ times the multiplication map from the removal map at $i=s,t$ and replacing $E$ by the centered list $E'$ with subtractions $\binom{j_i}2 I/\binom m2$ on $U_i$ and $j_i I/m$ on $L_i$.
The sandwich matrix of $V$ has entries $\operatorname{Re}\operatorname{Tr}(E'_i V E'_j)$. At each position $a$ use, in order,
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-j_a)L_a-U_a,\quad (j_a+1)(I-L_a)-D_a ,
$$
then $\alpha D_a-U_s$ for one-pair moves into $a$ in the stated order. These matrices are positive semidefinite by [A,S] and (1). All entries use the same trace coordinates and the real cubic traces of [A], symmetric by cyclicity and conjugation.

# The split into twelve and sixteen

Use **twelve28.jsonl.gz**. For $j=(6,8,l)$ take the following rows in order:

1. Use the five equations $\sum_t T_1(s,t)-b_s=0$ for $s=0,1,2$, then $S_0(0,2)-F=S_0(1,2)-F=0$. Append $F-f$ and 1.
2. For each of $(0,1),(0,2),(1,2)$ in order append $w_i,Q_i$ alternating for **every** $i=0,\ldots,b_s$. Then use (3) for the moves with $d\ge2$, in table order, then increasing $d$, then $i=0,1,2$.
3. Append $M_1$ on positions $0,1$ then the full $M_h$ at orders two through $H$. For each $a=0,1,2$ append compressed $K_2(a)$ followed by all the full $K_h(a)$ for increasing even $4\le h\le H$.
4. For each $a=0,1,2$ use the joint Gram then all sandwich matrices specified above. Finally append the left side of (2).

Use the positive combination below with five equations. The coordinates are the constant, 40 mixed traces of positive orders through the smaller degree for each pair, self traces through $6,\min(H,8),H$ respectively, and the 35 cubics. Thus $H=10$ has 100 coordinates and 766 multipliers; $H=6$ has 94 coordinates and 682 multipliers. The contradiction proves the result at $r=6$ before proceeding to $r=7$.

# The split into two fourteens

Here $A_0=A_1=X$ and $A_2=Y=*(X^2)/\sqrt F$. Put $Z=*Y$. Besides the usual projections we use two features special to this calculation.

First, $Q_{13}(0,2)=0$ by [V, (1)]. Indeed
$$
 F T_{14}(0,2)=\|X^3\|^2,\qquad
 F T_{13}(0,2)=\sum_i\|(\iota_{e_i}X)X^2\|^2=\frac{42}9\|X^3\|^2 .
$$
These follow by contracting $Y$ with $X$ and the first derivatives of $X$, respectively, and differentiating $X^3$. The subtracted term in $Q_{13}$ is $196T_{14}/42$, giving the equality even at $X^3=0$.

Second, on $Z$ use the full range of orders through 28. In particular $28\le N-28$ even at the lower endpoint. Form the self traces $T_h^*$ of $Z$ by reflection about 14 and
$$
 T_h^*=\sum_{i=0}^h\binom{56-N}{h-i}T_i(2,2),\qquad 0\le h\le14 .
$$
Use falling-factorial binomials, including for negative upper arguments. Indeed by [A] the self trace is
$$
 \sum_{i=0}^h(-1)^i\binom{28-i}{h-i}
 \sum_{v=0}^i(-1)^v\binom{b_2-v}{i-v}T_v(2,2) .
$$
The coefficient of $T_v(2,2)$ is the coefficient of $x^{h-v}$ in
$(1+x)^{28-v}(1-x/(1+x))^{b_2-v}=(1+x)^{56-N}$. Apply the preceding $w,M$ rules with both degrees 28 to these self traces. Denote the resulting scalars by $w_i^*,M_i^*$.

Use **diag28.jsonl.gz**. Throughout identify copies 0 and 1 in the trace coordinates, keeping multiplicities in sums over positions. The rows are as follows:

1. Take the one-body equations for $s=0,2$, then $S_0(0,2)-F=0$ and $Q_{13}(0,2)=0$. Append $F-f$ and 1.
2. Append $Q_i(0,0)$ for increasing odd $i=1,\ldots,13$. For increasing odd $i$ in that range append $w_i(0,2)$ and then, unless $i=13$, $Q_i(0,2)$. For increasing even $i=0,\ldots,14$ append $w_i(0,2),Q_i(0,2),w_i(0,0)$ in triples. Append $w_i^*$ for even $0\le i\le28$, then $M_i^*$ for **all** $15\le i\le28$, in increasing order.
3. Append (3) for $0\to1$, then $0\to2$, within each for $d=2,3$, then $i=0,2$. Append $M_1(0,0)$, then the two-by-two $M_h$ on positions $0,2$ for $2\le h\le14$ in order.
4. Use the compressed $K_2(1)$, then all of $K_4(1),K_6(1)$. Next take the first diagonal entry of the compressed $K_2(2)$, then the principal submatrices on the first and last positions of $K_4(2),K_6(2)$.
5. Use $E=(I,U_0,U_2,L_0)$, dropping duplicates and using $L_2=I-2L_0$. At $a=1$ append the six-by-six joint matrix and the six four-by-four sandwich tests as above. At $a=2$ use the same procedure omitting the second removal row and column of the joint matrix, leaving size five. Append the left side of (2).

There are four equations and 306 multipliers. The 46 coordinates are the constant, seven self traces of $X$, fourteen mixed traces, fourteen self traces of $Y$, and ten real cubics. The contradiction below proves simultaneous pairing in the diagonal case. By polarization at fixed last slot this suffices for the theorem.

# Positive combination and verification

For each record multiply entries of $y'$ at zero-based indices outside $J$ by $D'$. Use the resulting integers as multipliers in row order, reading matrix multipliers by lower triangles row by row, then reflecting. Take trace products, counting off-diagonal terms twice. Leave the equation multipliers unrestricted. In both calculations each remaining scalar multiplier and every leading principal minor of every matrix multiplier is strictly positive. The weighted sum vanishes coefficient by coefficient. This is impossible since the trace products are nonnegative and the constant row contributes strictly positively.

The following are counts over the 149 records at each cut:
$$
\begin{array}{c|r|r|r|rrr}
 r&\text{multipliers}&\text{strict signs}&\text{zero coefficients}
 &\text{cap I}&\text{II}&\text{III}\\\hline
 6&102626&43262&14078&6&443&445\\
 7&45594&27267&6854&6&443&445
\end{array}
$$
The cap counts use the order of tests [A, (4)]. In each data set $10y$ takes values 47, 46, 45 with counts 6, 16, 127 respectively.

Use Python 3.10 or later with assertions enabled. The standard library suffices; the replays have optional gmpy2 acceleration. Keep both data files compressed.

* **verifytwelve28.py** and **verifydiag28.py** expand in the trace coordinates above, using rational arithmetic and integer elimination.
* **replaytwelve28.py** and **replaydiag28.py** use mixed transfer weights as coordinates, alternate projection formulas, polarization of quadratic forms, complementary two-body generators and reverse elimination, as in [S]. The diagonal replay uses transfer weights also for $X,X$ and $Z,Z$, keeping even indices only. Odd starts vanish for identical even-degree inputs by the inverse transfer formula of [C]: the generating polynomial for column $s$ at equal degree $a$ is
$$
 (1+x)^s\sum_i(-1)^i\binom{a-s}i^2 x^i ,
$$
which reverses with sign $(-1)^{a-s}$, whereas the self traces reverse with positive sign. The columns are independent by the triangular $S$ system. This replay recovers the self traces of $Y$ by convolution with $(1+x)^{N-56}$ instead of forming $Z$ from $Y$.
* **checktwelve28.py** and **checkdiag28.py** test 3,278 inequalities at 80-digit precision and reject 6,693 alterations. They check the move ratios, complex commutators and crossed terms, three exterior cube examples and 7,168 entries at the paired trial in seven dimensions for each cut. The trial tests use ordinary Yang caps in place of the strict nonpairing caps.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/fourall.pdf).
* [H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/ridge.pdf), Theorem 1.
* [P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/README.md), including all cuts through 52 orbitals.
* [S] [The ten-particle split of 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/steps57.pdf).
* [U] [Twelve out of twenty-six](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/cuts67.pdf).
* [E] [Eight out of twenty-eight](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/eight28.pdf).
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/exact66.pdf).
* [T] [Ten out of twenty-eight](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/ten28.pdf).
* [V] [Vanishing projection for a repeated input](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/cross46.pdf).
* [W] [Transfer weights](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/wide.pdf).
* [C] [Inverse transfer formula](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/central8.pdf).
* [I] [Every even cut of twenty](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/strip67.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/c62b873e79412273c9641fe8e473d6422093dde2/close56.pdf).
