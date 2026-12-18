---
title: "Ten out of twenty-eight fermions: sharp through 630 orbitals and a uniform comparison"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $m>14$. For arbitrary complex unit twenty-eight-forms $\Psi$ in $2m$ orbitals, write
$$
 B_m=\max_\Psi\lambda_{\max}(R_{10}(\Psi)),\qquad
 f_m=2002\binom{m-9}5\bigg/\binom m5 .
$$
Use ordinary exterior products, orthonormal increasing determinants and inner product linear in the second entry. The reduction $R_h(V)=V[h]V[h]^*$ uses the split matrix of entries $\langle e_I e_J,V\rangle$ with $|I|=h$, $|J|=\deg V-h$. The trace at ten is 13123110, as in [Q].

**Theorem.** For all $m>14$,
$$
 1\le B_m/f_m<21/20 .
$$
For $15\le m\le315$ the ratio is one. The maximizing states in this range are exactly
$$
 P_{14}=\frac{\omega^{14}}{14!\sqrt{\binom m{14}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. The transposed cut at eighteen has the same maximum and maximizers. In particular, by [R,F,H,E] for the cuts at two through eight, all even cuts of 28 fermions **except** the splits into twelve and sixteen and into fourteen and fourteen are sharp with all equality cases through 630 orbitals. This paper does not settle exact optimality at ten above that range.

# Comparison in dimension

For $j=(5,9,l)$, $l=m-14$, let $F$ be the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ on unit forms of degrees $b_i=2j_i$. For any triple of half-degrees summing to $m$ put
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
The normalized powers $P_{j_i}$ of a common pairing form attain $f_j$ by counting. In our case $f_j=f_m$, denoted by $f$. The order of slots does not matter. Maximizing first over the last input gives the squared norm of the product of the first two. For fixed last slot the maximum over the first two equals the squared top singular value of the split at ten of $*A_2$, for signed conjugate complementation $*$. Hence $F=B_m$ and simultaneous pairing of all maximizing triples gives the claimed state classification.

For $15\le m\le27$ use [P]; the exceptions in the initial 54-orbital result do not include $(5,9,13)$. We will prove simultaneous pairing of every maximizing triple for $28\le m\le315$, then $F<t$ at three additional dimensions, with $t=f(1+\delta/100000)$ as follows. The parameter $H$ is the highest removal order used.
$$
 \begin{array}{c|rrrrr}
 m&28,\ldots,32&33,\ldots,315&420&650&1000\\\hline
 \delta&0&0&250&500&347\\
 H&8&6&6&6&6
 \end{array} \tag{1}
$$

For even or odd $N$ let $V_N$ be the maximum squared norm of the product of unit forms of degrees 10 and 18 in $N$ orbitals. As in [B, Dimension comparison], projecting out individual orbitals gives
$$
 (N-28)V_N\le\frac{(N-10)(N-18)}{N}V_{N-1},\qquad N>28 .
$$
Indeed, for a maximizing pair take the Fourier basis in an eigenbasis of the first one-body reduction, so its diagonal is constant. Projection onto determinants avoiding one orbital commutes with exterior multiplication. The first projected squared norm is $1-10/N$; summing the second projected squared norms gives $N-18$. The product projection counts each determinant $N-28$ times.

Multiply from $N=2a+1$ through $2m$ for $m>a\ge315$. The factor telescopes to
$$
 \prod_{i=0}^9\frac{2a-i}{2a-18-i}\frac{2m-18-i}{2m-i}.
$$
The even indices give $f_m/f_a$. With
$$
 H_*(u)=\prod_{i=1,3,5,7,9}\frac{2u-i}{2u-18-i},
$$
we obtain
$$
 \frac{B_m}{f_m}\le
 \frac{B_a}{f_a}\,\frac{H_*(a)}{H_*(m)} .
$$
Each factor of $H_*$ decreases to one. Starting at $a=315$, for each consecutive pair $a,b$ in (1) check by integer multiplication
$$
 20(100000+\delta_a)H_*(a)<2100000 H_*(b-1).
$$
At $a=1000$ use 1 in place of $H_*(b-1)$. This proves the uniform comparison given (1); no odd-dimensional conjecture is needed.

# Moving several pairs

For each point of (1) suppose a maximizing triple has $F\ge t$ and when $\delta=0$ suppose also that it is not simultaneously paired. After phasing to positive volume, norming and the derivation rule for a rank-one occupation [A] give
$$
 A_s A_v=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,v,a$ in the first formula. Write $L_i$ for half the sum of the one-body actions of $R_1(A_i)$ on two-forms. Thus $L_2=I-L_0-L_1$. Put $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)=I-2L_i+U_i$.

For an even $h=2d$ move $d$ pairs from slot $s$ to slot $a$, giving $j'$. With slot $v$ unchanged and any $h$-form $g$, norming and complementary removal give
$$
 F\|\iota_g A_s\|^2=\|g A_a A_v\|^2\le F_{j'}\|g A_a\|^2
 =F_{j'}\|\iota_g(*A_a)\|^2 ,
$$
where $\iota_g$ is adjoint to multiplication by $g$ and $F_{j'}$ is the corresponding squared maximum. Thus
$$
 R_h(A_s)\preceq \alpha R_h(*A_a)
 \qquad\text{if}\qquad F_{j'}/F\le\alpha . \tag{2}
$$

Use precisely these moves, with $d\le H/2$:

| $s\to a$ | $d$ | New triple | Bound used |
|:---|:---|:---|:---|
| $0\to1$ | 1 | $(4,10,l)$ | [E] |
| $0\to2$ | 1 | $(4,9,l+1)$ | [G] |
| $1\to2$ | 1 | $(5,8,l+1)$ | [T] |
| $0\to1$ | 2,3,4 | $(5-d,9+d,l)$ | [H,F,R] |
| $0\to2$ | 2,3,4 | $(5-d,9,l+d)$ | [H,F,R] |
| $1\to0$ | 4 | $(9,5,l)$ | permutation |
| $1\to2$ | 2,3,4 | $(5,9-d,l+d)$ | [S,C,J] |

In the permutation row use $\alpha=1$ since the new maximum equals the original one. Otherwise use $\alpha=f_{j'}/t$, multiplied by $207/199$ only in the first row at $m=420,650,1000$. This follows from Theorem 1 of [E] and the settled sharp values in the other rows. In particular there is no reliance on the unknown $(6,8,l)$ or $(7,7,l)$ value.

# Input and spectral row

Each successive decompressed line of **ten28.jsonl.gz** is
$$
 [H,m,b,V,W_0,d_0',J,y',\delta]
$$
in increasing order of $m$ in (1). For $\delta=0$, read $V/10^9$ as $(\sigma,\eta_0,\eta_1,\eta_2)$ and the six numerator-denominator pairs of $W_0$ as $d_0,d_1,d_2,u_0,u_1,u_2$. Check the strict overlap inequalities and cap tests of [A, Caps at order two, (4)], at $q=j_i$ and $m-j_i$ respectively with the same $\eta_i$. These tests apply because $F\ge f$ and simultaneous pairing is excluded. For $\delta>0$, $V,W_0$ are empty and we use only [R]:
$$
 d_i=(j_i+1)(m-j_i)/m,\qquad u_i=j_i(m-j_i+1)/m .
$$
In both cases $D_i\preceq d_i I$ and $U_i\preceq u_i I$.

For the two-particle reduction $D_2$ of the twenty-eight-form $*A_2$ use the higher threshold argument of [T], now with $q=14$. Write
$$
 d=d_2,\qquad y=b/10,\qquad p=182/[m(m-1)],\qquad h(z)=1/[4(z-1)] .
$$
Starting at $a_{15}=c_{15}=0$ put, for $i=14,\ldots,2$,
$$
 \beta_i=1-\frac{2(i+1)}{i(m-13+i)},\quad
 a_i=1+\beta_i a_{i+1},\quad c_i=\frac{2(14-i)}i+\beta_i c_{i+1}.
$$
For each line $1<y<d\le14(m-13)/m$, $0<\beta_i<1$, and all three coefficients in powers of $s-2$ of the following polynomial are positive:
$$
 s[d+(s-1)y-1-a_2]-[s(c_2+26)-26]\,[h(d)+(s-1)h(y)] . \tag{3}
$$

To see the implication, let $s\ge2$ count the eigenvalues $\lambda_j>y$ with multiplicity. The one-eigenvector calculation in [C] gives $R_1(v_j)\preceq h(\lambda_j) I$ on the corresponding unit modes: it requires only $\lambda_j>1$. For orthonormal modes let $e=\sum_{\lambda_j>y}h(\lambda_j)$ and let $T_i$ be the sum of squared norms after ordered words of $i$ mode removals from $*A_2$. By [D, A bound for simultaneous removals], $T_2\le(a_2+c_2 e)T_1$. Its induction uses the above $\beta_i$ since $m-q+i+1=m-13+i$. At the first step the remaining degree is 26, giving by [C, Keeping the diagonal at the first step]
$$
 T_1^2\le T_1+T_2+26(1-1/s)eT_1 .
$$
In detail, the diagonal contributions to the subtracted crossed sum are nonnegative. The other terms have absolute sum at most $26\sum_{i\ne j}u_i u_j$ with $u_j^2=\lambda_j h(\lambda_j)$ by the tensor norm of a one-body action. Cauchy–Schwarz gives the displayed factor since $(\sum u_j)^2\le eT_1$.

If $\sum_j(\lambda_j-y)_+>d-y$, then $T_1>d+(s-1)y$ and the secant of the decreasing convex function $h$ gives $e\le h(d)+(s-1)h(y)$. Dividing the first-step estimate by $T_1$ now contradicts (3). Counts zero or one need just the cap. Thus the positive excess is at most $d-y$ and since $p<1$ we have
$$
 (d-p)^2(d-y)+\operatorname{Tr}[(D_2-pI)^2(yI-D_2)]\ge0 . \tag{4}
$$

# The finite contradiction

Adopt the rows of [S, A positive combination] with $j=(5,9,m-14)$, threshold $t$ and the above moves. For comparison see also [U, Positive combination]. Use
$$
 T_i(s,v)=\operatorname{Tr}R_i(A_s)R_i(A_v),\qquad
 S_h(s,v)=\sum_i(-1)^i\binom{b_v-i}h T_i(s,v)
$$
over $0\le i\le\min(b_s,b_v)$, so $T_0=1$, $T_h(s,s)=T_{b_s-h}(s,s)$ and $F=S_0(0,1)$. Here these symbols are traces, not the word sums above.

1. Use the same five equations, then $F-t$ and 1. For each of $(0,1),(0,2),(1,2)$ in order append $w_i,Q_i$ alternating in increasing odd orders below the first degree. Use the full triangular definitions of [A]. Here the first degree is at most the second and their sum at most $2m$.
2. **Insert** the following scalars for the moves with $d\ge2$, in table order, then increasing $d$, then $i=0,1,2$. For $h=2d$ take
$$
 \alpha S_{b_i-h}(a,i)-T_h(s,i).
$$
Indeed this traces (2) against $R_h(A_i)$, since by complementation the first trace before multiplication by $\alpha$ is $\sum_{v=0}^h(-1)^v\binom{b_i-v}{h-v}T_v(a,i)$ [A]. There are 18 such rows at $H=6$ and 30 at $H=8$.
3. Append the square projection Grams $M_h$ for $1\le h\le H$, on positions 0 and 1 for $h=1$ and on all positions otherwise. Each order is at most all $b_i$ and $2m-b_i$.

Next for $a=0,1,2$ in order append the compressed $K_2(a)$ then the full $K_h(a)$ at every even $h=4,\ldots,H$, exactly as in [U]. In particular the leading block before subtracting the trace Gram divided by its cap is
$$
 B=\left(G-(F-t)vv^t/D\right)/t,\qquad
 D=\binom{2m-b_a}h,\qquad v=\left(\binom{b_s}h,\binom{b_u}h\right)^t
$$
for $s<u$ the other positions; $G$ is the two-by-two matrix of [S]. The enlargement is positive semidefinite since $F\ge t$ and $G/F\succeq vv^t/D$ by projection. Use cap $d_a$ at two and $f_{(h/2,j_a,m-j_a-h/2)}$ otherwise. These latter caps follow from [F,H] at four and six. At eight we have only $28\le m\le32$, so [H] covers all three multiplications.

Finally for each $a$ in order use the centered joint and cubic rows of [S]. These are its eight-by-eight congruence with this same $B$ at order two, its five six-by-six tests, then the six-by-six sandwich matrices for the moves with $d=1$ into $a$ in the table, on $\alpha D_a-U_s$. The centered list uses $U_2$ itself. Append (4)'s left side as one last scalar using $D_2=-I+U_2+2L_0+2L_1$.

Multiply entries of $y'$ at zero-based indices outside $J$ by $d_0'$. Use these integer multipliers in row order with matrix multipliers read by lower triangles row by row, then reflected. Take trace products, counting off-diagonals twice.

The first five multipliers are unrestricted; all others are strictly positive or positive definite. Every coefficient of the weighted sum is zero in the constant, 38 mixed traces, self traces through $5,H,H$ respectively, and the 35 real cubics of [A]. For $H=8$ there are 670 multipliers and 95 coordinates; for $H=6$ there are 628 and 91. This is a contradiction since all terms are nonnegative and the constant row makes a strictly positive contribution.

Thus at every point of (1) with $\delta=0$ all maximizing triples are simultaneously paired and $F=f$. At the other three points $F<t$. This completes the proof.

# Verification

Run each script with Python 3.10 or later, assertions enabled, leaving the data compressed. The standard library suffices; the replay supports optional gmpy2.

* **verifyten28.py** checks all 291 records in the original trace coordinates with rational arithmetic. There are 182,958 multipliers, 67,647 strictly positive scalars or leading minors and 26,501 zero coefficients. For the nonpaired caps the counts by tests I, II, III in order are 6, 860 and 862. There are 18 ordinary caps on the three auxiliary records. The spectral parameters $10y=45,46,47$ occur 269, 17, 5 times respectively.
* **replayten28.py** uses mixed transfer weights, complementary generators, polarization and reverse elimination as in [S]. It builds the moves from the changed triples, expands the spectral recurrence into products, and checks the inequality at every integer count from 2 up to $\lfloor378/y\rfloor$. For the dimension comparison it follows all 1,370 projection steps from 631 to 2,000 orbitals, using the auxiliary bounds at their respective points, and checks the limiting product.
* **checkten28.py** adds independent binomial checks of the 873 one-pair moves and 5,298 trace rows for larger moves, 3,168 inequalities at 80-digit precision, tests with paired powers and complex inputs (including the crossed signs at orders four, six and eight), and 6,075 rejections of altered inputs. The last group includes changing 347 to 348, for which the limiting projection comparison would fail.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

[A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/six231.pdf).
[F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/fourall.pdf).
[H] [Six- and eight-particle equality](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/ridge.pdf), Theorem 1.
[G] [Eight out of twenty-two, twenty-four and twenty-six](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/band789.pdf).
[P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/README.md), including all cuts through 52 orbitals.
[C] [The Yang pairing bound for every even reduction of twenty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/close56.pdf).
[S] [The ten-particle split of 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/steps57.pdf).
[B] [Dimension comparison](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/cut56.pdf).
[T] [The ten-particle reduction of twenty-six fermions](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/ten26.pdf).
[U] [Twelve out of twenty-six](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/cuts67.pdf).
[E] [Eight out of twenty-eight](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/eight28.pdf).
[J] [Ten out of twenty](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/middle55.pdf).
[D] [Simultaneous removals](https://github.com/DelicateNorman/pc-90157/blob/ed4c4dc53f4fb519cc77d501b2af9c7423d3170f/spectrum.pdf).
