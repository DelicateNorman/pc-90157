---
title: "The ten-particle reduction of twenty fermions in every even dimension"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The middle cut

On $\mathbb C^{2m}$ use ordinary exterior multiplication, orthonormal increasing determinants and inner product linear in the second entry. Write $R_h(A)=A[h]A[h]^*$ for the reduction of a form $A$, with $A[h]_{I,J}=\langle e_I e_J,A\rangle$ at $|I|=h$, $|I|+|J|=\deg A$. In an orthonormal basis put
$$
 \omega=\sum_{i=1}^m e_{2i-1} e_{2i},\qquad P_s=\omega^s/(s!\sqrt{\binom ms}).
$$

**Theorem.** Let $m>10$ be an integer. On all complex unit twenty-forms $\Psi$, at trace $\binom{20}{10}=184756$,
$$
 \max\lambda_{\max}(R_{10}(\Psi))
  = f=252\binom{m-5}5\bigg/\binom m5 . \tag{1}
$$
The maximizing states are exactly $P_{10}$ up to unitary change of basis and phase. Equivalently, the maximum of $\|XY\|^2$ for unit ten-forms is $f$, with equality exactly at $P_5,P_5$ in a common orthonormal basis up to separate phases. This also settles every permutation of the half-degrees $(5,5,m-10)$ in [Q]. No bound for the other open family $(4,6,m-10)$ is assumed.

We use earlier results from the same submission as parts of the proof. At $m=11,12,13,14$ use respectively the two-, four-, six-particle theorems and the $(4,5,m-9)$ theorem [R,P,H,E]. Here and below a paired slot in a norming triple forces simultaneous pairing by the primitive-level gap specified below. For $15\le m\le27$ use [P]; neither initial exception $(5,11,11),(8,9,10)$ at $m=27$ has two fives. Assume henceforth $m\ge28$.

## Repeated inputs

Let $F$ be the largest squared absolute coefficient of volume on unit inputs $A_0,A_1,A_2$ with half-degrees $j=(5,5,m-10)$. Maximizing in one slot gives the squared exterior norm of the other two. Fixing $A_2$ and maximizing over the first two gives the squared largest singular value of the split at ten of $*A_2$, for signed conjugate complementation $*$. Hence the value statements are equivalent. The common paired powers attain $f$ by counting the ways to split ten whole pairs, and $*P_{m-10}=P_{10}$ up to phase.

Fix the last slot of **any** maximizing triple. The bilinear form on the first two slots is symmetric. If its largest diagonal modulus on the unit sphere is $s$, polarization gives a bound of $s(\|X+Y\|^2+\|X-Y\|^2)/4=s$ on any unit pair. Thus with this last slot still fixed we may take $A_0=A_1=X$ and write $A_2=Y$. Phase for positive volume $\sqrt F$. If every such diagonal maximizer is simultaneously paired, then the original last slot is paired. The other two must be paired in the same basis: with one slot paired the volume divided by $\sqrt f$ couples only equal primitive levels $h$ of the remaining half-degrees $u,v$, with relative singular factors
$$
 \sqrt{\frac{\binom uh\binom vh}{\binom{m-u}h\binom{m-v}h}}
$$
by [C, Paired overlap]. They are strictly below one at positive levels since $u+v<m$, and the zero levels are the paired lines. It therefore suffices to exclude a **nonpaired** diagonal maximizing triple at $F\ge f$.

# Trace rows

Use $N=2m$ and $b_i=2j_i$. Norming each slot and applying the occupation of any unit orbital as a derivation on volume gives
$$
 A_s A_t=\sqrt F\,*A_a,\qquad 2R_1(X)+R_1(Y)=I
$$
for distinct $s,t,a$ in the first formula. Define
$$
 T_h(s,t)=\operatorname{Tr}R_h(A_s)R_h(A_t),\qquad
 S_i(s,t)=\sum_{h=0}^{\min(b_s,b_t)}(-1)^h\binom{b_t-h}i T_h(s,t).
$$
Use $T_0=1$, symmetry in $s,t$, identification of labels 0 and 1, and self symmetry $T_h(s,s)=T_{b_s-h}(s,s)$. Then $F=S_0(0,0)$. The three equations, in order, are
$$
 2T_1(0,0)+T_1(0,2)-10,\quad 2T_1(0,2)+T_1(2,2)-b_2,\quad S_0(0,2)-F .
$$
The twenty coordinates are $1$, $T_h(0,0)$ for $1\le h\le5$, $T_h(0,2)$ for $1\le h\le10$, and $T_h(2,2)$ for $1\le h\le4$.

Use the projection rows from [T, (2) and Nonnegative projections]. Namely $w_i=w_i(0,2)$ are determined by
$$
 S_i(0,2)=\sum_{h=0}^i\binom{b_2-h}{i-h}
                    \binom{10+b_2-i-h}{10-h} w_h ,
$$
and for $s=0,t=0$ or $2$, use
$$
 Q_h(s,t)=T_h(s,t)-\sum_{i=h+1}^{10}
       \frac{\binom ih^2}{\binom{N-b_s-b_t+2i}{i-h}}Q_i(s,t).
$$
Both are nonnegative: $w$ is the transfer weight and $Q$ is a squared projection norm. The hypotheses hold since $10\le b_2$, $10+b_2\le N$, $20\le N$. The rectangular calculation includes $s=t=0$. On positions $0,2$ take
$$
 M_h(s,t)=T_h(s,t)-\sum_{i<h}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}}M_i(s,t),
 \qquad M_0(s,t)=1 .
$$
These are projection Gram matrices for $1\le h\le4$, where $2h\le N$ and $h\le b_i,N-b_i$. At $h=2,4$ set
$$
 g_i=\binom{j_i}{h/2}\binom{m-j_i}{h/2},\qquad
 J_h=M_h(2,2)-2(g_2/g_0)M_h(0,2)+(g_2/g_0)^2 M_h(0,0)\ge0 .
$$

## Removal estimates

Use [T, (3)–(5)] for omitted position $a=0,2$ with remaining $s<t$. We specify the formulas to fix all normalizations. For $h=2$ or $4$ put $p=m-j_a$, $v=(\binom{b_s}h,\binom{b_t}h)^t$, $d=\binom{2p}h$, and
$$
 U=\begin{pmatrix}S_h(t,s)&x\\x&S_h(s,t)\end{pmatrix},
 \quad x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),
 \quad B=(U-(F-f)vv^t/d)/f .
$$

For any upper bound $\lambda_h$ on $\lambda_{\max}(R_h(*A_a))$ use
$$
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda_h\succeq0,
$$
with $P$ the order-$h$ trace Gram on $A_s,A_t,*A_a$. For its last column use [T, (3)]: the mixed entry at $y=s,t$ is $H_h(y)$, the diagonal is $\sum_{i=0}^h(-1)^i\binom{2p-i}{h-i}H_i(a)$, where
$$
 H_i(y)=\sum_{z=0}^i(-1)^z\binom{b_y-z}{i-z}T_z(y,a).
$$
Normally take $\lambda_h=\binom p{h/2}\binom{j_a+h/2}{h/2}/\binom m{h/2}$ by [R,P], since $2<p<m$. In the finite comparison only, replace $\lambda_2$ by a tighter cap below.

Indeed for $\iota_g$ adjoint to multiplication by $g$, the maps on $h$-forms
$$
 B_sg=(\iota_g A_s) A_t/\sqrt F,\quad B_tg=A_s(\iota_g A_t)/\sqrt F,\quad
 Wg=\iota_g(*A_a)
$$
have real Hilbert–Schmidt Gram with upper block $U/F$ and last column $(v^t,d)^t$ by [T]. Thus $U/F\succeq vv^t/d$, so $B\succeq U/F$ using $F\ge f$. Applying the adjoint of the matrix part of $W$ to the matrices (in conjugate input coordinates) gives the transposed reductions by norming, hence Gram $P$. The squared operator norm of that adjoint is bounded by $\lambda_h$. This proves the estimate, including with repeated inputs.

Set $c=(\binom{j_s}2,\binom{j_t}2)^t/\binom p2$. Use the compressions
$$
 \begin{aligned}
 G_a&=(I_2\mid -c)K_2(a)(I_2\mid -c)^t,\\
 L_0&=z^t K_4(0)z,\qquad
 z=\left(1,-\frac{\binom 53 j_2}{5\binom{j_2}3},
                 \frac{\binom 53(j_2-5)}{5\binom{5+j_2}3}\right)^t .
 \end{aligned}
$$
Denote the first diagonal entry of $G_a$ by $G_a[1]$.

# A single identity for $m\ge479$

Use the three equations, then the following seventeen scalar rows in order:
$$
 \begin{aligned}
 &F-f,\quad Q_1(0,0),Q_3(0,0),Q_5(0,0),\quad Q_1(0,2),\\
 &\widehat w_3,Q_3(0,2),\quad \widehat w_5,Q_5(0,2),\quad
 \widehat w_7,Q_7(0,2),\quad Q_9(0,2),\\
 &L_0,\quad J_2,\quad G_0[1],\quad J_4,\quad M_3(2,2),
 \qquad \widehat w_i=\binom N{10-i} w_i .
 \end{aligned}
$$
The twenty integer polynomials of **tail55.json**, each in ascending powers of $u=m-479$, give a weighted sum identically zero. Each of the last seventeen polynomials has all coefficients strictly positive.

Here are finite instructions for the identity. Form the twenty rows on the twenty coordinates over $\mathbb Q(u)$. Take the monic least common multiple of the reduced entry denominators. Check that it has degree 33, positive constant and no negative terms. Multiply every row by this polynomial. The resulting entries have degree at most 37, and the multipliers degree at most 51. Check the weighted sum is zero in every coordinate through power 88, and check the 875 strict coefficient signs. This suffices on the entire ray.

Since all terms after the equations are nonnegative we have $F=f$ and $G_0[1]=0$. In the estimate defining this entry, the difference map $B_s-c_1 W$ ($s=1$, $c_1$ the first coefficient) has real inner product with $W$ equal to
$$
 \binom{10}2-\frac{\binom52}{\binom p2}\binom{2p}2
 =\frac{5(p-5)}{p-1}>0,\qquad p=m-5.
$$
Thus the map is nonzero. If the squared operator norm of $W$ were strictly below $\lambda_2$, the adjoint estimate on this map would be strict, contradicting $G_0[1]=0$. Hence $*X$ attains the two-particle bound. Yang's equality theorem [R] implies that $*X$, and thus $X$, is paired. Norming or the fixed-slot argument gives simultaneous pairing, as required.

# The finite interval $28\le m\le478$

## Excluding large overlaps and bounding the two-particle spectrum

Each record of **mids55.jsonl.gz** at each successive $m$ is $[m,V,W',Y']$. Divide the three entries of $V$ by $10^6$ to obtain $\sigma,\eta_0,\eta_2$, and put $\eta_1=\eta_0$. Read $W'$ as four rational numerator-denominator pairs giving $d_0,d_2,u_0,u_2$ with $d_1=d_0,u_1=u_0$. For $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)$ the claimed bounds are
$$
 U_i\preceq u_i I,\qquad D_i\preceq d_i I .
$$
Use precisely the hypotheses and proof of [A, Caps at order two], which apply to any norming triple not simultaneously paired, at $F\ge f$. For clarity, with $o_i=j_i/(m-j_i)$, $p_i=\binom{j_i}2/\binom{m-j_i}2$, check
$$
 \tfrac12<\sigma<1,\quad \sigma^2-\sigma+2\prod o_i>0,\quad
 \sigma^2>p_0p_1,\quad
 \sigma^3>\sigma\sum_{i<t}p_i p_t+2\prod p_i .
$$
For the remaining two positions $s,t$ at $i$, set $y=3\sigma/(2-\sigma)$ and $T=(y-\eta_i)^2$. Check
$$
 0<\eta_i<\min(1,y),\qquad
 4\eta_i-T>\sqrt{o_s o_t}(4-T)>0 .
$$
Hence the absolute paired coefficient of $A_i$ in any orthonormal basis is below $\eta_i$; the complement satisfies the same bound. The maximization over paired bases and phases used in [A,C] permits independent phases even at equal initial inputs.

For the cap $d=d_i$ use $q=j_i$, and for $d=u_i$ use $q=m-j_i$. With $n=m-q$, $D=(q+1)n/m$, $L=m(D-1+\eta_i^2)/d$, check $1<d\le D$ and [A, (4)]. Explicitly $d=D$ suffices; otherwise any of
$$
\begin{array}{ll}
 \mathrm I&4(q+1)(d-1)\ge qL,\\
 \mathrm {II}&J=q(1-d/(q+1)),\qquad 4(q+1)^2J\le q^2 L,\quad LJ<q^2,\\
 \mathrm {III}&J=n(n-d)/(n-1),\qquad 4J\le L,\quad LJ<n^2
\end{array}
$$
suffices. Indeed these are the creation and complementary removal tests, with $q,n>1$. All 1,804 separate cap checks pass, 902 each by II and III in the listed order. Replace $\lambda_2$ by $d_a$ in $G_a$.

## Rows in order

Take the three equations followed by $F-f$, $1$, then
$$
 Q_i(0,0),\quad w_i,\quad Q_i(0,2)\qquad(i=1,3,5,7,9)
$$
in triples. Append $M_1(0,0)$, the full $M_2,M_3,M_4$ on positions $0,2$, then $G_0,L_0,G_2[1]$.

For the remaining tests use [A, Shared cubics]. Let $L_i'$ denote half the sum of the one-body actions of $R_1(A_i)$ on the exterior square. Thus
$$
 L_2'=I-2L_0',\qquad D_i=I+U_i-2L_i'.
$$
Take $E=(I,U_0,U_2,L_0')$ and $\mathcal L(V)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i V E_j)$. Use the trace Gram for $\mathcal L(I)$ from [A] and one coordinate for each unordered triple with repetition from the three nonidentity operators. This is valid by cyclicity and conjugation, not commutation. There are ten cubic coordinates, thirty coordinates in total.

For $a=0,2$ in turn, use the joint Gram at $h=2$,
$$
 \begin{pmatrix}B&H\\ H^t&\mathcal L(D_a)\end{pmatrix},
$$
where $H$ consists of the rows of $\mathcal L(I)$ for $U_s,U_t$ ($U_1=U_0$). At $a=2$ omit the second row and column of the whole matrix, a duplicate. This follows as in [A] using $B_s,B_t$ followed by the four maps $WE_i$, then increasing the upper block to $B$.

Immediately after the joint block for each $a$, append $\mathcal L$ on each of
$$
 U_a,\qquad d_a I-D_a,\qquad u_a I-U_a,\qquad
 (m+1-j_a)L_a'-U_a,\qquad
 (j_a+1)(I-L_a')-D_a .
$$
These follow from the caps and the occupation bounds of [A], testing positive operators by sandwiching with Hermitian linear combinations of $E$ and taking the trace. Finally at $a=2$ append
$$
 \mathcal L(\alpha D_2-U_0),\qquad
 \alpha=\frac{126\binom{m-5}4}{f\binom m4}.
$$
Indeed for any two-form $g$, $F\|\iota_g X\|^2=\|X(gY)\|^2$ by norming. By [E] applied to half-degrees $(5,m-9,4)$ this is at most $\alpha f\|gY\|^2$, and $\|gY\|=\|\iota_g(*Y)\|$. Use $F\ge f$. This is the only move comparison used here. The triple involved is $(4,5,m-9)$, not $(4,6,m-10)$.

Read $Y'$ as integer multipliers, matrices by lower triangles in row order, doubling off-diagonal products in trace pairings. For each dimension check every scalar multiplier after the three equations and every leading principal minor of every matrix multiplier is strictly positive. Check the weighted rows cancel exactly at all thirty coordinates. There are 181 integers and 83 signs per case. All checks hold. The term at $1$ is strictly positive and all other contributions are nonnegative, a contradiction. This proves (1) including the equality classification.

# Reproduction

**verify55.py** performs the polynomial and rational checks. **replay55.py** instead uses transfer weights of $X,Y$, the alternating projection formulas [C], polarization of the matrices, the convolution with $\binom{N-2b_a}i$ for the complementary purity [A], and $D_0$ in place of $L'_0$ in the cubic basis. It uses reverse elimination for definiteness. Both calculate 81,631 entries, 37,433 signs and 13,530 zero coefficients on the finite interval.

For the polynomial replay the mixed transfer substitution has degree at most ten:
$$
 T_i(0,2)=\sum_{j=0}^{10} w_j\sum_{t=0}^i(-1)^t
 \binom{10-j}t\binom{b_2-j}t\binom{j}{i-t}
$$
by [C]; eliminate $w_0$ by the sum one. Thus the cleared degree is at most $37+51+10=98$. The independent check at $u=0,\ldots,98$ suffices by interpolation. It also checks all 875 Newton coefficients on the integer ray.

**check55.py** checks the 3,608 scalar inequalities directly at 85-digit precision, maximizes the cap parabolas with endpoints, tests permutations, and uses complex integer forms for the diagonal and mixed removal formulas. It also evaluates every row of the polynomial calculation on the paired trial at $m=28,478,479,1250,10000$, using the paired split spectrum, and checks rejection of 3,317 alterations. At $m=478$ the multiplier on $\widehat w_5$ is negative, a limitation of the polynomial certificate, not a counterexample.

# Sources and earlier parts of the proof

[Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, materials for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [T] [Fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/sixteen.pdf).
* [C] [Paired overlap and rectangular projections](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/cross42.pdf).
* [A] [Trace formulas, two-particle cap tests and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/six231.pdf).
* [E] [All cuts of eighteen fermions](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/eighteen.pdf).
* [H] [Six-particle rigidity](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/ridge.pdf).
* [P] [Earlier proof index](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/README.md), including [four particles](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/fourall.pdf) and the finite cases in [44 and 46](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/cross46.pdf), [48](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/cross48.pdf), [50 and 52](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/cross52.pdf) and [54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/cross54.pdf).
