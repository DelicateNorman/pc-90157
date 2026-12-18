---
title: "Sharp Yang pairing for four and six-forms in every even dimension"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Give $\mathbb C^{2m}$ an orthonormal basis. Use ordinary exterior multiplication (written by juxtaposition), increasing determinants orthonormal and inner products linear in the second argument. In any orthonormal basis write
$$
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},\qquad
 P_k=\frac{\omega^k}{k!\sqrt{\binom mk}} .
$$

**Theorem.** For every $m\ge6$ and arbitrary complex unit forms $X,Y$ of degrees four and six,
$$
 \|XY\|^2\le f=\frac{10(m-3)(m-4)}{m(m-1)}. \tag{1}
$$
Equality holds exactly for $P_2,P_3$ in a common basis up to separate phases. In particular the sharp largest eigenvalue of the four-particle reduction of ten fermions, with trace $\binom{10}4=210$, is $f$. The maximizing states are precisely the unitary and phase orbit of $P_5$.

This gives every even cut of ten fermions in [Q], using the two-particle theorem [R] and transposition. In the trilinear formulation it gives every permutation of half-degrees $(2,3,m-5)$ with the same squared maximum. Indeed for a unit ten-form $Z$ the largest eigenvalue is the maximum of $|\langle Z,XY\rangle|^2$ over $X,Y$. Maximizing also over $Z$ gives the left side of (1) maximized over $X,Y$. The third form in a top exterior product is the signed conjugate complement of $Z$. The usual singular-value and Cauchy–Schwarz equalities give the state claim and the permutations. For $m=5$, outside the question at ten particles, the same bound is one by duality and any complementary pair gives equality.

The argument uses a single polynomial identity with the integer data **four6.json** for all $m\ge7$. The projection and moment methods are related to [A,W], but the proof uses no sharp higher-cut hypothesis in any dimension. We give the identities here. The general question with variable degrees remains open.

# Normalization and the endpoint

Write $N=2m$. For an $a$-form $A$ let $A_j$ be the matrix with entries $\langle e_I e_J,A\rangle$ for $|I|=j$, $|J|=a-j$. Put $R_j(A)=A_j A_j^*$ and $\rho_A=R_1(A)$. Let $L_g$ denote multiplication by $g$ and $\iota_g=L_g^*$, conjugate linear in $g$. For a unit $2k$-form, Yang's theorem [R] gives
$$
 U=R_2(A)\preceq r_k I,\qquad
 r_k=k(m+1-k)/m ,
$$
in the trace-$\binom{2k}2$ convention here. For $1<k<m$ the top value forces $A$ to be a paired power up to phase. On $P_k$ the operator has eigenvalue $r_k$ on $\omega/\sqrt m$, and
$$
 l_k=k(k-1)/(m(m-1))
$$
on its orthogonal complement. In fact among whole pairs the diagonal is $k/m$ and each off-diagonal entry is $k(m-k)/(m(m-1))$ by counting. A split across different pairs has diagonal $l_k$ and no other entry in its row, since the remaining singles determine the removed orbitals.

By counting partitions into two and three pairs, $\|P_2P_3\|^2=f$. For $m=6$ maximize the volume of $gXY$ with unit two-form $g$. With $Y$ fixed this is the split problem for its complementary six-form, so the squared volume is at most $r_3=2=f$. At equality the complementary six-form must be paired. Its leading two-form is unique up to phase by the spectrum above, and removal of this two-form gives the paired four-form up to normalization. This proves the endpoint including equality.

# Norming and scalar rows

From now on $m\ge7$. Let $F$ be the maximum squared norm in (1), and take maximizing unit inputs with $Z=XY/\sqrt F$. Use degrees $a=4,6,10$ as position labels, in this order, with forms $A_4=X,A_6=Y,A_{10}=Z$ (subscripts on $A$ label positions from now on). For two positions define
$$
 T_j(a,b)=\operatorname{Tr} R_j(A_a)R_j(A_b),\quad T_0=1,\qquad
 S_r(a,b)=\sum_{j=0}^{\min(a,b)}(-1)^j\binom{b-j}r T_j(a,b).
$$
Set binomials outside range to zero. These traces are symmetric in the two positions and $T_j(a,a)=T_{a-j}(a,a)$ by signed transposition. Also
$$
 S_r(a,b)=\sum_{|I|=r}\|A_a(\iota_{e_I} A_b)\|^2,\qquad F=S_0(4,6). \tag{2}
$$
Indeed splitting the determinant pairing in $\|AB\|^2$ according to the number $j$ of exchanged indices gives $\sum_j(-1)^j\operatorname{Tr} R_j(A)R_j(B)$. To see the sign, group the two left determinants as $(K,L),(M,H)$ and the right ones as $(K,M),(L,H)$, with $|L|=|M|=j$. The swap gives $(-1)^{j^2}$; the internal orders are exactly the split signs. The Laplace expansion is valid even when determinants on one side intersect, because the full pairing then vanishes. Apply this to each removal and count the choices of $r$ among the $b-j$ remaining indices.

Maximality gives $\langle Z,AY\rangle=\sqrt F\langle X,A\rangle$ for any four-form $A$ and the analogous equation for $Y$. Thus $\iota_X Z=\sqrt F Y,\ \iota_Y Z=\sqrt F X$. Applying the occupation projection of a fixed orbital to $XY$ acts as a derivation. Testing against $Z$ and varying the orbital gives $\rho_X+\rho_Y=\rho_Z$. The first five scalar rows **vanish**:
$$
 T_1(a,4)+T_1(a,6)-T_1(a,10)\quad(a=4,6,10),\qquad
 T_4(4,10)-F,\quad T_6(6,10)-F. \tag{3}
$$
The next scalar row is $F-f\ge0$.

## Transfer weights

For $a<b$ use the unique weights $w_j(a,b)$, $0\le j\le a$, defined by
$$
 T_i(a,b)=\sum_{j=0}^a w_j(a,b)\sum_{l=0}^i(-1)^l
 \binom{a-j}l\binom{b-j}l\binom j{i-l},\qquad 0\le i\le a . \tag{4}
$$
They are nonnegative. To verify this let $E=\sum_t L_{e_t}\otimes\iota_{e_t}$ transfer one orbital to the first factor. On bidegree $(p,q)$, $[E^*,E]=q-p$ by anticommutation. Decompose the tensor $A_a\otimes A_b$ orthogonally into strings from $\ker E^*$ at $(j,a+b-j)$ by splitting off the kernel and image of $E$ successively. The squared norms at $(a,b)$ of the resulting components are the $w_j$; use zero for absent starting spaces, in particular $j<a+b-N$.

More explicitly, on a kernel vector $v$ at the starting degrees,
$$
 E^* E^l v=l(a+b-2j-l+1)E^{l-1}v .
$$
This gives orthogonality between different starts by moving powers across the inner product. On the component at $(a,b)$, the divided power $E^s/s!$ multiplies squared norms by $\binom{b-j}s\binom{a-j+s}s$. Its squared norm on the tensor is $S_{b-s}(a,b)$: expand over the subsets of transferred indices, or group by the remaining second determinant as in (2). Internal signs are the split signs up to a common sign. Thus
$$
 S_{b-s}(a,b)=\sum_j w_j(a,b)\binom{b-j}s\binom{a-j+s}s.
$$
For $s=b,b-1,\ldots,b-a$ this system is triangular with nonzero diagonal. By (2) the generating polynomial of the $T_i$ is $\sum_{s=0}^b S_{b-s}(-z)^s(1+z)^{b-s}$. Substituting the preceding display and using $\binom{a-j+s}s=\sum_l\binom{a-j}l\binom sl$ gives (4). This also proves uniqueness.

## Two primitive projections

On maps from exterior degree $q$ to degree $p$ put
$$
 \mathcal C V=\sum_t\iota_{e_t}V L_{e_t},\qquad
 \mathcal D V=\sum_t L_{e_t}V\iota_{e_t}.
$$
These are adjoints in the Hilbert–Schmidt product and $[\mathcal C,\mathcal D]=N-p-q$ by anticommutation. Write $\Pi$ for projection onto $\ker\mathcal C$ in the appropriate degrees. For $p+q\le N$,
$$
 \|V\|_{\rm HS}^2=\sum_{h=0}^{\min(p,q)}
 \|\Pi\mathcal C^h V/h!\|_{\rm HS}^2\bigg/\binom{N-p-q+2h}h .
$$
Indeed decompose into lifts from the kernel as for $E$. A divided lift of order $h$ multiplies squared norm by the displayed binomial; the projected divided contraction recovers the starting vector multiplied by the same binomial. This follows from $\mathcal C\mathcal D^l v=l(N-p-q+2h-l+1)\mathcal D^{l-1}v$ on the kernel at degrees $(p-h,q-h)$.

For the rectangular map $V=(A_a)_i^*(A_b)_i$ using split matrices, the squared norm is $T_i(a,b)$ and $\mathcal C V=(i+1)(A_a)_{i+1}^*(A_b)_{i+1}$ by counting common indices. For $a=4$ and $b=6,10$ we have $a+b\le N$. Therefore the next recursion gives the nonnegative squared norms of the projections:
$$
 Q_i(a,b)=T_i(a,b)-\sum_{j=i+1}^a
 \frac{\binom ji^2}{\binom{N-a-b+2j}{j-i}}Q_j(a,b).
$$

The **final eleven scalar rows** are ordered as follows. Take $(a,b)=(4,6),(4,10),(6,10)$ in turn. In each pair take increasing odd $i\le a$. Use $w_i(a,b)$ followed, only when $a=4$, by $Q_i(a,b)$. At $m=7$ the pair $(6,10)$ has $w_0=w_1=0$; use (4) as written, with no rectangular row for that pair. Thus with (3) and $F-f$ we have 17 scalar rows.

For the square reductions one has $\mathcal C^{r-j} R_r(A_a)/(r-j)!=\binom{a-j}{r-j} R_j(A_a)$, again by counting. Polarizing the norm formula gives the real positive semidefinite Gram matrices of the $\Pi R_r$:
$$
 M_r(a,b)=T_r(a,b)-\sum_{j=0}^{r-1}
 \frac{\binom{a-j}{r-j}\binom{b-j}{r-j}}{\binom{N-2j}{r-j}}M_j(a,b),\qquad M_0(a,b)=1 . \tag{5}
$$
All square projections used have $r\le5$ and $2r\le N$.

# Twelve matrix rows

Every matrix in this section is real symmetric. For position $a=2k$ let $U_a=R_2(A_a)$, $Z_a=U_a-l_k I$ and $h_k=r_k-l_k=k(m-k)/(m-1)$. Write
$$
 J=\begin{pmatrix}-h_3/h_2&1&0\\-h_5/h_2&0&1\end{pmatrix},
 \quad K=\begin{pmatrix}-3(m-4)/(m-2)&1\end{pmatrix},
 \qquad \mathcal Z=(Z_4,Z_6,Z_{10})^t,\quad \mathcal H=J\mathcal Z .
$$
The first five rows, using (5) on the indicated positions, are
$$
 M_1[4,6],\quad M_3[4,6],\quad M_5[6],\quad
 J M_2[4,6,10]J^t,\quad K M_4[4,6]K^t . \tag{6}
$$
The brackets here denote principal submatrices. The choices of compression align the matrices with null directions at the paired inputs. Only positivity of the compressions is needed.

For a list $V$ of Hermitian matrices and a positive semidefinite operator $B$, put
$$
 \mathcal L(B;V)_{ij}=\operatorname{Re}\operatorname{Tr}(B V_i V_j).
$$
This is positive semidefinite by testing a real linear combination and tracing its square against $B$. The next six rows, **two per position** in order $a=4,6,10$, $k=a/2$, are
$$
 \mathcal L(U_a;\mathcal H),\qquad
 \mathcal L(r_k I-U_a;\mathcal Z). \tag{7}
$$
Here we used only the two-particle theorem. The real trace of three Hermitian factors is symmetric by cyclicity and conjugation, without a commutation assumption.

## The last row

The following maps on two-forms are conjugate linear:
$$
 Wg=\iota_g Z,\qquad B_4 g=(\iota_g X)Y/\sqrt F,\qquad
 B_6 g=X(\iota_g Y)/\sqrt F .
$$
Here $Z$ without a subscript is the ten-form. Use the real Hilbert–Schmidt Gram, summing real inner products on the determinant basis. Norming gives
$$
 \langle Wg,B_a h\rangle=\langle h,U_a g\rangle\quad(a=4,6),
 \qquad \langle Wg,Wh\rangle=\langle h,U_{10}g\rangle .
$$
For example the first product at $a=4$ is $\langle Z,g(\iota_h X)Y\rangle/\sqrt F=\langle X,g(\iota_h X)\rangle$.

The Gram of $(B_4,B_6)$ is $G/F$, where
$$
 G=\begin{pmatrix}S_2(6,4)&x\\x&S_2(4,6)\end{pmatrix},\qquad
 x=\sum_{j=2}^4(-1)^j\binom j2 T_j(4,6).
$$
For the cross term split the left factors of $\langle(\iota_{e_I} X)Y,X(\iota_{e_I}Y)\rangle$ into blocks $(K,L),(M,H)$ and the right factors into $(K,M),(L,H)$ with $|M|=j$, $|L|=j-2$, $|K|=4-j$. The swap contributes $(-1)^{j(j-2)}$. In the entries of $X$ the left indices are $(I,K,L)$ and the right ones $(K,M)$. Bringing $L$ past $K$ and $M$ past $K$ gives no net sign. Then $(I,L)$ is an exchanged block of size $j$; choosing the two removed indices inside it gives $\binom j2$, with both sorting signs identical. This proves the formula after summation.

Since $W$ has squared norm 45 and inner products $v=(6,15)^t$ with the two maps, $G/F-vv^t/45\succeq0$. Replace their Gram by the larger matrix
$$
 D=\frac{G-(F-f)vv^t/45}{f},\qquad
 D-G/F=(F/f-1)(G/F-vv^t/45)\succeq0. \tag{8}
$$

Use the operator list $E=(I,U_4,U_6,U_{10})$ and put
$$
 B_{ij}'=\operatorname{Tr}(U_{2i+2} E_j)\quad (i=1,2;\ 0\le j\le3),\qquad
 V=\begin{pmatrix}D&B'\\(B')^t&\mathcal L(U_{10};E)\end{pmatrix}.
$$
This is positive semidefinite: before (8) it is the Gram of $B_4,B_6$ followed by $W E_j$ for $j=0,1,2,3$. The displayed mixed traces follow by summing the norming identities.

The last matrix row is a compression of $V$. Give its four coefficient rows as combinations of this ordered list of six maps, i.e. use the matrix of these combinations on both sides of $V$:
$$
 B_{2k}-W\left(\frac{l_k}{l_5}I+
 \frac{r_k/r_5-l_k/l_5}{h_5}Z_{10}\right)\quad(k=2,3),
 \qquad W\mathcal H_1,\quad W\mathcal H_2 . \tag{9}
$$
The coefficients in parentheses interpolate the paired ratios at the two eigenvalues of $U_{10}$. Formula (9) specifies combinations only; the upper block is always the enlarged one in (8).

# Polynomial identity

Make a list of the 17 scalar rows above followed by the 12 matrix rows (6), (7), (9), in that order. The matrix sizes are
$$
 2,2,1,2,1,\quad 2,3,2,3,2,3,\quad 4.
$$
The file **four6.json** gives 23 lists of 65 integers. List $j$, starting at zero, gives the coefficients of $(m-7)^j$ in all the multipliers. Read the first 17 as scalar multipliers in order. For each subsequent matrix read its upper triangle by rows, reflecting across the diagonal. Use the ordinary matrix trace pairing so each off-diagonal entry occurs twice.

**Certificate.** The sum of the scalar products and matrix trace pairings is identically zero. For every $m\ge7$ all scalar multipliers from the sixth onward are strictly positive, and all matrix multipliers are positive definite.

Here are the full finite checks for this identity.

1. In each list check positivity of scalars six through seventeen. Check that every leading principal minor of each matrix is positive, except at $j=22$ for the second matrix, the multiplier on $M_3[4,6]$. Here the second row and column are zero and the first diagonal entry is positive. These are 276 positive scalar entries and 620 positive leading minors, along with the zero entries. The constant list already gives strict positivity; all higher powers of $m-7$ have nonnegative values.
2. Use formal coordinates consisting of the constant one, the following 21 $T_i(a,b)$, and the 10 real traces of triples of $U_4,U_6,U_{10}$ with repetition in sorted order:
$$
\begin{array}{c|rrrrrr}
 (a,b)&(4,4)&(4,6)&(4,10)&(6,6)&(6,10)&(10,10)\\\hline
 i&1,2&1,\ldots,4&1,\ldots,4&1,2,3&1,\ldots,6&1,2
\end{array}
$$
Use reflection for self-pairs, $\operatorname{Tr}I=\binom N2$, $\operatorname{Tr}U_a=\binom a2$ and $\operatorname{Tr}U_a U_b=T_2(a,b)$. Thus every row entry is linear in these 32 coordinates. Invert (4) for the weight rows. No constraint other than the stated substitutions is needed for the polynomial identity.
3. Multiply each coefficient by the positive common denominator
$$
 D_0=m^2(m-1)^2(m-2)^3(m-3)(m-4)^2(m-5)^2
 \prod_{j\in\{3,5,7,9\}}(2m-j).
$$
Check exact division over the rationals, and that the resulting polynomials have degree at most 16. Multiply by the integer polynomials of degree at most 22 from the file, with the off-diagonal convention above, and add within each of the 32 coordinates. All 32 polynomials of degree at most 38 have every coefficient zero.

The checks are implemented in **verifyfour6.py**, using SymPy's rational polynomial arithmetic. In particular they are identities in the indeterminate $m$, not estimates of a gap at large $m$.

# Conclusion and equality

By (3) the first five contributions vanish. All remaining contributions are nonnegative, so they vanish separately. In particular $F=f$. The second matrix of each pair (7) must be zero since its multiplier is positive definite. Thus for every $a=2k$ and $b$ from the three positions,
$$
 0=\operatorname{Tr}\big((r_k I-U_a) Z_b^2\big)
   =\big\|(r_k I-U_a)^{1/2} Z_b\big\|_{\rm HS}^2 .
$$
Each $Z_b$ is nonzero: $\operatorname{Tr} Z_{2j}=\binom{2j}2-\binom N2 l_j=h_j>0$. Its range is in the top eigenspace of every $U_a$. Thus all three attain the Yang value and the two-particle theorem forces paired inputs. The top line is simple by the paired spectrum at the start. That common line determines all paired powers up to phase, proving simultaneous pairing.

# Further checks

**replayfour6.py** uses standard-library rational arithmetic. It evaluates the sign lists by fraction-free elimination and uses transfer weights as coordinates for the three mixed blocks, recovering the $T_i$ by binomial inversion of (2). It expands products of three linear forms and uses alternating projection formulas instead of both projection recursions. These follow by expanding the kernel projector in bidegree $(p,q)$ as
$$
 \sum_{i=0}^{\min(p,q)}
 \frac{(-1)^i\mathcal D^i\mathcal C^i}{(i!)^2\binom{N-p-q+i+1}i};
$$
contraction telescopes by the commutator and the nonconstant terms are lifts. The reconstruction checks the identity at all 123 integers $7$ through $129$, more than the degree bound above requires. It also rejects altered signs, diagonal entries, a forbidden off-diagonal entry and perturbed identities.

**checkfour6.py** tests the cross term directly on complex exterior forms and checks the paired spectrum and mixed Gram identities in small dimensions, including the endpoint. No optimization program is needed for any check.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/68fe7945c2a6525fa5220305e50b893be8340d13): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/68fe7945c2a6525fa5220305e50b893be8340d13/cross42.pdf); [W] [Weighted comparison in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/68fe7945c2a6525fa5220305e50b893be8340d13/cross54.pdf).
