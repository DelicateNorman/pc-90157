---
title: "Orbital removals and Yang pairing for 32 fermions from 112 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge56$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

Here we prove $70\le m\le100$. This adds 30 even dimensions, joining $56\le m\le69$ in [T] to $m\ge100$ in [R]. With [T], the only remaining gap for the all-cut assertion at 32 particles is now $28\le m\le55$; the range $17\le m\le27$ is known. The general problem [Q] is open.

Our argument bounds a second two-body eigenvalue when the first is large. We use one-orbital removals so that the same recurrence controls all complex inputs, including determinants with single occupations in the canonical pair basis. We use the paired overlap bound twice: first to improve the cap on the leading mode and then to control the error at each step of the recurrence.

# A projected estimate for arbitrary forms

Write $L_h$ for adjoint multiplication (antilinear in $h$), $a_p=L_{e_p}$ and $\Pi_V$ for orthogonal projection off the span of $V$. Put $C_j=j(m+1-j)/m$. We use Yang's bound $\|L_g\|^2\le C_j$ on degree $2j$ for unit two-forms $g$ [Q]. In canonical coordinates let
$$
 g=\sum_i w_i e_{2i-1}\wedge e_{2i},\qquad
 w_i\ge0,\qquad \sum_i w_i^2=1,\qquad S=\sum_i w_i .
$$
For any unit $Y_{16}=Z$ descend by
$$
 \ell_j=\|L_gY_j\|^2,\qquad V=Y_{j-1}=L_gY_j/\sqrt{\ell_j},
 \qquad g_p=a_pg,\qquad q_j=\tfrac12\sum_p\|L_{g_p} V\|^2 .
$$
We specify positive lower bounds $b_j$ on $\ell_j$ as we go.

## Two lower bounds on occupation

Suppose $\ell_{16}\ge b_{16}$, $S^2\le A$ and $\max_i w_i^2\le R$. At each $j\ge2$ use
$$
 \begin{aligned}
 u_j&=\frac{2(b_j-1)}{\sqrt A+\sqrt{A-4j(b_j-1)/(j-1)}},\\
 p_j&=\max\left\{\frac{b_j-1}{m-j},\frac{u_j^2}{j-1}\right\},\qquad
 b_{j-1}=b_j-1+2p_j .
 \end{aligned}\tag{1}
$$
At $j=1$ take $p_1=0$. One may decrease $p_j$ to any nonnegative lower estimate. We check $C_{j-1}<b_j\le C_j$ throughout, $0\le p_j<1$ and all root domains.

We claim $q_j\ge p_j$ and $\ell_j\ge b_j$. In the canonical basis, sample determinants of $V$ according to squared coefficients, and let $x$ and $q$ be the mean sums of $w_i$ and $w_i^2$ on occupied pairs, counting singles by halves. Hence $q=q_j$. By adjointness and the pair commutator [A],
$$
 \ell_j=|\langle Y_j,g\wedge V\rangle|^2
 \le\|g\wedge V\|^2=1+\ell_{j-1}-2q .
$$
Each determinant in $L_g V$ permits restoring at most $m-j+2$ pairs, since the remaining $2j-4$ orbitals occupy at least $j-2$ pair positions. Cauchy on the restored terms and summation give $\ell_{j-1}\le(m-j+2)q$, even counting only whole pairs in the upper bound. Thus $q\ge (b_j-1)/(m-j)$, and $\ell_{j-1}\ge b_j-1+2q$.

For the other term of (1) use
$$
 x^2\le(j-1)q,\qquad
 b_j\le\|g\wedge V\|^2\le1+Sx-x^2-q
 \le 1+\sqrt A\,x-\frac{j}{j-1}x^2 .
$$
Indeed the first inequality follows from Cauchy and averaging. For the middle upper bound apply weighted Cauchy to the creation sum at each output, with weights $w_i$. An input with total weights $O,E,L$ on whole, empty and single pairs then costs $OE$ plus the sum of squares on empty pairs. Here $OE\le (O+L/2)(S-O-L/2)$, and averaging gives the bound [A]. The smaller root for $x$ is $u_j$, proving (1). At $j=1$ the output is scalar and $q_1=0$.

## Two successive orbital residuals

Put
$$
 c_j=\frac1{1-p_j},\qquad t_j=\sqrt{j-c_j b_j},\qquad
 E_{j,p}=a_pY_j-c_j\sqrt{\ell_j}\,g_p\wedge V.
$$
Since $\sum_p L_{g_p}a_p=2L_g$, $\sum_p\|g_p\|^2=2$ and creation and removal by one orbital have complementary squared norms on unit inputs,
$$
 \tfrac12\sum_p\|E_{j,p}\|^2
 =j-2c_j\ell_j+c_j^2\ell_j(1-q_j)\le j-c_j\ell_j\le t_j^2 . \tag{2}
$$
Take $B_1=0$ and for $j\ge2$ put
$$
 \rho_j=C_{j-2}/b_{j-1},\qquad
 B_j=t_j+c_j\sqrt{C_j}
 \left[\sqrt R\,t_{j-1}+c_{j-1}\sqrt{C_{j-1}}R\sqrt{1+\rho_j B_{j-1}^2}\right].
$$
For every two-form $h$,
$$
 \|\Pi_V L_h Y_j\|\le B_j\|h\| . \tag{3}
$$
At $j=1$ this is immediate. At each step the projection kills the component coming from $g$, so it suffices to prove the assertion for unit $h\perp g$.

Write $W=Y_{j-2}$, $h_p=a_ph=\sum_q H_{pq}e_q$, and set
$$
 k_q=\sum_p\overline{H_{pq}}g_p,\qquad a=\tfrac12\sum_q k_q\wedge g_q .
$$
The map $e_p\mapsto g_p$ has norm at most $\sqrt R$, hence $\sum_q\|k_q\|^2\le2R$. Its second exterior power sends $\bar h$ to $a$, so $\|a\|\le R$. Substituting (2)'s residual twice gives
$$
 \begin{aligned}
 L_hY_j={}&\tfrac12\sum_p L_{h_p}E_{j,p}\\
 &-c_j\sqrt{\ell_j}\left[
   \tfrac12\sum_q k_q\wedge E_{j-1,q}
   +c_{j-1}\sqrt{\ell_{j-1}}\,a\wedge W\right].
 \end{aligned}
$$
Indeed start with $2L_h=\sum_p L_{h_p}a_p$. Passing $L_{h_p}$ through creation by $g_p$ costs a minus sign; the scalar sum vanishes by $\sum_p\langle h_p,g_p\rangle=2\langle h,g\rangle=0$. The remaining sum involves $k_q\wedge a_q V$. Both half-sums of residuals are bounded in norm by Cauchy using the norms of single-orbital operations, giving $t_j$ and $\sqrt R\,t_{j-1}$ respectively.

For the last term, even though $a$ need not be orthogonal to $g$, commutation of removals gives
$$
 \|L_a W\|^2=\|L_g L_a V\|^2/\ell_{j-1}
 \le\rho_j\|L_a V\|^2 .
$$
For $j=2$ the left side is zero. Dropping the nonnegative one-body correction in the pair commutator and using $0\le\rho_j<1$,
$$
 \begin{aligned}
 \|\Pi_V(a\wedge W)\|^2
 &\le\|a\|^2+\rho_j\|L_a V\|^2-|\langle W,L_a V\rangle|^2\\
 &\le\|a\|^2+\rho_j\|\Pi_W L_a V\|^2
 \le(1+\rho_j B_{j-1}^2)\|a\|^2 .
 \end{aligned}
$$
This uses (3) at $j-1$. Apply the triangle inequality after projection and use $\ell_i\le C_i$ to obtain (3).

In particular if $g$ is an eigenvector at the largest eigenvalue of $R_2(Z)$, then $L_h Z\perp L_g Z$ whenever $h\perp g$. Thus $\lambda_2(R_2(Z))\le B_{16}^2$, counting multiplicities.

# Selection and moves

Use [T, Comparing cuts at the same dimension] at a fixed $70\le m\le100$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
$$
 f_j=\prod_i(m-j_i)!\bigg/\left(m!\prod_i j_i!\right).
$$
By maximizing in the first two positions with $Z=*A_2$ fixed this is the volume formulation of the problem, with $*$ signed conjugate complementation. Use transposition and the established two-, four- and six-particle bounds cited in [T]. Take any $4\le r\le8$ with largest ratio $F_j/f_j$ among these five cuts. Suppose a maximizing triple there is not simultaneously paired. Take positive volume.

All comparisons of [T, Unbounded interval] are valid: moves between the two short positions use this choice of cut or the solved two-, four- and six-particle cases. Moves of $h/2$ pairs into the last position leave the short half-degrees summing to $16-h/2\le15$, so [C] applies. Likewise each higher removal matrix used there with omitted short position $a$ has $j_a+h/2\le15$. No self cap for two copies at half-degree eight is used.

More explicitly, with $F=F_j$ and $f=f_j$, at a move $j\to j'$ of $l$ pairs from $s<2$ to $a\ne s$,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le F_{j'}\|g A_a\|^2
 \le (f_{j'}/f) F\|\iota_g (*A_a)\|^2
$$
for $g$ of degree $2l$, $t$ the remaining position. We use $f_{j'}/f$ unchanged, even where a separate eigenvalue cap improves.

At order two use the overlap and cap tests of [P, Caps for a nonpaired maximum]. Here $D_i=R_2(*A_i)$, $U_i=R_2(A_i)$, with caps
$$
 d_i=(j_i+1)(m-j_i)/m-\alpha_i/m^2,\quad
 u_i=j_i(m-j_i+1)/m-\beta_i/m^2 .
$$
For these initial caps and the overlap parameters use
$$
\begin{array}{c|r|c|c|c}
r&m(1-\sigma)&(m(1-\eta_i))_i&\alpha&\beta\\\hline
4,5&6&(-,-,14)&(0,0,330)&(0,0,0)\\
6&79/10&(-,-,18)&(0,0,460)&(0,0,0)\\
7&63/8+66/m&(9,11,203/10)&(115,180,530)&(100,160,0)\\
8&8m/(m-8)-1/100&(10,10,21)&(150,150,550)&(130,130,0).
\end{array}
$$
A dash means the estimate is not needed. Apply test II of [A, (4)] to improved $D_0,D_1$ and III to improved $U_0,U_1,D_2$. The ordinary two-body theorem covers zero losses. Check all rational signs in [P], including the signs before squaring, **at each integer $m$ in the interval**. No claim is made about these parameter choices beyond the interval. Use $d_2>12$ for the initial lower-bound test.

# Splitting by the largest eigenvalue

Order the eigenvalues of $D=D_2$ as $\lambda_1\ge\lambda_2\ge\cdots$. Set
$$
 C=16-240/m,\quad d(h)=C-h/m^2,\quad \xi=m^2(C-\lambda_1).
$$
Use the final cap $d=d(h)$ on $D$. For $r=8$ choose the case $h\le\xi\le H$ (or $\xi\ge h$ if $H$ is absent), including endpoints. The initial cap gives $\xi\ge550$. In a case with an upper endpoint $H$ we have $\lambda_1\ge z=d(H)$.
$$
\begin{array}{c|c|c|r|r|c}
 r&m&\text{case}&h&H&x\\\hline
 4,5&70\ldots100&\text{plain}&330&-&5\\
 6&70\ldots100&\text{plain}&460&-&5\\
 7&70\ldots100&\text{plain}&530&-&5\\
 8&70\ldots100&A&550&700&1.4\\
 8&70\ldots100&B&700&840&2.1\\
 8&70\ldots100&C&840&970&2.7\\
 8&70\ldots82&D&970&1110&3.4\\
 8&70\ldots82&E&1110&1300&4\\
 8&70\ldots82&F&1300&1600&4.8\\
 8&70\ldots82&G&1600&-&5\\
 8&83\ldots100&H&970&1250&2.4\\
 8&83\ldots100&I&1250&1700&3.2\\
 8&83\ldots100&J&1700&2200&3.9\\
 8&83\ldots100&K&2200&-&5
\end{array}
$$
All decimals are exact. We need
$$
 \sum_i(\lambda_i-x)_+\le d-x,\qquad
 \lambda_2<x<z\le\lambda_1\quad\text{when $H$ is given}. \tag{4}
$$
First check the excess bound at cutoff five at every listed case and dimension. In [T, Excess at degree 32], using fresh symbols for this count test, take $a_{17}=B_{17}=0$ and descend for $i=16,\ldots,2$ with
$$
 h_i=1-\frac{2(i+1)}{i(m-15+i)},\quad a_i=1+h_i a_{i+1},\quad
 B_i=2(16-i)/i+h_i B_{i+1}.
$$
For each $m$ check $12<d\le C$, $0<h_i<1$ and positive coefficients in powers of $s-2$ of
$$
 s[d+5(s-1)-1-a_2]-[s(B_2+30)-30]\left[\frac1{4(d-1)}+\frac{s-1}{16}\right].
$$
This excludes a violation with $s\ge2$ eigenvalues above five by [T]; one eigenvalue is covered by $d$. Including the overlap and cap tests, this takes 50 signs per system at $r=4,5,6$ and 82 per system at $r=7,8$ for each $m$.

This suffices for the plain cases, G and K. For the other cases take $g$ in (1) to be a unit eigenvector at $\lambda_1$. We can use
$$
 b_{16}=z,\qquad R=\frac1{4(z-1)},\qquad
 A=\frac{m(C-1+\eta_2^2)}{z},\qquad \eta_2=1-21/m. \tag{5}
$$
Indeed [B, One eigenvector] gives $w_i^2\le R$. Test $D$ on the unit equal two-form $\omega/\sqrt m$ in these canonical coordinates. Retaining the eigenvector gives a lower bound $\lambda_1 S^2/m$ on the expectation. The squared lowering factors on the half-degree 16 space are $(16-l)(m-15-l)/m$ at primitive level $l$. They start at $C,C-1$ and decrease. As the absolute paired overlap of $Z=*A_2$ is at most $\eta_2$ by [A], the expectation is at most $C-1+\eta_2^2$. This proves $S^2\le A$.

## Checking the orbital bounds

First use $M=10^{12}$. In (1) replace both roots by upper bounds $(1+\lfloor M\sqrt v\rfloor)/M$ for a root of $v$, then round the resulting $p_j$ down to the grid $1/M$. In (2) and the definition of $B_j$ round each root up by the same convention and round each resulting $B_j$ up to that grid. These are upper bounds by nonnegativity; $b_j,p_j,c_j$ themselves are kept as exact rationals after the indicated choice of $p_j$.

Independently, at each $j\ge2$ take $p_j$ on a grid of step $2^{-36}$. Bisect $[0,1]$ for the last grid point $p$ satisfying either
$$
 (m-j)p\le b_j-1,\qquad\text{or}\qquad
 4j^2p\le(j-1)A,\quad (b_j-1+jp)^2\ge (j-1)Ap .
$$
The second test says that the last parabola used for $x$ in (1) is increasing up to $\sqrt{(j-1)p}$ and is at most $b_j$ there. Hence $x\ge\sqrt{(j-1)p}$, as required. Even just passing the test suffices. Now put $D_j=C_j c_j^2$ and square the sum of upper roots of
$$
 t_j^2,\qquad D_j R t_{j-1}^2,\qquad D_j D_{j-1}R^2(1+\rho_j B_{j-1}^2)
$$
to bound $B_j^2$ recursively, using $M=2^{36}$.

The two maxima over each indicated range, rounded upward to eight places, agree in each row. We display that common rounding. Both maxima are at the least $m$ in the range.
$$
\begin{array}{c|r|r|r|c}
 \text{case}&H&m\text{ at maximum}&\text{upper bound on } B_{16}^2&x\\\hline
 A&700&70&1.29449713&1.4\\
 B&840&70&2.02887036&2.1\\
 C&970&70&2.67054285&2.7\\
 D&1110&70&3.33021265&3.4\\
 E&1300&70&3.96340735&4\\
 F&1600&70&4.76148481&4.8\\
 H&1250&83&2.18971245&2.4\\
 I&1700&83&3.03818293&3.2\\
 J&2200&83&3.80321029&3.9
\end{array}
$$
This gives $\lambda_2<x<z$. Thus only the leading eigenvalue contributes above $x$, and $\lambda_1\le d$ gives (4).

# Using the spectral gap

Apply [G, (3)] as follows. In the middle cut $j=(8,8,m-16)$ consider cases A to F and H to J. Set $U_i=R_2(A_i)$ for $i=0,1$ and use the order-two maps for omitted position 2 from [W]:
$$
 Wg=gA_2,\qquad N_i g=*((\iota_g A_i) A_{1-i})/\sqrt F .
$$
They are linear, with $W^*W=D$ and $W^*N_i=U_i$. The first follows by complementation. For the second, pair $N_i g$ against $Wh$ and use $A_{1-i} A_2=\sqrt F\, *A_i$ by norming. This gives $\langle\iota_g A_i,\iota_h A_i\rangle=\langle h,U_i g\rangle$.

The real Hilbert–Schmidt Gram of $N_0,N_1,W$ has last column $(120,120,496)^t$. Write its leading block as $G/F$. We use the affine upper bound on this block from [W],
$$
 B=\big(G-(F-f)\nu\nu^t/496\big)/f,\qquad \nu=(120,120)^t .
$$
Indeed projection off $W$ gives $G/F\succeq\nu\nu^t/496$, so $B-G/F\succeq0$ since $F\ge f$. In the notation of [W], $G_{ii}=S_2(1-i,i)$ and $G_{01}=\sum_{k=2}^{16}(-1)^k\binom{k}{2}T_k(0,1)$.

Set $a=\binom82/\binom{16}2=7/30$, $X_i=N_i-aW$, $Q_i=U_i-aD$. Note $Q_i=W^* X_i$. Then
$$
 J_{ij}=B_{ij}-240a+496a^2
 +\frac{1}{xz}\operatorname{Re}\operatorname{Tr}\big[Q_i(D-(x+z)I)Q_j\big],
 \qquad J\succeq0. \tag{6}
$$
In fact $\Phi(T)=(I-T/x)(I-T/z)$ is positive semidefinite at $T=WW^*$. Indeed the nonzero eigenvalues of $WW^*$ are those of $D$ off zero, which by (4) avoid $(x,z)$, and $\Phi(0)=1$. Consequently
$$
 \big[\operatorname{Re}\operatorname{Tr} X_i^*\Phi(WW^*)X_j\big]_{ij}\succeq0.
$$
Expand using $W^*X_i=Q_i=Q_i^*$, and add $B-G/F$ to get (6). No commutation of the different reductions is used. In particular the expression can be formed from the existing second and third order coordinates.

# The certificate systems

Take the rows of [P, Six systems at each integer half-dimension], that is, the five steps of [T, Positive combinations: Unbounded interval], with the following specifications:

* Use the scalar $1$ after the alternating odd-index rows in every case.
* Always use the **final** $d_2=d$ in the order-two matrix, the joint Gram compression and the cubic group. Use the other $d_i,u_i$ as above, but the ordinary move coefficients throughout. Include both one-pair moves between the first two positions as well as the two into the last position.
* In cases A to F and H to J insert (6) immediately after the compressed four-by-four joint Gram for omitted position 2. There is no insertion for the plain cases or G or K.
* At $v=240/[m(m-1)]$ end with
$$
 (d-v)^2(d-x)-\operatorname{Tr}[(D-vI)^2(D-xI)] .
$$
This is nonnegative by (4), since $0<v<x$ and the squared factor on terms above $x$ is at most $(d-v)^2$.

**Data.** Read compressed JSON lines with the indicated $m$ increasing within each group. Use the splitting table above, first the four plain groups ($r=4,5,6,7$ separately), then A through K in alphabetical order. Together these form **orbital32.json.gz**. Each record is
$$
 [r,\text{case},m,L_0,I,Y].
$$
Here $L_0$ is a positive integer and $I$ a list of distinct zero-based indices containing $0,\ldots,4$. Set $w_i=Y_i$ on $I$, $w_i=L_0 Y_i$ elsewhere. This packing just saves a common factor. The length of $I$ comes from a compressed search basis, not the number of coordinates to verify.

Take the $w_i$ in row order. The first five multiply equations and are unrestricted. Read each remaining block by rows of the lower triangle and reflect, pairing by trace (off-diagonal entries count twice). Check positive definiteness by integer elimination, including strict positivity on every scalar. Check that the weighted sum vanishes in **every** coordinate at this $m$, including the constant. The following counts are per case and half-dimension.
$$
 \begin{array}{cl|rrrr}
 r&\text{case}&|Y|&|I|&\text{blocks}&\text{coordinates}\\\hline
 4&\text{plain}&241&79&102&92\\
 5&\text{plain}&255&84&114&97\\
 6&\text{plain}&263&87&120&100\\
 7&\text{plain}&271&89&126&102\\
 8&\text{A–F, H–J (each)}&281&91&132&104\\
 8&\text{G, K (each)}&278&91&131&104
 \end{array}
$$
In total there are 341 records, 92814 integer multipliers, 42935 positive definite blocks and 34689 zero coordinates. The search used numerical semidefinite optimization followed by rational correction. No optimizer output or between-node estimate is taken as evidence of a sign.

All rows after the equations are positive semidefinite on their indicated cases and each has a positive definite multiplier. The row $1$ contributes strictly positively, contradicting the identity. This excludes a nonpaired maximizing triple at any selected cut. A largest ratio above one would require such a triple, so the largest ratio equals one. As the paired trial works at every cut, all five cuts now qualify for the same argument, including ties. Thus every maximizing state is paired by the last-position formulation. This proves both directions of the equality assertion.

# Reproduction and controls

Keep the archive compressed and earlier files for imports. Use Python 3.10+ with assertions enabled, python-flint and preferably gmpy2. In the repository root run:

~~~sh
python3 -B verifyorbital32.py
python3 -B replayorbital32.py
python3 -B checkorbital32.py
python3 -B checkorbitalforms32.py
~~~

The first program uses **orbitalbound32.py**, then verifies the complete systems in raw traces after clearing a denominator checked positive at all 31 integers. The second uses **replayorbitalbound32.py**, transfer weights, complementary cubics, polarization and elimination from the opposite corner. They use the row generators from [G].

The third program tests the paired state both with ordinary caps and with the nonpairing or case caps, checking 41150 entries. The ordinary trial makes the last row zero and the reduced caps make it negative. It also checks the unsquared cap conditions and the count tests at five. The 717 rejections include switched cases, modified endpoints and cutoffs, corrupted entries in (6), broken packing and simultaneous sign reversal preserving cancellation.

The fourth program checks 186 examples of (6) for complex matrices, including a kernel and noncommuting factors. It verifies that a squared singular value 9 in the gap can give a negative test in all 186 cases. It checks the seven endpoints per dimension (217 total) and 434 perturbations. As in [M], superpose a paired state on $m-1$ pairs and a determinant with 32 singles, with squared amplitudes $p,1-p$. They have no two-body cross terms. Choose
$$
 p=\frac{d(h)}{16-240/(m-1)}
$$
or change this by $\pm10^{-12}$. The determinant reduction kills the whole-pair directions, so the leading eigenvalue is $p(16-240/(m-1))$ with all others at most $240p/[(m-1)(m-2)]+1-p$. These are examples for the spectral split, with no assertion that they maximize any cut.

The same program tests the projected recurrence on ten complex inputs of degrees four and six in twelve orbitals. We perturb a power of a two-form with rational weights and phases on every determinant, including those entirely made of singles. The second direction has all 66 coordinates nonzero. We also enumerate insertions of one or two whole pairs to check every coefficient of the first two outputs, allowing exact cancellations. The checks include the two occupation tests, residual costs, projection on the creation term and the two-step expansion. Each example rejects an incorrect sign, a factor of two on creation and two conjugation errors.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [B] [One eigenvector and first step](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/close56.pdf).

* [P] [Previous interval from 440 orbitals, order-two bounds and six systems](https://github.com/DelicateNorman/pc-90157/blob/3a1f72fb0f6b99438e97f60d838c95401f20b562/point32.pdf).

* [M] [Second eigenvalue bound and cases from 390 orbitals](https://github.com/DelicateNorman/pc-90157/blob/f82e470879fd19c1ecc4141164635a97408b3d40/mode32.pdf).

* [W] [Order-two maps, real Grams and compression](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/window30.pdf).

* [G] [The spectral gap Gram and preceding result from 260 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4956d89151107b3c40f1b683c50f98f25b2610dc/chord32.pdf).

* [R] [Previous interval from 200 orbitals and projection on paired determinants](https://github.com/DelicateNorman/pc-90157/blob/7d83cba0f0e5f85ecd08691d6661c18f44f33e49/reserve32.pdf).
