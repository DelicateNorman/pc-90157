---
title: "Yang pairing for 32 fermions from 260 orbitals: a spectral gap in the joint Gram"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge130$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $130\le m\le195$ here, adding 65 even dimensions to [M], which covers $m\ge195$. Together with [T] this gives all even cuts at 32 particles for $17\le m\le27$, $56\le m\le69$ and $m\ge130$. The gaps are $28\le m\le55$ and $70\le m\le129$. The general conjecture [Q] remains open.

The new ingredient is a matrix inequality from an excluded interval in the two-body spectrum. We locate the top eigenvalue in one of seven intervals at the middle cut. In six of these intervals we can bound every other eigenvalue strictly below the interval. A quadratic polynomial of a multiplication map then yields a two-by-two Gram inequality, including when the map has a kernel.

# Selection and moves

Use [T, Comparing cuts at the same dimension] at a fixed $130\le m\le195$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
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
4,5,6&11/2&(-,-,14)&(0,0,330)&(0,0,0)\\
7&8&(9,11,21)&(115,180,560)&(100,160,0)\\
8&208/25&(10,10,22)&(150,150,600)&(130,130,0).
\end{array}
$$
A dash means the estimate is not needed. Apply test II of [A, (4)] to improved $D_0,D_1$ and III to improved $U_0,U_1,D_2$. The ordinary two-body theorem covers zero losses. Check all rational signs in [P], including the signs before squaring, **at each integer $m$ in the interval**. No claim is made about these parameter choices beyond the interval. Use $d_2>13$ for the initial lower-bound test.

# Splitting by the largest eigenvalue

Let $\lambda_1\ge\lambda_2\ge\cdots$ be the eigenvalues of $D=D_2$. Set
$$
 C=16-240/m,\qquad d(h)=C-h/m^2,\qquad \xi=m^2(C-\lambda_1).
$$
In each line we take the final cap $d=d(h)$ on $D$. In cases A through F we have also $\lambda_1\ge z=d(H)$.
$$
\begin{array}{c|c|r|r|c}
 r&\text{case}& h&H&x\\\hline
4,5,6&\text{plain}&330&-&5\\
7&\text{plain}&560&-&5\\
8&A&600&800&2.6\\
8&B&800&1150&3\\
8&C&1150&1500&3.6\\
8&D&1500&1800&4.2\\
8&E&1800&2000&4.5\\
8&F&2000&2500&5.1\\
8&G&2500&-&5
\end{array}
$$
The cases are $h\le\xi\le H$ when $H$ is present and $\xi\ge h$ otherwise. All decimals in the proof are exact. The initial cap at $r=8$ gives $\xi\ge600$, so these closed intervals suffice, including the shared endpoints. No restriction is imposed on the spectra in competing cuts.

We use
$$
 \sum_i(\lambda_i-x)_+\le d-x,\qquad
 \lambda_2\le x<z\le\lambda_1\quad\text{if $H$ is present}. \tag{1}
$$
First check the excess bound at cutoff five in every case. In [T, Excess at degree 32], take $a_{17}=B_{17}=0$ and descend for $i=16,\ldots,2$ with
$$
 h_i=1-\frac{2(i+1)}{i(m-15+i)},\quad a_i=1+h_i a_{i+1},\quad
 B_i=2(16-i)/i+h_i B_{i+1}.
$$
For each $m$ check $13<d<C$, $0<h_i<1$ and positive coefficients in powers of $s-2$ of
$$
 s[d+5(s-1)-1-a_2]-[s(B_2+30)-30]\left[\frac1{4(d-1)}+\frac{s-1}{16}\right].
$$
This excludes a violation with $s\ge2$ eigenvalues above five by [T]; one eigenvalue is covered by $d$. Including the overlap and cap tests, this takes 50 signs per system at $r=4,5,6$ and 82 per system at $r=7,8$ for each $m$.

This suffices for the plain cases and G. In F we also have
$$
 \lambda_2\le 5+(d-z)=5+500/m^2<5.1,
$$
by retaining the top two terms when $\lambda_2>5$. In A through E we bound the second eigenvalue next. In each of A through F only the first eigenvalue can exceed $x$, so the gap and cap imply the required excess bound.

# A dimension-dependent second-mode estimate

Here are the details for A through E. We extend the calculation of [M, Second eigenvalue near the two-body bound] with a variable deficit and a tighter occupation bound. We do **not** apply its numerical conclusion outside its stated range. Only the premise $\lambda_1\ge z=C-\delta$ with $\delta=H/m^2$ is needed in this section.

Use the canonical pair basis of a top unit mode $g=\sum w_iP_i$, $P_i=e_{2i-1}\wedge e_{2i}$, $w_i\ge0$, $\sum w_i^2=1$ [Q]. Write $L_g=\iota_g$. Call a determinant pure here if every pair is empty or full, and decompose $Z=Y+X$ into its pure part and the rest. Put
$$
 s=\|X\|^2,\quad V=L_gY,\quad L=\|V\|^2,\quad D'=15-210/(m-2),\quad
 u=15/m,\quad c=1/(1-u).
$$
A whole-pair removal preserves the singly occupied orbitals. By the two-particle Yang theorem, every sector with singles has squared norm bound $D'$ for this removal: with $2j$ singles there are $16-j$ full pairs in $m-2j$ pair positions, $j\ge1$, and enlarging to $m-2$ positions permits the bound for 15 full pairs. Thus
$$
 0\le C(1-s)-L\le\delta-(C-D')s,\qquad 0\le s\le\delta/(C-D')<1. \tag{2}
$$

## Occupation of one canonical pair

Let $p_i=\|L_{P_i} Z\|^2$, $r_i=w_i^2$, $\lambda=\lambda_1$. By [B, One eigenvector], $r_i\le r_*=1/[4(z-1)]$. Write $C'=16-240/(m-1)$, $b=1-30/(m-1)$. Deleting the $i$th pair as in [M] gives
$$
 \lambda(1-2r_i)+r_i p_i=\|L_{g-w_iP_i}Z\|^2\le(1-r_i)(C'-b p_i).
$$
Indeed the eigenvector equation gives the equality. The squared removal bound in the remaining $m-1$ positions is $C'-b$ with the chosen pair full and at most $C'$ otherwise, by fixing any singles.
Consequently,
$$
 p_i\le\frac{C'-\lambda+(2\lambda-C')r_i}{b+(1-b)r_i}
 \le p_*=\frac{C'-z+(2z-C')r_*}{b+(1-b)r_*}.
$$
For the second inequality first decrease $\lambda$ to $z$, using $r_i\le r_*<1/2$, then increase $r_i$ to $r_*$: the derivative has sign $(1+b)z-C'>0$. Use $P=(15-210/(m-1))p_*$. For sets of pairs $T$ labeling pure outputs,
$$
 \sum_{T\ni i}|V_T|^2\le P .
$$
Only terms of $Y$ with pair $i$ present can contribute, and we apply the 15-pair bound on $m-1$ positions to the rest. All stated scalar conditions are checked at the actual $m,H$.

## Residual and four blocks

For $|T|=15$ put $z_T=\sum_{i\in T}r_i$ and $Z_1=\sum_T z_T |V_T|^2$. The pair commutator and Cauchy on the $m-14$ choices of restored pair give
$$
 \frac{L^2}{1-s}\le\|g\wedge V\|^2=L+\|L_gV\|^2-2Z_1\le L+(m-16)Z_1 .
$$
Therefore the entries $B_{iT}=Y_{T\cup\{i\}}-cw_iV_T$ for $i\notin T$ satisfy
$$
 \begin{aligned}
 E&=\sum_T\sum_{i\notin T}|B_{iT}|^2=16(1-s)-2cL+c^2(L-Z_1)\\
  &\le \left(c+\frac{c^2 L}{(1-s)(m-16)}\right)(C(1-s)-L)\le t^2,\\
 t^2&=\left(c+\frac{c^2 C}{m-16}\right)(\delta-(C-D')s).
 \end{aligned}
$$
Use $cC=16$, $(C-1)/(m-16)=u$ and (2). Also $\sum_{i\notin T}w_i B_{iT}=c(z_T-u)V_T$, whence $\sum_T (z_T-u)^2|V_T|^2\le E/c^2$.

Use $t\ge0$. On $g^\perp$ split the input of $h\mapsto L_hZ$ into whole pairs and two-forms off those pairs; split the output into pure and other terms. As in [M], the four block norms are bounded entrywise by
$$
 M(s)=\begin{pmatrix}
 t+\sqrt{c^2 u P+c t\sqrt P}&\sqrt{s}\\
 \sqrt{\delta+(15-C)s}&\sqrt{Cs}+t+c\sqrt{r_*P}
 \end{pmatrix}.
$$
Here is a check of the bounds. For the first column take a unit $h=\sum_i h_iP_i$ orthogonal to $g$. Its pure output is
$$
 \sum_{i\notin T}\bar h_i B_{iT}-cV_T\sum_{i\in T}\bar h_i w_i .
$$
The first vector has norm at most $t$. With $a_T=\sum_{i\in T}|h_i|^2\le1$, we have $\sum_T |V_T|^2a_T\le P$. Thus the squared norm of the second is at most $c^2\sum_T |V_T|^2z_Ta_T\le c^2uP+ct\sqrt P$. On $X$ sum the squared removal norms over a whole-pair basis including $g,h$. The sum is at most $15s$ by counting; $g$ accounts for $\lambda-L\ge Cs-\delta$.

For the second column, a pure output requires removing exactly the two singles of an input of $X$. Use Cauchy with the coefficients of the mode, counting each such input once. The other outputs from $X$ cost at most $\sqrt{Cs}$ by Yang. For $Y$, the two singles left by such a removal identify the removed orbitals, hence also the input determinant. Its output norm is at most the largest square root of a joint occupation of two pairs $i\ne j$ in $Y$. This is at most $t+c\sqrt{r_*P}$ by substituting $Y_{T\cup\{i\}}=B_{iT}+cw_i V_T$ over $T$ containing $j$ but not $i$. The bounds combine by the triangle inequality even when the nonpure outputs interfere. Applying $M(s)$ to the two input norms proves $\lambda_2\le\|M(s)\|^2$.

## Exact norm tests

Divide $[0,\delta/(C-D')]$ into 160 equal intervals. In each use the left endpoint for $t$ and the right endpoint for all other occurrences of $s$. For a root $\sqrt v$ use $(1+\lfloor S\sqrt v\rfloor)/S$ at $S=10^9$. The resulting matrix $M_+$ dominates entrywise, hence also in norm by nonnegativity. Both leading minors of $xI-M_+^t M_+$ are strictly positive. The third column below gives the least determinant over all $m$ and subintervals, multiplied by $S$ and rounded down. This proves (1).

Independently, drop the positive term $(1-b)r_*$ from the denominator in $p_*$ to get a weaker upper bound. Use 256 subintervals and the same root convention with $S=2^{46}$. Evaluate the larger eigenvalue of the row Gram by its two-by-two formula with this root rounding. The last column gives the maximum upper bound rounded up to eight decimal places. All displayed extrema occur at $m=130$.
$$
\begin{array}{c|c|r|r}
 H&x&\text{scaled minimum}&\text{second check}\\\hline
 800&2.6&672488029&2.20759256\\
 1150&3&252760359&2.87725211\\
 1500&3.6&154114746&3.54013745\\
 1800&4.2&297764363&4.10352622\\
 2000&4.5&73473087&4.47720825
\end{array}
$$

# The new Gram inequality

In the middle cut $j=(8,8,m-16)$ consider cases A through F. Set $U_i=R_2(A_i)$ for $i=0,1$ and use the order-two maps for omitted position 2 from [W]:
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
 \qquad J\succeq0. \tag{3}
$$
In fact $\Phi(T)=(I-T/x)(I-T/z)$ is positive semidefinite at $T=WW^*$. Indeed the nonzero eigenvalues of $WW^*$ are those of $D$ off zero, which by (1) avoid $(x,z)$, and $\Phi(0)=1$. Consequently
$$
 \big[\operatorname{Re}\operatorname{Tr} X_i^*\Phi(WW^*)X_j\big]_{ij}\succeq0.
$$
Expand using $W^*X_i=Q_i=Q_i^*$, and add $B-G/F$ to get (3). No commutation of the different reductions is used. In particular the expression can be formed from the existing second and third order coordinates.

# The eleven systems

Take the rows of [P, Six systems at each integer half-dimension], that is, the five steps of [T, Positive combinations: Unbounded interval], with the following specifications:

* Use the scalar $1$ after the alternating odd-index rows in every case.
* Always use the **final** $d_2=d$ in the order-two matrix, the joint Gram compression and the cubic group. Use the other $d_i,u_i$ as above, but the ordinary move coefficients throughout. Include both one-pair moves between the first two positions as well as the two into the last position.
* In cases A through F insert (3) immediately after the compressed four-by-four joint Gram for omitted position 2. There is no insertion for the plain cases or G.
* At $v=240/[m(m-1)]$ end with
$$
 (d-v)^2(d-x)-\operatorname{Tr}[(D-vI)^2(D-xI)] .
$$
This is nonnegative by (1), since $0<v<x$ and the squared factor on terms above $x$ is at most $(d-v)^2$.

**Data.** Read compressed JSON lines in the table order below with $m=130,\ldots,195$ increasing within each group. The four plain groups followed by A and B form **chord32a.json.gz**; C through G form **chord32b.json.gz**. Each record is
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
 8&\text{A to F (each)}&281&91&132&104\\
 8&G&278&91&131&104
 \end{array}
$$
In total there are 726 records, 197604 integer multipliers, 91410 positive definite blocks and 73854 zero coordinates. The search used numerical semidefinite optimization followed by rational correction. No optimizer output or between-node estimate is taken as evidence of a sign.

All rows after the equations are positive semidefinite on their indicated cases and each has a positive definite multiplier. The row $1$ contributes strictly positively, contradicting the identity. This excludes a nonpaired maximizing triple at any selected cut. A largest ratio above one would require such a triple, so the largest ratio equals one. As the paired trial works at every cut, all five cuts now qualify for the same argument, including ties. Thus every maximizing state is paired by the last-position formulation. This proves both directions of the equality assertion.

# Reproduction and controls

Keep both archives compressed and earlier files for imports. Use Python 3.10+ with assertions enabled, python-flint and preferably gmpy2. In the repository root run:

~~~sh
python3 -B verifychord32.py
python3 -B replaychord32.py
python3 -B checkchord32.py
python3 -B checkchordforms32.py
~~~

The first program uses **chordbound32.py**, then verifies the complete systems in raw traces after clearing a denominator checked positive at all 66 integers. The second uses **replaychordbound32.py**, transfer weights, complementary cubics, polarization and elimination from the opposite corner. The optional new argument of the two row generators selects the losses at positions 0, 1 and 2 and the insertion in (3). Their previous defaults are unchanged.

The third program tests the paired state both with ordinary caps and with the nonpairing or case caps, checking 29940 entries. The ordinary trial makes the last row zero and the reduced caps make it negative. It also checks the unsquared cap conditions and the count tests at five. The 520 rejections include switched cases, modified endpoints and cutoffs, corrupted entries in (3), broken packing and simultaneous sign reversal preserving cancellation.

The fourth program checks 396 examples of (3) for complex matrices, including a kernel and noncommuting factors. It verifies that a squared singular value 9 in the gap can give a negative test in all 396 cases. It checks the seven endpoints per dimension (462 total) and 924 perturbations. As in [M], superpose a paired state on $m-1$ pairs and a determinant with 32 singles, with squared amplitudes $p,1-p$. They have no two-body cross terms. Choose
$$
 p=\frac{d(h)}{16-240/(m-1)}
$$
or change this by $\pm10^{-12}$. The determinant reduction kills the whole-pair directions, so the leading eigenvalue is $p(16-240/(m-1))$ with all others at most $240p/[(m-1)(m-2)]+1-p$. These are examples for the spectral split, with no assertion that they maximize any cut.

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
