---
title: "Projected removals and Yang pairing for 32 fermions from 200 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge100$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $100\le m\le130$ below, adding 30 even dimensions to [G], which covers $m\ge130$. With [T], the all-cut coverage for 32 particles is now $17\le m\le27$, $56\le m\le69$ and $m\ge100$. This leaves $28\le m\le55$ and $70\le m\le99$ for the all-cut statement at 32 particles. The general problem [Q] is open.

Our main step is a recurrence for **projected** whole-pair removals. Removing by the top two-body mode almost determines the state that remains. To control a second mode we can discard the component along this output. We do so at each degree in a descending sequence of forms, and use a separate two-mode sum bound for the part with single occupations.

# A recurrence on paired determinants

Choose canonical coordinates for a unit two-form $g$:
$$
 g=\sum_i w_i P_i,\qquad P_i=e_{2i-1}\wedge e_{2i},\qquad
 w_i\ge0,\qquad \sum_i w_i^2=1 .
$$
We call a determinant pure here if every canonical pair is either empty or doubly occupied. A whole-pair direction is in the span of the $P_i$. Use $L_h$ for adjoint multiplication (antilinear in $h$). Write $\Pi_v$ for orthogonal projection **off** the span of $v$. For $0\le k\le16$ let
$$
 C_k=k(m+1-k)/m,\qquad c_k=m/(m+1-k),\qquad f_k=\frac{m^2}{(m-k)(m+1-k)} .
$$
Yang's two-body bound gives $\|L_h\|^2\le C_k$ on degree $2k$ for any unit $h$ of degree two [Q].


## Residual for successive removals

Suppose a unit $2k$-form $Y_k$ is supported on pure determinants and $\ell_k=\|L_gY_k\|^2\ge C_k-\varepsilon_k>0$. Write
$$
 V=L_gY_k,\qquad Y_{k-1}=V/\sqrt{\ell_k},\qquad
 R^{(k)}_{iT}=(Y_k)_{T\cup\{i\}}-c_k w_i V_T
$$
for $|T|=k-1$, $i\notin T$, using sets of pairs. Then
$$
 \sum_{T,i\notin T}|R^{(k)}_{iT}|^2\le f_k \varepsilon_k,\qquad
 \ell_{k-1}\ge C_{k-1}-\varepsilon_{k-1},\qquad
 \varepsilon_{k-1}=\frac{m-k+2}{m-k}\varepsilon_k. \tag{1}
$$
The second estimate is used for $k\ge2$. In particular $f_{k-1} \varepsilon_{k-1}=f_k \varepsilon_k$.

To see this put $Z_1=\sum_T |V_T|^2\sum_{i\in T} w_i^2$. As in [G], with the degree variable, adjointness, the pair commutator and Cauchy on at most $m-k+2$ possible restored pairs give
$$
 \ell_k^2\le\|g\wedge V\|^2
 =\ell_k+\|L_g V\|^2-2 Z_1\le \ell_k+(m-k) Z_1 .
$$
In particular $\ell_{k-1}\ge(\ell_k-1)(1+2/(m-k))$, giving (1). The squared residual is
$$
 k-2c_k\ell_k+c_k^2(\ell_k-Z_1)
 \le \left(c_k+\frac{c_k^2\ell_k}{m-k}\right)(C_k-\ell_k)\le f_k \varepsilon_k .
$$
At $k=1$ it is simply $1-\ell_1$.


## Controlling the orthogonal component

Suppose $\max_i w_i^2\le r_*$ and (1) holds down to degree two, with $C_j-\varepsilon_j>C_{j-1}$ for $1\le j<k$ and $C_k-\varepsilon_k>0$. Put $t_j=\sqrt{f_j \varepsilon_j}$, $B_1=0$ and for $2\le j\le k$ put
$$
 B_j=t_j+c_j\sqrt{C_j}
 \left[\sqrt{r_*}\, t_{j-1}
       +c_{j-1}\sqrt{C_{j-1}}\,r_* \sqrt{1+B_{j-1}^2}\right].
 \tag{2}
$$
For every whole-pair $h$,
$$
 \|\Pi_{Y_{j-1}}L_h Y_j\|\le B_j\|h\|. \tag{3}
$$
The conclusion for $j=1$ holds because the output is scalar. At each step it suffices to consider unit $h=\sum h_i P_i$ perpendicular to $g$, since the component along $g$ is annihilated by the projection.

At step $j$ write $V=Y_{j-1}$, $W=Y_{j-2}$. Substitution of the residual twice gives, for $|T|=j-1$,
$$
 \begin{aligned}
 (L_hY_j)_T
 &= \sum_{i\notin T}\bar h_i R^{(j)}_{iT}
    - c_j\sqrt{\ell_j}\sum_{i\in T}\bar h_i w_i V_T,\\
 \sum_{i\in T}\bar h_i w_i V_T
 &= \sum_{i\in T}\bar h_i w_i R^{(j-1)}_{i,T\setminus\{i\}}
    +c_{j-1}\sqrt{\ell_{j-1}}(a\wedge W)_T,\qquad
 a=\sum_i \bar h_i w_i^2 P_i .
 \end{aligned}
$$
The minus sign uses $h\perp g$; inserting a whole pair has positive sign. The two residual sums have norms bounded by $t_j$ and $\sqrt{r_*}\,t_{j-1}$ by Cauchy. In the second sum every residual entry is counted just once. We have $\|a\|\le r_*$.

Crucially, $a$ need **not** be perpendicular to $g$. Because removals commute,
$$
 \|L_a W\|^2=\|L_g L_a V\|^2/\ell_{j-1}
 \le (C_{j-2}/\ell_{j-1})\|L_a V\|^2\le\|L_a V\|^2 .
$$
The pair commutator discards a nonnegative one-body term in the first inequality below:
$$
 \begin{aligned}
 \|\Pi_V(a\wedge W)\|^2
 &\le\|a\|^2+\|L_a W\|^2-|\langle W,L_a V\rangle|^2\\
 &\le\|a\|^2+\|\Pi_W L_a V\|^2
 \le(1+B_{j-1}^2)\|a\|^2 .
 \end{aligned}
$$
Apply the triangle inequality after projection and use $\ell_i\le C_i$ to finish the induction.

# Selection and moves

Use [T, Comparing cuts at the same dimension] at a fixed $100\le m\le130$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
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
7&83/10&(9,11,21)&(115,180,560)&(100,160,0)\\
8&8+65/m&(10,10,22)&(150,150,600)&(130,130,0).
\end{array}
$$
A dash means the estimate is not needed. Apply test II of [A, (4)] to improved $D_0,D_1$ and III to improved $U_0,U_1,D_2$. The ordinary two-body theorem covers zero losses. Check all rational signs in [P], including the signs before squaring, **at each integer $m$ in the interval**. No claim is made about these parameter choices beyond the interval. Use $d_2>12$ for the initial lower-bound test.

# Splitting by the largest eigenvalue

Let $\lambda_1\ge\lambda_2\ge\cdots$ be the eigenvalues of $D=D_2$. Set
$$
 C=16-240/m,\qquad d(h)=C-h/m^2,\qquad \xi=m^2(C-\lambda_1).
$$
In each line we take the final cap $d=d(h)$ on $D$. In cases A through H we have also $\lambda_1\ge z=d(H)$.
$$
\begin{array}{c|c|r|r|c}
 r&\text{case}& h&H&x\\\hline
4,5,6&\text{plain}&330&-&5\\
7&\text{plain}&560&-&5\\
8&A&600&800&2\\
8&B&800&1000&2.4\\
8&C&1000&1200&2.8\\
8&D&1200&1400&3.2\\
8&E&1400&1600&3.7\\
8&F&1600&1800&4.2\\
8&G&1800&2000&5.1\\
8&H&2000&2500&5.1\\
8&I&2500&-&5
\end{array}
$$
The cases are $h\le\xi\le H$ when $H$ is present and $\xi\ge h$ otherwise. All decimals in the proof are exact. The initial cap at $r=8$ gives $\xi\ge600$, so these closed intervals suffice, including the shared endpoints. No restriction is imposed on the spectra in competing cuts.

We use
$$
 \sum_i(\lambda_i-x)_+\le d-x,\qquad
 \lambda_2\le x<z\le\lambda_1\quad\text{if $H$ is present}. \tag{4}
$$
First check the excess bound at cutoff five in every case. In [T, Excess at degree 32], using fresh symbols for this count test, take $a_{17}=B_{17}=0$ and descend for $i=16,\ldots,2$ with
$$
 h_i=1-\frac{2(i+1)}{i(m-15+i)},\quad a_i=1+h_i a_{i+1},\quad
 B_i=2(16-i)/i+h_i B_{i+1}.
$$
For each $m$ check $12<d\le C$, $0<h_i<1$ and positive coefficients in powers of $s-2$ of
$$
 s[d+5(s-1)-1-a_2]-[s(B_2+30)-30]\left[\frac1{4(d-1)}+\frac{s-1}{16}\right].
$$
This excludes a violation with $s\ge2$ eigenvalues above five by [T]; one eigenvalue is covered by $d$. Including the overlap and cap tests, this takes 50 signs per system at $r=4,5,6$ and 82 per system at $r=7,8$ for each $m$.

This suffices for the plain cases and I. In G and H we also have
$$
 \lambda_2\le 5+(d-z)\le5+500/m^2<5.1,
$$
by retaining the top two terms when $\lambda_2>5$. In A through F we bound the second eigenvalue next. In each of A through H only the first eigenvalue can exceed $x$, so the gap and cap imply the required excess bound.


# Bounding the second mode in A through F

Take the $g$ of the recurrence to be any unit eigenvector at $\lambda=\lambda_1$. Write $Z=Y+X$ with $Y$ supported on pure determinants and $X$ on all others, so $s=\|X\|^2$ is the mass with singles. Put
$$
 \delta=H/m^2,\quad z=C-\delta,\quad
 D'=15-210/(m-2),\qquad e=\delta-(C-D')s .
$$
In each sector with $2j$ singles, $j\ge1$, whole-pair removal leaves the singles fixed. Yang at half-degree $16-j$ with at most $m-2$ pair positions bounds the squared removal norm by $D'$ as in [G]. Therefore
$$
 \|L_gX\|^2\le D's,\quad
 0\le C(1-s)-\|L_gY\|^2\le e,\qquad
 0\le s\le\delta/(C-D')<1 .
$$
Here $C=C_{16}$. Apply (1)–(3) with $Y_{16}=Y/\sqrt{1-s}$, $\varepsilon_{16}=e/(1-s)$.

As in [G, Occupation of one canonical pair], set
$$
 r_*=\frac1{4(z-1)},\quad C'=16-\frac{240}{m-1},\quad b=1-\frac{30}{m-1},
 \quad p_*=\frac{C'-z+(2z-C')r_*}{b+(1-b)r_*}.
$$
Then $w_i^2\le r_*$ by [B], and $p_i=\|L_{P_i} Z\|^2\le p_*$. Indeed the eigenvector equation, and caps with this pair deleted at zero or full occupation, give
$$
 \lambda(1-2w_i^2)+w_i^2 p_i=\|L_{g-w_iP_i}Z\|^2
 \le(1-w_i^2)(C'-bp_i).
$$
Single occupations permit the larger cap. Since $r_*<1/2$ and $(1+b)z>C'$, solving and substituting $\lambda\ge z$ and $w_i^2\le r_*$ gives the asserted bound. For $V=L_gY$ we get
$$
 \sum_{T\ni i}|V_T|^2\le P=(15-210/(m-1))p_*
$$
by retaining that pair and removing another.


## Recombining the sectors

We need an auxiliary estimate on **arbitrary** unit 32-forms at these dimensions. The count test above with $d=C$ (zero loss) passes, so the sum of the largest two eigenvalues is at most $C+5$. Indeed, if both exceed five use the excess bound, and otherwise use the top cap. No nonpairing or maximality hypothesis is used for this zero-loss test.

Take any unit two-form $h\perp g$ and denote the norms of its whole-pair and remaining parts by $a,b_1$, respectively. By the variational bound for a sum of two Rayleigh quotients, applied to $X/\sqrt s$ if $s>0$,
$$
 \|L_hX\|^2\le (C+5)s-\|L_gX\|^2\le 5s+\delta .
$$
This also holds at $s=0$. Define nonnegative quantities
$$
 A=\sqrt{1-s}\,B_{16},\quad G=\sqrt{f_{16}e}+c_{16}\sqrt{r_*P},\quad
 N=\sqrt{\min(Cs,5s+\delta)},\quad S=\frac{z}{z-D's}.
$$

The pure output of $L_hY$, projected off $V$, has norm at most $Aa$ by (3). Its other output has norm at most $G b_1$. In fact on pure determinants a removal across two different pairs leaves two singles identifying both the removed orbitals and the original determinant. Thus for a unit direction of this type it suffices to bound the square root of the largest joint occupation of two distinct pairs $i,j$ in $Y$. As in [G], substitute $Y_{T\cup\{i\}}=\sqrt{1-s}\,R^{(16)}_{iT}+c_{16}w_i V_T$ on $T$ containing $j$ but not $i$. The two summands have norms bounded by $\sqrt{f_{16}e}$ and $c_{16}\sqrt{r_*P}$, respectively.

For $L_hX$ its entire norm is at most $N$. Its pure output has norm at most $\sqrt{s}\, b_1$: it must remove the two singles of an input with exactly two singles. Cauchy on each output counts each eligible input only once.


Now $L_h Z$ is orthogonal to $L_g Z=V+L_gX$ by the eigenvector equation. Hence the squared component of $L_hZ$ along $V$ is at most
$$
 \frac{\|L_gX\|^2}{\|V\|^2}(G b_1+N)^2\le(S-1)(G b_1+N)^2
$$
by testing the other output against $L_gX$ and using $\|V\|^2=\lambda-\|L_gX\|^2$. We check $z>D's$ throughout. Expand the norm squared after projecting off $V$. The contribution from $X$ is at most $N^2$, and the two cross terms are at most $2Aa\sqrt{s}\,b_1$ and $2G b_1N$. Restoring the discarded component proves
$$
 \|L_h Z\|^2\le A^2a^2+2A\sqrt{s}\,a b_1+S(G b_1+N)^2. \tag{5}
$$
This step accounts for the fact that orthogonality holds on the total output, not necessarily on either sector alone.


## Exact verification of (5)

For the first calculation use $2b_1\le1+b_1^2$, $a^2+b_1^2=1$. The right side of (5) is then at most the largest eigenvalue of
$$
 S N(N+G) I+
 \begin{pmatrix}
 A^2 & A\sqrt{s}\\
 A\sqrt{s} & S G(N+G)
 \end{pmatrix}.
$$
Divide $[0,\delta/(C-D')]$ into 128 equal pieces at every $m,H$. Use the left endpoint for $A,G$, the right endpoint for $N,S,\sqrt{s}$. Indeed $e/(1-s)$ decreases since $\delta<C-D'$, and all uses in (2) are monotone. Check the indicated deficit inequalities through degree two. Bound each root $\sqrt v$ by $(1+\lfloor R\sqrt v\rfloor)/R$ with $R=10^9$, and round each computed $B_j$ up to the grid $1/R$. Use the exact right endpoint $s$ for the squared off-diagonal factor. Nonnegative entries give monotonicity of the largest eigenvalue. Both leading minors of $xI$ minus the resulting matrix are positive. The least determinant times $R$ rounded down is given below.

The second check uses (5) directly. Drop $(1-b)r_*$ from the denominator of $p_*$, use 96 pieces for $s$, and compute $B_j^2$ by summing upper roots of
$$
 w,\quad j c_j w r_*,\quad
 j c_j(j-1)c_{j-1} r_*^2 (1+B_{j-1}^2)
$$
and squaring, where $w=f_{16}\varepsilon_{16}=f_j \varepsilon_j$ by (1). This is (2) since $c_j^2 C_j=j c_j$. The explicit deficits $w/f_j$ obey $C_j-w/f_j>C_{j-1}$ for $1\le j\le15$. Use the root convention with $R=2^{42}$. Parametrize
$$
 a=(1-t^2)/(1+t^2),\qquad b_1=2t/(1+t^2),\qquad 0\le t\le1.
$$
Divide this parameter into 96 equal parts as well. On each part take $a$ at its left endpoint and $b_1$ at its right. The last column is the largest upper bound on (5), rounded up to eight decimal places. The extrema in both checks occur at $m=100$.
$$
\begin{array}{c|c|r|r}
 H&x&\text{scaled minimum determinant}&\text{second check}\\\hline
 800&2&98632806&1.86569441\\
 1000&2.4&123006896&2.26071658\\
 1200&2.8&134625122&2.66997782\\
 1400&3.2&124873134&3.09721330\\
 1600&3.7&211930089&3.54592270\\
 1800&4.2&280978704&4.01943808
\end{array}
$$
Thus $\lambda_2<x$ for A through F, completing (4).


# Using the spectral gap

Apply [G, (3)] as follows. In the middle cut $j=(8,8,m-16)$ consider cases A through H. Set $U_i=R_2(A_i)$ for $i=0,1$ and use the order-two maps for omitted position 2 from [W]:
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

# The thirteen systems

Take the rows of [P, Six systems at each integer half-dimension], that is, the five steps of [T, Positive combinations: Unbounded interval], with the following specifications:

* Use the scalar $1$ after the alternating odd-index rows in every case.
* Always use the **final** $d_2=d$ in the order-two matrix, the joint Gram compression and the cubic group. Use the other $d_i,u_i$ as above, but the ordinary move coefficients throughout. Include both one-pair moves between the first two positions as well as the two into the last position.
* In cases A through H insert (6) immediately after the compressed four-by-four joint Gram for omitted position 2. There is no insertion for the plain cases or I.
* At $v=240/[m(m-1)]$ end with
$$
 (d-v)^2(d-x)-\operatorname{Tr}[(D-vI)^2(D-xI)] .
$$
This is nonnegative by (4), since $0<v<x$ and the squared factor on terms above $x$ is at most $(d-v)^2$.

**Data.** Read compressed JSON lines in the table order below with $m=100,\ldots,130$ increasing within each group. The four plain groups followed by A through I form **reserve32.json.gz**. Each record is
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
 8&\text{A to H (each)}&281&91&132&104\\
 8&I&278&91&131&104
 \end{array}
$$
In total there are 403 records, 110236 integer multipliers, 51119 positive definite blocks and 41137 zero coordinates. The search used numerical semidefinite optimization followed by rational correction. No optimizer output or between-node estimate is taken as evidence of a sign.

All rows after the equations are positive semidefinite on their indicated cases and each has a positive definite multiplier. The row $1$ contributes strictly positively, contradicting the identity. This excludes a nonpaired maximizing triple at any selected cut. A largest ratio above one would require such a triple, so the largest ratio equals one. As the paired trial works at every cut, all five cuts now qualify for the same argument, including ties. Thus every maximizing state is paired by the last-position formulation. This proves both directions of the equality assertion.

# Reproduction and controls

Keep the archive compressed and earlier files for imports. Use Python 3.10+ with assertions enabled, python-flint and preferably gmpy2. In the repository root run:

~~~sh
python3 -B verifyreserve32.py
python3 -B replayreserve32.py
python3 -B checkreserve32.py
python3 -B checkreserveforms32.py
~~~

The first program uses **reservebound32.py**, then verifies the complete systems in raw traces after clearing a denominator checked positive at all 31 integers. The second uses **replayreservebound32.py**, transfer weights, complementary cubics, polarization and elimination from the opposite corner. They use the row generators from [G].

The third program tests the paired state both with ordinary caps and with the nonpairing or case caps, checking 35560 entries. The ordinary trial makes the last row zero and the reduced caps make it negative. It also checks the unsquared cap conditions and the count tests at five. The 622 rejections include switched cases, modified endpoints and cutoffs, corrupted entries in (6), broken packing and simultaneous sign reversal preserving cancellation.

The fourth program checks 248 examples of (6) for complex matrices, including a kernel and noncommuting factors. It verifies that a squared singular value 9 in the gap can give a negative test in all 248 cases. It checks the nine endpoints per dimension (279 total) and 558 perturbations. As in [M], superpose a paired state on $m-1$ pairs and a determinant with 32 singles, with squared amplitudes $p,1-p$. They have no two-body cross terms. Choose
$$
 p=\frac{d(h)}{16-240/(m-1)}
$$
or change this by $\pm10^{-12}$. The determinant reduction kills the whole-pair directions, so the leading eigenvalue is $p(16-240/(m-1))$ with all others at most $240p/[(m-1)(m-2)]+1-p$. These are examples for the spectral split, with no assertion that they maximize any cut.

It also checks the unrestricted count test in all 3038 cases and tests the projected recurrence on 18 explicit complex pure-sector inputs on nine pairs in degrees 4, 6 and 8. It uses a small rational rotation of equal pair weights. These controls include the two successive residuals, their combined expansion, the projection of the creation term and a test with conjugation reversed.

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
