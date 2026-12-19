---
title: "A second eigenvalue bound and Yang pairing from 390 orbitals for 32 fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge195$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $195\le m\le220$ below, adding 25 even dimensions to [P], which handles $m\ge220$. With [T] and [P] the all-cut result for 32 particles now covers $17\le m\le27$, $56\le m\le69$ and $m\ge195$. The gaps are $28\le m\le55$ and $70\le m\le194$. The general conjecture [Q] remains open.

The new argument uses the top two eigenvalues of the two-body reduction. Near Yang's two-body bound, a canonical basis for the first mode gives a small residual for removing a whole pair. This controls other whole-pair directions. The remaining directions can change the number of singly occupied pairs, so we keep both off-diagonal blocks of the removal map.

# Second eigenvalue near the two-body bound

**Lemma.** For $195\le m\le220$ let $Z$ be any complex unit $32$-form and $\lambda=\lambda_1\ge\lambda_2\ge\cdots$ the eigenvalues of $R_2(Z)$. Put
$$
 C=16-240/m,\qquad \delta=31/1000 .
$$
If $\lambda\ge C-\delta$, then $\lambda_2<8/5$. No hypothesis on the one-body purity is needed.

## Canonical basis and occupation bounds

Let $L_h$ be adjoint multiplication by the two-form $h$. Thus the squared norm of $L_hZ$ is the Rayleigh form for $R_2(Z)$. Choose a unit top eigenvector $g$ and use its canonical pair basis [Q]:
$$
 g=\sum_{i=1}^m w_i P_i,\qquad P_i=e_{2i-1}\wedge e_{2i},\qquad
 w_i\ge0,\quad \sum_i w_i^2=1 .
$$
We call a determinant pure here if every canonical pair is empty or doubly occupied. Put $Z=Y+X$ by orthogonal projection onto the pure determinants and their complement, and put $s=\|X\|^2$. A direction supported on the $P_i$ preserves the singly occupied orbitals under removal. With $2j$ singles fixed, one is removing pairs on the remaining $m-2j$ pairs at half-degree $16-j$, with mode norm at most one. By the two-particle Yang bound [Q],
$$
 \|L_gX\|^2\le D s,\qquad D=15-210/(m-2).
$$
Indeed for $j\ge1$ the cap is at most that for 15 pairs on $m-2$ pair positions: $a(1-(a-1)/b)$ increases in $b$ and, at $b=m-2$, in $0\le a\le15$. Consequently, with $V=L_g Y$ and $L=\|V\|^2$,
$$
 0\le C(1-s)-L\le\delta-(C-D)s,\qquad C-D\ge17/20. \tag{1}
$$

Write $p_i=\|L_{P_i}Z\|^2$, $r_i=w_i^2$. By [B, One eigenvector], $r_i\le1/[4(\lambda-1)]\le r_*=183/10000$. For clarity, the estimate there is
$$
 [\lambda^2-(2\lambda-1)p_i^2]r_i\le(\lambda+p_i)p_i(1-p_i)
$$
by pair deletion [S]. Subtracting $4(\lambda-1)$ times the right side from the bracket leaves
$[(2p_i-1)\lambda+p_i(p_i-2)]^2+p_i^2(1-p_i^2)\ge0$; the bracket is positive.

For $g'=g-w_i P_i$ the eigenvector equation gives
$$
 \lambda(1-2r_i)+r_i p_i=\|L_{g'}Z\|^2
 \le (1-r_i)(C'-b p_i),\quad
 C'=\frac{16(m-16)}{m-1},\quad b=1-\frac{30}{m-1}.
$$
Without the pair use the cap $C'$ on $m-1$ positions. With both orbitals occupied use the cap $15(m-15)/(m-1)=C'-b$. With a single occupation, fixing all singles as above leaves at most 15 whole pairs on at most $m-1$ positions, so the larger cap suffices. Hence
$$
 p_i\le\frac{C'-\lambda+(2\lambda-C')r_i}{b(1-r_i)+r_i}
 \le\frac{\delta+C r_*}{b},
$$
where the numerator is at most $C'(1-r_i)-(C-\delta)(1-2r_i)\le\delta+C r_i$ since $C'\le C$.

Index pure determinants by their sets of pairs. The part of $V$ with $i$ present comes only from determinants of $Y$ with $i$ occupied, by removing another pair. Again by the cap on 15 pairs,
$$
 \sum_{T\ni i}|V_T|^2\le (15-210/(m-1))p_i\le p_*=51/10. \tag{2}
$$

## A residual for whole pairs

Take $|T|=15$ and set $z_T=\sum_{i\in T}r_i$, $Z_1=\sum_T z_T|V_T|^2$. Write $u=15/m$ and $c=1/(1-u)$. Then
$$
 Z_1\ge \frac{L}{m-16}\left(\frac L{1-s}-1\right).
$$
Indeed $1-s>0$ by (1). By adjointness and Cauchy,
$$
 \frac{L^2}{1-s}\le\|g\wedge V\|^2=L+\|L_g V\|^2-2Z_1
 \le L+(m-16)Z_1 .
$$
The equality uses the pair commutator, or direct expansion in the canonical basis. An output of $L_gV$ has 14 pairs, so Cauchy on the $m-14$ choices of restored pair gives $\|L_gV\|^2\le(m-14)Z_1$.

For $i\notin T$ define $B_{iT}=Y_{T\cup\{i\}}-c w_i V_T$. All whole-pair insertion signs are positive. Since $\sum_{i\notin T} w_i Y_{T\cup\{i\}}=V_T$, we have
$$
 \begin{aligned}
 E=\sum_{T,i\notin T}|B_{iT}|^2
 &=16(1-s)-2cL+c^2(L-Z_1)\\
 &\le\left(c+\frac{c^2L}{(1-s)(m-16)}\right)[C(1-s)-L]\\
 &\le (119/100)(\delta-(17/20)s).
 \end{aligned} \tag{3}
$$
Here $cC=16$, $(C-1)/(m-16)=u$, and $L/(1-s)\le C$. The first inequality becomes equality at the indicated lower bound on $Z_1$. Also $\sum_{i\notin T} w_i B_{iT}=c(z_T-u)V_T$, so
$$
 \sum_T (z_T-u)^2|V_T|^2\le E/c^2. \tag{4}
$$

## Four blocks of the removal map

On $g^\perp$ split the input modes into the whole-pair directions orthogonal to $g$ and the span of all two-orbital determinants using different pairs. Split the output into pure and remaining determinants. We bound the four block norms in this order of columns and rows.

**First column.** Take $h=\sum h_iP_i$ unit, $h\perp g$. Put $a_T=\sum_{i\in T}|h_i|^2$. The pure output has entries
$$
 (L_hY)_T=\sum_{i\notin T}\bar h_i B_{iT}-c V_T\sum_{i\in T}\bar h_i w_i .
$$
The first vector has norm at most $\sqrt E$. For the second use $0\le a_T\le1$, (2) and (4):
$$
 \sum_T |V_T|^2\left|\sum_{i\in T}\bar h_i w_i\right|^2
 \le \sum_T |V_T|^2 z_T a_T
 \le u p_*+\sqrt{E p_*}/c .
$$
For the other output take $L_hX$. The sum of squared removal norms on $X$ over an orthonormal basis of the entire whole-pair space is at most $15s$, by counting occupied pairs on each determinant. Include $g,h$ in the basis. Since $\|L_gX\|^2=\lambda-L\ge Cs-\delta$, this leaves at most $\delta+(15-C)s$ for $h$.

**Second column.** Let $h$ be a unit form supported off whole pairs. A pure output can arise only by removing exactly the two singles of a determinant of $X$. Its norm is at most $\sqrt s$: for each output use Cauchy with the coefficients of $h$, then each eligible input occurs for only one output. The other part from $X$ has norm at most $\sqrt{Cs}$ by Yang.

On $Y$ such a removal leaves exactly two singles. These identify the removed orbitals as their partners, hence every output identifies the input and the removed two-orbital determinant. Thus the squared norm is bounded by the largest joint probability of two distinct pairs $i,j$ in $Y$. Its square root is at most
$$
 \left(\sum_{T\ni j,\ i\notin T}|Y_{T\cup\{i\}}|^2\right)^{1/2}
 \le \sqrt E+c\sqrt{r_*p_*}
$$
for a maximizing $i,j$, by the definition of $B_{iT}$ and (2). No orthogonality between this output and the other nonpure output is assumed.

Put $t=\sqrt{(119/100)(\delta-(17/20)s)}$, $c_*=13/12$. The preceding bounds and $u\le1/13$, $c\le c_*$ give the entrywise matrix of upper bounds
$$
 M(s)=\begin{pmatrix}
 t+\sqrt{c_*^2 p_*/13+c_*t\sqrt{p_*}} &\sqrt s\\
 \sqrt{\delta+(24/100)s} &\sqrt{15s}+t+c_*\sqrt{r_*p_*}
 \end{pmatrix}.
$$
Apply it to the two input norms and use the triangle inequality separately in each output. This works also for complex superpositions. Hence $\lambda_2\le\|M(s)\|^2$.

## Exact two-by-two check

Check the rational constants above for each $m$. In particular $c_*+c_*^2 C/(m-16)<119/100$, $15-C<24/100$ and $15-210/(m-1)$ times $(\delta+C r_*)/b$ is below $p_*$. By (1) we need only $0\le s<37/1000$. For each of the 37 intervals of width $1/1000$ use its left endpoint for $t$ and right endpoint for the other occurrences of $s$. Bound every square root from above by $(1+\lfloor 10^8\sqrt x\rfloor)/10^8$. Denote the matrix of upper bounds by $M_+$. Its entries are nonnegative, so $\|M(s)\|\le\|M_+\|$. The first leading minor and determinant of $(8/5)I-M_+^t M_+$ are positive; the minimum determinant times $10^8$, rounded down, is 14719025. This proves the lemma.

The second check uses each actual $m$ and 64 equal intervals on $[0,\delta/(C-D)]$. In the four blocks use $u,c,C,15-C$, $1/(4(C-\delta-1))$ in place of $r_*$, and (2) with the bound on $p_i$ just proved. Replace $t$ by the square root of
$$
 (c+c^2 C/(m-16))(\delta-(C-D)s).
$$
Round roots up on the grid $2^{-40}$ and use the explicit larger eigenvalue of the row Gram. Among the 1664 upper bounds the largest, rounded up to eight decimal places, is $1.40727296$ at $m=195$.

# Selection and moves

Use [T, Comparing cuts at the same dimension] at a fixed $195\le m\le220$. In half-degrees $j=(r,16-r,m-16)$ let $F_j$ be the largest squared modulus of the volume coefficient for a product of unit forms $A_0 A_1 A_2$ of degrees $2j_i$; the paired trial is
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

At order two use the overlap and cap parameters of [P, Caps for a nonpaired maximum]. Here $D_i=R_2(*A_i)$, $U_i=R_2(A_i)$, with caps
$$
 d_i=(j_i+1)(m-j_i)/m-\alpha_i/m^2,\quad
 u_i=j_i(m-j_i+1)/m-\beta_i/m^2 .
$$
For $r<8$ use $\alpha=(0,0,330)$, $\beta=0$, $\sigma=1-11/(2m)$, $\eta_2=1-14/m$. For $r=8$ use
$$
 \alpha=(150,150,600),\quad\beta=(130,130,0),\quad
 \sigma=1-8/m,\quad (\eta_0,\eta_1,\eta_2)=(1-10/m,1-10/m,1-21/m).
$$
Use test II of [A, (4)] for the improvements on $D_0,D_1$ and III for the improvements on $U_0,U_1,D_2$. The signs required in [P] are checked anew by translation by 195.

# Splitting at the first eigenvalue

For $D_2=R_2(Z)$ take the following final cap $d$ and cutoff $x$. Write $d'=C-600/m^2-3/200$.
$$
\begin{array}{c|c|c|c}
 r &\text{condition}& d & x\\\hline
 4,5,6,7 &\text{plain}& C-330/m^2 & 5\\
 8&\text{far: }\lambda\le d'&d'&5\\
 8&\text{near: }\lambda\ge d'& C-600/m^2&8/5
\end{array}
$$
At the boundary both arguments apply. This split concerns only the selected triple. In the far case we may lower $d_2$ to $d'$ by the premise itself.

In all three lines we have
$$
 \sum_i(\lambda_i-x)_+\le d-x. \tag{5}
$$
For the near case, $600/m^2+3/200<31/1000$ so the lemma applies and only the first eigenvalue can contribute. For the other two lines apply [T, Excess at degree 32] as in [P]. In detail, descend from $a_{17}=B_{17}=0$ for $i=16,\ldots,2$ using
$$
 h_i=1-\frac{2(i+1)}{i(m-15+i)},\quad a_i=1+h_i a_{i+1},\quad
 B_i=2(16-i)/i+h_i B_{i+1}.
$$
Check $14<d<C$, $0<h_i<1$ and positivity of each coefficient in powers of $s-2$ of
$$
 s[d+(s-1)x-1-a_2]-[s(B_2+30)-30]\left[\frac1{4(d-1)}+\frac{s-1}{4(x-1)}\right]
$$
at $x=5$. This excludes a violation with $s\ge2$ positive terms by the argument of [T]. Including the overlap and cap checks we test 49 signs per plain cut, 82 in the far case and 81 in the near case (also checking the test at five there). The reduced numerator and denominator of each positive difference have positive constant and nonnegative other coefficients at $m=195+z$.

Use the rows of [P, Six systems at each integer half-dimension] with these changes:

* Use the scalar $1$ in **all** cases after the alternating odd-index rows.
* Use $d_2=d$ throughout, including the order-two matrix, the joint Gram compression and the cubic groups. Use the other $d_i,u_i$ as above and keep the ordinary move ratios in both directions.
* With $v=240/[m(m-1)]$ end with
$$
 (d-v)^2(d-x)-\operatorname{Tr}[(D_2-vI)^2(D_2-xI)] .
$$
This is nonnegative by (5), since $v<x$ and each squared factor above $x$ is at most $(d-v)^2$.

**Data.** Read **mode32.json.gz** as JSON lines, in the order of the groups below with $m=195,\ldots,220$ increasing within each group. Each record is
$$
 [r,\text{case},m,H,I,Y].
$$
Here $H$ is a positive integer and $I$ a list of distinct zero-based indices containing $0,\ldots,4$. Set $w_i=Y_i$ on $I$, $w_i=H Y_i$ elsewhere. This packing just saves a common factor. The length of $I$ comes from a compressed search basis, not the number of coordinates to verify.

Take the $w_i$ in row order. The first five multiply equations and are unrestricted. Read each remaining block by rows of the lower triangle and reflect, pairing by trace (off-diagonal entries count twice). Check positive definiteness by integer elimination, including strict positivity on every scalar. Check that the weighted sum vanishes in **every** coordinate at this $m$, including the constant. The following counts are per half-dimension.
$$
 \begin{array}{cl|rrrr}
 r&\text{case}&|Y|&|I|&\text{blocks}&\text{coordinates}\\\hline
 4&\text{plain}&241&79&102&92\\
 5&\text{plain}&255&84&114&97\\
 6&\text{plain}&263&87&120&100\\
 7&\text{plain}&271&89&126&102\\
 8&\text{far}&278&91&131&104\\
 8&\text{near}&278&91&131&104
 \end{array}
$$
In total there are 156 records, 41236 integer multipliers, 18824 positive definite blocks and 15574 zero coordinates. The search used numerical semidefinite optimization followed by rational correction. No optimizer output or between-node estimate is taken as evidence of a sign.

All rows after the equations are positive semidefinite on their indicated cases and each has a positive definite multiplier. The row $1$ contributes strictly positively, contradicting the identity. This excludes a nonpaired maximizing triple at any selected cut. A largest ratio above one would require such a triple, so the largest ratio equals one. As the paired trial works at every cut, all five cuts now qualify for the same argument, including ties. Thus every maximizing state is paired by the last-position formulation. This proves both directions of the equality assertion.

# Reproduction and controls

Use Python 3.10 or later with assertions enabled, python-flint and preferably gmpy2. Retain the earlier files for imports. From the repository root run

~~~sh
python3 -B verifymode32.py
python3 -B replaymode32.py
python3 -B checkmode32.py
python3 -B checkmodeforms32.py
~~~

The first program uses **secondmode32.py**, followed by raw traces with a common denominator checked positive by translation by 195. The second uses **replaysecondmode32.py**, transfer weights, complementary cubics and elimination from the opposite corner. Both cover every integer dimension here. The two row generators accept an additional far-case option, retaining their earlier defaults.

The third program tests the unsquared cap inequalities, parabolas and possible counts above five. It checks 15860 paired entries including paired inputs with strict caps; the last row then has the wrong sign for feasibility as expected. The 259 rejections include the wrong branch, switching the cap but not the cutoff, incorrect weights and scales, simultaneous sign reversal, an out-of-range dimension and an invalid matrix norm bound.

For each $m$ the last program checks an exact split-boundary example and two perturbations. Superpose the paired power on $m-1$ pairs and a determinant with 32 singles, with squared amplitudes $p,1-p$. The determinant differs in more than two occupied orbitals from every term of the paired power, so the two-body cross terms vanish. Its reduction kills all whole-pair directions. Thus for
$$
 p=\frac{d'}{16-240/(m-1)}\qquad\text{or this value plus or minus }10^{-12}
$$
the top eigenvalue is $p(16-240/(m-1))$, and every other eigenvalue is at most $240p/[(m-1)(m-2)]+1-p$ by the paired spectrum. The program also tests the residual identities and the crossing between the two output spaces on explicit complex forms in degrees four, six and eight on 16 orbitals. Only the proof and exact sign tests are used for the universal claims.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [S] [Simultaneous removals and Gaussian matching](https://github.com/DelicateNorman/pc-90157/blob/76d57efe575d79ccd6e5e3e71a2dedac88314ec1/spectrum.pdf).

* [B] [One eigenvector and first step](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/close56.pdf).

* [P] [Previous interval from 440 orbitals, order-two bounds and six systems](https://github.com/DelicateNorman/pc-90157/blob/3a1f72fb0f6b99438e97f60d838c95401f20b562/point32.pdf).
