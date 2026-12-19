---
title: "The middle split of 32 fermions in 88 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a unit complex 32-form Z in $2m$ orbitals take increasing determinants orthonormal, the inner product linear in its second slot, and ordinary exterior multiplication. Set $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=j$, $|J|=32-j$, and $R_j(Z)=Z[j]Z[j]^*$. Thus $\operatorname{Tr}R_j(Z)=\binom{32}j$, as in [Q].

**Theorem.** For $m=44$,
$$
 \lambda_{\max}(R_{16}(Z))\le
 f=\binom{16}8\binom{36}8\bigg/\binom{44}8
 =2723430600/1239389 .
$$
The maximizers are precisely the normalized powers $\omega^{16}$ up to phase and orbital unitaries, with $\omega=\sum_{i=1}^m E_i$, $E_i=e_{2i-1}e_{2i}$. Competitors are unrestricted.

**Corollary.** For all $m\ge44$ and $1\le r\le15$, the sharp bound for $R_{2r}$ is
$\binom{16}r\binom{m-16+r}r/\binom mr$, with the same equality statement. This follows with [J,U]. In conjunction with [B] and the earlier middle splits, this leaves the middle cut in even dimensions 56 through 86 for 32 particles in this series. The general question remains open.

We use one extra scalar parameter: the total occupation deviation on the first 38 pairs of a leading mode. It controls both the partial sums of the mode and the expectation of the centered one-body observable. Keeping the same parameter in these two estimates permits a positive lower bound on that expectation near the spectral cap in several intervals.

# Maximizers and phase bounds

Take $m=44$. Write $*$ for signed conjugate complement and brackets for volume coefficient. Maximize $F=|[A_0 A_1 A_2]|^2$ on unit inputs of half-degrees $(8,8,28)$. At fixed $A_2$ this is the squared top singular value for $Z=*A_2$ by [J]. The paired trial gives f, with the paired split spectrum as in [J]. Suppose there is a nonpaired maximizing Z. Choose $A_0=A_1$ at this Z: polarize the symmetric bilinear form $B(X,Y)=[XY A_2]$ as
$$
 4B(X,Y)=B(X+Y,X+Y)-B(X-Y,X-Y).
$$
For unit X,Y the sum of the two squared argument norms is four. Thus the diagonal maximum equals the unrestricted one. Set the volume to $\lambda\sqrt f>0$, $\lambda\ge1$.

Each slot is norming. As in [J] all moves of one, two or three pairs from either short slot to either other slot are available. Moves into the long slot leave short sum at most 15 [C]; the others lead to minima 7, 6 or 5 at sum 16 [U,B]. No unproved middle-cut bound is used.

In any pairing frame put $P_i=\omega^i/(i!\sqrt{\binom mi})$, $a=|\langle P_{16},Z\rangle|$, and $U=\|\iota_\omega Z\|^2$, using adjoint multiplication. We will prove
$$
 a\le K=.2223,\qquad U\le397.24,\quad
 U+240a^2\le404.53,\quad U-87a^2\le394.63 . \tag{1}
$$
All decimals are exact. Use the primitive levels of [K,J] with primitive degree $2l$, their bracket coordinates and pairing real structure. Complement preserves squared norms on each level as in [J]. Put
$$
 p_l=\binom8l/\binom{36}l,\qquad h_l=\binom{28}l/\binom{16}l,\qquad 1\le l\le8 .
$$
The common short absolute paired coefficient is at most $X_*=(1-p_1)/(1+p_1)=7/11$ by [K, (2)]: $X_*>1/2$, $1-2p_1\ge p_1$ and $1-2p_1\ge p_l(1+2h_l)$ for $l\ge2$.

## One real component

Use the uniform 16-subsets I of 44 positions. For real $\sum d_i=0,\sum d_i^2=1$ put
$$
 s=\sum_{i\in I}d_i,\quad \nu=16\cdot28/(44\cdot43),\quad S=s/\sqrt\nu .
$$
Set $C=1.16$, $A=.11$, $H=42C/44-1$, $J_*=82C/44-1$, $L=.3024$, $\epsilon=.00138$. For the odd polynomial P take $10^{13}$ times its odd coefficients in increasing order to be
$$
 \begin{aligned}
 &15694896546371,\quad -6424672004084,\quad 774778028142,\\
 &-40886043485,\quad 889894457 .
 \end{aligned}
$$
We have $|s|\le\sqrt{16\cdot28/44}<3.191$. Verify $|P(s)-\sin(1.57s)|<\epsilon$ throughout this interval by degree-28 Bernstein and independently degree-30 translated Taylor bounds as in [H]. Both give an upper bound of 13710452 in ten-billionths.

When $\max|d_i|\le.77$ verify, for the whole-pair slice projections of [H],
$$
 (\mathbb E[SP])^2-\|\Pi_0 P\|^2/A-\|\Pi_2 P\|^2/H
 -\|\Pi_{\ge3}P\|^2/J_*>L . \tag{2}
$$
Use the marked moment expansion of [H] and independently Newton recursion with inclusion projections at 44 pairs. Both give 103 terms after $\sum d_i=0,\sum d_i^2=1$. Use the four-draw test as in [D,B]: $\sum_i d_i^j$ for $j>2$ is the mean of $d_i^{j-2}$ under weights $d_i^2$. Thus multiply each monomial by $.77^{\sum(j-2)}$ and work on the full unit cube. Bound products longer than four by absolute values. The degree-20 coefficient and rational substitution checks each use 135751 sorted indices; the former lower bound rounded down in billionths is 303319191.

Write $k=\max a$ over frames, $V(y)=(y+\epsilon)^2/L$. For either real component T of any rephasing of Z,
$$
 \|T_1\|^2\le V(k)+A\|T_0\|^2+H\|T_2\|^2+J_*\sum_{l\ge3}\|T_l\|^2 .\tag{3}
$$
Indeed diagonalize the nonzero first component as $\|T_1\|S$ by [K]. For the small-coordinate case use the difference of the two paired phases at frequency 1.57. Write $v=|\mathbb E[SP]|$ and Q for the last three terms on the right of (3). Cauchy and (2) give
$$
 v\|T_1\|\le k+\epsilon+\sqrt{(v^2-L)Q}\le v\sqrt{V(k)+Q}.
$$
For a larger coordinate the paired sign $2\,1_{\{i\in I\}}-1$ has mean $32/44-1$, first component with inner product $2\sqrt\nu\,d_i$ against S and no higher components. Thus $2\sqrt\nu\,|d_i|\|T_1\|\le(2-32/44)k$, sufficient since $4\nu(.77)^2\ge L(2-32/44)^2$.

## Maximizing frame and lowering gains

In a frame maximizing a, choose phases as in [J] so that $y=k$ is the last paired coefficient and $x\ge0$ the real part of the common short coefficient. Here $y<1$ by the assumption on Z. The imaginary first component of Z vanishes: otherwise the test $\exp(\mathrm i t S)$ in its unit direction has real overlap increasing at zero. Hence $W_l=\|Z_l\|^2$ satisfy
$$
 W_1\le V(y)+Ay^2+H W_2+J_*\sum_{l\ge3}W_l .
$$
Suppose $y>K$. Since $p_l<K$ use exactly the repeated-input Schur comparison of [J, At the frame maximizing the last overlap], derived from the three norming equations in [K]. With
$$
 B_1=\frac{2p_1 h_1}{K+p_1},\quad B_l=\frac{2p_l h_l}{K-p_l}\ (2\le l\le8),\quad B_l=0\ (l>8),
$$
it gives for every $c>0$
$$
 2x(1-y)\le c[K-y+(1-K)x^2]+(2c)^{-1}\sum_{l\ge1} B_l W_l .
$$
The plus in the first denominator uses stationarity in the pairing real structure. Put
$$
 \theta=\min\{(B_1-B_2)/(1+H),(B_1-\max_{l>2}B_l)/(1+J_*)\}>0 .
$$
The sum is at most $M(y)=(B_1-\theta)(1-y^2)+\theta[V(y)+Ay^2]$. Taking $c$ large excludes $x=0$. Otherwise optimizing over c requires
$$
 [K-y+(1-K)x^2]M(y)-2x^2(1-y)^2\ge0 .
$$
This is affine in $x^2$, strictly negative at zero for $y>K$, and at $X_*^2$ strictly negative even on $[K,1]$. Verify the latter by cubic Bernstein coefficients on eight equal intervals. Independently on 8192 equal intervals use the left endpoint for the first bracket and the decreasing part of M, the right endpoint for the rest of M and for the subtracted square. This proves $k\le K$.

Return to any frame and write $Z=X+\mathrm i Y$ with $Z_0=aP_{16}$. The fourth moment satisfies $\mathbb E S^4<(43/25)^2$ by [K, (3)] with the negative slope and $\sum d_i^4\ge1/44$, also reconstructing the affine formula from contrasts of sizes 1 and 22. Consequently $\|Y_1\|^2\le(86/25)(K-a)$: the same phase curve has real overlap at least $a+t\|Y_1\|-t^2\sqrt{\mathbb E S^4}/2$.

The lowering factors squared are $(16-l)(29-l)$. Set $g_l=[420-(16-l)(29-l)]/44$, so $Cg_2-1=H$ and $Cg_l-1\ge J_*$ from three on. Applying (3) to X and Y, with the derivative estimate on Y as in [J], gives
$$
 \begin{aligned}
 U&=420+44\left(a^2-\sum_{l\ge2}g_l W_l\right)\\
 &\le420+44\left[a^2-
 \frac{1-(1+A)a^2-V(K)-\min(V(K),3.44(K-a))}{C}\right].
 \end{aligned}
$$
The first two upper bounds on gains in (1) follow by piecewise convexity, testing $0,K-V(K)/3.44,K$. For the last, after subtracting $87a^2$ the bound is nonincreasing since $44(1+(1+A)/C)<87$. The replay encloses each term separately on 2223 equal intervals.

# Conditional bounds

Put $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=4/11$, $p=60/473$, $\delta=\rho-\mu I$, $\Delta=\operatorname{Tr}\delta^2$, $S'=\operatorname{Tr}(D-pI)^2$. Read the following table down the left, then down the right. The six columns are $1000\gamma,1000\alpha,h,100x,10000t,100s_0$ on each side. A zero in column one means no upper bound.

$$
\begin{array}{rrrrrr|rrrrrr}
\gamma'&\alpha'&h&x'&t'&s'_0&\gamma'&\alpha'&h&x'&t'&s'_0\\\hline
0&1250&0&0&0&0&231&220&1617&203&-60&0\\
0&0&0&0&0&13700&220&209&1620&203&-45&0\\
1250&870&1400&211&400&0&209&198&1624&203&-45&0\\
870&690&1460&209&400&0&198&187&1627&203&-45&0\\
690&575&1460&206&400&0&187&176&1628&202&-20&0\\
575&507&1510&206&400&0&176&165&1630&202&-20&0\\
507&439&1510&205&400&0&165&154&1633&202&-20&0\\
439&402&1540&205&-50&0&154&143&1636&201&-20&0\\
402&378&1540&204&-50&0&143&132&1638&201&-20&0\\
378&358&1560&204&-65&0&132&121&1641&201&-20&0\\
358&350&1560&204&-65&0&121&110&1644&200&-20&0\\
350&330&1577&204&-60&0&110&99&1646&200&-20&0\\
330&319&1584&204&-60&0&99&86&1648&200&0&0\\
319&308&1588&204&-60&0&86&73&1652&199&0&0\\
308&297&1591&204&-60&0&73&60&1655&198&0&0\\
297&286&1595&204&-60&0&60&47&1659&198&0&0\\
286&275&1599&204&-60&0&47&32&1663&197&0&0\\
275&264&1602&204&-60&0&32&17&1667&196&0&0\\
264&253&1606&204&-60&0&17&2&1671&195&0&0\\
253&242&1610&203&-60&0&2&0&1676&192&0&0\\
242&231&1613&203&-60&0&-&-&-&-&-&-
\end{array}
$$

The first two records cover respectively $\Delta\ge1.25$ and $S'\ge137$. Use their initial caps below. Otherwise use the 39 closed bands $\alpha\le\Delta\le\gamma$ with $S'\le137$. We prove in these bands that
$$
 D\preceq d I,\qquad d=(20416-h)/1936 ,
$$
and two additional trace inequalities depending on x and t. No shift test is needed for the first two records.

## Three partial sums

Let g be a unit eigenmode of D at y. Use a canonical frame $g=\sum a_i E_i$ with coefficients nonnegative decreasing. Write $c_i=\sqrt y\,a_i$ and $S_j=\sum_{i\le j}c_i$. The squared lowering gain of any pair form bounds y times the squared modulus of its inner product with g. Thus $S_j\le S_{44}\le\sqrt{397.24}$. We will bound jointly $S_{39},S_{40},S_{41}$, using 39 core pairs, two individual middle pairs and six outside orbitals.

For $44-b$ active pairs take the sum of the orthogonal projections on their paired lines in outside degrees $2i$, tensored with outside identity, with weights
$$
 w_i\binom{44-b}{16-i}\bigg/\binom{44}{16},\qquad 0\le i\le b .
$$
The active half-degree is $16-i$. Use the following 19 operators, each charged $K^2$ in expectation:

* All 41 pairs with middle signs $++,-+,+-,--$ in order, $w=(1,1,1,1)$. Apply [H, (2)] to the expansion of the full paired overlap on the final six orbitals. Its four coefficients are precisely the outside projections with the square roots of the indicated binomial factors.
* Core plus either middle pair (first then second), for each sign $+,-$ of that pair and then each of
$$
 (1,1,0,0,1),\quad(1,0,0,1,1),\quad(1,0,6/70,0,1).
$$
* Core alone, using
$$
 (1,1,0,0,0,1),\quad(1,0,0,0,1,1),\quad(1,0,1/21,1/21,0,1).
$$

For the last two groups average the squared full overlap over independent outside pair signs. The endpoints are retained. For the first two weights in each group choose the outside basis canonicalizing the projected two-form or the complement of the projected form two below full. The corresponding sector is then retained in full. For the third weight average also over permutations; the fraction retained in degree $2i$ is $\binom bi/\binom{2b}{2i}$, giving the stated weights after discarding unwanted terms.

With 41 positive active pairs write B for the first operator and $B_+,B_-$ for its restrictions to outside degrees $(0,2,6),(0,4,6)$ respectively. Put G equal to the active lowering Gram plus $\max(0,l-3)I$ at outside degree l. Use the next four inequalities in expectation:
$$
 G\le397.24,\quad G+240B_\pm\le404.53,\quad G-87B\le394.63.
$$
Indeed the average gain over outside signs dominates G: cross terms between active and outside vanish, and outside lowering squared is at least $l-3$ by the commutator with raising. For the positive prices choose outside bases separately as above, retaining at least $B_+$ or $B_-$. For the negative price the retained mass is at most B. Now use (1).

Finally take the number operators on the two middle positions and the final six orbitals, and the identity. The last four prices $s,t,w,r$ are free, the preceding 23 nonnegative. Use the joint charge
$$
 r+32(s+t+3w)/44+\sqrt{2\gamma[s^2+t^2+3w^2-(s+t+3w)^2/44]}
$$
for these final terms by centered Cauchy against $\delta$.

For $0\le z\le f_0\le1$ with $6z,6f_0$ integral, use **planes88.jsonl.gz** in records $[6f_0,6z,10^8 v]$, v the 27 prices in order. Check that the priced operators strictly dominate the lowering Gram of the core sum plus $f_0 E_{40}+z E_{41}$. It follows that
$$
 (1-f_0)S_{39}+(f_0-z)S_{40}+z S_{41}
$$
is at most the square root of the total charge. Use the smallest of nine resulting bounds in each of 28 directions.

Use [H, Block verification] at $l=0,\ldots,6$, core primitive degree $u=0,\ldots,39$, middle single flags $i,j=0,1$. Index the block by middle whole occupations $s,t$ with $0\le s\le1-i$, $0\le t\le1-j$ and
$$
 r=(32-u-i-j-l)/2-s-t\in\{0,\ldots,39-u\}.
$$
The core divided powers have metric $\binom{39-u}r$. Lowering coefficients are $40-u-r,f_0,z$ on available moves. A projection entry requires zero core primitive degree, no active singles and matching inactive occupations; take the product of metric entries times the two signs of the monomials and $w_i/\binom{44}{16}$ at inactive degree $2i$. The replay uses reciprocal metric, direct diagonal and single moves for the Gram, and opposite pivots. Each of the 252 records has 413 blocks with 898 positive pivots.

## Conditioning on 38 pairs

Write $p_i$ for the mean of the two occupations of $\rho$ in pair i, $P_i=p_i-\mu$ (local notation), $R=\sqrt{\gamma/2}$. Then $\sum P_i=0$ and $\sum P_i^2\le R^2$. Center the indicator of the first 38 pairs to get e, and put
$$
 N_0=\|e\|^2=38\cdot6/44,\qquad
 \xi=\frac{\sum_{i\le38}P_i}{R\sqrt{N_0}}\in[-1,1].
$$
Suppose $\xi\in[l,h']$. Set $a=\max(0,l,-h')$. For $1\le j\le38$, $W=j(44-j)/44$, $B=6j/44$, we have
$$
 \sum_{i\le j}P_i\le T_j=R\min\left\{\sqrt W,\
 \frac{Bh'}{\sqrt{N_0}}+\sqrt{(1-a^2)(W-B^2/N_0)}\right\}. \tag{4}
$$
Indeed the centered j-indicator has squared norm W and inner product B with e. Project onto e, and bound the remaining norm of the occupation vector by $R\sqrt{1-a^2}$.

Assume $y\ge d'$, where $d'=d$ or $d-.04$. Use $q=29$, $\tau=27/29$, $c_*=7/29$ and
$$
 F_y(z)=\frac{(z+\tau y)z(1-z)}
 {y^2[\tau+(1-\tau)z]-(2y-1)z^2}.
$$
By [S, Theorem 1 and (2)], $a_i^2\le c_* /(y-1)$ and $a_i^2\le F_y(p_i)$. The function $yF_y(z)$ is nonincreasing for $y>1$ by dividing numerator and denominator by $y^2$. Put $z=\mu+T_j/j$. Then
$$
 S_j\le j\sqrt{d' F_{d'}(z)}\quad (z\le13/25),\qquad
 S_j\le j\sqrt{c_*d'/(d'-1)}\quad\text{otherwise}.
$$
Use Cauchy and the increasing majorizing tangent of [S,H] at z. Check positive slope and intercept (after clearing denominators the difference has a double root and the remaining linear factor has the right sign at both ends), or independently check concavity and positive derivative at $13/25$.

For $b=44-j$ from 6 to 11 also use
$$
 S_j^2\le G_i+s(32b/44-2i-2T_j),\quad
 G_i=(16-i)(j-15+i),\quad s=(30-j-2i)/2,\quad 0\le i<b .
$$
Indeed $s=(G_{i+1}-G_i)/2<0$. The line through adjacent even outside counts bounds the active lowering gain as in [H]; the replay checks all counts and primitive degrees. The mean outside count is $32b/44-2\sum_{k\le j}P_k$. The negative slope therefore requires the **upper** bound (4).

Call the resulting upper bounds $U_j$ with $U_0=0$. In particular, by ordering,
$$
 S_{39}\le C_0=39U_{38}/38 .
$$
For unassigned indices take $\sqrt{397.24}$. In both computations round roots outward at spacings $10^{-12}$ and $2^{-46}$ respectively, taking the adjacent lower grid point when needed for a negative coefficient. In the first use (4) with $R/\sqrt{N_0}$ as one root, and include $j^2$ inside the next root for $S_j$. The replay works with the mean in (4), using $B^2/(j^2 N_0)=6/(44\cdot38)$ and $(W-B^2/N_0)/j^2=(38-j)/(38j)$, putting $(h')^2$ inside the first root with sign restored and j outside the root for $S_j$.

## Decreasing profiles

If $S_{39}\le19.04$, put $b=\min(19.04,C_0)$, $z=c_{40}\in[0,b/39]$. Include the two individual planes $(f_0,z')=(1,0),(1,1)$ for $U_{40},U_{41}$. Take as bounds
$$
 \min\{U_j,b+(j-39)z\},\quad 0\le j\le44,
$$
valid by sorting. Check both endpoints and every knot where the two entries agree. Independently bisect when needed using the left endpoint of each cell for $j<39$ and the right for $j>39$.

Otherwise take the 28 planes on $(s,t,w)=(S_{39},S_{40},S_{41})$ together with
$$
 \begin{gathered}
 19.04\le s\le t\le w\le\sqrt{397.24},\quad s+w\le2t,\\
 39t\le40s,\qquad 39w\le41s,\qquad s\le C_0 .
 \end{gathered}
$$
Use its vertices for the three bounds, leaving the rest at $U_j$. First enumerate feasible triple intersections without the last cut and intersect with $s\le C_0$ using pairs of vertices sharing at least two tight planes. Independently clip the ordered tetrahedron by successive planes. Every edge shares at least two tight constraints in three dimensions; extra chords give valid points and do not affect sufficiency.

At each test form decreasing slopes v of a concave majorant of the bounds. Use adjacent pooling of increasing means, or independently take the largest forward secant slope to the furthest maximizing index as in [H]. The slopes are nonnegative. For the actual c some convex combination $\mathbb E v$ weakly majorizes c: interpolate the affine bounds between knots or the three coordinates of the polytope, or use the cell bound. Thus by summation by parts
$$
 y=\|c\|^2\le c\cdot\mathbb E v,\qquad
 y\le\mathbb E\left(\|v\|^2-\|v-c\|^2\right). \tag{5}
$$
At $d'=d$ take $[l,h']=[-1,1]$. All 4044 profiles satisfy $\|v\|^2<d$ with minimum clearance rounded down in billionths 1166957. Thus $y\ge d$ is impossible.

## The expectation near the cap

For a band with $t\le0$ use $d'=d-.04$ and the 20 equal closed subintervals of $[-1,1]$, one at a time. On two-forms let $J=\Gamma(\delta)/2$, using the summed one-body action. We claim that for $d'\le y\le d$
$$
 \langle g,Jg\rangle\ge .0004-t-.9(d-y). \tag{6}
$$
For a profile v let $q=v^2$ entrywise, $b=e\cdot q\ge0$, and $\bar q$ its scalar mean. Project as in (4) but use the **lower** endpoint:
$$
 P\cdot q\ge L(v)=R\left[\frac{lb}{\sqrt{N_0}}-
 \sqrt{(1-a^2)(\|q-\bar q\mathbf 1\|^2-b^2/N_0)}\right].
$$
The replay uses the difference of group means and the sum of squared deviations within the two groups of sizes 38 and 6. Set $\beta=.118$, $T=.0004-t$. Verify
$$
 \max_i v_i^2\le.28,\qquad
 \|v\|^2+.28\beta^2 R^2-\beta L(v)<d-\beta dT .\tag{7}
$$
There are 47242 tests; the smallest clearance in the second check divided by $\beta d$, rounded down in billionths, is 58726. The independent replay for both choices of $d'$ uses in total 19838 vertices and 719 cells of the small case.

By [S], $c_i^2\le c_*d'/(d'-1)<.28$, so
$|P\cdot(v^2-c^2)|\le2\sqrt{.28} R\|v-c\|$. Completing the square in (5) and using (7) yields
$$
 y-\beta P\cdot c^2<d-\beta dT.
$$
Since $\langle g,Jg\rangle=P\cdot c^2/y$, it exceeds $T-(1/\beta-T)(d-y)/y$. Check $1/\beta-T\le.9d'$ in every such band, proving (6).

# The two leading modes

Use [B, A centered joint comparison] with $m=44$ and $c=c_*=7/29$. We include the estimates for clarity. Take any row with $x>0$. Write y and u for the two largest eigenvalues of D, $y\ge u$, counting multiplicities. We prove
$$
 u\le x+\tfrac95(d-y). \tag{8}
$$
Suppose $u\ge x+\tfrac95(d-y)$; thus $d\ge y\ge u\ge x>1$. Use [D, (1)] with $n=16$, weights $1,v=3/5$ and these two orthogonal modes. Write $E_i$ for their one-body reductions and $E=E_1+vE_2$, $F_0$ as in [D]. Set
$$
 b=1-2\mu,\quad T=y+vu,\quad U=T+(1+v)b,\qquad
 A=c/(y-1),\quad B=c/(u-1).
$$
These are local labels. By [S, Theorem 1], $E_1\preceq AI,\ E_2\preceq BI$, whence $t_{11},t_{12}\le2A,\ t_{22}\le2B$ for the traces $t_{ij}=\operatorname{Tr}E_i E_j$.

For nonnegative i and j put
$$
 M(i,j)=2[(i^2+2ij)A+j^2 B],\qquad
 R(i,j)=\sqrt{\gamma[M(i,j)-2(i+j)^2/m]} .
$$
Thus M bounds the squared Hilbert-Schmidt norm of $iE_1+jE_2$, and R bounds its absolute trace product with $\delta=\rho-\mu I$ by centering. Set
$$
 h_0=(4\mu-1)/2,\qquad i=2U/(m-16)-h_0,\quad j=v(2U/(m-16)-v h_0).
$$
Both are positive on the region, as checked below. We claim
$$
 \begin{aligned}
 T^2/16+U^2/(m-16)
 &\le y+v^2u+(1+v^2)\mu b+Q+R(i,j)\\
 &\qquad +(A+vB)\sqrt{\gamma M(1,v)},\\
 Q&=[2y+b+2v(y+u+b)]A+v^2(2u+b)B.
 \end{aligned}\tag{9}
$$

Indeed the second square on the left in [D, (1)] has numerator $(U-\operatorname{Tr}\delta E)^2$. Drop its quadratic error term and move the linear term to the right. In the diagonal terms put $z_i=2\mu+\operatorname{Tr}\delta E_i$ and use
$$
 (z_i-z_i^2)/2\le\mu b-h_0\operatorname{Tr}\delta E_i .
$$
The combined error from these steps is bounded above by $R(i,j)$ with the indicated coefficients. Retain the last trace of [D, (1)]. Since $\operatorname{Tr}F_0=\operatorname{Tr}E^2$, its mean part subtracts $\mu\operatorname{Tr}E^2$, replacing 1 by b in the double sum. The resulting terms are bounded by Q. Both $E^2,F_0$ are between zero and $(A+vB)E$ by their definitions. Thus each Hilbert-Schmidt norm is at most $(A+vB)\sqrt{M(1,v)}$ by eigenvalue monotonicity. This bounds the remaining trace against $\delta$ as in (9).

To contradict (9), cover the triangle given by $x+9(d-y)/5\le u\le y\le d$. Crop both coordinates as in [D], bound the left side at lower endpoints, the right side at upper endpoints with A,B evaluated at lower endpoints. For R this works since $M(i,j)-2(i+j)^2/m=2[(A-1/m)(i+j)^2+(B-A)j^2]$ increases in the nonnegative coefficients and is also increasing in A,B separately. Check $2U/(m-16)>h_0$ at the lower corner and use outward roots at spacing $10^{-10}$. Bisect the longer side when needed, taking y first at ties. This gives 3829 accepted boxes over the 39 bands.

Independently, on the boundary $u_0=x+9(d-y)/5$ we have T,U decreasing and $y+v^2u_0$ increasing with y. Start with $y\in[(5x+9d)/14,d]$ and trisect as needed. Use the endpoint extrema of these three terms and of A,B and bound Q from
$$
 Q/c=2(1+v+v^2)+(2+b)[1/(y-1)+v^2/(u_0-1)]+2v(u_0+1+b)/(y-1) .
$$
Here take lower denominator bounds and upper numerator bounds independently. Round roots up with spacing $2^{-50}$. For $u=u_0+\epsilon$, $\epsilon\ge0$, B decreases, i and j increase by $2v\epsilon/(m-16)$ times 1 and v respectively. Thus by the triangle inequality for the displayed square root defining R, the right side can grow at most by
$$
 \epsilon[v^2+2vA+2vR(1,v)/(m-16)]
$$
using A,B on the boundary. Check this slope is strictly less than $2v(T/16+U/(m-16))$ there. The replay excludes the boundary and checks these slopes on 279 segments. This proves (8).

## Shifted traces

Use $a=0,.9$, $P=D-pI-aJ$ and $M=(d-p+at)^2$. We need
$$
 \operatorname{Tr}[P^2(D-xI)]\le M(d-x) .\tag{10}
$$
Here $\operatorname{Tr}J=0$, $\operatorname{Tr}J^2=43\Delta/2$, $\operatorname{Tr}DJ=31\Delta/2$ by [D]. Thus $\operatorname{Tr}P^2\le S'\le137$ since $43a\le62$. If $y\le x$ we are done. For $y>x$ let g be a unit top mode. We have
$$
 \|Pg\|^2\le (y-p)^2-2a(y-p)r(y)+a^2\gamma/[8(b-1)]\le M
$$
on the following intervals with lower endpoint b. The first inequality uses $r(y)\le\langle g,Jg\rangle$ and the second moment bound of [D], $\langle g,J^2g\rangle\le c_*\gamma/[2(y-1)]$.

* Use restoration $r(y)=y/29-\mu$ as in [D] on $[x,d]$ when $t=.04$ and on $[x,d-.04]$ otherwise. Check both endpoints by convexity.
* For $t\le0$ use (6) on $[d-.04,d]$, $r(y)=.0004-t-.9(d-y)$. For $a=.9$ the quadratic is concave with derivative $2(d-p)(1-.9a)+2a(t-.0004)>0$ at d. Check the upper endpoint. Independently isolate the required lower bound for $r(y)$ as in [B]. The zero shift is immediate.

Take the trace in an eigenbasis of D. With $s=(u-x)_+\le y-x$, by (8) and $137>M>9\cdot137/14$ in each band,
$$
 \operatorname{Tr}[P^2(D-xI)]
 \le(y-x-s)M+137s\le (d-x)M.
$$
This uses only the diagonal of $P^2$ in that basis.

# The final comparison

Read **tilted88.jsonl.gz** in table order, each record
$$
 [1000\gamma,1000\alpha,h,100x,10000t,100s_0,V',W',D',J',Y'] .
$$
Take the two numerator-denominator pairs of $V'=[7,11,2223,10000]$ for the common short and last overlap bounds. Take the six initial caps in $W'$ as numerator-denominator pairs for $R_2(*A_i)$ then $R_2(A_i)$ in increasing order of i within each group. Verify using [A] as in [J]. Whenever $h>0$ replace the third cap by d.

Use [J, Integer comparison and controls] and [K, Spectral rows and full comparison] at $r=8$. Specifically start with the five norming equations, $F-f$, the constant 1 and
$$
 \operatorname{Tr}(R_{16}(A_0)R_{16}(A_1))-1=0
$$
since the inputs are identical unit vectors. Include the mixed weights and projections, two- and three-pair moves, self weights on $A_0,A_1,Z$, square projections, mixed matrices, removal matrices and the three cubic groups in the order of [J]. The one-pair sandwiches use both short donors into each other slot. There is no comparison of the first input's square against an assumed middle-cut bound.

For $x>0$ append (10) as right minus left at zero then $.9$, including when $t=0$. In all rows append $S'-s_0$ if $s_0>0$, then $\Delta-\alpha$ if $\alpha>0$. For the square trace use the same generators as in [B] with $D=R_2(A_2)-I+\Gamma(R_1(A_0)+R_1(A_1))$ by the norming equations and subtract $496p$ from $\operatorname{Tr}D^2$.

Multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'>0$. The first five multipliers are free. Read the rest as lower triangles by rows with reflection for trace pairing. A positive multiplier on the repeated-input equation is allowed since this row vanishes. Both calculations verify 34148 multipliers, 9425 positive definite blocks, 16067 positive pivots and 4756 exact zero coordinates including constants. Thus a strictly positive contribution from 1 plus nonnegative terms vanishes. The contradiction rules out every nonpaired maximizing Z. The paired trial and unitary invariance prove the theorem.

# Reproduction

Keep the earlier programs in the directory and both data files compressed. Use Python 3.10+ with assertions enabled. The optional gmpy2 library speeds up rational operations.

~~~sh
python3 -B verifytilted88.py
python3 -B replaytilted88.py
python3 -B checktilted88.py
~~~

The controls check 25 complex polarizations, all coefficients of the phase expression and nine grouped projections over 1662 tuples. They compare 45063 block entries after rescaling and the lowering Grams at six points determining all quadratic coefficients. They test 32448 paired entries with ordinary caps, 1148 determinant moves, 246 initial cap differences at 95-digit precision, 39 shifted cases, one square-trace and 39 purity rows. The two programs reject 504 plane, 164 coverage and 82 multiplier changes in total. The proof checks themselves use exact arithmetic.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/complete30.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/unequal32.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/sharp14.pdf).
* [H] [Two outside pairs and Yang pairing in 70 orbitals](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/harmonic70.pdf).
* [D] [A joint particle and hole bound and Yang pairing at half filling](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/dual64.pdf).
* [J] [Every even cut from 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/joint90.pdf).
* [B] [Every unequal even split of 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/415562943c4e1357eb09f79ae54c8c2b151cda65/joint68.pdf).
