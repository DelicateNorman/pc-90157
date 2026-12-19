---
title: "The middle split of 32 fermions in 86 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a unit complex 32-form Z in $2m$ orbitals take increasing determinants orthonormal, the inner product linear in its second slot, and ordinary exterior multiplication. Set $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=j$, $|J|=32-j$, and $R_j(Z)=Z[j]Z[j]^*$. Thus $\operatorname{Tr}R_j(Z)=\binom{32}j$, as in [Q].

**Theorem.** For $m=43$,
$$
 \lambda_{\max}(R_{16}(Z))\le
 f=\binom{16}8\binom{35}8\bigg/\binom{43}8
 =2588940200/1239389 .
$$
The maximizers are precisely the normalized powers $\omega^{16}$ up to phase and orbital unitaries, with $\omega=\sum_{i=1}^m E_i$, $E_i=e_{2i-1}e_{2i}$. Competitors are unrestricted.

**Corollary.** For all $m\ge43$ and $1\le r\le15$, the sharp bound for $R_{2r}$ is
$\binom{16}r\binom{m-16+r}r/\binom mr$, with the same equality statement. This follows with [R,U]. In conjunction with [B] and the earlier middle splits, this leaves the middle cut in even dimensions 56 through 84 for 32 particles in this series. The general question remains open.

Two comparisons drive the proof. We test the norming equations on whole subspaces obtained by fixing paired powers on the active orbitals. This gives upper bounds on partial sums via the outside particle count and a finite tree of quadratic forms. In a joint bound on two pair modes we use the same traceless matrix in the particle and hole tests, cancelling the last cubic trace. We use the earlier proofs linked below as lemmas, especially [R] for phase and sorting conventions.

# Maximizers and phase bounds

Take $m=43$. Write $*$ for signed conjugate complement and brackets for volume coefficient. Maximize $F=|[A_0 A_1 A_2]|^2$ on unit inputs of half-degrees $(8,8,27)$. At fixed $A_2$ this is the squared top singular value for $Z=*A_2$ by [J]. The paired trial gives f, with the paired split spectrum as in [J]. Suppose there is a nonpaired maximizing Z. Choose $A_0=A_1$ at this Z: polarize the symmetric bilinear form $B(X,Y)=[XY A_2]$ as
$$
 4B(X,Y)=B(X+Y,X+Y)-B(X-Y,X-Y).
$$
For unit X,Y the sum of the two squared argument norms is four. Thus the diagonal maximum equals the unrestricted one. Set the volume to $\lambda\sqrt f>0$, $\lambda\ge1$.

Each slot is norming. As in [J] all moves of one, two or three pairs from either short slot to either other slot are available. Moves into the long slot leave short sum at most 15 [C]; the others lead to minima 7, 6 or 5 at sum 16 [U,B]. No unproved middle-cut bound is used.

Let $P_r$ denote the unit paired power in any pairing frame. Use the pairing real structure of [R,K] and normalized primitive levels of [K], with $Z_l$ denoting level l when working in a frame. We prove
$$
 |\langle P_8,A_0\rangle|\le X=.476,\quad
 |\langle P_{16},Z\rangle|\le K=.2255,\quad
 \|\iota_\omega Z\|^2\le382.62 . \tag{1}
$$
Here $\iota$ denotes adjoint multiplication. All decimal constants are rational.

## A component inequality

Use the pairing real structure of [R,K] and the norming equations [K, (1)]. For $1\le l\le8$ write
$$
 p_l=\binom8l/\binom{35}l,\qquad h_l=\binom{27}l/\binom{16}l.
$$
Initially the short absolute coefficient is at most $X_0=27/43$ by [K, (2)], since $X_0=(1-p_1)/(1+p_1)>1/2$, $1-2p_1\ge p_1$ and $1-2p_1\ge p_l(1+2h_l)$ from level two onward.

Let k be the maximum absolute paired coefficient of Z. For either real component T of any rephasing of Z, write $T_l$ for the primitive levels. Put
$$
 A=.11,\quad C=1.15,\quad H=41C/43-1,\quad J=80C/43-1,\quad
 V(k)=(k+.00138)^2/.306.
$$
Then
$$
 \|T_1\|^2\le V(k)+A\|T_0\|^2+H\|T_2\|^2+J\sum_{l\ge3}\|T_l\|^2. \tag{2}
$$
Use [R, One real component] with 16-subsets of 43. For the sine approximation take frequency 1.58, range $|s|\le\sqrt{16\cdot27/43}<3.17$ and odd coefficients at degrees one to nine given in order by
$$
 \begin{aligned}
 10^{-13}\cdot (&15794875986267,-6548266738761,799796374416,\\
 &-42749268408,942513436).
 \end{aligned}
$$
Both polynomial error bounds are below $.00138$, with upper bounds 13676362 in ten-billionths. The small-coordinate cutoff is .73. The two expansions agree on 103 coefficients; the four independent draws and degree-20 sign tests of [R] use 135751 sorted indices with first lower bound 306986426 in billionths, exceeding .30698. The large-coordinate test with $\nu=16\cdot27/(43\cdot42)$ works also with the better constant since $4\nu(.73)^2>.30698(2-32/43)^2$. Consequently (2) holds also with
$$
 V_*(k)=(k+.001368)^2/.30698.
$$
We use V for the overlap comparisons and $V_*$ for the last gain bound. The proof of (2) is the paired sine test of [R]: diagonalize the real first component direction as the variance-one subset function S, or use a single signed coordinate in the large-coordinate branch. This argument applies also to a rephasing whose constant paired coefficient is not real.

## Two uses of the same comparison

Put $K_0=.2286$. Write $u$ for the common short paired coefficient, v for the last, $x=\operatorname{Re}u\ge0$, $y=\operatorname{Re}v$, with product-preserving phases. In the first use make $v=k$ in a frame maximizing its modulus; take $D=K_0$. In the second use make $u=x$ in a frame maximizing its modulus; take $D=1/2$. In either case the level-one vector of the input whose overlap was maximized is purely imaginary in bracket coordinates, by stationarity [K]. The second use is needed only for $x\ge.48$.

Take $c>0$ with $2x+cy\ge0$. Test the norming equations against paired powers. Add twice the real part of the first and c times that of the last. The level-zero right side is at most $2xy+cx^2$ since either u or v is real. Let $z_l,w_l$ be the short and last bracket vectors. At each positive level complete the square:
$$
 2\sqrt{p_l h_l}\operatorname{Re}(z_l\cdot w_l)
 +c p_l\operatorname{Re}(z_l\cdot z_l)
 \le cD\|z_l\|^2+B_l W_l/c,
$$
where
$$
 B_1=p_1 h_1/(D+p_1),\qquad B_l=p_l h_l/(D-p_l)\quad(2\le l\le8).
$$
Here $W_1=\|\operatorname{Im}w_1\|^2$, $W_l=\|w_l\|^2$ otherwise. Indeed at one only the imaginary vectors couple and the imaginary quadratic term is negative. In the second use the real part of $w_1$ need not vanish. All denominators are positive as $D>p_l$.

By signed complementation, the imaginary bracket part at one corresponds up to sign to the level one of the pairing-real component of Z [K, Two estimates from phase curves]. Its level-zero amplitude is y. Thus (2) gives
$$
 W_1\le V(k)+Ay^2+H W_2+J\sum_{l\ge3} W_l,\qquad
 \sum_{l\ge1}W_l\le1-y^2.
$$
For levels above eight take zero price. Set
$$
 \begin{aligned}
 \theta&=\min\{(B_1-B_2)/(1+H),(B_1-\max_{l>2}B_l)/(1+J)\},\\
 M(y)&=(B_1-\theta)(1-y^2)+\theta[V(k)+Ay^2],\\
 Q&=D+(1-D)x^2-y .
 \end{aligned}
$$
Check $0<\theta<B_1$. Use $k=y$ in the first comparison and replace k by $K_0$ in the second once the first bound is proved. The weighted sum $\sum B_lW_l$ is at most M. The sign restriction on c allows us to use $\lambda\ge1$, giving
$$
 2x(1-y)\le c Q+M(y)/c .
$$

If $k>K_0$ in the first use, then $y=k<1$ and $x=0$ is impossible by taking c large. Otherwise, for $x>0$ take $c=M(y)/[x(1-y)]$. This is allowed even for $y<0$ in the second use: $M(y)<B_1$ there and $K_0 B_1<2(.48)^2$. This requires
$$
 Q M(y)-x^2(1-y)^2\ge0. \tag{3}
$$
Check that the left side is strictly negative in the following cases:

* At $D=K_0$ use $x=X_0$, $K_0\le y\le1$. At $x=0$ strict negativity for $y>K_0$ is immediate. By affinity in $x^2$ this excludes $k>K_0$.
* At $D=1/2$ take $x=.48,X_0$ and $-K_0\le y\le K_0$. Again use affinity in $x^2$.

Verify by cubic Bernstein coefficients on 16 equal intervals. Independently on 4096 equal intervals bound Q by its left endpoint and omit negative upper bounds. Use separate extrema for the two occurrences of $y^2$ in M and the upper endpoint for $V(y)$ when applicable and for the subtracted square. The largest upper bounds in the second comparison at $x=.48$ are both below $-.0021$. Thus $k\le K_0$ and the short overlap is below .48.

## A reflection bound at the last maximizing frame

Return to $y=k$, supposing $K<y\le K_0$. Let $t=\|\operatorname{Re} z_1\|$. We claim
$$
 t^2\le (1+1.72y)\left(\tfrac12-\frac{x^2}{1+y}\right). \tag{4}
$$
View the short space as a real Hilbert space. The symmetric real bilinear form
$$
 \mathcal B(U,V)=\operatorname{Re}[UV A_2]/(\lambda\sqrt f)
$$
has norm one and takes value one at $(A_0,A_0)$. Its representing operator therefore satisfies $I+\mathcal B\succeq2|A_0\rangle\langle A_0|$ in real notation, by splitting off that unit vector.

If $t>0$ let e be the unit real bracket direction of $\operatorname{Re}z_1$, lifted to half-degree eight. On the orthonormal pair $P_8,e$, the off-diagonal entry of $\mathcal B$ is zero by stationarity of the last overlap, using $w_1$ imaginary. Its first diagonal entry is $y/\lambda$. We bound the second by $1.72y/\lambda$.

By [K] take a pairing-preserving frame in which e on the eight-subset slice is represented by
$\mathrm i \sum_{i\in J} d_i/\sqrt{\nu_8}$, where $\sum d_i=0$, $\sum d_i^2=1$ real and $\nu_8=8\cdot35/(43\cdot42)$. For a 16-subset I write $s=\sum_{i\in I} d_i$ and $r=\sum_{i\in I}d_i^2$. The slice function of $e^2/\sqrt f$ on I is
$$
 \frac{8^2}{16\cdot15\,\nu_8}(r-s^2)=1.72(r-s^2).
$$
Indeed split I uniformly into two groups of eight. Each ordered pair of distinct indices is separated into its specified groups with probability $8^2/(16\cdot15)$ and the two factors of $\mathrm i$ supply the minus sign.

Let X' be the real part of the slice function of Z, so $\mathbb E X'=y$. Testing the real overlap against the paired phases $\exp(\mathrm i \tau s)$ at its maximum gives $\mathbb E[s^2 X']\ge0$ by the second derivative. Flipping each single pair gives $0\le\mathbb E[1_{\{i\in I\}}X']\le y$; hence $\mathbb E[r X']\le y$. This proves the diagonal bound. The real rank-one comparison on these two coordinates implies (4) using $\lambda\ge1$, also clear if $t=0$.

Now repeat the first comparison with $D=.218<p_1$. Only the real bracket part at one needs a correction: add $(p_1-D)t^2$ to Q, and use (4). The remaining prices use $D>p_l$ for $l\ge2$. With this new Q, (3) is still necessary; for $x=0$ this means just $Q\ge0$ by taking c large. At $x=0,.48$ check strict negativity after multiplying by $1+y$, by degree-four Bernstein coefficients on $[K,K_0]$. Alternatively use 128 equal intervals with left endpoint for $-y$ in Q and right endpoint for the whole of (4), otherwise as for (3). This proves $k\le K$. Finally repeat the short maximizing comparison with $K_0$ replaced by K and $.48$ by $.476$ in that comparison, giving the short bound of (1).

## The gain

In any frame write $Z=X'+\mathrm iY$ in the pairing real structure after rephasing the constant to amplitude $a\ge0$. Use
$$
 u=\|Y_1\|,\qquad g_l=\frac{405-(16-l)(28-l)}{43},\qquad
 G=\sum_{l\ge2}g_l\|Z_l\|^2,\qquad V=V_*(K).
$$
Then $\|\iota_\omega Z\|^2=405+43(a^2-G)$. Here $Cg_2-1=H$ and $Cg_l-1\ge J$ from three on. Applying (2) with the improved constant to the real part and also adding the two component bounds gives
$$
 1-(1+A)a^2-V-CG\le\min(u^2,V).
$$

Let S be the real unit direction of $Y_1$ in pairing-preserving diagonal coordinates (any such direction if zero). By [K, (3)] at 16-subsets of 43 we have $\mathbb E S^4<g=2.941$, checking the negative slope and using $\sum d_i^4\ge1/43$. Independently reconstruct the affine function of that power sum from contrasts of sizes 1 and 21. Take $t=.26$ and put
$$
 c=1-t^2/2,\quad s=t-gt^3/6,\quad
 q=gt^4/4-(t^2/2-gt^4/24)^2 .
$$
Using the paired test $\exp(\mathrm i t S)$ in the underlying real Hilbert space gives
$$
 ca+su\le K+\sqrt{q(1-a^2-u^2)} . \tag{5}
$$
Indeed its real coordinates along 1 and $\mathrm i S$ are at least c and s by the cosine and sine Taylor inequalities. The squared remainder after subtracting $1+\mathrm i tS$ is at most $gt^4/4$ by the integral Taylor remainder. Projecting off the real constant removes at least $(t^2/2-gt^4/24)^2$ of this squared remainder by the upper Taylor bound for cosine. This proves (5) by Cauchy.

If the gain is above 382.62, on a cell $[l,h]\subset[0,K]$ containing a we need
$$
 r=1-(1+A)h^2-V-C(h^2+22.38/43)<\min(u^2,V).
$$
Over 2255 equal cells check either $r>V$ or $r>0$ and $s\sqrt r>K-cl+\sqrt{q(1-l^2-r)}$ by squaring with signs. This contradicts (5). The replay uses 4096 equal cells, $B=K-cl$ and
$$
 u\le\frac{sB+\sqrt{q[(s^2+q)(1-l^2)-B^2]}}{s^2+q}
$$
from (5) by the larger root (also sufficient for $su\le B$ since $B\le s\sqrt{1-l^2}$). Check the gain upper bound using h and the smaller of V and this squared upper bound. This proves (1).

# Variance bands

Set $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/43$, $p=40/301$, $\delta=\rho-\mu I$, $\Delta=\operatorname{Tr}\delta^2$, $S'=\operatorname{Tr}(D-pI)^2$. Read down the left then down the right. The columns on either side are $1000\gamma,1000\alpha,h,100x,10000t,100s_0$. A zero first entry means no upper bound.
$$
\begin{array}{rrrrrr|rrrrrr}
\gamma'&\alpha'&h&x'&t'&s'_0&\gamma'&\alpha'&h&x'&t'&s'_0\\\hline
0&1350&0&0&0&0&221&214&1657&156&-46&0\\
0&0&0&0&0&13300&214&207&1659&156&-47&0\\
1350&925&1436&171&550&0&207&200&1661&156&-49&0\\
925&680&1496&167&550&0&200&196&1663&156&-50&0\\
680&555&1537&164&550&0&196&189&1664&155&-50&0\\
555&488&1567&162&550&0&189&182&1666&155&-48&0\\
488&421&1584&162&-18&0&182&175&1668&155&-47&0\\
421&381&1602&161&-18&0&175&168&1670&155&-46&0\\
381&360&1613&160&-20&0&168&161&1672&154&-46&0\\
360&339&1619&159&-20&0&161&157&1674&154&-46&0\\
339&327&1625&159&-21&0&157&150&1675&154&-46&0\\
327&315&1628&159&-24&0&150&140&1678&154&-44&0\\
315&303&1632&159&-22&0&140&130&1682&153&-44&0\\
303&293&1635&158&-25&0&130&120&1685&153&-47&0\\
293&283&1638&158&-25&0&120&110&1689&153&-40&0\\
283&273&1640&158&-30&0&110&97&1694&152&-30&0\\
273&263&1643&158&-31&0&97&84&1699&152&-27&0\\
263&256&1646&157&-32&0&84&71&1704&151&-32&0\\
256&249&1647&157&-38&0&71&58&1709&150&-44&0\\
249&242&1649&157&-39&0&58&41&1716&149&-34&0\\
242&235&1651&157&-41&0&41&24&1727&148&-18&0\\
235&228&1653&157&-42&0&24&2&1740&147&-21&0\\
228&221&1655&156&-44&0&2&0&1767&143&-7&0
\end{array}
$$
The first two records cover $\Delta\ge1.35$ and $S'\ge133$ respectively with initial caps only. Otherwise take $S'\le133$ and the 44 closed bands $\alpha\le\Delta\le\gamma$. In each band we prove
$$
 D\preceq d I,\qquad d=(19264-h)/1849,\tag{6}
$$
and two shifted trace bounds.

# Bounds from the outside particle sectors

Fix $b\in\{3,4,5\}$ and split off $2b$ outside orbitals, leaving $n=43-b$ active pairs. Write $\xi$ for the sum of the active pairs. In the following table the entries are $b,100P,100t$. We will prove
$$
 \|\iota_\xi Z\|^2+t(\Omega-16b/43)\le P,\quad
 \Omega=\tfrac12\mathbb E_Z N_{\rm out}, \tag{7}
$$
where $N_{\rm out}$ counts outside particles.
$$
 \begin{array}{rrr}
 b & 100P &100t\\\hline
 3&37568&550\\
 4&36070&375\\
 4&36080&460\\
 4&36085&352\\
 5&34755&400
 \end{array}
$$

## First two coefficients

Let a polynomial on b phases be affine in each separately, with constant a and linear coefficients $c_i$. Its maximum absolute value on the torus is at least
$$
 |a|+\sqrt{\sum |c_i|^2}.
$$
Adjust phases so the coefficients in this assertion are nonnegative. Given a nonnegative unit vector d there are unit random phases with means $d_i$ and every squarefree moment of order at least two zero. Indeed for one variable take 1. Put $r=d_1,s=\sqrt{1-r^2}$ and take a fair random sign $\epsilon$. Use the phases
$$
 z_1=r+\mathrm i\epsilon s,\qquad z_j=(s+\mathrm i\epsilon r)w_j\quad (j>1),
$$
where w, independent of the sign, satisfies the same property for the remaining vector divided by s (any nonnegative unit direction if $s=0$). The mixed second moment vanishes since $\mathbb E[(r+\mathrm i\epsilon s)(s+\mathrm i\epsilon r)]=0$. Products involving two or more w factors have zero mean by induction. Average the polynomial taking d proportional to the linear coefficients if nonzero.

## Sector variables

Use the following ordered lists of indices $(u,j)$:
$$
 (0,0),(0,2),\ldots,(0,2b);\quad
 (1,1),(1,3),\ldots,(1,2b-1);\quad
 (2,0),(2,2),\ldots,(2,2b).
$$
Here j is the outside particle count. Use active primitive strings as in [R,K]. The first group uses active primitive degree zero; the second includes all odd primitive degrees; the third includes all positive even primitive degrees. Thus u is the least degree in the group.

Write $a_{uj},z_{uj}$ for the norms of these components of $A_0,Z$ respectively. They are nonnegative, and each list has sum of squares one. For either list $v=a,z$, with respective $r=8,16$ and $K_r=X,K$, we have
$$
 \sum_{i=0}^1\sqrt{\binom n{r-i}\bigg/\binom{43}r}\,v_{0,2i}\le K_r. \tag{8}
$$
Indeed expand the full paired overlap varying the outside pairs. Only the degree-zero active primitive contributes. Put the outside two-form of its $j=2$ projection in canonical coordinates and take independent phases as variables. The constant modulus and the Euclidean norm of the linear coefficients are the two terms of (8), by the binomial normalization. Apply the preceding estimate and (1).

We also have
$$
 \Omega=\sum_{uj}(j/2) z_{uj}^2=\sum_{uj} j a_{uj}^2,\qquad
 \sum_{j\ \mathrm{odd}}z_{1j}^2\le 2\sum_{j\ \mathrm{odd}}a_{1j}^2 .
$$
The first identity uses $R_1(Z)=2R_1(A_0)$ by norming [A]. For the second, write $A_0=E+O$ for its two parts of even and odd outside parity. Since $A_0^2=\sqrt F Z$, maximality under a phase on O implies $\operatorname{Re}\langle E^2,O^2\rangle\ge0$: compare with $E+\mathrm i O$, noting that EO is orthogonal to both squares. Test norming at O in one short slot. This gives
$$
 F\|O\|^2=\|O^2\|^2+\operatorname{Re}\langle E^2,O^2\rangle+2\|EO\|^2\ge2\|EO\|^2 .
$$
The odd part of $A_0^2$ is $2EO$, proving the claim.

## Testing norming on a paired active line

Let $f_m(i,j)=\binom{i+j}i\binom{m-j}i/\binom mi$. For three outside degrees $i,j,k$ summing to $2b$, use the following upper bound $B(i,j,k)$ on the squared norm of the volume trilinear form in the outside space.

* If a degree is zero or one take one, by complementation or multiplication by a unit vector.
* If all three are even take $f_b(i/2,j/2)$ by [C] and the paired formula (including permutation symmetry).
* If the sorted degrees are $2,r,s$ with r and s odd, use $f_{b-1}(1,(r-1)/2)$. Indeed diagonalize the unit two-form into pairs. Decompose the r-form by its set of singly occupied pairs with their choices of single orbitals. These sectors stay orthogonal under raising. Each has at least one single. Remove one specified single and its pair position; the remaining action is raising by a two-form of norm at most one on $2(b-1)$ orbitals and input degree $r-1$, so use [Q].
* Otherwise append a different new unit orbital to each odd input in a larger space. This preserves absolute volume and gives $f_{b+1}(\lceil i/2\rceil,\lceil j/2\rceil)$ by [C].

For even i test the first slot of an ordered triple against an active paired line times any unit outside i-form. Write $(r_0,r_1,r_2)$ for the ordered half-degrees of all three inputs. For outside counts $i,j,k$ the remaining two active primitive degrees must agree, say at l. Set
$$
 r=r_0-i/2,\quad s=r_1-(j+l)/2,\quad t=r_2-(k+l)/2,\qquad
 r+s+t=n-l .
$$
For feasible nonnegative integers the coefficient bounding the absolute volume divided by $\sqrt f$ is
$$
 C_l=\sqrt{\frac{B(i,j,k)}f
       \frac{\binom{n-l}{r+s}\binom{r+s}r^2}{\binom n r\binom{n-l}s}}
 =\sqrt{\frac{B(i,j,k)}f f_{n-l}(r,s)
       \binom{n-l}r\bigg/\binom nr}.
$$
To justify this, the active paired test is $\xi^r/(r!\sqrt{\binom nr})$. Multiplying the normalized s-th divided-power lift of a unit primitive by it yields the normalized $(r+s)$-th lift with exactly the binomial factor under the square root (in amplitude, the square root of that factor). Complement pairs this isometrically with the t-th lift of the same primitive degree, annihilating other degrees [K,R]. In orthonormal primitive bases related by this pairing, contract the corresponding outside forms, using $\sqrt B$ and Cauchy on the sum over basis vectors. The argument works also for odd primitive degree; the two bases can differ and no symmetric bilinear identification in odd degree is needed.

For each group take the largest coefficient over its allowed l, denoted by C below with the group specified by u. It is attained at $l=u$: check by enumerating primitive degrees, or use the expression $\binom{r+s}r\binom{r+t}r/\binom nr$ for the binomial factor, with s and t decreasing together. Cauchy combines the norms within each group. On replacing $A_2$ by its representation via $Z=*A_2$, complement outside counts $j\leftrightarrow2b-j$, preserving the active primitive degree.

Consequently we have the following two lists of inequalities, for even i from zero to $2b$:
$$
 \begin{aligned}
 a_{0i}&\le \sum_{u,j,k} C(8,8,27;i,j,k;u)\ a_{uj}z_{u,2b-k},\\
 z_{0,2b-i}&\le \sum_{u,j,k} C(27,8,8;i,j,k;u)\ a_{uj}a_{uk}.
 \end{aligned}\tag{9}
$$
Sum over $i+j+k=2b$ with $(u,j),(u,k)$ in the lists. Indeed take the supremum over the unit outside test on the paired line. Norming gives $\lambda$ times each left side, and $\lambda\ge1$. We used the norm of the entire sector in the upper bounds, without assuming independence of its components.

## Integer trees

For (7) maximize the quadratic
$$
 G=\sum_{u,j} z_{uj}^2
 \left[r(n-u-r+1)+t(j/2-16b/43)\right],\qquad r=16-(j+u)/2 .
$$
Indeed at outside count j the active lowering gain decreases with primitive degree, so its maximum in each group uses u. In particular G bounds the left side of (7).

Use **sectors86.jsonl.gz** in table order, records $[b,100P,100t,\text{tree}]$. Variables appear as the full a list and then the full z list. Subdivide only the two degree-zero groups $a_{0j},z_{0j}$ in that order, $p_0=2b+2$ coordinates. Begin with $[0,1]$ on each. Read a tree in preorder: $[i,10^8 q]$ splits coordinate i (zero-based) at a strict interior point q, left child first with both children including q. Longer records are leaves. On each box replace each linear amplitude x on $[l,h]$ in (8) and on the left of (9) by
$$
 \frac{x^2+lh}{l+h}\le x .
$$
This relaxes those constraints to quadratic ones. Preserve the original quadratic right sides in (9). Round the coefficients in (8) down and those in (9) up, to the lower grid point and the next higher grid point on grids of spacing $10^{-18}$ and independently $2^{-61}$.

At a leaf take each constraint in the form $Q_i\le c_i$ or $Q_i=c_i$ with homogeneous quadratic left side. Use the following multiplier order:

* Free: squared norms of the a and z lists, each equal to one, then $\sum(j/2)z_{uj}^2-\sum j a_{uj}^2=0$.
* Nonnegative: the odd mass inequality (z minus twice a), then (9) left minus right in increasing **left** outside count within each list, then (8) on a and z. Move all constants to the right.
* Nonnegative: $x^2\le h^2$ for all subdivided coordinates, then $-x^2\le-l^2$ in the same order.

Each leaf stores $[\eta,10^{11}\lambda_1,\ldots,10^{11}\lambda_{6+3p_0}]$, $\eta=0$ or 1. Verify
$$
 \eta(385\|z\|^2-G)+\sum_i\lambda_i Q_i\succ0,\qquad
 \eta(385-P)+\sum_i\lambda_i c_i<0
$$
by rational elimination in opposite orders and direct substitution. Thus $\eta=0$ rules out the box and $\eta=1$ proves (7) there. Across 3197 leaves, including 992 exclusions, there are 90650 positive pivots.

# Partial sums and ordering

Let g be a unit eigenmode of D at y. In canonical coordinates write $g=\sum_{i=1}^{43} a_i E_i$ with coefficients decreasing and nonnegative. Put $c_i=\sqrt y\,a_i$ and $S_j=\sum_{i\le j} c_i$. These are new local labels. Keeping just g in the spectral sum gives
$S_j^2\le\|\iota_{\xi_j} Z\|^2$ for $\xi_j=\sum_{i\le j} E_i$. In particular $S_j\le S_{43}\le\sqrt{382.62}$.

Let $p_i$ be the mean occupation of the two orbitals of pair i and $P_i=p_i-\mu$. Use $\sum P_i=0$, $\|P\|\le R=\sqrt{\gamma/2}$. Center the indicator of the first 39 positions to give e, set $N_0=39\cdot4/43=\|e\|^2$ and
$$
 \xi=\frac{e\cdot P}{R\sqrt{N_0}}\in[-1,1] .
$$
For each of 100 equal closed subintervals $[l,h']$ of this range set $a=\max(0,l,-h')$. Suppose $\xi$ is in the interval. For $1\le j\le40$ take $W=j(43-j)/43$, $B=\min(j,39)-39j/43$. Then
$$
 \sum_{i\le j}P_i\le T_j=R\min\left\{\sqrt W,\
 \frac{Bh'}{\sqrt{N_0}}+\sqrt{(1-a^2)(W-B^2/N_0)}\right\}
$$
by projection onto e and centered Cauchy as in [R]. For $j=38,39,40$ use all records of (7) with $b=43-j$:
$$
 S_j^2\le P+t T_j .
$$
Indeed $\Omega=16b/43-\sum_{i\le j}P_i$, and t is positive. Here P on the right is the scalar in (7), not the vector.

Suppose $y\ge d'$, where $d'=d$ or $d-.04$. For $1\le j\le37$ take $q=28,\tau=13/14,c_*=27/112$ and
$$
 F_y(z)=\frac{(z+\tau y)z(1-z)}
 {y^2[\tau+(1-\tau)z]-(2y-1)z^2}.
$$
Use [S, Theorem 1 and (2)]:
$a_i^2\le c_* /(y-1)$ and $a_i^2\le F_y(p_i)$. Put $z=\mu+T_j/j$. Then
$$
 S_j\le j\sqrt{d' F_{d'}(z)}\quad (z\le13/25),\qquad
 S_j\le j\sqrt{c_*d'/(d'-1)}\quad\text{otherwise}.
$$
As in [R] use the decrease of $yF_y$, the supporting tangent with positive slope and intercept (or independently concavity and positive derivative at $13/25$) and Cauchy. At $6\le b=43-j\le11$ use also
$$
 S_j^2\le(16-i)(j-15+i)+s(32b/43-2i-2T_j),
 \qquad s=(30-j-2i)/2,\quad 0\le i<b.
$$
The active lowering gains are bounded by the lines through adjacent even outside counts; check all primitive degrees in the replay. As $s<0$ the indicated direction of rounding is needed.

Round roots outward at spacings $10^{-12}$ and $2^{-46}$ respectively, with the adjacent lower grid point when required by sign. Use $R/\sqrt{N_0}$ as one root in the first bound on the projected component and include $j^2$ inside the root for $S_j$. In the replay compute $T_j/j$ directly including $(h')^2$ under the root and restoring the sign, with j outside the root for $S_j$.

Let $U_j$ be the least available bounds with $U_0=0$. Keep the sorting constraint at 39. For $z=c_{40}\in[0,U_{39}/39]$ use
$$
 S_j\le\min\{U_j,U_{39}+(j-39)z\}.
$$
As in [R] take decreasing slopes v of a concave majorant of these bounds. Use adjacent pooling at both endpoints and all knots of the minimum as a function of z. Independently cover the interval by bisection on demand, using the left endpoint before 39 and the right endpoint after 39, and maximum forward secants to the furthest maximizing indices. Some convex combination $\mathbb E v$ weakly majorizes c by interpolation of the bounds on each knot interval or by the cell enclosure. By summation by parts
$$
 y=\|c\|^2\le c\cdot\mathbb E v,\qquad
 y\le\mathbb E[\|v\|^2-\|v-c\|^2].
$$
At $d'=d$ all 193551 profiles have squared norm below d with minimum clearance rounded down in billionths 503513. The independent cover uses 17552 cells. Thus $y\ge d$ is impossible, proving (6).

For a band with $t\ne.055$ in the variance table take $d'=d-.04$. Let $J=\Gamma(\delta)/2$ on two-forms, using summed one-body action. We claim
$$
 \langle g,Jg\rangle\ge .0004-t-.9(d-y) \qquad(d'\le y\le d). \tag{10}
$$
Use the deficit argument of [R]. For entrywise $q=v^2$, $b=e\cdot q\ge0$ and scalar mean $\bar q$,
$$
 P\cdot q\ge L(v)=R\left[\frac{lb}{\sqrt{N_0}}-
 \sqrt{(1-a^2)(\|q-\bar q\mathbf 1\|^2-b^2/N_0)}\right].
$$
This time use the lower endpoint. The replay uses group means and within-group deviations for sizes 39 and 4. Put $\beta=.118,\ T=.0004-t$. Verify at all profiles
$$
 \max_i v_i^2\le.28,\qquad
 \|v\|^2+.28\beta^2 R^2-\beta L(v)<d-\beta d T .
$$
There are 176000 tests, minimum clearance in the latter divided by $\beta d$ rounded down in billionths 95610, and independently 21560 cells.

Indeed $c_i^2\le c_*d'/(d'-1)<.28$, so $|P\cdot(v^2-c^2)|\le2\sqrt{.28} R\|v-c\|$. Complete the square to get $y-\beta P\cdot c^2<d-\beta dT$. Thus $\langle g,Jg\rangle=P\cdot c^2/y$ exceeds $T-(1/\beta-T)(d-y)/y$. Check $1/\beta-T\le.9d'$ in each such band to obtain (10).

# A common matrix in the particle and hole tests

Use a row with $x>0$, and write $y\ge u$ for the two largest eigenvalues of D counting multiplicities. We prove
$$
 u\le x+\tfrac95(d-y). \tag{11}
$$
For the two corresponding orthonormal modes $g_i$ let $y_1=y,y_2=u$, $G_i=g_i[1]$ the skew split and $E_i=G_iG_i^*$. Take weights $w_1=1,w_2=v=3/4$. Define
$$
 \begin{aligned}
 E&=\sum w_i E_i,\quad P=\sum w_i y_i E_i,\qquad
 \mathcal F(X)=\sum w_i G_i X^t G_i^*,\\
 b&=1-2\mu,\quad s=1+v,\quad T=y+vu,\quad U=T+s b,\quad z_i=\operatorname{Tr}\rho E_i .
 \end{aligned}
$$
In particular $\mathcal F(I)=E$. Skew symmetry gives $\operatorname{Tr}(Y\mathcal F(X))=\operatorname{Tr}(X\mathcal F(Y))$ by transposition. For the direct test let $X=Z[1]$ and let L have rows $\sum_i w_i(\iota_{e_p}g_i)\wedge\iota_{g_i}Z$ at orbital p. For the hole test use $*Z$ in place of Z, calling the two matrices $X',L'$. Use Frobenius norms. The expansion in [D, proof of (1)] before optimizing the two scalar tests gives
$$
 \frac{\|L\|^2+\|L'\|^2}2\le
 \sum_i w_i^2[y_i+(z_i-z_i^2)/2]
 +\operatorname{Tr}(PE+E^2/2)
 -\tfrac12\operatorname{Tr}(\rho[E^2+\mathcal F(E)]) .\tag{12}
$$
Here $\mathcal F(E)$ is the matrix called $F_0$ in [D]. No Cauchy lower estimate on the two norms has yet been made.

We keep the entire orbital index:
$$
 XX^*=\rho,\quad X'X'^*=I-\rho,\qquad
 LX^*=P,\quad L'X'^*=P+E-E\rho-\mathcal F(\rho).
$$
Indeed a single mode contributes $G_i(Dg_i)[1]^*$ to the first cross product before weighting, by expanding the row inner products. On holes use $R_2(*Z)=D+I-\Gamma(\rho)$ and $(\Gamma(\rho)g_i)[1]=\rho G_i+G_i\rho^t$ instead. Here $\mathcal F(\rho)$ generally differs from $\mathcal F(E)$.

Set $a=T/16$, $h=U/27$, $B=(E-sI/m)/2$ and compare L with $(a I+B)X$, $L'$ with $(h I+B)X'$. Dropping the two squared differences gives the lower bound for the left in (12)
$$
 \begin{aligned}
 &aT+hU-2h\operatorname{Tr}(\delta E)
  +\operatorname{Tr} B[2P+bE-\delta E-\mathcal F(\delta)]\\
 &\qquad -(a-h)\operatorname{Tr}(B\delta)-\operatorname{Tr} B^2/2 ,
 \end{aligned}
$$
taking real parts where needed. Adding the tests makes the quadratic cost of B independent of $\rho$. Now
$$
 \operatorname{Tr}B[\delta E+\mathcal F(\delta)]
 =\tfrac12\operatorname{Tr}\delta[E^2+\mathcal F(E)]-(s/m)\operatorname{Tr}\delta E.
$$
The first term cancels the fluctuation part of the last trace in (12). Its mean part on the right is $-\mu\operatorname{Tr} E^2$, since $\operatorname{Tr}\mathcal F(E)=\operatorname{Tr} E^2$. The term with $2P+bE$ cancels the remaining traces up to the scalar contribution $s(2T+bs)/m$. Thus
$$
 \begin{aligned}
 T^2/16+U^2/27 &\le \sum_i w_i^2[y_i+(z_i-z_i^2)/2]
  +s(2T+bs)/m\\
 &\quad+\operatorname{Tr}(E-sI/m)^2/8+c(T)\operatorname{Tr}(\delta E),\\
 c(T)&=(3h+a)/2-s/m.
 \end{aligned}\tag{13}
$$

Suppose $x+9(d-y)/5\le u\le y\le d$. By [S], $E_1\preceq AI$, $E_2\preceq CI$, with $A=c_* /(y-1)$, $C=c_* /(u-1)$. Use the local notation
$$
 \begin{aligned}
 M(i,j)&=2[(i^2+2ij)A+j^2 C-(i+j)^2/m],\\
 h_0&=(4\mu-1)/2,\qquad i=c(T)-h_0,\quad j=v[c(T)-vh_0].
 \end{aligned}
$$
For nonnegative arguments M bounds the squared norm of $iE_1+jE_2$ after centering, by the trace two of each $E_l$ and positivity. Using $z_l=2\mu+\operatorname{Tr}(\delta E_l)$ and the tangent at $2\mu$ to the concave quadratic $(z-z^2)/2$ now gives
$$
 T^2/16+U^2/27\le
 y+v^2u+(1+v^2)\mu b+s(2T+bs)/m+M(1,v)/8+\sqrt{\gamma M(i,j)}. \tag{14}
$$
The sign $c(T)>h_0>0$ is checked throughout.

Exclude (14) on the triangle by rectangles as in [B]. Start at $y\in[(5x+9d)/14,d]$, $u\in[x,d]$. Crop by the two order constraints before testing a box. Use the lower endpoints on the left, the upper on the right with A,C evaluated at lower endpoints. Indeed $M(i,j)=2[(A-1/m)(i+j)^2+(C-A)j^2]$ is increasing in the nonnegative arguments for $C\ge A\ge1/m$ and also increases separately in A,C. Check the signs at lower endpoints. Round roots up at spacing $10^{-10}$ and bisect the longer side if needed, taking y first at ties. This gives 3730 nonempty accepted boxes.

Independently take $u_0=x+9(d-y)/5$. On this boundary T, U and also $y+v^2 u_0$ are decreasing in y. Use their separate endpoint extrema, bound A,C separately by their maxima and trisect y as needed. For $u=u_0+\epsilon$ the cap C decreases. The two arguments of M in the root increase by $\epsilon[c(v)-c(0)]$ times 1 and v respectively, viewing c as an affine function of T. The square root of M is a seminorm by the second expression above. Hence the right side of (14) increases by at most
$$
 \epsilon\left[v^2+2vs/m+[c(v)-c(0)]\sqrt{\gamma M(1,v)}\right].
$$
Check that this slope is below $2v(T/16+U/27)$ on the boundary, using root spacing $2^{-50}$. The boundary exclusions and slopes use 334 segments. This proves (11).

## Shifted traces

Use $a=0,.9$, $P=D-pI-aJ$ and $M=(d-p+at)^2$. We need
$$
 \operatorname{Tr}[P^2(D-xI)]\le M(d-x) .\tag{15}
$$
Here $\operatorname{Tr}J=0$, $\operatorname{Tr}J^2=42\Delta/2$, $\operatorname{Tr}DJ=31\Delta/2$ by [D]. Thus $\operatorname{Tr}P^2\le S'\le133$ since $42a\le62$. If $y\le x$ we are done. For $y>x$ let g be a unit top mode. We have
$$
 \|Pg\|^2\le (y-p)^2-2a(y-p)r(y)+a^2\gamma/[8(b-1)]\le M
$$
on the following intervals with lower endpoint b. The first inequality uses $r(y)\le\langle g,Jg\rangle$ and the second moment bound of [D], $\langle g,J^2g\rangle\le c_*\gamma/[2(y-1)]$.

* Use restoration $r(y)=y/28-\mu$ as in [D] on $[x,d]$ when $t=.055$ and on $[x,d-.04]$ otherwise. Split the interval at 4 and use the lower endpoint of each part for b. Check the endpoints by convexity.
* For $t\ne.055$ use (10) on $[d-.04,d]$, $r(y)=.0004-t-.9(d-y)$. For $a=.9$ the quadratic is concave with derivative $2(d-p)(1-.9a)+2a(t-.0004)>0$ at d. Check the upper endpoint. Independently isolate the required lower bound for $r(y)$ as in [B]. The zero shift is immediate.

Take the trace in an eigenbasis of D. With $s=(u-x)_+\le y-x$, by (11) and $133>M>9\cdot133/14$ in each band,
$$
 \operatorname{Tr}[P^2(D-xI)]
 \le(y-x-s)M+133s\le (d-x)M.
$$
This uses only the diagonal of $P^2$ in that basis.

# The final comparison

Read **active86.jsonl.gz** in table order, each record
$$
 [1000\gamma,1000\alpha,h,100x,10000t,100s_0,V',W',D',J',Y'] .
$$
Take the two numerator-denominator pairs of $V'=[476,1000,2255,10000]$ for the common short and last overlap bounds. Take the six initial caps in $W'$ as numerator-denominator pairs for $R_2(*A_i)$ then $R_2(A_i)$ in increasing order of i within each group. Verify using [A] as in [J]. Whenever $h>0$ replace the third cap by d.

Use [J, Integer comparison and controls] and [K, Spectral rows and full comparison] at $r=8$. Specifically start with the five norming equations, $F-f$, the constant 1 and
$$
 \operatorname{Tr}(R_{16}(A_0)R_{16}(A_1))-1=0
$$
since the inputs are identical unit vectors. Include the mixed weights and projections, two- and three-pair moves, self weights on $A_0,A_1,Z$, square projections, mixed matrices, removal matrices and the three cubic groups in the order of [J]. The one-pair sandwiches use both short donors into each other slot. There is no comparison of the first input's square against an assumed middle-cut bound.

For $x>0$ append (15) as right minus left at zero then $.9$. In all rows append $S'-s_0$ if $s_0>0$, then $\Delta-\alpha$ if $\alpha>0$. For the square trace use the same generators as in [B] with $D=R_2(A_2)-I+\Gamma(R_1(A_0)+R_1(A_1))$ by the norming equations and subtract $496p$ from $\operatorname{Tr}D^2$.

Multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'>0$. The first five multipliers are free. Read the rest as lower triangles by rows with reflection for trace pairing. A positive multiplier on the repeated-input equation is allowed since this row vanishes. Both calculations verify 38313 multipliers, 10575 positive definite blocks, 18027 positive pivots and 5336 exact zero coordinates including constants. Thus a strictly positive contribution from 1 plus nonnegative terms vanishes. The contradiction rules out every nonpaired maximizing Z. The paired trial and unitary invariance prove the theorem.

# Reproduction

Keep the earlier programs in this directory and both data files compressed. Use Python 3.10+ with assertions enabled. The gmpy2 library is optional for speed. Only the last supplementary check needs NumPy.

~~~sh
python3 -B verifyactive86.py
python3 -B replayactive86.py
python3 -B checkactive86.py
python3 -B checksectors86.py
python3 -B checkorbit86.py
~~~

The first two programs verify the proof inequalities by exact arithmetic. The controls include 25 complex polarizations, nine grouped projections over 1662 tuples, 36608 paired entries with ordinary caps, 1288 determinant moves, 276 cap differences at 95-digit precision, 44 shifted cases, one square-trace and 44 purity cases. They reject nine phase changes, 184 coverage changes, 92 multiplier changes and 100 sector-tree corruptions. They compare 246 sector coefficients and test 92 paired splitting probabilities, 510 phase moments and 30360 binomial normalizations. The last program checks the matrix identities numerically on 70 noncommuting examples and five paired inputs; these examples are not part of the proof.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/complete30.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/unequal32.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/sharp14.pdf).
* [H] [Two outside pairs and Yang pairing in 70 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/harmonic70.pdf).
* [D] [A joint particle and hole bound and Yang pairing at half filling](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/dual64.pdf).
* [J] [Every even cut from 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/joint90.pdf).
* [B] [Every unequal even split of 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/joint68.pdf).
* [R] [Every even cut from 88 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4d5da308f35979a27d3fa79bae0952311e483d0e/tilted88.pdf).
