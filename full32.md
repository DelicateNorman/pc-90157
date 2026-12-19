---
title: "Yang pairing through 32 fermions: the last five middle splits"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result and scope

Use ordinary exterior products over $\mathbb C^{2m}$, with the increasing determinants orthonormal and inner product linear in its second entry. For a unit $2n$-form $Z$ put
$$
 Z[j]_{I,J}=\langle e_I e_J,Z\rangle,\qquad R_j(Z)=Z[j]Z[j]^*
$$
where $|I|=j$, $|J|=2n-j$. Thus $\operatorname{Tr}R_j(Z)=\binom{2n}j$. Let $P_k$ be the unit normalization of $\omega^k$, $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$.

**Theorem.** For $28\le m\le32$ and $n=16$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{16}(Z))
 =f=\binom{16}8\binom{m-8}8\bigg/\binom m8.
$$
The maximizers are precisely $P_{16}$ up to phase and orbital unitaries. There is no restriction on the competitors. The exact values at trace $601080390$ are
$$
\begin{array}{r|r@{/}l}
 2m &\multicolumn{2}{c}{f}\\\hline
 56&83980&161\\
 58&406980&667\\
 60&468996&667\\
 62&3595636&4495\\
 64&8090181&8990
\end{array}
$$

**Corollary.** For $1\le r<n<m$ and $n\le16$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
 =\binom nr\binom{m-n+r}r\bigg/\binom mr .
$$
Indeed [C] covers $n\le15$. At $n=16$ use [U] for every unequal cut, [Y] for the middle cut with $17\le m\le27$, the theorem for $28\le m\le32$, and [P] for $m\ge33$. This is a partial result for the general conjecture [Q]; compare the asymptotic result [F].

The new spectral estimate uses **three** modes of the two-body density. A bound on the third eigenvalue limits how much of the squared trace can contribute at the second eigenvalue. This lets us use the same cubic cutoff in all five dimensions. The proof uses the earlier results linked at the end as lemmas. Decimal bounds are rational.

# Norming and pairing tests

Assume a nonpaired $Z$ maximizes the expression in the theorem. As in [P,T], in the exterior volume bracket take the three norming inputs of half-degrees $(8,8,m-16)$ with signed conjugate complement $*Z$ in the last position. Indeed the variational characterization of the split maximizes over the other two. Symmetric bilinear polarization for fixed $Z$ allows equal short inputs $B$. All slots remain norming under independent variations. With suitable phases,
$$
 B^2=\lambda\sqrt f\,Z,\quad F=\lambda^2 f,\quad
 \lambda\ge1,\qquad 2R_1(B)=R_1(Z).
$$
Here $F$ is the squared maximum volume coefficient. The trial follows from $\|P_8^2\|^2=\binom{16}8^2\binom m{16}/\binom m8^2=f$, and the last identity follows from the norming equations [S]. Moving one, two or three pairs from a short slot to the other uses [U]; moving to the last uses [C]. Neither assumes the middle bound at this dimension.

Write $\iota$ for adjoint multiplication. We first prove in every pairing frame
$$
 |\langle P_{16},Z\rangle|\le K,\qquad
 |\langle P_8,B\rangle|\le X,\qquad
 \|\iota_\omega Z\|^2\le U .\tag{1}
$$
Use the tables
$$
\begin{array}{r|rrrrr}
m&K&X&U&\sigma&D_*\\\hline
32&.254&.411&226.95&.505&.571\\
31&.264&.406&213.62&.495&.571\\
30&.275&.400&200.29&.483&.571\\
29&.287&.395&187.25&.470&.569\\
28&.301&.390&174.50&.454&.566
\end{array}
\qquad
\begin{array}{r|rrrr}
m&C&d_*&10^6\epsilon&L_0\\\hline
32&1.09&2.829&30&.31575\\
31&1.09&2.783&25&.31585\\
30&1.09&2.733&20&.31830\\
29&1.10&2.679&16&.31850\\
28&1.12&2.619&12&.31745
\end{array}
$$

## Last overlap

Use the signed comparison [T, (2)–(5)] with the matrices of [P, Signed comparison]. Put
$$
 p_i=\binom8i/\binom{m-8}i,\quad c_i^2=p_i\binom{m-16}i/\binom{16}i,\quad
 p=p_1,\quad \kappa=\frac{m(m-1)}{30(m-8)} .
$$
We use $1\le i\le8$ and $c_i>0$. These levels and the adjacent output levels in the tangent products exist since $m-16\ge12$. Absent higher levels contribute zero. The primitive identities and reflection argument of [T] use only these products and variation of the paired frame. In particular the second-level tangent map is still $\mathrm i$ times a pairing-real self-adjoint operator. Keep the **difference** of the two weights for its cross term.

For clarity, to contradict maximal paired overlap $y>K$ with $y\le p$, one needs to bound the two norming columns strictly below one in joint operator norm. Freeze
$$
 W_y=(1+y)\operatorname{diag}(1+y,p+y,y-p_2,y+p_2,y-p_3)^{-1},
 \qquad q_y=\frac{\sqrt{(1-y)(p-y)}}{1-\kappa y}
$$
at $K$. We have $(p_2+c_2^2)/(1-c_2^2)<K<p$ and $\kappa p<1$. The five weights and the difference of weights three and four are nonincreasing. For monotonicity of $q_y$ here use
$$
 1+p-2\kappa p+[\kappa(1+p)-2]y>0
$$
at zero and $p$. Indeed the derivative of its square is minus this expression divided by $(1-\kappa y)^3$. This avoids requiring $2\kappa p<1$.

Use the three transitions of [P] in each column, checking their tail from level three on against $\sigma$. Use [P]'s upper grids $10^{-10}$ and $2^{-56}$, checking the tail Gram by elimination and independently a positive vector. With $A,B',C'$ exactly as in [P], check
$$
 (1-t)^2A-t(1-t)C'+t^2 B'\succ0 \quad (0\le t\le1).
$$
Test the leading minors by scalar Bernstein coefficients with midpoint subdivision, at most 16 cells per minor, and independently the coefficient matrices on closed intervals. The latter takes $5,4,4,5,5$ cells in descending order of $m$. In particular $A$ is strictly positive diagonal. Thus the required norm is impossible by [T], also for $p<y<1$ by the first column alone. Equality $y=1$ would mean $Z$ paired. This proves the bound $K$.

## Components, short overlap and lowering

On uniform 16-subsets $I$ of $m$ let $s=\sum_{i\in I}d_i$ with $\sum d_i=0,\sum d_i^2=1$. Set $\nu=16(m-16)/(m(m-1))$, $S=s/\sqrt\nu$. Put $H=C(m-2)/m-1$, $J=C(2m-6)/m-1$, $V=(K+\epsilon)^2/L_0$. For either real component $T$ of any rephasing of $Z$, use [R, One real component] as in [P]:
$$
 \|T_1\|^2\le V+.13\|T_0\|^2+H\|T_2\|^2+J\sum_{i\ge3}\|T_i\|^2 .\tag{2}
$$
Here $T_i$ denotes the primitive level. For $\max |d_i|\ge.70$, the sign $2\,1_{\{i\in I\}}-1$ has mean $32/m-1\ge0$. Thus the right side in the single-coordinate estimate for $2\sqrt\nu |d_i|\|T_1\|$ is $(32/m)K$. Check $4\nu(.70)^2>L_0(32/m)^2$.

Otherwise use the polynomial $P$ with coefficients **initial** in **full32params.py** in ascending powers divided by $10^{13}$, approximating $\sin(1.66s)$ within $\epsilon$ on $|s|\le d_*$. Check $16(m-16)/m<d_*^2$. With $N_i$ squared norms of slice projections, verify
$$
 (\mathbb E[SP])^2-N_0(P)/.13-N_2(P)/H-\sum_{i\ge3}N_i(P)/J>L_0.
$$
Use the same four-draw test as in [P] at cutoff $.70$ with degree 20 per variable after marked expansion and independently degree 22 after Newton expansion. The first lower bounds in billionths are
$$
 315854884,\ 315986287,\ 318437823,\ 318623051,\ 317591892.
$$
The error checks likewise use degree 28 Taylor with Bernstein bounds on 64 equal intervals and independently degree 32 translated coefficients on 232 equal intervals.

For the common short input take its maximizing frame, with paired coefficient $x\ge0$ real and last coefficient of real part $y$. Use the second comparison of [A] with (2), **without** the initial short cap of [K]. Take
$$
\begin{aligned}
 B_1&=c_1^2/(D_*+p),\qquad B_i=c_i^2/(D_*-p_i)\quad(2\le i\le8),\\
 \theta&=\min\{(B_1-B_2)/(1+H),(B_1-\max_{i\ge3}B_i)/(1+J)\},\\
 M(y)&=(B_1-\theta)(1-y^2)+\theta(V+.13y^2).
\end{aligned}
$$
The conditions $D_*>p$, $0<\theta<B_1$, $V+1.13K^2<1$, $KB_1<2X^2$ permit the positive multiplier $M(y)/[x(1-y)]$ at $x\ge X$ as in [P]. Hence
$$
 [D_*+(1-D_*)x^2-y]M(y)-x^2(1-y)^2\ge0 .
$$
At $x=X$ and $x=1$ check strict negativity throughout $[-K,K]$ by cubic Bernstein coefficients on 64 equal intervals and independently by separate extrema on 4096 equal intervals. This contradicts the inequality by affinity in $x^2$.

Finally put $b_0=15(m-16)$ and let $a$ be the absolute paired coefficient of $Z$ in any frame. For
$$
 G=\sum_{i=2}^{m-16}\frac{b_0-(16-i)(m-15-i)}m\|Z_i\|^2
$$
the squared lowering norm is $b_0+m(a^2-G)$. As in [P], add (2) on both components to obtain $1\le1.13a^2+2V+CG$. Check
$$
 b_0+m[K^2-(1-1.13K^2-2V)/C]<U.
$$
This gives (1).

# From three outside pairs to a spectral cap

Take $b=3$ outside pairs, $\xi$ the sum of the active $m-3$ pairs and $\Omega$ half the expected outside particle count in $Z$. We have
$$
 \|\iota_\xi Z\|^2+1.40(\Omega-48/m)\le P \tag{3}
$$
on all of $[0,3]$ for $\Omega$. Use the following table; $S_0$ is a cutoff on a squared trace, and $w$ will bound the third eigenvalue.
$$
\begin{array}{r|rrr|rr|rr}
m&100P&\text{leaves}&\text{excluded}&h_1&h_2&S_0&100w\\\hline
32&21840&37&12&815&826&96&358\\
31&20490&25&9&749&757&98&350\\
30&19150&21&8&676&687&106&342\\
29&17810&16&6&597&609&116&334\\
28&16460&14&6&515&524&108&326
\end{array}
$$
Read **sectorsfull32.jsonl.gz** as $[m,3,140,100P,\text{tree}]$. Apply exactly the three-outside-pair comparison of [P, Active pairings] and [B], with $K,X$ from (1). Thus use active primitive groups zero, one, positive even, and odd at least three. The norming tests use $(8,8,m-16)$ or $(m-16,8,8)$, reversing outside counts for the long input. Use both degree-zero and degree-one active tests, the four Cauchy estimates and derivative chord for the square terms, and the full mean interval. There are no tests requiring four or six outside pairs. The same closed-child trees and prices of [B] with the parameters above verify (3) by lower-rounded elimination and by positive-vector witnesses in 113 leaves, of which 41 are exclusions.

Set
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad
 \mu=16/m,\quad \delta=\rho-\mu I,\quad
 \Delta=\operatorname{Tr}\delta^2,\quad p=\frac{240}{m(m-1)},\quad
 S'=\operatorname{Tr}(D-pI)^2.
$$
The first two records per dimension below exclude $\Delta\ge2.30$ or $S'\ge S_0$ using just the initial caps. Hence take $S'\le S_0$ and use the two closed bands
$$
 (\alpha,\gamma,h)=(.25,2.30,h_1),\quad (0,.25,h_2),\qquad
 \alpha\le\Delta\le\gamma .
$$
We claim in each band
$$
 D\preceq dI,\qquad d=16-240/m-h/m^2. \tag{4}
$$

Indeed suppose $y\ge d$ is an eigenvalue with unit eigenmode having decreasing canonical coefficients $a_i\ge0$. Let $S_j=\sum_{i\le j}\sqrt y\,a_i$. Use [P, Partial sums with one sorting constraint] with $k=m-3$, $T_j=\sqrt{\gamma j(m-j)/(2m)}$, $\tau=1-2/(m-15)$ and $c_*=(m-16)/(4(m-15))$. Use precisely these bounds $S_j\le U_j$, $U_0=0$:

* For $j>k$ use $\sqrt U$. At $j=k$ use $\sqrt{P+1.40 T_j}$ from (3), since $48/m-\Omega\le T_j$ by Cauchy on centered occupations.
* For $j\le k$ use also the single-mode estimate [D,P] at $z=\mu+T_j/j$. If $z>13/25$ take $j\sqrt{c_*d/(d-1)}$. Otherwise take
$$
 j\sqrt{\frac{d(z+\tau d)z(1-z)}
 {d^2[\tau+(1-\tau)z]-(2d-1)z^2}} .
$$
Always use the minimum where two bounds apply. Since $k\le29$ there are no lines from adjacent outside counts in this test.

Take $l=\sqrt y\,a_{k+1}\in[0,U_k/k]$ and cap the list further by $U_k+(j-k)l$ from sorting. Use the same two checks and grids of [P]. The decreasing slopes obtained by pooling have squared norm strictly below $d$ at all 310 knots including endpoints, with least gap rounded down in billionths 337407. Between knots interpolation still gives weak majorization. Independently maximum secants on 28 closed cells give the same strict comparison. This contradicts $y\ge d$ by summation by parts and Cauchy.

# A three-mode comparison

We give the details since the use of the third mode changes the spectral argument. All eigenvalues are counted with multiplicity.

## A necessary inequality

Let $y_i>1$ be the selected eigenvalues with orthonormal two-form eigenmodes $g_i$. Put $G_i=g_i[1]$, $E_i=G_iG_i^*$, $z_i=\operatorname{Tr}\rho E_i$. For weights $0<v_i\le1$ use
$$
\begin{aligned}
 s&=\sum v_i,\quad T=\sum v_i y_i,\quad b=1-2\mu,\quad U'=T+bs,\\
 E&=\sum v_i E_i,\qquad h_0=(4\mu-1)/2,\qquad
 c(T)=(T/16+3U'/(m-16))/2-s/m .
\end{aligned}
$$
In particular $b$ can be negative. We use the following form of [A, (13)]:
$$
\begin{aligned}
 T^2/16+U'^2/(m-16)\le{}&
 \sum v_i^2[y_i+(z_i-z_i^2)/2]+s(2T+bs)/m\\
 &+\operatorname{Tr}(E-sI/m)^2/8+c(T)\operatorname{Tr}(\delta E).
\end{aligned}\tag{5}
$$
To see why this holds for any number of modes, use [H, A joint orbital inequality], before taking scalar lower bounds in the proof of its (1). With
$P'=\sum v_i y_i E_i$ and $\mathcal F(X)=\sum v_i G_i X^t G_i^*$,
the average of the two squared test-list norms is bounded above by
$$
 \sum v_i^2[y_i+(z_i-z_i^2)/2]
 +\operatorname{Tr}(P'E+E^2/2)
 -\operatorname{Tr}(\rho[E^2+\mathcal F(E)])/2 .
$$
The cross products of the lists against the respective one-orbital splits $Z[1],(*Z)[1]$ are $P'$ and $P'+E-E\rho-\mathcal F(\rho)$ by the single-mode identities of [A], summed linearly. Compare the lists to these splits multiplied on the left by
$$
 (T/16)I+B',\qquad (U'/(m-16))I+B',\qquad B'=(E-sI/m)/2.
$$
Dropping the two squared differences gives (5) by the expansion [A, (12)–(13)]: the quadratic cost of $B'$ is $\operatorname{Tr}(B'^2)/2$ since the two orbital densities sum to $I$, and
$$
 \operatorname{Tr}B'[\delta E+\mathcal F(\delta)]
 =\tfrac12\operatorname{Tr}\delta[E^2+\mathcal F(E)]-(s/m)\operatorname{Tr}\delta E
$$
cancels the fluctuation term. This uses trace symmetry of $\mathcal F$ and no commutativity of the densities.

Take the modes in decreasing order of $y_i$. For nondecreasing caps $A_i\ge1/m$ on $E_i$ in operator norm put
$$
 M(r)=2\left[\sum_i A_i r_i\left(r_i+2\sum_{j>i}r_j\right)
                  -\bigg(\sum r_i\bigg)^2/m\right].
$$
For $r_i\ge0$ this bounds the squared centered Hilbert-Schmidt norm of $\sum r_i E_i$: $\operatorname{Tr}E_i=2$ and $\operatorname{Tr}(E_i E_j)\le2A_i$ for $j\ge i$. Moreover $M(r)$ is the sum over $i$ of $2(A_i-A_{i-1})(\sum_{j\ge i}r_j)^2$ with $A_0=1/m$. Thus its square root is a seminorm and is increasing coordinatewise on the positive orthant. Use [D] to take $A_i=c_* /(l_i-1)$ for ordered lower bounds $l_i>1$ on $y_i$, checking $c_* /(d-1)>1/m$.

Where $c(T)\ge h_0>0$, set $r_i(T)=v_i[c(T)-h_0v_i]$. Taking the tangent to $(z-z^2)/2$ at $2\mu$ in (5), then using $\Delta\le\gamma$ and Cauchy gives
$$
\begin{aligned}
 T^2/16+U'^2/(m-16)\le{}&
 \sum v_i^2(y_i+\mu b)+s(2T+bs)/m\\
 &+M(v)/8+\sqrt{\gamma M(r(T))}.
\end{aligned}\tag{6}
$$
Only apply this test after checking $c(T)\ge h_0$ and $U'>0$ at the lower endpoint.

## Bounding the trace

Write $y\ge u\ge q$ for the three largest eigenvalues. First exclude $q\ge w$. Indeed use the top three modes with all $v_i=1$, $l_i=w$. Then $3w\le T\le3d$, and (6) involves only $T$. The interval checks below give a strict contradiction.

We claim
$$
 \operatorname{Tr}[(D-pI)^2(D-2I)]\le B=(d-p)^2(d-2). \tag{7}
$$
Here $p<1<2<w<d$. If $u\le2$ only the top mode can contribute positively; (4) suffices. Otherwise for any $a\ge2$ with $a\ge q$, the left side of (7) is at most
$$
 (y-a)(y-p)^2+(u-a)(u-p)^2+(a-2)S_0 . \tag{8}
$$
Indeed subtract $(a-2)S'$ before bounding the remaining terms in the eigenbasis of $D$. In particular $a=\min(w,u)$ is allowed. This is where the third mode helps: only the actual first two squared deviations can be charged above $w$. We check (8) against $B$ or exclude the pair by (6) at weights $(1,3/4)$.

## First calculation

Round square roots up to the next multiple of $10^{-12}$. For the third mode bisect the interval $[w,d]$ for $T/3$ on demand. Use the lower endpoint for $T,U'$ on the left of (6) and the upper for the right. The sum of the $y_i$ on the right is $T$, and the caps always use $w$, **not** the lower bound on the mean. There are 60 accepted intervals in the ten bands.

For the pair start with $[2,d]^2$. On a rectangle $y\in[l,r],u\in[t,j]$ crop to $l\ge t$ and $j\le r$ by increasing $l$ to at least $t$ and decreasing $j$ to at most $r$; skip empty boxes. Use $a_-=\min(w,t)$ and $a_+=\min(w,j)$. Check whether
$$
 (r-a_-)(r-p)^2+(j-a_-)(j-p)^2+(a_+-2)S_0\le B .
$$
This bounds (8) with $a=\min(w,u)$. Otherwise attempt to contradict (6) using lower endpoints for the left side and for the two cap arguments $l_i$, upper endpoints for the remaining quantities on the right. When neither works bisect the longer side, taking $y$ first at ties. This gives 305 boxes using (8) and 347 using (6).

## Independent calculation

For fixed caps, let $T_0$ be a lower bound. In the equal-weight test use $T_0=3w$. For the pair with $y\ge Y$, $u\ge l$, $Y\ge l$, take $T_0=Y+3l/4$ and caps from $Y,l$. Bound $\sum v_i^2y_i$ by $T$ in the first test, by $T-3l/16$ in the second. To exclude all $T\ge T_0$, check strict reverse inequality in (6) at $T_0$ with that substitution. Check also, at $T=T_0$,
$$
 2[T/16+U'/(m-16)]>
 1+2s/m+\tfrac12[1/16+3/(m-16)]\sqrt{\gamma M(v)} .
$$
This works since the left side of (6) is convex and the seminorm triangle inequality bounds the increase of the last term on the right by the slope of $c$ times $\sqrt{\gamma M(v)}$. Round roots upward at $2^{-55}$.

For $u\in[l,r]$ use $a=\min(w,r)$ in (8). At $y\le Y$ this gives the upper bound
$$
 (Y-a)_+(Y-p)^2+(r-a)(r-p)^2+(a-2)S_0 .
$$
Start with $[l,r]=[2,d]$. If this bound works at $Y=d$, accept. If it fails at $Y=l$, try excluding the whole cell by the preceding test with $Y=l$. Otherwise bisect $[l,d]$ sixteen times retaining the largest successful lower endpoint $Y$, and try to exclude $y\ge Y$. If needed trisect $[l,r]$ and restart on each closed child. The calculation uses 72 accepted cells. This proves (7).

# Terminal comparison

Read **full32.jsonl.gz**, four records for each $m$ in descending order. The fields are
$$
 [m,1000\gamma,1000\alpha,h,100x,100s_0,V',W',D',J',Y'].
$$
The first two records have $\gamma=h=x=0$, with $(\alpha,s_0)$ respectively $(2.30,0)$ and $(0,S_0)$. Next use the two bands in the order given, with $x=2,s_0=0$. Use exactly [P, Integer contradiction] and [J], with the following details:

* $V'=[10000X,10000K]$. Verify the six initial caps $W'$ by [S, (4)] in creation then removal order at half-degrees $(8,8,m-16)$ with overlaps $X,X,K$. Replace the third cap by $d$ in the two bands. The third input is $A_2=*Z$.
* Use the five norming equations, $F-f$, the constant one, and $\operatorname{Tr}(R_{16}(B)^2)-1=0$. Then use the mixed weights and projections, two- and three-pair moves, self weights, square projections, mixed matrices, removal matrices and three cubic groups with both short donors. For the last self weights and projections use the smaller side, now $A_2$ of degree $2m-32$ (also use $A_2$ at equality of sizes). No binomial extension of its self traces is needed. The cubic generators still express $D=R_2(A_2)-I+\Gamma(\rho)$, $\Gamma$ denoting summed one-body action.
* In each band append (7), right minus left, twice as in [P]; the two positive prices add. Append $\operatorname{Tr}D^2-496p-s_0$ when $s_0>0$. As shown in [P, Correction], this is $S'-s_0+16p(m-16)/(m-1)$ and is nonnegative whenever $S'\ge s_0$. Finally append $\Delta-\alpha$ for $\alpha>0$. Indeed the squared trace of $R_1(A_2)$ minus $2(m-16)^2/m$ equals $\Delta$.

Multiply entries of $Y'$ outside the zero-based list $J'$ by $D'>0$. The first five multipliers are free. The others are lower triangles by rows with reflection for trace pairing. Check strict positive definiteness and exact cancellation of the linear combination in all coordinates including the constant. Independently use transfer coordinates and reverse elimination. Both checks give 16515 multipliers, 4455 positive definite blocks, 7695 positive pivots and 2280 exact zero coefficients. This is impossible since the constant one has strictly positive price and all other contributions are nonnegative. Thus a nonpaired maximizer does not exist. Compactness, the paired trial and unitary invariance prove the theorem.

# Reproduction

Keep the previous papers and programs in the same directory, and both data files compressed. Run with Python 3.10+ and assertions enabled. The first two commands verify the proof by exact arithmetic. The earlier programs for active sectors, sorting and terminal rows are used with five disjoint sets of new parameters. The optional gmpy2 library speeds up rational calculations. The last command uses NumPy for the numerical orbital examples.

~~~sh
python3 -B verifyfull32.py
python3 -B replayfull32.py
python3 -B checkfull32.py
python3 -B checkmodesfull32.py
~~~

Additional checks include 560 determinant moves, 120 initial caps at 95-digit precision, 680 sector coefficients and 100 paired splitting probabilities. They reject 130 changes in the sector tests, 45 in the phase calculations, 80 in coverage and 40 in multipliers. There are 585 rational spectral comparisons including ties, with 108 detections of a missing second-mode term. Direct orbital calculations on complex inputs check 96 noncommuting examples. These are controls, not the basis for any inference from small samples. Numerical optimization was used to find candidate parameters and multipliers.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8 and the discussion following it.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), including the lemmas cited there:

* [A] [The middle split in 86 orbitals](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/active86.pdf).
* [R] [Every even cut from 88 orbitals](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/tilted88.pdf).
* [J] [Every even cut from 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/joint90.pdf).
* [K] [The degree-11 polynomial and primitive levels](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/kernel32.pdf).
* [S] [Caps at order two and shared third moments](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/six231.pdf).
* [C] [All even cuts through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/complete30.pdf).
* [U] [All unequal even splits of 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/joint68.pdf).
* [D] [The single-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/sharp14.pdf).

* [B] [Mixed phases and the middle split in 82 orbitals](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/middle82.pdf).
* [T] [Signed tangent comparison and the middle split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/middle80.pdf).
* [P] [The middle split in even dimensions 66 through 78 and a lower trace correction](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/range66.pdf).
* [H] [A joint orbital inequality and the unequal split at half filling](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/dual64.pdf).
* [Y] [Two ranges for thirty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/782d8633f976c0aa797d07b77a10bed83844187b/thirtytwo.pdf).
