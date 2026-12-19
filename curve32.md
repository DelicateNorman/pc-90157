---
title: "Curvature of the pairing orbit and every even cut of 32 fermions from 94 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge47$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $m=47$ here. With [H] for $m\ge48$ and [T] for $17\le m\le27$, the remaining gap for this all-cut assertion at 32 particles is $28\le m\le46$. The general question remains open.

The new estimates use a curve of pairing powers in two ways. In a basis of maximal overlap the second derivative controls the first primitive level. In an arbitrary basis the difference of the two opposite points of a curve bounds that level even when the overlap is small. The two estimates refer to different choices of basis.

# Norming and level coordinates

Set $m=47$. For $4\le r\le8$ take half-degrees $j=(r,16-r,31)$. Let $F$ be the largest squared modulus of the volume coefficient of $A_0 A_1 A_2$ for unit complex forms of degrees $2j_i$. Products are wedges. Let $f$ be the value at normalized powers of a common pairing form; this is the right side of the theorem. For fixed $A_2$ the maximum over the first two slots is the largest squared singular value of the split of $Z=*A_2$, with signed conjugate complementation. Thus every maximizing state is covered. For paired $Z$ this value is exactly $f$ by the primitive split spectrum [S].

Choose any of these five cuts with largest $F/f$ and suppose a nonpaired $Z$ maximizes there. At $r=8$ use $A_0=A_1$ by polarization with $Z$ fixed [S]. Normalize the volume to $\lambda\sqrt f$ with $\lambda\ge1$. Each input is norming in its own slot, since the functional with the other two fixed attains its norm. In particular the hypotheses used in [A] apply. The triple is not simultaneously paired.

We need sharper estimates for $r=7,8$ only. Write $P_i$ for the unit paired power of half-degree $i$ in a volume-preserving orbital basis; any basis can be so adjusted by a common phase without changing absolute overlaps. Write $\omega$ for the sum of the 47 pairs. Use the isometric primitive levels of [F,L]: level $l$ on degree $2i$ consists of the images of primitive $2l$-forms $B$ under
$$
 U_{i,l}(B)=\frac{\omega^{i-l} B}{(i-l)!\sqrt{\binom{47-2l}{i-l}}},\qquad
 \iota_\omega B=0,\quad 0\le l\le\min(i,47-i).
$$
Here $\iota$ denotes adjoint multiplication. Choose common orthonormal coordinates on each primitive space so that $[B C\,\omega^{47-2l}/(47-2l)!]$ is the bilinear dot product, brackets taking volume coefficient. Denote the level coordinates of the inputs by $z_{0l},z_{1l},w_l$, using zeros at missing levels. Write $u_0,u_1,v$ for their level-zero coefficients, and
$$
 p_l=\binom{j_0}l\bigg/\binom{47-j_0}l,\quad
 q_l=\binom{j_1}l\bigg/\binom{47-j_1}l,\quad
 h_l=\binom{31}l\bigg/\binom{16}l\qquad(1\le l\le j_1).
$$
Testing each norming equation on its paired power gives
$$
\begin{aligned}
 \lambda\bar u_0&=u_1 v+\sum_l\sqrt{q_l h_l}\ z_{1l}\cdot w_l,\\
 \lambda\bar u_1&=u_0 v+\sum_l\sqrt{p_l h_l}\ z_{0l}\cdot w_l,\\
 \lambda\bar v&=u_0 u_1+\sum_l\sqrt{p_l q_l}\ z_{0l}\cdot z_{1l}.
\end{aligned}\tag{1}
$$
Only equal levels pair against a paired power [L]; inserting the isometries gives the displayed factors. The sums use positive levels.

At a basis maximizing the absolute paired coefficient of a given input, with that coefficient rephased to be real nonnegative, the real part of its level-one coordinates vanishes. This is the tangent argument of [F]: the special unitary orbit of $\omega$ has tangent space the real first primitive space in these bracket coordinates, and differentiation of a power gives a nonzero real multiple of its lifted tangent. The dimension or degree restriction $m\ge6k$ in [F] was used in solving its inequalities, not in this tangent argument.

## The short overlap at the repeated cut

At $r=8$ first maximize the paired coefficient of $A_0=A_1$ and make it real positive (the zero maximum needs no estimate). Use inverse square phase on $A_2$. With $s=8/39$, $X=(1-s)/(1+s)=31/47$, we have
$$
 |\langle P_8,A_0\rangle|\le X\qquad\text{in every basis}. \tag{2}
$$
Indeed, in this frame write $x=u_0=u_1$, $y=\operatorname{Re}v$. If $x>X$, then $2x+y>0$ since $X>1/2$, and $x<1$ since a paired repeated input forces $Z$ paired by norming. The quadratic test [F, (3),(4)] with $(a,b,c)=(1-2s,1,1)$ remains valid: $a\ge s$, $a+s=1-s$, and $a-p_l\ge2p_l h_l$ for $2\le l\le8$. The last comparison follows at level two and then by monotonicity of $p_l$ and $p_l h_l$. Thus
$$
 0\le 2(1+s)(x-1)(x-X)-\tfrac12(y-2x+1)^2<0 ,
$$
which is impossible. This verifies the needed extension directly at $m=47$.

# Two estimates from phase curves

We give the normalization explicitly since the bracket real structure and the real coefficients on pair determinants differ by a factor of $\mathrm i$ at level one.

Let $J e_{2j-1}=e_{2j}$, $J e_{2j}=-e_{2j-1}$, and let $\mathcal J$ on two-forms be induced by $a\mapsto J\bar a$. On primitive two-forms the bracket is $-\langle\mathcal J B,C\rangle$ [P, Extracting a real direction]. Thus vectors with purely imaginary bracket coordinates are fixed by $\mathcal J$. A unit primitive two-form fixed by $\mathcal J$ can be written, preserving $\omega$, as
$$
 B=\sum d_j e_{2j-1}e_{2j},\quad d_j\in\mathbb R,\qquad
 \sum d_j=0,\quad\sum d_j^2=1 .
$$
Indeed, as in [P], the skew matrix $G$ of the form satisfies $J\bar G J^t=G$. The Hermitian $GJ$ commutes with $a\mapsto J\bar a$; diagonalize in orthonormal pairs related by that map. The basis change preserves the pairing and hence its top power. All forms fixed by $\mathcal J$ have real coefficients on the whole pairs in this basis.

For $n=16$ or 31, identify a function on $n$-subsets $I$ with the vector on the corresponding pair determinants with coefficients equal to the function divided by $\sqrt{\binom{47}n}$. Use the uniform probability on these subsets. The constant 1 represents $P_n$, and $U_{n,1}(B)$ is represented by
$$
 S(I)=\sum_{i\in I} d_i/\sigma,\qquad \sigma^2=\frac{n(47-n)}{47\cdot46}.
$$
In particular $\mathbb E S=0$, $\mathbb E S^2=1$, and $e^{\mathrm i t S}$ is a unit paired power for every real $t$. Also
$$
 \mathbb E S^4<147/50 . \tag{3}
$$
To check this, write $p_j'=\binom nj/\binom{47}j$ and $b=\sum d_i^4$. Grouping monomials by equal indices gives
$$
 \sigma^4\mathbb E S^4=3(p_2'-2p_3'+p_4')+b(p_1'-7p_2'+12p_3'-6p_4').
$$
The coefficient of $b$ is negative; substitute $b\ge1/47$. Independently the symmetric quartic before normalization on the sum-zero subspace is a linear combination of $\sum d_i^4$ and $(\sum d_i^2)^2$ by the power-sum basis. The replay recovers it using two contrasts with $l=1,23$ entries equal to $47-l$ and the remaining entries $-l$, before normalization. A subset meeting the first group $j$ times has sum $47j-nl$ and multiplicity $\binom lj\binom{47-l}{n-j}$.

## At a maximizing basis

Take $v=y\ge0$ maximal in absolute value. Then $w_1$ is purely imaginary in bracket coordinates. If nonzero, use the direction $B$ given by $w_1/\|w_1\|$ with $n=31$. By the second derivative at $t=0$ of $|\langle e^{\mathrm i t S},A_2\rangle|^2$ we have
$$
 \|w_1\|^2=|\langle S,A_2\rangle|^2\le y\operatorname{Re}\langle S^2,A_2\rangle
 \le y^2+\tfrac75 y . \tag{4}
$$
Indeed the part of $S^2$ orthogonal to 1 has squared norm $\mathbb E S^4-1<(7/5)^2$. The bound on $\|w_1\|^2$ also holds for $w_1=0$.

## Bounding the last overlap

We claim in every basis
$$
 |v|\le\eta,\qquad
 \eta=1/2\ \ (r=7),\qquad \eta=6/25\ \ (r=8). \tag{5}
$$
Keep the last maximizing frame and suppose $y>\eta$; $y<1$ since $Z$ is nonpaired. Use input phases of product one. After making $v$ real nonnegative take opposite phases in the first two slots to make $u_0+\bar u_1=2x$ real nonnegative. At $r=8$ this needs only a common sign after making $v$ nonnegative while preserving equal inputs. Then $\operatorname{Re}(u_0u_1)\le x^2$ and $|u_0|^2+|u_1|^2\ge2x^2$.

At $r=8$ we have $x\le X=31/47$ by (2). At $r=7$ use $X=3/4$: indeed [A, Caps at order two] gives $2x+y\le3\sigma_0/(2-\sigma_0)\le2$ with $\sigma_0=0.798984027$ from the data. Here the sum bound applies to any basis and any input phases of product one.

Use the following rational parameters:
$$
 \begin{array}{c|ccc}
 r&K&B&D'\\\hline
 7&3/10&163/100&163/100\\
 8&6/25&25/14&29/20
 \end{array}
$$
For every $c>0$, take the real parts of the sum of the first two identities of (1) plus $c$ times the last. At level $l$, abbreviate $p=p_l,q=q_l,h=h_l$. Bound the resulting contribution by
$$
 \frac{cK}2\left(\|z_{0l}\|^2+\|z_{1l}\|^2\right)
     +\frac{B_l}{2c}\|w_l\|^2,\qquad B_1=B,\quad B_l=D'\ (l\ge2). \tag{6}
$$
Here are the details. At level one there is no cross term between real parts and $w_1$, since $\operatorname{Re} w_1=0$. The real parts in the last identity cost at most the first term in (6), since $K>\sqrt{pq}$. For the imaginary parts write $\xi,\nu,\delta$ for coordinates of the two short inputs and the last input. The terms to bound are
$$
 -\sqrt{ph}\,\xi\delta-\sqrt{qh}\,\nu\delta-c\sqrt{pq}\,\xi\nu .
$$
The negative sign on the last term comes from bilinearity; keep it in the quadratic form. At higher levels replace the three vectors by their norms and take all signs positive. Taking the Schur complement in the two short coordinates proves (6) if
$$
 K^2>pq,\qquad
 B_l(K^2-pq)\ge h[K(p+q)+2\epsilon_l pq],\qquad
 \epsilon_1=-1,\quad\epsilon_l=1\ \ (l\ge2).
$$
The conditions at levels one and two hold by direct substitution. The remaining positive-sign tests follow since $p_l,q_l,p_l h_l,q_l h_l$ are nonincreasing; the replay checks every level through $j_1$.

Sum (6), use (4), $B\ge D'$ and $\lambda\ge1$, and set $u=x^2$. This gives
$$
 \begin{aligned}
 2x(1-y)&\le c\,L(u,y)+M(y)/(2c),\\
 L(u,y)&=K+(1-K)u-y,\\
 M(y)&=D'(1-y^2)+(B-D')(y^2+7y/5).
 \end{aligned}
$$
If $x=0$, then $L<0$ and large $c$ gives a contradiction. Otherwise minimizing over $c>0$ requires $L M\ge2u(1-y)^2$ (if $L\le0$ take $c$ large). But the difference is affine in $u$ and negative at $u=0$ and $u=X^2$. At zero use $K\le\eta$. At $X^2$ the exact sign tests are
$$
 \begin{array}{ll}
 r=7:& L(X^2,y) B(1+y)-2X^2(1-y)<0,\\
 r=8:& L(X^2,y) M(y)-2X^2(1-y)^2<0,
 \end{array}\qquad \eta\le y\le1.
$$
The first divides out $1-y$ before testing, legitimate since $y<1$. In each case the degree-three Bernstein coefficients on $[\eta,1]$ are strictly negative. To reproduce, for values $a,b,c,d$ at the four equally spaced nodes including endpoints, put $P=27b-8a-d$, $Q=27c-a-8d$. Check $a,d,2P-Q,2Q-P<0$. The independent calculation checks the undivided inequality on 1000 closed equal subintervals: use the left endpoint for $L$ and $1-y^2$, the right for $y^2+7y/5$ and $(1-y)^2$, accepting negative $L$ directly. This proves (5).

## At an arbitrary basis

By complementation the same absolute overlap bound (5) holds for $Z$ with $P_{16}$. At $r=8$ we now prove **in every basis** that the squared norm $b$ of the first primitive level of $Z$ satisfies
$$
 b<41/50 . \tag{7}
$$
Assume otherwise. Write that level as $U_{16,1}(B_0+\mathrm i B_1)$ with both primitive two-forms fixed by $\mathcal J$. Their squared norms add to $b$, since their inner product is real. Rephase by a power of $\mathrm i$ so that $R=\|B_0\|\ge\sqrt{b/2}$. Diagonalize $B_0/R$ as above, preserving $\omega$, and form the variable $S$ for $n=16$. The real part of this level on the pair determinants is represented by $R S$; the term with $\mathrm i B_1$ has only imaginary coefficients there.

Put $t=3/4$, $T_0=\sin(t S)$. By taking the difference of the two paired powers at $\pm t$, $|\langle T_0,Z\rangle|\le\eta$. The real part of $\langle tS,Z\rangle$ is $tR$. To bound the error, test $T_0-tS$ on the sum of $RS$ and the part of $Z$ off level one. They are orthogonal. Hence
$$
 \eta\ge tR-\tfrac8{25}t^2\sqrt{\tfrac{147}{50}}\sqrt{1-b+R^2}.
$$
We used (3) and $|a-\sin a|\le(8/25)a^2$ for all real $a$. In fact the ratio on $a>0$ increases up to $\pi$ and decreases to $2\pi$ by the derivative sign $2\sin a-a(1+\cos a)$, using $\tan(a/2)\ge a/2$ on $(0,\pi)$. Past $2\pi$ use $(a+1)/a^2$. Thus the ratio is at most $1/\pi<8/25$.

The lower bound increases with $R$ since $(8/25)t^2\sqrt{147/50}<t$. Substitute $R=\sqrt{b/2}$, then $b=41/50$ since the result increases in $b$. This gives more than $6/25$: one may use $\sqrt{41/100}>16/25$ and $\sqrt{(147/50)(59/100)}<33/25$. This contradiction proves (7). In contrast to (4), no maximizing-basis hypothesis entered this argument.

# Conditional caps

Use
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad \mu=16/47,\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/47,
 \qquad d(h)=512/47-h/2209.
$$
For each $(h,\gamma)$ in the comparison table below, assuming the overlap bounds above we claim
$$
 \Delta\le\gamma\quad\Longrightarrow\quad \lambda_{\max}(D)<d(h). \tag{8}
$$
Suppose instead that $\Delta\le\gamma$ and $\lambda_{\max}(D)\ge d=d(h)>10$. Write a top unit eigenvector in its canonical basis [Q] as $g=\sum a_i e_{2i-1}e_{2i}$ with $a_i$ nonnegative decreasing. Put $S_n=\sum_{i\le n}a_i$ and $T=S_{47}$.

The test at $\omega$ gives
$$
 dT^2\le\|\iota_\omega Z\|^2\le465+47(\eta^2-\delta),\qquad
 \delta=\begin{cases}0&r=7,\\117/1000&r=8.\end{cases} \tag{9}
$$
For the lower bound retain $g$. On level $l$ the squared lowering factor is $(16-l)(32-l)$ with first three values 512,465,420. Use (5) at level zero. At $r=8$ use also (7); the additional saving is at least $45(1-41/50-\eta^2)>47\delta$.

Start with [M, (2)] and [O,W]. With $\tau=1-2/(m-15)=15/16$ and $1\le n<47$, put
$$
 f_d(p)=\frac{(p+\tau d)p(1-p)}{d^2[\tau+(1-\tau)p]-(2d-1)p^2},
 \quad P=\min\left\{\frac{16}n,\mu+\frac1n\sqrt{\frac{\gamma n(m-n)}{2m}}\right\}.
$$
Let $p_i$ be the mean of the two occupations in pair $i$. Thus $\sum p_i=16$ and $\sum(p_i-\mu)^2\le\Delta/2$. We have $a_i^2\le f_d(p_i)$: the local argument of [M] uses only the eigenvector equation and at most $m-15$ ways to restore a pair among $m-1$ pairs to a 28-particle determinant. The mean of the first $n$ occupations is at most $P$ by centered Cauchy. If $P\le12/25$, verify the increasing majorizing tangent at $P$ as in [W], then average and use Cauchy to get $S_n\le n\sqrt{f_d(P)}$. Otherwise use $S_n\le n/\sqrt{4(d-1)}$ by [B].

## Weighted tests

Use the weighted projection argument of [H, (2)], with the following specifications. For the ten rows $[b,i,A,B_0,\ldots,B_5,W]$ in **price47.json** let
$$
 n=47-b,\quad y=i/20,\quad \alpha=A/1000,\quad \beta_t=B_t/1000,\quad
 U_0=W/10^6,\quad \eta_0=15/47.
$$
The subscript 0 on $\eta_0$ in this paragraph denotes a reference value only. Use
$$
 U=U_0+(\alpha+\textstyle\sum_t\beta_t)(\eta^2-\eta_0^2)
$$
with the $\eta$ of (5). Denote by $\omega_n,\omega'_b$ the sums of the first $n$ and last $b$ pairs in the canonical basis of $g$. Put $N=\binom{47}{16}$. Define:

* $K$ is removal by $\omega_n+y\omega'_b$ followed by multiplication by the same form.
* $\Pi_t$ is the average of the projections onto the normalized sixteenth powers of $\omega_n+\zeta^{\pm t}\omega'_b$, $\zeta=(4+3\mathrm i)/5$.
* $E$ is zero except on outside degree $2l$ for $l\in\{0,1,b\}$. There it is $\binom n{16-l}/N$ times projection onto the active paired line of half-degree $16-l$ tensored with the outside identity.

Each projection average and $E$ have expectation on $Z$ at most $\eta^2$. For $E$ the proof of [O] applies: use a new outside basis putting the projected two-form in canonical coordinates, average independent signs and retain the two endpoints and the outside two-form. The projection tensoring with the outside identity is unchanged by that rotation. For $\Pi_t$ use (5) in the original basis with the indicated phases.

Check
$$
 \big[U_0-(\alpha+\textstyle\sum_t\beta_t)\eta_0^2\big] I-K+\alpha E+\sum_{t=0}^5\beta_t\Pi_t\succ0 . \tag{10}
$$
The expression in brackets is also $U-(\alpha+\sum_t\beta_t)\eta^2$. Since all prices are nonnegative, this gives
$d[(1-y)S_n+yT]^2\le\langle Z,KZ\rangle\le U$. This explains why one table works with both bounds.

Use the product of the active and outside primitive strings of [W]. Explicitly take degrees $0\le u\le32$, $0\le v\le b$, with $R=(32-u-v)/2$ a nonnegative integer. For $0\le j\le\min(R,b-v)$ use divided powers with $R-j$ active and $j$ outside raises. Since $n\ge38$ and $u+R\le32$ all fit. For unit primitive vectors the squared norms are
$$
 M_j=\binom{n-u}{R-j}\binom{b-v}j.
$$
In the quadratic form on these vectors the identity has diagonal $M_j$ and the nonzero entries of $E$ are $M_j\binom n{R-j}/N$ for $u=0$, $2j+v\in\{0,2,2b\}$. The tridiagonal entries of $K$ are
$$
 K_{jj}=M_j[(R-j)(n-u-R+j+1)+y^2j(b-v-j+1)],\quad
 K_{j,j+1}=yM_j(R-j)(b-v-j).
$$
Only $u=v=0$ sees the projections $\Pi_t$. By expanding each power their entries are
$$
 (\Pi_t)_{jk}=M_j M_k\,\operatorname{Re}(\zeta^{t(j-k)})/N .
$$
Thus we need exactly the cosine coefficients, without an assumption that $Z$ is real. Multiply (10) by $10^6\cdot47^2 N\cdot5^{5b}$. Compute $c_j=5^j\operatorname{Re}(\zeta^j)$ from $c_0=1,c_1=4,c_j=8c_{j-1}-25c_{j-2}$. Check all pivots by integer elimination. Independently form the Gram of the lowered divided powers as in [W], use integer powers of $4+3\mathrm i$ and eliminate from the other end. Both calculations give 932 blocks and 3279 positive pivots, without counting primitive multiplicities.

# Comparing the partial sums on an interval

By (9), $0\le T\le\sqrt{[465+47(\eta^2-\delta)]/d}$. For each $1\le n<47$ take the horizontal upper bound from the initial estimate and, for each matching row of (10), the line
$$
 S_n\le\frac{\sqrt{U/d}-yT}{1-y}.
$$
Take also $S_0=0$, $S_{47}=T$. At each $n$ let $U_n(T)$ be the minimum of the bounds at indices **at least** $n$; this is valid because the sums increase. We construct nonnegative decreasing $v_i$ whose partial sums dominate $U_n(T)$, with squared norm strictly below one. This is impossible, since with $a_{48}=0$,
$$
 1=\sum_{i=1}^{47}(a_i-a_{i+1})S_i\le\sum_{i=1}^{47}a_i v_i
 \le\sqrt{\sum_{i=1}^{47}v_i^2}.
$$
Use $r=7$ in the first two rows and $r=8$ thereafter. The following table gives upper bounds on $\sum v_i^2$, rounded up to nine decimals. Both verification procedures use rational arithmetic.

$$
\begin{array}{r|r|r|r|r|r}
 h&\gamma&\text{points}&\text{interpolation}&\text{cells}&\text{interval bound}\\\hline
 700&0.570&137&0.999729493&9&0.999905886\\
 710&0.320&134&0.997260964&4&0.999730027\\
 1290&1.100&138&0.999325885&11&0.999868687\\
 1390&0.510&137&0.999320759&13&0.999810051\\
 1425&0.350&138&0.999477288&13&0.999870465\\
 1440&0.290&138&0.999631332&15&0.999904443\\
 1450&0.240&137&0.999629495&15&0.999838374\\
 1460&0.180&137&0.999560901&14&0.999845670\\
 1470&0.120&135&0.999473262&12&0.999978141
\end{array}
$$

For precision $D_0$ replace each root $\sqrt x$ by $(1+\lfloor D_0\sqrt x\rfloor)/D_0$, including the upper endpoint for $T$. For the crude estimate round $\sqrt{1/[4(d-1)]}$ up. In each calculation the positive denominator of $f_d$ follows by concavity and endpoint values.

**Interpolation.** Use $D_0=10^{10}$. Check the tangent slope at each applicable $P$. Multiplying the tangent difference by the denominator gives a polynomial of degree at most three with a double root at $P$ and positive values at 0 and 1, verified directly. Hence it is nonnegative on the entire interval. For $T$ use both endpoints and **all** intersections of nonparallel lines in range, including different indices, horizontal bounds and the line $T$ itself. On every consecutive span all $U_n$ are affine. At each point start with differences of the $U_n$ and merge successive blocks with increasing averages until none remain. Repeat each average over its block. Check order, nonnegativity and all prefix inequalities. Linearly interpolating these vectors preserves the required inequalities, and convexity bounds the squared norm by the larger endpoint value.

**Independent interval test.** Use $D_0=2^{42}$ and move the factors $1/n$ in $P$ and $n$ in the initial estimate inside the respective roots. As in [O], verify $f_d'(12/25)>0$ and strict concavity on $[0,1]$: the numerator of $-f_d''$ over the cubed denominator has degree at most five; substitute $p=u/(1+u)$, multiply by $(1+u)^5$ and interpolate at $0,\ldots,5$, obtaining positive coefficients. On a closed cell $[a,b]$ use the decreasing lines at $a$ (round up to the grid) and bound the total by $b$. After taking the suffix minima, start at index zero and repeatedly take the largest secant slope to a later point, reaching the furthest maximizing point. Check the resulting slopes and all intermediate sums. Accept the cell if the squared norm is below $0.99999$; otherwise split at the midpoint rounded down to the grid, including this point on both sides. The finite cell counts above certify termination. This finishes (8).

# Spectral rows and full comparison

We apply [H, (3) through (6)] at $m=47$. To specify the change, put $p=240/(47\cdot46)$, $J=\Gamma(\rho-\mu I)/2$ on two-forms, with $\Gamma$ the action summed over orbitals. In each case below $d$ is a cap on $D$, $x$ a cutoff. Use the scalar
$$
 (d-p+a t)^2(d-x)-\operatorname{Tr}\big[(D-pI-aJ)^2(D-xI)\big]\ge0 \tag{11}
$$
at $a=t=0$, then also at $a=0.66$ with the listed $t$ when present.

For clarity we give all dimension-dependent checks for (11). To bound the total excess by $d-x$, use the polynomial of [T, Excess at degree 32] in cases with no upper endpoint on $\Delta$. The raw calculation tests the coefficients in powers of $s-2$, the replay tests all integers $2\le s\le496/x$. For each of the other nine cases put $\gamma$ equal to the upper endpoint. If the excess bound fails, there are $s$ modes above $x$ with sum greater than $t_1=d+(s-1)x$, $2\le s\le496/x$. As in [H] use
$$
 e=\frac1{4(d-1)}+\frac{s-1}{4(x-1)},\quad
 z_0=\frac{32s}{47}+\sqrt{\gamma(2se-2s^2/47)},\quad
 b_i=1-\frac{2(i+1)}{i(32+i)} .
$$
Indeed the one-body sum of the modes has trace $2s$ and norm at most $e$ by [B] and the decreasing upper chord. Centered Cauchy gives the bound $z_0$ on its trace pairing with $\rho$. For degree 31 or 32, after $i+1$ pair removals at least $15-i$ pair positions are touched when the output exists, so at most $32+i$ pairs can be restored in the Gaussian argument [G,H]. This gives the displayed $b_i$ in [H, (5)] for both degrees. Hence with $B_{16}=0$ descend for $i=15,\ldots,1$ and then ascend for $i=1,\ldots,16$:
$$
 B_i=1+b_i B_{i+1}+(31-2i)e/i,\quad
 z_i=\min\{(32-2i)e,B_i z_{i-1}/t_i\},\quad
 t_{i+1}=(t_i-1-z_i/i)/b_i.
$$
Here $z_i$ bounds the occupation after $i$ pair removals divided by the corresponding total mass, using commutation with one orbital removal and the $B_i$ on degree 31. The $t_i$ bound consecutive mass ratios from below on degree 32. With the two rounding conventions in [H, The recursion], both calculations verify $t_{i+1}>0$ at every step for all 1100 counts, contradicting zero mass at length 17.

For an eigenvector of $D$ with $\lambda>x$, the expectation of $J$ is at least $\lambda/32-\mu$ by the restoring count at degree 32. Its squared action is bounded by $u=\min\{(31/47)^2,\gamma/[8(x-1)]\}$ by [B,H], using only the first term without a purity cap. Thus for the extra row check
$$
 (\lambda-p)^2+2a(\lambda-p)(\mu-\lambda/32)+a^2 u\le(d-p+a t)^2
$$
at $\lambda=d$, since the left side increases up to $d\le32\mu$. This bounds the squared norm of the shifted operator on that eigenvector. Summing against the positive spectral excess gives (11) without commuting $J$ with $D$.

## Cases

Use [A]'s tests I, II, III for the initial caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. At $r<8$ use the usual overlap tests of [A]; at $r=8$ use (2) and the weaker consequence $|v|\le15/47$ of (5) in the **initial** caps. With $D=D_2$ and initial cap $d_0$ on it, use these **final** caps, including shared endpoints:
$$
 \begin{array}{c|c|c|c|c|c}
 r&\text{case}&\Delta&d&x&t\text{ for }a=0.66\\\hline
 4,5,6&-&\text{all}&d_0&4.9&-\\
 7&\mathrm P&[0.570,\infty)&d_0&4.9&0.0225\\
 7&\mathrm Q&[0.320,0.570]&d(700)&4&0.013\\
 7&\mathrm R&[0,0.320]&d(710)&3.9&0.013\\
 8&\mathrm A&[1.100,\infty)&d_0&5.1&-\\
 8&\mathrm B&[0.510,1.100]&d(1290)&4.3&0.024\\
 8&\mathrm C&[0.350,0.510]&d(1390)&4.1&0.024\\
 8&\mathrm D&[0.290,0.350]&d(1425)&4&0.024\\
 8&\mathrm E&[0.240,0.290]&d(1440)&4&0.024\\
 8&\mathrm F&[0.180,0.240]&d(1450)&4&0.024\\
 8&\mathrm G&[0.120,0.180]&d(1460)&4&0.024\\
 8&\mathrm H&[0,0.120]&d(1470)&3.9&0.024
 \end{array}
$$
The caps in Q, R and B through H follow from (8). A positive lower endpoint $\alpha$ gives the additional scalar
$$
 \operatorname{Tr}R_1(Z)^2-512/47-\alpha\ge0 . \tag{12}
$$
No purity restriction is imposed on the triples attaining the other cuts.

Take the finite rows of [T] with the middle-cut equality of [S], in the order in [S]. Specifically $T_{16}(0,1)-1=0$ immediately follows $F-f$ and $1$ at $r=8$. Comparisons between short positions are justified by maximality of the ratio (or solved cuts). A transfer of $l>0$ pairs to the last position leaves a short sum $16-l\le15$ covered by [C]. Use the self-product bound on input 0 only for $r<8$. Keep the move factors and use the final $d$ in the matrix rows involving the cap on $D$. Finish with (11) at zero, then the additional (11) wherever indicated, then (12) whenever the lower endpoint is positive.

# Data and verification

Read **curve32.jsonl.gz** as lines $[b,r,m,e,V,W,D',J,Y']$. First take $r=4,5,6$ with dash label $b$, then $r=7$ in order P, Q, R and $r=8$ in order A through H. Use $x=e/10$.

* At $r<8$, $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ as in [S]. At $r=8$, use $V=(0,31,31,15)$ with denominator 47 and unused first entry. The pairs $W$ give numerators and denominators of the **initial** bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order.
* Take integer multipliers from $Y'$, multiplying the entries outside the zero-based index set $J$ by $D'>0$. The first five multiply equations and are unrestricted. Read lower triangles by rows, reflect and pair by trace, with off-diagonals counted twice. Check positive definiteness by integer elimination (including positivity on scalar rows), then exact cancellation of every coefficient including the constant.

Counts per record:
$$
 \begin{array}{c|c|r|r|r|r}
 r&\text{case}&|Y'|&\text{blocks}&\text{pivots}&\text{coordinates}\\\hline
 4&-&807&212&374&108\\
 5&-&813&216&378&110\\
 6&-&819&220&382&112\\
 7&\text{P and Q (each)}&827&226&388&114\\
 7&\mathrm R&826&225&387&114\\
 8&\text{A and H (each)}&832&229&391&116\\
 8&\text{B through G (each)}&833&230&392&116
 \end{array}
$$
In total there are 11581 multipliers, 3163 positive definite blocks, 5431 positive pivots and 1600 zero coordinates, separate from (10). The search used numerical semidefinite optimization with rational correction; only exact checks are needed to use these certificates.

The identities are impossible for a nonpaired maximum since the scalar $1$ contributes strictly positively and the other contributions are zero or nonnegative. A maximal ratio greater than one would require a nonpaired maximizing $Z$. Hence the largest ratio equals one; all five ratios equal one by the trial. Now each cut can be selected, proving the equality assertion as well. Finish by transposition and the two-, four- and six-particle results cited in [T].

## Reproduction and controls

Use Python 3.10+ with assertions enabled. Keep earlier scripts beside the new files for imports and keep the data compressed. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifycurve32.py
python3 -B replaycurve32.py
python3 -B checkcurve32.py
python3 -B checkcurvewords32.py
~~~

The first program includes **curvesign32.py** and **curvebound32.py**, the second **replaycurvesign32.py** and **replaycurvebound32.py**. The first uses raw traces and recombines the three sandwiches exactly as in [H], replacing the generator's auxiliary last row. In that notation the centered vector for (11) has coordinates $(0,0,0,1,2-a,2-a)$: now $\binom{31}2/\binom{47}2-1+32/47=p$. The second uses transfer weights and complementary cubic coordinates and forms (11) directly. All recorded multipliers are tested with both pivot orders.

The controls check 11562 paired entries at ordinary caps (without ten extra spectral rows and nine purity rows), 392 determinant move comparisons, ten shifted rows on determinants, 114 high-precision differences for cap tests, 27 boundary tests and 320 rejections of corrupted data. They include ten local complex samples, 39 divided powers, 1023 sign patterns, 60 price rejections, 40 common-phase averages and nonzero mixed terms for both even and odd removals. Both calculations reject the trial cutoff 3 in the last case; both fail the partial-sum test at $h=1450$ if all rows with a nonconstant phase are dropped. These failures concern sufficient tests only.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [B] [Bound on the coefficients of a two-body mode](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/close56.pdf).

* [S] [Polarization and the finite certificates at 108 and 110 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/same32.pdf).

* [F] [Paired overlap on two frames and the threshold of 104 orbitals](https://github.com/DelicateNorman/pc-90157/blob/75f8df4a4c4ce7e90dc836559ec8fa8e7e7761fc/frame32.pdf).

* [M] [Local occupation and partial sums at 102 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2683f3ac4e2580cc5a5c2c89a564aaeb380293c9/major32.pdf).
* [O] [Projection on outside degree two and the threshold of 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4607e0fc16866db26ceaf33a996da894a4e8df34/outer32.pdf).

* [G] [Simultaneous pair removals](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/spectrum.pdf).

* [W] [Two weights and the threshold of 98 orbitals](https://github.com/DelicateNorman/pc-90157/blob/15dbfa0c5cea6b110edb1e01138febb9e3271f3e/blend32.pdf).

* [L] [Primitive coordinates and unitary orbit](https://github.com/DelicateNorman/pc-90157/blob/64607f04ab96dd2413817d3ac98f11d3a57b0fab/cross42.pdf).

* [P] [Real primitive directions and phase differences](https://github.com/DelicateNorman/pc-90157/blob/64607f04ab96dd2413817d3ac98f11d3a57b0fab/phases.pdf).

* [H] [Common phases, spectral recursion and one-body correction at 96 orbitals](https://github.com/DelicateNorman/pc-90157/blob/64607f04ab96dd2413817d3ac98f11d3a57b0fab/phase32.pdf).
