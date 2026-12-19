---
title: "A polynomial test on the pairing orbit: all even cuts of 32 fermions from 92 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge46$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $m=46$ here. With [Y] for $m\ge47$ and [T] for $17\le m\le27$, the remaining gap for this all-cut assertion at 32 particles is $28\le m\le45$. The general question remains open.

We use the two choices of frame in [Y] with new constants. The main change is in the arbitrary frame. A polynomial on the pairing orbit measures the first primitive component while charging the other levels at different rates. Its uniform lower estimate reduces to a finite calculation with four variables.

# Norming and level coordinates

Set $m=46$. For $4\le r\le8$ take half-degrees $j=(r,16-r,30)$. Let $F$ be the largest squared modulus of the volume coefficient of $A_0 A_1 A_2$ for unit complex forms of degrees $2j_i$. Products are wedges. Let $f$ be the value at normalized powers of a common pairing form; this is the right side of the theorem. For fixed $A_2$ the maximum over the first two slots is the largest squared singular value of the split of $Z=*A_2$, with signed conjugate complementation. Thus every maximizing state is covered. For paired $Z$ this value is exactly $f$ by the primitive split spectrum [S].

Choose any of these five cuts with largest $F/f$ and suppose a nonpaired $Z$ maximizes there. At $r=8$ use $A_0=A_1$ by polarization with $Z$ fixed [S]. Normalize the volume to $\lambda\sqrt f$ with $\lambda\ge1$. Each input is norming in its own slot, since the functional with the other two fixed attains its norm. In particular the hypotheses used in [A] apply. The triple is not simultaneously paired.

We need sharper estimates for $r=7,8$ only. Write $P_i$ for the unit paired power of half-degree $i$ in a volume-preserving orbital basis; any basis can be so adjusted by a common phase without changing absolute overlaps. Write $\omega$ for the sum of the 46 pairs. Use the isometric primitive levels of [F,L]: level $l$ on degree $2i$ consists of the images of primitive $2l$-forms $B$ under
$$
 U_{i,l}(B)=\frac{\omega^{i-l} B}{(i-l)!\sqrt{\binom{46-2l}{i-l}}},\qquad
 \iota_\omega B=0,\quad 0\le l\le\min(i,46-i).
$$
Here $\iota$ denotes adjoint multiplication. Choose common orthonormal coordinates on each primitive space so that $[B C\,\omega^{46-2l}/(46-2l)!]$ is the bilinear dot product, brackets taking volume coefficient. Denote the level coordinates of the inputs by $z_{0l},z_{1l},w_l$, using zeros at missing levels. Write $u_0,u_1,v$ for their level-zero coefficients, and
$$
 p_l=\binom{j_0}l\bigg/\binom{46-j_0}l,\quad
 q_l=\binom{j_1}l\bigg/\binom{46-j_1}l,\quad
 h_l=\binom{30}l\bigg/\binom{16}l\qquad(1\le l\le j_1).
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

At $r=8$ first maximize the paired coefficient of $A_0=A_1$ and make it real positive (the zero maximum needs no estimate). Use inverse square phase on $A_2$. With $s=8/38$, $X=(1-s)/(1+s)=15/23$, we have
$$
 |\langle P_8,A_0\rangle|\le X\qquad\text{in every basis}. \tag{2}
$$
Indeed, in this frame write $x=u_0=u_1$, $y=\operatorname{Re}v$. If $x>X$, then $2x+y>0$ since $X>1/2$, and $x<1$ since a paired repeated input forces $Z$ paired by norming. The quadratic test [F, (3),(4)] with $(a,b,c)=(1-2s,1,1)$ remains valid: $a\ge s$, $a+s=1-s$, and $a-p_l\ge2p_l h_l$ for $2\le l\le8$. The last comparison follows at level two and then by monotonicity of $p_l$ and $p_l h_l$. Thus
$$
 0\le 2(1+s)(x-1)(x-X)-\tfrac12(y-2x+1)^2<0 ,
$$
which is impossible. This verifies the needed extension directly at $m=46$.

# Two estimates from phase curves

We give the normalization explicitly since the bracket real structure and the real coefficients on pair determinants differ by a factor of $\mathrm i$ at level one.

Let $J e_{2j-1}=e_{2j}$, $J e_{2j}=-e_{2j-1}$, and let $\mathcal J$ on two-forms be induced by $a\mapsto J\bar a$. On primitive two-forms the bracket is $-\langle\mathcal J B,C\rangle$ [P, Extracting a real direction]. Thus vectors with purely imaginary bracket coordinates are fixed by $\mathcal J$. A unit primitive two-form fixed by $\mathcal J$ can be written, preserving $\omega$, as
$$
 B=\sum d_j e_{2j-1}e_{2j},\quad d_j\in\mathbb R,\qquad
 \sum d_j=0,\quad\sum d_j^2=1 .
$$
Indeed, as in [P], the skew matrix $G$ of the form satisfies $J\bar G J^t=G$. The Hermitian $GJ$ commutes with $a\mapsto J\bar a$; diagonalize in orthonormal pairs related by that map. The basis change preserves the pairing and hence its top power. All forms fixed by $\mathcal J$ have real coefficients on the whole pairs in this basis.

For $n=16$ or 30, identify a function on $n$-subsets $I$ with the vector on the corresponding pair determinants with coefficients equal to the function divided by $\sqrt{\binom{46}n}$. Use the uniform probability on these subsets. The constant 1 represents $P_n$, and $U_{n,1}(B)$ is represented by
$$
 S(I)=\sum_{i\in I} d_i/\sigma,\qquad \sigma^2=\frac{n(46-n)}{46\cdot45}.
$$
In particular $\mathbb E S=0$, $\mathbb E S^2=1$, and $e^{\mathrm i t S}$ is a unit paired power for every real $t$. Also
$$
 \mathbb E S^4<147/50 . \tag{3}
$$
To check this, write $p_j'=\binom nj/\binom{46}j$ and $b=\sum d_i^4$. Grouping monomials by equal indices gives
$$
 \sigma^4\mathbb E S^4=3(p_2'-2p_3'+p_4')+b(p_1'-7p_2'+12p_3'-6p_4').
$$
The coefficient of $b$ is negative; substitute $b\ge1/46$. Independently the symmetric quartic before normalization on the sum-zero subspace is a linear combination of $\sum d_i^4$ and $(\sum d_i^2)^2$ by the power-sum basis. The replay recovers it using two contrasts with $l=1,23$ entries equal to $46-l$ and the remaining entries $-l$, before normalization. A subset meeting the first group $j$ times has sum $46j-nl$ and multiplicity $\binom lj\binom{46-l}{n-j}$.

## At a maximizing basis

Take $v=y\ge0$ maximal in absolute value. Then $w_1$ is purely imaginary in bracket coordinates. If nonzero, use the direction $B$ given by $w_1/\|w_1\|$ with $n=30$. By the second derivative at $t=0$ of $|\langle e^{\mathrm i t S},A_2\rangle|^2$ we have
$$
 \|w_1\|^2=|\langle S,A_2\rangle|^2\le y\operatorname{Re}\langle S^2,A_2\rangle
 \le y^2+\tfrac75 y . \tag{4}
$$
Indeed the part of $S^2$ orthogonal to 1 has squared norm $\mathbb E S^4-1<(7/5)^2$. The bound on $\|w_1\|^2$ also holds for $w_1=0$.

## Bounding the last overlap

We claim in every basis
$$
 |v|\le\eta,\qquad
 \eta=43/100\ \ (r=7),\qquad \eta=231/1000\ \ (r=8). \tag{5}
$$
Keep the last maximizing frame and suppose $y>\eta$; $y<1$ since $Z$ is nonpaired. Use input phases of product one. After making $v$ real nonnegative take opposite phases in the first two slots to make $u_0+\bar u_1=2x$ real nonnegative. At $r=8$ this needs only a common sign after making $v$ nonnegative while preserving equal inputs. Then $\operatorname{Re}(u_0u_1)\le x^2$ and $|u_0|^2+|u_1|^2\ge2x^2$.

At $r=8$ we have $x\le X=15/23$ by (2). At $r=7$ use $X=157/200$: indeed [A, Caps at order two] gives $2x+y\le3\sigma_0/(2-\sigma_0)\le2$ with $\sigma_0=0.793732169$ from the data. Here the sum bound applies to any basis and any input phases of product one.

Use the following rational parameters:
$$
 \begin{array}{c|ccc}
 r&K&B&D'\\\hline
 7&3/10&8/5&8/5\\
 8&231/1000&15000/8389&29000/19199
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
The first divides out $1-y$ before testing, legitimate since $y<1$. In each case the degree-three Bernstein coefficients on $[\eta,1]$ are strictly negative. To reproduce, for values $a,b,c,d$ at the four equally spaced nodes including endpoints, put $P=27b-8a-d$, $Q=27c-a-8d$. Check $a,d,2P-Q,2Q-P<0$. The independent calculation checks the undivided inequality on 3000 closed equal subintervals: use the left endpoint for $L$ and $1-y^2$, the right for $y^2+7y/5$ and $(1-y)^2$, accepting negative $L$ directly. This proves (5).

# A weighted estimate in every basis

By complementation, (5) also bounds the overlap of $Z$ with $P_{16}$ in every basis. For $r=8$, write $Z_l$ for the orthogonal component at level $l$ relative to **any** choice of pairing frame. We claim
$$
 \sum_{l=2}^{16} g_l\|Z_l\|^2>485/1000,\qquad
 g_l=\frac{450-(16-l)(31-l)}{46}. \tag{7}
$$
Thus $g_2=44/46,\ g_3=86/46$, and the weights increase. We first state the polynomial calculation used to prove this.

## A finite inequality on subsets

For real $d_i$ with $\sum d_i=0$, $\sum d_i^2=1$ take $s=\sum_{i\in I}d_i$ on uniform 16-subsets of 46, so $S=s/\sigma$, $\sigma^2=16/69$. Set
$$
 a=1/10,\quad c=6/5,\quad L=597/2000,\quad
 \epsilon=1/5000,\quad t=155749/100000.
$$
Use the odd polynomial $P(x)=10^{-13}\sum_{j=0}^5 b_j x^{2j+1}$ with
$$
\begin{aligned}
 (b_0,b_1,b_2)&=(15574696493696,-6295348154204,762002387370),\\
 (b_3,b_4,b_5)&=(-43385281939,1346960065,-19965434).
\end{aligned}
$$
Write $H=P(s)$, $u=\mathbb E[SH]$. Denote the squared norms of the projections of $H$ onto levels 0, 1 and 2 by $W_0,W_1,W_2$, and the remaining squared norm by $W_*$. The two inequalities we need are
$$
 |H-\sin(ts)|<\epsilon,\qquad
 \mathcal D=u^2-\frac{W_0}a-\frac{W_2}{cg_2-1}-\frac{W_*}{cg_3-1}>L.
$$

## From real tests to complex states

Extend $\mathcal J$ by exterior powers. On even degrees it is an antiunitary involution fixing $\omega$, commuting with the isometries above and preserving all levels. Decompose $Z=X+\mathrm iY$ into its two fixed real parts, $X=(Z+\mathcal J Z)/2$, $Y=(Z-\mathcal J Z)/(2\mathrm i)$. Their inner product is real, also after projection to each level. In particular the squared norms add at each level.

Write $R=\|X_1\|$. If $R>0$, diagonalize the primitive two-form lifting to $X_1/R$ in a frame preserving $\omega$ as before. Thus $X_1=RS$ and both $X,Y$ have real coefficients on pair determinants. The difference of the two paired powers $e^{\pm\mathrm i t s}$ divided by $2\mathrm i$ gives
$$
 |\langle\sin(ts),X\rangle|\le|\langle\sin(ts),Z\rangle|\le\eta,
 \qquad |\langle H,X\rangle|\le\eta+\epsilon .
$$
Here $\|X\|\le1$. The contribution to this last inner product from level one is exactly $Ru$. By weighted Cauchy on the remaining levels,
$$
 |u|R\le\eta+\epsilon+\sqrt{(u^2-\mathcal D)Q_X},\qquad
 Q_X=a\|X_0\|^2+\sum_{l=2}^{16}(cg_l-1)\|X_l\|^2.
$$
Indeed $cg_l-1\ge cg_3-1>0$ for $l\ge3$. Scalar Cauchy with the vector $(\sqrt L,\sqrt{u^2-\mathcal D})$, whose norm is less than $|u|$, gives
$$
 R^2\le(\eta+\epsilon)^2/L+Q_X .
$$
This holds also for $R=0$. Apply the same argument to $-\mathrm i Z$ with a possibly different diagonalizing frame **preserving the same pairing form**. Add the inequalities for $X,Y$, then use $\|Z\|^2=1$ and $\|Z_0\|^2\le\eta^2$. We get
$$
 \sum_{l\ge2}g_l\|Z_l\|^2\ge
 \frac{1-(1+a)\eta^2-2(\eta+\epsilon)^2/L}{c}>485/1000,
$$
as claimed. In this step $\eta=231/1000$.

## Proof of the finite inequality

Centering the indicator of $I$ gives $|s|\le\sqrt{16\cdot30/46}<13/4$. By oddness work on $[0,13/4]$. For the first inequality subtract $P$ from the degree-27 Taylor polynomial of $\sin(tx)$ at zero. Bound the absolute value by the largest absolute Bernstein coefficient of degree 27 on each of 16 equal intervals. Add $(13t/4)^{29}/29!$ for the remainder (the degree-28 term vanishes). The result on each is below $\epsilon$. Independently use the degree-25 polynomial and order-27 remainder on 32 intervals, expanding the difference at each midpoint and taking absolute coefficients times the corresponding powers of the half-width.

For the second inequality put $B_i=\mathbb E[H\,1_{i\in I}]$, $C_{ij}=\mathbb E[H\,1_{\{i,j\}\subset I}]$. Then
$$
\begin{aligned}
 W_0&=(\mathbb E H)^2,\qquad \sigma^2 W_1=\sum_i B_i^2-16^2 W_0/46,\\
 \kappa W_2&=\sum_{i<j} C_{ij}^2-
 \binom{16}2^2 W_0\bigg/\binom{46}2-15^2\sigma^2 W_1/44,\\
 \kappa&=\binom{42}{14}\bigg/\binom{46}{16},\qquad
 W_*=\mathbb E H^2-W_0-W_1-W_2.
\end{aligned}
$$
Indeed the span of pair determinants reduces raising and lowering: each sends whole pairs to whole pairs, and they are adjoints. Thus the levels there are the restrictions of the full levels. The inclusion matrix from $j$-subsets to 16-subsets is multiplication by $\omega^{16-j}/(16-j)!$ on this span. On level $l\le j$ it has squared singular value
$$
 \binom{16-l}{j-l}^2\binom{46-2l}{16-l}\bigg/\binom{46-2l}{j-l}
 =\binom{16-l}{j-l}\binom{46-j-l}{16-j}
$$
by the primitive isometries. It has no image in higher levels. Taking $j=1,2$ and dividing the squared factors by $\binom{46}{16}$ for uniform expectations proves the formulas.

We detail the arithmetic to verify $\mathcal D>L$. Put $p_j=\sum_i d_i^j$, so $p_0=46,\ p_1=0,\ p_2=1$. First express $\mathcal D$ in the other $p_j$.

* Form $G=\prod_i(1+z(e^{x d_i}-1))$. To compute $\mathbb E s^k$, take $k![x^k]G$ and replace each $z^j$ linearly by $\binom{16}j/\binom{46}j$. This weights each specified $j$-subset by its probability of inclusion. To require a particular index $i$ as in $B_i$, first multiply by $ze^{xd_i}/(1+z(e^{xd_i}-1))$; do this for both indices for $C_{ij}$. In the product this replaces each marked factor by $ze^{xd_i}$.
* The coefficients of $\log G$ at order $h\ge1$ are $p_h A_h(z)/h!$, with $A_1=z$, $A_{h+1}=z(1-z)A_h'$. This follows by differentiating $\log(1+z(e^w-1))$ in $w$: its derivative $v$ satisfies $v'=v(1-v)$ and $v(0)=z$. The mark multiplier has coefficient $d_i^h A_{h+1}(z)/h!$ at order $h\ge0$. Expand the exponential by partitions of the order. After squaring the marked answers use $\sum_{i\ne j}d_i^a d_j^b=p_a p_b-p_{a+b}$ and divide by two for unordered pairs. Use unmarked moments for $u^2=(\mathbb E[sH])^2/\sigma^2$, $W_0$ and $\mathbb E H^2$.
* Independently compute the elementary symmetric functions $e_j$ of the $e^{xd_i}$ by Newton's recursion $j e_j=\sum_{a=1}^j(-1)^{a-1}e_{j-a}\sum_i e^{a x d_i}$. Take $e_{16}/\binom{46}{16}$ for the moment generating function. For marks multiply $\sum_j e_j z^j$ by $\sum_{a\ge1}(-1)^{a-1}z^a e^{a x d_i}$ per mark before extracting $[z^{16}]$. Contract the unnormalized incidence sums using the singular values directly.

Both expansions have the same 254 nonzero coefficients. Replace products of more than four factors $p_j$, $j\ge3$, including their coefficients, by minus the absolute values of their coefficients, valid since $|p_j|\le1$. For the remaining terms take four independent copies of $\xi$, where $\xi=d_i$ with probability $d_i^2$ (combine equal values). Thus $p_j=\mathbb E\xi^{j-2}$. Replace each product by the monomial in four variables with these exponents, padding with zeros, averaged over all permutations. The resulting polynomial $Q$ has degree at most 20 in each variable. Its expectation is a lower bound for $\mathcal D$.

On each choice of signs of the variables expand $Q$ on the unit cube of absolute values in the product Bernstein basis of degree 20. For each coordinate a signed index $j=-20,\ldots,20$ means the coefficient map
$$
 x^k\longmapsto \operatorname{sgn}(j)^k\binom{|j|}k\bigg/\binom{20}k,
$$
taking $0^0=1$. This follows from the factorial moments of a binomial variable. The two index-zero choices agree. By permutation symmetry there are $\binom{44}4=135751$ sorted index tuples. The minimum coefficient rounded **down** to nine decimals is $0.298789085>L$. The basis functions are nonnegative and sum to one, proving the bound including all faces.

The replay instead subtracts $L$, uses all 24 permutations without division and substitutes $x_i=\pm z_i/(1+z_i)$. It clears $\prod_i(1+z_i)^{20}$ by multiplication and checks strict positivity of every monomial coefficient with exponents from 0 through 20, using $\binom{20-k}{|j|-k}$ for $k\le |j|$ with the same signs. This includes the leading coefficients needed on faces at infinity. These finite tests use integers after clearing denominators.

# Conditional caps

Use
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad \mu=16/46,\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/46,
 \qquad d(h)=496/46-h/2116.
$$
For each $(h,\gamma)$ in the comparison table below, assuming the overlap bounds above we claim
$$
 \Delta\le\gamma\quad\Longrightarrow\quad \lambda_{\max}(D)<d(h). \tag{8}
$$
Suppose instead that $\Delta\le\gamma$ and $\lambda_{\max}(D)\ge d=d(h)>10$. Write a top unit eigenvector in its canonical basis [Q] as $g=\sum a_i e_{2i-1}e_{2i}$ with $a_i$ nonnegative decreasing. Put $S_n=\sum_{i\le n}a_i$ and $T=S_{46}$.

The test at $\omega$ gives
$$
 dT^2\le\|\iota_\omega Z\|^2\le450+46(\eta^2-\delta),\qquad
 \delta=\begin{cases}0&r=7,\\485/1000&r=8.\end{cases} \tag{9}
$$
For the lower bound retain $g$. On level $l$ the squared lowering factor is $(16-l)(31-l)$ with first four values 496,450,406,364. Use (5) at level zero. At $r=8$ apply (7) to the remaining loss below 450.

Start with [M, (2)] and [O,W]. With $\tau=1-2/(m-15)=29/31$ and $1\le n<46$, put
$$
 f_d(p)=\frac{(p+\tau d)p(1-p)}{d^2[\tau+(1-\tau)p]-(2d-1)p^2},
 \quad P=\min\left\{\frac{16}n,\mu+\frac1n\sqrt{\frac{\gamma n(m-n)}{2m}}\right\}.
$$
Let $p_i$ be the mean of the two occupations in pair $i$. Thus $\sum p_i=16$ and $\sum(p_i-\mu)^2\le\Delta/2$. We have $a_i^2\le f_d(p_i)$: the local argument of [M] uses only the eigenvector equation and at most $m-15$ ways to restore a pair among $m-1$ pairs to a 28-particle determinant. The mean of the first $n$ occupations is at most $P$ by centered Cauchy. If $P\le12/25$, verify the increasing majorizing tangent at $P$ as in [W], then average and use Cauchy to get $S_n\le n\sqrt{f_d(P)}$. Otherwise use $S_n\le n/\sqrt{4(d-1)}$ by [B].

## Weighted tests

Use the weighted projection argument of [H, (2)], with the following specifications. For the twelve rows $[b,i,A,B_0,\ldots,B_5,W]$ in **price46.json** let
$$
 n=46-b,\quad y=i/20,\quad \alpha=A/1000,\quad \beta_t=B_t/1000,\quad
 U_0=W/10^6,\quad \eta_0=14/46.
$$
The subscript 0 on $\eta_0$ in this paragraph denotes a reference value only. Use
$$
 U=U_0+(\alpha+\textstyle\sum_t\beta_t)(\eta^2-\eta_0^2)
$$
with the $\eta$ of (5). Denote by $\omega_n,\omega'_b$ the sums of the first $n$ and last $b$ pairs in the canonical basis of $g$. Put $N=\binom{46}{16}$. Define:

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

Use the product of the active and outside primitive strings of [W]. Explicitly take degrees $0\le u\le32$, $0\le v\le b$, with $R=(32-u-v)/2$ a nonnegative integer. For $0\le j\le\min(R,b-v)$ use divided powers with $R-j$ active and $j$ outside raises. Since $n\ge37$ and $u+R\le32$ all fit. For unit primitive vectors the squared norms are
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
Thus we need exactly the cosine coefficients, without an assumption that $Z$ is real. Multiply (10) by $10^6\cdot46^2 N\cdot5^{5b}$. Compute $c_j=5^j\operatorname{Re}(\zeta^j)$ from $c_0=1,c_1=4,c_j=8c_{j-1}-25c_{j-2}$. Check all pivots by integer elimination. Independently form the Gram of the lowered divided powers as in [W], use integer powers of $4+3\mathrm i$ and eliminate from the other end. Both calculations give 994 blocks and 3143 positive pivots, without counting primitive multiplicities.

# Comparing the partial sums on an interval

By (9), $0\le T\le\sqrt{[450+46(\eta^2-\delta)]/d}$. For each $1\le n<46$ take the horizontal upper bound from the initial estimate and, for each matching row of (10), the line
$$
 S_n\le\frac{\sqrt{U/d}-yT}{1-y}.
$$
Take also $S_0=0$, $S_{46}=T$. At each $n$ let $U_n(T)$ be the minimum of the bounds at indices **at least** $n$; this is valid because the sums increase. We construct nonnegative decreasing $v_i$ whose partial sums dominate $U_n(T)$, with squared norm strictly below one. This is impossible, since with $a_{47}=0$,
$$
 1=\sum_{i=1}^{46}(a_i-a_{i+1})S_i\le\sum_{i=1}^{46}a_i v_i
 \le\sqrt{\sum_{i=1}^{46}v_i^2}.
$$
Use $r=7$ in the first two rows and $r=8$ thereafter. The following table gives upper bounds on $\sum v_i^2$, rounded up to nine decimals. Both verification procedures use rational arithmetic.

$$
\begin{array}{r|r|r|r|r|r}
 h&\gamma&\text{points}&\text{interpolation}&\text{cells}&\text{interval bound}\\\hline
 840&0.720&140&0.999501506&12&0.999923784\\
 875&0.360&136&0.997805715&6&0.999904488\\
 1450&1.200&99&0.999740268&13&0.999893150\\
 1530&0.450&97&0.999426624&8&0.999838846\\
 1565&0.350&96&0.999693438&9&0.999929368\\
 1580&0.305&95&0.999821299&10&0.999946838\\
 1590&0.260&95&0.999760370&10&0.999895194\\
 1598&0.235&95&0.999825711&10&0.999966087\\
 1603&0.210&95&0.999872923&11&0.999945845\\
 1608&0.180&95&0.999822425&10&0.999976387\\
 1620&0.145&94&0.999774111&9&0.999929487
\end{array}
$$

For precision $D_0$ replace each root $\sqrt x$ by $(1+\lfloor D_0\sqrt x\rfloor)/D_0$, including the upper endpoint for $T$. For the crude estimate round $\sqrt{1/[4(d-1)]}$ up. In each calculation the positive denominator of $f_d$ follows by concavity and endpoint values.

**Interpolation.** Use $D_0=10^{10}$. Check the tangent slope at each applicable $P$. Multiplying the tangent difference by the denominator gives a polynomial of degree at most three with a double root at $P$ and positive values at 0 and 1, verified directly. Hence it is nonnegative on the entire interval. For $T$ use both endpoints and **all** intersections of nonparallel lines in range, including different indices, horizontal bounds and the line $T$ itself. On every consecutive span all $U_n$ are affine. At each point start with differences of the $U_n$ and merge successive blocks with increasing averages until none remain. Repeat each average over its block. Check order, nonnegativity and all prefix inequalities. Linearly interpolating these vectors preserves the required inequalities, and convexity bounds the squared norm by the larger endpoint value.

**Independent interval test.** Use $D_0=2^{42}$ and move the factors $1/n$ in $P$ and $n$ in the initial estimate inside the respective roots. As in [O], verify $f_d'(12/25)>0$ and strict concavity on $[0,1]$: the numerator of $-f_d''$ over the cubed denominator has degree at most five; substitute $p=u/(1+u)$, multiply by $(1+u)^5$ and interpolate at $0,\ldots,5$, obtaining positive coefficients. On a closed cell $[a,b]$ use the decreasing lines at $a$ (round up to the grid) and bound the total by $b$. After taking the suffix minima, start at index zero and repeatedly take the largest secant slope to a later point, reaching the furthest maximizing point. Check the resulting slopes and all intermediate sums. Accept the cell if the squared norm is below $0.99999$; otherwise split at the midpoint rounded down to the grid, including this point on both sides. The finite cell counts above certify termination. This finishes (8).

# Spectral rows and full comparison

We apply [H, (3) through (6)] at $m=46$. To specify the change, put $p=240/(46\cdot45)$, $J=\Gamma(\rho-\mu I)/2$ on two-forms, with $\Gamma$ the action summed over orbitals. In each case below $d$ is a cap on $D$, $x$ a cutoff. Use the scalar
$$
 (d-p+a t)^2(d-x)-\operatorname{Tr}\big[(D-pI-aJ)^2(D-xI)\big]\ge0 \tag{11}
$$
at $a=t=0$, then also at $a=0.66$ with the listed $t$ when present.

For clarity we give all dimension-dependent checks for (11). To bound the total excess by $d-x$, use the polynomial of [T, Excess at degree 32] in cases with no upper endpoint on $\Delta$. The raw calculation tests the coefficients in powers of $s-2$, the replay tests all integers $2\le s\le496/x$. For each of the other eleven cases put $\gamma$ equal to the upper endpoint. If the excess bound fails, there are $s$ modes above $x$ with sum greater than $t_1=d+(s-1)x$, $2\le s\le496/x$. As in [H] use
$$
 e=\frac1{4(d-1)}+\frac{s-1}{4(x-1)},\quad
 z_0=\frac{32s}{46}+\sqrt{\gamma(2se-2s^2/46)},\quad
 b_i=1-\frac{2(i+1)}{i(31+i)} .
$$
Indeed the one-body sum of the modes has trace $2s$ and norm at most $e$ by [B] and the decreasing upper chord. Centered Cauchy gives the bound $z_0$ on its trace pairing with $\rho$. For degree 31 or 32, after $i+1$ pair removals at least $15-i$ pair positions are touched when the output exists, so at most $31+i$ pairs can be restored in the Gaussian argument [G,H]. This gives the displayed $b_i$ in [H, (5)] for both degrees. Hence with $B_{16}=0$ descend for $i=15,\ldots,1$ and then ascend for $i=1,\ldots,16$:
$$
 B_i=1+b_i B_{i+1}+(31-2i)e/i,\quad
 z_i=\min\{(32-2i)e,B_i z_{i-1}/t_i\},\quad
 t_{i+1}=(t_i-1-z_i/i)/b_i.
$$
Here $z_i$ bounds the occupation after $i$ pair removals divided by the corresponding total mass, using commutation with one orbital removal and the $B_i$ on degree 31. The $t_i$ bound consecutive mass ratios from below on degree 32. With the two rounding conventions in [H, The recursion], both calculations verify $t_{i+1}>0$ at every step for all 1332 counts, contradicting zero mass at length 17.

For an eigenvector of $D$ with $\lambda>x$, the expectation of $J$ is at least $\lambda/31-\mu$ by the restoring count at degree 32. Its squared action is bounded by $u=\min\{(30/46)^2,\gamma/[8(x-1)]\}$ by [B,H], using only the first term without a purity cap. Thus for the extra row check
$$
 (\lambda-p)^2+2a(\lambda-p)(\mu-\lambda/31)+a^2 u\le(d-p+a t)^2
$$
at $\lambda=d$, since the left side increases up to $d\le31\mu$. This bounds the squared norm of the shifted operator on that eigenvector. Summing against the positive spectral excess gives (11) without commuting $J$ with $D$.

## Cases

Use [A]'s tests I, II, III for the initial caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. At $r<8$ use the usual overlap tests of [A]; at $r=8$ use (2) and the weaker consequence $|v|\le14/46$ of (5) in the **initial** caps. With $D=D_2$ and initial cap $d_0$ on it, use these **final** caps, including shared endpoints:
$$
 \begin{array}{c|c|c|c|c|c}
 r&\text{case}&\Delta&d&x&t\text{ for }a=0.66\\\hline
 4,5,6&-&\text{all}&d_0&4.9&-\\
 7&\mathrm P&[0.720,\infty)&d_0&5&0.023\\
 7&\mathrm Q&[0.360,0.720]&d(840)&4.1&0.016\\
 7&\mathrm R&[0,0.360]&d(875)&4&0.016\\
 8&\mathrm A&[1.200,\infty)&d_0&5.2&-\\
 8&\mathrm B&[0.450,1.200]&d(1450)&4.3&0.026\\
 8&\mathrm C&[0.350,0.450]&d(1530)&4.1&0.026\\
 8&\mathrm D&[0.305,0.350]&d(1565)&4.1&0.026\\
 8&\mathrm E&[0.260,0.305]&d(1580)&4&0.026\\
 8&\mathrm F&[0.235,0.260]&d(1590)&4&0.026\\
 8&\mathrm G&[0.210,0.235]&d(1598)&4&0.026\\
 8&\mathrm H&[0.180,0.210]&d(1603)&4&0.026\\
 8&\mathrm I&[0.145,0.180]&d(1608)&4&0.026\\
 8&\mathrm J&[0,0.145]&d(1620)&4&0.026
 \end{array}
$$
The caps in Q, R and B through J follow from (8). A positive lower endpoint $\alpha$ gives the additional scalar
$$
 \operatorname{Tr}R_1(Z)^2-512/46-\alpha\ge0 . \tag{12}
$$
No purity restriction is imposed on the triples attaining the other cuts.

Take the finite rows of [T] with the middle-cut equality of [S], in the order in [S]. Specifically $T_{16}(0,1)-1=0$ immediately follows $F-f$ and $1$ at $r=8$. Comparisons between short positions are justified by maximality of the ratio (or solved cuts). A transfer of $l>0$ pairs to the last position leaves a short sum $16-l\le15$ covered by [C]. Use the self-product bound on input 0 only for $r<8$. Keep the move factors and use the final $d$ in the matrix rows involving the cap on $D$. Finish with (11) at zero, then the additional (11) wherever indicated, then (12) whenever the lower endpoint is positive.

# Data and verification

Read **kernel32.jsonl.gz** as lines $[b,r,m,e,V,W,D',J,Y']$. First take $r=4,5,6$ with dash label $b$, then $r=7$ in order P, Q, R and $r=8$ in order A through J. Use $x=e/10$.

* At $r<8$, $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ as in [S]. At $r=8$, use $V=(0,30,30,14)$ with denominator 46 and unused first entry. The pairs $W$ give numerators and denominators of the **initial** bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order.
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
 8&\text{A and J (each)}&832&229&391&116\\
 8&\text{B through I (each)}&833&230&392&116
 \end{array}
$$
In total there are 13247 multipliers, 3623 positive definite blocks, 6215 positive pivots and 1832 zero coordinates, separate from (10). The search used numerical semidefinite optimization with rational correction; only exact checks are needed to use these certificates.

The identities are impossible for a nonpaired maximum since the scalar $1$ contributes strictly positively and the other contributions are zero or nonnegative. A maximal ratio greater than one would require a nonpaired maximizing $Z$. Hence the largest ratio equals one; all five ratios equal one by the trial. Now each cut can be selected, proving the equality assertion as well. Finish by transposition and the two-, four- and six-particle results cited in [T].

## Reproduction and controls

Use Python 3.10+ with assertions enabled. Keep earlier scripts beside the new files for imports and keep the data compressed. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifykernel32.py
python3 -B replaykernel32.py
python3 -B checkkernel32.py
python3 -B checkkernelwords32.py
python3 -B checkpowerkernel32.py
~~~

The first program includes **kernelsign32.py**, **kernelbound32.py** and **powerkernel32.py**, the second **replaykernelsign32.py**, **replaykernelbound32.py** and **replaypowerkernel32.py**. The first uses raw traces and recombines the three sandwiches exactly as in [H], replacing the generator's auxiliary last row. In that notation the centered vector for (11) has coordinates $(0,0,0,1,2-a,2-a)$: now $\binom{30}2/\binom{46}2-1+32/46=p$. The second uses transfer weights and complementary cubic coordinates and forms (11) directly. All recorded multipliers are tested with both pivot orders.

The controls check 13224 paired entries at ordinary caps (without twelve extra spectral rows and eleven purity rows), 448 determinant move comparisons, twelve shifted rows on determinants, 126 high-precision differences for cap tests, 33 boundary tests and 368 rejections of corrupted data. They include ten local complex samples, 39 divided powers, 1023 sign patterns, 72 price rejections, 40 common-phase averages and nonzero mixed terms for both even and odd removals. Both calculations reject the trial cutoff 3 in the last case; both fail the partial-sum test at $h=1603$ if all rows with a nonconstant phase are dropped. These failures concern sufficient tests only.

The last control compares the two dictionaries of power-sum coefficients. It also tests eight centered integer contrasts with two to five groups of equal entries. Count all possible selections from the groups with their binomial multiplicities (1645 count tuples in total). Orthogonalize the constant, linear and quadratic monomials in these counts, omitting the dependent last count. These suffice: the projection is invariant within each group, and averaging any inclusion indicator of order at most two within groups gives a polynomial of at most that degree. The direct values agree exactly with the polynomial, including four examples where every projected mass, the residual and $W_1-u^2$ are strictly positive. The two tests also reject eight corruptions: sign changes of the linear, quintic and degree-eleven terms, and reducing the constant of $\mathcal D$ by $1/100$, each in both programs.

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

* [Y] [Curvature of the pairing orbit and every even cut of 32 fermions from 94 orbitals](https://github.com/DelicateNorman/pc-90157/blob/e9deefd837fe6e41baadc28aeecc2773b0eb010f/curve32.pdf).
