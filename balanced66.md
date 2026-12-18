---
title: "A mixed trace estimate and sharp balanced Yang pairing in 66 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

On $\mathbb C^{66}$ take ordinary exterior multiplication, increasing determinants orthonormal, inner product linear in the second argument. Write $[\,]$ for the coefficient of unit volume. Set $p=22$, $m=33$, $N=66$.

**Theorem.** For arbitrary unit $p$-forms $A,B,C$,
$$
 |[ABC]|^2\le f=\binom{22}{11}^2\bigg/\binom{33}{11}=265830292/103385.
$$
Equality requires and suffices that the forms, up to separate phases, are all the unit normalization of $\omega^{11}$ in the same orthonormal basis, where $\omega=\sum_{i=1}^{33}e_{2i-1} e_{2i}$. The value follows by counting partitions of the pairs. By signed conjugate complementation on the third slot the first two slots test the split matrix in [Q]. Thus for 22 of 44 particles in 66 orbitals at trace $2104098963720$ this is the sharp largest eigenvalue. Precisely the normalized $\omega^{22}$ up to basis and phase attain it.

The new step controls a double contraction using two forms of **different** degrees, 22 and 23. This improves the error estimate in [A, (12)]. We use the fourth projection from [B] only in the upper part of the spectrum. All numerical certificates below are rational; decimals denote exact values.

# Setup

For a form $Y$ let $Y_i$ be its split matrix at sizes $i,\deg Y-i$, with entries $\langle e_I e_J,Y\rangle$. Use $R_i(Y)=Y_iY_i^*$, $\rho_Y=R_1(Y)$, multiplication $L_g$, adjoint removal $\iota_g$, and star defined by $[YZ]=\langle *Y,Z\rangle$. Write $F$ for the maximum squared volume.

By the diagonal reduction and multiplicity argument [B, The hypothetical maximum], we need only exclude a nonpaired diagonal maximizer. To recall the argument, maximize the sum of pairwise squared overlaps among maximizers. A nonproportional pair can be rephased to $\alpha U\pm\beta V$ with $U,V$ orthonormal, $\alpha,\beta>0$, $\alpha^2+\beta^2=1$. Replacing both by $U$ or both by $V$ preserves maximality by the triangle inequality applied to $\alpha^2U^2-\beta^2 V^2$. With probabilities $\alpha^2,\beta^2$ the overlap sum strictly increases on average. For equality repeat on the closed set of maximizers with a multiple largest singular value on fixing some slot: a nonproportional pair always gives this multiplicity on fixing the remaining slot, and both replacements keep it. A paired diagonal maximizer has simple top by the relative factors $\binom{11}j/\binom{22}j$ on the pair strings, at most $1/2$ for $j>0$ [A].

Suppose $X$ is a nonpaired diagonal maximizer with volume $\sqrt F$. Norming of the slot functional, then counting occupation of each orbital in the three slots, give
$$
 F\ge f,\qquad *(X^2)=\sqrt F X,\qquad \rho_X=aI,\quad a=1/3 .
$$
Put $R_i=R_i(X)$, $q_i=\operatorname{Tr}R_i^2$, $B=R_2$, and let $x=u_1\ge u_2\ge\cdots$ be the eigenvalues of $B$. Thus
$$
 q_0=1,\quad q_1=p/3,\quad q_i=q_{p-i},\quad
 n=\binom N2=2145,\quad t=\sum_i u_i=\binom p2=231,\quad q_2=\sum_i u_i^2 .
$$
Reflection is by signed transposition. Also set $n_0=\binom{2p}2=946$.

## Spectral bounds

We have $x<7.219$. Here are details of applying the paired-overlap estimate [A, Upper estimates on four eigenvalues]. At a nearest paired power rephase the coefficient to $x_0\ge0$. On the first nonconstant level the normalized repeated bracket is minus half the squared weight $y$: the tangent to the special unitary orbit fills the positive real eigenspace of the primitive two-form bracket, by the twice differentiated top power and norm, with dimension $66^2-1-33^2-33\cdot34=\binom{66}2-1$. Nearest-point orthogonality leaves the negative space. The next relative factor is $5/21<1/4$, so
$x_0\le |x_0^2-y/2|+(5/21)(1-x_0^2-y)$, giving $x_0\le1/3$ since $x_0<1$. In paired coordinates of a unit top eigenvector, with nonnegative weights summing to $s$, the equal two-form has squared overlap $s^2/m$ with that eigenvector. The first two squared lowering factors are $23/3,20/3$. Thus $xs^2\le m(20/3+1/9)$. The weighted removal Cauchy bound $x\le 2s^2/9+1/3$ in [A] applies by uniform occupations. Combining gives the asserted cap.

For unit eigenvectors $g$ at $v\ge1/2$ we use [A, (3)]:
$$
 \rho_g\preceq G(v)I,\qquad G(v)=\frac{v+a}{(9/2)v^2-v+1/2}.
$$
This uses only paired coordinates [R, Lemma 5.7] and $\rho_X=aI$. The function is decreasing and convex here. Each following row with $D=2$ means $x\le H$ implies $x+u_2<L$. The last row means $u_3<H$.

$$
\begin{array}{c|rrr|rr}
 D&H&L&e&\lfloor1000 y_7\rfloor&\lfloor1000 B_{p,7}\rfloor\\\hline
 2&5.100&9.420&.10637&4727&4574\\
 2&5.450&9.450&.10820&4774&4579\\
 2&5.950&9.500&.11321&4779&4590\\
 2&6.350&9.550&.11952&4736&4605\\
 2&6.650&9.620&.12496&4805&4618\\
 2&6.850&9.680&.12892&4891&4628\\
 2&7.219&9.750&.14005&4741&4654\\
 3&3.850&11.550&.19811&5634&4792
\end{array}
$$
Indeed under a violation the top $D$ eigenvalues sum to at least $L$, and the sum of the corresponding one-body matrices is bounded by $eI$: use $G(H)+G(L-H)$ by convexity in the first seven rows and $3G(H)$ in the last. Apply the removal argument [A, Two, three and four directions]. For $d=p,p-1$ compute backwards from $B_{d,\lfloor d/2\rfloor+1}=0$:
$$
 c_{d,s}=1-\frac{2(s+1)}{s(m-\lceil d/2\rceil+s+1)},\qquad
 B_{d,s}=1+c_{d,s}B_{d,s+1}+(d-2s)e/s .
$$
All $c_{d,s}$ are positive. Starting with $y_1=L$ take six forward steps
$$
 y_{s+1}=\left(y_s-1-\frac{2Da\prod_{i=1}^s B_{p-1,i}}{s\prod_{i=1}^s y_i}\right)/c_{p,s}.
$$
As shown there, the ratio of summed squared removal norms at successive word lengths on $X$ is bounded above by $B_{p,s}$ and below by $y_s$ while these lower bounds stay positive. This uses the sphere average quotient $s+1$ independently of $D$. The six steps stay positive but $y_7>B_{p,7}$, a contradiction.

# The mixed trace estimate

For any unit 23-form $Y$ define $b_i=\operatorname{Tr}(R_i(X)R_i(Y))$. We claim
$$
 b_{20}\le 7242371/8663<837 . \tag{1}
$$
Here the only special property of $X$ used is $\rho_X=I/3$.

On $X\otimes Y$ transfer one index at a time from the first factor to the second by $E=\sum_i\iota_{e_i}\otimes L_{e_i}$. Then
$$
 \left\|\frac{E^r}{r!}(X\otimes Y)\right\|^2
 =\sum_{i=0}^r(-1)^i\binom{p-i}{r-i} b_i
 =\sum_{j=0}^p \mu_j\binom{p-j}r\binom{p+1-j+r}r . \tag{2}
$$
For the first equality split $X$ at $p-r,r$ and multiply the second part by $Y$; the divided transfer gives this up to a common sign. In the exterior norm expansion [A, Linear quantities and sign certificates] the terms exchanging $i$ indices sum to $b_i$ with multiplicity $\binom{p-i}{r-i}$ by choosing the other removed indices. For the second equality decompose into orthogonal strings starting in $\ker E$ at $(j,2p+1-j)$. The commutator $[E,E^*]$ is second degree minus first degree. Iteration at height $p-j$ gives the two binomials, with $\mu_j$ the squared norms at the input, nonnegative and summing to one. Equivalently, the orthogonal strings follow by splitting each level into the kernel and the image of the adjoint and using the commutator on each raise. There is no parity restriction here.

Set $b_i(j)$ by triangular inversion of (2) with unit mass at $j$. For $j=0,\ldots,22$ one has
$$
 17326 b_{20}(j)+253614 b_1(j)+3044 b_3(j)+283 b_{19}(j)+78351 b_{21}(j)
 \le16429116 .
$$
This finite integer check has equality at $8,10,15,20,22$ only. One can also check by substituting
$b_r(j)=\sum_{l=0}^r(-1)^l\binom{p-j}l\binom{p+1-j}l\binom j{r-l}$,
which satisfies (2) by binomial inversion. Average with $\mu_j$. Since $b_i\ge0$ and $b_1=23/3$, this proves (1).

## Two contractions of a primitive multiplier

For maps between exterior powers use the common-index contraction $\mathcal C V=\sum_i\iota_{e_i}V L_{e_i}$ and its Hilbert--Schmidt adjoint $\mathcal D V=\sum_i L_{e_i}V\iota_{e_i}$. At degrees $d_1,d_2$ their commutator $[\mathcal C,\mathcal D]$ is $N-d_1-d_2$. Put
$$
 W_j g=gX,\qquad U=\mathcal D B,\qquad D=W_3^*W_3=U-R_3
$$
by the split formula and $\rho_X=aI$. Hereafter $D$ is this matrix. Let $A$ be the orthogonal projection of $R_3$ onto $\ker\mathcal C$. It is Hermitian. Write $\theta_3=\operatorname{Tr}A^2$, $s=\operatorname{Tr}(A^2 U)$. We show
$$
 \|\mathcal C(W_3 A)\|_{\rm HS}^2\le40s+123\theta_3 . \tag{3}
$$

To see the role of (1), consider the map from families of three-forms $z_I$, indexed by two-subsets, to 23-forms:
$$
 K(z)=\sum_{|I|=2} z_I (\iota_{e_I}X) .
$$
For a unit $Y$ as above,
$$
 \|K^*Y\|^2=\sum_{|I|=2,\,|J|=3}|\langle \iota_{e_J}Y,\iota_{e_I}X\rangle|^2=b_{20}.
$$
This is the split Gram identity on the common degree 20. Therefore $\|K\|^2\le837$. Moreover
$$
 \tfrac12\mathcal C^2(W_3 A)e_i
 =\sum_{|I|=2} A(e_I e_i)(\iota_{e_I}X) .
$$
Indeed, the first contraction on a two-form input $v$ gives $-\sum_j A(e_j v)(\iota_{e_j}X)$ by $\mathcal C A=0$ and the odd degree three. In the second contraction the terms hitting $A$ vanish again after interchanging the two input indices. The two minus signs cancel and passing from ordered to increasing pairs gives the factor two. Since each three-subset occurs three times,
$$
 \|\mathcal C^2(W_3 A)/2\|_{\rm HS}^2\le 3\cdot837\theta_3 .
$$

On maps from degree 3 to $p+3$ the squared factors of $\mathcal C$ and $\mathcal C^2/2$ on a string starting at input degree $j$ are respectively
$$
 (3-j)(42-j),\qquad \binom{3-j}2\binom{43-j}2
$$
by the commutator. For $j=0,1,2,3$ the first is at most 40 plus $2/41$ times the second. Thus the squared norm on the left of (3) is at most
$40\operatorname{Tr}(A^2D)+(6\cdot837/41)\theta_3$.
This gives (3) since $D\preceq U$. Both the order-zero and order-one strings are included.

# Affine quantities

Define
$$
 S_r=\sum_{i=0}^{p-r}(-1)^i\binom{p-i}r q_i,\qquad
 \theta_i=q_i-\sum_{j<i}\frac{\binom{p-j}{i-j}^2}{\binom{N-2j}{i-j}}\theta_j .
$$
Use $X\otimes X$ in place of $X\otimes Y$ in (2). Only even starting indices occur: the weight sum is one and the same sum with signs $(-1)^j$ equals $q_p=1$ by inversion. For $r=0,2,\ldots,p$ recover $\lambda_r$ in order from
$$
 S_r=\sum_{j=0,2,\ldots,r}\binom{p-j}{p-r}\binom{2p-j-r}{p-r}\lambda_j,
 \qquad Z_j=\binom{2p-2j}{p-j}\lambda_j .
$$
Thus $Z_j\ge0$ and $S_0=\|X^2\|^2=F$. Each $\theta_i\ge0$ is the squared norm of the primitive projection of $R_i$, consistently with (3): the divided contraction of order $i-j$ gives $\binom{p-j}{i-j}R_j$, and the corresponding divided lift from the primitive space has squared factor $\binom{N-2j}{i-j}$ [A].

Define $M_j g=(-1)^j *((\iota_g X)X)/\sqrt F$. As in [A, (5), (9); B, (2)],
$$
 W_j^*M_j=R_j,\quad \|M_j\|_{\rm HS}^2=S_j/F,\quad
 W_2^* W_2=B+aI,\quad \mathcal D M_2=2M_3+W_3/2 .
$$
These follow respectively by norming, the divided transfer, the split formula, and the three-removal product rule on $X^2$. Write
$$
 J=t^2/(t+na),\quad \mathcal S=(S_2-J(F-f))/f,\qquad
 \phi(v)=v^2/(v+a),\quad \eta(v)=v/(v+a).
$$
Cauchy--Schwarz on each eigenvector gives $S_2/F\ge\sum_i\phi(u_i)\ge J$, hence $\mathcal S\ge S_2/F$.

## Fourth-order restriction

On the last eight intervals $l\le x\le u$ below, we use
$$
 Z_4/f+\lambda\left(\mathcal S-\phi(l)-\frac{(t-l)^2}{n_0-l-a}\right)-z\ge0,\qquad
 \lambda=21/50 . \tag{4}
$$
Here $\lambda$ without a subscript is a scalar. We specify the application of [B, (3)--(7)], including all dimension changes. Set
$$
 \tau=\binom{20}2\bigg/\binom{40}2,\qquad
 \sigma=\binom{22}4\bigg/\binom{44}4-6\tau\,t/n_0,\quad
 j_0=32/33,\quad H_0=91/11 .
$$
The primitive projection $Y_4=M_4-\tau\mathcal D^2 M_2/2-\sigma W_4$ has squared norm $Z_4/F$. Indeed $\mathcal C M_j=(p-j+1)M_{j-1}$, $M_1=W_1/2$, and $\mathcal D M_2=2M_3+W_3/2$. The divided second lift of $M_2-(t/n_0)W_2$ has squared factor $\binom{40}2$ and its contraction is 39 times the first lift. This gives the coefficients and the norm by orthogonality as in [B, (4)].

Take a unit leading eigenvector $g$ of $B$ in real paired coordinates with weights $r_i$. Set
$$
 P=g^2,\quad D_4=\|PX\|^2,\quad e=G(l),\quad
 R_0=l(l-a-2e)-(22e-2a)^2/2,\quad
 \omega_*=\sqrt{e(e-1/m)} .
$$
Then $\|\iota_g^2 X\|^2\ge R_0>0$ by [B, (5)]: the variance of $\Gamma(\rho_g)$ on $X$, the sum of the orbital weights on occupied indices, is at most $2(22e-2a)^2$ by the range $[2-44e,22e]$ and mean $2a$. Also $1/m\le\gamma=\sum r_i^4\le e$ and $\sum r_i^6-\gamma^2\le\omega_*^2$. Since $W_4^*M_4=R_4$, $D_4>0$. On the unit 26-form $PX/\sqrt{D_4}$ Yang's theorem [R, Theorem 5.5] bounds two-form removal in squared norm by $13\cdot21/33=H_0$ in binomial trace units. Put $q=\sqrt{H_0-D_4/(x+a)}$; it is real by testing against $gX$ and is less than 3.

For $c(y)=(t-y)/(n_0-y-a)$, $v_*=\eta(u)-c(u)$, $C_*=\sigma+6\tau c(l)+2\tau j_0 v_*$, set $\mathcal E=\mathcal S-\phi(l)-(t-l)c(l)$. The projection step of [B, (6)--(7)] gives
$$
 \frac{R_0}{\sqrt{D_4}}-C_*\sqrt{D_4}-2\tau v_* q\sqrt{u+a}\,\omega_*
 \le
 \sqrt{2j_0 Z_4/F}+
 2\tau\sqrt{(j_0 q+\omega_*\sqrt{H_0})^2+325e^2}\sqrt{\mathcal E}.
$$
In detail, subtract $c(x)W_2+(\eta(x)-c(x))W_2\Pi_g$ from $M_2$, where $\Pi_g$ projects onto $g$. The squared error is $S_2/F-\phi(x)-(t-x)c(x)\le\mathcal E$ by monotonicity, and the error at $g$ is perpendicular to the range of $W_2$. The split of $P$ is $2(gg^T-\bigwedge^2 G_g)$ with $G_g$ the skew coefficient matrix of $g$. The exterior square has norm at most $e$ and maps $g$ to $\gamma g$ plus a perpendicular vector of norm at most $\omega_*$. Testing the divided lift at $P$ against $PX/\sqrt{D_4}$, the component at $g$ therefore uses the perpendicular bound $q$ for removal, and the other columns use trace $\binom{26}2=325$. The primitive term uses $\|P\|^2=2(1-\gamma)\le2j_0$. This yields the displayed estimate with the same signs as [B].

Here and below table indices start at zero. Use $[v]_-$ for the floor of $\sqrt v$ to six decimal places, $[v]_+=[v]_-+10^{-6}$. Set
$$
 M_\pm=[(u+a)H_0]_\pm,\quad \Omega=[e(e-1/m)]_+,\quad
 T=R_0/M_+-C_*M_+,\quad V=2\tau v_*[u+a]_+\Omega,
$$
$$
 U_*=(R_0/M_++C_*M_-)/(2H_0),\qquad I_*=\Omega[H_0]_+ .
$$
Both $C_*$ and $\sigma+6\tau c(u)$ are positive. As $D_4=(x+a)(H_0-q^2)$, tangents to the square root and its reciprocal bound the left side below by $T+U_*q^2-Vq>0$ since $T>3V>0$ and $U_*>0$. By Cauchy--Schwarz and $F\ge f$, it suffices for (4) to show
$$
 (T+U_*q^2-Vq)^2-z\left(2j_0+(4\tau^2/\lambda)((j_0 q+I_*)^2+325e^2)\right)>0 .
$$
Drop the fourth power and $V^2q^2$, and replace $-2U_* V q^3$ by $-6U_* V q^2$. For the resulting $A'q^2-B'q+C'$ the floors after multiplication by 1000 are
$$
\begin{array}{c|rrrrr}
 i&T&U_*&V&A'&4A'C'-(B')^2\\\hline
4&2045&476&15&897&9\\
5&2426&504&13&974&11\\
6&2676&523&12&1009&15\\
7&2881&538&11&1022&8\\
8&3002&547&10&1026&16\\
9&3084&553&9&1026&17\\
10&3146&557&9&1037&249\\
11&3164&558&9&1037&248
\end{array}
$$
This proves (4).

# Intervals and spectral error

Use the following closed intervals. The last column lists successive upper limits $w$ on a quantity $W$ and the corresponding $100\delta$. A dash for $z$ means (4) is not used.
$$
\begin{array}{c|rrrrr|l}
 i&l&u&L&h&z&(w,100\delta)\\\hline
0&0&5.100&9.420&.100&-&(102,66),(116,65),(140,65)\\
1&5.100&5.450&9.450&.101&-&(77,58),(90,63),(115,68)\\
2&5.450&5.950&9.500&.101&-&(80,62),(110,70)\\
3&5.950&6.350&9.550&.104&-&(68,54),(102,70)\\
4&6.350&6.650&9.620&.104&1.892&(50,46),(95,70)\\
5&6.650&6.850&9.680&.104&2.693&(30,46),(54,56),(82,68)\\
6&6.850&7.000&9.750&.104&3.301&(21,46),(38,45),(54,52),(75,60)\\
7&7.000&7.090&9.750&.104&3.847&(12,38),(30,38),(65,62)\\
8&7.090&7.150&9.750&.104&4.188&(10,38),(30,38),(62,54)\\
9&7.150&7.190&9.750&.104&4.426&(9,38),(28,38),(60,54)\\
10&7.190&7.205&9.750&.104&4.585&(8,38),(25,38),(58,54)\\
11&7.205&7.219&9.750&.104&4.640&(8,38),(25,38),(58,54)
\end{array}
$$

Write
$$
 \alpha=(a/(a+h))^2,\quad d(b)=\frac a{(h+a)(b+a)},\quad
 z_b(v)=\eta(h)+d(b)(v-h),\quad
 Q_b(v)=(1-\alpha)v-\alpha h^2/a+\alpha(v-h)^2/(b+a).
$$
We have
$$
 2v z_b(v)-(v+a)z_b(v)^2=Q_b(v)+d(b)^2(v-h)^2(b-v).
$$
Put $W_0=q_2-2ht+nh^2$, $R_0'=\mathcal S-(1-\alpha)t+\alpha h^2 n/a$.
We define a matrix $V$ in an eigenbasis of $B$ and use
$Y=M_2-W_2 V$, $\epsilon=\|Y\|_{\rm HS}^2$. For eigenvalues $v=u_i$ with multipliers $V_i$, this error equals $S_2/F-\sum_i(2vV_i-(v+a)V_i^2)$.

**Row zero.** Take $b=b_*=3.85$, $W=W_0$, $d_0=d_1=d(b)$ and $V_i=z_b(u_i)$ on every eigenvector. Define
$$
 R=R_0'-\alpha W_0/(b+a)+d(b)^2\sum_{v=5.10,\,4.32}(v-h)^2(v-b).
$$
Since $u_3<3.85$ only the top two can contribute negative terms to the correction to $Q_b$. The function $(v-h)^2(v-b)_+$ is convex and nondecreasing on the nonnegative line. With both eigenvalues at most $5.10$ and their sum at most $9.42$, the loss is bounded by the sum at $5.10,4.32$ by increasing the sum to the limit and taking an endpoint.

**Other rows.** Take $b=L-x$, $b_*=L-u$, $W=W_0-(l-h)^2$, $d_0=d(u)$ and $d_1=d(b_*)$. Use $\eta(x)$ at the top and $z_b(v)$ on all others. The spectral bounds give $u_i\le b$ for $i>1$. For $l\le y\le u$ put
$$
 R(y)=R_0'-\alpha\left(\frac{W_0-(y-h)^2}{L-y+a}+\frac{(y-h)^2}{y+a}\right).
$$
Keeping $\phi(x)$ at the top gives the error bound below with $R(x)$. We may replace it by $R=R(l)$ or $R(u)$, whichever is larger. Indeed $R(y)$ is convex in $r=1/(L-y+a)$: the second derivative divided by $\alpha$ is
$4g'(y)/r^3+((L+2a)r-2)g''(y)/r^4$ with $g(y)=(y-h)^2/(y+a)$, nonnegative since $y\ge l>L/2$.

**Common conclusion.** Let $I$ be all indices for row zero and all except the first otherwise, and put $w_i=(u_i-h)^2$. We have
$$
 0\le\sum_{i\in I}w_i\le W,\qquad
 \epsilon+d(b)^2\sum_{i\in I}w_i(b-u_i)_+\le R . \tag{5}
$$
Also $V\succeq(\eta(h)-h d_1)I+d_0 B$, since all slopes, including $d(x)$ if the top is treated separately, lie between $d_0,d_1$.

# Third-order estimate

Suppose $W\le w$ with $(w,100\delta)$ from the table. Set
$$
 \beta=3/2+3(\eta(h)-h d_1),\quad
 K=\frac{18(42/62)^2}{4\delta},\quad
 \kappa=\frac{1-G(b_*)}{b_*-1/2},\qquad
 P_*=\max\{10/d_0,\,w K\kappa\}.
$$
For row zero set $A_0=r_1=0$. Otherwise put
$$
 A_0=G(l)(u-h)^4d_0^2,\qquad r_1=G(l)(u-h)^2(d_0^2+d_1^2).
$$
In all rows set $A_1=r_1+w d_1^2 G(b_*)$. We claim
$$
 \left(\beta-\delta-\frac{123}{4P_*}\right)\theta_3
 \le P_* R+K(A_0+A_1 W). \tag{6}
$$

Indeed $W_3^*\mathcal D Y=2U-D(3I_3/2+\mathcal D V)$, where $I_3$ is the identity on three-forms. Also $D=(42/62)U-\mu I_3-A$ for a scalar $\mu$: $\mathcal C R_3=20B$, $\mathcal C U=62B$ plus a scalar matrix since $\mathcal C B$ is scalar. Pair with $A$, which annihilates scalars and all lifts. Taking real parts as in [A, (10)--(11)] gives
$$
 \beta\theta_3+d_0s
 \le \sqrt{(40s+123\theta_3)\epsilon}
   +\frac{42}{62}|\operatorname{Tr}(A U\mathcal D V)|.
$$
Here we used (3) and $3I_3/2+\mathcal D V\succeq\beta I_3+d_0 U$. Bound the first term by $P_*\epsilon+d_0s+123\theta_3/(4P_*)$.

For the second term set
$C_B=\mathcal C((B-hI_2)^2)$, $C_V=\mathcal C((V-\eta(h)I_2)^2)$ with $I_2$ the two-form identity. By [A, (13)],
$$
 |\operatorname{Tr}(A U\mathcal D V)|^2\le 9\theta_3\operatorname{Tr}(C_B C_V).
$$
This is the compression of the crossed blocks in the product of lifts: centering preserves the pairing, the direct lift is killed by $A$, and the two compressions together cost at most three in norm.

Write $\rho_i$ for the one-body matrix of a unit eigenvector at $u_i$; each has trace two. Then $C_B=\sum_i w_i\rho_i$, and in $C_V$ the terms carry additional factors $d(b)^2$ on $I$ and $d(x)^2$ at the separately treated top, if any. For $i\in I$,
$$
 \rho_i\preceq\left(G(b_*)+\kappa(b-u_i)_+\right)I_1 .
$$
Indeed interpolate between $1$ at $1/2$ and $G(b_*)$ at $b_*$, since $G(1/2)\le1$, $G$ is convex and $b\ge b_*$. Below the chord interval use $\rho_i\preceq I_1$, and above it use monotonicity. Expanding the trace over $I\times I$ and applying (5) gives a contribution to half the trace at most
$w d_1^2 G(b_*) W + w\kappa(R-\epsilon)$.
If the top is treated separately, use $\rho_1\preceq G(l)I_1$ on each term involving it. This adds at most $A_0+r_1 W$ by monotonicity of $(x-h)d(x)$ and $(x-h)^2 d(x)$ for $x\ge l$. Hence
$$
 \tfrac12\operatorname{Tr}(C_B C_V)\le A_0+A_1 W+w\kappa(R-\epsilon).
$$
Completing the square with $\delta\theta_3$ now gives (6), since $wK\kappa\le P_*$ and $\epsilon\le R$.

# Rational sign certificate

For the single $R$ of row zero and for **each** endpoint choice in every other row, expand the following expressions in order:

1. $w_{\rm last}-W$ for the last limit in that row.
2. For each listed $(w,100\delta)$, the left side of (6) **minus** its right side, with those parameters.

Each expansion uses the constant 1 followed by ten columns specified below. In the last column $F$ means $F-f$, $R$ is the selected spectral error bound, $z$ is the left side of (4), and $L'$ denotes $W$ minus the preceding limit in that row (zero as the preceding limit for the first part). In particular $L'$ denotes $W$ itself for that first part. The $\theta$ and $Z$ columns list subscripts. Neither $L'$ nor $z$ is used for the initial limit certificate.

$$
\begin{array}{c|l|l|l}
 \text{code}&\theta& Z &\text{other}\\\hline
0&19,21&4,6,8,10,16,20&F,R\\
1&5,11,14,15,17,19,21&4,16&F\\
2&11,14,17,19,21&4,8,10&F,L'\\
3&11,14,15,17,19,21&4,8,16&F\\
4&5,14,15,17,19,21&4,10,16&F\\
5&14,19,21&4,6,8,10,20&F,R\\
6&5,13,15,17,19&4,10,16,20&F\\
7&5,14,15,17,19,21&4,16&F,z\\
8&11,14,15,17,19&4,8,16&F,L'\\
9&14,17,19&4,6,8,10,16&F,R\\
10&5,13,15,17,19&10,16,20&F,z\\
11&5,11,13,15,17,19&10,16&F,z\\
12&5,11,14,15,17,19&16&F,L',z\\
13&11,14,15,17,19,21&4,8&F,L'\\
14&5,11,15,17,19&10,16&F,L',z\\
15&11,14,15,17,19,21&16&F,L',z\\
16&5,9,13,15,17,19&10&F,z,R\\
17&5,13,15,17,19,21&10,16&F,z\\
18&11,14,15,17,19&10,16&F,L',z\\
19&9,13,15,17,19&10&F,L',z,R\\
20&5,13,15,17,19,21&10&F,L',z\\
21&11,14,17,19&4,8,10,16&F,R
\end{array}
$$
The codes in order, with one group per endpoint, are
$$
\begin{array}{c|l|l}
 i&\text{single or left}&\text{right}\\\hline
0&0,1,2,2&\\
1&0,3,2,2&0,1,2,2\\
2&0,3,2&0,4,2\\
3&0,1,2&5,6,2\\
4&0,7,8&9,10,8\\
5&9,11,12,13&9,10,12,13\\
6&9,11,14,15,2&9,16,14,15,2\\
7&9,16,17,18&9,19,20,18\\
8&9,19,20,12&21,19,20,12\\
9&21,19,20,12&21,19,20,12\\
10&21,19,20,12&21,19,20,12\\
11&21,19,20,12&21,19,20,12
\end{array}
$$

All expressions are affine in $q_2,\ldots,q_{11}$. Use the zero vector and the ten coordinate vectors, prepend $1,22/3$ and complete by reflection. At these eleven inputs evaluate the columns in the stated order and solve the resulting system against the expression to be expanded. Exact elimination gives 88 nonsingular systems; the floor of $10^9$ times the minimum over all 968 coefficients is 39702. The smallest constant coefficient has floor 723 after multiplication by 1000. Thus all expansions are strictly positive when their nonconstant columns are nonnegative.

For the actual choice in (5), the first certificate gives $W<w_{\rm last}$. Since $W\ge0$, choose a part containing it, including endpoints. Then $L'\ge0$ and $W\le w$. All required columns are nonnegative, since (4) is used only on rows 4--11. This forces the strict opposite of (6). There is no nonpaired diagonal maximizer, proving the theorem.

The accompanying verifybalanced66.py implements the integer and rational checks. The second calculation replaybalanced66.py uses the alternating primitive projector in two-copy coordinates and real root isolation for the full quartics. The examples in checkbalanced66.py test signs, indexing and normalization; no example is used to infer a universal inequality.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/a774d9defe4eafbf8972fd5717009bef9097613b) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp balanced Yang pairing in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a774d9defe4eafbf8972fd5717009bef9097613b/balanced54.pdf). [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a774d9defe4eafbf8972fd5717009bef9097613b/balanced60.pdf).
