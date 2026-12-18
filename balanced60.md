---
title: "Sharp balanced Yang pairing in 60 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Take $k=10$, $p=20$, $m=30$, $N=60$, and use ordinary exterior multiplication on $\mathbb C^N$. Increasing determinants are orthonormal. The inner product is linear in the second argument and brackets take the coefficient of unit volume.

**Theorem.** For arbitrary complex unit $p$-forms $A,B,C$,
$$
 |[ABC]|^2\le f=\binom{20}{10}^2\bigg/\binom{30}{10}=238704752/210105.
$$
Equality holds precisely for three copies, up to separate phases, of
$$
 P_k=\frac{\omega^k}{k!\sqrt{\binom mk}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
in one common orthonormal basis. In [Q] this gives the sharp top eigenvalue for twenty of forty fermions in 60 orbitals at trace $137846528820$. Signed conjugate complementation of the third slot gives the state; the other two slots test its split matrix. Thus exactly the normalized powers $\omega^{20}$ maximize, up to basis and phase. The trial value follows by counting partitions of the thirty pairs.

We use the moment and removal identities of [A] but need a further inequality. Its test input is the exterior square of a leading eigenvector of a two-particle reduction. Projecting both the test and its error gives a lower bound on the fourth component in a decomposition of $X\otimes X$. We give a rational certificate for all ranges of the leading eigenvalue.

# The hypothetical maximum

For a form $Y$, write $Y_i$ for its split matrix with entries $\langle e_I e_J,Y\rangle$ at sizes $i,\deg Y-i$, $R_i(Y)=Y_i Y_i^*$, $\rho_Y=R_1(Y)$. Use $L_g$ for multiplication by $g$, $\iota_g=L_g^*$, and star fixed by $[YZ]=\langle *Y,Z\rangle$ in complementary degrees.

Let $F$ be the maximum squared volume. By the diagonal reduction and multiplicity argument in [A, Setup; B, Equality and all triples], it suffices to exclude a nonpaired diagonal maximizer. In brief, among maximizers maximize the sum of pairwise squared absolute overlaps. A nonproportional pair, after rephasing, has the form $\alpha U\pm\beta V$ for orthonormal $U,V$ and $\alpha,\beta>0$, $\alpha^2+\beta^2=1$. Either diagonal replacement preserves maximality by the triangle inequality on $\alpha^2 U^2-\beta^2 V^2$. The overlap sum increases on average with the squared weights. Repeat on the closed set of maximizers having a multiple largest singular value upon fixing some slot: the slot opposite a nonproportional pair always has this multiplicity by symmetry. A paired diagonal triple has no such multiplicity since the relative singular factors are $\binom kj/\binom{2k}j$, simple at $j=0$ and at most $1/2$ otherwise.

Suppose then that $X$ is a nonpaired diagonal maximizer, phased for $[X^3]=\sqrt F$. Norming of the slot functional and counting an occupied orbital in the three identical slots give
$$
 F\ge f,\qquad *(X^2)=\sqrt F X,\qquad \rho_X=aI,\quad a=1/3.
 \tag{1}
$$
Put $R_i=R_i(X)$, $q_i=\operatorname{Tr} R_i^2$, and write $B=R_2$, $x=u_1\ge u_2\ge\cdots$ for the matrix and its eigenvalues. Then
$$
 q_0=1,\quad q_1=p/3,\quad q_i=q_{p-i},\qquad
 n=\binom N2=1770,\quad \sum u_i=t=\binom p2=190,\quad \sum u_i^2=q_2.
$$
Reflection uses signed transposition. Also set $n_0=\binom{2p}2=780$.

## Spectral bounds

The following table lists impossible conditions. Decimals in this note are exact.
$$
\begin{array}{c|c|c|c}
 D&\text{condition}&e&y_1\\\hline
 2&x\le4.750,\ x+u_2\ge8.65&.11734&8.65\\
 2&x\le5.850,\ x+u_2\ge8.79&.13139&8.79\\
 2&x\le6.552,\ x+u_2\ge8.95&.15071&8.95\\
 3&u_3\ge3.53&.21850&10.59\\
 4&u_4\ge3.4&.30402&13.6
\end{array}
$$
We also have $x<6.552$.

Here are details of applying [A, Upper estimates on four eigenvalues]. In the nearest-pair test there the second nonconstant relative factor is now $9/38<1/4$. For the largest absolute paired overlap $x_0<1$ and the first-level squared weight $y$, the same negative sign follows by orthogonality to the special unitary orbit. Indeed the positive real eigenspace of the primitive two-form bracket is tangent, of dimension $60^2-1-30^2-30\cdot31=\binom{60}2-1$, by the twice differentiated top power and norm as in [A]. Thus
$x_0\le |x_0^2-y/2|+(9/38)(1-x_0^2-y)$ gives $x_0\le1/3$.
For paired weights of a top eigenvector summing to $s$, testing at the equal two-form and using the first two lowering factors $7,6$ gives $x s^2\le30(6+1/9)$. The weighted Cauchy estimate in [A] is unchanged by (1): $x\le 2s^2/9+1/3$. These bounds give $x<6.552$.

For any unit eigenvector $g$ at $u\ge1/2$, [A, (3)] applies since its proof requires only the paired coordinates [R, Lemma 5.7] and uniform occupations:
$$
 \rho_g\preceq G(u)I,\qquad G(u)=\frac{u+a}{(9/2)u^2-u+1/2}.
$$
The function decreases and is convex here. Each table row implies $\sum_{i\le D}u_i\ge y_1$ and $\sum_{i\le D}\rho_{g_i}\preceq eI$ for orthonormal eigenvectors. For $D=2$ check $G(H)+G(y_1-H)\le e$ with $H$ the indicated cap on $x$, using convexity. For $D>2$ check $D G(y_1/D)\le e$.

To see the contradiction, use [A, Two, three and four directions]. For $d=p,p-1$ set
$$
 c_{d,s}=1-\frac{2(s+1)}{s(m-\lceil d/2\rceil+s+1)},\quad
 B_{d,\lfloor d/2\rfloor+1}=0,\quad
 B_{d,s}=1+c_{d,s}B_{d,s+1}+(d-2s)e/s
$$
in descending order. All $c_{d,s}$ are positive. Starting from the listed $y_1$ take six forward steps:
$$
 y_{s+1}=\left(y_s-1-\frac{2Da\prod_{i=1}^s B_{p-1,i}}{s\prod_{i=1}^s y_i}\right)/c_{p,s}.
$$
As proved there by averaging over the $D$ directions, the ratio of the summed squared removal norms at successive word lengths on $X$ is bounded above by $B_{p,s}$ and below by $y_s$ while these lower bounds stay positive. The averaging quotient is $s+1$ independently of $D$.

Here are the floors after multiplying by 1000; in each row $y_7>B_{p,7}$.
$$
\begin{array}{rrrrrrr|r}
 y_1&y_2&y_3&y_4&y_5&y_6&y_7&B_{p,7}\\\hline
8650&7637&6847&6099&5346&4567&3753&3726\\
8790&7757&6950&6190&5430&4649&3837&3747\\
8950&7878&7034&6241&5453&4649&3817&3776\\
10590&8919&7767&6780&5865&4980&4103&3878\\
13600&11873&11046&10592&10327&10139&9957&4007
\end{array}
$$

# Coordinates and maps

Use the common-index contraction $\mathcal C V=\sum_i\iota_{e_i} V L_{e_i}$ and its Hilbert–Schmidt adjoint $\mathcal D V=\sum_i L_{e_i}V\iota_{e_i}$. Put
$$
 S_s=\sum_{i=0}^{p-s}(-1)^i\binom{p-i}s q_i,\qquad
 \theta_i=q_i-\sum_{j<i}\frac{\binom{p-j}{i-j}^2}{\binom{N-2j}{i-j}}\theta_j.
$$
For even $s=0,2,\ldots,p$ recover $\lambda_s$ in order from
$$
 S_s=\sum_{j=0,2,\ldots,s}\binom{p-j}{p-s}\binom{2p-j-s}{p-s}\lambda_j,\qquad
 Z_j=\binom{2p-2j}{p-j}\lambda_j .
$$
Use the maps from degree $j$ to $p+j$
$$
 W_j g=gX,\qquad M_jg=(-1)^j *((\iota_g X)X)/\sqrt F.
$$
As in [A, Linear quantities and sign certificates; What the spectral estimate leaves],
$$
 \theta_j,Z_j\ge0,\quad W_j^*M_j=R_j,\quad S_0=F,\quad
 \|M_j\|_{\rm HS}^2=S_j/F,\quad W_2^* W_2=B+aI .
 \tag{2}
$$

For clarity, norming gives the mixed matrix in (2) by moving $g$ past $p-j$ indices. The split formula [B, (3)] gives the last identity and, by summing over removed subsets, $S_j$. The squared norm of the component of $R_i$ killed by $\mathcal C$ is $\theta_i$ by the lift commutator $[\mathcal C,\mathcal D]=N-d_1-d_2$ on rectangular maps at degrees $d_1,d_2$. The $\lambda_j$ are the squared string components of $X\otimes X$ under $\sum L_{e_i}\otimes\iota_{e_i}$, starting in the lowering kernel at degrees $(j,2p-j)$. The divided raise of order $p-s$ gives the displayed factors by the commutator, the second degree minus the first in lowering-raising order. Initially both parities occur; $q_p=\sum(-1)^j\lambda_j=1=\sum\lambda_j$ eliminates odd indices. These arguments need only $N=3p$ here.

# A lower bound using a square

This section is used on six closed intervals $l\le x\le u$ with $l\ge5.85$. The new inequality is
$$
 \frac{Z_4}{f}+\lambda\left(\mathcal S-
   \frac{l^2}{l+a}-\frac{(t-l)^2}{n_0-l-a}\right)\ge z,
 \qquad \lambda=12/25 ,
 \tag{3}
$$
where $J=t^2/(t+na)$, $\mathcal S=(S_2-J(F-f))/f$. Here $\lambda$ without a subscript is a fixed scalar. We have $\mathcal S\ge S_2/F\ge J$: by (2), Cauchy–Schwarz on eigenvectors yields $S_2/F\ge\sum_i u_i^2/(u_i+a)\ge J$.

## Fourth-order projection

Let $\mathcal L=\mathcal D^2/2$ and set
$$
 \tau=\binom{18}2\bigg/\binom{36}2,\quad
 \sigma=\binom{20}4\bigg/\binom{40}4-6\tau\,t/n_0,\quad
 Y_4=M_4-\tau\mathcal L M_2-\sigma W_4 .
$$
Then
$$
 \mathcal C Y_4=0,\qquad \|Y_4\|_{\rm HS}^2=Z_4/F .
 \tag{4}
$$
Here is the normalization. We have $\mathcal C M_j=(p-j+1)M_{j-1}$ by moving one removal across the star and counting the indices left in $\iota_g X$. Indeed $\iota_{e_i}(*Z)=(-1)^{\deg Z}*(e_i Z)$ and $\iota_{e_i g}X=(-1)^{j-1}\iota_{e_i}\iota_g X$ for $\deg g=j-1$. Also $M_0=W_0$, $M_1=W_1/2$ by (1) and the derivative of $X^2$. Since $\mathcal C W_j=(2p-j+1)W_{j-1}$, the difference $Y_2=M_2-(t/n_0)W_2$ is killed by $\mathcal C$.

As in [A, (9)], $\mathcal D M_2=2M_3+W_3/2$ by the product rule on three removals from $X^2$. In particular,
$$
 M_3=\tfrac12\mathcal D Y_2+
 \left(\binom p3\bigg/\binom{2p}3\right)W_3.
$$
Now $\mathcal L W_2=6W_4$ and $\mathcal C\mathcal L Y_2=35\mathcal D Y_2$ by the commutator. Thus
$$
 M_4=Y_4+\tau\mathcal L Y_2+
 \left(\binom p4\bigg/\binom{2p}4\right)W_4
$$
is an orthogonal decomposition with $\mathcal C Y_4=0$. The middle squared norm is $\tau^2\binom{36}2\|Y_2\|_{\rm HS}^2$; the last uses $\|W_4\|_{\rm HS}^2=\binom{40}4$. Comparing with $S_2,S_4$ above gives $\|Y_2\|_{\rm HS}^2=Z_2/F$ and (4).

## Testing $Y_4$ on the square

Let $g$ be a unit top eigenvector of $B$, in paired coordinates $g=\sum_i r_i e_{2i-1}e_{2i}$ with $r_i\ge0$. Write
$$
 P=g^2,\quad R=\|\iota_g^2 X\|^2,\quad D=\|PX\|^2,\quad b=x+a,
 \quad e=G(l),\quad j_0=29/30,\quad H_0=38/5 .
$$
Here $\|gX\|^2=b$. Put $\gamma=\sum_i r_i^4$. By (3) of [A] and Cauchy–Schwarz, $1/30\le\gamma\le e$, so $\|P\|^2=2(1-\gamma)\le 2j_0$.

We first prove
$$
 R\ge R_0=l(l-a-2e)-(20e-2a)^2/2 .
 \tag{5}
$$
Write $h_g=\iota_g X$, $V=\Gamma(\rho_g)$, $g'=\sum_i r_i^3 e_{2i-1}e_{2i}$. Here $\Gamma(H)=\sum_{ij}H_{ij}L_{e_i}\iota_{e_j}$. In these coordinates
$$
 [\iota_g,L_g]=1-V,\qquad
 \iota_g V= V\iota_g+2\iota_{g'}.
$$
The first is by anticommutation, and the second by counting the two removed orbital weights. Let $\Delta=g h_g-xX$. This is orthogonal to $X$, and the commutators give
$$
\begin{aligned}
 R&=x^2+\|\Delta\|^2-x+\langle h_g,V h_g\rangle,\\
 \langle h_g,V h_g\rangle
   &=2ax-2x\gamma+\operatorname{Re}\langle\Delta,(V-2a)X\rangle .
\end{aligned}
$$
For the second line use $\langle h_g,\iota_{g'}X\rangle=x\gamma$ by the eigenvector equation. On $X$ the mean of $V$ is $2a$ by (1). Its eigenvalues on $p$-forms are in $[2-40e,20e]$ by counting occupied and vacant orbitals; the sum of all weights is two. The variance is bounded by the product of the distances from the mean to the endpoints, here $2(20e-2a)^2$. Completing the square in $\Delta$ gives (5). In particular $R>0$, so $D>0$ by $W_4^*M_4=R_4$.

For the linear map $T=\bigwedge^2 G_*$, where $(G_*)_{ij}=\langle e_i e_j,g\rangle$, the split of $P$ at size two is
$$
 P_2=2(gg^T-T).
$$
Indeed its $(ij,kl)$ entry is $2((G_*)_{ij}(G_*)_{kl}-(G_*)_{ik}(G_*)_{jl}+(G_*)_{il}(G_*)_{jk})$. Thus $T$ is real symmetric, $\|T\|\le e$ by the paired blocks, and
$$
 Tg=g'=\gamma g+w,\quad w\perp g,\quad
 \|w\|^2=\sum_i r_i^6-\gamma^2\le e(e-1/30)=:\omega_*^2 .
$$
We will use a real orthonormal basis of two-forms starting with $g$. Denote the others by $v_i$ and let $\Pi$ be projection onto $g$. For any map $Y$ of the same degrees as $M_2$, expansion of the divided lift gives
$$
 (\mathcal L Y)P=2(g-Tg)Yg-2\sum_i(Tv_i)Yv_i .
 \tag{6}
$$
Indeed the expansion before inserting $P_2$ is $\sum_{|I|=2} e_I Y(\iota_{e_I}P)$.

Put $c(y)=(t-y)/(n_0-y-a)$, $\eta(y)=y/(y+a)$ and
$$
 Y=M_2-c(x)W_2-(\eta(x)-c(x))W_2\Pi .
$$
Then $Yg$ is orthogonal to the range of $W_2$ by (2), and
$$
 \|Y\|_{\rm HS}^2=S_2/F-\frac{x^2}{b}-\frac{(t-x)^2}{n_0-b}
 \le\mathcal S-\frac{l^2}{l+a}-\frac{(t-l)^2}{n_0-l-a}=:\mathcal E .
$$
Use (2) and $\|W_2\|_{\rm HS}^2=n_0$. The derivative of the sum of the two subtracted fractions at $y$ is $(\eta(y)-c(y))(2-\eta(y)-c(y))>0$ on the intervals in question.

Set $Q=PX/\sqrt D$. Yang's two-particle theorem [R, Theorem 5.5] in 60 orbitals, applied at degree 24 and converted to binomial trace, gives $\|\iota_v Q\|^2\le H_0\|v\|^2$ for two-forms $v$. In fact $H_0=12\cdot19/30$. Since $\langle gX,\iota_g Q\rangle=\sqrt D$, the projection of $\iota_g Q$ orthogonal to $gX$ has norm at most
$$
 q=\sqrt{H_0-D/b},\qquad 0\le q\le\sqrt{H_0}<3 .
$$
With $wX\perp gX$ and $\|wX\|\le\sqrt b\|w\|$, this gives
$$
 |\langle Q,(\mathcal L(W_2\Pi))P\rangle|
 \le 2\big(j_0\sqrt D+q\sqrt b\,\omega_*\big).
$$
For (6) applied to the error $Y$, the first inner product before the factor two is bounded by $(j_0q+\omega_*\sqrt{H_0})\|Yg\|$ by the orthogonality of $Yg$. For the others use
$$
 \sum_i\|\iota_{Tv_i}Q\|^2\le e^2\operatorname{Tr}R_2(Q)=276e^2.
$$
Consequently
$$
 |\langle Q,(\mathcal L Y)P\rangle|
 \le 2\sqrt{(j_0 q+\omega_*\sqrt{H_0})^2+276 e^2}\sqrt{\mathcal E}.
$$

Now $R/\sqrt D=\langle Q,M_4 P\rangle$. Apply (4), $\mathcal L W_2=6W_4$ and the preceding two inequalities. With
$$
 B_*=u+a,\quad v_*=\eta(u)-c(u),\quad
 C_*=\sigma+6\tau c(l)+2\tau j_0 v_*
$$
and using $0<\eta(x)-c(x)\le v_*$, $c(x)\le c(l)$, we obtain
$$
 \frac{R_0}{\sqrt D}-C_*\sqrt D-2\tau v_* q\sqrt{B_*}\,\omega_*
 \le\sqrt{2j_0 Z_4/F}
   +2\tau\sqrt{(j_0 q+\omega_*\sqrt{H_0})^2+276 e^2}\sqrt{\mathcal E}.
 \tag{7}
$$
Both $C_*$ and $\sigma+6\tau c(u)$ are positive. By Cauchy–Schwarz and $F\ge f$, the right side is at most
$$
 \sqrt{Z_4/f+\lambda\mathcal E}\,
 \sqrt{2j_0+(4\tau^2/\lambda)((j_0 q+\omega_*\sqrt{H_0})^2+276 e^2)} .
$$

## Scalar check for (3)

The intervals and the required values $z$ are
$$
\begin{array}{c|ccc}
 &l&u&z\\\hline
 3&5.850&6.050&1.700\\
 4&6.050&6.200&2.175\\
 5&6.200&6.320&2.570\\
 6&6.320&6.415&2.920\\
 7&6.415&6.490&3.215\\
 8&6.490&6.552&3.455
\end{array}
$$
Here are exact sign instructions. For $\sqrt y$ denote by $[y]_-$ its floor at six places after the decimal point and $[y]_+=[y]_-+10^{-6}$. Put
$$
 M_\pm=[B_*H_0]_\pm,\quad \Omega=[e(e-1/30)]_+,\quad
 V_*=2\tau v_*[B_*]_+\Omega,\quad I_*=\Omega[H_0]_+ ,
$$
$$
 T_*=R_0/M_+-C_* M_+,\qquad U_*=(R_0/M_+ + C_* M_-)/(2H_0).
$$
Since $D=b(H_0-q^2)$, tangent estimates for the square root and its reciprocal show that the left side of (7) is at least $T_*+U_*q^2-V_*q$. This is positive since $T_*>3V_*>0$ and $U_*>0$. Square it and subtract
$$
 z\left(2j_0+(4\tau^2/\lambda)((j_0 q+I_*)^2+276 e^2)\right).
$$
Drop the nonnegative fourth power and $V_*^2 q^2$, and bound the cubic below by $-6U_* V_*q^2$. This gives a quadratic $Aq^2-Bq+C$; the floors after multiplying by 1000 are
$$
\begin{array}{c|rrrrr}
 &T_*&U_*&V_*&A&4AC-B^2\\\hline
 3&1927&473&16&998&86\\
 4&2170&493&14&1101&107\\
 5&2352&509&13&1174&119\\
 6&2500&521&12&1229&101\\
 7&2619&531&11&1271&108\\
 8&2712&539&10&1304&125
\end{array}
$$
This proves (3), including both endpoints.

# Spectrum and the third component

Put $\phi(s)=s^2/(s+a)$. For a contact point $h$ set $\alpha=(a/(h+a))^2$ and
$$
 Q_b(s)=(1-\alpha)s-\alpha h^2/a+\alpha(s-h)^2/(b+a).
$$
Then $\phi(s)-Q_b(s)=\alpha(s-h)^2(b-s)/((b+a)(s+a))$ and $\mathcal S\ge\sum\phi(u_i)$.

For $x\le4.75$ take $h=1/10$ and $b=3.4$. Only three eigenvalues can exceed $b$. The loss $(Q_b-\phi)_+$ is convex and nondecreasing on the nonnegative line by differentiation. The first two eigenvalues are each at most 4.75 and have sum below 8.65, so their total loss is at most the loss at $4.75,3.90$ (increase the sum to 8.65 and take an endpoint). Also $u_3<3.53$. Thus
$$
 \mathcal S\ge T_0=\sum_i Q_b(u_i)+\sum_{v=4.75,3.90,3.53}(\phi(v)-Q_b(v)).
$$
The certificate below gives $T_0-\mathcal S>0$, excluding this range.

Now use the eight intervals given here. Each has $x+u_2<L$ by the direction tests.
$$
\begin{array}{c|cc|ccccc}
 &l&u&L&h&\delta&w&z\\\hline
1&4.750&5.450&8.79&.100&.55&70&0\\
2&5.450&5.850&8.79&.100&.55&50&0\\
3&5.850&6.050&8.95&.104&.40&49&1.700\\
4&6.050&6.200&8.95&.104&.40&41&2.175\\
5&6.200&6.320&8.95&.104&.40&37&2.570\\
6&6.320&6.415&8.95&.104&.40&34&2.920\\
7&6.415&6.490&8.95&.104&.40&32&3.215\\
8&6.490&6.552&8.95&.104&.40&30&3.455
\end{array}
$$
For $l\le y\le u$ set
$$
 W(y)=q_2-2ht+nh^2-(y-h)^2,\quad
 R(y)=\mathcal S-(1-\alpha)t+\alpha h^2 n/a
 -\alpha\left(\frac{W(y)}{L-y+a}+\frac{(y-h)^2}{y+a}\right).
$$

Take $b=L-x$. Keep $\phi(x)$ at the top and use $Q_b$ elsewhere: $R(x)\ge0$. The function $R(y)$ is convex in $1/(L-y+a)$ on this interval. Indeed, writing this variable as $s$, the only nonlinear part is $\alpha((L+2a)s-2)g(y)$ with $g(y)=(y-h)^2/(y+a)$. Apart from $\alpha$, the second derivative is $4g'(y)/s^3+((L+2a)s-2)g''(y)/s^4\ge0$ since $y>L/2$. Thus for some endpoint $y=l$ or $u$,
$$
 R(y)\ge R(x)\ge0,\qquad 0\le W(x)=\sum_{i>1}(u_i-h)^2\le W(l).
 \tag{8}
$$
For either endpoint the first certificate in its pair will prove $w-W(l)>0$ under $R(y)\ge0$.

## The third-order estimate

We state all changes to [A, (8)–(13)]. Use
$$
\begin{aligned}
 d(s)&=\frac{a}{(h+a)(s+a)},\quad d_0=d(u),\quad d_1=d(L-u),\\
 \beta&=3/2+3(h/(h+a)-h d_1),\qquad
 K=\frac{18(38/56)^2}{4\delta},\\
 A_0&=G(l)(u-h)^4d_0^2,\\
 A_1&=G(l)(u-h)^2(d_0^2+d_1^2)+w d_1^2 G(L-u),\\
 \kappa&=\frac{1-G(L-u)}{L-u-1/2},\qquad
 P_*=\max\{74/(4d_0),\,wK\kappa\}.
\end{aligned}
$$
We claim that under (8) and $W(l)\le w$,
$$
 (\beta-\delta)\theta_3\le P_*R(y)+K(A_0+A_1 W(l)).
 \tag{9}
$$

Define $V$ in the eigenbasis of $B$ by $\eta(x)$ at the top and the line $z_b(v)=\eta(h)+d(b)(v-h)$ on the others. The slopes $d(x),d(b)$ are between $d_0$ and $d_1$, so $V\succeq(\eta(h)-h d_1)I+d_0 B$. With $Y=M_2-W_2 V$ (now using this multiplier instead of the one in the square test), $\epsilon=\|Y\|_{\rm HS}^2$, we have
$$
 \epsilon+d(b)^2\sum_{i>1}(u_i-h)^2(b-u_i)\le R(y).
 \tag{10}
$$
Use $2v z_b(v)-(v+a)z_b(v)^2=Q_b(v)+d(b)^2(v-h)^2(b-v)$ in (2), and (8).

Let $A$ denote the projection of $R_3$ onto $\ker\mathcal C$, put $U=\mathcal D B$, $D=W_3^*W_3=U-R_3$ by the split identity and (1). Then $R_3=A+(18/56)U+\mu I$ for some scalar $\mu$, since $\mathcal C R_3=18B$ and $\mathcal C U=56B+\mathcal D\mathcal C B$ with $\mathcal C B$ scalar. The identity $\mathcal D M_2=2M_3+W_3/2$ and $\mathcal D(W_2 V)=W_3\mathcal D V$ give
$$
 W_3^*\mathcal D Y=2U-D(3I/2+\mathcal D V).
$$
Pairing with $A$, orthogonal to all lower lifts, gives for $s=\operatorname{Tr}(A^2 U)$
$$
 \beta\theta_3+d_0s
 \le\|\mathcal C(W_3 A)\|_{\rm HS}\sqrt\epsilon+
     (38/56)|\operatorname{Tr}(A U\,\mathcal D V)|.
$$
As in [A, (12)], the first squared norm is at most $74s$. In detail, on maps between degrees 3 and 23 the squared contraction factors from the commutator are $114,74,36,0$ on strings starting at input degrees $0,1,2,3$. The projection of $W_3 A$ onto the first space, maps $g\mapsto gZ$, has squared norm at most $\binom{20}3\operatorname{Tr}(A^2 R_3)/\binom{40}3$: only the third split term survives the pairing with $A$, then apply Cauchy–Schwarz to the two split matrices. Thus the bound is
$$
 74\operatorname{Tr}(A^2 D)+40\binom{20}3\operatorname{Tr}(A^2 R_3)\bigg/\binom{40}3
 \le 74s.
$$

The second trace has squared modulus at most
$$
 9\theta_3\operatorname{Tr}(C_B C_V),\qquad
 C_B=\mathcal C((B-hI)^2),\quad C_V=\mathcal C((V-\eta(h)I)^2)
$$
by [A, (13)]. Recall that centering changes only lower lifts. Compressing the product by $z\mapsto\sum_i (\iota_{e_i}z)\otimes e_i$ on three-forms leaves, besides a lower lift, the crossed blocks $(B-hI)L_{e_j}\iota_{e_i}(V-\eta(h)I)$. The sum of their squared norms is $\operatorname{Tr}(C_B C_V)$ and compression costs at most a factor 3 in norm.

In an orthonormal eigenbasis $g_i$ of $B$, $C_B$ sums $\rho_{g_i}$ with weights $w_i=(u_i-h)^2$, and $C_V$ uses these weights times $d(x)^2$ at the top and $d(b)^2$ elsewhere. We use
$$
 \rho_{g_1}\preceq G(l)I,\qquad
 \rho_{g_i}\preceq(G(L-u)+\kappa(b-u_i))I\quad(i>1).
$$
For the second use the chord from $(1/2,1)$ to $(L-u,G(L-u))$ on that interval, monotonicity above, and the elementary bound $I$ below. Here $u_i\le b$ and $b\ge L-u$.
Expanding as in [A], using trace two, gives
$$
\begin{aligned}
 \tfrac12\operatorname{Tr}(C_B C_V)
 &\le G(l)\left(d(x)^2 w_1^2+w_1(d(x)^2+d(b)^2)W(x)\right)\\
 &\quad+d(b)^2 W(x)\left(G(L-u)W(x)+\kappa\sum_{i>1}w_i(b-u_i)\right)\\
 &\le A_0+A_1 W(l)+w\kappa(R(y)-\epsilon).
\end{aligned}
$$
Use (10) and that $(x-h)^2d(x)$ and $(x-h)^2d(x)^2$ increase here. Completing squares bounds the first term of the trace pairing estimate by $d_0s+74\epsilon/(4d_0)$, the second by $\delta\theta_3+K(A_0+A_1 W(l)+w\kappa(R(y)-\epsilon))$. This proves (9).

# Thirty-three affine identities

Use the following column lists. Each starts with $1,F-f$. In the table the first group gives the indices of $\theta$, the second those of $Z$, and the last any additional column. Here $\mathsf r=R(y)$ for the endpoint under test, and $\mathsf z$ is the left side of (3) minus $z$, evaluated with the interval's $l$. Thus the additional columns are nonnegative by (8) and (3).
$$
\begin{array}{c|l|l|l}
 \text{code}&\theta&Z&\text{additional}\\\hline
0&11,12,15,17&4,6,8,14&\\
1&12,17,19&4,6,8,14&\mathsf r\\
2&9,12,13,15,17,19&8,14&\\
3&12,15,17&4,6,8,14&\mathsf r\\
4&9,11,12,13,15,17&4,8&\\
5&11,12,13,15,17&4,8,14&\\
6&11,12,13,15,17&8,14&\mathsf z\\
7&12,15,17&6,8,14&\mathsf r,\mathsf z\\
8&11,13,15,17&6,8,14&\mathsf z
\end{array}
$$
Column order within a row need not agree with a program as long as the same order is used throughout the identity.

First expand $T_0-\mathcal S$ on code 0. Then for each interval expand the following two quantities, first at $y=l$ then at $y=u$:
$$
 w-W(l),\qquad
 (\beta-\delta)\theta_3-P_*R(y)-K(A_0+A_1 W(l)).
$$
The four digits give the four column codes in that order. The other entries are floors of 1000 times the coefficient on $1$ in each identity.
$$
\begin{array}{c|c|rrrr}
 &\text{codes}\\\hline
1&1234&43&7584&13661&63372\\
2&3435&661&68437&12066&53534\\
3&3434&780&31582&6610&16012\\
4&3636&949&24646&3189&10032\\
5&3636&995&19091&2070&6194\\
6&3636&547&16328&1091&5466\\
7&7678&748&15324&1046&4938\\
8&7878&827&14212&905&1547
\end{array}
$$

All quantities are affine in $q_2,\ldots,q_{10}$. Use the zero vector and the nine coordinate vectors, prepend $1,20/3$, and complete by reflection. Evaluate the ten columns of the code at these ten inputs, and solve the resulting linear system against the expression to be expanded. Rational elimination gives nonsingular matrices, floor 40 for the constant in the first identity at the same scale, and floor 14 for $10^6$ times the minimum over all 330 coefficients. In particular every target is strictly positive. The first excludes $x\le4.75$. At an endpoint in (8) the pair first supplies the bound on $W(l)$ used in (9), then contradicts (9). This proves the theorem.

The accompanying verifybalanced60.py checks the certificate. The independent reconstruction replaybalanced60.py uses the two-copy string basis and tests the full quartics by real root isolation. The examples in checkbalanced60.py include the fourth projection with complex coefficients and the split test with unequal weights; they are diagnostics only.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/a50c45140c4b16a3778d77fb38f29a1350d10f4d) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp balanced Yang pairing in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a50c45140c4b16a3778d77fb38f29a1350d10f4d/balanced54.pdf). [B] [Balanced cases through 36 orbitals](https://github.com/DelicateNorman/pc-90157/blob/a50c45140c4b16a3778d77fb38f29a1350d10f4d/balanced36.pdf).
