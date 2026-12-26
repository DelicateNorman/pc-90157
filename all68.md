---
title: "Sharp Yang pairing for all even cuts in 68 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# All even reductions in dimension 68

**Theorem.** Let $1\le k<n<34$. On complex exterior powers of $\mathbb C^{68}$ take increasing determinants orthonormal and the inner product linear in its second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ with $|I|=h, |J|=2n-h$ and $R_h(Z)=Z[h]Z[h]^*$ of trace $\binom{2n}h$. Products denote exterior products. Then
$$
 \max_Z\lambda_{\max}(R_{2k}(Z))
   =\binom nk\binom{34-n+k}k\bigg/\binom{34}k .
$$

In particular all 528 ordered pairs $(n,k)$ in this dimension have the conjectured maximum [Q,R]. For every new case below, equality holds exactly at the unit normalizations of $\omega^n$ up to phase, with $\omega=\sum_{a=1}^{34}e_{2a-1}e_{2a}$ for an orthonormal basis. The theorem leaves the general dimensional question open.

Our proof uses one order of induction and only sharp comparisons. The main computational difficulty occurs at $(10,10,14)$. Here we choose a common third-order test using the high end of the spectrum, then certify it throughout the range by six separate comparisons. At $(11,11,12)$ a self-product is controlled by the immediately preceding triple. The comparison at half filling retains the full middle degree. We specify the certificates and the adaptations of our earlier arguments [P,W,E] below.

# Induction on three degrees

Let brackets extract the unit volume coefficient, with signed conjugate complementation determined by $\langle *A,B\rangle=[AB]$. For positive half-degrees $j$ summing to 34 write
$$
 F_j=\max |[X_0X_1X_2]|^2,\qquad
 f(j)=\frac{\prod_i(34-j_i)!}{34!\prod_i j_i!},
$$
with unit inputs of degrees $p_i=2j_i$. Norming both sides of the split, with $*Z$ in the remaining position, gives $F_{(k,n-k,34-n)}$ for the maximum at $2n,2k$. Each maximizing state extends to such a maximizing triple. The paired inputs in one frame attain $f(j)$ by counting. Complementation preserves paired powers up to phase and complementary degree.

Sort the half-degrees and induct in order of $(j_0+j_1,j_0)$. The cases $j_0+j_1\le16$ follow from [L]. Those with $j_0\le4$ follow from [R,B6,B8] and the four-particle result cited in [B6]. These cover 72 of 96 triples. The other 24 give 66 unordered cuts and 126 ordered parameter pairs. Take every permutation $(a,b,c)$ of a displayed triple as a cut $2a/2b$ of $2(a+b)$ particles. The remaining columns give the overlap bound $P$, the spectral loss $b_0$, the threshold $x_0$, and the number of terminal records.
$$
\begin{array}{c|c|r|rrr|r}
 z & j & f(j) & 1000P &1000b_0&100x_0&\#\\\hline
0&(5,12,17)&36309/62&620&413&152&1\\
1&(6,11,17)&835107/899&550&456&145&6\\
2&(7,10,17)&1124838/899&537&466&138&6\\
3&(8,9,17)&7811375/5394&507&485&136&7\\
4&(5,13,16)&427329/682&620&433&147&1\\
5&(6,12,16)&1851759/1798&540&471&137&6\\
6&(7,11,16)&2607579/1798&480&517&132&6\\
7&(8,10,16)&3187041/1798&465&534&128&7\\
8&(9,9,16)&10214875/5394&455&539&127&7\\
9&(5,14,15)&220932/341&620&443&144&1\\
10&(6,13,15)&10825668/9889&530&494&134&6\\
11&(7,12,15)&1436058/899&470&534&126&6\\
12&(8,11,15)&1834963/899&439&558&121&7\\
13&(9,10,15)&6210644/2697&410&574&119&10\\
14&(6,14,14)&11046600/9889&530&497&132&6\\
15&(7,13,14)&16569900/9889&470&544&123&6\\
16&(8,12,14)&1994525/899&430&569&117&6\\
17&(9,11,14)&7057550/2697&400&585&113&9\\
18&(10,10,14)&12421288/4495&378&596&112&11\\
19&(8,13,13)&22553475/9889&440&567&114&6\\
20&(9,12,13)&7517825/2697&400&588&109&7\\
21&(10,11,13)&13832798/4495&375&600&107&8\\
22&(10,12,12)&43001959/13485&378&600&105&7\\
23&(11,11,12)&89913187/26970&355&608&104&9\\
\end{array}
$$
Write $F=F_j$ and $f=f(j)$. Suppose a nonpaired maximizing triple exists, including a possible tie at $F=f$. By nonpaired we mean that its entries are not all normalized pairing powers in the same frame up to phases.
No slot can be paired. Indeed with one paired slot and remaining half-degrees $a,b$ the singular values of the volume pairing divided by $\sqrt f$ on the primitive levels $l$ are
$\sqrt{\binom al\binom bl/(\binom{34-a}l\binom{34-b}l)}$ [P, Volume and order of proof]. Only the paired lines at $l=0$ give one. For two equal degrees fix the remaining slot and polarize in the equal ones. The identity $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law show that some normalized diagonal input still attains the maximum. Its fixed slot remains nonpaired. Use this triple in rows 8, 14, 18, 19, 22 and 23. Choose phases to give positive volume. Write
$$
 \rho_i=R_1(X_i),\qquad B_i=R_2(X_i),\qquad B=\tfrac13\sum_i B_i.
$$
Norming and the one-body identity [P] give $X_s X_t=\sqrt F\,*X_i$ at distinct positions $i,s,t$ and $\sum_i \rho_i=I$.

For distinct positions $a,c$ use $j'=j+q(e_c-e_a)$, $q=1,2,3$, whenever the sorted destination is earlier or equal. In that case
$$
 R_{2q}(X_a)\preceq \frac{f(j')}{f(j)}R_{2q}(*X_c).
$$
Indeed $F\|\iota_z X_a\|^2=\|zX_cX_t\|^2\le F_{j'}\|zX_c\|^2$ with $t$ the remaining slot and $\iota$ adjoint multiplication. For a permutation $F_{j'}=F$, otherwise use induction and $F\ge f$. In particular no step needs a later case.

# The spectrum of the mean

Let $y_1\ge y_2\ge\cdots$ be the eigenvalues of $B$, $\xi=y_1$ and $g$ a unit top mode. Put
$$
 H=\sum_i j_i(35-j_i)/102-b_0.
$$
We prove $\xi<H$ and $\sum(y_i-x_0)_+\le H-x_0$. Use the simultaneous overlap, occupation and norming comparisons of [P, Mean spectrum], with their dimension-dependent parameters as follows. The table and certificate indices start at zero. The file **all68.json.gz** contains one group $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ per row. The integer entries of $v$ divided by $10^9$ give the singular-value threshold and three paired amplitude caps. The tree $\mathcal T$ bounds the sum of squared paired amplitudes by $P$ in every common frame. The six rational caps in $W_*$ bound $R_2(*X_i)$ first and then $B_i$ in operator norm, by the removal and creation parabolas in [P] and the cap tests it cites. Use $r=j_0$. Use $G=G_\tau$ throughout, with $\tau$ in this definition fixed by $r$ even when the projection calculation uses its own local weight.
For any unit eigenmode $g$ of $B$ at $u\ge1/3$,
$$
 R_1(g)\preceq G_\tau(u)I,\qquad
 \tau=1-\frac2{35-r},\qquad
 G_\tau(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Indeed for a canonical pair of coefficient $a\ge0$ the occupation inequality of [P,U] uses at most $35-j_i\le35-r$ eligible pairs after the two removals. Summing with $\sum_i\rho_i=I$ and applying Cauchy gives $(3u-1)^2a^2/2+9\tau u^2 a^2\le1-a^2+3\tau u$, as required. The denominator is positive. Differentiation shows that $G_\tau$ decreases above $1/3$ and $uG_\tau$ decreases above each threshold $x$ used below.

If $y_1\ge H$, the decreasing canonical pair coefficients of a top mode multiplied by $\sqrt{y_1}$ are individually at most $\sqrt{HG_\tau(H)}$. For $n'=34-d$ the square of the sum of their first $n'$ terms is bounded by the mean removal expectation on the corresponding unnormalized partial pairing sum. Apply the seven prefix comparisons of [P] to $\mathcal B$ at $d=0,\ldots,6$. With $w$ outside particles take active primitive degree $l$ of the same parity from zero through $\min(2j_i-w,2n'-2j_i+w)$. For $a'=j_i-(w+l)/2,\ t=n'-l-a'$ the gain is $a'(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom{a'}q\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{a'+q}q}{\binom{n'}q}.
$$
Use four mass and outside prices, six paired charges with $\beta=\binom{n'}{a'}/\binom{34}{j_i}$ at $l=0$, then the allowed moves of orders one and two, in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

For $d=0,5,6$ use these basic comparisons. For $d=1,2,3,4$ replace them by the norming trees [D,P] with denominator $f$ and the same cutoff on $l$. The bounds on squared prefix sums are the entries of **prefix68** in **tables68.py** divided by 100. In particular $2j_2=34$ in the first four rows. When the active input degree exceeds $n'$, the divided lifts have norm multiplier squared $\binom{n'-l}{a'}$ and occur only for $0\le a'\le n'-l$. This gives precisely the cutoff above, including equality at the upper endpoint. The $l=0,1$ terms of matching parity used for the norming tests remain present. In the three-factor couplings the raising indices still sum to $n'$ minus the larger of the other two primitive degrees. Use the derivative comparisons at $d=2,3$ and at $d=4$ the outside squared factors $3/2$ for $(2,2,4)$ and $4/3$ for $(2,3,3)$ and permutations, as in [D].

Lower each prefix bound, after taking square roots, to the minimum over it and longer prefixes. The least concave nondecreasing majorant has increments with sum of squares strictly below $H$. Since these increments dominate the decreasing coefficient sequence in every prefix sum, summation by parts against that sequence and Cauchy give $y_1<H$, a contradiction to the assumption in the prefix calculation.

Use $(H',x)=(H,x_0)$ or the branch-specific values below, with $\xi\le H'$. If $s\ge2$ modes above $x$ have sum $T\ge H'+(s-1)x$, set $J=T+s/3$. The orbital inequality cited in [P] requires
$$
 3T^2/34+3J^2/68\le T+s/9+s(T+J)/34+(C_s-s^2/34)/4 ,
$$
with $C_2=3G((H'+x)/2)+G(x)$ and $C_s=s^2G(x)$ otherwise. For $s=2$ the difference of the two sides and its derivative in $T$ are strictly positive at $H'+x$, with positive quadratic coefficient. For $s\ge3$ all six coefficients through degree two in $s-3,T-H'-(s-1)x$ are positive. The second check uses the sharper bound $(2s-1)G((H'+(s-1)x)/s)+(s-1)^2G(x)$ from the same orbital comparison at each possible count through 2278. Indeed the largest of the selected modes is at least $T/s$. In half the sum of pairwise trace products of their one-body matrices (each of trace two) use $G(T/s)$ for each of the $2s-1$ terms involving that mode, and $G(x)$ for the rest. Thus $\sum(y_i-x)_+\le H'-x$.

# Cancelling the odd components

Fix a slot $i$, taking the other indices $s<t$. For this section and the square test set $a=p_s,\ b=p_t,\ p=p_i,\ n'=a+b,\ N_2=\binom{n'}2$. Denote adjoint multiplication by $\iota$. Use the following maps from degree $h$ to degree $p+h$.
$$
 W_h z=zX_i,\qquad M_{s,h}z=\frac{(-1)^h}{\sqrt F}*((\iota_z X_s)X_t).
$$
Exchange $s,t$ for the other map. Norming gives $M_{s,0}=W_0$ and $W_h^*M_{s,h}=R_h(X_s)$, by moving the test form past the remaining $a-h$ indices and using $X_i X_t=\sqrt F\,*X_s$.

Let $\mathcal C M=\sum_r\iota_{e_r}M L_{e_r}$ where $L_{e_r}$ multiplies on the left. Write $\mathcal D=\mathcal C^*$ for the Hilbert--Schmidt adjoint and $\mathcal D^{[u]}=\mathcal D^u/u!$. At input degree $h$ the commutator $[\mathcal C,\mathcal D]$ equals $n'-2h$. Call the part in $\ker\mathcal C$ primitive. For $0\le h\le4$ let $Y_h$ be the primitive projection of $M_{s,h}$. Then
$$
\begin{aligned}
 M_{s,h}&=\sum_{j=0}^h c(a,j,h)\mathcal D^{[h-j]}Y_j,\\
 M_{t,h}&=\sum_{j=0}^h(-1)^j c(b,j,h)\mathcal D^{[h-j]}Y_j,\qquad
 c(a,j,h)=\frac{\binom{a-j}{h-j}}{\binom{n'-2j}{h-j}} .
\end{aligned}\tag{1}
$$
Indeed $\mathcal C M_{s,h}=(a-h+1)M_{s,h-1}$ by moving one removal through the star and counting the remaining indices [B, Fourth-order projection]. Iteration and the commutator give (1) once the parity relation is established. The divided lift of a primitive term at $j$ has squared factor $\binom{n'-2j}{h-j}$. The lifts of distinct starting degrees are orthogonal, and $\mathcal D^{[h]}Y_0=W_h$.

For parity let $T_{u,v}$ act on a determinant $e_I$ at $h=u+v$ by the same signed star and normalization as $M_{s,h}$, but on
$$
 \sum_{J\sqcup K=I,\ |J|=u}\operatorname{sgn}(J,K)
             (\iota_{e_J}X_s)(\iota_{e_K}X_t).
$$
The product rule gives
$$
 \mathcal D T_{u,v}=(-1)^v(u+1)T_{u+1,v}+(-1)^u(v+1)T_{u,v+1}.
$$
In fact moving the new orbital from the output through the star, including the change of prefactor, gives $(-1)^{u+v}$. In the first term putting its removal first contributes $(-1)^u$. In the second term the product sign and moving the orbital past the first group cancel, leaving $(-1)^v$. Each target split occurs once for each choice of the new orbital in its group. Projecting off the range of $\mathcal D$ and iterating across all splits at fixed $h$ gives sign $(-1)^{h^2}$ between the two extreme projections. Since the untouched form is even these extremes are $M_{s,h}, M_{t,h}$ as required.

Let $w_{st,j}$ be the mixed transfer weights of [P], ordered from zero, and put
$$
 Z_{i,j}=\binom{n'-2j}{a-j} w_{st,j}.
$$
Then $\|Y_j\|^2_{\rm HS}=Z_{i,j}/F$. Indeed $F\|M_{s,h}\|^2$ is the sum over all $h$-index removals on $X_s$ of the squared product with $X_t$. In the transfer expansion [P] the coefficient of $w_{st,j}$ is
$\binom{a-j}{h-j}\binom{n'-h-j}{b-j}$. This equals
$c(a,j,h)^2\binom{n'-2j}{h-j}\binom{n'-2j}{a-j}$. Compare the two triangular expansions successively.

Take the weights
$$
\begin{aligned}
 u&=(b-3)/(n'-6),\qquad
 \tau=u c(a,2,4)+(1-u)c(b,2,4),\\
 k_1&=\frac{u c(a,1,4)-(1-u)c(b,1,4)}{3\tau},\qquad
 v=k_1+(b-1)/(n'-2),\\
 T&=v\binom a2+(1-v)\binom b2,\qquad
 \sigma=u c(a,0,4)+(1-u)c(b,0,4)-6\tau T/N_2 .
\end{aligned}
$$
Here $0<u,v<1$ and $\tau>0$. Put $M=vM_{s,2}+(1-v)M_{t,2}$ and $Q_4=u M_{s,4}+(1-u)M_{t,4}$. Then
$$
\begin{aligned}
 Q_4&=Y_4+\tau\mathcal D^{[2]}M+\sigma W_4,\\
 \|M\|^2_{\rm HS}&=T^2/N_2+\big(Z_{i,2}+(n'-2)k_1^2 Z_{i,1}\big)/F .
\end{aligned}\tag{2}
$$
In (1) the third component of $Q_4$ cancels by the choice of $u$. The first component of $M$ has coefficient $k_1$, and $\mathcal D^{[2]}\mathcal D=3\mathcal D^{[3]}$, explaining the choice of $v$. The zeroth lift contributes the factor six. This proves both identities.

# Testing the square of the leading mode

Assume $\xi\ge l$, with $l$ specified below. Set $e=G(l)$, $j_*=33/34$ and $\Omega=\sqrt{e(e-1/34)}$. In canonical paired coordinates [R] write
$$
 g=\sum r_j e_{2j-1}e_{2j},\qquad r_j\ge0,\qquad
 g'=\sum r_j^3 e_{2j-1}e_{2j},\qquad \gamma_g=\sum r_j^4 .
$$
Then $r_j^2\le e$, $1/34\le\gamma_g\le e$ and
$\|g'-\gamma_g g\|^2\le\gamma_g(e-\gamma_g)\le\Omega^2$.
The three slot tests use the same six variables.
$$
 y_i=\langle g,B_i g\rangle,\qquad z_i=\operatorname{Tr}(\rho_i R_1(g)),
 \qquad d_i=\|gX_i\|^2=1+y_i-z_i.
$$
The last identity is the pair commutator. We have $d_i\le d_i^*$ and
$$
 y_i\le U_i,\quad\sum y_i\ge3l,\qquad
 z_i\le p_i e,\quad\sum z_i=2. \tag{3}
$$
Write $y_i^-=U_i+3l-\sum U_j$. In the tests $U_i/2<y_i^-\le y_i$.

## A removal estimate for a mode of the mean

For arbitrary real $\eta_i$ we bound $\|\iota_g^2 X_i\|^2$ from below by the affine expression $R_i^0$ defined below.
$$
\begin{aligned}
 R_i^0={}&2\eta_i(y_i+z_i/2)-\eta_i^2-(1+2e)y_i\\
 &-\tfrac14 z_i(2p_i e+2-68e)+\tfrac14 p_i e(2-(68-p_i)e)
 -2\Omega\sqrt{y_i^-(U_i-y_i^-)} .
\end{aligned} \tag{4}
$$
To prove this set $V_g=\Gamma(R_1(g))$, the sum of the one-body actions. Write $h_i=\iota_g X_i$ and $\Delta_i=g h_i-y_i X_i$. Then $\Delta_i\perp X_i$. Use $[\iota_g,L_g]=1-V_g$ and $\iota_g V_g=V_g\iota_g+2\iota_{g'}$ [B, (5)]. They give
$$
\begin{aligned}
 \|\iota_g^2 X_i\|^2 &= y_i^2+\|\Delta_i\|^2-y_i+\langle h_i,V_g h_i\rangle,\\
 \langle h_i,V_g h_i\rangle &=
 z_i y_i+\operatorname{Re}\langle\Delta_i,(V_g-z_i)X_i\rangle
 -2\operatorname{Re}\langle h_i,\iota_{g'}X_i\rangle .
\end{aligned}
$$
The last inner product in real part is at most
$e y_i+\Omega\sqrt{y_i(U_i-y_i)}$, since $\|(B_i-y_i)g\|^2\le y_i(U_i-y_i)$ by $B_i^2\preceq U_i B_i$. This estimate allows the mean mode to mix individual eigenvectors. On degree $p_i$ the range of $V_g$ lies in $[2-(68-p_i)e,p_i e]$ by counting the occupied and vacant orbital weights. Its variance on $X_i$ is at most $(p_i e-z_i)(z_i-2+(68-p_i)e)$ by averaging the nonnegative product of the two distances to the endpoints. Complete the square in $\Delta_i$, losing one quarter of that bound. Replace $(y_i+z_i/2)^2$ by its tangent at $\eta_i$ and use the decrease of $y(U_i-y)$ above $U_i/2$. This proves (4).

## Orthogonality at one column

Resume the notation of (2) for omitted slot $i$. Put
$$
 x=v y_s+(1-v)y_t,\qquad d=d_i,\qquad
 c=\frac{T-x}{N_2-d},\qquad b_*=\frac{x}{d}-c .
$$
All these denominators are positive and $b_*>0$ in the ranges below. Let $\Pi_g$ project onto $g$. From $W_2^*M=vB_s+(1-v)B_t$ and $\|W_2\|^2_{\rm HS}=N_2$, the error $E=M-cW_2-b_*W_2\Pi_g$ satisfies $Eg\perp gX_i$ and
$$
 \|E\|^2_{\rm HS}
 =\frac{Z_{i,2}+(n'-2)k_1^2 Z_{i,1}}F
 -\frac{(x-Td/N_2)^2 N_2}{d(N_2-d)} .\tag{5}
$$
Indeed the two parts on $g$ and its orthogonal complement subtract $x^2/d+(T-x)^2/(N_2-d)$ from the squared norm in (2).

Let $P=g^2$, $D=\|P X_i\|^2$, $R_*=uR_s^0+(1-u)R_t^0$. By norming,
$$
 \langle P X_i,Q_4 P\rangle
 =u\|\iota_g^2 X_s\|^2+(1-u)\|\iota_g^2 X_t\|^2\ge R_* .
$$
The finite checks give $R_j^0>0$ throughout (3), so $D>0$. Define
$$
 Q=P X_i/\sqrt D,\qquad H_*= (p/2+2)(33-p/2)/34,\qquad
 q=\sqrt{H_*-D/d}.
$$
Yang's two-body theorem [R] applied to $Q$ gives $\|\iota_b Q\|^2\le H_*\|b\|^2$ for every two-form $b$. Since $\langle gX_i,\iota_g Q\rangle=\sqrt D$, the part of $\iota_g Q$ perpendicular to $gX_i$ has norm at most $q$, and $0\le q\le\sqrt{H_*}\le3$.

Here are the lift bounds used in the square test. Set $\mathcal L=\mathcal D^{[2]}$. In real paired coordinates the size-two split of $P$ is $2(gg^t-S)$ with $S=\bigwedge^2 g[1]$, by expansion of a four-index coefficient. Thus $Sg=g'$ and $\|S\|_{\rm op}\le e$. For a map $A$ from degree two and a real orthonormal basis $g,v_2,\ldots$ the divided lift on $P$ is
$$
 (\mathcal L A)P=2\left((g-g')Ag-\sum_{k\ge2}(S v_k)A v_k\right).
$$
For $A=W_2\Pi_g$ take the $g$ component of $g-g'$ explicitly, and bound the rest by Yang's theorem. For $A=E$ use $Eg\perp g X_i$ and
$\sum_{k\ge2}\|\iota_{S v_k}Q\|^2\le e^2\binom{p+4}2$. This gives
$$
\begin{aligned}
 |\langle Q,(\mathcal L(W_2\Pi_g))P\rangle|
 &\le 2(j_*\sqrt D+\Omega\sqrt{H_*d}),\\
 |\langle Q,(\mathcal L E)P\rangle|
 &\le 2\sqrt{(j_*q+\Omega\sqrt{H_*})^2+\tbinom{p+4}2 e^2}\ \|E\|_{\rm HS}.
\end{aligned}
$$
We use $\sqrt{H_*}$ on the first line even for the perpendicular remainder since $W_2^* W_2$ may mix the two subspaces.

Set $\lambda=1/4$ and
$$
\begin{aligned}
 C_*&=\sigma+6\tau c+2\tau j_* b_*,\\
 D_*(q)&=2j_*+16\tau^2\left((j_*q+\Omega\sqrt{H_*})^2+\tbinom{p+4}2 e^2\right),\\
 L_i^*&=Z_{i,4}+\lambda(Z_{i,2}+(n'-2)k_1^2 Z_{i,1}).
\end{aligned}
$$
Apply (2), $\mathcal L W_2=6W_4$, $\|P\|^2\le2j_*$ and Cauchy to the two errors. We obtain
$$
 R_*\le C_*D+2\tau b_*\Omega\sqrt{H_*d D}+
 \sqrt{D D_*(q)}\sqrt{Z_{i,4}/F+\lambda\|E\|^2_{\rm HS}} .
$$
For any $r>0$, multiply by $2r$ and bound the radical by the sum of squares with coefficients $r^2$ and one. Use (5), $F\ge f$, $D=d(H_*-q^2)$ and
$(x-Td/N_2)^2/d\ge 2\beta(x-Td/N_2)-\beta^2 d$. Thus
$$
\begin{aligned}
 L_i^*/f\ \ge{}& 2r(R_*-C_*D-2\tau b_*\Omega\sqrt{H_*dD})-r^2D D_*(q)\\
 &+\lambda\{2\beta(x-Td/N_2)-\beta^2 d\}.
\end{aligned}\tag{6}
$$

## A finite affine check

In this section $y_i$ denotes the slot expectation from (3). Here $H_*=9$ at $p=30,32$, so the right endpoint $q=3$ is included. At each lower endpoint $l>0$ listed below we use
$$
            (L_0^*+L_1^*+2L_2^*)/f\ge \text{floor}. \tag{7}
$$
For the two rows of **ceilings** at each such triple, divide by 1000 to get upper bounds $d_i^*$ and $U_i$ on $R_2(*X_i)$ and $B_i$ respectively. The list **floors** contains $100l$, ten times the floor, and the nine numbers $(r_i),(\eta_i),(\beta_i)$ scaled by $10^4$. Take $r=r_i,\beta=\beta_i$ in (6).
Write $x_- = v y_s^-+(1-v)y_t^-$, $x_+=v U_s+(1-v)U_t$, $d_-=1+y_i^- -p_i e$. One may increase $x_-$ to $x_+-\max(v,1-v)(\sum U_j-3l)$ by (3). Use
$$
 c_-=(T-x_+)/N_2,\qquad c_+=(T-x_-)/(N_2-d_i^*).
$$
The checks give $0<d_-\le d\le d_i^*<N_2$ and $0<c_-\le c\le c_+<x_-/d_i^*$. Set
$$
 A_0=\sigma+(6-2j_*)\tau c_+,\quad B_0=2\tau j_*,\quad
 C_0=A_0+B_0x_-/d_i^*>0 .
$$
Then $C_*d\le A_0d+B_0x$. In bounding $C_*D$ first replace $c$ by $c_+$ in $\sigma+(6-2j_*)\tau c+2\tau j_*x/d$. The **replaced** coefficient is at least $C_0$. Thus
$$
 C_*D\le H_*(A_0d+B_0x)-q^2d C_0 .
$$
Also $2\tau b_*\Omega\sqrt{H_*dD}\le E_0$ where
$$
 E_0=2\tau\Omega\sqrt{d_i^*}H_*(x/\sqrt{d_-}-c_-\sqrt{d_-}).
$$
For any upper bound $M_*$ on $(H_*-q^2)r^2D_*(q)-2r q^2 C_0$ over $0\le q\le\sqrt{H_*}$, use in (6) the affine lower bound
$$
 2r(R_*-H_*(A_0d+B_0x)-E_0)-M_*d
 +\lambda\{2\beta(x-Td/N_2)-\beta^2 d\}. \tag{8}
$$

Take weights $1,1,2$ on (8) and minimize the sum on (3). In the variables $U_j-y_j$ this is a simplex of total at most $\sum U_j-3l$. In $p_j e-z_j$ it is a simplex of total exactly $68e-2$. Check the twelve products of vertices. This relaxation is made **after** obtaining (8) on the true range. In particular the affine expression may be evaluated at a vertex even if the corresponding $d$ exceeds $d_i^*$.

The direct verifier rounds positive radicals outwards on the grid $10^{-8}$, and uses 3000 intervals of length .001 in $q$, taking the positive part of $H_*-q^2$ for the upper estimate. The resulting minima strictly exceed all 23 stated floors. The independent verifier rounds on the grid $2^{-30}$. It bounds the quartic by its degree-four Bernstein coefficients on sixteen equal pieces of $[0,3]$, using an upper estimate on the square root inside $D_*$ before forming the polynomial. This upper polynomial is needed only up to $\sqrt{H_*}$. For the affine minimum it uses the coefficient of least cost in each simplex. Both computations give (7).


# A common bound for the third-order test

Rows 0, 4 and 9 do not use this section. In the other 21 rows read **params** as
$$
 [100K,\ (b_0^*,b_1^*,b_2^*,V_*,R_*),\ (m_i),\ (a,100c),\
 10^5(x_0',x_1',x_2',y_0',y_1',y_2',d,q)] .
$$
Here $K>H$. The first five tests described below establish $\operatorname{Tr}B_i^2\le b_i^*$, $V\le V_*$ and $R\le R_*$ under the nonpaired hypothesis. From now on $y_i$ again denotes an eigenvalue of $B$, and $R_*$ denotes the moment cap. Write $h=.11$, $v_i=(y_i-h)^2$ and $\sigma_i=R_1(g_i)$ for the one-body matrices of a complete orthonormal eigenbasis of $B$. Put
$$
 V=\sum v_i,\quad R=\sum(K-y_i)v_i,\quad
 Z=\left\|\sum v_i \sigma_i\right\|_{\rm HS}^2,\quad
 J=Z-\tfrac{2}{34}\sum v_i^2 .
$$
We will use
$$
                    J\le\Psi=a+cR. \tag{9}
$$

For any subset with $y_i\le u$, the squared norm formed as in $Z$ on this subset is at most $(2L+4u/9)\sum v_i$ there, where
$$
 L=67h^2+\tfrac{\max_i p_i-1}{3}(1/3-2h).
$$
Indeed the weighted orbital lemma [W, (1)] applies because the ensemble of the three slots has mean one-body matrix $I/3$. With weights $b_i=y_i(y_i-1/3)_+$ on the subset it gives squared norm at most $(4u/9)\sum b_i$. The remaining weights obey $0\le v_i-b_i\le h^2+(1/3-2h)y_i$. Their weighted matrix is bounded by $LI$, since over the full basis $\sum\sigma_i=67I$ and $\sum y_i\sigma_i=\sum_{j=0}^2(p_j-1)\rho_j/3$. Its squared norm is at most $2L\sum(v_i-b_i)$. Apply the triangle inequality and two-term Cauchy.

Choose $t_0$ by rounding down to a multiple of .001 the number
$$
 \frac{K(a+cR_*)-2LR_*}{a+cR_*+4R_*/9}.
$$
For $\xi\le t_0$ use $J\le(2L+4t_0/9)V$ and $R\ge(K-t_0)V$. By the choice of $t_0$ the resulting linear bound in $R$ gives (9) at $R_*$ and hence throughout $[0,R_*]$.

For $x_0<t_0\le t=\xi<H$ let $w=(t-h)^2$ and $\rho=w(K-t)$. Every other eigenvalue is at most $K+x_0-t$ by the global spectral bound, so $V-w\le(R-\rho)/(t-x_0)$. Use $\sigma_1\preceq G(t)I$, the subset bound for the remaining modes and the first fourth power only. Then
$$
 J\le A_0+B_0(R-\rho),\qquad
 A_0=2(G(t)-1/34)w^2,\quad
 B_0=\frac{4G(t)w+2L+4(K+x_0-t)/9}{t-x_0}.
$$
Check $0\le\rho<R_*$, $A_0<a+c\rho$ and $A_0+B_0(R_*-\rho)<a+cR_*$ on $[t_0,K]$. This proves (9) by affinity. One implementation uses rational intervals of length .001 and monotonicity of $G$. The other clears positive denominators and checks polynomials of degree at most seven on sixteen equal pieces by Bernstein coefficients, and checks $R_*-\rho$ as a cubic.

## Contractions

For each slot put $A_i$ equal to the primitive part of $R_3(X_i)$, the orthogonal projection onto the kernel of the contraction $\mathcal C$. We now use $x_i$ for the parameter $x_i'$ in the last entry of **params**, and use $U_i$ for a lift, independently of the preceding spectral notation.
Write $U_i=\mathcal D B_i,\ U=\mathcal D B$ and define
$$
\begin{gathered}
 \ell_i=64-p_i,\qquad \alpha_i=1-\frac{p_i-2}{64},\qquad
 \nu_i=1-\frac{(p_i-1)(p_i-2)}{64\cdot65},\\
 t_i=\frac1{3\alpha_i},\quad A=\sum_i t_iA_i,\quad
 \theta=\operatorname{Tr} A^2,\quad
 Q=\sum_i(p_i-20)(\rho_i-p_i I/68),\quad\Delta=\operatorname{Tr} Q^2 .
\end{gathered}
$$
Let $W_i$ be multiplication by $X_i$ on three-forms, $D_i=W_i^*W_i$, and $\Gamma_j$ summed one-body action. For the other slots $s,t$ use the error map on two-forms
$$
 J_i=x_iI+y_i'B,\qquad
 E_i g=\frac{*((\iota_g X_s)X_t+(\iota_g X_t)X_s)}{2\sqrt F}-(J_i g)X_i.
$$
We use
$$
\begin{aligned}
 D_i&=I-\Gamma_3(\rho_i)+U_i-R_3(X_i)
       =\mu_i I-\nu_i\Gamma_3(\rho_i)+\alpha_i U_i-A_i,\\
 W_i^*\mathcal D E_i&=R_3(X_s)+R_3(X_t)+D_i[(1/2-3x_i)I-y_i' U].
\end{aligned}\tag{10}
$$
These are the identities of [U] specialized to 68 orbitals. The first uses $\mathcal C R_3(X_i)=(p_i-2)B_i$, $\mathcal C U_i=64 B_i+(p_i-1)\Gamma_2(\rho_i)$ and $\mathcal C\Gamma_3(\rho_i)=65\Gamma_2(\rho_i)+p_i I$. The scalar $\mu_i$ drops out on testing with $A$. The second follows from the cyclic removal identity [U] and [Y, proof of (7)], which uses even parity and norming, and $\mathcal D J_i=3x_iI+y_i'U$.

## Contraction costs

For a unit odd $n'$-form $T$ use [P, Contraction costs] to bound $\operatorname{Tr}R_3(T)^2$. The self traces are simultaneous averages over odd $j=1,3,\ldots,n'$ of
$$
 P_l(j)=\sum_a(-1)^a\binom{n'-j}a^2\binom j{l-a}.
$$
Parity follows from $P_{n'}(j)=(-1)^{n'-j}$ and the top self trace one. Maximize $P_3+\lambda(P_1-(n')^2/68)$ over those $j$, using $\operatorname{Tr}R_1(T)^2\ge(n')^2/68$. The checks use transfer inversion and the explicit formula, respectively.

For odd $n'=11,13,\ldots,35$ take $6\lambda$ in order from
$$
 (30,24,49,85,97,85,144,198,228,234,239,335,407).
$$
At $n'=35$ this gives $1046815/136$. The decomposition into transfer strings still holds above half filling. Indeed it comes from the two copies of the exterior space by transferring indices between them. A component with starting index $j$ needs $2n'-j\le68$. Equivalently one can embed in a larger orbital space with unoccupied extra orbitals for the self-trace expansion, then apply the one-body trace inequality in the actual 68-dimensional space. Maximizing over every odd index is safe.
At $n'=p_i+1$ the bound times $b_i^*$ is strictly below $m_i^2$. Thus by split transposition and Cauchy, $\operatorname{Tr}(R_{p_i-2}(X_i)R_{p_i-2}(T))\le m_i$. Applying the adjoint to $T$ gives the same upper bound on the squared norm of the map $(z_I)\mapsto\sum_{|I|=2} z_I(\iota_{e_I}X_i)$ on families of three-forms [U]. Since $\mathcal C A=0$,
$$
 \tfrac12\mathcal C^2(W_i A)e_a=\sum_{|I|=2}A(e_I e_a)(\iota_{e_I}X_i).
$$
The sum of squared norms over $a$ is at most $3m_i\theta$. For $j=0,1,2,3$ the contraction factors on strings starting at input degree $j$ satisfy
$$
 (3-j)(66-p_i-j)\le\ell_i+\frac2{\ell_i+1}\binom{3-j}2\binom{67-p_i-j}2 .
$$
As in [U, (6)] this gives
$$
 \|\mathcal C(W_i A)\|_{\rm HS}^2\le
 \ell_i\operatorname{Tr}(A^2D_i)+\frac{6m_i}{\ell_i+1}\theta .\tag{11}
$$

## Combining the errors

Set
$$
 c_i=t_i/y_i',\quad e_i=3\ell_i c_i^2/4,\qquad
 L_i=\operatorname{Tr}[A(A_s+A_t+(3x_i-1/2)A_i)].
$$
Pair the second identity of (10) with $A$, multiply by $c_i$ and sum. Since $c_i y_i'=t_i$, $\sum_i t_i\alpha_i U_i=U$ and $\nu_i/\alpha_i=(63+p_i)/65$, we obtain
$$
\begin{aligned}
 \sum_i c_i\operatorname{Re}\langle\mathcal C(W_i A),E_i\rangle_{\rm HS}
 &=\sum_i c_i L_i+\operatorname{Tr}(A^2U)-\operatorname{Tr}(A U^2)\\
 &\quad+\tfrac1{195}\operatorname{Re}\operatorname{Tr}(A\Gamma_3(Q)U).
\end{aligned}\tag{12}
$$
Indeed $\sum_i t_i\nu_i\rho_i$ differs from $Q/195$ by a scalar matrix since $\sum_i\rho_i=I$. Every single lift pairs to zero with $A$.

Bound each term on the left of (12) by $e_i\|E_i\|_{\rm HS}^2+c_i^2\|\mathcal C(W_i A)\|_{\rm HS}^2/(4e_i)$. In (11) the coefficient of $\operatorname{Tr}(A^2D_i)$ becomes $1/3$. The first identity in (10) gives
$\sum_i D_i/3=U-\sum_i R_3(X_i)/3\preceq U$.
This absorbs the full $\operatorname{Tr}(A^2U)$ cost.

## Removing the scalar part of the crossing

Use the splitting map $Tz=\sum_a\iota_{e_a}z\otimes e_a$ on three-forms. Put $Y=TAT^*$, $C=B-hI$, and $M=(C\otimes I)(I-TT^*)(C\otimes I)$. By [U, Cancellation and two remaining products],
$$
 T^*T=3I,\quad \|Y\|_{\rm HS}^2=9\theta,\quad
 \operatorname{Tr}(A U^2)=-\operatorname{Tr}(YM),\quad
 \|M\|_{\rm HS}^2=Z .
$$
For clarity, $T^*(C\otimes I)T=U-3hI$ and the term $T^*(C^2\otimes I)T$ pairs to zero with $A$. In the eigenbasis of $B$ anticommutation gives squared block norms $v_i v_j\operatorname{Tr}(\sigma_i\sigma_j)$ for $M$.

In these block norms $\sigma_i$ refers to the mode one-body matrix. Partial trace over the single orbital sends $Y$ to zero and $TT^*$ to $66I$ by counting disjoint extensions of each determinant pair. Thus the partial trace of $M$ is $2C^2$. Subtracting $C^2\otimes I/34$ preserves the pairing with $Y$ and leaves squared norm $J$. Since $\operatorname{Tr}(A\Gamma_3(Q)U)=\operatorname{Tr}(Y(C\otimes Q))$ [U], we have
$$
 \begin{aligned}
 |\operatorname{Tr}(AU^2)|&\le3\sqrt{\theta\Psi}
                      \le d\theta+9\Psi/(4d),\\
 |\operatorname{Tr}(A\Gamma_3(Q)U)|/195
 &\le \sqrt{\theta\Delta V}/65\le q\theta+V_*\Delta/(4\cdot65^2q).
 \end{aligned}
$$
This proves nonnegativity of the common row
$$
 \sum_i(e_i\epsilon_i-c_i L_i)
 +\left(d+q+\sum_i\frac{2m_i}{\ell_i(\ell_i+1)}\right)\theta
 +\frac{9\Psi}{4d}+\frac{V_*\Delta}{4\cdot65^2 q} .\tag{13}
$$
Here $\epsilon_i$ is the linear majorant of $\|E_i\|_{\rm HS}^2$ from [U]. With $G_i$ the unscaled two-removal Gram numerator at $X_i$ [P,U], $l=\binom{p_s}2+\binom{p_t}2$ and $d'=\binom{68-p_i}2$ take
$$
 \epsilon_i=\frac{\mathbf1^t G_i\mathbf1-(F-f)l^2/d'}{4f}
 -\operatorname{Tr}[J_i(B_s+B_t)]+\operatorname{Tr}[J_i^2 R_2(*X_i)] .
$$
Here and in the removal Grams use [P, Removing the scalar part of the crossing]. For the unscaled Gram numerator $G_0$ at order $h'$ let $v$ contain the two binomials $\binom{p_s}{h'},\binom{p_t}{h'}$ and $D'=\binom{68-p_i}{h'}$. Projection off multiplication by $X_i$ gives $G_0-Fvv^t/D'\succeq0$. The replacement
$$
 \frac{G_0-(F-f)vv^t/D'}{f}-\frac{G_0}{F}
 =\left(\frac1{f}-\frac1F\right)
    \left(G_0-\frac F{D'}vv^t\right)\succeq0
$$
preserves positivity in the joint and compressed Grams as well. At order two its quadratic form on the all-ones vector divided by four supplies the majorant above. All other terms of $\epsilon_i$ are exact by norming. Actual removal maps keep the normalizing factor $1/\sqrt F$.

For reproducibility write $T_{ij}=\operatorname{Tr}(\rho_i\rho_j)$ and $u_i=p_i-20$. The records use the full expansion $\Delta=\sum_{ij}u_i u_j(T_{ij}-p_i p_j/68)$. The replay first eliminates the third centered density. To return to the recorded coefficients it adds $\sum_i(2u_2u_i-u_2^2)(\sum_j T_{ij}-p_i)$ to the reduced expression. This follows by expanding the square after removing $u_2$ from every weight. The replay checks the identity coefficient by coefficient.

# Exact comparisons and induction

The following instructions describe $\mathcal R$ in **all68.json.gz**. Use the basic comparisons of [U, Six exact comparisons] and [P, Exact certificates] with the constants above. All ordered moves used here have earlier or equal sorted destinations.

* Start with the three equations $\sum_t\operatorname{Tr}(\rho_s\rho_t)=p_s$ and the two product equalities $\|X_i X_2\|^2=F=\|X_0X_1\|^2$ for $i=0,1$. Then take $F-f$ and one. On equal positions add the squared overlap minus one, zero by polarization. Use mixed transfer weights and rectangular projections for $01,02,12$ in alternating order at each degree through the smaller input degree. For explicit coordinates let $T_{st,h}=\operatorname{Tr}(R_h(X_s)R_h(X_t))$ and $S_{st,h}=\sum_k(-1)^k\binom{p_t-k}h T_{st,k}$. The mixed weights solve $S_{st,h}=\sum_{k\le h}\binom{p_t-k}{h-k}\binom{p_s+p_t-h-k}{p_s-k}w_{st,k}$. The second implementation inverts the coordinate change for the traces.
* For row 23 add $f(10,12,12)-\|X_2^2\|^2$ at this point by row 22. Next insert (7) minus the required floor when applicable. Use the moves of two and three pairs in order of donor, destination, number of pairs and test position. For $j_0\le8$ include $f(j_0,j_0,34-2j_0)-\|X_0^2\|^2$ by [L].
* Take the even self weights and the last self projections above $p_1$ through $p_2$. Use the square primitive projection Grams on the first two positions at order one, on all three from two through $p_0$, and on the last two through $p_1$. Use the compressed order-two and full order-four and order-six removal Grams with the normalizations given above. The required higher multiplication bounds have triples $(j_i,q,34-j_i-q)$ with $q=2,3$, covered by [B6] and the four-particle theorem cited there.
* Use the centered joint Grams, five trace sandwiches per slot and permitted one-pair sandwiches in increasing donor order. Insert the case row described below. End with the mean sandwich at $H'$ and the cubic row
$$
 (H'-p_*)^2(H'-x)+\sum_i(y_i-p_*)^2(x-y_i),\qquad
 p_*=\sum_i \binom{j_i}2\bigg/\left(3\binom{34}2\right).
$$
Indeed the positive excess above $x$ totals at most $H'-x$, with $p_*<x$.

In rows 0, 4 and 9 take just one record, with no case row. Otherwise begin with five records. In each, add exactly one of the tests $\operatorname{Tr}B_i^2-b_i^*$ in slot order, $V-V_*$ or $R-R_*$. Use $(H',x)=(H,x_0)$ and omit (7) in all these records. Contradiction assuming the test is nonnegative establishes its cap. Only then use (13) as the case row on each spectral interval, keeping (9) global. The table gives ordered upper endpoints $H'$, thresholds $x$ and floors, all scaled as shown. The first interval starts at zero and uses no floor. Each later interval starts at the preceding upper endpoint and uses (7) there. Closed intervals cover ties. A zero upper-end entry denotes the actual $H$. Unlisted rows use a single interval with $(H,x_0)$ and no floor.
$$
\begin{array}{r|l|l|l}
 z&100H'&100x&10\,\text{floor}\\\hline
3&690,0&139,136&-,162\\
7&695,0&134,128&-,162\\
8&694,0&135,127&-,156\\
12&703,0&127,121&-,169\\
13&685,702,708,710,0&144,128,122,120,119&-,139,159,166,168\\
17&688,708,715,0&141,122,115,113&-,139,162,171\\
18&676,701,711,715,718,0&152,128,119,115,112,112&-,128,156,168,173,177\\
20&706,0&124,109&-,160\\
21&695,719,0&134,112,107&-,141,170\\
22&702,0&128,105&-,151\\
23&701,720,726,0&128,111,105,104&-,153,176,185\\
\end{array}
$$
Read each terminal record $[D',J',Y']$ by multiplying entries of $Y'$ outside the index list $J'$ by $D'$. The first five prices are unrestricted. All remaining prices form positive definite matrices given by lower triangles, with off-diagonal products counted twice. In particular the price on the constant one is positive. The exact weighted sum of all rows has every coefficient zero, including its constant. This contradicts nonnegativity of the rows and matrix pairings in the tested case. Induction therefore excludes every nonpaired maximum, including a tie. Counting the pairing powers gives equality and proves the theorem.

## Verification

Keep the repository modules together. Run from its root with assertions enabled and Python 3.10 or later.

~~~sh
python3 -B verifyall68.py
python3 -B replayall68.py
python3 -B checkall68.py
~~~

The first two checks use raw trace coordinates and transfer coordinates respectively, including separate scalar and spectral calculations. They verify 2,038 prefix leaves, 23 fourth-order floors, 152 terminal records and 63,299 positive pivots. The last command checks paired spectra and moves and rejects 5,084 changes to the records, trees, bounds and floors. It can be split by supplying disjoint lists of row indices. Optional NumPy tests **checkmapsend66.py**, **checkcommon60.py** and **checkorbital66.py** check the dimension-independent identities on small examples. These tests do not replace the proofs.

## Sources

* [Q] Physics Commons PC-90157, proposal 1816. [R] R. Reuvers, *An algorithm to explore entanglement in small systems*, arXiv:1711.07943v3, Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Earlier results by X. Zhang and Z. Cui in this repository, including the references therein. [L] **full32.pdf** and [B6,B8] **spectrum.pdf** and **band8.pdf** give the initial cases. [D] **sharp56.pdf** gives the prefix trees. [Y] **full58.pdf** gives the cyclic removal identity. [U] **all60.pdf** gives the joint comparisons. [B] **balanced60.pdf** gives the fourth-order projection.
* [P] **all66.pdf** (submission 8917) gives the induction framework, contracted identities and spectral comparisons. [W] **wmean66.pdf** (8962) proves the weighted orbital lemma in general dimension. [E] **end66.pdf** (8972) gives the unequal fourth projection. We have adapted the derivations of [P,E] here to make the dependence on dimension explicit.
