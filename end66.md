---
title: "Sharp Yang pairing for all even cuts in 66 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The last two triples

**Theorem.** Let $1\le k<n<33$. On complex exterior powers of $\mathbb C^{66}$ take increasing determinants orthonormal and the inner product linear in its second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ with $|I|=h, |J|=2n-h$ and $R_h(Z)=Z[h]Z[h]^*$ of trace $\binom{2n}h$. Products denote exterior products. Then
$$
 \max_Z\lambda_{\max}(R_{2k}(Z))
   =\binom nk\binom{33-n+k}k\bigg/\binom{33}k .
$$

This resolves the dimension 66 case of [Q,R]. The new sharp values are
$$
\begin{array}{c|c|l|r}
 \text{row in [P]} & (k,n-k,33-n)\ \text{sorted}&
 \text{cuts in either order}&\text{maximum}\\\hline
 13 &(9,10,14)&18/20,\ 18/28,\ 20/28&26395237/13485\\
 17 &(10,10,13)&20/20,\ 20/26&184766659/80910
\end{array}
$$
For these cuts equality holds precisely at unit normalizations of $\omega^n$ up to phase, where $\omega=\sum_{a=1}^{33}e_{2a-1}e_{2a}$ in some orthonormal basis. These nine ordered choices complete the 487 in [P,S,W]. We make no assertion here that the unrestricted dimension problem is solved.

The key step is a fourth-order projection for **unequal** degrees. Two different choices of weights cancel the third primitive component and match the first. We test the resulting identity at the square of the leading eigenmode of a mean reduction. This mode need not be an eigenvector of any of the three individual reductions.

## Input from the previous comparisons

Use the volume normalization and identities of [P]. For a triple $j$ of half-degrees summing to 33 write
$$
 p_i=2j_i,\quad F_j=\max|[X_0 X_1 X_2]|^2,\qquad
 f(j)=\frac{\prod_i(33-j_i)!}{33!\prod_i j_i!},
$$
where brackets take the unit volume coefficient and the $X_i$ are unit forms of degrees $p_i$. Norming the two sides of the split and using signed conjugate complementation, $\langle *A,B\rangle=[AB]$, gives the maximum in the theorem. Every maximizing state extends by complementation to a maximizing triple. In one frame, normalized paired powers give $f(j)$ by counting.

Work in row 13 first, then row 17. Set $F=F_j,\ f=f(j)$. By [P], $f\le F<\gamma f$ with $\gamma=203/200,103/100$ respectively. Suppose a maximizing triple is not simultaneously paired up to phases, including a possible tie. As in [P, Volume and order of proof], take $X_0=X_1$ in row 17 by polarization. A paired slot would force all three slots paired. Choose positive volume. For distinct $i,s,t$ we have
$$
 X_s X_t=\sqrt F\,*X_i,\qquad
 \sum_i \rho_i=I,\qquad \rho_i=R_1(X_i).
$$
Put $B_i=R_2(X_i)$ and $B=\sum_i B_i/3$. Write $\xi$ for the largest eigenvalue of $B$, and $g$ for a unit eigenvector there.

The spectral proof in [P, Mean spectrum] gives
$$
 \xi<H=\sum_i j_i(34-j_i)/99-b_0,\qquad
 \sum_{y\in\operatorname{spec} B}(y-x_0)_+\le H-x_0 .
$$
Eigenvalues are counted with multiplicity. Use the following data, with $P$ the simultaneous overlap cap and the last four columns the squared prefix caps in the notation of [P].
$$
\begin{array}{c|rrr|rrrr}
 &P& b_0&x_0&1&2&3&4\\\hline
 13&.388&.594&1.15&216.99&212.61&203.37&192.43\\
 17&.362&.608&1.09&219.26&214.95&205.44&194.42
\end{array}
$$
Use the row 13 tests of [P]. For row 17 we provide replacement prefix data with denominator $f$ throughout, removing the earlier assumption $F\ge41f/40$. All prefix moves go to a permutation or an earlier sharp case, using the present proof of row 13 before row 17. Both verifiers check the overlap trees, prefix tests, interpolation and orbital bounds. In particular none of the earlier caps conditional on $F\ge\gamma f$ is used.

For $u\ge1/3$ a unit eigenmode of $B$ at $u$ has one-body matrix bounded above by $G(u)I$, with
$$
 \delta=1-\frac2{34-j_0},\qquad
 G(u)=\frac{1/3+\delta u}{1/2-u+(3/2+3\delta)u^2}
$$
as in [P]. This function decreases on that range. We round the individual spectral caps of [P] upwards. The bounds $d_i^*$ on $R_2(*X_i)$ and $U_i$ on $B_i$ are respectively
$$
\begin{array}{c|rrr|rrr}
 &d_0^*&d_1^*&d_2^*&U_0&U_1&U_2\\\hline
13&7.092&7.455&8.300&6.657&7.081&8.171\\
17&7.451&7.451&8.174&7.078&7.078&7.984
\end{array}
$$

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

Assume $\xi\ge l$, with $l$ specified below. Set $e=G(l)$, $j_*=32/33$ and $\Omega=\sqrt{e(e-1/33)}$. In canonical paired coordinates [R] write
$$
 g=\sum r_j e_{2j-1}e_{2j},\qquad r_j\ge0,\qquad
 g'=\sum r_j^3 e_{2j-1}e_{2j},\qquad \gamma_g=\sum r_j^4 .
$$
Then $r_j^2\le e$, $1/33\le\gamma_g\le e$ and
$\|g'-\gamma_g g\|^2\le\gamma_g(e-\gamma_g)\le\Omega^2$.
Use the same six variables for **all** three slot tests:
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

For arbitrary real $\eta_i$ the following is an affine lower bound on $\|\iota_g^2 X_i\|^2$:
$$
\begin{aligned}
 R_i^0={}&2\eta_i(y_i+z_i/2)-\eta_i^2-(1+2e)y_i\\
 &-\tfrac14 z_i(2p_i e+2-66e)+\tfrac14 p_i e(2-(66-p_i)e)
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
$e y_i+\Omega\sqrt{y_i(U_i-y_i)}$, since $\|(B_i-y_i)g\|^2\le y_i(U_i-y_i)$ by $B_i^2\preceq U_i B_i$. This is where we allow a mode that is not an individual eigenvector. On degree $p_i$ the range of $V_g$ lies in $[2-(66-p_i)e,p_i e]$ by counting the occupied and vacant orbital weights. Its variance on $X_i$ is at most $(p_i e-z_i)(z_i-2+(66-p_i)e)$ by averaging the nonnegative product of the two distances to the endpoints. Complete the square in $\Delta_i$, losing one quarter of that bound. Replace $(y_i+z_i/2)^2$ by its tangent at $\eta_i$ and use the decrease of $y(U_i-y)$ above $U_i/2$. This proves (4).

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
 Q=P X_i/\sqrt D,\qquad H_*= (p/2+2)(32-p/2)/33,\qquad
 q=\sqrt{H_*-D/d}.
$$
Yang's two-body theorem [R] applied to $Q$ gives $\|\iota_b Q\|^2\le H_*\|b\|^2$ for every two-form $b$. Since $\langle gX_i,\iota_g Q\rangle=\sqrt D$, the part of $\iota_g Q$ perpendicular to $gX_i$ has norm at most $q$, and $0\le q\le\sqrt{H_*}<3$.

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

The following floors follow from (6).
$$
\begin{array}{c|c|c}
 \text{row}&\xi\ge l &(L_0^*+L_1^*+2L_2^*)/f\ \text{at least}\\\hline
 13&6.80&14\\
 17&6.75&13.4\\
 17&6.90&15.2
\end{array}\tag{7}
$$
Here we give the complete scalar check. Use the following three sets of $(r_i),(\eta_i),(\beta_i)$, each entry divided by $10^4$, with $r=r_i,\ \beta=\beta_i$ at slot $i$.
$$
\begin{array}{c|rrr|rrr|rrr}
 l&r_0&r_1&r_2&\eta_0&\eta_1&\eta_2&\beta_0&\beta_1&\beta_2\\\hline
6.80&1983&1790&865&65051&66582&82367&7527&8074&5688\\
6.75&1708&1708&918&65999&65999&80502&7769&7769&5787\\
6.90&1809&1809&984&67386&67386&82229&7815&7815&5743
\end{array}
$$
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

Take weights $1,1,2$ on (8) and minimize the sum on (3). In the variables $U_j-y_j$ this is a simplex of total at most $\sum U_j-3l$. In $p_j e-z_j$ it is a simplex of total exactly $66e-2$. Check the twelve products of vertices. This relaxation is made **after** obtaining (8) on the true range. In particular the affine expression may be evaluated at a vertex even if the corresponding $d$ exceeds $d_i^*$.

The direct verifier rounds positive radicals outwards on the grid $10^{-8}$, and uses 3000 intervals of length .001 in $q$, taking the positive part of $H_*-q^2$ for the upper estimate. The resulting minima exceed $14.96,13.91,15.64$, respectively. The independent verifier rounds on the grid $2^{-30}$. It bounds the quartic by its degree-four Bernstein coefficients on sixteen equal pieces of $[0,3]$, using an upper estimate on the square root inside $D_*$ before forming the polynomial. This upper polynomial is needed only up to $\sqrt{H_*}$. For the affine minimum it uses the coefficient of least cost in each simplex. Both computations give (7).

# Completing the comparison

The remaining estimates use the notation of [P,W]. Set $h=.11$, and for eigenvalues $y$ of $B$ use weights $v_y=(y-h)^2$. Write
$$
 V=\sum v_y,\qquad R=\sum(K-y)v_y,\qquad
 J=\left\|\sum v_y E_y\right\|_{\rm HS}^2-\tfrac2{33}\sum v_y^2 ,
$$
where $E_y$ denotes the one-body matrix of the corresponding unit mode in an orthonormal eigenbasis. The conditional bounds used in [P, (8)] are
$$
\begin{array}{c|c|rrr|rr|rrr}
 & K & b_0^*&b_1^*&b_2^*&V_*&R_*&m_0&m_1&m_2\\\hline
 13&6.94&75&100&180&75&125&299&392&879\\
 17&7.01&100&100&170&85&210&392&392&775
\end{array}
$$
We first establish the caps $b_i^*$ on $\operatorname{Tr}B_i^2$ and $V_*,R_*$ on $V,R$ by the first five certificates in each row. The $m_i$ pass the odd purity and contraction checks of [P].

In both rows the weighted orbital inequality [W, (1),(4)] gives
$$
                       J\le16+2.2R. \tag{9}
$$
Indeed let $L=65h^2+(\max p_i-1)(1/3-2h)/3$. If $\xi\le4.5$, then $J\le(2L+2)V$ and $R\ge(K-4.5)V$. Check $(2L+2)R_*<(16+2.2R_*)(K-4.5)$. For $4.5\le t=\xi\le H$, put $w=(t-h)^2,\ \rho=w(K-t)$. The remaining eigenvalues are at most $K+x_0-t$, so $V-w\le(R-\rho)/(t-x_0)$. As in [W, (3)] use the individual bound on the leading mode and [W, (4)] on the rest. Thus
$$
 J\le A+B_*(R-\rho),\quad A=2(G(t)-1/33)w^2,\qquad
 B_*=\frac{4G(t)w+2L+4(K+x_0-t)/9}{t-x_0}.
$$
Check $A<16+2.2\rho$ and $A+B_*(R_*-\rho)<16+2.2R_*$ on $[4.5,K]$. The direct tests use intervals of length .001. The replay clears the positive denominators and checks the resulting polynomials of degree at most seven on eight equal pieces by Bernstein coefficients. This proves (9) by affinity in $R$.

## Exact records

Follow [P, Exact certificates] as modified in [W, Exact comparison]. The changes below specify the rows in **end66.json.gz**. All decimals are rational. Use $f_0=f$ throughout. All ordered moves of one, two and three pairs are used. A move from $j$ to $j'$ has factor $f(j')/f$ times one, except from row 13 to a permutation of row 17 where the additional factor is $103/100$. Indeed the actual coefficient is $F_{j'}/F$ by norming [P, (1)]. On permutations of $j$ it is exactly one. Otherwise apply [P,S,W] and, in row 17, the conclusion of row 13.

* In row 17 include the overlap comparison on the equal slots. After the mixed weights and rectangular projections, just **before** the moves of two and three pairs, insert the corresponding row of (7) if the branch has a positive lower endpoint. Subtract its stated floor from the weighted sum divided by $f$.
* After those moves insert $\gamma f-F$. Then use the self-product bounds of [S] for all slots in row 13 and only for the last slot in row 17. In row 13 the middle self-product uses the additional factor $103/100$ since its triple is $(10,10,13)$. The other self-products use sharp triples. Keep the modified move factors also for the one-pair sandwiches.
* The first five records separately test reaching each of the five caps, using $(H,x_0)$ for the spectral comparisons. They use neither (7) nor the common test. Thereafter use one record per branch with the common test [P, (8)], taking $\Psi=16+2.2R$ directly by (9). The parameters $x_i,y_i',d,q$ of [P] in that order, all multiplied by $10^5$, are
$$
\begin{array}{c|rrr|rrr|rr}
 13&23228&23847&22510&13132&11794&9970&190000&130\\
 17&23113&23113&22655&11735&11735&9916&190000&193
\end{array}
$$

For the final mean sandwich and cubic row use the indicated upper endpoint $H'$ and threshold $x'$ below. Each pair passes the orbital comparison of [P, Mean spectrum] again at its own upper endpoint, giving $\sum(y-x')_+\le H'-x'$ on that branch. The checks test both the polynomial coefficients there and individual counts through 2145 in the replay. The global bounds $H,x_0$ in (9) are unchanged.
$$
\begin{array}{c|cc|r|r}
 &\xi\text{ from}&H'&x'&\text{floor if used}\\\hline
 13&0&6.80&1.27&-\\
 13&6.80&H&1.15&14\\\hline
 17&0&6.75&1.32&-\\
 17&6.75&6.90&1.18&13.4\\
 17&6.90&H&1.09&15.2
\end{array}
$$

Intervals are closed. Use the price encoding of [P]. In rows 13 and 17 respectively, without the extra floor the records have 937 and 948 prices, with 443 and 450 positive pivots. A floor adds one price and one pivot. The checks verify all 125 and 129 cancellations per record respectively, including the constant, and 6704 positive pivots in total. Each record gives a strictly positive price on one and nonnegative contributions after the equations, contradicting cancellation. Consequently every nonpaired maximizer is excluded, first in row 13 and then in row 17. This proves the theorem.

## Reproduction and sources

Use Python 3.10 or later with assertions enabled. Run **verifyend66.py** and **replayend66.py** for the two entire comparisons, including **verifyfour66.py** and **replayfour66.py**. Run **checkend66.py** for paired spectra and altered certificates, and **checkmapsend66.py** with NumPy for tests of the signs, primitive projections and square lift. Keep the prior modules in place. See [P,S,W] for verification of the previous results.

* [Q] Physics Commons PC-90157, issue 1816.
* [R] R. Reuvers, *An algorithm to explore entanglement in small systems*, arXiv:1711.07943v3, Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* [B] X. Zhang and Z. Cui, *Sharp balanced Yang pairing in 60 orbitals*, **balanced60.pdf**, especially (4) through (7).
* [P] X. Zhang and Z. Cui, *Yang pairing in 66 orbitals with four remaining triples and a uniform 3 percent bound*, **all66.pdf**, submission 8917 and references therein.
* [S] X. Zhang and Z. Cui, *Sharp Yang pairing at half-degrees (10,11,12) in 66 orbitals*, **sharp66.pdf**, submission 8951.
* [W] X. Zhang and Z. Cui, *A weighted orbital inequality and sharp Yang pairing at (9,11,13) in 66 orbitals*, **wmean66.pdf**, submission 8962.
