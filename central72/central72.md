---
title: "The sharp 18/18 fermion split in 72 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement and induction

Use complex exterior powers with increasing determinants orthonormal, ordinary exterior product and inner product linear in the second argument. For a unit form $Z$ of degree $p$ write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ on determinants of sizes $h,p-h$. Then $R_h(Z)=Z[h]Z[h]^*$ has trace $\binom ph$.

**Theorem.** For unrestricted unit forms of degree 36 on $\mathbb C^{72}$,
$$
 \max_Z\lambda_{\max}(R_{18}(Z))
 =\binom{18}{9}\binom{27}{9}\bigg/\binom{36}{9}
 =\frac{60928725}{25172}.
$$
The same number holds in degree 54 at both $h=18$ and $h=36$. The maximizers in each case are exactly the normalized powers of $\omega=\sum_{i=1}^{36}e_{2i-1}e_{2i}$ up to phase and unitary changes of frame.

Together with **cut72.pdf** this gives Yang's proposed value for all even splits through 36 particles in dimension 72. This is a partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/). We use the preceding proofs in the same repository as lemmas. In particular we use **cut70.pdf** for the comparison identities, **cut72.pdf** for their dimension dependence and the preceding cases, and **step70.pdf** for the sharpened square test. The new step uses the equal factors twice, first to control the spectrum of a mean and then to bound correlated errors in that test. A price identity will allow three inequalities to be used in combination.

With signed conjugate complementation determined by $\langle *A,B\rangle=[AB]$, where brackets take the unit volume coefficient, set
$$
 F_j=\max |[X_0X_1X_2]|^2,\qquad
 f(j)=\frac{\prod_i(36-j_i)!}{36!\prod_i j_i!}
$$
over unit inputs of degrees $2j_i$ with $\sum j_i=36$. Norming in two slots with the third set to $*Z$ gives the top eigenvalue for the associated split. All maximizing states extend to maximizing triples. Counting the products of paired determinants gives $F_j\ge f(j)$, with $f(j)$ attained by paired powers in one frame. Complementation preserves this family. Take $j=(9,9,18)$ and abbreviate $F=F_j,f=f(j)$.

Suppose there is a maximizing triple outside that family. No slot can be paired. In fact, with one paired input, the singular values on primitive levels $l$ for the two remaining half-degrees $a,b$, divided by $\sqrt f$, are
$\sqrt{\binom al\binom bl/(\binom{36-a}l\binom{36-b}l)}$
as in **cut70.pdf**, Section 2. Only the paired lines at level zero reach one. Fix $X_2$ and polarize the other slots. The identity $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law show that a normalized diagonal input also attains the maximum. Its fixed slot is still nonpaired. Hence we may take $X_0=X_1$ and positive volume. Norming gives $X_i X_s=\sqrt F\, *X_u$ for distinct positions, and $\sum_i R_1(X_i)=I$ by the one-body identity of the same section.

We continue the induction of **cut72.pdf**. All moves below have earlier sorted destinations, as detailed in the section on the five records. The earlier inputs at this dimension include the through-32 corollary of **full32.pdf** and the results for smallest half-degree through four cited in **cut70.pdf**. All decimals specifying bounds or tests are rational.

# Bounds from the canonical pair coefficients

Put $B_i=R_2(X_i)$, $B=\sum B_i/3$, and let $g$ be a unit top eigenvector of $B$ at $t$. Use the occupation estimate in **cut70.pdf**, Section 3, at $m=36$ with at most $37-9=28$ eligible pairs, as in **cut72.pdf**. The decreasing canonical pair coefficients $a_j$ of $\sqrt t\,g$ satisfy
$$
 a_j^2\le tG(t),\qquad G(u)=\frac{1/3+13u/14}{1/2-u+30u^2/7}
$$
when $t\ge1/3$. Here $\sum a_j^2=t$. The function $uG(u)$ decreases for $u\ge1$ by differentiation.

Use the simultaneous overlap, matrix cap and prefix comparisons of the same sections. The following parameters specify the comparisons in full, with files relative to the directory of this proof.

* First use singular-value threshold $.666666668$ and paired amplitude caps $(.654,.654,.501)$. The comparison in **tree8-504.json** bounds the sum of their squared amplitudes in any common frame by $.504$, using those original caps. The first two actual amplitudes agree, so each is below $.502$ since $2(.502)^2>.504$. Retain $.501$ for the third. With these improved amplitudes use the six rational caps in the second field of **trialend.json**. In order these bound $R_2(*X_i)$ and then $B_i$. In particular we can use $(6.819,6.819,9.153)$ on the $B_i$.
* For $n'=36-d$, the square of the sum of the first $n'$ coefficients is bounded by the expectation of $B$ on the corresponding unnormalized pair sum by spectral decomposition. Use **deep8/p8.json** for $0\le d\le19$ with four replacements. For $d=1,2,3,4$ use the norming trees **p8d1.json** through **p8d4.json** in that directory, giving bounds $249.69,244.76,236.17,223.70$ on the squared sums. Use the mass, outside, paired and move prices with the cutoffs and scaling of **cut70.pdf**, row 12, and dimension 72. In particular the outside-degree-two coefficients for slots 0 and 1 are identical. A common outside frame attaining the paired charge for one of these vectors attains it for both, so the charge for either also counts the other slot's squared coefficient. Individual amplitude prices still count only their own slots. Use the same derivative comparisons at $d=2,3$ and the same outside factors at $d=4$.
* For $t\ge l$ include the individual bounds $a_j\le\sqrt{lG(l)}$. Round roots up, reduce each prefix bound to the minimum over it and all longer prefixes, and take the slopes of the least concave majorant through the resulting bounds starting at zero. Write $q$ for these nonnegative decreasing slopes. For any increasing convex function $\phi$ with $\phi(0)=0$, weak majorization gives $\sum\phi(a_j)\le\sum\phi(q_j)$. Indeed the prefix inequalities imply this first for $(u-v)_+$ by maximizing over prefix lengths and then for positive linear combinations and limits.

At $l=7.276$ the slopes have squared sum below $7.27565$, contradicting $t\ge l$. At $l=6.5$ they give $\sum a_j^4<1.578$ under $t\ge l$. These comparisons are checked in **prefix.py** using both **direct.py** and **transfer.py**. For the latter threshold we will also use the following slightly looser vector of increments, whose prefix dominance is checked directly against the individual and prefix bounds,
$$
 10^{-6}\big(486281^{[16]},449128^{[15]},439223,411221,276985,156776,74439\big).
$$
Here brackets indicate repetition. Its second, fourth and sixth power sums are at most $7.278107,1.578,.347163$ respectively, and its fourth power sum is at least $1.577356$.

# The mean spectrum and the projected fourth moment

Use the maximizing triple after polarization, with $X_0=X_1$ and degrees $(p_0,p_1,p_2)=(18,18,36)$. Let $\rho_a=R_1(X_a)$ and $B_a=R_2(X_a)$. The one-body identity gives
$$
 (\rho_0,\rho_1,\rho_2)=(R,R,I-2R),\qquad
 \Delta=R-I/4,\qquad S=\operatorname{Tr}\Delta^2.
$$
Since $0\preceq R\preceq I/2$ and $\operatorname{Tr}R=18$,
$$
 0\le S=\operatorname{Tr}R^2-9/2\le9/2,\qquad
 \operatorname{Tr}\rho_2^2=18+4S.
$$
Take a complete orthonormal eigenbasis $g_i$ of $B=(B_0+B_1+B_2)/3$ with eigenvalues $y_1\ge y_2\ge\cdots$. Put $t=y_1$, $G_i=g_i[1]$ and $E_i=G_iG_i^*=R_1(g_i)$, of trace two. We use the occupation estimate of **cut72.pdf**, with smallest half-degree nine, and the two separate prefix comparisons for this triple. Together these give
$$
\begin{aligned}
 E_i&\preceq G(y_i)I\quad(y_i\ge1/3),&
 G(u)&=\frac{1/3+13u/14}{1/2-u+30u^2/7},\\
 t&<H=7.276,&
 t^2\operatorname{Tr}(E_1^2)/2&\le1.578\quad(t\ge6.5).
\end{aligned}
$$
In the last bound the left side is the sum of the fourth powers of the canonical pair coefficients of $\sqrt t\,g_1$, each pair counted once.

**Spectral and moment bounds.** Take one of the two rows
$$
\begin{array}{c|cc}
 S\le S_0 & x & c\\\hline
 S_0=9/2 & 1.15 & 1.87\\
 S_0=1/4 & 1 & 1.82
\end{array}
$$
and assume its purity bound. Put $h=.11$, $K=7.28$, $v_i=(y_i-h)^2$ and $R_*=\sum_i(K-y_i)v_i$. Then
$$
\begin{aligned}
 \sum_i(y_i-x)_+&\le H-x,\\
 R_*\le82\quad&\Longrightarrow\quad
 J:=\left\|\sum_i v_iE_i\right\|_{\rm HS}^2-\frac1{18}\sum_i v_i^2
 \le 11+cR_* .
\end{aligned}\tag{S1}
$$
The first row applies immediately. We use the second on the branch $S\le1/8$, which satisfies its hypothesis directly. The spectral inequality does not require the moment cap.

## Errors in the particle and hole estimates

Write a bar for the uniform average over $Z=X_0,X_1,X_2$. All list and matrix norms below are Hilbert--Schmidt norms. Let $\iota_g$ be adjoint to multiplication by $g$, let $\Gamma$ denote the summed one-body action and let $*Z$ be signed conjugate complementation. For nonnegative weights $w_i$ put
$$
 E=\sum_i w_i E_i,\qquad P=\sum_i w_i y_i E_i,\qquad C=P-E/9.
$$
Use the lists with orbital rows
$$
 U_a=\iota_{e_a}Z,\qquad M_a=\sum_i w_i(\iota_{e_a}g_i)(\iota_{g_i} Z)
$$
and $U',M'$ obtained by replacing $Z$ by $*Z$. Form products within each slot before averaging. The identities in **wmean66.pdf**, *Weighted orbital estimate*, apply in any dimension since $\overline{R_1(Z)}=I/3$. In particular
$$
 \overline{UU^*}=I/3,\qquad \overline{U'U'^*}=2I/3,\qquad
 \overline{MU^*}=P,\qquad \overline{M'U'^*}=P+E/3.
$$
Indeed $MU^*=\sum_i w_iG_i(R_2(Z)g_i)[1]^*$, and on two-forms $R_2(*Z)=I+R_2(Z)-\Gamma(R_1(Z))$. Define the errors
$$
 D=M-3PU,\qquad D'=M'-\tfrac32(P+E/3)U'
$$
and the nonnegative remainder
$$
 \mathcal F=\frac12\sum_{ij}w_iw_j
 \overline{\|\Gamma(G_jG_i^*)Z-\tfrac23\delta_{ij}Z\|^2}.
$$
The list norm identity in that estimate gives
$$
 \tfrac12\overline{\|M\|^2+\|M'\|^2}+\mathcal F
 =\sum_i w_i^2(y_i+1/9)+\operatorname{Tr}(PE+E^2/6).
$$
On replacing the two lists by their errors the left side decreases by
$\tfrac32\operatorname{Tr}P^2+\tfrac34\operatorname{Tr}(P+E/3)^2$.
Rearrangement gives the equality
$$
 \tfrac94\|C\|^2-\tfrac19\|E\|^2+
 \tfrac12\overline{\|D\|^2+\|D'\|^2}+\mathcal F
 =\sum_i w_i^2(y_i+1/9). \tag{S2}
$$

We use two consequences. First, for nonnegative $b_i$ supported on $y_i>1/3$, the weighted estimate is
$$
 \|A_b\|^2\le\frac49\sum_{y_i>1/3}\frac{b_i^2}{y_i-1/3},
 \qquad A_b=\sum_i b_i E_i . \tag{S3}
$$
Indeed in the first two terms of (S2) the coefficient of $w_iw_j\operatorname{Tr}(E_iE_j)$ in the double sum is
$D_0(u,v)=9uv/4-(u+v)/4-1/12$ at $u=y_i,v=y_j$. For $u,v>1/3$ this is positive and
$$
 d(u)=D_0(u,u)=\tfrac94(u-1/3)(u+1/9),\qquad
 D_0(u,v)^2-d(u)d(v)=(u-v)^2/4.
$$
Set $w_i=b_i/\sqrt{d(y_i)}$ on the support and zero elsewhere. Use $\operatorname{Tr}(E_iE_j)\ge0$ and discard both nonnegative errors in (S2).

Second, take unit weights on a set of $s\ge1$ modes and zero elsewhere, and retain the errors. Write $T=\sum_i w_i y_i$, $Y=\sum_i w_i\langle g_i,B_0 g_i\rangle$, $z=\operatorname{Tr}(RE)$ and $b=\operatorname{Tr}(RP)$. At $Z=X_0$ the traces of $DU^*$ and $D'U'^*$ are
$$
 e=2Y-3b,\qquad e'=2(Y+s-z)-\tfrac32(2T+2s/3-b-z/3).
$$
In fact the mixed trace counts each two-body expectation twice. The hole expectation adds $1-\operatorname{Tr}(R E_i)$ per mode and $U'U'^*=I-R$ in this slot. Both traces have zero mean by the four averaged identities. Hence their three values are $(e,e,-2e)$ and $(e',e',-2e')$. The squared norms of $U$ are $18,18,36$, and those of $U'$ are $54,54,36$. By Cauchy,
$$
\begin{aligned}
 \tfrac12\overline{\|D\|^2+\|D'\|^2}
 &\ge \tfrac16\left[\left(\tfrac2{18}+\tfrac4{36}\right)e^2
 +\left(\tfrac2{54}+\tfrac4{36}\right)(e')^2\right]
 \\&=\frac{e^2}{27}+\frac{2(e')^2}{81}
 \ge\frac2{135}(e'-e)^2.
\end{aligned}
$$
In the diagonal terms of $\mathcal F$ project onto $Z$. Each mode gives deviations $(d_i,d_i,-2d_i)$ with $d_i=\operatorname{Tr}(R E_i)-2/3$, so $\mathcal F\ge\sum_i w_i d_i^2\ge(z-2s/3)^2/s$.

Write $C_0=C-(\operatorname{Tr} C)I/72$. Using $\operatorname{Tr} C=2(T-s/9)$ gives
$$
 -(e'-e)-(z-2s/3)+\tfrac92\operatorname{Tr}(\Delta C_0)
 =\frac{9T-s}{12}.
$$
Cauchy applied to this linear combination bounds its square by
$$
 (135/2+s+9S)
 \left(\tfrac2{135}(e'-e)^2+(z-2s/3)^2/s+\tfrac94\|C_0\|^2\right).
$$
The scalar part of $\tfrac94\|C\|^2$ is $(T-s/9)^2/8$. Thus (S2) implies, also at $S=0$,
$$
 \frac{(T-s/9)^2}{8}-\frac{\|E\|^2}{9}
 +\frac{(9T-s)^2}{144(135/2+s+9S)}
 \le T+s/9. \tag{S4}
$$

## Bounding the mass above a threshold

Take the set of all $s$ modes with $y_i>x$. For $s=0,1$ the result follows from $t<H$ and $x<H$. For $s\ge3$ use (S3) with $b_i=(y_i-1/3)_+$ on the entire spectrum. If $m=\sum_i b_i$, then $\|A_b\|^2\ge(2m)^2/72$ while (S3) gives $\|A_b\|^2\le4m/9$. Hence $m\le8$. But $T\ge H+(s-1)x$ would give $m\ge T-s/3\ge H+2x-1>8$.

It remains to rule out $s=2$, $T\ge T_0=H+x$. Since $G$ is decreasing for $u\ge1/3$ by differentiation, the larger of the two modes has one-body matrix bounded by $G(T_0/2)I$. Each of the three trace products involving that mode is at most $2G(T_0/2)$, and the fourth is at most $2G(x)$. Thus (S4) requires $f(T)\le0$, where
$$
 f(T)=\frac{(T-2/9)^2}{8}-\frac{6G(T_0/2)+2G(x)}9
 +\frac{(9T-2)^2}{144(135/2+2+9S_0)}-T-2/9.
$$
Direct substitution gives $f(T_0)>0$ in both rows, and $f'(T)\ge(T_0-2/9)/4-1>0$ on this range. This proves the spectral part of (S1).

For a branch with $t\le H'\le H$ take $x'=\min(H',x+H-H')$. Then
$$
 \sum_i(y_i-x')_+\le H'-x'.
$$
This holds directly if $x'=H'$ or at most one eigenvalue exceeds $x'$. Otherwise at least two terms have decreased by $x'-x=H-H'$, which gives the result by (S1). The same bound holds for any larger threshold up to $H'$ by subtracting the threshold increase from at least one surviving term, or by the empty sum. In the moment comparison below we keep the original $H,x$.

## The affine bound for $J$

For any subset $I$ of modes with $y_i\le u$ put $V_I=\sum_{i\in I}v_i$ and
$$
 L=71h^2+\tfrac{35}3(1/3-2h).
$$
We claim
$$
 \left\|\sum_{i\in I}v_iE_i\right\|^2\le(2L+4u/9)V_I . \tag{S5}
$$
Use $b_i=y_i(y_i-1/3)_+$ on $I$, zero elsewhere. By (S3), $\|A_b\|^2\le(4u/9)\sum_{i\in I}b_i$. On $I$ we have
$0\le v_i-b_i\le h^2+(1/3-2h)y_i$. Contracting the identity on two-forms and the spectral decomposition of $B$ over one orbital gives
$$
 \sum_i E_i=71I_{72},\qquad
 \sum_i y_i E_i=\tfrac13\sum_{a=0}^2(p_a-1)\rho_a\preceq\tfrac{35}3 I_{72}.
$$
The remaining matrix $\sum_{i\in I}(v_i-b_i)E_i$ therefore lies between zero and $LI_{72}$ and has squared norm at most $2L\sum_{i\in I}(v_i-b_i)$. The triangle inequality followed by two-term Cauchy proves (S5).

For $t\le4$, (S5) gives $J\le(2L+16/9)R_* /(K-4)$. This is below $11+cR_*$ at both $R_*=0$ and $R_*=82$. For $4\le t\le H$ put
$$
 w=(t-h)^2,\qquad \rho=(K-t)w,\qquad
 g(t)=
 \begin{cases}
 G(t)&4\le t\le6.5,\\
 1.578/t^2&6.5<t\le H .
 \end{cases}
$$
The occupation and prefix bounds give $\operatorname{Tr}E_1^2/2\le g(t)$, with either bound valid at the common endpoint. By (S1) every other eigenvalue is at most $H+x-t\le K+x-t$, since $t>x$. Hence $\sum_{i>1}v_i\le(R_*-\rho)/(t-x)$. The cross terms with mode one cost at most $4G(t)w$ per unit of remaining weight. Use (S5) on the other modes and retain the subtraction for mode one to obtain
$$
 \begin{aligned}
 J&\le A(t)+B_*(t)(R_*-\rho),\\
 A(t)&=2(g(t)-1/36)w^2,\qquad
 B_*(t)=\frac{4G(t)w+2L+4(K+x-t)/9}{t-x}.
 \end{aligned} \tag{S6}
$$
It suffices to check $11+cr-A(t)-B_*(t)(r-\rho)>0$ at $r=\rho,82$, since $\rho\le R_*\le82$ for every admissible instance.

For clarity the rational comparisons in **tight.py** and **edge_proof.py** use the following procedure. Check $f(T_0)$ and the $t\le4$ comparisons by substitution. On each of $[4,6.5]$ and $[6.5,H]$ use its own formula for $g$ and multiply each gap from (S6) by the positive quantity
$$
 t^2(t-x)(1/2-t+30t^2/7).
$$
The result is a polynomial of degree at most nine. Map the interval affinely to $0\le z\le1$. Recover the power coefficients $a_j$ by interpolation at $i/9$ for $0\le i\le9$. For each of the two rows, both intervals and both endpoints in $r$, all ten numbers
$$
 \sum_{j=0}^i a_j \binom ij\bigg/\binom9j,\qquad 0\le i\le9,
$$
are positive. These are the coefficients in the nonnegative Bernstein basis $\binom9i z^i(1-z)^{9-i}$, whose sum is one.

The independent interval comparison in **tight_replay.py** instead uses $[l,u]$ in one of the two pieces. It takes $w_+=(u-h)^2$, $\rho_-=(K-u)(l-h)^2$ and may skip an interval when $\rho_->82$. It bounds $A,B_*$ above by $A_+,B_+$ using $w_+$ and evaluating $g,G,K+x-t$ and $1/(t-x)$ at $l$. Here $g(l)\ge1/36$ on either piece. The affine gap on the whole interval is bounded below by
$$
 11+c\rho_- - A_+ - (B_+-c)_+(82-\rho_-).
$$
Bisect until this is positive. Both procedures use rational arithmetic and keep the original threshold of each row throughout. This proves the moment part of (S1).

# A fourth-order estimate for the two equal slots

This section bounds the weighted fourth-order sum $\mathcal W$ specified below. We use the notation and identities of **cut70.pdf**, (1)–(8), with the sharper projection from **step70.pdf**, Section 2. We detail all modifications to the affine bounds. Let $[L,U]$ be one of the consecutive intervals listed in the cubic comparison below. At $L=0$ use only $\mathcal W\ge0$. Otherwise $L\ge6.3$. Take $L\le t\le U$, $g=g_1$ and $e=G(L)$. We use either $S\le1/8$ or $S\ge1/8$, with both arguments valid at equality.

## A common region for the three tests

Write $s_j=a_j/\sqrt t$ in the canonical pair basis of $g$. Put $\gamma=\sum s_j^4$ and let $g'$ have coefficients $s_j^3$. Start with $\gamma_-=1/36$ and $\gamma_+=e$. When $L\ge6.5$ improve these as follows, with $M=.486281$,
$$
 \gamma_-=\max\left\{\frac1{36},
 \frac{1.577356-6M^2(7.278107-L)}{U^2}\right\},
 \qquad
 \gamma_+=\min\{e,1.578/L^2\}.
$$
Indeed $6M^2v^2-v^4$ is increasing and convex for $0\le v\le M$. Applying the prefix comparison with the displayed 36 increments to this function gives the lower bound for $\sum a_j^4=t^2\gamma$. The upper bound follows by using $v^4$. Hence $\gamma_-\le\gamma\le\gamma_+$. We can take
$$
 j_*=1-\gamma_-,\qquad \Omega^2=(e-1/36)/36
$$
since $\|g'-\gamma g\|^2=\sum s_j^6-\gamma^2\le\gamma(e-\gamma)$ and $e<2/36$. When $L\ge7.24$ take the minimum of this $\Omega^2$ and $.347163/L^3-\gamma_-^2$, using the sixth power sum. This choice of $j_*$ bounds $1-\gamma$ in the column and norm estimates of the cited proofs.

Use capital $Y_i$ for the slot expectations to distinguish them from the eigenvalues of $B$. Put
$$
 Y_i=\langle g,B_i g\rangle,\qquad z_i=\operatorname{Tr}(\rho_i E_1),
 \qquad d_i=1+Y_i-z_i=\|gX_i\|^2.
$$
Thus $(Y_0,Y_1,Y_2)=(Y,Y,3t-2Y)$ and $(z_0,z_1,z_2)=(z,z,2-2z)$. The inequalities $z\le18e$ and $z_2\le36e$ imply $|z-1/2|\le a=18e-1/2$. For $S\le1/8$ decrease $a$ to the minimum of that number and $\sqrt{(2\gamma_+-1/18)/8}$ by Cauchy on $\operatorname{Tr}((R-I/4)(E_1-I/36))$. The one-pair move from slot 0 to 2 gives $Y\le(14/19)d_2$. Therefore use the rectangular region
$$
 L\le t\le U,\quad
 (3L-9.153)/2\le Y\le\min\{6.819,14(3U+2a)/47\},\quad
 1/2-a\le z\le1/2+a .
$$
Let $b$ denote the minimum of $Y_2$ over this box. It satisfies $9.153/2<b\le9.153$. On actual states $\|(B_2-Y_2)g\|^2\le Y_2(9.153-Y_2)\le b(9.153-b)$. Moreover
$$
 2(B_0-Y)g=2(B_1-Y)g=-(B_2-Y_2)g .
$$
Set $\epsilon=\Omega\sqrt{b(9.153-b)}$ and $(\epsilon_0,\epsilon_1,\epsilon_2)=(\epsilon,\epsilon,2\epsilon)$. In the proof of (4) the subtraction involving $g'$ is bounded below by $-2\gamma_+Y_i-\epsilon_i$ by separating the component along $g$. The occupied and vacant endpoints are $l_i=2-(72-p_i)e$ and $u_i=p_i e$. With $\eta_i$ the midpoint of the range of $Y_i+z_i/2$ on the box, (4) now gives
$$
 \begin{aligned}
 \|\iota_g^2 X_i\|^2\ge R_i^0
 &=2\eta_i(Y_i+z_i/2)-\eta_i^2-(1+2\gamma_+)Y_i\\
 &\quad -(l_i+u_i)z_i/4+l_i u_i/4-\epsilon_i .
 \end{aligned}
$$
These affine expressions are strictly positive at every vertex. As in **cut70.pdf**, testing $g^2$ on the weighted removal maps then ensures $\|g^2 X_i\|>0$.

## The scalar polynomial and the vertex test

For each omitted slot $i$ take the others $s<u'$ and use $u,v,\tau,T,k_1,\sigma,N=N_2,n'$ from (1)–(2) of **cut70.pdf** at degrees $p_s,p_{u'}$. In particular $\tau$ here is the lift coefficient. Use
$$
 \begin{aligned}
 X&=vY_s+(1-v)Y_{u'},\qquad d=d_i,\qquad
 H_*=(p_i/2+2)(35-p_i/2)/36,\\
 c_-&=(T-X_+)/(N-d_-),\qquad c_+=(T-X_-)/(N-d_+),\\
 A_0&=\sigma+(6-2j_*)\tau c_+,\quad B_0=2\tau j_*,\quad
 C_0=A_0+B_0 X_-/d_+ .
 \end{aligned}
$$
The subscripts on $X,d$ denote extrema on the box. Verify $0<d_-\le d_+<N$ and $0<c_-\le c_+<X_-/d_+$. In particular $c=(T-X)/(N-d)$ lies between these bounds. Replacing $c$ by $c_+$ in $\sigma+6\tau c+2\tau j_*(X/d-c)$ increases the coefficient. The resulting coefficient is at least $C_0$ when estimating its negative quadratic contribution in (8).

Use $(r_0,r_1,r_2)=(.258,.258,.073)$ for the **test parameters**, independent of the pair coefficients above, with $\lambda=(.33,.33,.22)$. In the next formulas use $r=r_i$ and write $\lambda$ for the corresponding component. Let $\beta=(X_-+X_+)/(d_-+d_+)-T/N$. Check $0<\beta<2(X_-/d_+-T/N)$. Put
$$
 B_1(q)=\frac{4d_-}{N-d_-}(H_*-q^2-\Omega H_*/2).
$$
As in **step70.pdf**, this lower bounds the squared norm removed by the projection on the remaining columns. For $0\le q\le\sqrt{H_*}$ take $M_i$ to upper bound
$$
 \begin{aligned}
 &r^2(H_*-q^2)\left[2j_*+\frac{4\tau^2}{\lambda}
 \left((j_*q+\Omega\sqrt{H_*})^2+\tbinom{p_i+4}2 e^2-B_1(q)\right)\right]\\
 &\qquad -2r q^2 C_0+
 4r\tau\Omega(X_+/d_- -c_-)\sqrt{H_*}\,q .
 \end{aligned}
$$
By the cited sharpened (8), a lower bound for the term of $\mathcal W$ before its weight is
$$
 \begin{aligned}
 &2r\left(uR_s^0+(1-u)R_{u'}^0-H_*(A_0d+B_0X)\right)-M_i d\\
 &\quad+\lambda\frac N{N-d_-}\big(2\beta(X-Td/N)-\beta^2d\big).
 \end{aligned}
$$
Sum with weights $(10,10,26)$ and take the minimum over the eight vertices. The relaxation to a box at this last step only uses affinity. The first two omitted slots have identical expressions.

The direct computation rounds each square root up to the next multiple of $10^{-10}$. In the quartic use this for the explicit radicals only. Majorization is needed only on the original range of $q$. The derivative has positive constant, negative quadratic and negative cubic, hence just one positive root by Descartes' rule. It is negative at $3.1>\sqrt{H_*}$. Bisect $[0,3.1]$ sixteen times by its sign, then bound each monomial from above on the resulting bracket. The second computation instead uses dyadic upper roots, the exact power sums of the increments, and degree-four Bernstein coefficients on 256 subintervals of $[0,3.1]$. It minimizes the weighted affine form by the signs of its three coefficients. Both procedures use exact rational comparisons.

# The five records

We use **cut70.pdf**, Sections “A common bound for the third-order test” and “Exact comparisons and induction”, with the changes for 72 orbitals in **cut72.pdf**, Section “Dimension and spectral estimates”. We describe the additional comparisons and give the argument that permits a single final record to cover all spectral intervals. In particular, three scalar rows in the final cancellation identity will be estimated **together**.

Keep the nonpaired maximizing triple with $X_0=X_1$, $j=(9,9,18)$ and $p_i=2j_i$. Use $B_i=R_2(X_i)$, $\rho_i=R_1(X_i)$ and $B=\sum_i B_i/3$. We retain $R=\rho_0=\rho_1$, $\rho_2=I-2R$, $S=\|R-I/4\|_{\rm HS}^2$, $t=\lambda_{\max}(B)$ and $H=7.276$. Use $y_i$ for the eigenvalues of $B$ in the spectral sums. Recall
$$
 V=\sum_i(y_i-.11)^2,\qquad
 R_*=\sum_i(7.28-y_i)(y_i-.11)^2 .
$$
In particular $R_*\ge0$. The constant used for the mean matrix in all five records is
$$
 H_0=47/6-.555>H .
$$

## Comparisons common to the records

The ordering is that of **cut70.pdf**. Use all three positions in the comparisons, even when two columns coincide. In the traces
$T_{st,h}=\operatorname{Tr}(R_h(X_s)R_h(X_t))$
identify position 1 with 0 in either index. In symmetric third moments of the joint matrices identify $B_1$ with $B_0$ and the lift of $\rho_1$ with that of $\rho_0$. These identifications follow from equality of the first two inputs. The transfer calculation uses the corresponding self weights for the pair $01$, with zero odd weights. The last self degree is 36, so the complementary self-trace transform is the identity.

* Take the three one-body equations and two norming equations, followed by $F-f$, the constant one and the squared overlap of the first two positions minus one. This last expression vanishes. For $01,02,12$ use the mixed transfer weights and rectangular projections in alternating order at degrees zero through 18. Insert the fourth-order scalar only in the final record.
* Use moves of $q=2,\ldots,6$ pairs, ordered by donor, recipient, $q$ and test slot. There is no separate self-product upper bound at degree 18. Use the even self weights of each position and the last self projections at degrees 19 through 36.
* Take the primitive square Gram matrices on the first two positions at degree one and on all three positions at degrees two through 18. For each omitted slot $i$ use the compressed degree-two removal Gram and then the full even removal Grams from four through 12 for $i=0,1$ and from four through six for $i=2$.
* Use the centered joint Grams, the five sandwiches for each slot and the allowed one-pair sandwiches in increasing donor order. Append the case row, the six-dimensional mean sandwich at $H_0$ and the final cubic scalar described below.

Here are the induction checks for the extended orders. If $q$ pairs move from $s$ to $u$ and the destination is $j'$, norming with the remaining slot gives
$$
 R_{2q}(X_s)\preceq \frac{f(j')}{f(j)}R_{2q}(*X_u).
$$
Indeed for a test form $z$ and remaining slot $b$,
$F\|\iota_z X_s\|^2=\|zX_uX_b\|^2\le F_{j'}\|zX_u\|^2$.
The recorded scalar comparisons trace the right side minus the left against $R_{2q}(X_i)$ for each test slot $i$. The same move criterion applies for $q=1$. Only the following moves occur.

* From 9 to 9 the sorted destination is $(9-q,9+q,18)$. For $q=1,2,3,4$ these are rows $7,6,5,4$ of **cut72.pdf** respectively. The remaining two cases have smallest entry at most four.
* From 9 to 18 the sorted destination is $(9-q,9,18+q)$. The first case is row 3 of **cut72.pdf**. For $q\ge2$ the two smallest entries sum to at most 16.
* From 18 to 9 no move with $1\le q\le6$ passes the order test.

Thus $F_{j'}=f(j')$ follows from the cited rows and the short-cut and through-32 inputs of **cut72.pdf**. The argument uses $F\ge f(j)$.

For the higher removal Gram at $h=2q$ the multiplication map $W_h z=zX_i$ has squared operator norm at most
$$
 f(j_i,q,36-j_i-q)=\binom{36-j_i}{q}\binom{j_i+q}{q}\bigg/\binom{36}{q}.
$$
For $i=0,1$ the sum $9+q$ is at most 15. For $i=2$ we only use $q=2,3$ here. All these inputs precede the current cut. To see the matrix direction, let $A$ have as columns in the Hilbert space of maps the two normalized removal maps and $W_h$ as in **cut70.pdf**. If $\|W_h\|_{\rm op}^2\le b$, the Gram of these columns dominates $1/b$ times the Gram after left composition with $W_h^*$, by applying the norm bound to each linear combination. In the first Gram the replacement of the two-removal block $G_0/F$ by
$$
 \frac{G_0-(F-f)vv^t/D'}{f},\qquad
 v=\big(\tbinom{p_s}h,\tbinom{p_u}h\big)^t,\qquad D'=\tbinom{72-p_i}h
$$
for the other two slots $s,u$ adds
$(1/f-1/F)(G_0-Fvv^t/D')\succeq0$.
The second factor is positive semidefinite by projection off $W_h$. The degree-two comparison uses the certified operator cap for $R_2(*X_i)$ and the compression of **cut70.pdf**.

## Reading the records and obtaining the caps

Each record in `central72/` has the form $[v_0,W_*,d_0,I_0,Y_0]$. Its first two entries contain the spectral parameters and the six two-body caps, creation before removal. For the last three entries require $d_0>0$ and use zero-based prices $\pi_j=(Y_0)_j/d_0$ on $I_0$ and $\pi_j=(Y_0)_j$ elsewhere. Multiplying all prices by $d_0$ clears the common denominator. The first five prices apply to equations and are unrestricted. All others give strictly positive scalars or positive definite matrices supplied by lower triangles. An off-diagonal entry contributes twice in the matrix pairing. In each record the exact weighted sum of the rows vanishes coefficient by coefficient, including the constant. Consequently if every priced inequality is valid the positive contribution from the constant one gives a contradiction.

For the last scalar use
$$
 p_*=\frac{225}{1890},\qquad
 \mathcal T(U,x)=(U-p_*)^2(U-x)+\sum_i(y_i-p_*)^2(x-y_i).
$$
This is nonnegative whenever $p_*<x<U$, $t\le U$ and $\sum_i(y_i-x)_+\le U-x$. Indeed only $y_i>x$ can cost anything and their squared factors are at most $(U-p_*)^2$. The preceding matrix sandwich uses $H_0 I-B\succeq0$ in every case.

In `base/cap0_0.json`, `base/cap0_2.json`, `base/cap0_3.json` and `base/cap0_4.json` the case rows, respectively, are
$$
 \operatorname{Tr} B_0^2-59,\qquad
 \operatorname{Tr} B_2^2-266,\qquad V-60,\qquad R_*-82 .
$$
Each has its own record of 955 prices with last scalar $\mathcal T(H_0,1.45)$. The unconditional spectral estimate at $1.15$ justifies this scalar. If there is a term above $1.45$, raising the threshold from $1.15$ to $1.45$ reduces the excess sum by at least $.30$. Otherwise the required inequality is immediate. Thus in each case assuming the indicated row nonnegative gives the contradiction above. Since $B_1=B_0$, we may now use
$$
 (\operatorname{Tr}B_0^2,\operatorname{Tr}B_1^2,\operatorname{Tr}B_2^2,V,R_*)
 \ \le\ (59,59,266,60,82)
$$
componentwise. This step uses neither a fourth-order floor nor the common third-order bound.

# A bound for the odd self traces

To use (13) of **cut70.pdf** with these caps we need bounds on $\operatorname{Tr}R_3(Z)^2$ for arbitrary unit forms $Z$ of odd degree $n=19,37$. Use the transfer-string identity of **cut70.pdf**, “Contraction costs”. The self traces through order three are simultaneous averages, with common probability weights on odd $j=1,3,\ldots,n$, of
$$
 P_h(j)=\sum_{a=0}^h(-1)^a\binom{n-j}a^2\binom j{h-a}.
$$
The parity restriction follows by checking $P_n(j)=(-1)^{n-j}$ and $\operatorname{Tr}R_n(Z)^2=1$. Missing strings for $n=37$ have weight zero.

For each such $j$ set $M_0(j)=1$ and recursively
$$
 M_h(j)=P_h(j)-\sum_{i=0}^{h-1}
 \frac{\binom{n-i}{h-i}^2}{\binom{72-2i}{h-i}} M_i(j),\qquad 1\le h\le3 .
$$
The average of $M_h$ is the squared norm of the primitive part of $R_h(Z)$, hence is nonnegative. Indeed contracting $R_h(Z)$ from order $h$ to $i$ by divided contraction gives $\binom{n-i}{h-i}R_i(Z)$. The divided lift of a primitive order-$i$ matrix has squared norm multiplier $\binom{72-2i}{h-i}$. Taking the inner product against these lifts and summing their mutually orthogonal squared projections gives the displayed recursion after averaging. In particular $M_1=P_1-n^2/72$. Individual values of $M_h(j)$ need not be nonnegative.

Adding nonnegative multiples of these primitive squared norms and then maximizing bounds the third self trace by
$$
 \begin{aligned}
 n=19,\quad &\max_j\left(P_3(j)+\tfrac{97}6M_1(j)\right)
      =\tfrac{516287}{432},\\
 n=37,\quad &\max_j\left(P_3(j)+\tfrac45 M_1(j)+\tfrac{271}{500}M_3(j)\right)
      =\tfrac{2918091587}{351900}.
 \end{aligned}
$$
Both maxima run over all odd indices indicated above. This includes the absent index $j=1$ in the second maximum. The bounds satisfy
$$
 59\cdot\tfrac{516287}{432}<266^2,\qquad
 266\cdot\tfrac{2918091587}{351900}<1486^2 .
$$
For $n=p_i+1$ use split transposition on $X_i$ and $Z$ followed by the Hilbert–Schmidt Cauchy inequality to obtain
$$
 \operatorname{Tr}\big(R_{p_i-2}(X_i)R_{p_i-2}(Z)\big)
 \le \sqrt{\operatorname{Tr}B_i^2\,\operatorname{Tr}R_3(Z)^2}
 \le m_i,\qquad (m_0,m_1,m_2)=(266,266,1486).
$$
These are the mixed bounds used in (11) of **cut70.pdf**.

# Comparing three scalar tests

The last record `trialend.json` contains 956 prices. It provides a linear identity. We prove that its three exceptional scalar contributions have nonnegative sum. All other contributions are justified already and the price on one is strictly positive.

Let $\mathcal W$ denote the fourth-order expression in **cut72.pdf**, “Fourth-order comparisons and conclusion”, with weights $(10,10,26)$ and penalties $(.33,.33,.22)$. Explicitly, for each omitted slot $i$ use the remaining slots in increasing order $s,u$, put $n'=p_s+p_u$ and use $k_1$ from (2) and its preceding definitions in **cut70.pdf**. Then
$$
 \mathcal W=\frac1f\sum_i \gamma_i
 \left[ Z_{i,4}+\lambda_i\left(Z_{i,2}+(n'-2)k_1^2 Z_{i,1}\right)\right],
 \qquad Z_{i,h}=\binom{n'-2h}{p_s-h}w_{su,h}.
$$
The $\gamma_i,\lambda_i$ are the indicated weights and penalties. Always $\mathcal W\ge0$ by nonnegativity of the transfer weights.

## The common row

Use the notation of (10)–(13) of **cut70.pdf** with the dimensional substitutions of **cut72.pdf**. In particular let $\ell_i=68-p_i$, $\alpha_i=1-(p_i-2)/68$, and $A_i$ be the primitive part of $R_3(X_i)$. Put
$$
 \theta=\Big\|\sum_i A_i/(3\alpha_i)\Big\|_{\rm HS}^2,\qquad
 \Delta=\Big\|\sum_i(p_i-20)(\rho_i-p_iI/72)\Big\|_{\rm HS}^2=1296 S .
$$
Indeed the three centered one-body matrices are $D,D,-2D$ for $D=R-I/4$, and the combination is $-36D$.

Fix the projection parameters and the first Young parameter at
$$
 \begin{aligned}
 (x'_0,x'_1,x'_2)&=(.25676,.25676,.22144),\\
 (y'_0,y'_1,y'_2)&=(.11231,.11231,.09570),\qquad d=1.10108 .
 \end{aligned}
$$
Write the scalar expression in (13) as
$$
 \mathcal C(q,m,v,\Psi)=
 \mathcal E+\left(d+q+\sum_i\frac{2m_i}{\ell_i(\ell_i+1)}\right)\theta
       +\frac{9\Psi}{4d}+\frac{v\Delta}{4\cdot69^2q}.
$$
Here $\mathcal E=\sum_i(e_i\epsilon_i-c_i L_i)$ is unchanged throughout. Its $c_i=1/(3\alpha_i y_i')$ are distinct in meaning from the slope $c$ of the spectral estimate, and $e_i=3\ell_i c_i^2/4$. By the cited proof this row is nonnegative for $q>0$ when $m$ bounds the mixed traces, $v\ge V$ and $\Psi\ge J$.

Use the two cases
$$
 \begin{array}{c|cc}
 &x_b&c\\\hline
 S\le1/8&1&1.82\\
 S\ge1/8&1.15&1.87
 \end{array}
$$
where the first case lies within the hypothesis $S\le1/4$ of the stronger spectral bound. Thus in both cases the spectral estimate at $x_b$ gives the indicated slope using $R_*\le82$. We obtain
$$
 \mathcal C_1=\mathcal C(.0105,(266,266,1486),60,11+cR_*)\ge0 .
$$

The expression in the stored identity is
$$
 \mathcal C_0=\mathcal C(.00298,(259,259,1496),58,11+1.86R_*).
$$
The stored parameters specify coefficients in an identity. Its use here requires none of the additional hypotheses $V\le58$, $R_*\le37$ or a mixed bound of 259. The difference in the coefficients of $\theta$ favors $\mathcal C_0$, since
$$
 .00298+\frac{4\cdot259}{50\cdot51}+\frac{2\cdot1496}{32\cdot33}
 >
 .0105+\frac{4\cdot266}{50\cdot51}+\frac{2\cdot1486}{32\cdot33}.
$$
Using $\theta\ge0$ and setting
$$
 B_*=\left(\frac{58}{.00298}-\frac{60}{.0105}\right)
           \frac{1296}{4\cdot69^2}>0
$$
gives
$$
 \mathcal C_0-\mathcal C_1\ge B_*S+\frac9{4d}(1.86-c)R_*\ge D_C,
$$
where
$$
 D_C=\begin{cases}
 0 & (S\le1/8),\\
 B_*/8-9\cdot.82/(4d)&(S\ge1/8).
 \end{cases}
$$
Here the only unfavorable slope costs at most $.01\cdot82=.82$ before multiplication by $9/(4d)$. Either calculation may be used at $S=1/8$.

## The cubic row

Take $L\le t\le U$ with $L,U$ consecutive in the list
$$
 \begin{aligned}
 &0,\ 6.300,\ 6.500,\ 6.700,\ 6.850,\ 6.950,\ 7.050,\\
 &7.100,\ 7.150,\ 7.175,\ 7.200,\ 7.220,\ 7.240,\\
 &7.250,\ 7.260,\ 7.265,\ 7.270,\ 7.273,\ 7.276 .
 \end{aligned}
$$
Put $x=x_b+H-U$. Here $p_*<x<U$. We have $\sum_i(y_i-x)_+\le U-x$. With at most one term this follows from $t\le U$. With at least two terms, increasing the threshold from $x_b$ to $x$ reduces the excess sum by at least $2(H-U)$, as required. Consequently $\mathcal T(U,x)\ge0$.

The stored cubic row is $\mathcal T(H_0,X)$ with $X=1.10$. To compare it with the valid row, set $V_p=\sum_i(y_i-p_*)^2$. Since
$$
 .11<p_*<\frac{\operatorname{Tr}B}{\binom{72}2}=\frac{312}{2556},
$$
centering closer to the mean gives $V_p\le V\le60$. If $x\le X$ then $L>p_*$ on the listed intervals and the top eigenvalue gives $V_p\ge(L-p_*)^2$. Thus
$$
 A_*=(H_0-p_*)^2(H_0-X)-(U-p_*)^2(U-x)
$$
gives
$$
 \mathcal T(H_0,X)-\mathcal T(U,x)=A_*+(X-x)V_p\ge D_T,
$$
where
$$
 D_T=A_*+(X-x)\begin{cases}
 60 & (x>X),\\
 (L-p_*)^2 & (x\le X).
 \end{cases}
$$
The switch is necessary because the multiplier of $V_p$ changes sign.

## Final contradiction

Use the full price vector of the last record. The three exceptional rows and their zero-based indices are
$$
 \begin{array}{c|l}
 122&\mathcal W-223.7\\
 933&\mathcal C_0\\
 955&\mathcal T(H_0,X).
 \end{array}
$$
Indeed the first eight prices and $3\cdot 2\cdot19$ mixed entries precede the fourth-order row. The common row is followed by the 21 lower-triangle entries of the six-dimensional mean sandwich and the final cubic row. All three prices are positive. Let $b$ be the fourth-order lower bound for the given interval and $S$ case, taking $b=0$ on the first interval. Dividing the three contributions by $\pi_{122}$ gives
$$
 \begin{aligned}
 &\mathcal W-223.7+
       \frac{\pi_{933}}{\pi_{122}}\mathcal C_0+
       \frac{\pi_{955}}{\pi_{122}}\mathcal T(H_0,X)\\
 &\qquad\ge
 b-223.7+\frac{\pi_{933}}{\pi_{122}}D_C+\frac{\pi_{955}}{\pi_{122}}D_T .
 \end{aligned}
$$
The rational check on each interval in each case is therefore
$$
 b>223.7-\frac{\pi_{933}}{\pi_{122}}D_C-\frac{\pi_{955}}{\pi_{122}}D_T .
$$
On the first interval the right side is negative in both cases. On the other intervals use the fourth-order bounds above. The closest comparison is on $[7.273,7.276]$ for $S\le1/8$, where the lower bound exceeds $223.29$ and the required value is below $222.92$. The two price ratios are approximately $.063603$ and $2.436226$ respectively. The comparisons use their exact values.

The records are checked by `records.py` in trace and transfer coordinates. In particular cancellation is tested before any of the three rows is replaced. In the original identity the three contributions together are positive, while all remaining inequality pairings are nonnegative and the equations vanish. This contradicts exact cancellation and excludes the nonpaired maximizing triple, including a tie.

# Reproduction

This completes the contradiction. By the norming correspondence the claimed value and equality classification hold at every permutation of the triple. No conclusion for all dimensions is implied.

Use Python with gmpy2 and assertions enabled. From the repository root run

~~~sh
cd central72
python3 -B tight.py
python3 -B tight_replay.py
python3 -B bridge.py
python3 -B recompute.py
python3 -B controls.py
~~~

The first two checks cover the spectral comparisons. The third checks the overlap tree, the prefixes and the five price identities in both bases before using the checked prices in all 36 strict comparisons. The fourth independently evaluates the odd bounds, changes of cost and the fourth-order inequalities on the same data. The last checks identities and tests rejection of alterations. Floating-point numbers in the output are for display only.

The following proof inputs and the earlier results cited there are in the parent directory. Their proofs, including the dimensional substitutions in the first item, are used here.

* **cut72.pdf**, the preceding cases through 36 particles at 72 orbitals, including the inputs from **full32.pdf**.
* **cut70.pdf**, the induction, primitive comparisons, fourth-order lift, contraction estimates and comparison rows, with **all66.pdf**, **wmean66.pdf** and the earlier references therein.
* **step70.pdf**, Section 2, and its references **middle70.pdf** and **extend70.pdf** for the projected error estimates.
