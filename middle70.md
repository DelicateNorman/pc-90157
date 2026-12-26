---
title: "The middle cut of 40 fermions in 70 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement and reduction

**Theorem.** For a complex unit $40$-form $Z$ on $\mathbb C^{70}$, in the increasing determinant basis, put
$$
 Z[20]_{I,J}=\langle e_I e_J,Z\rangle,\qquad R_{20}(Z)=Z[20]Z[20]^* .
$$
Here products are exterior products, the inner product is linear in its second argument and the trace of the reduction is $\binom{40}{20}$. Then
$$
 \max_Z\lambda_{\max}(R_{20}(Z))
 =\binom{20}{10}\binom{25}{10}\bigg/\binom{35}{10}
 =\frac{62106440}{18879}.
$$
Equality holds precisely for normalized powers of $\sum_{i=1}^{35}e_{2i-1}e_{2i}$ up to phase and an orbital unitary. The same sharp value and pairing conclusion hold for the $20/30$ cut of $50$ fermions. Together with the earlier cases this proves the proposed sharp value $\binom nk\binom{35-n+k}k/\binom{35}k$ for every $2k$-particle reduction of $2n$ fermions in 70 orbitals with $1\le k<n\le20$.

We continue [the 70-orbital induction, C](https://github.com/DelicateNorman/pc-90157/blob/69b328dfac12e129e17d334172291800ebecc549/cut70.pdf) and [its six additional triples, E](https://github.com/DelicateNorman/pc-90157/blob/363e8b0f1a6ebf774b8fcd9a1e95bf2c7cfa5476/extend70.pdf). We use their comparisons as lemmas and give the changes in full. This is a partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/). The new step uses two orthogonal projections within the square test of C.

For $j=(10,10,15)$ the maximum squared absolute volume coefficient $F$ of three unit forms $X_i$ of degrees $p_i=2j_i$ gives both cuts, by norming and complementation as in C. Every maximizing state extends to such a triple. The paired inputs give the displayed number $f$. If any slot is paired, C's primitive-level singular factors already give the equality statement for the triple. Otherwise polarize the first two positions with the third fixed. The identity $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram law give a maximizing triple with $X_0=X_1$, retaining the unpaired third form. Adjust phases to make the volume positive.

In C's notation this is row 23. The earlier rows are 0 to 16 in C and 17 to 22 in E. A move of one, two or three pairs between positions is used when the sorted destination $u$ satisfies $(u_2,-u_0)\ge(15,-10)$. A permutation has the same maximum, and every other such destination is earlier in the induction, so the ratio of maxima is at most $f(u)/f$. No self-product estimate requiring the unknown cut is used. The scalar equal-position equation is $T_{01,20}-1=0$. We will rule out this unpaired maximum even if $F=f$.

# Two projections

For the three choices of omitted position $i$ use C, (1)–(5), unchanged. We recall the quantities needed for the two estimates. Write $p=p_i$, $W=W_2$ for multiplication by $X_i$ on two-forms and $N=\binom{70-p}2=\|W\|_{\rm HS}^2$. Let $g$ be a unit leading mode of the mean of the three two-body reductions, written in its canonical paired frame with real coefficients $r_j\ge0$. Put
$$
 P=g^2,\quad d=\|gX_i\|^2,\quad D=\|P X_i\|^2,\quad Q=P X_i/\sqrt D,
 \quad H_*=(p/2+2)(34-p/2)/35,\quad q=\sqrt{H_*-D/d}.
$$
Use $e,\Omega,j_*$ from C, with $j_*=34/35$. The two-form $g'$ has coefficients $r_j^3$ in the same pairs. Then $h=g'-\gamma g$ is perpendicular to $g$ for $\gamma=\sum r_j^4\ge1/35$, and $\|h\|\le\Omega$. As in C, positivity of (4) gives $D>0$ and Yang's two-body bound gives $D/d\le H_*$.

The functional $\Phi(b)=\langle Q,b g X_i\rangle$ has squared norm at most $H_*d$ by Yang's bound applied to $Q$ and Cauchy. Its value on $g$ is $\sqrt D$. Its restriction to $g^\perp$ therefore has norm at most $\sqrt d\,q$. In particular $|\Phi(h)|\le\Omega\sqrt d\,q$. In the first lift bound of C, with $\mathcal L=\mathcal D^{[2]}$, this gives
$$
 |\langle Q,(\mathcal L(W\Pi_g))P\rangle|
 =2|(1-\gamma)\sqrt D-\Phi(h)|
 \le2(j_*\sqrt D+\Omega\sqrt d\,q).
$$

For the second projection take an orthonormal basis $v_1=g,v_2,\ldots$ **real in the paired frame**. In C's notation $S=\bigwedge^2 g[1]$, $Sg=g'$, and for a map $A$ from two-forms the lift is
$$
 (\mathcal L A)P=2\left((g-g')Ag-\sum_{k\ge2}(Sv_k)Av_k\right).
$$
For the error $E=M-cW-b_*W\Pi_g$ of C, (5), the columns $(Ev_k)_{k\ge2}$ are orthogonal as a group to $(Wv_k)_{k\ge2}$. Indeed $\operatorname{Tr}(W^*M)=T$, $\langle Wg,Mg\rangle=x$ and $T-x-c(N-d)=0$. In testing these columns against $(\iota_{Sv_k}Q)_{k\ge2}$, project the latter group off $(Wv_k)_{k\ge2}$. Its squared norm before projection is at most $\binom{p+4}2 e^2$ by C. The squared norm removed is
$$
 \frac{\left|\sum_{k\ge2}\langle\iota_{Sv_k}Q,Wv_k\rangle\right|^2}{N-d}
 =\frac{|(2+\gamma)\sqrt D+\Phi(h)|^2}{N-d}.
$$
In fact $\sum_{k\ge2}(Sv_k)v_k=-2P-g'g$, by taking $A=W$ in the lift identity and using $\mathcal L W=6W_4$. This calculation allows complex $X_i$ and complex $\Phi(h)$.

With $d_-\le d$ as in E, a lower bound on the removed quantity is
$$
 B(q)=\frac{4d_-}{N-d_-}\big(H_*-q^2-\Omega H_*\big).
$$
Indeed the numerator is at least $(2\sqrt D-\Omega\sqrt d\,q)_+^2$, which is at least $4D-4\Omega d H_*$ by $q\sqrt{H_*-q^2}\le H_*$. If this last expression is negative, $B(q)\le0$ suffices. The first column still uses $Eg\perp Wg$ as in C. Cauchy over all columns now gives
$$
 |\langle Q,(\mathcal L E)P\rangle|
 \le2\sqrt{(j_*q+\Omega\sqrt{H_*})^2+\tbinom{p+4}2 e^2-B(q)}\,\|E\|_{\rm HS}.
$$

# Bounds for the square test

Use the weighted comparison in E with weights $(1,1,5)$ and $\lambda=34/100$. In C, (6), replace $D_*(q)$ by
$$
 D_{\rm new}(q)=2j_*+\frac{4\tau^2}{\lambda}
 \left((j_*q+\Omega\sqrt{H_*})^2+\tbinom{p+4}2e^2-B(q)\right),
$$
and replace $2\tau b_*\Omega\sqrt{H_*dD}$ by $2\tau b_*\Omega q\sqrt{dD}$. These substitutions follow from the two lift bounds before applying Cauchy to the errors in C. Use the tighter $x_-$ and the factor $N/(N-d_-)$ on the last tangent as in E, row 22. Since $b_*\le x_+/d_--c_-$, the new error can be absorbed in the univariate loss. More precisely, set $E_0=0$ in C, (8), and use as $M_*$ an upper bound over $0\le q\le\sqrt{H_*}$ on
$$
 (H_*-q^2)r^2 D_{\rm new}(q)-2r q^2 C_0
 +4r\tau\Omega (x_+/d_- - c_-)\sqrt{H_*}\,q .
$$
Here $r$ is the positive multiplier of C, (6). The last summand times $d$ dominates the new error after multiplication by $2r$. The remaining affine minimization is unchanged, including all twelve products of simplex vertices.

The direct computation rounds radicals up on the $10^{-8}$ grid and takes 6,200 pieces of $[0,3.1]$. Use the positive part of $H_*-q^2$ and the negative term at the left endpoint, the linear term and the increasing $D_{\rm new}$ at the right. Its constant term is checked positive. The other computation rounds radicals up on a binary grid, majorizes the quartic by Bernstein coefficients on 192 pieces and minimizes the affine form by its coefficients. Only $q\le\sqrt{H_*}$ needs the radical comparison. A third calculation isolates the unique positive critical point of the loss.

# Finite comparison and conclusion

Use the tables in **midparams70.py**, with the conventions and units of E, row 22. The overlap bound is $0.392$, the spectral loss is $0.597$ and the global threshold is $1.17$. For the mean eigenvalue $\xi$, the prefix tests of C give
$$
 \xi<H=835/105-0.597=154463/21000 .
$$
Use all outside pair counts from 0 to 19. The four norming trees at 1 through 4 have targets $245.21,240.68,230.86,219.06$, respectively. The other counts use the basic comparison. In both kinds of comparison the two equal slots can share the paired charge at outside degree two exactly as in C, row 12, because their outside coefficients coincide. The squared coefficient is counted once for each position. No other charge sharing is introduced.

The following closed intervals start at zero and then at the preceding upper end. The last column bounds $\sum_i (1,1,5)_i L_i^*/f$ from below on that interval using its left endpoint in the square test. All decimals are exact.
$$
\begin{array}{r|r|r}
 H'&x&\text{lower bound}\\\hline
6.817&1.68&-\\
7.095&1.42&20.127\\
7.220&1.30&24.796\\
7.288&1.23&27.357\\
7.328&1.19&28.885\\
7.352&1.17&29.832\\
H&1.17&30.417
\end{array}
$$

Read the single group of **middle70.json.gz** in the order of E. The first five records prove the three purity caps and the two mean caps in **params**. The last seven are in interval order. The common third-order test uses the global parameters throughout, while the last two mean bounds use $H',x$. After the mixed transfer and rectangular projection rows, insert the weighted square comparison minus the tabulated lower bound on each of the final six intervals. As in E, the first five equations have free prices. Every other scalar price is positive and every matrix price positive definite. The checks below give zero in every coordinate of the sum, including the constant, with off-diagonal terms counted twice. This contradicts the positive price on one since all other terms are zero or nonnegative at the supposed maximum. The reduction in Section 1 completes the proof.

From the repository root with Python 3.10 or later and assertions enabled run

~~~sh
python3 -B verifymiddle70.py
python3 -B replaymiddle70.py
python3 -B checkmiddle70.py
~~~

The first two check the new row in trace and transfer coordinates. Each verifies 12 records with 10,782 entries, 3,066 blocks, 5,166 positive pivots and 1,572 cancelled coordinates. The third rejects 370 alterations. Optional independent checks are **stationmid70.py**, **sparsemid70.py**, **columnmid70.py** and **auditmiddle70.py**. Earlier certificates and commands are unchanged.
