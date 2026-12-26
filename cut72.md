---
title: "Even cuts of 34 fermions and unequal even cuts of 36 fermions in 72 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The result

Use complex exterior powers, with increasing determinants orthonormal, and let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ use ordinary exterior products and the inner product linear in its second slot. Put $R_h(Z)=Z[h]Z[h]^*$. For a unit $2n$-form its trace is $\binom{2n}h$.

**Theorem.** In $\mathbb C^{72}$, for $1\le k<n\le 18$ except $(n,k)=(18,9)$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2k}(Z))=
 \binom nk\binom{36-n+k}k\bigg/\binom{36}k.
$$
In particular the answer at $16/18$ is $3206775/1798$. For all cuts given by the eight triples below in any order the maximizers are precisely normalized powers of $\omega=\sum_{i=1}^{36} e_{2i-1}e_{2i}$ up to phase and orbital unitaries. No restriction on the competitors is used.

This is a partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/). We leave the $18/18$ cut at 36 fermions unresolved. We use the dimension-dependent identities in our earlier proofs, with new spectral bounds and rational certificates. The references below are part of the proof.

# Induction and comparisons used

For a permutation $(a,b,c)$ of $j=(k,n-k,36-n)$ write $F$ for the maximum squared absolute volume coefficient of a product of three unit forms of degrees $2a,2b,2c$. By norming and signed conjugate complementation this equals the desired maximum at $2a/2b$ on $2(a+b)$ particles. A maximizing state extends to a maximizing triple. Counting the terms in three pairing powers gives the lower bound
$$
 f(j)=\frac{\prod_i(36-j_i)!}{36!\prod_i j_i!}.
$$

Sort $j$ increasingly, starting indices at zero. Use the corollary of [F] through $j_0+j_1=16$. In particular the inputs at 32 particles in this dimension are [U] for unequal cuts and [T] for the middle one. For $j_0\le4$ use the short-cut results cited in [C, Induction on three degrees]. In increasing order of $(j_0+j_1,j_0)$ the new cases and constants are as follows. Decimals denote rationals.
$$
\begin{array}{c|c|c|ccc|r}
 i&j&f&P&b_0&x_0&\#\\\hline
0&(5,12,19)&2093/3&.680&.331&1.63&1\\
1&(6,11,19)&104650/93&.600&.390&1.58&6\\
2&(7,10,19)&427570/279&.585&.416&1.53&8\\
3&(8,9,19)&3206775/1798&.565&.431&1.51&11\\
4&(5,13,18)&3059/4&.665&.374&1.56&1\\
5&(6,12,18)&39767/31&.585&.433&1.50&6\\
6&(7,11,18)&56810/31&.530&.466&1.44&7\\
7&(8,10,18)&4061915/1798&.527&.469&1.39&9
\end{array}
$$
Indeed after excluding the shorter cuts the first index ranges from five to eight at either particle count. Suppose that at some row there is a nonpaired maximizing triple, including the possibility of a tie. If any factor is paired, the paired-slot singular values in [C] force the others onto their paired lines in the same frame. Thus no factor is paired. Use positive volume and the norming equations of [C]. All three positions have distinct degrees.

For each move of $q=1,2,3$ pairs from position $s$ to $t$ admit the sorted destination $u$ exactly when $(u_2,-u_0)\ge(j_2,-j_0)$ lexicographically. This gives permutations and earlier cases only. Use the removal inequality of [C] with ratio
$$
 \frac{f(u)}{f(j)}
 =\frac{\binom{j_s}q\binom{36-j_s+q}q}
 {\binom{j_t+q}q\binom{36-j_t}q}.
$$
For a permutation the two actual maxima coincide. In the other cases induction and $F\ge f$ suffice. Use the self-product test through $j_i=8$ from the first row onward, by [F]. The auxiliary multiplication bounds for orders four and six have a slot two or three, covered by the same short-cut inputs as in [C].

# Dimension and spectral estimates

Use [C, The spectrum of the mean] for the mean $B=\sum_i R_2(X_i)/3$ of the three factors, with $p_i=2j_i$. The overlap bound $P$ and caps are certified afresh for each row. In **cut72.json.gz** the groups in table order have the format of [C], namely the scaled overlap data, overlap tree, prefix data, six rational matrix caps and terminal records. The constants in **cutparams72.py** are integers or tuples and lists of integers. Here
$$
 H=\sum_i j_i(37-j_i)/108-b_0,\qquad
 \tau=1-\frac2{37-j_0},\qquad
 G(t)=\frac{1/3+\tau t}{1/2-t+(3/2+3\tau)t^2}.
$$
The occupation argument uses at most $37-j_0$ eligible pairs. Use the basic prefix bounds at $d=0,5,6$ outside pairs and the norming trees at $d=1,2,3,4$ in every row. The active size is $36-d$, with both the particle and vacancy cutoffs of [C]. The tree targets are **prefix72** divided by 100. The paired charges are separate at each position. The least concave majorant and orbital comparisons of [C] then give
$$
 \xi=\lambda_{\max}(B)<H,\qquad \sum_i(y_i-x)_+\le H'-x
$$
for eigenvalues $y_i$ of $B$ whenever $\xi\le H'$ on a listed branch. Use $(H,x_0)$ globally.

We specify the dimensional dependence of the remaining identities to distinguish it from the fixed numerical comparison parameters. Use $m=36$, $2m=72$ in [C]. The following checks give the substitutions directly.

* For self traces of the last position put $p'=\min(p_2,72-p_2)$. The two-copy rotation in [C, Exact comparisons and induction] gives the binomial transform with upper argument $72-2p'$ on the shorter self traces. Thus the argument is four in rows 0 through 3 and zero in the other rows. Mixed traces use the original degrees.
* The canonical pair bounds use $j_*=35/36$, $\Omega^2=e(e-1/36)$, $e=G(l)$, and the occupied weight range $[2-(72-p)e,pe]$ on degree $p$. The two-body bound at degree $p+4$ is $H_*=(p/2+2)(35-p/2)/36\le342/36<3.1^2$. The excesses in the second simplex of [C, (3)] sum to $72e-2$.
* In [C, (9)] take $h=.11$, $L=71h^2+(\max p_i-1)(1/3-2h)/3$ since the sum of the one-body matrices of a full two-form basis is $71I$. Subtract $(2/36)\sum v_i^2$ in $J$. With $K$ and the affine bound as in **params**, both the interval test and the cleared polynomial test of [C] certify (9).
* The contraction counts $2m-4$ and $2m-3$ in [C, (10)–(13)] are 68 and 69. Thus $\ell_i=68-p_i$, $\alpha_i=1-(p_i-2)/68$, $\nu_i=1-(p_i-1)(p_i-2)/(68\cdot69)$ and $\nu_i/\alpha_i=(67+p_i)/69$. The crossing partial trace of $TT^*$ counts 70 disjoint single extensions, and the scalar subtraction uses $I/36$. Keep the centering $p_i-20$ since the centered one-body matrices sum to zero. The final variance cost is $V_*\Delta/(4\cdot69^2 q)$.
* For odd degrees 11 through 39 retain the shifts of [C, Contraction costs], taking the trace subtraction $(n')^2/72$. Maximizing over all odd string indices still gives an upper bound when some strings are absent. At degree 39 it gives $507169/48$. Both calculations check these bounds against the mixed caps before (13) is used.

# Fourth-order comparisons and conclusion

For omitted slot $a$ use [C, (1)–(8)] and [S, Section 2] with the two remaining positions in increasing order. The combination with certified lower bound $b$ is
$$
 \frac1f\sum_a\gamma_a
 \left[ Z_{a,4}+\lambda_a\left(Z_{a,2}+(n'-2)k_1^2 Z_{a,1}\right)\right],
$$
where $n',k_1$ refer to those two positions. Here are the weights and penalties.
$$
\begin{array}{c|c|c|l}
 i&\gamma&\lambda&\text{estimate}\\\hline
2&(1,1,2)&(.25,.25,.25)&\text{ordinary C}\\
3&(10,11,10)&(.30,.30,.30)&\text{sharpened S}\\
6&(1,2,5)&(.40,.40,.30)&\text{sharpened S}\\
7&(1,2,5)&(.50,.50,.25)&\text{sharpened S}
\end{array}
$$
For the ordinary estimate the transfer calculation uses the permitted increased $x_-$ in [C]. For the sharpened estimates use the increased $x_-$, tangent multiplier $N_2/(N_2-d_-)$, and the subtraction
$$
 B_1(q)=\frac{4d_-}{N_2-d_-}(H_*-q^2-\Omega H_*/2)
$$
of [S] in the loss polynomial, including its linear term in $q$ and setting $E_0=0$. The direct rational bounds use 3,100 or 12,400 intervals in the ordinary or sharpened case, respectively. The second method uses Bernstein coefficients on 32 or 192 intervals. Use the last nine floor parameters divided by $10^4$ as the three groups of tangent data in [S].

The following are consecutive closed intervals starting at zero. A star denotes $H$. The preceding upper endpoint gives the lower endpoint $l$ for each floor. For all other rows take the single interval through $H$ with $x=x_0$ and no floor.
$$
\begin{array}{r|r|r|r}
 i&H'&x&b\\\hline
2&7.12&1.61&-\\
 &7.19&1.54&19.6\\
 &*&1.53&20.8\\\hline
3&6.944&1.78&-\\
 &7.098&1.63&167.503\\
 &7.161&1.57&186.448\\
 &7.192&1.54&194.795\\
 &7.208&1.52&199.036\\
 &*&1.51&201.259\\\hline
6&7.170&1.56&-\\
 &*&1.44&33.270\\\hline
7&7.021&1.70&-\\
 &7.248&1.48&30.138\\
 &7.323&1.41&34.911\\
 &*&1.39&36.622
\end{array}
$$

Use the comparison order of [C, Exact comparisons and induction]. In rows 0 and 4 omit the case row. In all other rows first certify the three purity caps and $V_*,R_*$ in that order, using the global spectral bounds and no floor. In each preliminary test add the quantity minus its proposed cap as the case row. In the remaining records use (13) as the case row with the global moment estimate, and the indicated local spectral bounds and floor. Every encoded price vector is read by multiplying entries outside its index list by its denominator. The first five equations have free prices. All remaining prices are positive or positive definite, using lower triangles for matrix coefficients. Exact cancellation, including the constant, is impossible at a feasible point since the price on one is strictly positive. This excludes every nonpaired maximum at each step, proving the theorem.

With assertions enabled run from the repository root

~~~sh
python3 -B verifycut72.py
python3 -B replaycut72.py
python3 -B checkcut72.py
~~~

The two coordinate systems check 49 records, with 41,452 entries, 11,487 blocks, 19,624 positive pivots and 5,882 cancelled coordinates. The controls reject 1,648 changes. Additional checks in **stationary72.py** and **sparse72.py** test the scalar comparisons, complementary traces, moves and prefixes.

# Proof inputs

All files below are in the same repository. We use their derivations with the dimensional changes above.

* [F] **full32.pdf**, corollary through 32 particles, including [U] **joint68.pdf**, corollary, and [T] **range66.pdf**, theorem at $m=36$. See the [through-32 update](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431#issuecomment-7868069450).
* [C] **cut70.pdf** (submission 9375), with its references, in particular **all66.pdf**, **wmean66.pdf**, **end66.pdf** and the six- and eight-particle results **spectrum.pdf**, **band8.pdf**.
* [S] **step70.pdf** (submission 9510), Section 2, with **extend70.pdf** and **middle70.pdf** for the two projection estimates.
