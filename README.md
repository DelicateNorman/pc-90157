# Yang pairing for two four-forms and for three six-forms, including all cuts through sixteen orbitals

Partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) · [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

Together with the known two-particle theorem these results cover **all the cases of the problem through sixteen orbitals**. Indeed if all three half-degrees are at least two and their sum is at most eight, then up to permutation either two of them are two, or they are $(2,3,3)$.

* [Eighteen orbitals PDF](balanced.pdf) · [Source](balanced.md). For half-degrees $(3,3,3)$ the sharp squared product norm of two six-forms is $100/21$, giving the six-of-twelve eigenvalue at trace 924. Two estimates on the purity of the two-particle reduction of a six-form meet at $13/2$. This does not cover $(2,3,4)$.
* [Sixteen orbitals PDF](six.pdf) · [Source](six.md). In sixteen orbitals the sharp squared product norm for degrees $(4,6)$ and $(6,6)$ is $25/7$. The proof uses a phase-averaged variation and the four-form result below. These cuts have reduction traces 210 and 924 respectively. The equality cases are included.

For every $m\ge5$ and arbitrary complex unit four-forms $X,Y$ on $2m$ orbitals, the sharp bound is

$$
 \|X\wedge Y\|^2\le \frac{6(m-2)(m-3)}{m(m-1)}.
$$

Equality requires normalized squares of the same equal-weight pairing form, up to phases. The right side is the exact maximum of the largest eigenvalue of the four-particle density matrix of eight fermions at trace 70 (divide by 70 at trace one). We also classify its maximizing pure states. This covers $(n,k)=(4,2)$ and permutations of the three half-degrees $(2,2,m-4)$; the general conjecture is not proved here.

* [Main paper PDF](extension.pdf) · [Source](extension.md). For $m\ge7$ we use a test against the square of a two-form at a maximum, then bound a third moment using the first three moments starting at order zero. The known endpoint $m=5$ is included with a direct proof.
* [Twelve orbitals PDF](proof.pdf) · [Source](proof.md). For $m=6$ the exact answer is $12/5$ with trace 70, or $6/175$ with trace one. The argument uses complementary pairing in the middle degree. This paper is unchanged from the [initial submission](https://github.com/DelicateNorman/pc-90157/tree/be149724e1907e8b998eed0d8aa2fff5e2ee00cc).

[Work log](log.md) · [Check outputs](checks.txt) · [Selected research operations and tool excerpts](trace/actions.jsonl)

There is no official checker. The proofs are analytic. Optional diagnostics, run in this directory with assertions enabled (CPython 3.12.3, standard library except for SymPy 1.14.0 in the last command):

    python3 -B integer.py
    python3 -B blocks.py
    python3 -B split.py
    python3 -B six.py
    python3 -B balanced.py
    python3 -B algebra.py

The first two check the twelve-orbital identities and independently reconstruct the reduction. The third tests the full polarized split identity on 8 and 14 orbitals, a nonuniform square test, and the paired reduction on 10, 12, 14, 16, 20 and 32 orbitals. It uses Gaussian integer operations from integer.py. The last checks symbolic identities in the bound and endpoint. These scripts do not certify general optimality.

The fourth script, six.py, checks the mixed reductions, the phase average by interpolation, the transferred columns and the entire six-subset graph. The first three scripts and algebra.py are unchanged from the [two-four-form version](https://github.com/DelicateNorman/pc-90157/tree/f71ea66ff5994587cbe6e4849073a4f0ed043b35).

The fifth script, balanced.py, checks the summed identities on three inputs with uniform one-orbital occupations and verifies the equality spectrum on the phased paired input. The [sixteen-orbital version](https://github.com/DelicateNorman/pc-90157/tree/c096154bc9f8488129c6a3498a6ce2220d44076c) has the same companion papers and their checks.

Text and data CC BY 4.0; code Apache-2.0. Assisted by OpenAI Codex (gpt-6.3-astra xhigh).
