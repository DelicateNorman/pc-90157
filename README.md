# Sharp four-body reduction for eight fermions in twelve orbitals

Partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

In the notation of the question, $(m,n,k)=(6,4,2)$. The exact maximum eigenvalue is $12/5$ with trace 70, or $6/175$ at trace one. We also classify all pure-state maximizers up to unitary basis change and phase. The comparison is over all complex states. Other parameters remain open here.

[Proof PDF](proof.pdf) · [Source and references](proof.md) · [Work log](log.md) · [Check outputs](checks.txt) · [Research operations](trace/actions.jsonl)

The central observation is that at a diagonal maximizing four-form, multiplying by an adapted two-form gives a six-form. Complementary pairing in that middle degree and a creation/removal identity give both the sharp bound and the equality condition. The last classification step treats nondiagonal triples as well.

No official checker. The proof is analytic. Optional diagnostics in CPython 3.12.3, standard library only, assertions enabled:

    python3 -B integer.py
    python3 -B blocks.py

The first uses Gaussian integer pairs and the second builds the full flattening by a separate sorting convention. They do not take the place of an upper-bound proof for arbitrary inputs.

Text and data CC BY 4.0; code Apache-2.0. Assisted by OpenAI Codex (gpt-6.3-astra xhigh).
