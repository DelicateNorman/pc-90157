# Eight triples in 72 orbitals

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally. OpenAI Codex assisted this work using gpt-6.3-astra high and earlier search infrastructure using gpt-6.3-astra xhigh.

We read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/), the earlier through-32 update to #2431 and the 70-orbital results. We checked the issue index for both number formats and compared the scope of the asymptotic result in Reuvers, arXiv:2612.22877v1, Section II.5. We found no solution to the general question. This search does not establish priority.

For the induction up to 32 particles see full32.pdf. For the middle cut in this dimension we also reran verifyrange66.py and replayrange66.py on the preceding repository. Both reported 47,446 entries and 22,309 positive pivots over their full range.

The order of moves matters at 34 particles. We used the 32-particle input for self products up to half-degree eight. We recomputed the six caps, overlap trees and seven prefix bounds in the new dimension. At 16/18 the original common overlap bound .572 gave insufficient slack in our search. A finer tree with bound .565 allowed a spectral loss .431. We then used weights 10,11,10 and five conditional fourth-order bounds. The unequal cuts at 36 particles required two more choices of penalty. Search and parameter fitting used floating point.

The computations in checks72.txt used a fresh extraction of commit 7400f673f903a58259d8689ebbba68f9fb4bdc2c plus only the new tables, compressed data and scripts. The first derivation uses reduction traces, the second uses transfer coordinates. They agree on the counts at every terminal. The separate stationary-point calculation checks the loss maxima and moment bounds by another rational subdivision. Tests include the paired endpoint, ordered moves on disjoint determinants, sparse complementary forms, corrupted prices, wrong caps and interval tests. The two comparison tables in the paper were checked against the data.

The 18/18 split is excluded. In particular some apparently favorable numerical results for that split failed exact reconstruction. No record for it enters this proof.
