# Checking the 44-particle noncentral cases

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally. OpenAI Codex (gpt-6.3-astra high) assisted this extension. The earlier search infrastructure also used gpt-6.3-astra xhigh.

We checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and the [42-particle input](step70.pdf). The largest entry of the sorted triple is at least 13 at 44 particles. With largest entry 13, the only new noncentral rows start with 9 or 10. We checked both trial values in all six orders using the symmetric factorial expression.

We discarded an earlier search for row 28 after the first interval failed. The replacement has three intervals and a new set of eight terminal records. We checked that row 28 alone shares the degree-two charge and that the penalties in the transfer calculation use the omitted position. The first position remains fixed in the polarization. In row 29 the previously covered set includes row 28.

Both rational calculations reproduce the 18 terminal records, with 16,418 entries, 4,716 blocks, 7,938 positive pivots and 2,414 cancelled coordinates. The six lower bounds use interval subdivision and Bernstein coefficients respectively. The auxiliary calculations check stationary points, combinatorics and nonlinear estimates. The modified-input script rejects 572 changes. The outputs reproduced byte for byte after extracting the preceding commit into a separate directory and adding only the new scripts and data.

The trace is a partial activity record using UTC file timestamps. The two remaining sorted triples (11,11,13) and (11,12,12) have no certificate here. We make no inference from numerical searches on those triples.
