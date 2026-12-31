# Six more sharp Yang pairing triples in 72 orbitals

[Proof](more72.pdf) · [Source](more72.md) · [Inputs](../cut72.pdf) · [Work log](log.md) · [Dated activity](activity.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

For [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) we give six additional cases and the equality conditions. The triples of half-degrees can be permuted, for a total of 33 ordered cuts. These complete all 10- and 12-particle reductions of even particle numbers in this dimension and add a 14-particle case. The two remaining splits at 38 fermions are 16/22 and 18/20.

| Half-degrees | One split | Sharp value |
| --- | --- | --- |
| (5,14,17) | 10/28 | 3249/4 |
| (6,13,17) | 12/26 | 174363/124 |
| (7,12,17) | 14/24 | 323817/155 |
| (5,15,16) | 10/30 | 18411/22 |
| (6,14,16) | 12/28 | 92055/62 |
| (6,15,15) | 12/30 | 515508/341 |

## Verification

Keep the parent directory in place. Run from this directory in Python 3.10 or later with gmpy2 and assertions enabled. The calculations need no solver, network or external data. They use exact arithmetic. Decimals in the output serve as diagnostics.

~~~sh
python3 -B tables.py
python3 -B check-fast.py
python3 -B stationary.py
python3 -B checks.py 38
python3 -B checks.py 42
python3 -B controls38.py 38 42
~~~

* [Table checks](tables.txt) cover the six values, the integer archive fields, the contraction costs, and alterations of the parameters. The null tokens in the overlap trees are permitted branch markers.
* [Matrix checks](fast.txt) compare direct polarization with the accelerated second-batch formula on one representative leaf for each of the 90 row and level combinations. Singular examples test pivot rejection.
* [Stationary points](stationary.txt) give a third check of the two fourth-order comparisons.
* [First batch](batch38.txt) and [second batch](batch42.txt) verify all records in two coordinate systems and check the spectral estimates. Run both batches because later rows depend on the earlier rows.
* [Negative controls](controls.txt) test trial values, permutation factors and directed moves and check that bad branches, prices and bounds fail.

Each archive is a gzip-compressed JSON list of three rows. A row contains metadata, overlap parameters, an overlap tree, prefix data, paired rational caps and price records. The metadata consists in order of the half-degrees, thresholds, tree targets, overlap parameters in the table scale, optional moment parameters, record sizes, intervals, floor data and ceilings. **checks.py** assigns them to slots 4–6 of the parent tables. See [the earlier proof](../cut72.md) for the matrix and tree conventions. The algebraic lemmas in the proof and references are mathematical inputs to these programs. This is a partial result with no official checker.
