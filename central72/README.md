# The missing 18/18 split in 72 orbitals

[Proof](central72.pdf) · [Source](central72.md) · [Work log](log.md) · [Selected dated activity](activity.jsonl) · [Previous induction](../cut72.pdf)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

For [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) we obtain the exact value 60928725/25172 for the 18-particle reduction of a unit 36-form on 72 complex orbitals. The paired states are precisely the maximizers up to unitary changes of orbitals and phase. Complementation gives the same result at 18/36 and 36/18 for 54 fermions. The proof depends on the preceding induction in the parent directory, particularly [#9673](https://github.com/OpenRSI-Foundation/physics-commons/issues/9673).

## Verification

Keep the parent directory available. Use Python 3.10 or later with gmpy2 (tested with 2.3.2), with assertions enabled. From this directory run

~~~sh
python3 -B tight.py
python3 -B tight_replay.py
python3 -B bridge.py
python3 -B recompute.py
python3 -B controls.py
~~~

No optimization or external data download is needed. All comparisons are rational. The programs check the finite inequalities in the proof. They assume the mathematical lemmas in the paper and its references.

* [Scalar output](scalar.txt) covers both spectral thresholds and both affine moment estimates. The first calculation uses Bernstein coefficients. The second uses intervals with adaptive bisection.
* The third command includes [prefix.py](prefix.py) and [records.py](records.py). [Prefix output](prefix.txt) gives the overlap counts, operator caps and the sums of powers in the two independent prefix methods. On each line the last two entries give the sum of squares and fourth powers. The test at 6.5 uses only the fourth power. The norming trees in deep8 replace entries 1 through 4 of the simple prefix file.
* [Record output](records.txt) uses v for [trace](direct.py) and u for [transfer](transfer.py) coordinates. The two constructions specialize the previous dimension-72 checkers to equal slots and higher orders. The first four records in base certify the preliminary caps. The [last record](trialend.json) is a cancellation identity. Its three exceptional rows require the separate combined estimate in the paper. The parameters in [tables.py](tables.py) define those rows. Unused fields preserve the layout of the earlier tables.
* [Branch output](branch.txt) starts with the same five records and then shows the direct comparisons. Each interval has two triples giving lower bound, required threshold and difference, first for the small-purity branch. [Independent output](independent.txt) recomputes the comparison from the integer data with Bernstein subdivision and a slightly tighter moment envelope. The strict conclusions agree.
* [Controls](controls.txt) include deliberate cancellation failures, reported as nonzero coefficients before the expected rejection. All 31 alterations and false comparisons must be rejected, in addition to the six scalar controls. The first digits printed for sets of failing coordinates may depend on the Python version.

These scripts are specific to this theorem. The general finite pairing problem remains open.
