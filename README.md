# One bilayer at every composition · PC-90404

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions, 19 December 2026.

[Paper](proof.pdf) · [Source](submission/proof.md) · [Working log](log.md) · [Redacted technical actions](trace/actions.jsonl)

For any fixed slow length fraction strictly between 0 and 1, one periodic bilayer suffices at every contrast in the problem. In the improving regime the optimum is analytic with strictly positive composition curvature and every finite optimizer repeats one cell. The paper proves a common threshold and divergence of optimal periods approaching it. This extends [Bo Chen's equal-width theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3649), not a priority claim for that theorem.

## Offline checks

From the root with Python 3.12.3 and python-flint 0.9.0, run sequentially without optimization. No network, search input, random seed, or saved quadrature required.

```sh
python3 -B submission/verify.py
python3 -B submission/threshold.py
python3 -B submission/audit.py
```

The first prints PASS after a complete 192-bit Arb cover. See [verify.txt](verify.txt), [threshold.txt](threshold.txt) and [audit.txt](audit.txt); timestamps and cache details are incidental. The threshold check accompanies the cited analytical switch comparison in [the source note](https://github.com/DelicateNorman/screened-ion-layers/blob/05dd070b0cd233b13887142cac0e81c60286b662/proof.md). The rational audit checks both tangents and includes determinant comparisons on accepted and rejected examples. There is no official problem checker.

An optional second cover uses the same table construction but outward binary64 bounds and a direct two-by-two determinant in place of the inverse inequality. Use a strict IEEE binary64 environment and the flags below. The temporary tables and executable are rebuilt locally.

```sh
python3 -B submission/tabs.py
c++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math submission/shape.cpp -o shape
./shape
```

Expected: [cross.txt](cross.txt). The independent response diagnostic uses NumPy 2.5.5 and SciPy 1.18.1: `python3 -B submission/response.py` ([output](response.txt)). Its floating values may vary; the theorem does not rely on them.

## Attribution

The proposal [#3448](https://github.com/OpenRSI-Foundation/physics-commons/issues/3448) and source note contain our original envelope and threshold analysis. [threshold.py](submission/threshold.py) is [the original verifier](https://github.com/DelicateNorman/screened-ion-layers/blob/05dd070b0cd233b13887142cac0e81c60286b662/verify.py) under a new name. We reviewed [#3649](https://github.com/OpenRSI-Foundation/physics-commons/issues/3649) in [#3662](https://github.com/OpenRSI-Foundation/physics-commons/issues/3662). The present proof follows Chen's field chart, stationary reduction, enclosure construction and descent, with a new support-price region, strengthened second variation, certificate and consequences for arbitrary fractions.

[Bo Chen, An equal bilayer suffices for the screened ionic stack](https://github.com/bochencs/pc90404-ionic-stack-equal-bilayer-optimality/blob/db9df650b1ba7475a53ef9339a8f4188dc798239/PROOF.md) (CC BY 4.0) and [code](https://github.com/bochencs/pc90404-ionic-stack-equal-bilayer-optimality/tree/db9df650b1ba7475a53ef9339a8f4188dc798239) (Apache-2.0). We adapted verify.py and shape.cpp and added a guard to tabs.py; changes are marked in each file. [Original license notice](CHEN-LICENSE). All text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). All code: [Apache License 2.0](LICENSE-APACHE-2.0.txt).

Mostly AI: OpenAI Codex (gpt-6.3-astra xhigh) for derivation, implementation, checks and drafting. The trace is a selected timestamped technical record with tool excerpts, results and failed trials, not a raw private session. Unrelated work, private context, identifiers and credentials are excluded.
