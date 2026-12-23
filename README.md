# Joint gain certificates for lifespan and mobility in worms

How much improvement in several outcomes is guaranteed when the matching between groups is unknown? This repository accompanies Anton Standrik's preprint [*Do gains in lifespan and mobility go together in worms?*](https://www.alphaxiv.org/abs/2612.worm-lifespan-mobility)

[Preprint DOI](https://doi.org/10.83249/cm76-gp39) · [PDF](https://www.alphaxiv.org/abs/2612.worm-lifespan-mobility.pdf) · [Software DOI, version 1.0.0](https://doi.org/10.5281/zenodo.25573146) · [Reproduction instructions](REPRODUCE.md)

A record stays intact. A record in the other group may be matched to it in any way compatible with the two empirical laws, including splitting statistical weight. We score a pair by its smallest coordinate gain. The primary cost caps the positive part of this gain. A separate signed calculation retains losses.

With a cap of M and a discarded fraction ρ per group, a certificate of at most N ordered segments loses at most (1−ρ)M/(N+1) in the worst case. The paper identifies exactly which normalized full values can attain this loss. The calculation in [plateau.py](checks/plateau.py) checks the endpoints against two series calculations. [Independent bounds](audit/window_bounds.py) use sliding windows without the renewal formula.

## Quick start

Run from an extracted release or a clean checkout with Python 3.9 or later.

```sh
python3 -IB replay.py
```

This verifies the software manifest and runs the mathematical examples, including the computations for the two exact regimes. To reproduce the data analysis and all eleven tables, obtain the [source workbook](DATA.md) and supply its path.

```sh
python3 -IB replay.py --source ../41467_2026_71780_MOESM4_ESM.xlsx
```

The default checks use only the standard library. No data are downloaded by the program. The [reproduction guide](REPRODUCE.md) describes optional independent linear programs, the Lean replay, plot generation and a numerical test of the [Russian-language interactive page](Explorer.html).

## Where to look

| Question | Files |
| --- | --- |
| Which prescribed lengths achieve the bound on the extremal pair? | [Order and placement](checks/prescribed.py), [results](audit/prescribed.json) |
| When is the full additive loss possible? | [Renewal calculation](checks/plateau.py), [endpoints](audit/plateau.json), [cell bounds](audit/window_bounds.json) |
| Why can unequal lengths fail even if they fit? | [Perturbed example](checks/compatibility.py), [finite examples](checks/frontier.py), [strictness checks](audit/rigidity.py) |
| How much do short certificates recover on the public example? | [Sizes](results/sizes.csv), [all segment witnesses](results/segments.csv), [reverse check](checks/reverse.py) |
| What happens if some records are censored? | [Alternative completions](results/prefix.csv), [sensitivity](results/sensitivity.csv), [omitting one record](results/influence.csv) |
| Can the thresholds be checked exactly? | [Rational plans](audit/lp/), [verifier](checks/verify_roots.py), [results](audit/root_checks.json) |
| Which claims were checked by Lean? | [Formal scope](FORMAL.md), [statements](formal/Audit.lean) |

The exploratory reanalysis concerns lifespan and duration in locomotor class A in the Zhang and Gems worm study. It conditions on the reported records and specified tolerances. The example was selected after seeing the data. A signed lower bound on the three-trial mean can mask losses in an individual trial. These calculations do not identify individual treatment effects or demonstrate an effect in humans.

## Citation and terms

Version 1.0.0 is distributed under the [MIT License](LICENSE). See the [citation file](CITATION.cff), [input attribution](DATA.md) and [AI and authorship disclosure](NOTICE.md). The article and the original source workbook are separate works.
