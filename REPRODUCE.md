# Reproducing the calculations

The default path uses Python 3.9 or later with assertions enabled and writes only under a temporary directory. Keep the source tree clean. SHA256SUMS lists the release files other than itself. Hidden Git metadata, Python bytecode caches and Finder metadata are ignored. Rebuilds of the article are handled separately.

## Core and empirical checks

```sh
python3 -IB replay.py
python3 -IB replay.py --source "$input"
```

Define input as in [DATA.md](DATA.md). The first command checks the manifest, finite examples, shifted-grid estimates, conditional regimes, exact arithmetic and the standalone interactive file. It uses reference tables and skips all calculations that need the workbook. The second command also reconstructs the eleven CSV tables from source, checks 66 short optima and 584 listed segments, verifies the 33 rational transport plans and rejects 36 deliberately corrupted certificates. The cell-by-cell and exponential checks test the mathematics on stated finite sets. Analytic arguments in the paper handle arbitrary real endpoints.

## Optional full replay

```sh
python3 -IB replay.py --source "$input" \
  --sdk "$LEAN_SDK" --lp "$LP_PYTHON" --reader "$READER_PYTHON" \
  --figures "$PLOT_PYTHON" --keep-figures "$work/plots" --html
```

Each Python parameter is the path to an interpreter. They may be the same. The full optional dependencies are listed in [requirements.txt](requirements.txt). Use an isolated environment if installing them. The full build was tested with Python 3.13.18, SciPy 1.17.1, NumPy 2.4.6 and Matplotlib 3.11.2, with a separate openpyxl 3.1.5 reader. The checker also ran with Python 3.9.6 for the standard-library path.

- `--sdk` points to a Lean installation containing bin/lean and bin/leanchecker. See [FORMAL.md](FORMAL.md).
- `--lp` and `--reader` run together with `--source`. SciPy calls HiGHS. The separate reader uses openpyxl. The solver generates candidates, and the rational verifier checks them. Different optimal plans can have the same value.
- `--figures` generates the four figures as PDF and SVG. Use `--keep-figures` with a new directory outside this checkout to retain them. File hashes can vary with fonts and rendering libraries. The coordinates are determined by the formulas and aggregate calculations.
- `--html` requires Node.js (tested with v23.4.0). It checks the numeric model for 2004 slider and omission settings as well as the segment choices and censoring scenarios. The test does not render a browser.

## Reference values

For the three equally weighted trials the lower bound with zeroed losses is 171611/15120 days and the signed value is 935153/166320 days in the broad completion model. The signed value first reaches zero at omitted fraction 19307/137214. Excluding trial 4 changes that threshold to 359/84672. A strictly negative initial value gives first nonpositive level zero, even when it is not literally a root.

In [the renewal calculation](audit/plateau.json), floor_1e10_end stores the integer part of ten billion times the right endpoint. The calculation from [sliding windows](audit/window_bounds.json) gives outward bounds in millionths. The [perturbation test](audit/compatibility.json) is an additional example. Its finite grid optimum is not an assertion of continuous optimality. The [exponential cases](audit/rigidity.json) test the uniqueness argument for one to three blocks.
