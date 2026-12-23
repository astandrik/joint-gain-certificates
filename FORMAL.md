# Scope of the Lean checks

The project uses the Lean standard library. The reference toolchain is [Lean 4.33.1](formal/lean-toolchain). A separate replay uses 4.37.1. With the pinned toolchain installed, change to the extracted release root and run

```sh
python3 -IB replay.py --sdk /absolute/path/to/lean-sdk
```

The directory supplied to --sdk must contain bin/lean and bin/leanchecker. The program constructs the three modules in a fresh temporary directory and requests kernel replay of all three.

| Declaration | Scope |
| --- | --- |
| JointGain.placement | Feasibility of a chain from integer prefix constraints |
| JointGain.integerChain | Rounding for rational segment lengths with scaled weights |
| JointGain.gridUpper | A finite translated-grid inequality on an ordered path |
| JointGain.prescription | A quadratic inequality for integer lengths and the equality condition |

The public statements and axiom queries are in [Audit.lean](formal/Audit.lean). The implementation files are [Segments.lean](formal/Segments.lean) and [Compression.lean](formal/Compression.lean). The [test runner](checks/formal.py) also demands five failed mutations and rejects twenty mismatched diagnostics. The reference records in [v33](audit/v33/results.json) and [v37](audit/v37/results.json) give the input hashes and axiom lists.

These are components of the proof. The analytic reduction, attainment for continuous laws, the exact regime endpoints, the cone theorem, geometric realization of every length list and the empirical conclusions are outside the formalization.
