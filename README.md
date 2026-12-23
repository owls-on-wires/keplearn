<p align="center">
  <img src=".github/logo-256.gif" width="128" height="128" alt="Keplearn's logo: a moon orbiting a planet">
</p>

<h1 align="center">Keplearn</h1>

<p align="center"><b>Symbolic regression in seconds.</b></p>

<p align="center">
  <a href="https://github.com/owls-on-wires/keplearn/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/owls-on-wires/keplearn/ci.yml?branch=main&style=flat-square&label=ci" alt="CI"></a>
  <a href="https://github.com/owls-on-wires/keplearn/releases/latest"><img src="https://img.shields.io/github/v/release/owls-on-wires/keplearn?style=flat-square&color=2ea44f" alt="Latest release"></a>
  <a href="#download"><img src="https://img.shields.io/badge/Rust-static_binary-dea584?style=flat-square&logo=rust&logoColor=white" alt="Written in Rust, ships as a static binary"></a>
  <a href="https://github.com/cavalab/srbench/pull/223"><img src="https://img.shields.io/badge/SRBench-method-2ea44f?style=flat-square" alt="An SRBench method"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue?style=flat-square" alt="MIT"></a>
</p>

<p align="center">
  <a href="#download">Download</a> ·
  <a href="#usage">Usage</a> ·
  <a href="#benchmarks">Benchmarks</a> ·
  <a href="#index">Index</a> ·
  <a href="CHANGELOG.md">Changelog</a>
</p>

---

Keplearn is named after Johannes Kepler, who deduced his laws of planetary motion by studying tables of astronomical observations taken by Tycho Brahe. That is what this program attempts to do: given columns of measurements, find the compact law that relates them.

```text
    m1   |  m2   |  r   | force
   ------+-------+------+-------
    1.0  |  2.0  | 1.0  |  2.00
    2.0  |  2.0  | 2.0  |  1.00        ┌──────────┐
    1.5  |  3.0  | 3.0  |  0.50  ──►   │ keplearn │ ──►   force = m1 * m2 / r**2
    2.5  |  1.0  | 0.5  | 10.00        └──────────┘
    3.0  |  4.0  | 2.0  |  3.00
```

| | |
|---|---|
| **Clean laws** | Products of powers with at most one exponential or group. Constants snap to simple values and to `pi`, `e` or an SI constant when the data cannot tell the difference. |
| **Two verdicts** | `law` or `no law found`, with the reason. Every answer says how closely it fits and whether the misses are within the cells' written precision. |
| **Real data** | Noisy, rounded, spanning decades, or small: a law with one constant from 6 rows. |
| **Fast** | A clean law is often found in well under a second. The search stops at `--timeout` and `--max-memory` and writes what it found. |
| **Benchmarked** | An [SRBench](https://github.com/cavalab/srbench) method. v0.1.0 recovered 64.7% of the Feynman suite symbolically, against AIFeynman's 55.8%. |
| **Ships whole** | One static binary for macOS, Windows and Linux. The archive carries the reference, the changelog and the example tables with their known laws. |
| **Built for agents** | One JSON object per call with a fixed schema (`keplearn.result.v3`) and a `verdict` field, the same bytes for the same input unless the time budget runs out. Every flag, output field and exit status is documented in `--help` and [docs/reference.md](docs/reference.md). |
| **Built for humans** | `--format summary` prints the law in the table's own column names with its fit and the next best. Laws are printed in readable form: `a**(3/2)`, not `exp(1.4998*log(a))`. |

## Download

[![macOS](https://img.shields.io/badge/macOS-universal-2ea44f?style=for-the-badge&logo=apple&logoColor=white)](https://github.com/owls-on-wires/keplearn/releases/latest/download/keplearn-macos-universal.tar.gz)
[![Windows](https://img.shields.io/badge/Windows-x86__64-2ea44f?style=for-the-badge&logoColor=white)](https://github.com/owls-on-wires/keplearn/releases/latest/download/keplearn-windows-x86_64.zip)
[![Linux](https://img.shields.io/badge/Linux-x86__64-2ea44f?style=for-the-badge&logo=linux&logoColor=white)](https://github.com/owls-on-wires/keplearn/releases/latest/download/keplearn-linux-x86_64.tar.gz)

Each download is an archive holding one folder with the `keplearn` binary,
this README, the CHANGELOG, the LICENSE, the
[documentation](docs/reference.md) and the [example tables](examples).

**macOS** (universal: Apple Silicon and Intel)

```sh
curl -L -O https://github.com/owls-on-wires/keplearn/releases/latest/download/keplearn-macos-universal.tar.gz
tar -xzf keplearn-macos-universal.tar.gz
cd keplearn-macos-universal
./keplearn --help
```

**Windows** (PowerShell)

```powershell
curl.exe -L -O https://github.com/owls-on-wires/keplearn/releases/latest/download/keplearn-windows-x86_64.zip
Expand-Archive keplearn-windows-x86_64.zip -DestinationPath .
cd keplearn-windows-x86_64
.\keplearn.exe --help
```

**Linux** (x86_64, fully static)

```sh
curl -L -O https://github.com/owls-on-wires/keplearn/releases/latest/download/keplearn-linux-x86_64.tar.gz
tar -xzf keplearn-linux-x86_64.tar.gz
cd keplearn-linux-x86_64
./keplearn --help
```

## Usage

Name the column to predict with `--target` and pipe in a TSV or CSV with a
header row. Every other numeric column is a candidate variable. The tables
below are in [`examples/`](examples).

A clean law:

```sh
$ ./keplearn --target force --format summary < examples/gravity.tsv
force = m1*m2/r**2                                law (r2 = 1.0000, 60 rows)
constants: none free
fit: largest miss 0.000379% of the target's value (where the target is 1.06791), within the precision the cells are written to
data: 60 rows, 3 columns; rounding floor 1.0e-6 of the target's variance
next best: force = 1.3*m2/r**2    no law found
```

Real measurements, the eight planets as NASA lists them to three or four
digits:

```sh
$ ./keplearn --target T_yr --format summary < examples/planets.csv
T_yr = a_AU**(3/2)                                law (r2 = 0.99999953, 8 rows)
constants: none free
fit: largest miss 0.104% of the target's value (where the target is 0.241), more than the precision the cells are written to
data: 8 rows, 1 column; rounding floor 3.6e-8 of the target's variance
next best: T_yr = 1.6*a_AU*log(a_AU) + 0.9    no law found
note: column 'planet' has no numeric values; it is dropped
```

Noise, with a constant snapped to its name:

```sh
$ ./keplearn --target P_kPa --format summary < examples/gas_1pct_noise.tsv
P_kPa = R*T_K/V_L                                 law (r2 = 0.9992, 441 rows)
constants: none free; snapped constants written by name
fit: largest miss 3.39% of the target's value (where the target is 132.01), more than the precision the cells are written to
data: 441 rows, 2 columns; rounding floor 3.1e-9 of the target's variance
next best: P_kPa = 0.000683*T_K**2 + 2651/V_L - 70    law
```

Scattered data, Hubble's 1929 galaxies:

```sh
$ ./keplearn --target velocity_kms --format summary < examples/hubble_1929.tsv
velocity_kms: no law found (24 rows, 1 column)
best fit: velocity_kms = 400*distance_Mpc (r2 = 0.6141; not confirmed)
reason: the best fit (r2 = 0.6141) does not beat a constant by enough to be a law
data: 24 rows, 1 column
next best: velocity_kms = 470*sqrt(distance_Mpc)    no law found
```

The default output is one JSON object, schema `keplearn.result.v3`:

```sh
$ ./keplearn --target force --top-k 1 --pretty < examples/gravity.tsv
{
  "schema": "keplearn.result.v3",
  "results": [
    {
      "expr": "x1*x2/x3**2",
      "model": "x1*x2/x3**2",
      "r2": 1.0000000000,
      "search_r2": 1.0000000000,
      "holdout_r2": 0.9999999999941845,
      "scale": 1,
      "offset": 0,
      "columns": [
        0,
        1,
        2
      ],
      "uses": [
        "m1",
        "m2",
        "r"
      ],
      "factor": "direct",
      "structure": "c1*x1*x2/x3**2 + b",
      "canonical": "x1*x2/x3**2",
      "verdict": "law",
      "symbolic": "x1*x2/x3**2",
      "named": "m1*m2/r**2",
      "free_constants": 0,
      "within_precision": true,
      "largest_miss": 0.0000037943926898313663,
      "largest_miss_at": 1.06791
    }
  ],
  "verdict": "law",
  "reason": null,
  "simpler_law": null,
  "stopped_by": "exact_exit",
  "validation": "leave-one-out",
  "noise_floor": 1.037230275256967e-6,
  "names": {
    "target": "force",
    "columns": [
      "m1",
      "m2",
      "r"
    ]
  },
  "rows": 60,
  "warnings": []
}
```

Useful flags:

```sh
./keplearn --target Tc --timeout 10000 < superconductors.csv   # 10 s budget (default 60 s; 0 is unbounded)
./keplearn --top-k 3 < data.tsv                                # the 3 best answers
./keplearn --target y --sample 1000 < big.tsv                  # search on more rows
./keplearn --max-memory 8192 < wide.tsv                        # 8 GiB heap limit (default 4 GiB; 0 is unbounded)
./keplearn --verbose < data.tsv                                # progress lines on stderr
./keplearn --help                                              # every flag and output field
```

## Benchmarks

Keplearn is a method in [SRBench](https://github.com/cavalab/srbench), the
standard symbolic regression benchmark, added in
[cavalab/srbench#223](https://github.com/cavalab/srbench/pull/223).

These numbers were measured on Keplearn v0.1.0, the release the SRBench
integration builds. They come from SRBench's own containerized pipeline,
graded by its sympy equivalence check, at one trial per dataset and a 60
second per-fit budget. Ground-truth symbolic solution rate by target noise:

| suite | noise 0 | 0.001 | 0.01 | 0.1 |
|---|---|---|---|---|
| Feynman (116) | 75 (64.7%) | 65 (56.0%) | 51 (44.0%) | 10 (8.6%) |
| Strogatz (14) | 6 (42.9%) | 6 (42.9%) | 3 (21.4%) | 1 (7.1%) |

The highest published Feynman symbolic rate on SRBench is AIFeynman at
55.8%, with the next group near 27%; Keplearn reaches 64.7% at a fraction of
their compute budget.

On the 138 black-box datasets, which have no closed-form ground truth, the
median test R2 is near zero (about -0.003). Keplearn targets exact analytic
laws rather than general curve fitting, and that result reflects the
trade-off.

Fit time under the same 60 second cap, one core per fit:

| suite | median | mean | max | fits under 1 s |
|---|---|---|---|---|
| Feynman, noise 0 | 1.3 s | 13.3 s | 60.7 s | 55/116 |
| Feynman, noise 0.001-0.1 | 11-14 s | 15-23 s | 60.7 s | 0/348 |
| Strogatz, all noise levels | 1.3 s | 1.5 s | 3.6 s | 8/56 |
| Black-box | 60.0 s | 39.1 s | 65.8 s | 15/138 |

Solved cases exit early. At noise 0, half the Feynman suite finishes in under
a second; under noise the exact-exit path cannot fire, so those fits run to
the cap.

## Index

Everything the repository and the release archive hold, for a reader or
an agent that needs the whole picture:

| Read | For |
|---|---|
| `keplearn --help` | every flag, every output field and every exit status; the short form of the reference |
| [docs/reference.md](docs/reference.md) | every option, every output field, how the search works, and the rules behind the verdicts: what makes a law, how constants snap, how precision is read from the cells, how the budgets are split |
| [examples/](examples) | the tables used above, each with its known law where there is one ([examples/README.md](examples/README.md)) |
| [CHANGELOG.md](CHANGELOG.md) | every release, newest first, with what changed in behaviour and the tests that hold it |
| [ISSUES.md](ISSUES.md) | what a bug report and a feature request hold, the labels, and what happens after one is filed |
| [CONTRIBUTING.md](CONTRIBUTING.md) | that pull requests are not accepted, and where a report goes instead |
| [cavalab/srbench#223](https://github.com/cavalab/srbench/pull/223) | the SRBench integration: how the benchmark calls Keplearn and grades its answers |
| [LICENSE](LICENSE) | MIT |

## Feedback

Bug reports, feature requests and questions go through
[GitHub Issues](https://github.com/owls-on-wires/keplearn/issues).
[ISSUES.md](ISSUES.md) says what a report holds (the command, its output,
the smallest table that shows it), what a feature request needs, the
labels, and what happens after one is filed. Anything else, mail to
<owls+keplearn@mnty.sh>.

## License

Keplearn is released under the MIT license.

<p align="center"><sub>Created by <a href="https://github.com/owls-on-wires">Chandler Freeman</a> · <a href="mailto:owls+keplearn@mnty.sh">owls+keplearn@mnty.sh</a></sub></p>
