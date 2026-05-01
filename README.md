# Empirical subleading correction to Wolf's formula for consecutive prime gaps

Reproducibility repository for two companion papers by Sestak (2026):

- **v1** — *"An empirical subleading correction to Wolf's formula for
  consecutive prime gaps"* (`paper/v1/paper-en.pdf`, 13 pp.).
- **v2** — *Companion: out-of-sample test, coefficient stability, and the
  first ω = 3 datapoint at g ≠ 30* (`paper/v2/paper-en.pdf`, 5 pp.).

Contains the C generator, the Python analysis pipeline, 12 reproducible
Jupyter notebooks, generated figures and tables, the LaTeX sources of both
manuscripts, and the launcher infrastructure used for the *N* = 3·10¹⁴
extension run.

## Headline results

### Paper v1 (n = 140, *N* ∈ [10⁵, 10¹³], 25 values)

Under the primary filter ρ = g·C_g/ln *N* ∈ [0.05, 1.10] the residual of
Wolf's formula `W(g, N) = C_g · Li_2(N) · exp(-g·C_g/ln N)` is well
described by the two-parameter, no-intercept model M₁\*

```
R(g, N) = log( N_g_emp(N) / W(g, N) ) ≈ 0.855·√ω(g) − 0.202·log log N
```

with median hold-out-one-*N* `R²_CV = 0.92` and `ΔAIC ≈ −39` against the
reparametrised Wolf alternative M₂. A five-parameter joint model M₃
(reparametrised Wolf + linear residual) fits better still
(`ΔAIC = −110.8` vs M₁\*); M₁\* is kept as the minimally parametrised
descriptor, not the best fit. Under the primary filter ω(g) ∈ {1, 2}, so
√ω, log ω, ω, ω−1, √(ω−1) are statistically indistinguishable.

### Paper v2 (n = 169, *N* ∈ [10⁵, 3·10¹⁴], 28 values)

The B-run (completed 2026-05-01, 24 h 40 min single-thread) extended the
dataset to *N* = 3·10¹⁴, adding 29 new (g, N) primary-filter points in
three previously unseen *N* values.

- **Out-of-sample R² = 0.986** for M₁\* trained on *N* ≤ 10¹³ and tested
  on the 29 disjoint points (3·10¹³, 10¹⁴, 3·10¹⁴).
- Refit coefficients on the full n = 169: **(a, b) = (0.836, −0.195)** —
  inside the bootstrap 95 % CI from v1 (0.855, −0.202).
- Intercept still not justified (LR p = 0.18); dropping log C_g costs
  `ΔAIC = 52.6`; M₃ vs M₁\* `ΔAIC = −127.4`, Vuong z = 8.78.
- First ω = 3 datapoint at **g ≠ 30**: g = 42 at *N* = 3·10¹⁴
  (ρ_42 = 3.99, *N*_42 = 267 266 372 230) — second g entering the ω = 3
  stratum (g = 30 ω = 3 was already present in v1's relaxed filter).

## Repository layout

```
.
├── README.md                   ← this file
├── LICENSE                     ← MIT
├── zoznam.txt                  ← whitelist of files for the public repo
├── .gitignore
├── requirements.txt            ← pinned Python dependencies
│
├── app-c/                      ← C generator (primesieve-based)
│   ├── main-csv.c              data + histogram producer
│   ├── main-autocorr.c         streaming lag-k autocorrelation
│   ├── main.c                  minimal demo
│   ├── Makefile
│   └── README.md
│
├── app-python/                 ← descriptive analysis (upstream)
│   ├── analyze_gaps.py         histograms, Hardy-Littlewood, Wolf, χ²
│   ├── analyze_sequence.py     champions, GPY ratio, autocorrelation
│   └── README.md
│
├── 01..12_*.ipynb              ← 12 reproducible notebooks (paper layer)
│   ├── 01_validate_histogram      C-sieve vs numpy at N = 10⁸
│   ├── 02_validate_theory         independent C_g, Li_2, pair counts
│   ├── 03_validate_sequence       champions, GPY, autocorrelation
│   ├── 04_fixed_theory            corrected C_g, χ² recompute
│   ├── 05_ml_bug_impact           bug impact on residual model
│   ├── 06_bootstrap_ci            B = 1000 bootstrap on audit range
│   ├── 07_extended_to_1e12        extension to N = 10¹²
│   ├── 08_missing_figures         remaining paper figures
│   ├── 09_rev01_alt_forms         alternative ω-features + LR test on c
│   ├── 10_rev01_robustness        filter / weight / block-bootstrap scan
│   ├── 11_rev01_m1_vs_m3          formal M₁* vs M₃ comparison
│   └── 12_disjoint_replication    out-of-sample test on N ∈ {3e13, 1e14, 3e14}
│
├── ml_data/                    ← cached gap histograms (CSV per N)
│   └── gaps_N{1e5 ... 3e14}.csv      28 values of N
│
├── main-csv-static             ← compiled C binary used by notebooks
│
├── run_extension/              ← B-run launcher + analysis scripts
│   ├── start.sh, launch.sh, status.sh, post_launch.sh, test_launch.sh
│   ├── check_ratio.py, audit_cleanup.py, filter_prediction.py
│   ├── autocorr_analysis.py, autocorr_decay_analysis.py, d1_loo_cv.py
│   └── STATUS                  single source of truth for B-run state
│
├── outputs/                    ← generated artefacts
│   └── results/                primary results JSONs (with backups)
│
├── paper/
│   ├── v1/paper-en.{tex,pdf}   original manuscript (13 pp.)
│   ├── v2/paper-en.{tex,pdf}   companion (5 pp.)
│   └── draft-D/                brainstorm for the theoretical follow-up
│
└── new-instructions/           ← documentation, audit trail, project notes
```

## Quickstart

### Build the C generator

```bash
cd app-c
make                            # builds dynamic + static binaries into build/
cp build/main-csv-static ../    # used by notebooks
```

Requires `libprimesieve` headers (`apt install libprimesieve-dev` on Debian /
Ubuntu).

### Set up Python

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### Run the notebooks

```bash
jupyter lab                     # then open 01_validate_histogram.ipynb
```

Notebooks 01 → 12 may be run in order. Each is self-contained, runs end-to-
end, and uses caches in `ml_data/` for histograms above N = 10⁹. Notebooks
01–08 reproduce the v1 analysis; 09–11 are the v1 revision layer; 12 is the
v2 disjoint-replication test on the B-run extension data.

### Reproduce the B-run extension (optional, ≈ 35 h single-thread)

```bash
bash run_extension/start.sh     # detached launcher (setsid + nohup)
bash run_extension/status.sh    # SSH-friendly progress reporter
bash run_extension/post_launch.sh   # sanity checks + nbconvert 09–12
```

Wall-clock from the original B-run (single core): *N* = 10¹⁴ ≈ 8 h,
*N* = 3·10¹⁴ ≈ 25 h.

## Data flow

```
   primesieve  ──>  C generator (app-c)  ──>  ml_data/*.csv
                                                  │
                       ┌──────────────────────────┤
                       ▼                          ▼
         analyze_gaps.py            01..12_*.ipynb (model selection,
         analyze_sequence.py         AIC, bootstrap, CV, M₁* vs M₃,
                       │             out-of-sample replication)
                       │                          │
                       └──────────┬───────────────┘
                                  ▼
                outputs/{figures, results, tables}
                                  │
                                  ▼
              paper/v1/paper-en.{tex,pdf}
              paper/v2/paper-en.{tex,pdf}
```

## License

MIT (see `LICENSE`). The whitelist of files intended for the public mirror
is in `zoznam.txt`.

## Citation

If you use this code, please cite

> Sestak, K. (2026). *An empirical subleading correction to Wolf's formula
> for consecutive prime gaps.* Manuscript / preprint.

and, for the extension results,

> Sestak, K. (2026). *Companion: out-of-sample test, coefficient stability,
> and the first ω = 3 datapoint at g ≠ 30.* Manuscript / preprint.

Author: Kristian Sestak (kristian.sestak@gmail.com).
Repository: https://github.com/dkrse/math-02-wolf
