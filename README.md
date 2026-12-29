# `C-01` — Bioreactor Growth Kinetics, Substrate Inhibition & Fed-Batch Feeding Profile Simulator

![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)
![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)
![Version](https://img.shields.io/badge/version-1.0.0-teal.svg)
![Cost](https://img.shields.io/badge/execution-₹0_open_source-brightgreen.svg)

> **Domain:** Biochemical & Bioprocess | **Tier:** Foundational | **Priority Score:** 7.28/10 (Rank #64)  
> **Contribution Class:** `Standard Implementation` | **Data Provenance:** `deterministic_simulation`

## Engineering Problem
High-substrate batch fermentations stall via substrate inhibition (e.g., ethanol/organic acids), while poor fed-batch schedules induce overflow metabolism or oxygen starvation.

## Scope & Implementation Summary
Bioreactor microbial growth simulator implementing Monod, Haldane substrate inhibition, Luedeking-Piret product kinetics, chemostat washout analysis, and fed-batch feeding profiles.

## Mathematical Model & Governing Equations
- Monod: $\mu(S) = \mu_{\max}\frac{S}{K_s + S}$
- Haldane: $\mu(S) = \mu_{\max}\frac{S}{K_s + S + S^2/K_i}$
- Luedeking-Piret: $r_P = \alpha \mu X + \beta X$
- Fed-batch balances: $\frac{dV}{dt}=F,\ \frac{d(VX)}{dt}=\mu VX,\ \frac{d(VS)}{dt}=FS_{in}-\frac{\mu}{Y_{X/S}}VX$

## Verification Plot
![Verification Plot](results/overview.png)



## Quickstart (₹0 Local Reproduction)
```bash
git clone https://github.com/25ch004-Anbu/bioreactor-growth-kinetics.git
cd bioreactor-growth-kinetics
python -m pip install -e ".[dev]"
ruff check src tests
pytest -v
python -m bio_growth.cli --out-dir results
```

## Repository Layout
```text
bioreactor-growth-kinetics/
├── src/bio_growth/          # Pure typed engineering model & CLI
├── tests/                   # Unit tests, conservation & benchmark checks
├── docs/LIMITATIONS.md      # Honest scope, bounds & upgrade path
├── results/                 # Reproducible summary JSON, report & PNG figure
├── .github/workflows/ci.yml # Automated ruff + pytest CI
├── CITATION.cff
├── LICENSE
└── pyproject.toml
```

## Known Limitations & Honest Scope
See [docs/LIMITATIONS.md](docs/LIMITATIONS.md). All computational results are strictly separated from unperformed physical lab measurements; zero experimental/CFD/GPU data is fabricated.

## References
- Shuler, M. L., Kargi, F., & DeLisa, M. (2017). *Bioprocess Engineering* (3rd ed.). Pearson.
- Bailey, J. E., & Ollis, D. F. (1986). *Biochemical Engineering Fundamentals*. McGraw-Hill.

## Citation
Cite using [`CITATION.cff`](CITATION.cff) — `https://github.com/25ch004-Anbu/bioreactor-growth-kinetics`.
