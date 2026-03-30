# Simulation Code for "Inference for Linear Systems with Unknown Coefficients"

Bai, Ponomarev, Tabord-Meehan, Santos, Shaikh, Torgovitsky (2026)

## Files

| File | Description |
|---|---|
| `RandomAFuncs.R` | Core functions: data generation, A/B construction, influence-function variance, LP direction selection, test statistics |
| `SimCodeCSS.R` | Section 5.1 — Cox, Shi, and Shimizu (2025) design, J ∈ {3, 10, 50} |
| `SimCodeHighDim.R` | Section 5.1 — High-dimensional CSS design, J ∈ {200, 500} |
| `SimCodeMST.R` | Section 5.2 — Goff and Mbakop (2025) design |
| `SimCodeNPIV.R` | Section 5.3 — Freyberger and Horowitz (2015) design |

## Dependencies

- R ≥ 4.1
- [gurobi](https://www.gurobi.com/) (with R interface)
- CRAN packages: `future`, `future.apply`, `progressr`, `MASS`, `Matrix`, `ggplot2`, `ggpattern`

## Usage

Each `SimCode*.R` file is self-contained. Set the working directory to this folder, then run:

```r
source("SimCodeCSS.R")
```

All scripts source `RandomAFuncs.R` automatically. Parallelization uses `future::multisession` with all available cores minus one.

## Key implementation details

- **Variance computation**: Influence-function approach (Equation 19, Lemma C.10), which avoids Kronecker products and scales to high dimensions.
- **Tuning parameter**: c_n = √(log(log(log(n₁)))) × d₁^{1/3} (Section 4.3, Lemma 4.1).
- **Test methods**: Solver 1 = direct method (solid lines in figures), Solver 2 = screening method (dashed lines).
