# Meta-analysis of time-to-event outcomes: code

Code and results of the paper. Run the scripts from this folder, in order.

| Script | Results |
|---|---|
| `01_simulation.R` | simulation study (about 30 min on 14 cores) |
| `02_simulation_tables.R` | coverage and route tables, coverage figure |
| `03_applications.R` | three applications and their figures |
| `04_robustness.R` | comparison with metafor and meta on mis-assembled data |
| `05_checks.R` | one-step HR, trim-and-fill and RISCA checks |
| `06_session.R` | annotated session |

`data.R` loads the application data from `metadat` and the CRAN archive of `metaRMST` (GPL-2).
Outputs are in `results/` and `figures/`.

```r
remotes::install_github("ielbadisy/metasurv@v0.1.2")
install.packages(c("survival", "metadat", "metafor", "meta", "survRM2", "RISCA"))
```

Run with R 4.5.1, metasurv 0.1.2 (`01_simulation.R`: before 0.1.2, which changes only printed
output and the survival curve plot), survival 3.8-12, metadat 1.4-0, metafor 4.8-0, meta 8.3-0,
survRM2 1.0-4 and RISCA 1.0.7. The package's own tests and audit scripts are in its repository.
