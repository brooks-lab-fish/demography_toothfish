# final_analyses — toothfish age-at-harvest (NIMBLE)

Final runs for the Polar Biology paper: the simulation study and the real
Ross Sea application, ported from JAGS to NIMBLE and run in parallel.
Run the scripts from the project root (open the .Rproj): every path is built
from `ROOT <- "final_analyses"` at the top of each run script.

```
demography_toothfish/
├── 00_plot_sampling.R           descriptive figures: Lexis diagram, effort, catch-at-age, Table 1
├── 01_run_simulation_study.R    simulation study (15 scenarios x 3 N x reps)
├── 02_run_real_application.R    real data: candidate set, selection, period model
├── 03_plot_real_application.R   result figures + bayesplot diagnostics + PPC
├── 04_haul_sensitivity.R        refit with haul-based effective sample size
├── 05_plot_simulation_study.R   supplementary figures + tables of the simulation study
├── data/fish_catches.xlsx       copy of ../data/fish_catches.xlsx
├── model/models_nimble.R        all models + stage_proportions() + inits
├── source/
│   ├── setup_parallel.R         how many cores to use
│   ├── fit_tools.R              compile / run / extend chains, Rhat, DIC, bp, summaries
│   └── simulation_design.R      scenario table, truths, generators, one replicate
└── outputs/
    ├── sampling/            ├── simulation_study/   ├── real_application/
    ├── haul_sensitivity/    └── logs/
```

## Selectivity

Expected harvest is `ey[s] = alpha[s] * C[s]` (Skelly et al. 2023, eq. 1):
selectivity multiplies every fish of a class. The original JAGS code applied
it only to the fish that stayed in the class (newcomers counted as fully
selected), which inflated effective selectivity (~x4 for 6-12) and biased
survival in the partially selected classes. Without selectivity both forms are
identical.

## Survival parameters

Classes 0-5 and 6-12 share ONE juvenile survival (0-12 yr), and 24-26 / 27+
share the plus-group survival: `CLASS_PAR <- c(1, 1, 2, 3, 4, 5, 5)` in
`model/models_nimble.R`. The data (22 fish aged 0-5) identify survival to
age 13 but not its split between 0-5 and 6-12. The two juvenile classes stay
separate for the stage structure and selectivity. Simulated juvenile survival
is 0.88 = exp(-0.13) (CCAMLR assessment M; Mormede & Parker 2018).

## Scenarios (source/simulation_design.R)

| id | family | data generator | what it tests |
|---|---|---|---|
| 1–7 | clean | model's own stage algebra | survival shape x selectivity x sex |
| 8–11 | stress | age-by-age population (S7 truth) | non-stationarity, overdispersion, varying selectivity, all three |
| 12–14 | lambda | age-by-age, abundance ∝ l(a) λ^-a | λ = 0.97 / 0.99 / 1.03 fitted at λ = 1 |
| 15 | control | age-by-age, no violation | baseline for 8–14 (generator effect alone) |

## Run order (from the project root)

0. `00_plot_sampling.R` (any time; data only).

1. Smoke test: uncomment the two SMOKE TEST lines in `01_…`, run, check the
   log and the tables, re-comment, delete `outputs/simulation_study/` and run
   for real. The run resumes where it stopped if interrupted.
2. `02_run_real_application.R`, then `03_plot_real_application.R`.
3. `04_haul_sensitivity.R` (needs the outputs of 02).
4. `05_plot_simulation_study.R` (after 01; uses the real-data outputs as reference if present).

## Differences from the JAGS pipeline

* Selectivity on the whole class (see above).
* `bp` and DIC are computed in R from the posterior draws (same definitions
  as jagsUI); `bp` is no longer included in Rhat.
* `constant_sel` is in every candidate set.
* Pooled models are scored against both sexes' true survival.
* Simulation records both the old winner (`winner_dic`) and the real-data
  selection rule (`selected`).
* Period labels: `pre_MPA` (fishing phases pre + early) and `post_MPA` (modern).
