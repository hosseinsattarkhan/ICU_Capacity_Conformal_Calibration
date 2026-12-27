# When Does Distributional Robustness Pay Off?

**Conformal calibration of ICU surge capacity in transfer networks under covariate-dependent demand uncertainty**

Code, processed data and result tables for the study by Mohammad Hossein Sattarkhan (Industrial Engineering Department, Yazd University).

DOI: *..............................................*

## The question

A hospital network must set aside shared surge capacity and place it across regions before demand is known. Patients can later be moved within groups of regions, up to a limit. The pool size can be calibrated on realised unmet demand with conformal risk control. Given that calibration, does distributionally robust allocation (type-2 Wasserstein) need less capacity than simpler rules?

## Main findings

- **Exact reformulation.** With region-specific shortage, idle and transfer costs and a capped transfer pool, the worst-case expected cost has a number of terms quadratic in group size (three with equal costs).
- **Interpretation.** Robust allocation is sample-average allocation with regime-dependent demand buffers.
- **Data.** In 16 real-data settings, the best robust rule never needed less capacity than the best non-robust rule.
- **Synthetic data.** Robustness improves on the plain sample-average solution when residual samples are small; a tuned constant buffer reproduces that gain in a confirmation run.
- **Calibration.** Static conformal risk control misses its target on the Italian and influenza series, which are not exchangeable.

The findings are specific to the data, costs and ambiguity set studied.

## Layout

| Path | Content |
|---|---|
| `code/` | models, solvers, experiments and checks |
| `data/` | reduced input files (see `data/README.md`) |
| `results/` | CSV and text outputs behind the reported tables |
| `figures/` | figures drawn from `results/` |

Core modules: `general.py` (Theorem 1, any unit costs), `network.py` (equal-cost solver), `allocation.py` (separable rules and pool sizing), `hhs_data.py` (forecaster and residuals).

## Installation

Python 3.12 was used.

    python -m venv .venv
    source .venv/bin/activate        # Windows: .venv\Scripts\activate
    pip install -r requirements.txt

## Reproducing the results

All commands are run from inside `code/`. Long experiments cache intermediate solutions in `../cache`; those marked "repeat" stop after a few minutes and resume where they left off.

| Result | Commands | Indicative time, one core |
|---|---|---|
| Correctness checks | `python general_checks.py`, `network_checks.py`, `theory_checks.py`, `w2_closed_form_check.py` | minutes |
| Synthetic regime map | `python regime_map.py run` (repeat), `python regime_map.py report` | ~10 min |
| Confirmation | `python confirmation.py 10`, `20`, `45`, then `report` | ~5 min |
| United States table | see below | ~15 min |
| Italy table | `python italy_experiment.py run` (repeat), `report` | ~10 min |
| Influenza only | `python experiment.py run flu`, `python experiment.py report flu` | ~5 min |
| Sensitivity and influenza | `python experiment.py run` (repeat), `report` | ~1.5 h |
| Separable rules, online shares | `python separable_experiment.py`, `python online_shares.py` | minutes |
| Figures | `python make_figures.py` | seconds |

United States table:

    python network_experiment.py run sep-regional net-regional net-pooled
    python network_experiment.py run sep-regional:0.1 sep-regional:0.25 sep-regional:0.5 sep-pooled:0.1 sep-pooled:0.25 sep-pooled:0.5
    python network_experiment.py run net-regional:0.1 net-regional:0.25 net-regional:0.5 net-pooled:0.1 net-pooled:0.25 net-pooled:0.5
    python network_experiment.py run buf-regional:0.1 buf-regional:0.25 buf-regional:0.5 buf-pooled:0.1 buf-pooled:0.25 buf-pooled:0.5
    python network_experiment.py report

`experiment.py report flu` writes files with the suffix `_flu`, leaving the full tables untouched. `prepare_data.py` downloads the current upstream files, which may have been revised.

## Decision rule and changes made during the study

A robust rule was counted as useful only if it needed at least 2% less capacity than the best non-robust rule. Three changes were made after first results had been seen: pooled robust variants were added (in favour of robustness), the United States target was tightened from 1% to 0.5%, and the constant-buffer comparator was added.

## Limitations

The intensive care series cover the COVID-19 period. Occupancy is censored demand. The influenza series measures admissions. Cost values are assumed. A fully deployable shared pool is a modelling assumption.

## Citation

See `CITATION.cff`.

## Licence

Code: MIT (see `LICENSE`). The data files keep the terms of their sources.
