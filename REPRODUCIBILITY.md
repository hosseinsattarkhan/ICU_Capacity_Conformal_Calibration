# Reproducibility

Every result file was regenerated from a fresh copy of this code in December 2026. Python 3.12.3; package versions are pinned in `requirements.txt`.

## Data versions
| File | Source commit | SHA-256 (LF line endings) | Obtained |
|---|---|---|---|
| hhs_icu_small.csv | kuanthum/covid-19-analytics@37105d3e | 7ebfbe4bf848554b3c466a6412ca430262ad7cedb270fabb85c91d2c705d31e3 | December 2026 |
| italy_icu_regions.csv | pcm-dpc/COVID-19@fc82987b | 84fe896adc7dc802d4fbf312a21e80a2dc7f7e85f2ae0ccd97970f655c10d753 | December 2026 |
| flu_admissions_states.csv | cdcepi/FluSight-forecast-hub@5c4b25b7 | bd3ed46069720d8468b4dd124a59ecda003543a3f5ff5768e0be9c55ba3c5ece | December 2026 |

`python code/prepare_data.py` (run inside `code/`) rebuilds all three and checks them. The United States copy is a third-party mirror ending 2022-08-04; it has not been reconciled against the official record.

## Variables and preprocessing
| Data | Demand | Treatment |
|---|---|---|
| United States | staffed_adult_icu_bed_occupancy, 2020-08-01 on | AS and VI removed; 87 values more than 40% from a trailing 15-day median replaced by it; values below 1 set to 1; no missing values |
| Italy | terapia_intensiva, 2020-09-01 to 2022-07-28 | none; no missing values |
| Influenza | weekly admissions, national total removed | 17 weeks with any missing state removed; residuals whose horizon spans a gap not used |

## Splits
| Data | Fit to | Validation | Test | Residual window / horizon |
|---|---|---|---|---|
| United States, Italy | 2021-01-31 | 2021-05-01 to 2021-10-24 | 2021-11-01 to 2022-07-28 | 90 days / 7 days |
| Influenza | 2023-08-31 | 2023-10-01 to 2024-04-30 | October to May from 2024-11-01 | 26 weeks / 1 week |

## Features and settings
Forecast features: intercept; relative growth of the region over 7 and 14 days (1 and 2 weeks) and of the national total. Scale: linear in the mean absolute relative change over 14 days (4 weeks). Offsets: 0 (US), 5 (Italy, influenza).
Price levels: 0.2, 0.35, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.93, 0.96, 0.98, 0.995.
Radius and buffer grids: US main 0.1, 0.25, 0.5; Italy, influenza, synthetic 0.1, 0.25, 0.5, 1; sensitivity 0.1, 0.5, 1.
Solver iterations: US main 300; Italy, influenza, synthetic 250; sensitivity 200.
Seeds: bootstrap 7 (300 resamples; blocks of 14 days in the US and Italy main comparisons, 4 periods otherwise); regime map 900-911; confirmation 7000-7039.
Sensitivity runs use every fourth day. Transfer cap: 0.5% of current occupancy per group unless varied.

## Temporal integrity
Coefficients use the fitting period only; residuals enter a window after their outcome date; spike filtering is trailing; radii and buffers are chosen on validation periods; CRC uses earlier periods. Limits: the series are later revisions, not real-time vintages; the smallest constant pool is a retrospective measure; the first CRC calibration windows include validation periods; the choice "best rule per family" on test data is retrospective (see `results/validation_selected_*.csv` for the validation-only choice).
