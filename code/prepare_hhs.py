"""Usage: python prepare_hhs.py <raw HHS state time series (CSV)>  ->  ../data/hhs_icu_small.csv"""
import sys
import pandas as pd

KEEP = ["state", "date", "staffed_adult_icu_bed_occupancy", "staffed_adult_icu_bed_occupancy_coverage",
        "total_staffed_adult_icu_beds", "total_staffed_adult_icu_beds_coverage",
        "staffed_icu_adult_patients_confirmed_covid"]

df = pd.read_csv(sys.argv[1], low_memory=False)[KEEP].sort_values(["state", "date"])
df.to_csv("../data/hhs_icu_small.csv", index=False)
print(len(df), "rows written")
