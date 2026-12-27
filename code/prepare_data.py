"""Rebuild the reduced Italian and influenza files from the public sources (downloads them).

The United States file is produced by prepare_hhs.py from the raw HHS export.
"""
import pandas as pd

ITALY = "https://raw.githubusercontent.com/pcm-dpc/COVID-19/master/dati-regioni/dpc-covid19-ita-regioni.csv"
FLU = "https://raw.githubusercontent.com/cdcepi/FluSight-forecast-hub/main/target-data/target-hospital-admissions.csv"

d = pd.read_csv(ITALY, low_memory=False)
o = d[["data", "denominazione_regione", "terapia_intensiva"]].rename(
    columns={"data": "date", "denominazione_regione": "region", "terapia_intensiva": "icu_patients"})
o["date"] = o.date.str[:10]
o.sort_values(["region", "date"]).to_csv("../data/italy_icu_regions.csv", index=False)

d = pd.read_csv(FLU, parse_dates=["date"])
o = d[d.location != "US"][["date", "location_name", "value"]].rename(
    columns={"location_name": "region", "value": "admissions"})
o.sort_values(["region", "date"]).to_csv("../data/flu_admissions_states.csv", index=False)
print("done; note that the upstream files are revised over time, so results may differ slightly")
