"""Rebuild the three reduced data files from pinned source versions and verify their SHA-256 checksums.

Usage: python prepare_data.py            (downloads about 30 MB)
The pinned commits fix the exact data vintage used in the study.
"""
import hashlib, io, sys, urllib.request
import pandas as pd

RAW = "https://raw.githubusercontent.com/"
SOURCES = {
    "hhs_icu_small.csv": RAW + "kuanthum/covid-19-analytics/37105d3e333e4b1bcd9db59e42f47460c30fb061/"
                               "COVID-19_Reported_Patient_Impact_and_Hospital_Capacity_by_State_Timeseries.csv",
    "italy_icu_regions.csv": RAW + "pcm-dpc/COVID-19/fc82987b9ebda01fe8e5b59d5667e3e00721edb9/"
                                   "dati-regioni/dpc-covid19-ita-regioni.csv",
    "flu_admissions_states.csv": RAW + "cdcepi/FluSight-forecast-hub/5c4b25b73595376494c3a8238b19f04159fe8a91/"
                                       "target-data/target-hospital-admissions.csv",
}
HHS_COLUMNS = ["state", "date", "staffed_adult_icu_bed_occupancy", "staffed_adult_icu_bed_occupancy_coverage",
               "total_staffed_adult_icu_beds", "total_staffed_adult_icu_beds_coverage",
               "staffed_icu_adult_patients_confirmed_covid"]


def reduce(name, raw):
    buf = io.BytesIO(raw)
    if name.startswith("hhs"):
        return pd.read_csv(buf, low_memory=False)[HHS_COLUMNS].sort_values(["state", "date"])
    if name.startswith("italy"):
        d = pd.read_csv(buf, low_memory=False)
        o = d[["data", "denominazione_regione", "terapia_intensiva"]].rename(
            columns={"data": "date", "denominazione_regione": "region", "terapia_intensiva": "icu_patients"})
        o["date"] = o.date.str[:10]
        return o.sort_values(["region", "date"])
    d = pd.read_csv(buf, parse_dates=["date"])
    o = d[d.location != "US"][["date", "location_name", "value"]].rename(
        columns={"location_name": "region", "value": "admissions"})
    return o.sort_values(["region", "date"])


if __name__ == "__main__":
    ok = True
    for name, url in SOURCES.items():
        text = reduce(name, urllib.request.urlopen(url).read()).to_csv(index=False)
        same = text.replace("\r\n", "\n") == open(f"../data/{name}", encoding="utf-8").read().replace("\r\n", "\n")
        print(f"{name}: {'matches the committed file' if same else 'DIFFERS'}  "
              f"sha256(LF)={hashlib.sha256(text.encode()).hexdigest()}")
        if "--write" in sys.argv:
            open(f"../data/{name}", "w", encoding="utf-8", newline="\n").write(text)
        ok &= same
    sys.exit(0 if ok else 1)
