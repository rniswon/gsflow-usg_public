"""Compare Sagehen GSFLOW-USG results with RCH against the UZF version.

Groundwater storage and streamflow come from the GSFLOW CSV. Recharge is the
groundwater-budget inflow rate. The RCH listing stores that rate, and the CSV
column is zero in the saved RCH run, so recharge is read from each listing.
"""

from pathlib import Path
import re

import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RCH_DIR = ROOT / "Sagehen_usg_rch"
UZF_DIR = ROOT / "sagehen_usg_uzf"
OUT_PNG = Path(__file__).resolve().parent / "sagehen_rch_uzf_comparison.png"

BUDGET_HEADER = "VOLUMETRIC BUDGET FOR ENTIRE MODEL AT END OF TIME STEP"
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\d*\.\d+|\d+)(?:[Ee][-+]?\d+)?")


def read_csv(folder):
    path = folder / "output" / "usg_sagehen_csv_output.csv"
    frame = pd.read_csv(path, skipinitialspace=True)
    frame["Date"] = pd.to_datetime(frame["Date"], format="%m/%d/%Y")
    return frame


def recharge_from_listing(path):
    """IN recharge rate (L3/T) for each transient time step."""
    text = path.read_text(encoding="latin1", errors="replace")
    rates = []
    for part in text.split(BUDGET_HEADER)[1:]:
        period = re.search(r"IN STRESS PERIOD\s+(\d+)", part[:120])
        if period is None or int(period.group(1)) != 2:
            continue
        # The UZF package prints its own budget with this same header.
        # Groundwater recharge is the MODFLOW budget, which lists constant head.
        if "CONSTANT HEAD" not in part:
            continue
        incoming = part.split("OUT:")[0]
        line = next((row for row in incoming.splitlines() if "RECHARGE" in row), None)
        if line is None:
            rates.append(np.nan)
            continue
        values = [float(item) for item in NUMBER.findall(line)]
        rates.append(values[-1] if values else np.nan)
    return np.asarray(rates, dtype=float)


def main():
    rch = read_csv(RCH_DIR)
    uzf = read_csv(UZF_DIR)
    n = min(len(rch), len(uzf))
    rch = rch.iloc[:n].copy()
    uzf = uzf.iloc[:n].copy()
    dates = rch["Date"]

    rch_rech = recharge_from_listing(RCH_DIR / "output" / "usg_sagehen.lst")
    uzf_rech = recharge_from_listing(UZF_DIR / "output" / "usg_sagehen.lst")
    if len(rch_rech) < n or len(uzf_rech) < n:
        raise SystemExit(
            f"Listing recharge series are shorter than the CSV "
            f"(RCH {len(rch_rech)}, UZF {len(uzf_rech)}, CSV {n})."
        )
    rch_rech = rch_rech[:n]
    uzf_rech = uzf_rech[:n]

    series = [
        ("Groundwater storage", rch["Sat_S"].to_numpy(), uzf["Sat_S"].to_numpy(), "m$^3$"),
        ("Streamflow", rch["StreamOut_Q"].to_numpy(), uzf["StreamOut_Q"].to_numpy(), "m$^3$/d"),
        ("Recharge", rch_rech, uzf_rech, "m$^3$/d"),
    ]

    fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
    for ax, (title, rch_y, uzf_y, ylabel) in zip(axes, series):
        ax.plot(dates, rch_y, color="#1f4e79", lw=1.2, label="RCH")
        ax.plot(dates, uzf_y, color="#c45911", lw=1.2, label="UZF")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        ax.legend(frameon=False)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    axes[-1].set_xlabel("Date")
    fig.suptitle("Sagehen GSFLOW-USG: RCH and UZF", fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Wrote {OUT_PNG}")

    print(f"{'series':<24} {'RCH mean':>14} {'UZF mean':>14} {'RCH final':>14} {'UZF final':>14}")
    for title, rch_y, uzf_y, _unit in series:
        print(
            f"{title:<24} {np.nanmean(rch_y):14.4g} {np.nanmean(uzf_y):14.4g} "
            f"{rch_y[-1]:14.4g} {uzf_y[-1]:14.4g}"
        )


if __name__ == "__main__":
    main()
