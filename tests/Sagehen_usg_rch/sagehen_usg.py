
import os
import utm
import platform
import flopy
import numpy as np
import shapefile
import matplotlib.pyplot as plt
from gsflow.utils import Raster
from flopy.plot import styles
from gsflow import GsflowModel, PrmsModel, PrmsData
from gsflow.builder import (
    GenerateFishnet,
    ModflowBuilder,
    ControlFileBuilder,
    PrmsBuilder,
    FlowAccumulation
)
import gsflow.builder.builder_utils as bu
import pandas as pd

# NEW: Use pathlib for robust relative paths
from pathlib import Path

pd.options.mode.chained_assignment = None

# === NEW: Resolve paths relative to this script ===
SCRIPT_DIR = Path(__file__).resolve().parent
CONTROL_FILE = SCRIPT_DIR / "usg_sagehen_cont.control"

# === NEW: Define output workspace ===
ows = SCRIPT_DIR / "output"
ows.mkdir(exist_ok=True)

# === NEW: Load the GSFLOW/PRMS model ===
try:
    gsf = GsflowModel(str(CONTROL_FILE))
except FileNotFoundError:
    raise FileNotFoundError(
        f"Control file not found at: {CONTROL_FILE}\n"
        f"Ensure 'usg_sagehen_cont.control' is in the same folder as this script."
    )
except Exception as e:
    raise RuntimeError(
        f"Failed to load GSFLOW model from control file '{CONTROL_FILE.name}'.\n"
        f"Details: {e}"
    )


def nash_sutcliffe_efficiency(qsim, qobs, flg):
    if flg:
        qsim = np.log(qsim)
        qobs = np.log(qobs)
    qsim[np.isinf(qsim)] = np.nan
    qobs[np.isinf(qobs)] = np.nan
    numerator = np.nansum((qsim - qobs) ** 2)
    denominator = np.nansum((qobs - np.nanmean(qobs)) ** 2)
    nse = 1 - (numerator / denominator)
    return nse


def build_lut(f, dtype=int):
    d = {}
    with open(f) as foo:
        for line in foo:
            temp = line.strip().split("#")[0]
            if not temp:
                continue
            else:
                l = temp.split(":")
                d[dtype(l[0])] = float(l[1])
    return d


if __name__ == "__main__":

    # ==================================================
    # Modify PRMS parameters for calibration
    # ==================================================

    # temp dist
    tmax_lapse = gsf.prms.parameters.get_values('tmax_lapse')
    tmin_lapse = gsf.prms.parameters.get_values('tmin_lapse')
    tmax_lapse = tmax_lapse + 0.0
    tmin_lapse = tmin_lapse + 0.0
    gsf.prms.parameters.set_values("tmax_lapse", values=tmax_lapse)
    gsf.prms.parameters.set_values("tmin_lapse", values=tmin_lapse)

    max_missing = gsf.prms.parameters.get_values('max_missing')
    max_missing = max_missing * 1
    gsf.prms.parameters.set_values("max_missing", values=max_missing)

    # snow
    tmax_allsnow = gsf.prms.parameters.get_values('tmax_allsnow')
    tmax_allsnow[:] = 0.7
    gsf.prms.parameters.set_values("tmax_allsnow", values=tmax_allsnow)

    value = [2.1] * 12
    gsf.prms.parameters.add_record("tmax_allrain_offset",
                                   values=value,
                                   dimensions=[('nmonths', 12)])

    covden_win = gsf.prms.parameters.get_values('covden_win')
    rad_trncf = gsf.prms.parameters.get_values('rad_trncf')
    rad_trncf = 0.8 * covden_win
    gsf.prms.parameters.set_values("rad_trncf", values=rad_trncf)

    # ET
    soil_moist_max = gsf.prms.parameters.get_values('soil_moist_max')
    soil_moist_max = soil_moist_max * 1.0
    gsf.prms.parameters.set_values("soil_moist_max", values=soil_moist_max)

    value = [0.03] * 12
    gsf.prms.parameters.add_record("jh_coef", values=value,
                                   dimensions=[('nmonths', 12)])

    # runoff
    snowinfil_max = gsf.prms.parameters.get_values('snowinfil_max')
    snowinfil_max = snowinfil_max * 1.0
    gsf.prms.parameters.set_values("snowinfil_max", values=snowinfil_max)

    smidx_coef = gsf.prms.parameters.get_values('smidx_coef')
    smidx_exp = gsf.prms.parameters.get_values('smidx_exp')
    carea_max = gsf.prms.parameters.get_values('carea_max')

    gsf.prms.parameters.set_values("smidx_coef", values=smidx_coef / 1.0)
    gsf.prms.parameters.set_values("smidx_exp", values=smidx_exp / 1.0)
    gsf.prms.parameters.set_values("carea_max", values=carea_max / 1.0)

    # interflow
    slowcoef_sq = gsf.prms.parameters.get_values('slowcoef_sq')
    slowcoef_sq = slowcoef_sq * 1.0
    gsf.prms.parameters.set_values("slowcoef_sq", values=slowcoef_sq)

    slowcoef_lin = gsf.prms.parameters.get_values('slowcoef_lin')
    slowcoef_lin = slowcoef_lin * 1.0
    gsf.prms.parameters.set_values("slowcoef_lin", values=slowcoef_lin)

    # recharge
    ssr2gw_rate = gsf.prms.parameters.get_values('ssr2gw_rate')
    ssr2gw_rate = ssr2gw_rate * 1.0
    gsf.prms.parameters.set_values("ssr2gw_rate", values=ssr2gw_rate)

    sat_threshold = gsf.prms.parameters.get_values('sat_threshold')
    sat_threshold = sat_threshold / 1
    gsf.prms.parameters.set_values("sat_threshold", values=sat_threshold)

    # remove unused parameters
    par_to_remove = ["gw_up_id", "gw_down_id", "gw_strmseg_down_id", "gw_pct_up"]
    for par in par_to_remove:
        gsf.prms.parameters.remove_record(par)

    # write updates
    gsf.write_input(basename="sagehen_50m", workspace=str(ows))

    # remove additional unused parameter
    gsf.prms.parameters.remove_record("adjmix_rain")

    # prepare gsflow executable path
    exe_name = os.path.join("..", "..", "bin", "gsflow")
    if platform.system().lower() == "windows":
        exe_name += ".exe"

    # reload to assure correct formatting
    gsf = GsflowModel.load_from_file(os.path.join(str(ows), "sagehen_50m_cont.control"))
    gsf.run_model(gsflow_exe=exe_name)

    # load PRMS output
    stats = gsf.prms.get_StatVar()
    stats = stats[1096:]
    stats.reset_index(inplace=True, drop=True)

    # calculate N-S
    nse_val = nash_sutcliffe_efficiency(stats.basin_cfs_1,
                                        stats.runoff_1, False)
    nse_val_log = nash_sutcliffe_efficiency(stats.basin_cfs_1,
                                            stats.runoff_1, True)
    print(nse_val, nse_val_log)

    gw_seepage = stats.basin_cfs_1.values.copy() - (
        stats.basin_ssflow_cfs_1.values.copy() +
        stats.basin_sroff_cfs_1.values.copy() +
        stats.basin_dunnian_1.values.copy()
    )

    with styles.USGSMap():
        fig, axis = plt.subplots(2, 1, figsize=(10, 6))
        plt.rcParams.update({'font.size': 100})
        axis[0].plot(stats.Date.values, stats.basin_cfs_1.values,
                     color='r', linewidth=2.2,
                     label='simulated 50m calibration, NSE=0.74')
        axis[0].plot(stats.Date.values, stats.runoff_1.values,
                     '--', color='b', linewidth=1.5,
                     label='measured')
        handles, labels = axis[0].get_legend_handles_labels()
        axis[0].legend(handles, labels, bbox_to_anchor=(0.25, 0.65))
        axis[0].set_xlabel("Date")
        axis[0].set_ylabel("Streamflow, in cfs")
        axis[0].set_ylim(0, 300)

    with styles.USGSMap():
        axis[1].set_xlabel("Date")
        axis[1].set_ylabel("Flow Components, in cfs")
        axis[1].set_yscale("log")
        plt.ylim(1.0e-3, 1.0e4)
        axis[1].plot(stats.Date.values, stats.basin_ssflow_cfs_1.values,
                     color='r', linewidth=1.5, label='Interflow')
        axis[1].plot(stats.Date.values, gw_seepage,
                     color='purple', linewidth=1.5, label='Groundwater seepage')
        axis[1].plot(stats.Date.values, stats.basin_sroff_cfs_1.values,
                     color='y', linewidth=1.5, label='Hortonian runoff')
        axis[1].plot(stats.Date.values, stats.basin_dunnian_1.values,
                     color='b', linewidth=1.5, label='Dunnian runoff')
        handles, labels = axis[1].get_legend_handles_labels()
        axis[1].legend(handles, labels, bbox_to_anchor=(0.25, 0.65))
        plt.tight_layout()
        plt.show()

