import os
import subprocess
import sys

import numpy as np
import pandas as pd
import flopy
import matplotlib.pyplot as plt
from flopy.utils import CellBudgetFile
from flopy.utils.binaryfile import HeadFile
from flopy.discretization import StructuredGrid

_VCATCH_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if _VCATCH_ROOT not in sys.path:
    sys.path.insert(0, _VCATCH_ROOT)
import vcatch_database


# -----------------------------------------------------------------------------
# Names / workspace
# -----------------------------------------------------------------------------
MODELNAME = "vcatch2"
WORKSPACE = os.path.dirname(os.path.abspath(__file__))

EXE_NAME = "usg.exe"
EXE_PATH = r".\usg.exe"


# -----------------------------------------------------------------------------
# Grid / domain
# -----------------------------------------------------------------------------
# New model has 2 layers:
#   Layer 1 = new 5 m thick upper layer (receives recharge)
#   Layer 2 = original existing layer (interacts with SFR)
NLAY = 2

# CBC information
CBC_UNIT = 53

# -----------------------------------------------------------------------------
# DOMAIN SIZE (FIXED)
# -----------------------------------------------------------------------------
LX0 = 110.0
LY0 = 100.0
HORIZONTAL_SCALE = 10.0

LX = LX0 * HORIZONTAL_SCALE   # total domain length (m)
LY = LY0 * HORIZONTAL_SCALE   # total domain width  (m)

# -----------------------------------------------------------------------------
# GRID RESOLUTION (ONLY CHANGE THESE)
# -----------------------------------------------------------------------------
DX = 25.0   # cell size in x (m)
DY = 25.0   # cell size in y (m)

# -----------------------------------------------------------------------------
# DERIVED GRID SIZE
# -----------------------------------------------------------------------------
NCOL = int(round(LX / DX))
NROW = int(round(LY / DY))

# Original layer thickness
THICKNESS = 5.0

# New added upper layer thickness
TOP_LAYER_THICKNESS = 5.0

# Tilted V slopes (KEEP AS-IS)
SLOPE_X = 0.05
SLOPE_Y = 0.02


# -----------------------------------------------------------------------------
# MODFLOW properties (days, meters)
# -----------------------------------------------------------------------------
HK = 240.0
VKA = 5.0
SS = 1.0e-5
SY = 0.4


# -----------------------------------------------------------------------------
# Time / recharge setup
# -----------------------------------------------------------------------------
START_DATE = "2000-01-01"

PPT_CSV = os.path.join(WORKSPACE, "v_catch_ppt.csv")
if not os.path.isfile(PPT_CSV):
    raise FileNotFoundError(f"Missing precipitation CSV file: {PPT_CSV}")

ppt_df = pd.read_csv(PPT_CSV)

required_cols = {"day", "precip"}
if not required_cols.issubset(set(ppt_df.columns)):
    raise ValueError(f"{PPT_CSV} must contain columns: {required_cols}")

ppt_df = ppt_df.sort_values("day")
days = ppt_df["day"].astype(int).to_numpy()

if not np.array_equal(days, np.arange(1, len(days) + 1)):
    raise ValueError("Day column must be sequential starting at 1 (1..NDAYS)")

NDAYS = len(days)
DATES = pd.date_range(START_DATE, periods=NDAYS, freq="D")

# Precip from CSV is in mm/day -> convert to m/day for RCH
PPT_MM = ppt_df["precip"].to_numpy(dtype=float)
PPT_M_PER_DAY = PPT_MM / 1000.0

# Use day 1 precipitation only for stress period 1
DAY1_RECHARGE_M_PER_DAY = float(PPT_M_PER_DAY[0])

# Optional sanity check: if later days are not zero, warn but continue
if NDAYS > 1:
    later_nonzero = np.where(np.abs(PPT_M_PER_DAY[1:]) > 1.0e-15)[0]
    if later_nonzero.size > 0:
        print("⚠️ Warning: v_catch_ppt.csv contains non-zero precipitation after day 1.")
        print("   This script will still use ONLY day 1 precipitation in stress period 1.")
        print(f"   First non-zero later-day index (1-based within trailing days) = {later_nonzero[0] + 1}")

# Stress period 1 = 1 day
SP1_PERLEN = 1.0
SP1_NSTP = 1

# Stress period 2 = 12 calendar months after day 1, with 1-day time steps
SP2_START = pd.Timestamp(START_DATE) + pd.Timedelta(days=1)
SP2_END = SP2_START + pd.DateOffset(months=12)
SP2_PERLEN_DAYS = int((SP2_END - SP2_START).days)

# No recharge in stress period 2
SP2_RECHARGE_M_PER_DAY = 0.0


# -----------------------------------------------------------------------------
# SFR configuration
# SINGLE SOURCE OF TRUTH
# -----------------------------------------------------------------------------
SFR_CONFIG = {
    "icalc": 1,
    "isfropt": 1,
    "manning_n": 0.03,
    "width_m": 20.0,
    "strthick": 1.0,
    "strhc1": HK/10.0,
    "min_slope": 1.0e-4,
    "const": 86400.0,
    "dleak": 1.0e-4,
    "transroute": True,
    "irtflg": 1,
    "numtim": 1,
    "weight": 1.0,
    "flwtol": 1.0e-6,
    "layer_index": 1,   # Python zero-based layer index; 1 = MODFLOW layer 2
}


# -----------------------------------------------------------------------------
# GAGE (GAG) settings: stream gage on last reach of the only SFR segment
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# GAGE (GAG) settings
# One gage for every SFR reach
# -----------------------------------------------------------------------------
GAGE_PKG_UNIT = 92
GAGE_OUTTYPE = 4
GAGE_SEG = 1

GAGE_INFILE = f"{MODELNAME}.gage"

# First output unit number
GAGE_FIRST_OUT_UNIT = 201


# -----------------------------------------------------------------------------
# SMS SOLVER SETTINGS
# -----------------------------------------------------------------------------
SMS_LINE1 = "1.000000e-05 1.000000e-05 2000 600 1 1 1"
SMS_LINE2 = "6.000000e-01 7.000000e-02 1.000000e-01 0.000000e+00 200 1.100000e+00 2.000000e-01 1.000000e+00"
SMS_LINE3 = "1 0 7 14 0 0.000000e+00 1 1.000000e-03"


# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------
def build_dem(xc, yc):
    """Synthetic tilted V. Slopes are dimensionless and kept unchanged."""
    xmid = 0.5 * (xc.min() + xc.max())
    return (SLOPE_X * np.abs(xc - xmid) +
            SLOPE_Y * (yc.max() - yc)).astype(float)


def build_notch_path(active, xcenters):
    """One notch cell per row: choose active cell closest to x-midline."""
    xmid = 0.5 * (xcenters.min() + xcenters.max())
    path = []
    for r in range(active.shape[0]):
        cols = np.where(active[r] == 1)[0]
        d = np.abs(xcenters[r, cols] - xmid)
        c = cols[np.argmin(d)]
        path.append((r, int(c)))
    return path


def order_path_upstream_to_downstream(path_rc, elev):
    """Ensure reach 1 is farthest upstream (highest STRTOP)."""
    if len(path_rc) < 2:
        return path_rc
    z0 = float(elev[path_rc[0][0], path_rc[0][1]])
    z1 = float(elev[path_rc[-1][0], path_rc[-1][1]])
    if z0 < z1:
        return list(reversed(path_rc))
    return path_rc


def rewrite_sfr_file_exact(sfr_path, sfr_cfg, nreach, nss):
    """
    Rewrite the SFR file header exactly as required by this MODFLOW-USG build.

    Desired header form:

    # SFR package for MODFLOW-USG generated by Flopy 3.9.5
    REACHINPUT TRANSROUTE
    -40 1 0 0 86400.00000000 0.00010000 0 0 1 0 6 1 1e-06

    Only the header lines are rewritten; the rest of the SFR file
    (reach/segment data) is preserved exactly as FloPy wrote it.

    All values come from the single SFR_CONFIG dictionary.
    """
    if not os.path.isfile(sfr_path):
        raise FileNotFoundError(f"SFR file not found: {sfr_path}")

    with open(sfr_path, "r") as f:
        lines = f.readlines()

    if not lines:
        raise ValueError(f"SFR file is empty: {sfr_path}")

    # find first non-comment, non-blank line
    i0 = None
    for i, ln in enumerate(lines):
        s = ln.strip()
        if s and not s.startswith("#"):
            i0 = i
            break

    if i0 is None:
        raise ValueError(f"No SFR data lines found in file: {sfr_path}")

    first_line = lines[i0].strip().upper()

    # If FloPy already wrote an Item 1a line, then Item 1c is next.
    # Otherwise first data line is Item 1c.
    if first_line.startswith("REACHINPUT"):
        i1c = i0 + 1
    else:
        i1c = i0

    if i1c >= len(lines):
        raise ValueError(f"Could not locate SFR Item 1c line in file: {sfr_path}")

    # Build Item 1a exactly
    if sfr_cfg["transroute"]:
        item1a = "REACHINPUT TRANSROUTE\n"
    else:
        item1a = "REACHINPUT\n"

    # Build Item 1c exactly
    item1c = (
        f"{-int(nreach)} {int(nss)} 0 0 "
        f"{float(sfr_cfg['const']):.8f} {float(sfr_cfg['dleak']):.8f} "
        f"0 0 {int(sfr_cfg['isfropt'])}"
    )

    if sfr_cfg["transroute"]:
        item1c += (
            f" {int(sfr_cfg['irtflg'])}"
            f" {int(sfr_cfg['numtim'])}"
            f" {float(sfr_cfg['weight']):g}"
            f" {float(sfr_cfg['flwtol']):g}"
        )

    item1c += "\n"

    new_lines = lines[:i0] + [item1a, item1c] + lines[i1c + 1:]

    with open(sfr_path, "w", newline="\n") as f:
        f.writelines(new_lines)

    print(f"✅ Rewrote SFR header exactly: {sfr_path}")
    print(f"   Item 1a: {item1a.strip()}")
    print(f"   Item 1c: {item1c.strip()}")


def write_internal_array_free(f, arr2d, label):
    """
    Write a 2D array in the same style as the working USG example:
    INTERNAL               1  (44E15.6) -1 #label
    """
    nrow, ncol = arr2d.shape
    f.write(f"INTERNAL               1  ({ncol}E15.6) -1 #{label}\n")
    for r in range(nrow):
        row = "".join(f"{float(v):15.6E}" for v in arr2d[r, :])
        f.write(row + "\n")


def write_rch_file_exact_usg(rch_path, ipakcb, rech_sp1, rech_sp2, selev):
    """
    Overwrite the RCH file in the structured MODFLOW-USG RCH8U format.

    For NRCHOP = 3 and SEEPELEV:

    Stress period 1:
      INRECH = 1
      INSELEV = 1
      read recharge array
      read seepage-elevation array

    Stress period 2:
      INRECH = 1
      INSELEV = 0
      read zero recharge array
      do not read seepage-elevation array

    This prevents the SEEPELEV / realrech logic from generating
    seepage-face fluxes during stress period 2.
    """

    with open(rch_path, "w", newline="\n") as f:
        f.write("# RCH package for MODFLOW-USG generated by custom writer\n")

        # Item 2:
        # NRCHOP = 3 means recharge to highest active cell.
        # ipakcb is the cell-by-cell budget output unit.
        # SEEPELEV activates the optional seepage-elevation capability.
        f.write(f"{3:10d}{ipakcb:10d} SEEPELEV\n")

        # -------------------------------------------------------------
        # Stress period 1
        #
        # Control line interpretation by GWF2RCH8U1RP:
        #   INRECH  = 1  -> read a new recharge array
        #   INSELEV = 1  -> read a new seepage-elevation array
        # -------------------------------------------------------------
        f.write(f"{1:10d} INSELEV {1:10d} # Stress period 1: read recharge and seepage elevations\n")
        write_internal_array_free(f, rech_sp1, "rech_sp1")
        write_internal_array_free(f, selev, "selev_sp1")

        # -------------------------------------------------------------
        # Stress period 2
        #
        # Control line interpretation by GWF2RCH8U1RP:
        #   INRECH  = 1  -> read a new recharge array
        #   INSELEV = 0  -> turn off SEEPELEV behavior for this stress period
        #
        # Important:
        #   Do not write a seepage-elevation array after this control line.
        # -------------------------------------------------------------
        f.write(f"{1:10d} INSELEV {0:10d} # Stress period 2: read zero recharge, disable seepage elevations\n")
        write_internal_array_free(f, rech_sp2, "rech_sp2_zero")

    print(f"✅ Wrote exact USG-style RCH file: {rch_path}")
    print("   SP1: INRECH=1, INSELEV=1, recharge array written, selev array written")
    print("   SP2: INRECH=1, INSELEV=0, zero recharge array written, no selev array written")


def build_sfr2_from_path(streambed_top_array, path, sfr_cfg):
    """
    Build a single-segment SFR network from a reach path.

    streambed_top_array is used for STRTOP and slope.
    sfr_cfg is the single SFR configuration dictionary.
    """
    nrow, ncol = streambed_top_array.shape
    nreach = len(path)

    reach_data = flopy.modflow.ModflowSfr2.get_empty_reach_data(nreach)
    seg_rec = flopy.modflow.ModflowSfr2.get_empty_segment_data(1)
    irunbnd = np.zeros((nrow, ncol), dtype=int)

    rchlen = float(DY)

    for irch, (r, c) in enumerate(path, start=1):
        irunbnd[r, c] = irch

        # IMPORTANT: put SFR in original layer, which is new Layer 2
        reach_data["k"][irch - 1] = sfr_cfg["layer_index"]
        reach_data["i"][irch - 1] = r
        reach_data["j"][irch - 1] = c
        reach_data["iseg"][irch - 1] = 1
        reach_data["ireach"][irch - 1] = irch

        if "node" in reach_data.dtype.names:
            reach_data["node"][irch - 1] = r * ncol + c + 1

        reach_data["rchlen"][irch - 1] = rchlen
        reach_data["strtop"][irch - 1] = streambed_top_array[r, c]
        reach_data["strthick"][irch - 1] = sfr_cfg["strthick"]
        reach_data["strhc1"][irch - 1] = sfr_cfg["strhc1"]

        if irch < nreach:
            r2, c2 = path[irch]
            slp = (streambed_top_array[r, c] - streambed_top_array[r2, c2]) / rchlen
            reach_data["slope"][irch - 1] = max(float(slp), sfr_cfg["min_slope"])
        else:
            reach_data["slope"][irch - 1] = sfr_cfg["min_slope"]

    if "nseg" in seg_rec.dtype.names:
        seg_rec["nseg"][0] = 1
    if "icalc" in seg_rec.dtype.names:
        seg_rec["icalc"][0] = sfr_cfg["icalc"]
    if "outseg" in seg_rec.dtype.names:
        seg_rec["outseg"][0] = 0

    for fld in ("roughch", "mann", "n"):
        if fld in seg_rec.dtype.names:
            seg_rec[fld][0] = sfr_cfg["manning_n"]
    for fld in ("width1", "width2", "width", "strwid", "awdth"):
        if fld in seg_rec.dtype.names:
            seg_rec[fld][0] = sfr_cfg["width_m"]

    channel_geometry_data = {1: {"width": sfr_cfg["width_m"], "roughch": sfr_cfg["manning_n"]}}
    return reach_data, seg_rec, irunbnd, channel_geometry_data


def write_exact_sms_file(model_ws, modelname):
    sms_path = os.path.join(model_ws, f"{modelname}.sms")
    with open(sms_path, "w") as f:
        f.write(SMS_LINE1.strip() + "\n")
        f.write(SMS_LINE2.strip() + "\n")
        f.write(SMS_LINE3.strip() + "\n")
    print(f"Wrote SMS solver file: {sms_path}")


def redirect_namefile_outputs(model_ws, modelname):
    nam_path = os.path.join(model_ws, f"{modelname}.nam")
    with open(nam_path, "r") as handle:
        lines = handle.readlines()
    output_types = {"list", "data", "data(binary)"}
    rewritten = []
    for line in lines:
        parts = line.split()
        if len(parts) >= 3 and parts[0].lower() in output_types:
            base = os.path.basename(parts[2].replace("\\", "/"))
            if not parts[2].replace("\\", "/").startswith("output-test/"):
                line = line.replace(parts[2], "output-test/" + base, 1)
        rewritten.append(line)
    os.makedirs(os.path.join(model_ws, "output-test"), exist_ok=True)
    with open(nam_path, "w") as handle:
        handle.writelines(rewritten)


def ensure_sms_in_namefile(model_ws, modelname, sms_unit=90):
    """
    Ensure an SMS entry exists in the MODFLOW-USG name file.
    """

    nam_path = os.path.join(model_ws, f"{modelname}.nam")
    sms_name = f"{modelname}.sms"

    with open(nam_path, "r") as f:
        lines = f.read().splitlines()

    has_sms = any(
        line.strip().lower().startswith("sms ")
        for line in lines
    )

    if not has_sms:
        with open(nam_path, "a") as f:
            f.write(f"SMS {sms_unit} {sms_name}\n")

    print(f"Ensured SMS entry in name file: {nam_path}")


def write_gage_file(
    model_ws,
    gage_file,
    nreach,
    gage_seg,
    first_out_unit,
    outtype,
):
    """
    Write one gage entry for every SFR reach.
    """

    gage_path = os.path.join(model_ws, gage_file)

    with open(gage_path, "w") as f:

        f.write(f"{nreach}\n")

        for reach in range(1, nreach + 1):

            out_unit = first_out_unit + reach - 1

            f.write(
                f"{gage_seg} {reach} {out_unit} {outtype}\n"
            )

    print(f"✅ Wrote GAGE file with {nreach} reaches: {gage_path}")


def plot_2d_array_png(arr2d, out_png, title, cmap="viridis"):
    fig, ax = plt.subplots(figsize=(10, 7))
    im = ax.imshow(arr2d, origin="upper", cmap=cmap, vmin=0.0, vmax=1.0e-4)
    ax.set_title(title)
    ax.set_xlabel("Column")
    ax.set_ylabel("Row")
    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Flux")
    plt.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    print(f"✅ Wrote plot: {out_png}")


def postprocess_cbc_fluxes(workspace, modelname):
    """
    Read CBC output and produce:
      1) recharge map for timestep 1 (SP1, TS1)
      2) flux-through-top-of-layer-2 map for timestep 1

    Assumes:
      - structured model
      - recharge enters layer 1
      - top-of-layer-2 flux is the interlayer flux across the L1/L2 interface,
        which is stored in FLOW LOWER FACE for layer 1.
    """
    workspace = os.path.join(workspace, "output-test")
    cbc_path = os.path.join(workspace, f"{modelname}.cbc")
    if not os.path.isfile(cbc_path):
        raise FileNotFoundError(f"CBC file not found: {cbc_path}")

    cbb = CellBudgetFile(cbc_path, precision="auto")

    # Optional diagnostics
    print("\n▶ CBC record names found:")
    try:
        print(cbb.get_unique_record_names())
    except Exception:
        print("Could not list unique CBC record names.")

    # ------------------------------------------------------------
    # 1) Recharge to cells at stress period 1, timestep 1
    # ------------------------------------------------------------
    rech_raw = cbb.get_data(kstpkper=(0, 0), text="RECHARGE")

    while isinstance(rech_raw, list):
        rech_raw = rech_raw[0]

    rech = np.array(rech_raw)

    if rech.ndim == 3:
        rech_l1 = rech[0, :, :]
    else:
        rech_l1 = rech

    print("\n[DEBUG] Recharge map at SP1 TS1:")
    print(f"  shape = {rech_l1.shape}")
    print(f"  min   = {np.nanmin(rech_l1):.6e}")
    print(f"  mean  = {np.nanmean(rech_l1):.6e}")
    print(f"  max   = {np.nanmax(rech_l1):.6e}")

    np.savetxt(
        os.path.join(workspace, f"{modelname}_rech_sp1_ts1_layer1.csv"),
        rech_l1,
        delimiter=",",
        fmt="%.8e",
    )
    print(f"✅ Wrote recharge CSV: {os.path.join(workspace, f'{modelname}_rech_sp1_ts1_layer1.csv')}")

    plot_2d_array_png(
        rech_l1,
        os.path.join(workspace, f"{modelname}_rech_sp1_ts1_layer1.png"),
        title="Recharge flux to receiving cells (SP1 TS1, Layer 1)",
        cmap="viridis",
    )

    # ------------------------------------------------------------
    # 2) Flux through the top of layer 2 at stress period 1, timestep 1
    # ------------------------------------------------------------
    flf = cbb.get_data(kstpkper=(0, 0), text="FLOW LOWER FACE")[0]

    q_interface_l1_to_l2 = flf[0, :, :]
    q_top_l2 = q_interface_l1_to_l2.copy()

    print("\n[DEBUG] Flux through top of Layer 2 at SP1 TS1:")
    print(f"  shape = {q_top_l2.shape}")
    print(f"  min   = {np.nanmin(q_top_l2):.6e}")
    print(f"  mean  = {np.nanmean(q_top_l2):.6e}")
    print(f"  max   = {np.nanmax(q_top_l2):.6e}")

    np.savetxt(
        os.path.join(workspace, f"{modelname}_topflux_layer2_sp1_ts1.csv"),
        q_top_l2,
        delimiter=",",
        fmt="%.8e",
    )
    print(f"✅ Wrote Layer-2 top-flux CSV: {os.path.join(workspace, f'{modelname}_topflux_layer2_sp1_ts1.csv')}")

    plot_2d_array_png(
        q_top_l2,
        os.path.join(workspace, f"{modelname}_topflux_layer2_sp1_ts1.png"),
        title="Flux through top of Layer 2 (SP1 TS1)",
        cmap="coolwarm",
    )


def postprocess_depth_to_water_layer2(workspace, modelname, dem):
    """
    Compute and plot depth to water for layer 2 at SP1 / TS1.

    DTW = top of layer 2 (dem) - head in layer 2
    """
    workspace = os.path.join(workspace, "output-test")
    hds_path = os.path.join(workspace, f"{modelname}.hds")

    if not os.path.isfile(hds_path):
        raise FileNotFoundError(f"Head file not found: {hds_path}")

    hds = HeadFile(hds_path)

    head = hds.get_data(kstpkper=(0, 0))

    print("\n[DEBUG] Head array shape:", head.shape)

    head_l2 = head[1, :, :]
    z_top_l2 = dem.copy()
    dtw = z_top_l2 - head_l2

    print("\n[DEBUG] Depth to water (Layer 2):")
    print(f"  min   = {np.nanmin(dtw):.6e}")
    print(f"  mean  = {np.nanmean(dtw):.6e}")
    print(f"  max   = {np.nanmax(dtw):.6e}")

    out_csv = os.path.join(workspace, f"{modelname}_dtw_layer2_sp1_ts1.csv")
    np.savetxt(out_csv, dtw, delimiter=",", fmt="%.8e")
    print(f"✅ Wrote DTW CSV: {out_csv}")

    plot_2d_array_png(
        dtw,
        os.path.join(workspace, f"{modelname}_dtw_layer2_sp1_ts1.png"),
        title="Depth to Water (Layer 2, SP1 TS1)",
        cmap="viridis"
    )


def postprocess_saturated_thickness_layer1(workspace, modelname, dem, model_top):
    """
    Compute and plot saturated thickness for layer 1 at SP1 / TS1.

    Sat thickness = max(0, head_layer1 - bottom_layer1)

    bottom of layer 1 = dem
    """
    workspace = os.path.join(workspace, "output-test")
    hds_path = os.path.join(workspace, f"{modelname}.hds")

    if not os.path.isfile(hds_path):
        raise FileNotFoundError(f"Head file not found: {hds_path}")

    hds = HeadFile(hds_path)

    head = hds.get_data(kstpkper=(0, 0))

    print("\n[DEBUG] Head array shape:", head.shape)

    head_l1 = head[0, :, :]
    bot_l1 = dem
    sat_thick = head_l1 - bot_l1
    sat_thick = np.maximum(sat_thick, 0.0)

    print("\n[DEBUG] Saturated thickness (Layer 1):")
    print(f"  min   = {np.nanmin(sat_thick):.6e}")
    print(f"  mean  = {np.nanmean(sat_thick):.6e}")
    print(f"  max   = {np.nanmax(sat_thick):.6e}")

    out_csv = os.path.join(workspace, f"{modelname}_satthk_layer1_sp1_ts1.csv")
    np.savetxt(out_csv, sat_thick, delimiter=",", fmt="%.8e")
    print(f"✅ Wrote saturated thickness CSV: {out_csv}")

    plot_2d_array_png(
        sat_thick,
        os.path.join(workspace, f"{modelname}_satthk_layer1_sp1_ts1.png"),
        title="Saturated Thickness (Layer 1, SP1 TS1)",
        cmap="viridis"
    )


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
if __name__ == "__main__":

    print(f"Grid size: NROW={NROW}, NCOL={NCOL}, DX={DX} m, DY={DY} m, LX={LX} m, LY={LY} m")
    print(f"Loaded precip from: {PPT_CSV}")
    print(f"Day 1 precipitation (mm/day): {PPT_MM[0]:.6f}")
    print(f"Day 1 recharge applied to RCH (m/day): {DAY1_RECHARGE_M_PER_DAY:.6f}")
    print(f"Stress period 1: 1 day")
    print(f"Stress period 2: 12 months = {SP2_PERLEN_DAYS} days, with 1-day time steps")
    print("Building USG-only model (no PRMS, no GSFLOW control file).")
    print("Layer 1 = new top layer (RCH), Layer 2 = original layer (SFR).")
    print(
        f"SFR settings -> TRANSROUTE={SFR_CONFIG['transroute']}, "
        f"IRTFLG={SFR_CONFIG['irtflg'] if SFR_CONFIG['transroute'] else 0}, "
        f"NUMTIM={SFR_CONFIG['numtim'] if SFR_CONFIG['transroute'] else 1}, "
        f"WEIGHT={SFR_CONFIG['weight']}, FLWTOL={SFR_CONFIG['flwtol']}"
    )

    delr = np.full(NCOL, DX, dtype=float)
    delc = np.full(NROW, DY, dtype=float)

    grid0 = StructuredGrid(delr=delr, delc=delc)

    # Original land surface / original top of original single MODFLOW layer
    dem = build_dem(grid0.xcellcenters, grid0.ycellcenters)

    # -------------------------------------------------------------------------
    # TWO-LAYER GEOMETRY
    #
    # Original model:
    #   top = dem
    #   bot = dem - 5
    #
    # New model:
    #   Layer 1 top    = dem + 5
    #   Layer 1 bottom = dem
    #   Layer 2 top    = dem
    #   Layer 2 bottom = dem - 5
    #
    # Thus the original layer keeps the same elevations and simply becomes layer 2.
    # -------------------------------------------------------------------------
    model_top = dem + TOP_LAYER_THICKNESS

    botm = np.empty((NLAY, NROW, NCOL), dtype=float)
    botm[0, :, :] = dem
    botm[1, :, :] = dem - THICKNESS

    grid = StructuredGrid(delr=delr, delc=delc, top=model_top, botm=botm)

    # Active everywhere in both layers
    watershed_2d = np.ones((NROW, NCOL), dtype=int)
    ibound = np.ones((NLAY, NROW, NCOL), dtype=int)

    # SFR should follow the ORIGINAL surface elevations (top of layer 2)
    sfr_top = dem.copy()

    notch_path = build_notch_path(watershed_2d, grid.xcellcenters)
    notch_path = order_path_upstream_to_downstream(notch_path, sfr_top)

    reach_data, seg_rec, irunbnd, channel_geometry_data = build_sfr2_from_path(
        sfr_top,
        notch_path,
        SFR_CONFIG
    )
    nreach = len(reach_data)
    nss = 1

    # ---------------- MODFLOW-USG ----------------
    ml = flopy.mfusg.MfUsg(
        MODELNAME,
        model_ws=WORKSPACE,
        structured=True,
        exe_name=EXE_NAME
    )

    strt = np.zeros((NLAY, NROW, NCOL), dtype=float)

    # -------------------------------------------------------------------------
    # EXACTLY TWO STRESS PERIODS
    #
    # SP1: 1 day, with day-1 recharge from CSV
    # SP2: 12 months, no recharge, 1-day time steps
    # -------------------------------------------------------------------------
    nper = 2
    perlen = [SP1_PERLEN, float(SP2_PERLEN_DAYS)]
    nstp = [SP1_NSTP, int(SP2_PERLEN_DAYS)]
    steady = [False, False]
    tsmult = [1.0, 1.0]

    flopy.modflow.ModflowDis(
        ml,
        nlay=NLAY,
        nrow=NROW,
        ncol=NCOL,
        delr=delr,
        delc=delc,
        top=model_top,
        botm=botm,
        nper=nper,
        perlen=perlen,
        nstp=nstp,
        steady=steady,
        itmuni=4,
        lenuni=2,
        tsmult=tsmult
    )

    flopy.modflow.ModflowBas(ml, ibound=ibound, strt=strt)

    hk_arr = np.zeros((NLAY, NROW, NCOL), dtype=float)
    vka_arr = np.zeros((NLAY, NROW, NCOL), dtype=float)

    # -------------------------------------------------------------------------
    # Hydraulic properties
    #
    # Layer 2 = original layer containing the SFR package
    # Layer 1 = new upper layer receiving recharge
    #
    # Modification:
    #   Layer 1 Kv is heterogeneous.
    #   - Default Layer 1 Kv = VKA = 5 m/d
    #   - One-cell-wide strip directly above the SFR river path has Kv = HK = 240 m/d
    #
    # The river path is defined by notch_path, which is the same row/column path
    # used to build the SFR reaches in layer 2.
    # -------------------------------------------------------------------------

    # Layer 2, original layer
    hk_arr[1, :, :] = HK
    vka_arr[1, :, :] = VKA

    # Layer 1, new upper layer
    hk_arr[0, :, :] = 0.2*HK

    # Default Layer 1 vertical hydraulic conductivity equivalent
    # to ssr2gw_rate (0.015 inches per day)
    vka_arr[0, :, :] = 3.9e-3*VKA

    # High-Kv strip in Layer 1 directly above the SFR/ripple path
    layer1_high_kv_mask = np.zeros((NROW, NCOL), dtype=bool)

    for r, c in notch_path:
        layer1_high_kv_mask[r, c] = True

    vka_arr[0, layer1_high_kv_mask] = HK/300.0 #75

    print("\nLayer 1 Kv heterogeneity:")
    print(f"  Default Layer 1 Kv outside river strip = {VKA:.6g} m/d")
    print(f"  Layer 1 Kv beneath river strip          = {HK:.6g} m/d")
    print(f"  Number of high-Kv Layer 1 cells         = {int(layer1_high_kv_mask.sum())}")

    np.savetxt(
        os.path.join(WORKSPACE, f"{MODELNAME}_layer1_vka_array.csv"),
        vka_arr[0, :, :],
        delimiter=",",
        fmt="%.8e",
    )
    print(f"✅ Wrote Layer 1 Kv array: {os.path.join(WORKSPACE, f'{MODELNAME}_layer1_vka_array.csv')}")

    ss_arr = np.full((NLAY, NROW, NCOL), SS, dtype=float)
    sy_arr = np.full((NLAY, NROW, NCOL), SY, dtype=float)

    flopy.mfusg.MfUsgLpf(
        ml,
        laytyp=[4, 4],
        layvka=[0, 0],
        laywet=[0, 0],
        iwdflg=0,
        hk=hk_arr,
        vka=vka_arr,
        ss=ss_arr,
        sy=sy_arr,
        storagecoefficient=False,
        ipakcb=CBC_UNIT,
    )

    sfr_options = ["REACHINPUT"]
    if SFR_CONFIG["transroute"]:
        sfr_options.append("TRANSROUTE")

    segment_data = {0: seg_rec}

    dataset_5 = {0: [nss, 0, 0]}
    for iper in range(1, nper):
        dataset_5[iper] = [-1, 0, 0]

    flopy.modflow.ModflowSfr2(
        ml,
        nstrm=-nreach,
        nss=nss,
        nsfrpar=0,
        nparseg=0,
        const=SFR_CONFIG["const"],
        dleak=SFR_CONFIG["dleak"],
        isfropt=SFR_CONFIG["isfropt"],
        reachinput=True,
        reach_data=reach_data,
        segment_data=segment_data,
        channel_geometry_data=channel_geometry_data,
        dataset_5=dataset_5,
        options=sfr_options,
        irtflg=SFR_CONFIG["irtflg"] if SFR_CONFIG["transroute"] else 0,
        numtim=SFR_CONFIG["numtim"] if SFR_CONFIG["transroute"] else 1,
        weight=SFR_CONFIG["weight"],
        flwtol=SFR_CONFIG["flwtol"],
    )

    # ---------------- GAGE package ----------------
    #
    # Create one gage per reach
    #
    # Reach 1  -> vcatch2.gag1.go
    # Reach 2  -> vcatch2.gag2.go
    # ...
    # Reach N  -> vcatch2.gagN.go
    #
    gage_data = []
    gage_filenames = [GAGE_INFILE]

    for reach in range(1, nreach + 1):
        out_unit = GAGE_FIRST_OUT_UNIT + reach - 1

        gage_data.append(
            [GAGE_SEG, reach, out_unit, GAGE_OUTTYPE]
        )

        gage_filenames.append(
            f"output-test/{MODELNAME}.gag{reach}.go"
        )

    flopy.modflow.ModflowGage(
        ml,
        numgage=nreach,
        gage_data=gage_data,
        unitnumber=GAGE_PKG_UNIT,
        filenames=gage_filenames
    )

    print(f"✅ Added {nreach} SFR gages")

    for reach in range(1, nreach + 1):
        print(
            f"   Reach {reach:2d} -> "
            f"output-test/{MODELNAME}.gag{reach}.go"
        )

    # ------------------------------------------------------------------
    # RCH8U seepage-face elevations:
    # use top of NEW upper layer because RCH interacts with layer 1
    # ------------------------------------------------------------------
    selev = model_top.copy()

    # ------------------------------------------------------------------
    # Recharge package:
    #
    # SP1 uses day 1 recharge from CSV, converted from mm/day to m/day
    # SP2 uses zero recharge
    #
    # Because nrchop=3, recharge goes to the highest active cell in each
    # column, which is Layer 1.
    # ------------------------------------------------------------------
    rech_spd = {
        0: np.full((NROW, NCOL), DAY1_RECHARGE_M_PER_DAY, dtype=float),
        1: np.full((NROW, NCOL), SP2_RECHARGE_M_PER_DAY, dtype=float),
    }

    flopy.modflow.ModflowRch(
        ml,
        nrchop=3,
        ipakcb=CBC_UNIT,
        rech=rech_spd,
    )

    # Output control: print/save every time step
    oc_spd = {}

    # SP1
    oc_spd[(0, 0)] = ["print budget", "save head", "save budget"]

    # SP2
    for its in range(nstp[1]):
        oc_spd[(1, its)] = ["print budget", "save head", "save budget"]

    flopy.modflow.ModflowOc(ml, stress_period_data=oc_spd, compact=True)

    # ------------------------------------------------------------------
    # Write MODFLOW-USG files only
    # ------------------------------------------------------------------
    ml.write_input()

    # overwrite FloPy gage file with custom version
    write_gage_file(
        WORKSPACE,
        GAGE_INFILE,
        nreach,
        GAGE_SEG,
        GAGE_FIRST_OUT_UNIT,
        GAGE_OUTTYPE,
    )

    # Overwrite the RCH file in the exact structure that this USG build accepts
    rch_file = os.path.join(WORKSPACE, f"{MODELNAME}.rch")

    write_rch_file_exact_usg(
        rch_file,
        CBC_UNIT,
        np.full((NROW, NCOL), DAY1_RECHARGE_M_PER_DAY, dtype=float),
        np.full((NROW, NCOL), 0.0, dtype=float),
        selev.astype(float),
    )

    # Rewrite SFR header exactly as required by this USG build
    sfr_file = os.path.join(WORKSPACE, f"{MODELNAME}.sfr")
    rewrite_sfr_file_exact(
        sfr_file,
        SFR_CONFIG,
        nreach=nreach,
        nss=nss
    )

    # Ensure SMS and GAGE entries are present in name file
    write_exact_sms_file(WORKSPACE, MODELNAME)
    ensure_sms_in_namefile(WORKSPACE, MODELNAME, sms_unit=90)
    redirect_namefile_outputs(WORKSPACE, MODELNAME)

    gage_paths = [
        os.path.join(WORKSPACE, "output-test", f"{MODELNAME}.gag{ireach}.go")
        for ireach in range(1, nreach + 1)
    ]
    gage_specs = vcatch_database.make_gage_specs(
        notch_path,
        grid.xcellcenters,
        grid.ycellcenters,
        segment=GAGE_SEG,
        outtype=GAGE_OUTTYPE,
        first_unit=GAGE_FIRST_OUT_UNIT,
        output_paths=gage_paths,
        outlet_long_name="Mixed-generation outlet",
    )
    database_kwargs = dict(
        db_dir=os.path.join(WORKSPACE, "database"),
        nrow=NROW,
        ncol=NCOL,
        delr=delr,
        delc=delc,
        top=model_top,
        botm=botm,
        ibound=ibound,
        hk=hk_arr,
        vka=vka_arr,
        ss=ss_arr,
        sy=sy_arr,
        x_centers=grid.xcellcenters,
        y_centers=grid.ycellcenters,
        hru_elev=dem,
        hru_type=watershed_2d,
        hru_subbasin=watershed_2d,
        irunbnd=irunbnd,
        reach_data=reach_data,
        seg_rec=seg_rec,
        sfr_cfg=SFR_CONFIG,
        gage_specs=gage_specs,
        start_date=START_DATE,
    )
    vcatch_database.write_model_database(**database_kwargs, include_flows=False)

    print("\n✅ USG input files written to:", WORKSPACE)
    print(f'Run command will be: "{EXE_PATH}" "{MODELNAME}.nam"')

    nam_file = os.path.join(WORKSPACE, f"{MODELNAME}.nam")

    if not os.path.isfile(EXE_PATH):
        raise FileNotFoundError(f"Could not find executable at: {EXE_PATH}")
    if not os.path.isfile(nam_file):
        raise FileNotFoundError(f"Could not find name file at: {nam_file}")

    print("\n▶ Running MODFLOW-USG ...")
    result = subprocess.run(
        [EXE_PATH, nam_file],
        cwd=WORKSPACE,
        capture_output=True,
        text=True
    )
    cbc_path = os.path.join(WORKSPACE, "output-test", f"{MODELNAME}.cbc")

    print("\nCBC diagnostics:")
    print("Exists:", os.path.isfile(cbc_path))

    if os.path.isfile(cbc_path):
        print("Size (bytes):", os.path.getsize(cbc_path))

    print("\n--- MODFLOW-USG STDOUT ---")
    print(result.stdout)

    print("\n--- MODFLOW-USG STDERR ---")
    print(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(f"MODFLOW-USG exited with return code {result.returncode}")

    print("\n✅ Model run completed successfully.")
    vcatch_database.write_model_database(
        **database_kwargs, include_flows=True, missing_gages="error"
    )
    vcatch_database.refresh_scenario(
        os.path.abspath(os.path.join(WORKSPACE, "..")),
        "V-catchment mixed streamflow generation: GSFLOW-USG and USG-only",
    )

    postprocess_cbc_fluxes(WORKSPACE, MODELNAME)
    postprocess_depth_to_water_layer2(WORKSPACE, MODELNAME, dem)
    postprocess_saturated_thickness_layer1(WORKSPACE, MODELNAME, dem, model_top)