import os
import subprocess
import sys

import numpy as np
import pandas as pd
import flopy

_VCATCH_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if _VCATCH_ROOT not in sys.path:
    sys.path.insert(0, _VCATCH_ROOT)
import vcatch_database

from flopy.discretization import StructuredGrid
from gsflow import GsflowModel, PrmsModel, PrmsData
from gsflow.builder import FlowAccumulation, PrmsBuilder, ControlFileBuilder


# -----------------------------------------------------------------------------
# Names / workspace
# -----------------------------------------------------------------------------
MODELNAME = "vcatch2"
WORKSPACE = os.path.dirname(os.path.abspath(__file__))

# User requested: executable called gsflow_usg.exe located in same folder as script
#EXE_NAME = "gsflow-usg.exe"
#EXE_PATH = os.path.join(WORKSPACE, EXE_NAME)

EXE_NAME = "gsflow-usg.exe"
# Prefer the release executable shared by the repository test launchers.
EXE_PATH = os.path.join(WORKSPACE, "..", "..", "bin", EXE_NAME)
if not os.path.isfile(EXE_PATH):
    # The tutorial prepares a self-contained working copy beside its inputs.
    EXE_PATH = os.path.join(WORKSPACE, EXE_NAME)

CBC_UNIT = 53
# -----------------------------------------------------------------------------
# Grid / domain
# -----------------------------------------------------------------------------
NLAY = 1

# ------------------------------------------------------------------
# DOMAIN SIZE (FIXED)
# ------------------------------------------------------------------
LX0 = 110.0
LY0 = 100.0
HORIZONTAL_SCALE = 10.0

LX = LX0 * HORIZONTAL_SCALE   # total domain length (m)
LY = LY0 * HORIZONTAL_SCALE   # total domain width  (m)

# ------------------------------------------------------------------
# GRID RESOLUTION (ONLY CHANGE THESE)
# ------------------------------------------------------------------
DX = 25.0   # cell size in x (m)
DY = 25.0   # cell size in y (m)

# ------------------------------------------------------------------
# DERIVED GRID SIZE
# ------------------------------------------------------------------
NCOL = int(round(LX / DX))
NROW = int(round(LY / DY))

THICKNESS = 5.0

# Tilted V slopes (KEEP AS-IS)
SLOPE_X = 0.05
SLOPE_Y = 0.02


# -----------------------------------------------------------------------------
# MODFLOW properties (days, meters)
# -----------------------------------------------------------------------------
HK = 240.0
VKA = 240.0
SS = 1.0e-5
SY = 0.4
WT_DEPTH = 2.0

# Cell-based UZF. Initial water content starts at residual. Vertical
# conductivity matches this model's VKA so gravity drainage is not rejected.
UZF_THTR = 0.05
UZF_THTS = 0.25
UZF_THTI = UZF_THTR
UZF_EPS = 4.0
UZF_SURFDEP = 0.1


# -----------------------------------------------------------------------------
# ? PRMS forcing (READ FROM CSV)  <<< ONLY NECESSARY CHANGE IS HERE
# -----------------------------------------------------------------------------
START_DATE = "2000-01-01"

PPT_CSV = os.path.join(WORKSPACE, "v_catch_ppt.csv")
if not os.path.isfile(PPT_CSV):
    raise FileNotFoundError(f"Missing precipitation CSV file: {PPT_CSV}")

ppt_df = pd.read_csv(PPT_CSV)

# Expect exactly two columns: day (1..NDAYS), precip (mm/day)
required_cols = {"day", "precip"}
if not required_cols.issubset(set(ppt_df.columns)):
    raise ValueError(f"{PPT_CSV} must contain columns: {required_cols}")

ppt_df = ppt_df.sort_values("day")
days = ppt_df["day"].astype(int).to_numpy()

# Must be 1..NDAYS sequential
if not np.array_equal(days, np.arange(1, len(days) + 1)):
    raise ValueError("Day column must be sequential starting at 1 (1..NDAYS)")

NDAYS = len(days)
DATES = pd.date_range(START_DATE, periods=NDAYS, freq="D")

# Precip in mm/day
PPT_MM = ppt_df["precip"].to_numpy(dtype=float)

# Temperatures (unchanged)
TMIN_C = 10.0
TMAX_C = 15.0
# -----------------------------------------------------------------------------
# END OF PRECIP-FROM-CSV CHANGE
# -----------------------------------------------------------------------------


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
    "strhc1": HK / 10.0,
    "min_slope": 1.0e-4,
    "const": 86400.0,
    "dleak": 1.0e-4,
    "transroute": True,
    "irtflg": 1,
    "numtim": 1,
    "weight": 1.0,
    "flwtol": 1.0e-6,
    "layer_index": 0,   # Python zero-based layer index; 0 = MODFLOW layer 1
}




# -----------------------------------------------------------------------------
# GAGE (GAG) settings: stream gage on last reach of the only SFR segment
# -----------------------------------------------------------------------------
GAGE_PKG_UNIT = 91          # unit number for the GAGE package input file in the name file
GAGE_OUT_UNIT = 201         # unit number for the gage OUTPUT file (must be unique)
GAGE_OUTTYPE = 4            # 0 = standard listing for stream gage output
GAGE_SEG = 1                # only one segment in this test problem
GAGE_INFILE = f"{MODELNAME}.gage"
GAGE_OUTFILE = f"output/{MODELNAME}.gag1.go"   # gage output file name (created by MODFLOW)

# -----------------------------------------------------------------------------
# HRU topo
# -----------------------------------------------------------------------------
HRU_LAT_DEG = 33.7
MIN_HRU_SLOPE_DEG = 0.01


# -----------------------------------------------------------------------------
# Diagnostics
# -----------------------------------------------------------------------------
CASCADE_TOL = 1.0e-6


# -----------------------------------------------------------------------------
# SMS SOLVER SETTINGS (EXACTLY AS REQUESTED)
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


def build_daily_prms_dataframe():
    return pd.DataFrame({
        "Year": DATES.year,
        "Month": DATES.month,
        "Day": DATES.day,
        "Hour": 0,
        "Minute": 0,
        "Second": 0,
        "tmax_0": np.full(NDAYS, TMAX_C, dtype=float),
        "tmin_0": np.full(NDAYS, TMIN_C, dtype=float),
        "precip_0": PPT_MM.astype(float),
        "Date": DATES.strftime("%Y-%m-%d"),
    })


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


def order_path_upstream_to_downstream(path_rc, dem):
    """Ensure reach 1 is farthest upstream (highest STRTOP)."""
    if len(path_rc) < 2:
        return path_rc
    z0 = float(dem[path_rc[0][0], path_rc[0][1]])
    z1 = float(dem[path_rc[-1][0], path_rc[-1][1]])
    if z0 < z1:
        return list(reversed(path_rc))
    return path_rc


def rewrite_sfr_file_exact(sfr_path, sfr_cfg, nreach, nss):
    """
    Rewrite the SFR file header exactly as required by this MODFLOW-USG build.

    Desired header form:

    # SFR package for MODFLOW-USG generated by Flopy 3.9.5
    REACHINPUT TRANSROUTE
    -NREACH NSS 0 0 CONST DLEAK 0 0 ISFROPT IRTFLG NUMTIM WEIGHT FLWTOL

    Only the header lines are rewritten; the rest of the SFR file
    reach and segment data are preserved exactly as FloPy wrote them.

    All values come from the single SFR_CONFIG dictionary.
    """
    if not os.path.isfile(sfr_path):
        raise FileNotFoundError(f"SFR file not found: {sfr_path}")

    with open(sfr_path, "r") as f:
        lines = f.readlines()

    if not lines:
        raise ValueError(f"SFR file is empty: {sfr_path}")

    # Find first non-comment, non-blank line.
    i0 = None
    for i, ln in enumerate(lines):
        s = ln.strip()
        if s and not s.startswith("#"):
            i0 = i
            break

    if i0 is None:
        raise ValueError(f"No SFR data lines found in file: {sfr_path}")

    first_data_line = lines[i0].strip().upper()

    # If FloPy already wrote an Item 1a keyword line, then Item 1c is next line.
    # Otherwise, the first data line is Item 1c.
    if first_data_line.startswith("REACHINPUT") or "TRANSROUTE" in first_data_line:
        i1c = i0 + 1
    else:
        i1c = i0

    if i1c >= len(lines):
        raise ValueError(f"Could not locate SFR Item 1c line in file: {sfr_path}")

    # Build exact Item 1a.
    if sfr_cfg["transroute"]:
        item1a = "REACHINPUT TRANSROUTE\n"
    else:
        item1a = "REACHINPUT\n"

    # Build exact Item 1c.
    #
    # Format:
    # NSTRM NSS NSFRPAR NPARSEG CONST DLEAK ISTCB1 ISTCB2 ISFROPT
    # If TRANSROUTE is active, append:
    # IRTFLG NUMTIM WEIGHT FLWTOL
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

    # Preserve initial comments, replace SFR header, preserve all remaining
    # reach and segment data from FloPy.
    new_lines = lines[:i0] + [item1a, item1c] + lines[i1c + 1:]

    with open(sfr_path, "w", newline="\n") as f:
        f.writelines(new_lines)

    print(f"Rewrote SFR header exactly: {sfr_path}")
    print(f"   Item 1a: {item1a.strip()}")
    print(f"   Item 1c: {item1c.strip()}")


def uzf_surface(notch_path=None):
    """Land-surface UZF properties written to uzf.csv. One layer, every cell active."""
    shape = (NROW, NCOL)
    return {
        "iuzfbnd": np.ones(shape, dtype=int),
        "vks": np.full(shape, VKA, dtype=float),
        "eps": np.full(shape, UZF_EPS, dtype=float),
        "thts": np.full(shape, UZF_THTS, dtype=float),
        "thtr": np.full(shape, UZF_THTR, dtype=float),
        "thti": np.full(shape, UZF_THTI, dtype=float),
    }


# D8 encoding
_D8 = [
    (0,  1,   1),
    (1,  1,   2),
    (1,  0,   4),
    (1, -1,   8),
    (0, -1,  16),
    (-1, -1,  32),
    (-1, 0,  64),
    (-1, 1, 128),
]


def fix_undefined_flowdirs(flow_dir, dem, outlet_rc):
    nrow, ncol = dem.shape
    out_r, out_c = outlet_rc
    fd = flow_dir.copy()

    for r in range(nrow):
        for c in range(ncol):
            if fd[r, c] != -1:
                continue

            z0 = dem[r, c]
            best_code = None
            best_drop = -np.inf

            for dr, dc, code in _D8:
                rr, cc = r + dr, c + dc
                if rr < 0 or rr >= nrow or cc < 0 or cc >= ncol:
                    continue
                drop = z0 - dem[rr, cc]
                if drop > best_drop:
                    best_drop = drop
                    best_code = code

            if best_drop > 0 and best_code is not None:
                fd[r, c] = best_code
            else:
                dr = 1 if out_r > r else (-1 if out_r < r else 0)
                dc = 1 if out_c > c else (-1 if out_c < c else 0)
                code = None
                for ddr, ddc, ccode in _D8:
                    if ddr == dr and ddc == dc:
                        code = ccode
                        break
                fd[r, c] = 1 if code is None else code

    return fd


def build_sfr2_from_path(dem, path, sfr_cfg):
    """Build a single-segment SFR network from a reach path."""
    nrow, ncol = dem.shape
    nreach = len(path)

    reach_data = flopy.modflow.ModflowSfr2.get_empty_reach_data(nreach)
    seg_rec = flopy.modflow.ModflowSfr2.get_empty_segment_data(1)
    irunbnd = np.zeros((nrow, ncol), dtype=int)

    rchlen = float(DY)

    for irch, (r, c) in enumerate(path, start=1):
        irunbnd[r, c] = irch

        reach_data["k"][irch - 1] = sfr_cfg["layer_index"]
        reach_data["i"][irch - 1] = r
        reach_data["j"][irch - 1] = c
        reach_data["iseg"][irch - 1] = 1
        reach_data["ireach"][irch - 1] = irch

        if "node" in reach_data.dtype.names:
            reach_data["node"][irch - 1] = r * ncol + c + 1

        reach_data["rchlen"][irch - 1] = rchlen
        reach_data["strtop"][irch - 1] = dem[r, c]
        reach_data["strthick"][irch - 1] = sfr_cfg["strthick"]
        reach_data["strhc1"][irch - 1] = sfr_cfg["strhc1"]

        if irch < nreach:
            r2, c2 = path[irch]
            slp = (dem[r, c] - dem[r2, c2]) / rchlen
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

    channel_geometry_data = {
        1: {
            "width": sfr_cfg["width_m"],
            "roughch": sfr_cfg["manning_n"],
        }
    }

    return reach_data, seg_rec, irunbnd, channel_geometry_data


def build_d4_cascades_many_to_many(dem, active, irunbnd, stream_seg_id=1, tol=1.0e-12):
    nrow, ncol = dem.shape
    nhru = nrow * ncol
    hru_id = (np.arange(nhru).reshape((nrow, ncol)) + 1).astype(int)
    hru_id[active == 0] = 0

    nbrs = [(-1, 0), (1, 0), (0, -1), (0, 1)]
    up, down, pct, segdown = [], [], [], []

    for r in range(nrow):
        for c in range(ncol):
            if active[r, c] == 0:
                continue
            hu = int(hru_id[r, c])
            if int(irunbnd[r, c]) > 0:
                up.append(hu); down.append(0); pct.append(1.0); segdown.append(int(stream_seg_id))
                continue

            z0 = float(dem[r, c])
            hru_cands, hru_w = [], []
            strm_cands, strm_w = [], []
            all_nbrs = []

            for dr, dc in nbrs:
                rr, cc = r + dr, c + dc
                if rr < 0 or rr >= nrow or cc < 0 or cc >= ncol:
                    continue
                if active[rr, cc] == 0:
                    continue

                z1 = float(dem[rr, cc])
                dist = DY if dr != 0 else DX
                dz = z0 - z1
                is_stream = int(irunbnd[rr, cc]) > 0
                all_nbrs.append((z1, is_stream, rr, cc, dist))

                if dz > tol:
                    wgt = dz / dist
                    if is_stream:
                        strm_cands.append((rr, cc))
                        strm_w.append(wgt)
                    else:
                        hru_cands.append((rr, cc))
                        hru_w.append(wgt)

            if hru_cands:
                w = np.asarray(hru_w, dtype=float)
                fracs = w / w.sum()
                for (rr, cc), f in zip(hru_cands, fracs):
                    up.append(hu)
                    down.append(int(hru_id[rr, cc]))
                    pct.append(float(f))
                    segdown.append(0)

            elif strm_cands:
                w = np.asarray(strm_w, dtype=float)
                fracs = w / w.sum()
                for (_rr, _cc), f in zip(strm_cands, fracs):
                    up.append(hu)
                    down.append(0)
                    pct.append(float(f))
                    segdown.append(int(stream_seg_id))

            else:
                if not all_nbrs:
                    up.append(hu); down.append(0); pct.append(1.0); segdown.append(int(stream_seg_id))
                    continue

                all_nbrs.sort(key=lambda t: (t[0], 1 if t[1] else 0))
                z1, is_stream, rr, cc, _dist = all_nbrs[0]

                up.append(hu)
                if is_stream:
                    down.append(0)
                    segdown.append(int(stream_seg_id))
                else:
                    down.append(int(hru_id[rr, cc]))
                    segdown.append(0)
                pct.append(1.0)

    return (np.array(up, int), np.array(down, int), np.array(pct, float), np.array(segdown, int))


def check_fraction_sums(hru_up_id, hru_pct_up, active, tol=1e-6):
    active_hrus = np.where(active.ravel() == 1)[0] + 1
    for hru in active_hrus:
        idx = np.where(hru_up_id == hru)[0]
        s = float(hru_pct_up[idx].sum())
        if not np.isclose(s, 1.0, atol=tol):
            raise ValueError(f"HRU {hru}: cascade fractions sum to {s}")
    print("Cascade fraction diagnostic PASSED.")


def restore_output_paths_in_control(model_ws, modelname):
    """Put budget and log files back under output/ after the control writer."""
    path = os.path.join(model_ws, f"{modelname}_cont.control")
    replacements = {
        f"{modelname}_csv_output.csv": f"output/{modelname}_csv_output.csv",
        f"{modelname}_gsflow_output.out": f"output/{modelname}_gsflow_output.out",
        f"{modelname}_model_output.out": "output/prms.out",
    }
    with open(path, "r") as handle:
        lines = handle.readlines()
    for index, line in enumerate(lines):
        replacement = replacements.get(line.strip())
        if replacement is not None:
            lines[index] = replacement + "\n"
    with open(path, "w", newline="\n") as handle:
        handle.writelines(lines)


def ensure_control_record(control_obj, name, values):
    try:
        existing = control_obj.get_values(name)
    except Exception:
        existing = None
    if existing is None:
        control_obj.add_record(name, values=values)
    else:
        control_obj.set_values(name, values=values)


def set_dimension_record(params, dim_name, value_int):
    try:
        params.remove_record(dim_name)
    except Exception:
        pass
    params.add_record(name=dim_name, values=[int(value_int)], dimensions=None, datatype=1)


def set_or_add_hru_param(params, name, values_1d, datatype=2):
    arr = np.asarray(values_1d)
    if datatype == 1:
        arr = arr.astype(int)
        values_out = arr.tolist()
    else:
        arr = arr.astype(float)
        values_out = arr.tolist()

    try:
        params.set_values(name, values_out)
        return
    except Exception:
        pass

    try:
        params.remove_record(name)
    except Exception:
        pass

    params.add_record(
        name=name,
        values=values_out,
        dimensions=[("nhru", len(arr))],
        datatype=datatype
    )


def write_exact_sms_file(model_ws, modelname):
    sms_path = os.path.join(model_ws, f"{modelname}.sms")
    with open(sms_path, "w") as f:
        f.write(SMS_LINE1.strip() + "\n")
        f.write(SMS_LINE2.strip() + "\n")
        f.write(SMS_LINE3.strip() + "\n")
    print(f"Wrote SMS solver file: {sms_path}")
def make_namefile_paths_relative(model_ws, modelname):
    nam_path = os.path.join(model_ws, f"{modelname}.nam")

    with open(nam_path, "r") as f:
        lines = f.readlines()

    new_lines = []

    for line in lines:
        parts = line.strip().split()

        if len(parts) >= 3:

            package = parts[0]
            unit = parts[1]
            filename = os.path.basename(parts[2])
            if package.upper() in ("LIST", "DATA", "DATA(BINARY)"):
                filename = "output/" + filename

            remainder = ""
            if len(parts) > 3:
                remainder = " " + " ".join(parts[3:])

            line = f"{package:<14}{unit:>5}  {filename}{remainder}\n"

        new_lines.append(line)

    with open(nam_path, "w") as f:
        f.writelines(new_lines)

    print(f"Converted name file paths to relative paths: {nam_path}")

def ensure_sms_in_namefile(model_ws, modelname, sms_unit=90):
    nam_path = os.path.join(model_ws, f"{modelname}.nam")
    sms_name = f"{modelname}.sms"

    with open(nam_path, "r") as f:
        txt = f.read()

    if any(line.strip().lower().startswith("sms ") for line in txt.splitlines()):
        return

    with open(nam_path, "a") as f:
        f.write(f"SMS {sms_unit} {sms_name}\n")
    print(f"Ensured SMS entry in name file: {nam_path}")
def force_add_prms_param(params, name, values, datatype):
    try:
        params.remove_record(name)
    except Exception:
        pass

    params.add_record(
        name=name,
        values=values.tolist(),
        dimensions=[("nhru", len(values))],
        datatype=datatype
    )
def ensure_gage_in_namefile(model_ws, modelname,
                            gage_pkg_unit, gage_file,
                            out_unit, out_file):
    """
    Ensure MODFLOW name file has:
      - GAGE <gage_pkg_unit> <gage_file>
      - DATA <out_unit> <out_file>
    Required so MODFLOW/USG actually opens the gage output file.
    """
    nam_path = os.path.join(model_ws, f"{modelname}.nam")

    with open(nam_path, "r") as f:
        lines = f.read().splitlines()

    # Detect existing entries
    has_gage = any(ln.strip().lower().startswith("gage ") for ln in lines)
    has_data = any((ln.strip().lower().startswith("data ") and
                    ln.strip().split()[1] == str(out_unit)) for ln in lines if ln.strip())

    new_lines = []
    if not has_gage:
        new_lines.append(f"GAGE {gage_pkg_unit} {gage_file}")
    if not has_data:
        new_lines.append(f"DATA {out_unit} {out_file}")

    if new_lines:
        with open(nam_path, "a") as f:
            for ln in new_lines:
                f.write(ln + "\n")
        print(f"Ensured GAGE/DATA entries in name file: {nam_path}")
# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
if __name__ == "__main__":

    print(f"Grid size: NROW={NROW}, NCOL={NCOL}, DX={DX} m, DY={DY} m, LX={LX} m, LY={LY} m")
    print(f"Loaded precip from: {PPT_CSV}  (NDAYS={NDAYS}, total(mm)={PPT_MM.sum():.6f})")

    delr = np.full(NCOL, DX, dtype=float)
    delc = np.full(NROW, DY, dtype=float)

    grid0 = StructuredGrid(delr=delr, delc=delc)
    dem = build_dem(grid0.xcellcenters, grid0.ycellcenters)
    botm = (dem - THICKNESS).reshape((1, NROW, NCOL))
    grid = StructuredGrid(delr=delr, delc=delc, top=dem, botm=botm)

    hru_type = np.ones((NROW, NCOL), dtype=int)
    watershed = np.ones((NROW, NCOL), dtype=int)

    notch_path = build_notch_path(watershed, grid.xcellcenters)
    notch_path = order_path_upstream_to_downstream(notch_path, dem)

    reach_data, seg_rec, irunbnd, channel_geometry_data = build_sfr2_from_path(
        dem,
        notch_path,
        SFR_CONFIG
    )
    nreach = len(reach_data)
    nss = 1

    # ---------------- MODFLOW ----------------
    ml = flopy.mfusg.MfUsg(MODELNAME, model_ws=WORKSPACE, structured=True, exe_name=EXE_NAME)
    strt = 0.0

    flopy.modflow.ModflowDis(
        ml, nlay=1, nrow=NROW, ncol=NCOL,
        delr=delr, delc=delc,
        top=dem, botm=botm,
        nper=1,
        perlen=[float(NDAYS)],
        nstp=[int(NDAYS)],
        steady=[False],
        itmuni=4, lenuni=2
    )
    flopy.modflow.ModflowBas(ml, ibound=watershed, strt=strt)

    flopy.mfusg.MfUsgLpf(
        ml,
        ipakcb=CBC_UNIT,
        laytyp=[4],
        laywet=[0],
        iwdflg=0,
        hk=np.full((1, NROW, NCOL), HK, dtype=float),
        vka=np.full((1, NROW, NCOL), VKA, dtype=float),
        ss=np.full((1, NROW, NCOL), SS, dtype=float),
        sy=np.full((1, NROW, NCOL), SY, dtype=float),
        storagecoefficient=False
    )

    # ---------------- MODFLOW SFR2 ----------------
    sfr_options = ["REACHINPUT"]
    if SFR_CONFIG["transroute"]:
        sfr_options.append("TRANSROUTE")

    segment_data = {0: seg_rec}
    dataset_5 = {0: [nss, 0, 0]}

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
    # ---------------- GAGE (GAG) package for SFR: gage on LAST reach of segment 1 ----------------
    last_reach = int(nreach)  # last reach index for segment 1 (your only segment)
    gage_data = [[GAGE_SEG, last_reach, GAGE_OUT_UNIT, GAGE_OUTTYPE]]  # GAGESEG GAGERCH UNIT OUTTYPE

    # filenames list length must be numgage + 1: [input_gage_file, output_file_for_gage1]
    gage_filenames = [GAGE_INFILE, GAGE_OUTFILE]

    flopy.modflow.ModflowGage(
        ml,
        numgage=1,
        gage_data=gage_data,
        unitnumber=GAGE_PKG_UNIT,
        filenames=gage_filenames
    )

    print(
        f"? Added GAGE package: segment={GAGE_SEG}, reach={last_reach}, outunit={GAGE_OUT_UNIT}, outtype={GAGE_OUTTYPE}")
    print(f"   GAGE input file:  {os.path.join(WORKSPACE, GAGE_INFILE)}")
    print(f"   GAGE output file: {os.path.join(WORKSPACE, GAGE_OUTFILE)}")

    # Cell-based UZF replaces RCH. The file is written after the name file.
    # Define stress period data to PRINT BUDGET every daily time step
    # (0, i) represents (stress period 0, time step i)
    oc_spd = {}
    for i in range(int(NDAYS)):
        oc_spd[(0, i)] = ["save budget","print budget", "save head"]

    flopy.modflow.ModflowOc(ml, stress_period_data=oc_spd, compact=True)

    # ---------------- Cascades / PRMS builder ----------------
    outlet_rc = (NROW - 1, NCOL // 2)
    fa0 = FlowAccumulation(dem, grid.xcellcenters, grid.ycellcenters, hru_type=hru_type, verbose=False)
    flow_dir = fa0.flow_directions(dijkstra=True)
    flow_dir = fix_undefined_flowdirs(flow_dir, dem, outlet_rc)

    fa = FlowAccumulation(dem, grid.xcellcenters, grid.ycellcenters,
                          hru_type=hru_type, flow_dir_array=flow_dir, verbose=False)
    fa.define_watershed([outlet_rc], grid, fmt="rowcol")
    flow_acc = fa.flow_accumulation()

    strm_obj = fa.make_streams(flow_dir, flow_acc, threshold=1)
    strm_obj.reach_data = reach_data
    strm_obj.segment_data = seg_rec
    strm_obj.irunbnd = irunbnd

    casc_tmp = fa.get_cascades(strm_obj)

    prmsbuild = PrmsBuilder(strm_obj, casc_tmp, grid, dem.ravel(),
                            hru_type=watershed, hru_subbasin=watershed)
    params = prmsbuild.build()
    #nhru = params.dimensions["nhru"]
## add new parameters
    nhru = NROW * NCOL
    # this next variable is for the new linear drainage approach
    force_add_prms_param(params, "grav_lincoef", np.full(nhru, 0.02), datatype=2)

    ntemp = 1
    set_dimension_record(params, "nsegment", int(nss))
    set_dimension_record(params, "nreach", int(nreach))

    dz_drow, dz_dcol = np.gradient(dem, DY, DX)
    slope_rad = np.arctan(np.sqrt(dz_drow**2 + dz_dcol**2))
    hru_slope_deg = np.maximum(np.degrees(slope_rad), MIN_HRU_SLOPE_DEG)
    aspect_rad = np.arctan2(dz_drow, -dz_dcol)
    hru_aspect_deg = (90.0 - np.degrees(aspect_rad)) % 360.0

    set_or_add_hru_param(params, "hru_slope", hru_slope_deg.ravel(), datatype=2)
    set_or_add_hru_param(params, "hru_aspect", hru_aspect_deg.ravel(), datatype=2)
    set_or_add_hru_param(params, "hru_lat", np.full(nhru, HRU_LAT_DEG), datatype=2)
    set_or_add_hru_param(params, "hru_elev", dem.ravel(), datatype=2)

    set_or_add_hru_param(params, "srain_intcp", np.zeros(nhru), datatype=2)
    set_or_add_hru_param(params, "wrain_intcp", np.zeros(nhru), datatype=2)
    set_or_add_hru_param(params, "snow_intcp",  np.zeros(nhru), datatype=2)
    set_or_add_hru_param(params, "hru_percent_imperv", np.zeros(nhru), datatype=2)

    # Suppress ET everywhere
    set_or_add_hru_param(params, "jh_coef_hru", np.zeros(nhru), datatype=2)
    set_or_add_hru_param(params, "transp_beg", np.full(nhru, 366), datatype=1)
    set_or_add_hru_param(params, "transp_end", np.full(nhru, 0), datatype=1)

    set_or_add_hru_param(params, "carea_max", np.full(nhru, 1.0e-6), datatype=2)
    set_or_add_hru_param(params, "smidx_coef", np.full(nhru, 1.0e-6), datatype=2)
    set_or_add_hru_param(params, "smidx_exp", np.full(nhru, 0.2), datatype=2)

    set_or_add_hru_param(params, "soil2gw_max", np.full(nhru, 60.0), datatype=2)

    set_or_add_hru_param(params, "slowcoef_lin", np.full(nhru, 0.01), datatype=2)
    set_or_add_hru_param(params, "slowcoef_sq", np.full(nhru, 0.08), datatype=2)
    set_or_add_hru_param(params, "ssr2gw_rate", np.full(nhru, 1.0), datatype=2)
    set_or_add_hru_param(params, "ssr2gw_exp", np.full(nhru, 1.0), datatype=2)

    set_or_add_hru_param(params, "fastcoef_lin", np.full(nhru, 0.01), datatype=2)
    set_or_add_hru_param(params, "fastcoef_sq", np.full(nhru, 0.10), datatype=2)

    # Capillary/gravity init + sizes
    set_or_add_hru_param(params, "soil_moist_max", np.full(nhru, 0.01), datatype=2)
    set_or_add_hru_param(params, "soil_moist_max_frac", np.full(nhru, 1.0), datatype=2)
    set_or_add_hru_param(params, "soil_moist_init_frac", np.full(nhru, 1.0), datatype=2)
    set_or_add_hru_param(params, "soil_rechr_init_frac", np.full(nhru, 0.0), datatype=2)
    set_or_add_hru_param(params, "soil_rechr_max_frac", np.full(nhru, 0.05), datatype=2)
    set_or_add_hru_param(params, "ssstor_init_frac", np.full(nhru, 0.0), datatype=2)

    set_or_add_hru_param(params, "sat_threshold", np.full(nhru, 999.0), datatype=2)
    set_or_add_hru_param(params, "pref_flow_den", np.zeros(nhru), datatype=2)
    set_or_add_hru_param(params, "pref_flow_infil_frac", np.zeros(nhru), datatype=2)

    params.add_record(name="tsta_elev",values=[500.0],dimensions=[("ntemp", ntemp)],datatype=2)
    set_or_add_hru_param(params, "tmax_allrain_offset", np.zeros(nhru), datatype=2)

    # Cascades explicit
    hru_up, hru_down, hru_pct, hru_segdown = build_d4_cascades_many_to_many(dem, watershed, irunbnd)
    ncascade = len(hru_up)
    set_dimension_record(params, "ncascade", ncascade)

    for name in ("hru_up_id", "hru_down_id", "hru_pct_up", "hru_strmseg_down_id"):
        try:
            params.remove_record(name)
        except Exception:
            pass

    params.add_record("hru_up_id", hru_up.tolist(), [("ncascade", ncascade)], 1)
    params.add_record("hru_down_id", hru_down.tolist(), [("ncascade", ncascade)], 1)
    params.add_record("hru_pct_up", hru_pct.tolist(), [("ncascade", ncascade)], 2)
    params.add_record("hru_strmseg_down_id", hru_segdown.tolist(), [("ncascade", ncascade)], 1)

    check_fraction_sums(hru_up, hru_pct, watershed, tol=CASCADE_TOL)

    # --- BUILD PRMS DATA AND CONTROL OBJECT ---
    prmsdata = PrmsData(data_df=build_daily_prms_dataframe())
    control = ControlFileBuilder().build(MODELNAME, params, ml)

    # Set print_freq to 8 to output summaries every daily time step [4]
    ensure_control_record(control, "print_freq", [1])
    # Set print_type to 1 to generate the standardized Water-balance report [6, 7]
    # This report includes basin-weighted average Precip, ET, Storage, and Streamflow.
    ensure_control_record(control, "print_type", [1])
    # This next variable activate a linear reservoir drainage.
    #ensure_control_record(control, "capgrav_fill_flag", [1])

    # NHRU CSV OUTPUT
    ensure_control_record(control, "nhruOutON_OFF", [1])
    ensure_control_record(control, "nhruOut_freq", [1])
    ensure_control_record(control, "nhruOutVars", [3])
    ensure_control_record(control, "nhruOutVar_names",
                          ["upslope_hortonian", "upslope_dunnianflow", "upslope_interflow"])
    ensure_control_record(control, "nhruOutBaseFileName", ["output/nhru_summary_"])
    # ------------------------------------------------------------------
    # STATVAR OUTPUT: stream + basin runoff and interflow
    # ------------------------------------------------------------------
    ensure_control_record(control, "statvar_flag", [1])
    ensure_control_record(control, "statvar_freq", [1])
    ensure_control_record(
        control,
        "statvar_names",
        [
            "seginc_sroff",  # surface runoff delivered to streams
            "seginc_ssflow",  # interflow delivered to streams
            "basin_sroff",  # basin-wide surface runoff
            "basin_ssflow",  # basin-wide interflow
        ]
    )
    ensure_control_record(control, "statvar_file", [f"output/{MODELNAME}.statvar"])

    st = DATES[0]
    en = DATES[-1]

    ensure_control_record(control, "modflow_name", [f"{MODELNAME}.nam"])
    ensure_control_record(control, "model_mode", ["GSFLOW5"])
    ensure_control_record(control, "dprst_flag", [0])
    ensure_control_record(control, "data_file", [f"{MODELNAME}_dat.data"])

    ensure_control_record(control, "start_time", [st.year, st.month, st.day, 0, 0, 0])
    ensure_control_record(control, "end_time",   [en.year, en.month, en.day, 0, 0, 0])
    ensure_control_record(control, "modflow_time_zero", [st.year, st.month, st.day, 0, 0, 0])
    ensure_control_record(control, "zero_potet_flag", [1])
    ensure_control_record(control, "snow_flag", [0])

    ensure_control_record(control, "cascadegw_flag", [2])
    ensure_control_record(control, "srunoff_module", ["srunoff_smidx"])
    ensure_control_record(control, "transp_module", ["transp_tindex"])
    ensure_control_record(control, "et_module", ["potet_jh"])
    # ------------------------------------------------------------------
    # GSFLOW-USG "SUMMARY VOLUMETRIC BUDGET FOR GSFLOW" table control
    # ------------------------------------------------------------------
    # Turn on GSFLOW Water-Budget File reporting
    ensure_control_record(control, "gsf_rpt", [1])

    # Write the GSFLOW volumetric budget table every day (default is 7)
    ensure_control_record(control, "rpt_days", [1])

    # Name of the file that receives the "SUMMARY VOLUMETRIC BUDGET FOR GSFLOW" tables
    ensure_control_record(control, "csv_output_file", [f"output/{MODELNAME}_csv_output.csv"])
    ensure_control_record(control, "gsflow_output_file", [f"output/{MODELNAME}_gsflow_output.out"])
    ensure_control_record(control, "model_output_file", ["output/prms.out"])

    prms = PrmsModel(control, parameters=params, data=prmsdata)
    gsf = GsflowModel(control=control, prms=prms, mf=ml)

    gsf.write_input(basename=MODELNAME, workspace=WORKSPACE)
    restore_output_paths_in_control(WORKSPACE, MODELNAME)

    make_namefile_paths_relative(
        WORKSPACE,
        MODELNAME
    )

    vcatch_database.write_cell_uzf(
        os.path.join(WORKSPACE, f"{MODELNAME}.uzf"),
        nlay=NLAY,
        nrow=NROW,
        ncol=NCOL,
        iuzfbnd=np.ones((NLAY, NROW, NCOL), dtype=int),
        vks=np.full((NLAY, NROW, NCOL), VKA, dtype=float),
        finf=[np.zeros((NLAY, NROW, NCOL), dtype=float)],
        thtr=UZF_THTR,
        thts=UZF_THTS,
        thti=UZF_THTI,
        eps=UZF_EPS,
        surfdep=UZF_SURFDEP,
    )
    vcatch_database.use_cell_uzf_package(WORKSPACE, MODELNAME)
    print(f"Wrote cell-based UZF: {os.path.join(WORKSPACE, MODELNAME + '.uzf')}")

    sfr_file = os.path.join(WORKSPACE, f"{MODELNAME}.sfr")
    rewrite_sfr_file_exact(
        sfr_file,
        SFR_CONFIG,
        nreach=nreach,
        nss=nss
    )

    write_exact_sms_file(WORKSPACE, MODELNAME)
    ensure_sms_in_namefile(WORKSPACE, MODELNAME, sms_unit=90)
    ensure_gage_in_namefile(
        WORKSPACE, MODELNAME,
        gage_pkg_unit=GAGE_PKG_UNIT,
        gage_file=GAGE_INFILE,
        out_unit=GAGE_OUT_UNIT,
        out_file=GAGE_OUTFILE
    )

    gage_specs = vcatch_database.make_gage_specs(
        notch_path,
        grid.xcellcenters,
        grid.ycellcenters,
        segment=GAGE_SEG,
        outtype=GAGE_OUTTYPE,
        first_unit=GAGE_OUT_UNIT,
        output_paths=os.path.join(WORKSPACE, GAGE_OUTFILE),
        outlet_long_name="Groundwater-recharge UZF outlet",
    )
    database_kwargs = dict(
        db_dir=os.path.join(WORKSPACE, "database"),
        nrow=NROW,
        ncol=NCOL,
        delr=delr,
        delc=delc,
        top=dem,
        botm=botm,
        ibound=watershed,
        hk=np.full((NLAY, NROW, NCOL), HK, dtype=float),
        vka=np.full((NLAY, NROW, NCOL), VKA, dtype=float),
        ss=np.full((NLAY, NROW, NCOL), SS, dtype=float),
        sy=np.full((NLAY, NROW, NCOL), SY, dtype=float),
        x_centers=grid.xcellcenters,
        y_centers=grid.ycellcenters,
        hru_elev=dem,
        hru_type=watershed,
        hru_subbasin=watershed,
        hru_lat=np.full((NROW, NCOL), HRU_LAT_DEG),
        irunbnd=irunbnd,
        uzf=uzf_surface(notch_path),
        reach_data=reach_data,
        seg_rec=seg_rec,
        sfr_cfg=SFR_CONFIG,
        gage_specs=gage_specs,
        start_date=START_DATE,
    )
    vcatch_database.write_model_database(**database_kwargs, include_flows=False)

    print("\n? Inputs written to:", WORKSPACE)
    print(f'Run command will be: "{EXE_NAME}" "{MODELNAME}_cont.control"')

    control_file = os.path.join(WORKSPACE, f"{MODELNAME}_cont.control")

    if not os.path.isfile(EXE_PATH):
        raise FileNotFoundError(f"Could not find executable at: {EXE_PATH}")
    if not os.path.isfile(control_file):
        raise FileNotFoundError(f"Could not find control file at: {control_file}")

    print("\n? Running GSFLOW-USG ...")
    os.makedirs(os.path.join(WORKSPACE, "output"), exist_ok=True)
    result = subprocess.run(
        [EXE_NAME, os.path.basename(control_file)],
        executable=os.path.abspath(EXE_PATH),
        cwd=WORKSPACE,
        capture_output=True,
        text=True
    )

    print("\n--- GSFLOW-USG STDOUT ---")
    print(result.stdout)

    print("\n--- GSFLOW-USG STDERR ---")
    print(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(f"GSFLOW-USG exited with return code {result.returncode}")

    print("\n? Model run completed successfully.")
    vcatch_database.write_model_database(
        **database_kwargs, include_flows=True, missing_gages="error"
    )
    vcatch_database.refresh_scenario(
        WORKSPACE,
        "V-catchment groundwater recharge with by-cell UZF: GSFLOW-USG and USG-only",
    )