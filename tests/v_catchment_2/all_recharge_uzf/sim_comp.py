import os
import sys
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

try:
    import flopy
    from flopy.utils.binaryfile import CellBudgetFile
except ImportError:
    raise ImportError(
        "FloPy is required to read the CBC files and MFUSG input files. "
        "Install it in this environment with: pip install flopy"
    )

# ---------------------------------------------------------------------
# Paths
# Same comparison as all_recharge. This folder uses cell-based UZF.
# ---------------------------------------------------------------------
WORKSPACE = os.path.dirname(os.path.abspath(__file__))
USG_ONLY_WORKSPACE = os.path.join(WORKSPACE, "usg_only")

GSFLOW_NAMEFILE = "vcatch2.nam"
USG_ONLY_NAMEFILE = "vcatch2.nam"

OUT = os.path.join(WORKSPACE, "output")
USG_OUT = os.path.join(USG_ONLY_WORKSPACE, "output-test")

file_sfr = os.path.join(OUT, "vcatch2.gag1.go")

# USG-only streamflow should be read from the SFR gage output
# for the last reach.
file_usg = os.path.join(USG_OUT, "vcatch2.gag40.go")

file_budget_csv = os.path.join(OUT, "vcatch2_csv_output.csv")

file_cbc_gsflow = os.path.join(OUT, "vcatch2.cbc")
file_cbc_usg = os.path.join(USG_OUT, "vcatch2.cbc")

usg_gage_pattern = os.path.join(USG_OUT, "vcatch2.gag*.go")

output_path = os.path.join(OUT, "flow_and_storage_first100days.png")

# ---------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------
MAX_DAY = 100.0

SECONDS_PER_DAY = 86400.0
M3_TO_FT3 = 35.3146667
M3DAY_TO_CFS = M3_TO_FT3 / SECONDS_PER_DAY
M3DAY_TO_M3S = 1.0 / SECONDS_PER_DAY

# Storage volumes from the MODFLOW/GSFLOW-USG model geometry and CBC
# are in native model length units cubed. This model is in meters,
# so storage volumes are converted from cubic meters to cubic feet.
STORAGE_M3_TO_FT3 = M3_TO_FT3

# GSFLOW-USG groundwater layer in the CBC output.
GSFLOW_GW_LAYER = 1

# USG-only structured model layer definitions.
# Layer 1 = unsaturated-zone storage.
# Layer 2 = groundwater storage.
USG_UNSAT_LAYER = 1
USG_GW_LAYER = 2

# MODFLOW CBC STORAGE is a change-in-storage term.
# Your diagnostics showed negative CBC STORAGE when physical storage increases.
CBC_STORAGE_TO_VOLUME_CHANGE_SIGN = -1.0

# You stated USG-only layer 1 initial storage is zero.
USG_INITIAL_UNSAT_STORAGE = 0.0

# USG-only gage StreamStorage is assumed to be a storage-change term.
# If StreamStorage is already absolute storage, set this to False.
USG_GAGE_STORAGE_IS_CHANGE = True

# ---------------------------------------------------------------------
# Read stream gage output
# ---------------------------------------------------------------------
def read_gage_file(filepath):
    if not os.path.isfile(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    df = pd.read_csv(
        filepath,
        sep=r"\s+",
        skiprows=2,
        header=None,
        engine="python"
    )

    expected_columns = [
        "Time", "Stage", "Flow", "Depth", "Width",
        "MidptFlow", "Precip", "ET", "Runoff",
        "Conductance", "HeadDiff", "HydGrad",
        "StreamStorage"
    ]

    if df.shape[1] != len(expected_columns):
        raise ValueError(
            f"\nUnexpected number of columns in gage file:\n"
            f"  {filepath}\n\n"
            f"Expected {len(expected_columns)} columns, but found {df.shape[1]}.\n\n"
            f"Expected columns are:\n{expected_columns}\n\n"
            f"First few rows read from file:\n{df.head()}"
        )

    df.columns = expected_columns

    for col in expected_columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    return df


# ---------------------------------------------------------------------
# Read GSFLOW basin-wide water-budget CSV
# ---------------------------------------------------------------------
def read_gsflow_budget_csv(filepath):
    if not os.path.isfile(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    df = pd.read_csv(
        filepath,
        sep=None,
        engine="python"
    )

    required_cols = ["Date", "Grav_S", "Stream_S"]

    missing = [col for col in required_cols if col not in df.columns]
    if missing:
        raise KeyError(
            f"The following required columns were not found in {filepath}: {missing}\n"
            f"Available columns are:\n{list(df.columns)}"
        )

    df["Date"] = pd.to_datetime(df["Date"])

    # First row is model day 1.
    df["Time"] = np.arange(1, len(df) + 1, dtype=float)

    df["Grav_S"] = pd.to_numeric(df["Grav_S"], errors="coerce")
    df["Stream_S"] = pd.to_numeric(df["Stream_S"], errors="coerce")

    return df


# ---------------------------------------------------------------------
# Load MFUSG model using only packages needed for initial storage
# ---------------------------------------------------------------------
def load_mfusg_lpf_model_for_initial_storage(model_ws, namefile):
    namefile_path = os.path.join(model_ws, namefile)

    if not os.path.isfile(namefile_path):
        raise FileNotFoundError(
            f"Could not find MFUSG name file:\n{namefile_path}"
        )

    # The executable warning is harmless because this script only loads input files.
    model = flopy.mfusg.MfUsg.load(
        namefile,
        model_ws=model_ws,
        load_only=["DIS", "BAS6", "LPF"],
        check=False,
        forgive=True,
        verbose=False
    )

    if model is None:
        raise RuntimeError(
            f"FloPy could not load MFUSG model from:\n{namefile_path}"
        )

    if model.dis is None:
        raise RuntimeError("DIS package was not loaded.")

    if model.bas6 is None:
        raise RuntimeError("BAS6 package was not loaded.")

    if not hasattr(model, "lpf") or model.lpf is None:
        raise RuntimeError("LPF package was not loaded.")

    print("\nLoaded MFUSG packages for initial-storage calculation:")
    print(model.get_package_list())

    return model


# ---------------------------------------------------------------------
# Initial storage helpers
# ---------------------------------------------------------------------
def force_3d_array(value, nlay, nrow, ncol, name):
    arr = np.asarray(value, dtype=float)

    if arr.ndim == 0:
        return np.full((nlay, nrow, ncol), float(arr), dtype=float)

    if arr.ndim == 2:
        if arr.shape != (nrow, ncol):
            raise ValueError(
                f"{name} is 2-D but has shape {arr.shape}; "
                f"expected {(nrow, ncol)}."
            )

        out = np.zeros((nlay, nrow, ncol), dtype=float)
        for k in range(nlay):
            out[k, :, :] = arr
        return out

    if arr.ndim == 3:
        if arr.shape != (nlay, nrow, ncol):
            raise ValueError(
                f"{name} is 3-D but has shape {arr.shape}; "
                f"expected {(nlay, nrow, ncol)}."
            )
        return arr

    raise ValueError(f"{name} has unsupported shape {arr.shape}.")


def get_lpf_specific_yield_array(model):
    nlay = int(model.nlay)
    nrow = int(model.nrow)
    ncol = int(model.ncol)

    sy = model.lpf.sy.array

    return force_3d_array(
        sy,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        name="LPF specific yield"
    )


def get_layer_top_bottom_arrays(model):
    nlay = int(model.nlay)
    nrow = int(model.nrow)
    ncol = int(model.ncol)

    top = np.asarray(model.dis.top.array, dtype=float)
    botm = np.asarray(model.dis.botm.array, dtype=float)

    if top.shape != (nrow, ncol):
        raise ValueError(
            f"DIS top has shape {top.shape}; expected {(nrow, ncol)}."
        )

    if botm.shape != (nlay, nrow, ncol):
        raise ValueError(
            f"DIS botm has shape {botm.shape}; expected {(nlay, nrow, ncol)}."
        )

    layer_tops = np.zeros((nlay, nrow, ncol), dtype=float)
    layer_bottoms = botm.copy()

    for k in range(nlay):
        if k == 0:
            layer_tops[k, :, :] = top
        else:
            layer_tops[k, :, :] = botm[k - 1, :, :]

    return layer_tops, layer_bottoms


def get_cell_area_array(model):
    delr = np.asarray(model.dis.delr.array, dtype=float)
    delc = np.asarray(model.dis.delc.array, dtype=float)

    # area[row, col] = delc[row] * delr[col]
    return np.outer(delc, delr)


def calculate_initial_storage_for_layer(model, layer_number):
    """
    Calculate initial drainable storage for one layer using:

        storage = saturated_thickness * cell_area * Sy

    where:

        saturated_thickness = max(0, min(starting_head, layer_top) - layer_bottom)

    layer_number is 1-based.
    """

    k = layer_number - 1

    nlay = int(model.nlay)
    nrow = int(model.nrow)
    ncol = int(model.ncol)

    if layer_number < 1 or layer_number > nlay:
        raise ValueError(
            f"Requested layer {layer_number}, but model has {nlay} layers."
        )

    strt = force_3d_array(
        model.bas6.strt.array,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        name="BAS6 starting head"
    )

    ibound = force_3d_array(
        model.bas6.ibound.array,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        name="BAS6 ibound"
    )

    sy = get_lpf_specific_yield_array(model)
    layer_tops, layer_bottoms = get_layer_top_bottom_arrays(model)
    cell_area = get_cell_area_array(model)

    head = strt[k, :, :]
    top = layer_tops[k, :, :]
    bottom = layer_bottoms[k, :, :]
    sy_layer = sy[k, :, :]

    saturated_thickness = np.maximum(
        0.0,
        np.minimum(head, top) - bottom
    )

    active_mask = ibound[k, :, :] != 0

    storage = saturated_thickness * cell_area * sy_layer
    storage[~active_mask] = 0.0

    return float(np.nansum(storage))


def build_storage_volume_from_cbc_change(
    df,
    change_column,
    volume_column,
    initial_storage
):
    """
    Convert CBC STORAGE change to physical storage volume.

    In this model output, CBC STORAGE is negative when physical storage
    increases, so the conversion is:

        volume = initial_storage - cumulative_CBC_STORAGE
    """

    df[volume_column] = (
        initial_storage
        + CBC_STORAGE_TO_VOLUME_CHANGE_SIGN * df[change_column].cumsum()
    )

    return df


# ---------------------------------------------------------------------
# CBC helpers
# ---------------------------------------------------------------------
def get_storage_record_name(cbb):
    record_names_raw = cbb.get_unique_record_names()

    record_names = []
    for name in record_names_raw:
        if isinstance(name, bytes):
            record_names.append(name.decode("utf-8", errors="ignore").strip())
        else:
            record_names.append(str(name).strip())

    storage_matches = [
        name for name in record_names
        if "STORAGE" in name.upper()
    ]

    if not storage_matches:
        raise KeyError(
            "Could not find a STORAGE record in the CBC file.\n"
            f"Available CBC record names are:\n{record_names}"
        )

    print("\nCBC budget record names:")
    for name in record_names:
        print(f"  {name}")

    print(f"\nUsing CBC storage record: {storage_matches[0]}")

    return storage_matches[0]


def sum_cbc_record_all_layers(record):
    if record is None:
        return 0.0

    arr = np.asarray(record)

    if arr.dtype.names is not None:
        possible_value_fields = [
            "q", "Q",
            "flow", "FLOW",
            "value", "VALUE",
            "storage", "STORAGE"
        ]

        for field in possible_value_fields:
            if field in arr.dtype.names:
                return float(np.nansum(arr[field]))

        raise ValueError(
            "Could not identify the value field in a structured CBC record. "
            f"Available fields are: {arr.dtype.names}"
        )

    return float(np.nansum(arr))


def sum_structured_cbc_records_for_layer(records, layer_number):
    """
    Sum STORAGE for a specified structured model layer.
    layer_number is 1-based.
    """

    if records is None or len(records) == 0:
        return 0.0

    if len(records) == 1:
        arr = np.asarray(records[0])

        if arr.dtype.names is not None:
            raise ValueError(
                "The CBC STORAGE record was returned as a structured/compact "
                "array instead of a numeric structured-grid array.\n\n"
                f"Available fields are: {arr.dtype.names}"
            )

        if arr.ndim == 3:
            nlay = arr.shape[0]

            if layer_number > nlay:
                raise ValueError(
                    f"Requested layer {layer_number}, but the CBC STORAGE "
                    f"array only contains {nlay} layer(s). "
                    f"Array shape is {arr.shape}."
                )

            return float(np.nansum(arr[layer_number - 1, :, :]))

        if arr.ndim == 2:
            if layer_number != 1:
                raise ValueError(
                    f"Requested layer {layer_number}, but the CBC STORAGE "
                    f"record is 2-D with shape {arr.shape}. A 2-D record can "
                    f"only be interpreted as layer 1."
                )

            return float(np.nansum(arr))

        if arr.ndim == 1:
            raise ValueError(
                f"The CBC STORAGE record is 1-D with shape {arr.shape}. "
                "The script cannot split this into structured layers without "
                "additional model dimensions."
            )

        raise ValueError(f"Unsupported CBC STORAGE array shape: {arr.shape}")

    if layer_number > len(records):
        raise ValueError(
            f"Requested layer {layer_number}, but FloPy returned only "
            f"{len(records)} STORAGE record(s) for this time step."
        )

    layer_arr = np.asarray(records[layer_number - 1])

    if layer_arr.dtype.names is not None:
        raise ValueError(
            "The selected layer CBC STORAGE record was returned as a "
            "structured/compact array instead of a numeric array.\n\n"
            f"Available fields are: {layer_arr.dtype.names}"
        )

    return float(np.nansum(layer_arr))


def read_total_storage_change_from_cbc(filepath, max_day):
    if not os.path.isfile(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    cbb = CellBudgetFile(filepath, precision="auto", verbose=False)
    storage_text = get_storage_record_name(cbb)

    times = cbb.get_times()
    kstpkpers = cbb.get_kstpkper()

    rows = []

    for totim, kstpkper in zip(times, kstpkpers):
        if totim > max_day:
            continue

        records = cbb.get_data(
            kstpkper=kstpkper,
            text=storage_text
        )

        total_storage_change = 0.0
        for record in records:
            total_storage_change += sum_cbc_record_all_layers(record)

        rows.append({
            "Time": float(totim),
            "StorageChange": total_storage_change
        })

    cbb.close()

    if not rows:
        raise ValueError(
            f"No CBC STORAGE records were found for times <= {max_day} days."
        )

    return pd.DataFrame(rows)


def read_layer_storage_change_from_cbc(filepath, max_day, layer_number):
    if not os.path.isfile(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    cbb = CellBudgetFile(filepath, precision="auto", verbose=False)
    storage_text = get_storage_record_name(cbb)

    times = cbb.get_times()
    kstpkpers = cbb.get_kstpkper()

    rows = []

    for totim, kstpkper in zip(times, kstpkpers):
        if totim > max_day:
            continue

        records = cbb.get_data(
            kstpkper=kstpkper,
            text=storage_text
        )

        layer_storage_change = sum_structured_cbc_records_for_layer(
            records=records,
            layer_number=layer_number
        )

        rows.append({
            "Time": float(totim),
            f"Layer{layer_number}StorageChange": layer_storage_change
        })

    cbb.close()

    if not rows:
        raise ValueError(
            f"No CBC STORAGE records were found for layer {layer_number} "
            f"and times <= {max_day} days."
        )

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------
# USG-only surface-water storage from all gage files
# ---------------------------------------------------------------------
def read_usg_surface_storage_from_gages(gage_pattern, max_day):
    gage_files = sorted(glob.glob(gage_pattern))

    if not gage_files:
        raise FileNotFoundError(
            f"No USG-only gage files were found using pattern:\n{gage_pattern}"
        )

    print("\nUSG-only stream gage files found:")
    for path in gage_files:
        print(f"  {os.path.basename(path)}")

    storage_series = []

    for path in gage_files:
        df_gage = read_gage_file(path)
        df_gage = df_gage[df_gage["Time"] <= max_day].copy()

        df_part = df_gage[["Time", "StreamStorage"]].copy()
        df_part = df_part.rename(
            columns={"StreamStorage": os.path.basename(path)}
        )

        storage_series.append(df_part)

    df_all = storage_series[0]

    for df_part in storage_series[1:]:
        df_all = pd.merge(
            df_all,
            df_part,
            on="Time",
            how="outer"
        )

    df_all = df_all.sort_values("Time").reset_index(drop=True)

    gage_storage_cols = [col for col in df_all.columns if col != "Time"]

    df_all[gage_storage_cols] = df_all[gage_storage_cols].apply(
        pd.to_numeric,
        errors="coerce"
    )

    df_all["USG_StreamStorage_Total"] = df_all[gage_storage_cols].sum(
        axis=1,
        skipna=True
    )

    if USG_GAGE_STORAGE_IS_CHANGE:
        df_all["USG_SurfaceStorage"] = df_all["USG_StreamStorage_Total"].cumsum()
    else:
        df_all["USG_SurfaceStorage"] = df_all["USG_StreamStorage_Total"]

    return df_all[["Time", "USG_StreamStorage_Total", "USG_SurfaceStorage"]]


# ---------------------------------------------------------------------
# Plot formatting
# ---------------------------------------------------------------------
def smart_format(x, pos):
    if abs(x) >= 1_000_000:
        return f"{x / 1_000_000:.2f}M"
    elif abs(x) >= 1_000:
        return f"{x / 1_000:.1f}k"
    elif abs(x) >= 1:
        return f"{x:,.1f}"
    elif abs(x) >= 0.01:
        return f"{x:.2f}"
    else:
        return f"{x:.3f}"


def format_axis(ax, xlabel, ylabel):
    ax.set_facecolor("white")

    ax.set_xlabel(xlabel, fontsize=10, color="black")
    ax.set_ylabel(ylabel, fontsize=10, color="black")

    ax.yaxis.set_major_formatter(FuncFormatter(smart_format))

    ax.tick_params(
        axis="both",
        colors="black",
        labelsize=9,
        width=0.8
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_color("black")
    ax.spines["bottom"].set_color("black")
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)

    ax.grid(
        color="0.85",
        linewidth=0.6,
        linestyle="-",
        alpha=0.8
    )

    ax.set_xlim(1, MAX_DAY)


def add_report_legend(ax):
    return ax.legend(
        frameon=True,
        facecolor="white",
        edgecolor="0.7",
        fontsize=8
    )


# ---------------------------------------------------------------------
# Load streamflow files
# ---------------------------------------------------------------------
df_sfr = read_gage_file(file_sfr)
df_usg = read_gage_file(file_usg)

df_sfr = df_sfr[df_sfr["Time"] <= MAX_DAY].copy()
df_usg = df_usg[df_usg["Time"] <= MAX_DAY].copy()

df_flow = pd.merge(
    df_sfr[["Time", "Flow", "StreamStorage"]],
    df_usg[["Time", "Flow", "StreamStorage"]],
    on="Time",
    how="inner",
    suffixes=("_sfr", "_usg")
)

df_flow["Flow_sfr_m3s"] = df_flow["Flow_sfr"] * M3DAY_TO_M3S
df_flow["Flow_usg_m3s"] = df_flow["Flow_usg"] * M3DAY_TO_M3S

df_flow["Flow_sfr_cfs"] = df_flow["Flow_sfr"] * M3DAY_TO_CFS
df_flow["Flow_usg_cfs"] = df_flow["Flow_usg"] * M3DAY_TO_CFS

print("\nStreamflow unit check, first 5 rows:")
print(df_flow[["Time", "Flow_sfr", "Flow_sfr_m3s", "Flow_sfr_cfs"]].head())

print("\nSingle-reach stream storage check, first 5 rows:")
print(
    df_flow[
        [
            "Time",
            "StreamStorage_sfr",
            "StreamStorage_usg"
        ]
    ].head()
)

# ---------------------------------------------------------------------
# Load GSFLOW-USG unsaturated and surface storage from CSV
# ---------------------------------------------------------------------
df_budget = read_gsflow_budget_csv(file_budget_csv)
df_budget = df_budget[df_budget["Time"] <= MAX_DAY].copy()

print("\nGSFLOW-USG budget CSV check, first 5 rows:")
print(df_budget[["Date", "Time", "Grav_S", "Stream_S"]].head())

# ---------------------------------------------------------------------
# GSFLOW-USG groundwater storage volume
# ---------------------------------------------------------------------
print("\nReading GSFLOW-USG saturated storage change from CBC:")

df_gsflow_sat = read_total_storage_change_from_cbc(
    filepath=file_cbc_gsflow,
    max_day=MAX_DAY
)

df_gsflow_sat = df_gsflow_sat.rename(
    columns={"StorageChange": "GSFLOW_SaturatedStorageChange"}
)

print("\nLoading GSFLOW-USG model to calculate initial groundwater storage:")

gsflow_model = load_mfusg_lpf_model_for_initial_storage(
    model_ws=WORKSPACE,
    namefile=GSFLOW_NAMEFILE
)

gsflow_initial_gw_storage = calculate_initial_storage_for_layer(
    model=gsflow_model,
    layer_number=GSFLOW_GW_LAYER
)

print("\nGSFLOW-USG initial groundwater storage from starting heads and LPF Sy:")
print(f"  {gsflow_initial_gw_storage:,.6f}")

df_gsflow_sat = build_storage_volume_from_cbc_change(
    df=df_gsflow_sat,
    change_column="GSFLOW_SaturatedStorageChange",
    volume_column="GSFLOW_SaturatedStorage",
    initial_storage=gsflow_initial_gw_storage
)

print("\nGSFLOW-USG groundwater storage volume check, first 5 rows:")
print(
    df_gsflow_sat[
        [
            "Time",
            "GSFLOW_SaturatedStorageChange",
            "GSFLOW_SaturatedStorage"
        ]
    ].head()
)

# ---------------------------------------------------------------------
# USG-only surface storage
# ---------------------------------------------------------------------
df_usg_surface = read_usg_surface_storage_from_gages(
    gage_pattern=usg_gage_pattern,
    max_day=MAX_DAY
)

print("\nUSG-only surface storage from gage files, first 5 rows:")
print(df_usg_surface.head())

# ---------------------------------------------------------------------
# USG-only layer 1 and layer 2 storage changes from CBC
# ---------------------------------------------------------------------
print("\nReading USG-only layer 1 storage change from CBC:")

df_usg_layer1 = read_layer_storage_change_from_cbc(
    filepath=file_cbc_usg,
    max_day=MAX_DAY,
    layer_number=USG_UNSAT_LAYER
)

df_usg_layer1 = df_usg_layer1.rename(
    columns={f"Layer{USG_UNSAT_LAYER}StorageChange": "USG_UnsaturatedStorageChange"}
)

print("\nReading USG-only layer 2 storage change from CBC:")

df_usg_layer2 = read_layer_storage_change_from_cbc(
    filepath=file_cbc_usg,
    max_day=MAX_DAY,
    layer_number=USG_GW_LAYER
)

df_usg_layer2 = df_usg_layer2.rename(
    columns={f"Layer{USG_GW_LAYER}StorageChange": "USG_GroundwaterStorageChange"}
)

# ---------------------------------------------------------------------
# USG-only initial storage from LPF model
# ---------------------------------------------------------------------
print("\nLoading USG-only model to calculate initial groundwater storage:")

usg_model = load_mfusg_lpf_model_for_initial_storage(
    model_ws=USG_ONLY_WORKSPACE,
    namefile=USG_ONLY_NAMEFILE
)

usg_initial_unsat_storage = USG_INITIAL_UNSAT_STORAGE

usg_initial_gw_storage = calculate_initial_storage_for_layer(
    model=usg_model,
    layer_number=USG_GW_LAYER
)

print("\nUSG-only initial storage values:")
print(f"  Layer 1 unsaturated storage: {usg_initial_unsat_storage:,.6f}")
print(f"  Layer 2 groundwater storage: {usg_initial_gw_storage:,.6f}")

df_usg_layer1 = build_storage_volume_from_cbc_change(
    df=df_usg_layer1,
    change_column="USG_UnsaturatedStorageChange",
    volume_column="USG_UnsaturatedStorage",
    initial_storage=usg_initial_unsat_storage
)

df_usg_layer2 = build_storage_volume_from_cbc_change(
    df=df_usg_layer2,
    change_column="USG_GroundwaterStorageChange",
    volume_column="USG_GroundwaterStorage",
    initial_storage=usg_initial_gw_storage
)

# ---------------------------------------------------------------------
# Convert all plotted storage volumes to cubic feet
# ---------------------------------------------------------------------
df_budget["Grav_S_ft3"] = df_budget["Grav_S"] * STORAGE_M3_TO_FT3
df_budget["Stream_S_ft3"] = df_budget["Stream_S"] * STORAGE_M3_TO_FT3

df_gsflow_sat["GSFLOW_SaturatedStorage_ft3"] = (
    df_gsflow_sat["GSFLOW_SaturatedStorage"] * STORAGE_M3_TO_FT3
)

df_usg_surface["USG_SurfaceStorage_ft3"] = (
    df_usg_surface["USG_SurfaceStorage"] * STORAGE_M3_TO_FT3
)

df_usg_layer1["USG_UnsaturatedStorage_ft3"] = (
    df_usg_layer1["USG_UnsaturatedStorage"] * STORAGE_M3_TO_FT3
)

df_usg_layer2["USG_GroundwaterStorage_ft3"] = (
    df_usg_layer2["USG_GroundwaterStorage"] * STORAGE_M3_TO_FT3
)

print("\nStorage unit conversion check, first 5 rows:")
print(
    df_budget[
        [
            "Time",
            "Grav_S",
            "Grav_S_ft3",
            "Stream_S",
            "Stream_S_ft3"
        ]
    ].head()
)

print("\nUSG-only layer 1 storage-volume check, first 5 rows:")
print(
    df_usg_layer1[
        [
            "Time",
            "USG_UnsaturatedStorageChange",
            "USG_UnsaturatedStorage"
        ]
    ].head()
)

print("\nUSG-only layer 2 storage-volume check, first 5 rows:")
print(
    df_usg_layer2[
        [
            "Time",
            "USG_GroundwaterStorageChange",
            "USG_GroundwaterStorage"
        ]
    ].head()
)

# ---------------------------------------------------------------------
# Plot: 2 by 2 report-ready layout
# ---------------------------------------------------------------------
fig, axes = plt.subplots(
    nrows=2,
    ncols=2,
    figsize=(14, 10),
    dpi=300
)

fig.patch.set_facecolor("white")

ax_flow = axes[0, 0]
ax_surface = axes[0, 1]
ax_unsat = axes[1, 0]
ax_sat = axes[1, 1]

# ---------------------------------------------------------------------
# Panel 1: Streamflow
# ---------------------------------------------------------------------
ax_flow.plot(
    df_flow["Time"],
    df_flow["Flow_sfr_cfs"],
    color="#1f77b4",
    linewidth=2.2,
    marker="o",
    markersize=3.5,
    markeredgewidth=0.5,
    label="gsflow-usg"
)

ax_flow.plot(
    df_flow["Time"],
    df_flow["Flow_usg_cfs"],
    color="#d62728",
    linewidth=2.2,
    linestyle="--",
    marker="s",
    markersize=3.5,
    markeredgewidth=0.5,
    label="usg-only"
)

format_axis(
    ax_flow,
    xlabel="Time (days)",
    ylabel="Streamflow (cfs)"
)

ax_flow.set_title(
    "Streamflow",
    color="black",
    fontsize=12,
    fontweight="bold"
)

add_report_legend(ax_flow)

# ---------------------------------------------------------------------
# Panel 2: Surface storage
# ---------------------------------------------------------------------
ax_surface.plot(
    df_budget["Time"],
    df_budget["Stream_S_ft3"],
    color="#1f77b4",
    linewidth=2.2,
    marker="o",
    markersize=3.5,
    markeredgewidth=0.5,
    label="gsflow-usg: Stream_S"
)

ax_surface.plot(
    df_usg_surface["Time"],
    df_usg_surface["USG_SurfaceStorage_ft3"],
    color="#d62728",
    linewidth=2.2,
    linestyle="--",
    marker="s",
    markersize=3.5,
    markeredgewidth=0.5,
    label="usg-only: cumulative gage storage"
)

format_axis(
    ax_surface,
    xlabel="Time (days)",
    ylabel="Surface storage (ft³)"
)

ax_surface.set_title(
    "Surface Storage",
    color="black",
    fontsize=12,
    fontweight="bold"
)

add_report_legend(ax_surface)

# ---------------------------------------------------------------------
# Panel 3: Unsaturated storage
# ---------------------------------------------------------------------
ax_unsat.plot(
    df_budget["Time"],
    df_budget["Grav_S_ft3"],
    color="#1f77b4",
    linewidth=2.2,
    marker="o",
    markersize=3.5,
    markeredgewidth=0.5,
    label="gsflow-usg: Grav_S"
)

ax_unsat.plot(
    df_usg_layer1["Time"],
    df_usg_layer1["USG_UnsaturatedStorage_ft3"],
    color="#d62728",
    linewidth=2.2,
    linestyle="--",
    marker="s",
    markersize=3.5,
    markeredgewidth=0.5,
    label="usg-only: layer 1 storage volume"
)

format_axis(
    ax_unsat,
    xlabel="Time (days)",
    ylabel="Unsaturated storage (ft³)"
)

ax_unsat.set_title(
    "Unsaturated Storage",
    color="black",
    fontsize=12,
    fontweight="bold"
)

add_report_legend(ax_unsat)

# ---------------------------------------------------------------------
# Panel 4: Saturated / groundwater storage
# ---------------------------------------------------------------------
ax_sat.plot(
    df_gsflow_sat["Time"],
    df_gsflow_sat["GSFLOW_SaturatedStorage_ft3"],
    color="#1f77b4",
    linewidth=2.2,
    marker="o",
    markersize=3.5,
    markeredgewidth=0.5,
    label="gsflow-usg: groundwater storage volume"
)

ax_sat.plot(
    df_usg_layer2["Time"],
    df_usg_layer2["USG_GroundwaterStorage_ft3"],
    color="#d62728",
    linewidth=2.2,
    linestyle="--",
    marker="s",
    markersize=3.5,
    markeredgewidth=0.5,
    label="usg-only: layer 2 storage volume"
)

format_axis(
    ax_sat,
    xlabel="Time (days)",
    ylabel="Groundwater storage (ft³)"
)

ax_sat.set_title(
    "Saturated / Groundwater Storage",
    color="black",
    fontsize=12,
    fontweight="bold"
)

add_report_legend(ax_sat)

# ---------------------------------------------------------------------
# Overall title and layout
# ---------------------------------------------------------------------
fig.suptitle(
    "",
    color="black",
    fontsize=15,
    fontweight="bold",
    y=0.98
)

plt.tight_layout(rect=[0, 0, 1, 0.95])

# ---------------------------------------------------------------------
# Save report-ready figure
# ---------------------------------------------------------------------
plt.savefig(
    output_path,
    dpi=600,
    bbox_inches="tight",
    facecolor="white"
)

plt.close(fig)

print(f"\nSaved report-ready 2-by-2 plot to: {output_path}")

sys.exit(0)
