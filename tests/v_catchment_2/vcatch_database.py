"""CSV database and outlet comparison figure for the V-catchment tutorials.

Structural tables follow the Tahoe and Carmel database columns
(``hru.csv``, ``grid.csv``, ``upw.csv``, ``uzf.csv``, ``sfr_reach.csv``,
``sfr_segment.csv``, ``gage.csv``, ``streamflow_gage_location.csv``,
``streamflow_gage_output.csv``). Aquifer properties are written to
``upw.csv`` even though these models use the LPF package, so the column
contract stays the same. ``uzf.csv`` carries the SFR reach id in
``irunbnd``. Scenarios that use by-cell UZF also store ``iuzfbnd``,
``vks``, and the Brooks-Corey water-content fields.

The comparison table pairs outlet streamflow from the USG-only run
(reference) with the GSFLOW-USG run. Flows stay in cubic meters per day.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

# 1 cfs = 2446.575 m3/day. Kept so gage-output tables match the Tahoe column.
M3DAY_TO_CFS = 1.0 / 2446.575

HRU_COLUMNS = [
    "hru_id", "row", "col", "hru_subbasin", "hru_type",
    "hru_area", "hru_elev", "hru_lat", "hru_lon", "x_m", "y_m",
]
GRID_COLUMNS = [
    "node", "layer", "row", "col", "ibound", "active", "top", "botm", "thickness",
]
UPW_COLUMNS = ["layer", "row", "col", "hk", "vka", "ss", "sy"]
UZF_COLUMNS = [
    "hru_id", "row", "col", "iuzfbnd", "irunbnd", "vks", "surfk",
    "eps", "thts", "thtr", "thti",
]
SFR_REACH_COLUMNS = [
    "reach_id", "outreach", "segment", "reach", "layer", "row", "col", "hru_id",
    "reach_length", "streambed_top", "slope", "streambed_thickness", "streambed_hk",
    "thts", "thti", "eps", "uhc",
]
SFR_SEGMENT_COLUMNS = [
    "segment", "icalc", "outseg", "iupseg", "iprior", "nstrpts", "flow", "runoff",
    "etsw", "pptsw", "roughch", "roughbk", "cdpth", "fdpth", "awdth", "bwdth",
    "hcond1", "thickm1", "elevup", "width1", "depth1", "thts1", "thti1", "eps1",
    "uhc1", "hcond2", "thickm2", "elevdn", "width2", "depth2", "thts2", "thti2",
    "eps2", "uhc2",
]
GAGE_COLUMNS = [
    "gage_name", "gage_type", "segment", "reach", "unit", "outtype", "is_outlet",
]
GAGE_LOCATION_COLUMNS = [
    "gage_name", "gage_long_name", "latitude", "longitude",
    "modflow_unit", "segment", "reach", "x_m", "y_m", "is_outlet",
]
GAGE_OUTPUT_COLUMNS = [
    "gage_name", "model_time_days", "calendar_date", "water_year", "stage",
    "simulated_flow_m3day", "simulated_flow_cfs", "flow_rate_unit", "gage_output_file",
]
COMPARISON_COLUMNS = [
    "gage_name", "model_time_days", "calendar_date", "water_year",
    "usg_only_flow_m3day", "gsflow_usg_flow_m3day", "residual_m3day",
    "flow_unit", "reference_model", "comparison_model",
]
SERIES_COLUMNS = [
    "variable", "variable_label", "unit", "description",
    "model_time_days", "calendar_date", "water_year",
    "usg_only", "gsflow_usg", "residual",
    "reference_model", "comparison_model",
]
# Same four comparisons as tests/v_catchment_2/*/sim_comp.py, in model units.
SERIES_ORDER = (
    "streamflow",
    "surface_storage",
    "unsaturated_storage",
    "groundwater_storage",
)
# CBC STORAGE is negative when physical storage increases.
CBC_STORAGE_TO_VOLUME_CHANGE_SIGN = -1.0


def _write_csv(df, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, na_rep="")
    print(f"Wrote {path} ({len(df)} rows)")
    return path


def _as_3d(array, nlay, nrow, ncol, name):
    arr = np.asarray(array, dtype=float)
    if arr.ndim == 2:
        if arr.shape != (nrow, ncol):
            raise ValueError(f"{name} 2D shape {arr.shape} != {(nrow, ncol)}")
        return np.broadcast_to(arr, (nlay, nrow, ncol)).copy()
    if arr.shape == (nlay, nrow, ncol):
        return arr
    if arr.size == 1:
        return np.full((nlay, nrow, ncol), float(arr), dtype=float)
    raise ValueError(f"{name} shape {arr.shape} is not {(nlay, nrow, ncol)}")


def _surface(array, nrow, ncol, name):
    arr = np.asarray(array, dtype=float)
    if arr.ndim == 3:
        return arr[0]
    if arr.shape == (nrow, ncol):
        return arr
    if arr.size == 1:
        return np.full((nrow, ncol), float(arr), dtype=float)
    raise ValueError(f"{name} shape {arr.shape} is not {(nrow, ncol)}")


def _rec_value(record, name, default=0.0):
    names = getattr(getattr(record, "dtype", None), "names", None) or ()
    if name not in names:
        return default
    value = np.asarray(record[name]).reshape(-1)[0]
    if isinstance(value, (bytes, np.bytes_)):
        value = value.decode()
    try:
        if pd.isna(value):
            return default
    except TypeError:
        pass
    return value


def _water_years(dates):
    years = dates.dt.year.to_numpy()
    months = dates.dt.month.to_numpy()
    return np.where(months >= 10, years + 1, years).astype(int)


def make_gage_specs(
    notch_path,
    x_centers,
    y_centers,
    *,
    segment,
    outtype,
    first_unit,
    output_paths,
    outlet_long_name,
):
    """One gage spec per reach, or only the outlet when ``output_paths`` is a single path.

    ``notch_path`` is ordered upstream to downstream. The last cell is the outlet.
    """
    nreach = len(notch_path)
    single = isinstance(output_paths, (str, os.PathLike))
    specs = []
    for ireach, (r, c) in enumerate(notch_path, start=1):
        is_outlet = ireach == nreach
        if single and not is_outlet:
            continue
        path = output_paths if single else output_paths[ireach - 1]
        specs.append({
            "gage_name": "outlet" if is_outlet else f"reach-{ireach:02d}",
            "gage_long_name": outlet_long_name if is_outlet else f"SFR reach {ireach}",
            "gage_type": "STREAM",
            "segment": int(segment),
            "reach": int(ireach),
            "unit": int(first_unit if single else first_unit + ireach - 1),
            "outtype": int(outtype),
            "x_m": float(x_centers[r, c]),
            "y_m": float(y_centers[r, c]),
            "is_outlet": bool(is_outlet),
            "output_path": str(path),
        })
    return specs


def build_hru_df(nrow, ncol, hru_elev, x_centers, y_centers, delr, delc,
                 hru_type=None, hru_subbasin=None, hru_lat=None, hru_lon=None,
                 active=None):
    elev = _surface(hru_elev, nrow, ncol, "hru_elev")
    x_centers = _surface(x_centers, nrow, ncol, "x_centers")
    y_centers = _surface(y_centers, nrow, ncol, "y_centers")
    if active is None:
        active = np.ones((nrow, ncol), dtype=int)
    else:
        active = _surface(active, nrow, ncol, "active").astype(int)
    if hru_type is None:
        hru_type = np.where(active != 0, 1, 0)
    else:
        hru_type = _surface(hru_type, nrow, ncol, "hru_type")
    if hru_subbasin is None:
        hru_subbasin = np.where(active != 0, 1, 0)
    else:
        hru_subbasin = _surface(hru_subbasin, nrow, ncol, "hru_subbasin")
    if hru_lat is None:
        hru_lat = np.full((nrow, ncol), np.nan)
    else:
        hru_lat = _surface(hru_lat, nrow, ncol, "hru_lat")
    if hru_lon is None:
        hru_lon = np.full((nrow, ncol), np.nan)
    else:
        hru_lon = _surface(hru_lon, nrow, ncol, "hru_lon")

    delr = np.asarray(delr, dtype=float).ravel()
    delc = np.asarray(delc, dtype=float).ravel()
    records = []
    hru_id = 1
    for r in range(nrow):
        for c in range(ncol):
            records.append({
                "hru_id": hru_id,
                "row": r + 1,
                "col": c + 1,
                "hru_subbasin": hru_subbasin[r, c],
                "hru_type": hru_type[r, c],
                "hru_area": float(delr[c] * delc[r]),
                "hru_elev": float(elev[r, c]),
                "hru_lat": hru_lat[r, c],
                "hru_lon": hru_lon[r, c],
                "x_m": float(x_centers[r, c]),
                "y_m": float(y_centers[r, c]),
            })
            hru_id += 1
    return pd.DataFrame(records, columns=HRU_COLUMNS)


def build_grid_df(top, botm, ibound):
    botm = np.asarray(botm, dtype=float)
    nlay, nrow, ncol = botm.shape
    top = _surface(top, nrow, ncol, "top")
    ibound = _as_3d(ibound, nlay, nrow, ncol, "ibound")
    records = []
    node = 1
    for k in range(nlay):
        for r in range(nrow):
            for c in range(ncol):
                cell_top = float(top[r, c] if k == 0 else botm[k - 1, r, c])
                cell_bot = float(botm[k, r, c])
                ib = int(ibound[k, r, c])
                records.append({
                    "node": node,
                    "layer": k + 1,
                    "row": r + 1,
                    "col": c + 1,
                    "ibound": ib,
                    "active": ib != 0,
                    "top": cell_top,
                    "botm": cell_bot,
                    "thickness": cell_top - cell_bot,
                })
                node += 1
    return pd.DataFrame(records, columns=GRID_COLUMNS)


def build_upw_df(hk, vka, ss, sy, nlay, nrow, ncol):
    hk = _as_3d(hk, nlay, nrow, ncol, "hk")
    vka = _as_3d(vka, nlay, nrow, ncol, "vka")
    ss = _as_3d(ss, nlay, nrow, ncol, "ss")
    sy = _as_3d(sy, nlay, nrow, ncol, "sy")
    records = []
    for k in range(nlay):
        for r in range(nrow):
            for c in range(ncol):
                records.append({
                    "layer": k + 1,
                    "row": r + 1,
                    "col": c + 1,
                    "hk": float(hk[k, r, c]),
                    "vka": float(vka[k, r, c]),
                    "ss": float(ss[k, r, c]),
                    "sy": float(sy[k, r, c]),
                })
    return pd.DataFrame(records, columns=UPW_COLUMNS)


def _uzf_array(uzf, key, nrow, ncol):
    if uzf is None or uzf.get(key) is None:
        return None
    values = np.asarray(uzf[key], dtype=float)
    if values.shape == ():
        return np.full((nrow, ncol), float(values))
    if values.shape != (nrow, ncol):
        raise ValueError(f"uzf[{key}] shape {values.shape} is not {(nrow, ncol)}")
    return values


def build_uzf_df(nrow, ncol, irunbnd=None, active=None, uzf=None):
    if active is None:
        active = np.ones((nrow, ncol), dtype=int)
    else:
        active = _surface(active, nrow, ncol, "active")
    if irunbnd is None:
        irunbnd = np.zeros((nrow, ncol), dtype=float)
    else:
        irunbnd = _surface(irunbnd, nrow, ncol, "irunbnd")
    fields = {
        key: _uzf_array(uzf, key, nrow, ncol)
        for key in ("iuzfbnd", "vks", "surfk", "eps", "thts", "thtr", "thti")
    }
    if fields["surfk"] is None and fields["vks"] is not None:
        fields["surfk"] = fields["vks"]
    records = []
    hru_id = 1
    for r in range(nrow):
        for c in range(ncol):
            def _field(key, default=np.nan):
                array = fields[key]
                if array is None:
                    return default
                return float(array[r, c])

            records.append({
                "hru_id": hru_id,
                "row": r + 1,
                "col": c + 1,
                "iuzfbnd": int(_field("iuzfbnd", 0.0)),
                "irunbnd": float(irunbnd[r, c]) if int(active[r, c]) != 0 else 0.0,
                "vks": _field("vks"),
                "surfk": _field("surfk"),
                "eps": _field("eps"),
                "thts": _field("thts"),
                "thtr": _field("thtr"),
                "thti": _field("thti"),
            })
            hru_id += 1
    return pd.DataFrame(records, columns=UZF_COLUMNS)


def _write_u2d_real(handle, values):
    """Write one MODFLOW real array, constant when every value matches.

    Heterogeneous layers use a fixed-width record. List-directed free format
    rejects the exponent form this executable reads from an internal array.
    """
    array = np.asarray(values, dtype=float)
    if array.size == 0 or np.allclose(array, array.flat[0]):
        handle.write(f"CONSTANT  {float(array.flat[0]) if array.size else 0.0:.8g}\n")
        return
    _nrow, ncol = array.shape
    handle.write(f"INTERNAL  1.0  ({int(ncol)}E15.6)  -1\n")
    for row in array:
        handle.write("".join(f"{float(value):15.6E}" for value in row) + "\n")


def _write_u2d_int(handle, values):
    array = np.asarray(values, dtype=int)
    if array.size == 0 or np.all(array == array.flat[0]):
        handle.write(f"CONSTANT  {int(array.flat[0]) if array.size else 0}\n")
        return
    handle.write("INTERNAL  1  (FREE)  -1\n")
    flat = array.reshape(-1)
    for start in range(0, flat.size, 10):
        handle.write(" ".join(str(int(value)) for value in flat[start:start + 10]) + "\n")


def write_cell_uzf(
    path,
    *,
    nlay,
    nrow,
    ncol,
    iuzfbnd,
    vks,
    finf,
    thtr=0.05,
    thts=0.25,
    thti=0.10,
    eps=4.0,
    surfdep=0.1,
    iuzfcb=0,
    ietflg=0,
    iseepflg=1,
    igwetflg=0,
    ntrail=7,
    nwavesets=400,
):
    """Write the cell-based UZF file used by the Sagehen UZF example.

    Structured models read each array once per layer. ``finf`` is one array
    per stress period. A positive first flag on the stress-period line reads
    infiltration and the other flags stay zero.
    """
    def _layers(values, dtype):
        array = np.asarray(values, dtype=dtype)
        if array.shape == ():
            array = np.full((nlay, nrow, ncol), array)
        elif array.shape == (nrow, ncol):
            array = np.broadcast_to(array, (nlay, nrow, ncol)).copy()
        if array.shape != (nlay, nrow, ncol):
            raise ValueError(f"UZF array shape {array.shape} is not {(nlay, nrow, ncol)}")
        return array

    bound = _layers(iuzfbnd, int)
    vertical_k = _layers(vks, float)
    residual = _layers(thtr, float)
    saturated = _layers(thts, float)
    initial = _layers(thti, float)
    brooks = _layers(eps, float)
    surface = _layers(surfdep, float)
    infiltration = [_layers(values, float) for values in finf]
    path = Path(path)
    with path.open("w", newline="\n") as handle:
        handle.write("# Cell-based UZF. One array per layer, then one infiltration array per stress period.\n")
        handle.write("# IUZFCB IETFLG ISEEPFLG IGWETFLG NTRAIL NWAVESETS\n")
        handle.write(
            f"{int(iuzfcb)}  {int(ietflg)}  {int(iseepflg)}  {int(igwetflg)}  "
            f"{int(ntrail)}  {int(nwavesets)}\n"
        )
        for layer in range(nlay):
            _write_u2d_int(handle, bound[layer])
        for layer in range(nlay):
            _write_u2d_real(handle, vertical_k[layer])
        for values in (residual, saturated, initial, brooks, surface):
            for layer in range(nlay):
                _write_u2d_real(handle, values[layer])
        for period in infiltration:
            handle.write("1  0  0  0  0\n")
            for layer in range(nlay):
                _write_u2d_real(handle, period[layer])
    return path


def use_cell_uzf_package(model_ws, modelname, uzf_unit=18):
    """Point the name file at the cell-based UZF file and drop RCH."""
    nam_path = Path(model_ws) / f"{modelname}.nam"
    uzf_name = f"{modelname}.uzf"
    kept = []
    has_uzf = False
    for line in nam_path.read_text(encoding="utf-8").splitlines(keepends=True):
        parts = line.split()
        if parts and parts[0].upper() == "RCH":
            continue
        if parts and parts[0].upper() == "UZF":
            has_uzf = True
        kept.append(line if line.endswith("\n") else line + "\n")
    if not has_uzf:
        entry = f"{'UZF':<14}{int(uzf_unit):>5}  {uzf_name}\n"
        insert_at = len(kept)
        for index, line in enumerate(kept):
            parts = line.split()
            if parts and parts[0].upper() == "SMS":
                insert_at = index
                break
        kept.insert(insert_at, entry)
    nam_path.write_text("".join(kept), encoding="utf-8", newline="\n")
    return nam_path


def build_sfr_reach_df(reach_data, ncol):
    records = []
    nreach = len(reach_data)
    for index, rec in enumerate(reach_data):
        ireach = int(_rec_value(rec, "ireach", index + 1))
        reach_id = int(_rec_value(rec, "reachID", 0)) or ireach
        outreach = int(_rec_value(rec, "outreach", 0))
        if outreach == 0 and ireach < nreach:
            outreach = ireach + 1
        row = int(_rec_value(rec, "i", 0)) + 1
        col = int(_rec_value(rec, "j", 0)) + 1
        records.append({
            "reach_id": reach_id,
            "outreach": outreach,
            "segment": int(_rec_value(rec, "iseg", 1)),
            "reach": ireach,
            "layer": int(_rec_value(rec, "k", 0)) + 1,
            "row": row,
            "col": col,
            "hru_id": (row - 1) * int(ncol) + col,
            "reach_length": float(_rec_value(rec, "rchlen", 0.0)),
            "streambed_top": float(_rec_value(rec, "strtop", 0.0)),
            "slope": float(_rec_value(rec, "slope", 0.0)),
            "streambed_thickness": float(_rec_value(rec, "strthick", 0.0)),
            "streambed_hk": float(_rec_value(rec, "strhc1", 0.0)),
            "thts": float(_rec_value(rec, "thts", 0.0)),
            "thti": float(_rec_value(rec, "thti", 0.0)),
            "eps": float(_rec_value(rec, "eps", 0.0)),
            "uhc": float(_rec_value(rec, "uhc", 0.0)),
        })
    return pd.DataFrame(records, columns=SFR_REACH_COLUMNS)


def build_sfr_segment_df(seg_rec, sfr_cfg):
    rec = seg_rec[0] if len(getattr(seg_rec, "shape", ())) else seg_rec
    width = float(sfr_cfg.get("width_m", 0.0))
    manning = float(sfr_cfg.get("manning_n", 0.0))
    roughch = float(_rec_value(rec, "roughch", 0.0)) or manning
    width1 = float(_rec_value(rec, "width1", 0.0)) or width
    width2 = float(_rec_value(rec, "width2", 0.0)) or width
    record = {name: float(_rec_value(rec, name, 0.0)) for name in SFR_SEGMENT_COLUMNS}
    record["segment"] = int(_rec_value(rec, "nseg", 1))
    record["icalc"] = int(_rec_value(rec, "icalc", sfr_cfg.get("icalc", 1)))
    record["outseg"] = int(_rec_value(rec, "outseg", 0))
    record["iupseg"] = int(_rec_value(rec, "iupseg", 0))
    record["iprior"] = int(_rec_value(rec, "iprior", 0))
    record["nstrpts"] = int(_rec_value(rec, "nstrpts", 0))
    record["roughch"] = roughch
    record["width1"] = width1
    record["width2"] = width2
    return pd.DataFrame([record], columns=SFR_SEGMENT_COLUMNS)


def build_gage_tables(gage_specs):
    gage = pd.DataFrame([{
        "gage_name": spec["gage_name"],
        "gage_type": spec.get("gage_type", "STREAM"),
        "segment": spec["segment"],
        "reach": spec["reach"],
        "unit": spec["unit"],
        "outtype": spec["outtype"],
        "is_outlet": bool(spec["is_outlet"]),
    } for spec in gage_specs], columns=GAGE_COLUMNS)
    location = pd.DataFrame([{
        "gage_name": spec["gage_name"],
        "gage_long_name": spec.get("gage_long_name", ""),
        "latitude": np.nan,
        "longitude": np.nan,
        "modflow_unit": spec["unit"],
        "segment": spec["segment"],
        "reach": spec["reach"],
        "x_m": spec["x_m"],
        "y_m": spec["y_m"],
        "is_outlet": bool(spec["is_outlet"]),
    } for spec in gage_specs], columns=GAGE_LOCATION_COLUMNS)
    return gage, location


def read_sfr_gage(path):
    """Read an SFR gage ``*.go`` file. Time, stage, and flow are the first three columns.

    Stream storage is included only when the gage header names ``Strm.Del.Stor``.
    """
    header = ""
    with open(path, "r", errors="replace") as handle:
        handle.readline()
        header = handle.readline()
    # The header is a quoted DATA line. The opening quote is separated from
    # Time by a space, so a raw split leaves an empty first token and shifts
    # Strm.Del.Stor. past the last data column.
    tokens = []
    for token in header.replace("DATA:", " ").split():
        cleaned = token.strip().strip('"').strip("'").upper()
        if cleaned:
            tokens.append(cleaned)
    df = pd.read_csv(path, sep=r"\s+", skiprows=2, header=None, engine="python")
    out = pd.DataFrame({
        "model_time_days": pd.to_numeric(df.iloc[:, 0], errors="coerce"),
        "stage": pd.to_numeric(df.iloc[:, 1], errors="coerce"),
        "simulated_flow_m3day": pd.to_numeric(df.iloc[:, 2], errors="coerce"),
    })
    storage_index = next(
        (index for index, token in enumerate(tokens) if "STRM.DEL.STOR" in token),
        None,
    )
    if storage_index is not None and storage_index < df.shape[1]:
        out["stream_storage_m3"] = pd.to_numeric(df.iloc[:, storage_index], errors="coerce")
    return out.dropna(subset=["model_time_days", "simulated_flow_m3day"]).reset_index(drop=True)


def build_gage_output_df(gage_specs, start_date, missing="skip"):
    """Parse gage output files. ``missing`` is ``skip`` or ``error``."""
    start = pd.Timestamp(start_date)
    frames = []
    for spec in gage_specs:
        path = Path(spec["output_path"])
        if not path.is_file():
            message = f"Gage output not found for {spec['gage_name']}: {path}"
            if missing == "error":
                raise FileNotFoundError(message)
            print(message)
            continue
        flow = read_sfr_gage(path)
        dates = start + pd.to_timedelta(flow["model_time_days"] - 1.0, unit="D")
        m3day = flow["simulated_flow_m3day"].to_numpy(dtype=float)
        frames.append(pd.DataFrame({
            "gage_name": spec["gage_name"],
            "model_time_days": flow["model_time_days"],
            "calendar_date": dates.dt.strftime("%Y-%m-%d"),
            "water_year": _water_years(dates),
            "stage": flow["stage"],
            "simulated_flow_m3day": m3day,
            "simulated_flow_cfs": m3day * M3DAY_TO_CFS,
            "flow_rate_unit": "m3/day",
            "gage_output_file": str(path),
        }))
    if not frames:
        return pd.DataFrame(columns=GAGE_OUTPUT_COLUMNS)
    return pd.concat(frames, ignore_index=True)[GAGE_OUTPUT_COLUMNS]


def write_model_database(
    db_dir,
    *,
    nrow,
    ncol,
    delr,
    delc,
    top,
    botm,
    ibound,
    hk,
    vka,
    ss,
    sy,
    x_centers,
    y_centers,
    hru_elev,
    reach_data,
    seg_rec,
    sfr_cfg,
    gage_specs,
    start_date,
    hru_type=None,
    hru_subbasin=None,
    hru_lat=None,
    hru_lon=None,
    irunbnd=None,
    uzf=None,
    include_flows=True,
    missing_gages="skip",
):
    """Write the structural CSV database and, when requested, gage flows."""
    db_dir = Path(db_dir)
    botm = np.asarray(botm, dtype=float)
    nlay = int(botm.shape[0])
    active = _as_3d(ibound, nlay, nrow, ncol, "ibound")[0]

    _write_csv(build_hru_df(
        nrow, ncol, hru_elev, x_centers, y_centers, delr, delc,
        hru_type=hru_type, hru_subbasin=hru_subbasin,
        hru_lat=hru_lat, hru_lon=hru_lon, active=active,
    ), db_dir / "hru.csv")
    _write_csv(build_grid_df(top, botm, ibound), db_dir / "grid.csv")
    _write_csv(build_upw_df(hk, vka, ss, sy, nlay, nrow, ncol), db_dir / "upw.csv")
    _write_csv(build_uzf_df(nrow, ncol, irunbnd=irunbnd, active=active, uzf=uzf), db_dir / "uzf.csv")
    _write_csv(build_sfr_reach_df(reach_data, ncol), db_dir / "sfr_reach.csv")
    _write_csv(build_sfr_segment_df(seg_rec, sfr_cfg), db_dir / "sfr_segment.csv")

    gage, location = build_gage_tables(gage_specs)
    _write_csv(gage, db_dir / "gage.csv")
    _write_csv(location, db_dir / "streamflow_gage_location.csv")
    if include_flows:
        output = build_gage_output_df(gage_specs, start_date, missing=missing_gages)
        if len(output):
            _write_csv(output, db_dir / "streamflow_gage_output.csv")
    return db_dir


def build_comparison_df(gsflow_output, usg_output):
    """Inner-join outlet flows. USG-only is the reference series."""
    def _outlet(df, label):
        part = df[df["gage_name"].astype(str) == "outlet"].copy()
        if part.empty:
            raise ValueError(f"{label} gage output has no outlet gage")
        part["calendar_date"] = pd.to_datetime(part["calendar_date"])
        return part

    gsflow = _outlet(gsflow_output, "GSFLOW-USG")
    usg = _outlet(usg_output, "USG-only")
    merged = pd.merge(
        usg[["calendar_date", "model_time_days", "simulated_flow_m3day"]],
        gsflow[["calendar_date", "simulated_flow_m3day"]],
        on="calendar_date",
        how="inner",
        suffixes=("_usg", "_gsflow"),
    )
    if merged.empty:
        raise ValueError("GSFLOW-USG and USG-only outlet series have no dates in common")
    merged = merged.sort_values("calendar_date")
    dates = pd.to_datetime(merged["calendar_date"])
    residual = merged["simulated_flow_m3day_gsflow"] - merged["simulated_flow_m3day_usg"]
    return pd.DataFrame({
        "gage_name": "outlet",
        "model_time_days": merged["model_time_days"],
        "calendar_date": dates.dt.strftime("%Y-%m-%d"),
        "water_year": _water_years(dates),
        "usg_only_flow_m3day": merged["simulated_flow_m3day_usg"].to_numpy(dtype=float),
        "gsflow_usg_flow_m3day": merged["simulated_flow_m3day_gsflow"].to_numpy(dtype=float),
        "residual_m3day": residual.to_numpy(dtype=float),
        "flow_unit": "m3/day",
        "reference_model": "usg-only",
        "comparison_model": "gsflow-usg",
    }, columns=COMPARISON_COLUMNS).reset_index(drop=True)


def _series_frame(variable, label, unit, description, times, dates, usg, gsflow):
    dates = pd.to_datetime(dates)
    usg = np.asarray(usg, dtype=float)
    gsflow = np.asarray(gsflow, dtype=float)
    return pd.DataFrame({
        "variable": variable,
        "variable_label": label,
        "unit": unit,
        "description": description,
        "model_time_days": np.asarray(times, dtype=float),
        "calendar_date": dates.dt.strftime("%Y-%m-%d"),
        "water_year": _water_years(dates),
        "usg_only": usg,
        "gsflow_usg": gsflow,
        "residual": gsflow - usg,
        "reference_model": "usg-only",
        "comparison_model": "gsflow-usg",
    }, columns=SERIES_COLUMNS)


def _align_series(left, right, left_value, right_value):
    """Inner-join two daily series on calendar date."""
    a = left.copy()
    b = right.copy()
    a["calendar_date"] = pd.to_datetime(a["calendar_date"])
    b["calendar_date"] = pd.to_datetime(b["calendar_date"])
    merged = pd.merge(
        a[["calendar_date", "model_time_days", left_value]],
        b[["calendar_date", right_value]],
        on="calendar_date",
        how="inner",
    ).sort_values("calendar_date")
    return merged


def _output_dir_from_gage_table(path):
    if not Path(path).is_file():
        return None
    df = pd.read_csv(path, nrows=1)
    if df.empty or "gage_output_file" not in df.columns:
        return None
    return Path(str(df["gage_output_file"].iloc[0])).parent


def _model_workspace(output_dir):
    if output_dir is not None and output_dir.name in {"output", "output-test"}:
        return output_dir.parent
    return output_dir


def _existing_output(output_dir, filename):
    """Find a budget or cell-by-cell file next to the gages or the model inputs.

    The control writer sometimes drops the ``output/`` prefix, so the GSFLOW
    budget can land in the model folder while the gage file is under ``output``.
    """
    if output_dir is None:
        return None
    workspace = _model_workspace(output_dir)
    candidates = [output_dir / filename]
    if workspace is not None:
        candidates.extend((workspace / filename, workspace / "output" / filename))
    for path in candidates:
        if path.is_file() and path.stat().st_size > 0:
            return path
    return None


def _force_3d(value, nlay, nrow, ncol):
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0 or arr.size == 1:
        return np.full((nlay, nrow, ncol), float(np.ravel(arr)[0]), dtype=float)
    if arr.ndim == 2:
        return np.broadcast_to(arr, (nlay, nrow, ncol)).copy()
    return arr


def _initial_layer_storage(model, layer_number):
    """Drainable storage from starting head, layer geometry, and specific yield."""
    k = layer_number - 1
    nlay = int(model.nlay)
    nrow = int(model.nrow)
    ncol = int(model.ncol)
    strt = _force_3d(model.bas6.strt.array, nlay, nrow, ncol)
    ibound = _force_3d(model.bas6.ibound.array, nlay, nrow, ncol)
    sy = _force_3d(model.lpf.sy.array, nlay, nrow, ncol)
    top = np.asarray(model.dis.top.array, dtype=float)
    botm = np.asarray(model.dis.botm.array, dtype=float)
    layer_top = top if k == 0 else botm[k - 1]
    layer_bottom = botm[k]
    head = strt[k]
    thickness = np.maximum(0.0, np.minimum(head, layer_top) - layer_bottom)
    area = np.outer(
        np.asarray(model.dis.delc.array, dtype=float),
        np.asarray(model.dis.delr.array, dtype=float),
    )
    storage = thickness * area * sy[k]
    storage[ibound[k] == 0] = 0.0
    return float(np.nansum(storage))


def _load_lpf_model(model_ws):
    import flopy

    model = flopy.mfusg.MfUsg.load(
        "vcatch2.nam",
        model_ws=str(model_ws),
        load_only=["DIS", "BAS6", "LPF"],
        check=False,
        forgive=True,
        verbose=False,
    )
    if model is None or model.dis is None or model.bas6 is None or model.lpf is None:
        raise RuntimeError(f"Could not load DIS, BAS6, and LPF from {model_ws}")
    return model


def _sum_cbc_record(record):
    arr = np.asarray(record)
    if arr.dtype.names is not None:
        for field in ("q", "Q", "flow", "FLOW", "value", "VALUE", "storage", "STORAGE"):
            if field in arr.dtype.names:
                return float(np.nansum(arr[field]))
        raise ValueError(f"CBC record fields are {arr.dtype.names}")
    return float(np.nansum(arr))


def _sum_cbc_layer(records, layer_number):
    if records is None or len(records) == 0:
        return 0.0
    if len(records) == 1:
        arr = np.asarray(records[0])
        if arr.ndim == 3:
            return float(np.nansum(arr[layer_number - 1]))
        if arr.ndim == 2:
            if layer_number != 1:
                raise ValueError(
                    f"CBC storage is 2-D and cannot supply layer {layer_number}"
                )
            return float(np.nansum(arr))
    layer_arr = np.asarray(records[layer_number - 1])
    return float(np.nansum(layer_arr))


def _cbc_storage_change(path, layer_number=None):
    from flopy.utils.binaryfile import CellBudgetFile

    cbb = CellBudgetFile(str(path), precision="auto", verbose=False)
    names = []
    for name in cbb.get_unique_record_names():
        text = name.decode("utf-8", errors="ignore") if isinstance(name, bytes) else str(name)
        names.append(text.strip())
    storage_name = next(name for name in names if "STORAGE" in name.upper())
    rows = []
    for totim, kstpkper in zip(cbb.get_times(), cbb.get_kstpkper()):
        records = cbb.get_data(kstpkper=kstpkper, text=storage_name)
        if layer_number is None:
            change = sum(_sum_cbc_record(record) for record in records)
        else:
            change = _sum_cbc_layer(records, layer_number)
        rows.append({"model_time_days": float(totim), "change": change})
    cbb.close()
    if not rows:
        raise ValueError(f"No STORAGE records in {path}")
    df = pd.DataFrame(rows)
    return df


def _storage_volume(change, initial):
    return float(initial) + CBC_STORAGE_TO_VOLUME_CHANGE_SIGN * np.cumsum(change)


def _read_gsflow_budget(path, start_date):
    df = pd.read_csv(path)
    df.columns = [str(col).strip() for col in df.columns]
    date_col = next(col for col in df.columns if col.lower() == "date")
    dates = pd.to_datetime(df[date_col])
    if dates.isna().all():
        start = pd.Timestamp(start_date)
        dates = start + pd.to_timedelta(np.arange(len(df)), unit="D")
    out = pd.DataFrame({
        "calendar_date": dates,
        "model_time_days": np.arange(1, len(df) + 1, dtype=float),
    })
    for name in ("Stream_S", "Grav_S", "Sat_S", "Unsat_S"):
        if name in df.columns:
            out[name] = pd.to_numeric(df[name], errors="coerce")
    return out


def _usg_surface_storage(gage_dir, start_date):
    """Channel storage from every USG reach gage.

    Gage stream storage is a daily change, matching ``sim_comp.py``.
    The plotted volume is the cumulative sum across reaches.
    """
    paths = sorted(Path(gage_dir).glob("vcatch2.gag*.go"))
    if not paths:
        raise FileNotFoundError(f"No USG gage files in {gage_dir}")
    frames = []
    for path in paths:
        gage = read_sfr_gage(path)
        if "stream_storage_m3" not in gage.columns:
            raise ValueError(f"{path} has no stream-storage column")
        frames.append(gage[["model_time_days", "stream_storage_m3"]].rename(
            columns={"stream_storage_m3": path.name}
        ))
    total = frames[0]
    for frame in frames[1:]:
        total = pd.merge(total, frame, on="model_time_days", how="outer")
    value_cols = [col for col in total.columns if col != "model_time_days"]
    change = total[value_cols].apply(pd.to_numeric, errors="coerce").sum(axis=1, skipna=True)
    start = pd.Timestamp(start_date)
    times = total["model_time_days"].to_numpy(dtype=float)
    return pd.DataFrame({
        "model_time_days": times,
        "calendar_date": start + pd.to_timedelta(times - 1.0, unit="D"),
        "storage_m3": np.cumsum(change.to_numpy(dtype=float)),
    })


def _dated_cbc_volume(cbc_path, start_date, initial, layer_number=None):
    change = _cbc_storage_change(cbc_path, layer_number=layer_number)
    start = pd.Timestamp(start_date)
    times = change["model_time_days"].to_numpy(dtype=float)
    return pd.DataFrame({
        "model_time_days": times,
        "calendar_date": start + pd.to_timedelta(times - 1.0, unit="D"),
        "storage_m3": _storage_volume(change["change"].to_numpy(dtype=float), initial),
    })


def build_comparison_series(scenario_dir, flow_comparison):
    """Streamflow plus the storage comparisons from ``sim_comp.py``.

    Volumes stay in cubic meters. Missing cell-by-cell or budget files omit
    that series instead of failing the streamflow figure.
    """
    scenario_dir = Path(scenario_dir)
    frames = [_series_frame(
        "streamflow",
        "Streamflow",
        "m3/day",
        "Outlet gage flow",
        flow_comparison["model_time_days"],
        flow_comparison["calendar_date"],
        flow_comparison["usg_only_flow_m3day"],
        flow_comparison["gsflow_usg_flow_m3day"],
    )]
    gsflow_out = _output_dir_from_gage_table(scenario_dir / "database" / "streamflow_gage_output.csv")
    usg_out = _output_dir_from_gage_table(
        scenario_dir / "usg_only" / "database" / "streamflow_gage_output.csv"
    )
    start_date = pd.to_datetime(flow_comparison["calendar_date"]).min()
    budget_path = _existing_output(gsflow_out, "vcatch2_csv_output.csv")
    if budget_path is not None and budget_path.is_file() and usg_out is not None:
        try:
            budget = _read_gsflow_budget(budget_path, start_date)
            surface = _usg_surface_storage(usg_out, start_date)
            merged = _align_series(surface, budget, "storage_m3", "Stream_S")
            frames.append(_series_frame(
                "surface_storage",
                "Surface storage",
                "m3",
                "GSFLOW Stream_S and cumulative USG gage storage",
                merged["model_time_days"],
                merged["calendar_date"],
                merged["storage_m3"],
                merged["Stream_S"],
            ))
        except Exception as exc:
            print(f"Surface storage comparison was not written: {exc}")
    else:
        print("Surface storage comparison is waiting for the GSFLOW budget CSV and USG gage files.")

    gsflow_cbc = _existing_output(gsflow_out, "vcatch2.cbc")
    usg_cbc = _existing_output(usg_out, "vcatch2.cbc")
    gsflow_ws = _model_workspace(gsflow_out)
    usg_ws = _model_workspace(usg_out)
    if (
        budget_path is not None and budget_path.is_file()
        and gsflow_cbc is not None and gsflow_cbc.is_file()
        and usg_cbc is not None and usg_cbc.is_file()
        and gsflow_ws is not None and usg_ws is not None
    ):
        try:
            budget = _read_gsflow_budget(budget_path, start_date)
            gsflow_model = _load_lpf_model(gsflow_ws)
            usg_model = _load_lpf_model(usg_ws)
            gsflow_initial_gw = _initial_layer_storage(gsflow_model, 1)
            usg_initial_gw = _initial_layer_storage(usg_model, 2)
            print(
                "Initial groundwater storage (m3): "
                f"GSFLOW-USG {gsflow_initial_gw:,.3f}, USG-only {usg_initial_gw:,.3f}"
            )
            usg_unsat = _dated_cbc_volume(usg_cbc, start_date, 0.0, layer_number=1)
            usg_gw = _dated_cbc_volume(usg_cbc, start_date, usg_initial_gw, layer_number=2)
            gsflow_gw = _dated_cbc_volume(gsflow_cbc, start_date, gsflow_initial_gw, layer_number=None)
            unsat = _align_series(usg_unsat, budget, "storage_m3", "Grav_S")
            frames.append(_series_frame(
                "unsaturated_storage",
                "Unsaturated storage",
                "m3",
                "GSFLOW Grav_S and USG layer 1 storage",
                unsat["model_time_days"],
                unsat["calendar_date"],
                unsat["storage_m3"],
                unsat["Grav_S"],
            ))
            gw = _align_series(usg_gw, gsflow_gw, "storage_m3", "storage_m3")
            frames.append(_series_frame(
                "groundwater_storage",
                "Groundwater storage",
                "m3",
                "Groundwater storage from the cell-by-cell file",
                gw["model_time_days"],
                gw["calendar_date"],
                gw["storage_m3_x"] if "storage_m3_x" in gw.columns else gw["storage_m3"],
                gw["storage_m3_y"] if "storage_m3_y" in gw.columns else gw["storage_m3"],
            ))
        except Exception as exc:
            print(f"Subsurface storage comparison was not written: {exc}")
    else:
        print("Subsurface storage comparison is waiting for both cell-by-cell files.")
    return pd.concat(frames, ignore_index=True)


def fit_stats(reference, comparison):
    """NSE, RMSE, and percent bias with ``reference`` as the baseline.

    Percent bias is ``100 * sum(comparison - reference) / sum(reference)``.
    A positive value means the GSFLOW-USG value is higher than USG-only.
    """
    ref = np.asarray(reference, dtype=float)
    cmp = np.asarray(comparison, dtype=float)
    mask = np.isfinite(ref) & np.isfinite(cmp)
    ref = ref[mask]
    cmp = cmp[mask]
    if ref.size == 0:
        raise ValueError("No overlapping outlet flows")
    err = cmp - ref
    rmse = float(np.sqrt(np.mean(np.square(err))))
    denom = float(np.sum(np.square(ref - np.mean(ref))))
    nse = float(1.0 - np.sum(np.square(err)) / denom) if denom > 0.0 else float("nan")
    ref_sum = float(np.sum(ref))
    pbias = float(100.0 * np.sum(err) / ref_sum) if abs(ref_sum) > 0.0 else float("nan")
    return {
        "n_days": int(ref.size),
        "nash_sutcliffe": nse,
        "rmse_m3day": rmse,
        "percent_bias": pbias,
    }


def _stream_coordinates(hru, reaches):
    merged = reaches.merge(
        hru[["hru_id", "x_m", "y_m", "hru_elev"]],
        on="hru_id",
        how="left",
    )
    return merged.sort_values(["segment", "reach"])


def write_streamflow_html(html_path, hru, reaches, locations, series, title):
    """Plan-view map plus a dropdown of GSFLOW-USG versus USG-only series."""
    try:
        import plotly.graph_objects as go
        from plotly.subplots import make_subplots
    except ImportError as exc:
        raise ImportError(
            "Plotly is required to write the V-catchment streamflow figure"
        ) from exc

    series = series.copy()
    stream = _stream_coordinates(hru, reaches)
    outlet = locations[locations["is_outlet"].astype(str).str.lower().isin(["true", "1"])]
    if outlet.empty:
        outlet = locations[locations["gage_name"].astype(str) == "outlet"]

    elev = hru.pivot(index="row", columns="col", values="hru_elev").sort_index().sort_index(axis=1)
    x_vals = (
        hru.sort_values("col").drop_duplicates("col")["x_m"].to_numpy(dtype=float)
    )
    y_vals = (
        hru.sort_values("row").drop_duplicates("row")["y_m"].to_numpy(dtype=float)
    )

    fig = make_subplots(
        rows=1,
        cols=2,
        column_widths=[0.48, 0.52],
        horizontal_spacing=0.10,
        subplot_titles=("Land surface and channel", "GSFLOW-USG and USG-only"),
    )
    fig.add_trace(go.Heatmap(
        z=elev.to_numpy(dtype=float),
        x=x_vals,
        y=y_vals,
        colorscale="Earth",
        colorbar={
            "title": {"text": "Elevation (m)"},
            "orientation": "h",
            "x": 0.20,
            "xref": "paper",
            "y": -0.30,
            "yref": "paper",
            "len": 0.32,
            "thickness": 12,
            "tickangle": 0,
            "nticks": 5,
        },
        hovertemplate="x %{x:.1f} m<br>y %{y:.1f} m<br>elevation %{z:.2f} m<extra></extra>",
        name="Land surface",
    ), row=1, col=1)
    fig.add_trace(go.Scatter(
        x=stream["x_m"],
        y=stream["y_m"],
        mode="lines",
        line={"color": "#1a5276", "width": 3},
        name="SFR channel",
        hovertemplate="reach %{customdata}<br>x %{x:.1f} m<br>y %{y:.1f} m<extra></extra>",
        customdata=stream["reach"],
    ), row=1, col=1)
    if len(outlet):
        fig.add_trace(go.Scatter(
            x=outlet["x_m"],
            y=outlet["y_m"],
            mode="markers",
            marker={"size": 14, "color": "#c0392b", "symbol": "diamond"},
            name="Outlet gage",
            hovertemplate="outlet<br>x %{x:.1f} m<br>y %{y:.1f} m<extra></extra>",
        ), row=1, col=1)

    ordered = [name for name in SERIES_ORDER if name in set(series["variable"])]
    ordered.extend(
        name for name in series["variable"].drop_duplicates() if name not in ordered
    )
    parts = [series[series["variable"] == name].sort_values("calendar_date") for name in ordered]

    def _figure_title(part):
        stats = fit_stats(part["usg_only"], part["gsflow_usg"])
        pbias = stats["percent_bias"]
        nse = stats["nash_sutcliffe"]
        pbias_text = f"{pbias:.2f}%" if np.isfinite(pbias) else "n/a"
        nse_text = f"{nse:.3f}" if np.isfinite(nse) else "n/a"
        unit = str(part["unit"].iloc[0])
        label = str(part["variable_label"].iloc[0])
        description = str(part["description"].iloc[0])
        return (
            f"{title}<br><sup>{label}: {description}. "
            "USG-only is the reference. Positive percent bias means GSFLOW-USG is higher.</sup>"
            f"<br><sup>NSE {nse_text} · RMSE {stats['rmse_m3day']:.4g} {unit} · "
            f"PBIAS {pbias_text} · {stats['n_days']} paired days</sup>"
        )

    n_fixed = len(fig.data)
    for index, part in enumerate(parts):
        dates = pd.to_datetime(part["calendar_date"])
        unit = str(part["unit"].iloc[0])
        visible = index == 0
        fig.add_trace(go.Scatter(
            x=dates,
            y=part["usg_only"],
            mode="lines+markers" if len(part) < 2 else "lines",
            line={"color": "#1a5276", "width": 2},
            marker={"size": 8, "color": "#1a5276"},
            name="USG-only",
            visible=visible,
            showlegend=visible,
            hovertemplate=f"%{{x|%Y-%m-%d}}<br>USG-only %{{y:.4g}} {unit}<extra></extra>",
        ), row=1, col=2)
        fig.add_trace(go.Scatter(
            x=dates,
            y=part["gsflow_usg"],
            mode="lines+markers" if len(part) < 2 else "lines",
            line={"color": "#d35400", "width": 2},
            marker={"size": 8, "color": "#d35400"},
            name="GSFLOW-USG",
            visible=visible,
            showlegend=visible,
            hovertemplate=f"%{{x|%Y-%m-%d}}<br>GSFLOW-USG %{{y:.4g}} {unit}<extra></extra>",
        ), row=1, col=2)

    buttons = []
    for index, part in enumerate(parts):
        visible = [True] * n_fixed + [False] * (2 * len(parts))
        visible[n_fixed + 2 * index] = True
        visible[n_fixed + 2 * index + 1] = True
        showlegend = [True] * n_fixed + [False] * (2 * len(parts))
        showlegend[n_fixed + 2 * index] = True
        showlegend[n_fixed + 2 * index + 1] = True
        unit = str(part["unit"].iloc[0])
        ylabel = f"{part['variable_label'].iloc[0]} ({unit})"
        buttons.append({
            "label": str(part["variable_label"].iloc[0]),
            "method": "update",
            "args": [
                {"visible": visible, "showlegend": showlegend},
                {
                    "title.text": _figure_title(part),
                    "yaxis2.title.text": ylabel,
                    "yaxis2.autorange": True,
                },
            ],
        })

    fig.update_xaxes(title_text="x (m)", row=1, col=1)
    fig.update_yaxes(title_text="y (m)", scaleanchor="x", scaleratio=1, row=1, col=1)
    fig.update_xaxes(title_text="Date", row=1, col=2)
    fig.update_yaxes(title_text=f"{parts[0]['variable_label'].iloc[0]} ({parts[0]['unit'].iloc[0]})", row=1, col=2)
    fig.update_layout(
        title={"text": _figure_title(parts[0]), "x": 0.02},
        updatemenus=[{
            "type": "dropdown",
            "direction": "down",
            "active": 0,
            "x": 0.57,
            "xanchor": "left",
            "y": 1.02,
            "yanchor": "bottom",
            "buttons": buttons,
            "bgcolor": "white",
            "bordercolor": "#cccccc",
        }],
        template="plotly_white",
        width=1100,
        height=760,
        legend={"orientation": "h", "y": -0.36},
        margin={"t": 160, "b": 120, "l": 60, "r": 30},
    )

    html_path = Path(html_path)
    html_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(str(html_path), include_plotlyjs=True, full_html=True)
    print(f"Wrote {html_path}")
    print("Comparison menu: " + ", ".join(str(part["variable_label"].iloc[0]) for part in parts))
    return html_path


def refresh_scenario(scenario_dir, title):
    """Write the outlet comparison and map when both model databases have gage flows."""
    scenario_dir = Path(scenario_dir)
    gsflow_db = scenario_dir / "database"
    usg_db = scenario_dir / "usg_only" / "database"
    gsflow_flow = gsflow_db / "streamflow_gage_output.csv"
    usg_flow = usg_db / "streamflow_gage_output.csv"
    if not gsflow_flow.is_file() or not usg_flow.is_file():
        print(
            "Outlet comparison is waiting for gage tables from both "
            f"GSFLOW-USG ({gsflow_flow.name} exists={gsflow_flow.is_file()}) and "
            f"USG-only ({usg_flow.name} exists={usg_flow.is_file()})."
        )
        return None

    comparison = build_comparison_df(pd.read_csv(gsflow_flow), pd.read_csv(usg_flow))
    _write_csv(comparison, gsflow_db / "streamflow_comparison.csv")
    series = build_comparison_series(scenario_dir, comparison)
    _write_csv(series, gsflow_db / "comparison_series.csv")

    geometry_db = gsflow_db if (gsflow_db / "hru.csv").is_file() else usg_db
    hru = pd.read_csv(geometry_db / "hru.csv")
    reaches = pd.read_csv(geometry_db / "sfr_reach.csv")
    locations = pd.read_csv(geometry_db / "streamflow_gage_location.csv")
    html_path = (
        scenario_dir / "model_viz" / "2_Streamflow_maps" / "streamflow_interactive.html"
    )
    write_streamflow_html(html_path, hru, reaches, locations, series, title)
    return html_path


def _load_script(path, name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _first_existing(paths):
    for path in paths:
        if path.is_file():
            return path
    return paths[0]


def _refresh_gsflow_script(module, scenario_dir, title, outlet_long_name):
    """Rebuild one GSFLOW database from the script's geometry and any existing gage file."""
    from flopy.discretization import StructuredGrid

    delr = np.full(module.NCOL, module.DX, dtype=float)
    delc = np.full(module.NROW, module.DY, dtype=float)
    grid0 = StructuredGrid(delr=delr, delc=delc)
    dem = module.build_dem(grid0.xcellcenters, grid0.ycellcenters)
    botm = (dem - module.THICKNESS).reshape((1, module.NROW, module.NCOL))
    grid = StructuredGrid(delr=delr, delc=delc, top=dem, botm=botm)
    watershed = np.ones((module.NROW, module.NCOL), dtype=int)
    notch_path = module.order_path_upstream_to_downstream(
        module.build_notch_path(watershed, grid.xcellcenters),
        dem,
    )
    reach_data, seg_rec, irunbnd, _channel = module.build_sfr2_from_path(
        dem, notch_path, module.SFR_CONFIG
    )
    gage_path = _first_existing([
        scenario_dir / module.GAGE_OUTFILE,
        scenario_dir / "output-test" / f"{module.MODELNAME}.gag1.go",
    ])
    gage_specs = make_gage_specs(
        notch_path,
        grid.xcellcenters,
        grid.ycellcenters,
        segment=module.GAGE_SEG,
        outtype=module.GAGE_OUTTYPE,
        first_unit=module.GAGE_OUT_UNIT,
        output_paths=gage_path,
        outlet_long_name=outlet_long_name,
    )
    shape = (module.NLAY, module.NROW, module.NCOL)
    write_model_database(
        scenario_dir / "database",
        nrow=module.NROW,
        ncol=module.NCOL,
        delr=delr,
        delc=delc,
        top=dem,
        botm=botm,
        ibound=watershed,
        hk=np.full(shape, module.HK, dtype=float),
        vka=np.full(shape, module.VKA, dtype=float),
        ss=np.full(shape, module.SS, dtype=float),
        sy=np.full(shape, module.SY, dtype=float),
        x_centers=grid.xcellcenters,
        y_centers=grid.ycellcenters,
        hru_elev=dem,
        hru_type=watershed,
        hru_subbasin=watershed,
        hru_lat=np.full((module.NROW, module.NCOL), module.HRU_LAT_DEG),
        irunbnd=irunbnd,
        uzf=module.uzf_surface(notch_path) if hasattr(module, "uzf_surface") else None,
        reach_data=reach_data,
        seg_rec=seg_rec,
        sfr_cfg=module.SFR_CONFIG,
        gage_specs=gage_specs,
        start_date=module.START_DATE,
        include_flows=gage_path.is_file(),
        missing_gages="skip",
    )
    return notch_path


def _refresh_usg_script(module, model_dir, outlet_long_name):
    """Rebuild one USG-only database from the script's geometry and existing gage files."""
    from flopy.discretization import StructuredGrid

    delr = np.full(module.NCOL, module.DX, dtype=float)
    delc = np.full(module.NROW, module.DY, dtype=float)
    grid0 = StructuredGrid(delr=delr, delc=delc)
    dem = module.build_dem(grid0.xcellcenters, grid0.ycellcenters)
    model_top = dem + module.TOP_LAYER_THICKNESS
    botm = np.empty((module.NLAY, module.NROW, module.NCOL), dtype=float)
    botm[0, :, :] = dem
    botm[1, :, :] = dem - module.THICKNESS
    grid = StructuredGrid(delr=delr, delc=delc, top=model_top, botm=botm)
    watershed = np.ones((module.NROW, module.NCOL), dtype=int)
    ibound = np.ones((module.NLAY, module.NROW, module.NCOL), dtype=int)
    notch_path = module.order_path_upstream_to_downstream(
        module.build_notch_path(watershed, grid.xcellcenters),
        dem,
    )
    reach_data, seg_rec, irunbnd, _channel = module.build_sfr2_from_path(
        dem, notch_path, module.SFR_CONFIG
    )
    hk = np.zeros((module.NLAY, module.NROW, module.NCOL), dtype=float)
    vka = np.zeros_like(hk)
    hk[1, :, :] = module.HK
    vka[1, :, :] = module.VKA
    hk[0, :, :] = module.HK
    vka[0, :, :] = module.VKA
    for r, c in notch_path:
        vka[0, r, c] = module.HK
    output_paths = []
    for ireach in range(1, len(notch_path) + 1):
        output_paths.append(_first_existing([
            model_dir / "output-test" / f"{module.MODELNAME}.gag{ireach}.go",
            model_dir / "output" / f"{module.MODELNAME}.gag{ireach}.go",
        ]))
    gage_specs = make_gage_specs(
        notch_path,
        grid.xcellcenters,
        grid.ycellcenters,
        segment=module.GAGE_SEG,
        outtype=module.GAGE_OUTTYPE,
        first_unit=module.GAGE_FIRST_OUT_UNIT,
        output_paths=output_paths,
        outlet_long_name=outlet_long_name,
    )
    shape = (module.NLAY, module.NROW, module.NCOL)
    write_model_database(
        model_dir / "database",
        nrow=module.NROW,
        ncol=module.NCOL,
        delr=delr,
        delc=delc,
        top=model_top,
        botm=botm,
        ibound=ibound,
        hk=hk,
        vka=vka,
        ss=np.full(shape, module.SS, dtype=float),
        sy=np.full(shape, module.SY, dtype=float),
        x_centers=grid.xcellcenters,
        y_centers=grid.ycellcenters,
        hru_elev=dem,
        hru_type=watershed,
        hru_subbasin=watershed,
        irunbnd=irunbnd,
        uzf=module.uzf_surface(notch_path) if hasattr(module, "uzf_surface") else None,
        reach_data=reach_data,
        seg_rec=seg_rec,
        sfr_cfg=module.SFR_CONFIG,
        gage_specs=gage_specs,
        start_date=module.START_DATE,
        include_flows=any(path.is_file() for path in output_paths),
        missing_gages="skip",
    )


def refresh_from_existing_outputs(root=None):
    """Write both scenario databases and figures from the build scripts and saved gage files.

    This does not run MODFLOW. The build scripts call the same writers after a simulation.
    """
    root = Path(root) if root is not None else Path(__file__).resolve().parent
    scenarios = (
        (
            "all_recharge",
            "V-catchment groundwater recharge: GSFLOW-USG and USG-only",
            "Groundwater-recharge outlet",
            "vcatch_all_gsflow",
            "vcatch_all_usg",
            "vcatch2.py",
            "vcatch2_usg.py",
        ),
        (
            "mix",
            "V-catchment mixed streamflow generation: GSFLOW-USG and USG-only",
            "Mixed-generation outlet",
            "vcatch_mix_gsflow",
            "vcatch_mix_usg",
            "vcatch2.py",
            "vcatch2.py",
        ),
        (
            "all_recharge_uzf",
            "V-catchment groundwater recharge with by-cell UZF: GSFLOW-USG and USG-only",
            "Groundwater-recharge UZF outlet",
            "vcatch_uzf_gsflow",
            "vcatch_uzf_usg",
            "vcatch2.py",
            "vcatch2_usg.py",
        ),
    )
    for folder, title, outlet_name, gsflow_mod, usg_mod, gsflow_file, usg_file in scenarios:
        scenario_dir = root / folder
        print(f"\n=== {folder} ===")
        gsflow = _load_script(scenario_dir / gsflow_file, gsflow_mod)
        usg = _load_script(scenario_dir / "usg_only" / usg_file, usg_mod)
        _refresh_gsflow_script(gsflow, scenario_dir, title, outlet_name)
        _refresh_usg_script(usg, scenario_dir / "usg_only", outlet_name)
        refresh_scenario(scenario_dir, title)


if __name__ == "__main__":
    refresh_from_existing_outputs()
