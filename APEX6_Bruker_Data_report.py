#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
APEX6 / SAINT experimental report generator (Bruker single-crystal X-ray diffraction).

Reads up to three files written by Bruker APEX6:
  * <sample>.xml      APEX6 sample database export (audit trail)
  * *_0m._ls          SAINT integration listing
  * *_0m.p4p          SAINT final orientation / unit-cell file
and writes a plain-text report (default name: sample.txt).

Usage
  GUI          : python APEX6_Bruker_Data_report.py
  Command line : python APEX6_Bruker_Data_report.py --xml S.xml --ls S_0m._ls --p4p S_0m.p4p -o sample.txt

Only the Python standard library is required (numpy is NOT needed).
"""

import argparse
import base64
import datetime
import io
import math
import os
import pickle
import re
import statistics
import struct
import sys
import textwrap
import xml.etree.ElementTree as ET

REPORT_WIDTH = 80

# =============================================================================
# Quality criteria
# =============================================================================
# Each entry: (thresholds for Excellent / Good / Fair, higher_is_better)
# Anything beyond the "Fair" threshold is rated "Poor".
CRITERIA = {
    # Merging R after scaling/absorption correction (XPREP, = CIF _diffrn_reflns_av_R_equivalents)
    "rint":              ((0.05, 0.08, 0.12), False),
    # Completeness in % (SAINT: Laue group / XPREP: after scaling)
    "completeness":      ((99.0, 98.0, 95.0), True),
    # Mean I/sigma(I) after scaling (XPREP, all data)
    "i_sigma_scaled":    ((20.0, 10.0, 5.0), True),
    # Mean I/sigma(I) of the integrated, unscaled data (SAINT)
    "i_sigma_saint":     ((25.0, 15.0, 10.0), True),
    # % of integrated reflections with I < 2 sigma (SAINT)
    "pct_lt_2sigma":     ((10.0, 20.0, 30.0), False),
    # Average spot-shape (profile) correlation (SAINT)
    "spot_shape":        ((0.90, 0.80, 0.70), True),
    # Mosaicity in degrees (P4P "MOSAIC" record)
    "mosaicity":         ((0.40, 0.50, 0.60), False),
}

# IUCr / checkCIF minimum resolution: sin(theta_max)/lambda >= 0.6 A^-1  (d <= 0.833 A)
MIN_SIN_THETA_OVER_LAMBDA = 0.6

# A run is flagged when its raw Rsym is larger than this factor times the median over all runs
RUN_OUTLIER_FACTOR = 2.0

RATING_LABELS = ("✅✅ Excellent", "✅ Good", "⚠️ Fair", "❌ Poor")
NOT_AVAILABLE = "n/a"

KALPHA_WAVELENGTHS = {  # Angstrom, K-alpha mean
    "Cu": 1.54184, "Mo": 0.71073, "Ag": 0.56086, "Ga": 1.34139, "In": 0.51359, "Cr": 2.29100, "Co": 1.79026,
}


def rate(value, key):
    """Return a quality label for *value* according to CRITERIA[key]."""
    if value is None:
        return "❓ not available"
    thresholds, higher_is_better = CRITERIA[key]
    for limit, label in zip(thresholds, RATING_LABELS):
        if (value >= limit) if higher_is_better else (value <= limit):
            return label
    return RATING_LABELS[-1]


def criteria_text(key, fmt="{:g}"):
    """Human-readable description of the thresholds of one criterion."""
    thresholds, higher_is_better = CRITERIA[key]
    sign = "≥" if higher_is_better else "≤"
    names = ("Excellent", "Good", "Fair")
    return ", ".join(f"{n} {sign} {fmt.format(t)}" for n, t in zip(names, thresholds))


# =============================================================================
# Small helpers
# =============================================================================

def to_float(value):
    """Convert to float, returning None when not possible."""
    try:
        if value is None:
            return None
        result = float(value)
        return None if math.isnan(result) else result
    except (TypeError, ValueError):
        return None


def first(value):
    """First element of a list (APEX stores per-run values as lists), or the value itself."""
    if isinstance(value, (list, tuple)):
        return value[0] if value else None
    return value


def fmt(value, pattern="{}", default=NOT_AVAILABLE):
    """Format a value, falling back to 'n/a' when it is missing."""
    if value is None or value == "":
        return default
    try:
        return pattern.format(value)
    except (ValueError, TypeError):
        return str(value)


def with_esd(value, esd, default_decimals=4):
    """Crystallographic notation: 9.4902(3), 2326.43(12). Exact values (esd = 0) print without esd."""
    value, esd = to_float(value), to_float(esd)
    if value is None:
        return NOT_AVAILABLE
    if not esd or esd <= 0:
        if abs(value - round(value)) < 5e-4:
            return f"{round(value)}"
        return f"{value:.{default_decimals}f}"
    exponent = math.floor(math.log10(esd))
    digits = round(esd / 10 ** exponent)
    if digits == 10:
        exponent, digits = exponent + 1, 1
    if digits == 1:  # keep two significant digits when the leading digit is 1
        exponent -= 1
        digits = round(esd / 10 ** exponent)
    decimals = max(0, -exponent)
    if exponent > 0:
        digits = digits * 10 ** exponent
    return f"{value:.{decimals}f}({digits})"


def cif_text(text):
    """Translate the CIF special-character codes used by APEX (e.g. '\\w and \\f scans')."""
    if not isinstance(text, str):
        return text
    for code, char in (("\\w", "ω"), ("\\f", "φ"), ("\\q", "θ"), ("\\k", "κ"), ("\\c", "χ"), ("\\a", "α"), ("\\l", "λ")):
        text = text.replace(code, char)
    return text


def read_text(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as handle:
        return handle.read()


def search_number(pattern, text, cast=float, group=1):
    match = re.search(pattern, text)
    if not match:
        return None
    try:
        return cast(match.group(group))
    except ValueError:
        return None


# =============================================================================
# APEX6 XML file
# =============================================================================
# Values of the <audit_trail_data> table are base64-encoded Python pickles.
# pickle.loads() can execute arbitrary code, so a restricted unpickler is used:
# only plain Python containers/numbers/strings and numpy scalars are accepted.

class _NumpyDtype:
    def __init__(self, code, *_args):
        self.code = code
        self.byteorder = "<"

    def __setstate__(self, state):
        if isinstance(state, tuple) and len(state) > 1 and state[1] in ("<", ">"):
            self.byteorder = state[1]


def _numpy_scalar(dtype, data):
    formats = {"f8": "d", "f4": "f", "f2": "e", "i8": "q", "i4": "i", "i2": "h", "i1": "b",
               "u8": "Q", "u4": "I", "u2": "H", "u1": "B", "b1": "?"}
    code = getattr(dtype, "code", "")
    if code not in formats:
        raise pickle.UnpicklingError(f"unsupported numpy dtype '{code}'")
    return struct.unpack(getattr(dtype, "byteorder", "<") + formats[code], data)[0]


class _SafeUnpickler(pickle.Unpickler):
    _ALLOWED = {
        ("numpy", "dtype"): _NumpyDtype,
        ("numpy.core.multiarray", "scalar"): _numpy_scalar,
        ("numpy._core.multiarray", "scalar"): _numpy_scalar,
    }

    def find_class(self, module, name):
        try:
            return self._ALLOWED[(module, name)]
        except KeyError:
            raise pickle.UnpicklingError(f"blocked object {module}.{name}") from None


def _decode_value(text):
    text = "".join(text.split()).replace("-", "+").replace("_", "/")
    text += "=" * (-len(text) % 4)
    return _SafeUnpickler(io.BytesIO(base64.b64decode(text))).load()


def decode_xml_file(file_path):
    """
    Return (values, sample_info, undecoded_keywords).
    'values' maps each CIF-like keyword to its most recent value in the audit trail.
    """
    root = ET.fromstring(read_text(file_path))
    values, undecoded = {}, []

    for row in root.findall(".//row"):
        keyword_node, value_node = row.find("keyword"), row.find("value")
        if keyword_node is None or value_node is None or not keyword_node.text or not value_node.text:
            continue
        try:
            values[keyword_node.text] = _decode_value(value_node.text)  # later rows overwrite older ones
        except Exception:
            if keyword_node.text not in undecoded:
                undecoded.append(keyword_node.text)

    sample_info = {}
    sample_row = root.find("./samples/row")
    if sample_row is not None:
        for tag in ("sample_name", "formula", "crystallization", "when_created", "last_modified"):
            node = sample_row.find(tag)
            if node is not None and node.text and node.text != "None":
                sample_info[tag] = node.text.strip()

    return values, sample_info, undecoded


def is_centrosymmetric(symops):
    """True when the list of symmetry operators contains the inversion (-x,-y,-z)."""
    if not isinstance(symops, (list, tuple)) or not symops:
        return None
    for op in symops:
        parts = [p.strip().lower().replace(" ", "") for p in str(op).split(",")]
        if parts == ["-x", "-y", "-z"]:
            return True
    return False


def extract_key_data(v, sample_info=None):
    """Collect the quantities used in the report from the decoded XML values."""
    sample_info = sample_info or {}
    d = {}

    d["entry_id"] = v.get("_entry.id") or sample_info.get("sample_name")
    d["created"] = (sample_info.get("when_created") or "")[:16] or None

    # --- Source -----------------------------------------------------------
    d["target"] = v.get("_diffrn_source.target")
    d["voltage"] = to_float(v.get("_diffrn_source.voltage"))
    d["current"] = to_float(v.get("_diffrn_source.current"))
    d["probe"] = v.get("_diffrn_radiation.probe")
    wavelength = to_float(v.get("_cell_measurement.wavelength")) or to_float(first(v.get("_bruker_diffrn_runs.wavelength")))
    if wavelength is None and d["target"] in KALPHA_WAVELENGTHS:
        wavelength = KALPHA_WAVELENGTHS[d["target"]]
    d["wavelength"] = wavelength

    temperature = to_float(v.get("_diffrn.ambient_temp"))
    if temperature is None:
        temperature = to_float(first(v.get("_bruker_diffrn_runs.temperature")))
    d["temperature"] = temperature

    # --- Unit cell --------------------------------------------------------
    for name in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma", "volume"):
        d[f"cell_{name}"] = to_float(v.get(f"_cell.{name}"))
        d[f"cell_{name}_esd"] = to_float(v.get(f"_cell.{name}_esd"))
    d["z"] = to_float(v.get("_cell.formula_units_Z"))
    d["cell_reflns_used"] = v.get("_cell_measurement.reflns_used")
    d["cell_theta_min"] = to_float(v.get("_cell_measurement.theta_min"))
    d["cell_theta_max"] = to_float(v.get("_cell_measurement.theta_max"))

    # --- Symmetry ---------------------------------------------------------
    d["crystal_system"] = v.get("_space_group.crystal_system")
    d["space_group"] = v.get("_space_group.name_H-M_alt")
    d["space_group_number"] = v.get("_space_group.IT_number")
    d["hall_symbol"] = v.get("_space_group.name_Hall")
    d["laue_group"] = v.get("_space_group.bruker_Laue_group")
    d["lattice_type"] = v.get("_space_group.bruker_lattice_type")
    d["centrosymmetric"] = is_centrosymmetric(v.get("_space_group_symop.operation_xyz"))

    # --- Chemistry / crystal ---------------------------------------------
    d["formula"] = v.get("_chemical_formula.sum") or sample_info.get("formula")
    d["formula_weight"] = to_float(v.get("_chemical_formula.weight"))
    d["colour"] = v.get("_exptl_crystal.colour")
    d["shape"] = v.get("_exptl_crystal.description") or v.get("_exptl_crystal.shape")
    d["solvent"] = v.get("_exptl_crystal_grow.details") or sample_info.get("crystallization")
    sizes = [to_float(v.get(f"_exptl_crystal.size_{k}")) for k in ("max", "mid", "min")]
    d["crystal_size"] = sizes if all(s is not None for s in sizes) else None

    volume = d["cell_volume"]
    if d["z"] and d["formula_weight"] and volume:
        d["density"] = d["z"] * d["formula_weight"] / (volume * 0.602214076)  # g/cm^3
    else:
        d["density"] = None

    # --- Data collection --------------------------------------------------
    d["method"] = cif_text(v.get("_diffrn_measurement.method"))
    d["exposure_total_s"] = to_float(v.get("_diffrn_measurement.bruker_total_exposure_time"))
    d["detector_distance"] = to_float(first(v.get("_bruker_diffrn_runs.distance")))
    d["detector_resolution"] = to_float(v.get("_diffrn_detector.area_resol_mean"))
    d["reduction_process"] = v.get("_diffrn_reflns.reduction_process")

    runs = []
    axes = v.get("_bruker_diffrn_runs.axis")
    if isinstance(axes, list):
        def column(name):
            data = v.get(f"_bruker_diffrn_runs.{name}")
            return data if isinstance(data, list) and len(data) == len(axes) else [None] * len(axes)
        for axis, width, time, images, theta in zip(axes, column("width"), column("time"), column("images"), column("theta")):
            runs.append({"axis": axis, "width": to_float(width), "time": to_float(time),
                         "images": int(images) if to_float(images) is not None else None,
                         "two_theta": to_float(theta)})
    d["runs"] = runs

    # --- Reflections ------------------------------------------------------
    d["reflns_number"] = v.get("_diffrn_reflns.number")
    d["reflns_gt"] = v.get("_diffrn_reflns.bruker_number_gt")
    d["theta_max"] = to_float(v.get("_diffrn_reflns.theta_max"))
    d["rint"] = to_float(v.get("_diffrn_reflns.av_R_equivalents"))
    if d["theta_max"] and wavelength:
        sin_theta = math.sin(math.radians(d["theta_max"]))
        d["d_min"] = wavelength / (2 * sin_theta)
        d["sin_theta_over_lambda"] = sin_theta / wavelength
    else:
        d["d_min"] = d["sin_theta_over_lambda"] = None

    # --- Merging statistics per resolution shell (written by XPREP) --------
    shells = []
    low, high = v.get("_reflns_shell.d_res_low"), v.get("_reflns_shell.d_res_high")
    if isinstance(low, list) and isinstance(high, list) and len(low) == len(high):
        def shell_column(name):
            data = v.get(f"_reflns_shell.{name}")
            return data if isinstance(data, list) and len(data) == len(low) else [None] * len(low)
        for row in zip(low, high, shell_column("percent_possible_all"), shell_column("number_unique_all"),
                       shell_column("number_measured_all"), shell_column("meanI_over_sigI_all"),
                       shell_column("Rmerge_I_all")):
            d_low, d_high, completeness, unique, measured, i_sigma, rmerge = (to_float(x) for x in row)
            shells.append({
                "d_low": d_low, "d_high": d_high, "completeness": completeness,
                "unique": int(unique) if unique is not None else None,
                "redundancy": measured / unique if measured and unique else None,
                "i_sigma": i_sigma,
                "rmerge": rmerge / 100.0 if rmerge is not None else None,  # stored in %
            })
    # APEX appends the overall line (lowest d_low to highest resolution) after the shells
    d["shell_overall"] = shells.pop() if len(shells) > 1 and shells[-1]["d_low"] == shells[0]["d_low"] else None
    d["shells"] = shells

    # --- Absorption correction / scaling -----------------------------------
    d["absorpt_type"] = v.get("_exptl.absorpt_correction_type")
    d["t_min"] = to_float(v.get("_exptl.absorpt_correction_T_min"))
    d["t_max"] = to_float(v.get("_exptl.absorpt_correction_T_max"))
    t_ratio = to_float(v.get("_exptl.bruker_absorpt_correction_T_ratio"))
    if t_ratio is None and d["t_min"] is not None and d["t_max"]:
        t_ratio = d["t_min"] / d["t_max"]
    d["t_ratio"] = t_ratio
    faces = v.get("_exptl_crystal_face.perp_dist")
    d["n_faces"] = len(faces) if isinstance(faces, list) else None

    # --- Software ----------------------------------------------------------
    d["sw_collection"] = v.get("_computing.data_collection")
    d["sw_cell"] = v.get("_computing.cell_refinement")
    d["sw_reduction"] = v.get("_computing.data_reduction")
    d["sw_scaling"] = v.get("_computing.bruker_data_scaling")

    return d


# =============================================================================
# SAINT ._ls listing
# =============================================================================
# Column widths of the SAINT statistics tables:
#   Label(10) #(7) Pairs(7) Uniq(7) Merg(7) %<2s(5) <I>(10) <#Sig>(7) <Bg>(8) Rsym(6) ...
# Fixed-width slicing is required because adjacent columns can touch (e.g. "1090100.0").
_STAT_SLICES = {"label": (0, 10), "n": (10, 17), "pairs": (17, 24), "unique": (24, 31), "merged": (31, 38),
                "pct_lt_2sigma": (38, 43), "mean_i": (43, 53), "i_sigma": (53, 60), "background": (60, 68),
                "rsym": (68, 74)}


def _parse_stat_table(ls_content, name):
    """Rows of the last SAINT statistics table whose first column header is *name*."""
    matches = list(re.finditer(r"^ *" + re.escape(name) + r" +# +Pairs.*$", ls_content, re.MULTILINE))
    if not matches:
        return []
    rows = []
    for line in ls_content[matches[-1].end():].splitlines()[1:]:
        if not line.strip():
            break
        row = {key: to_float(line[a:b]) for key, (a, b) in _STAT_SLICES.items()}
        if row["n"] is None:  # closing line of the table (upper bin limit only)
            break
        rows.append(row)
    return rows


def _parse_coverage_table(ls_content):
    """Cumulative coverage table: one row per resolution limit ('to d')."""
    match = re.search(r"Coverage Statistics(.*?)(?:\n\s*\nLocal LS|\nUnconstrained|\Z)", ls_content, re.DOTALL)
    if not match:
        return []
    keys = ("d_min", "observed", "theory", "completeness", "redundancy", "rsym", "pairs", "pct_pairs",
            "r_shell", "shell_i_sigma", "shell_pct_lt_2sigma")
    rows = []
    for line in match.group(1).splitlines():
        parts = line.split()
        if len(parts) >= 7 and parts[0] == "to":
            numbers = [to_float(p) for p in parts[1:]]
            if None not in numbers[:6]:
                rows.append(dict(zip(keys, numbers)))
    return rows


def extract_ls_data(ls_file_path):
    """Extract integration statistics from the SAINT ._ls listing."""
    ls = read_text(ls_file_path)
    d = {}

    version = re.search(r"^SAINT\s+(V[\w.]+)", ls, re.MULTILINE)
    d["saint_version"] = version.group(1) if version else None

    d["spots_predicted"] = search_number(r"Total spots predicted:\s+(\d+)", ls, int)
    d["spots_written"] = search_number(r"Total spot components written:\s+(\d+)", ls, int)
    d["spots_final"] = search_number(r"Number written:\s+(\d+)", ls, int)
    d["rejected_shape"] = search_number(r"Rejected due to poor spot shape:\s+(\d+)", ls, int)
    d["topped_spots"] = search_number(r"Spots with topped/rescanned pixels:\s+(\d+)", ls, int)

    # Exclusion counters are flagged with '*' in the listing
    d["excluded"] = [(m.group(1).strip(), int(m.group(2)))
                     for m in re.finditer(r"^(.+?):\s+(\d+)\*\s*$", ls, re.MULTILINE) if int(m.group(2)) > 0]

    d["avg_i_sigma"] = search_number(r"Average I/sigma:\s+(-?[\d.]+)", ls)
    d["pct_strong"] = search_number(r'% over "strong" threshold:\s+([\d.]+)', ls)
    d["pct_lt_2sigma"] = search_number(r"% less than 2 sigma:\s+([\d.]+)", ls)
    d["pct_multi_frame"] = search_number(r"% which spanned more than 1 frame:\s+([\d.]+)", ls)
    d["spot_shape"] = search_number(r"Average spot-shape correlation:\s+([\d.]+)", ls)

    rms = re.search(r"RMS X,Y,Z positional errors:\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", ls)
    d["rms_xyz"] = tuple(float(x) for x in rms.groups()) if rms else None

    point_group = re.search(r'Point group "([^"]+)"', ls)
    d["point_group"] = point_group.group(1) if point_group else None

    frame_widths = re.findall(r"Frame width\s*\(deg\)\s*:\s+([\d.]+)", ls)
    d["frame_width"] = float(frame_widths[-1]) if frame_widths else None

    coverage = _parse_coverage_table(ls)
    d["coverage"] = coverage
    last = coverage[-1] if coverage else {}
    d["rsym"] = last.get("rsym")
    d["completeness"] = last.get("completeness")
    d["redundancy"] = last.get("redundancy")
    d["d_min"] = last.get("d_min")
    d["unique_observed"] = int(last["observed"]) if last.get("observed") is not None else None
    d["unique_theory"] = int(last["theory"]) if last.get("theory") is not None else None
    d["outer_i_sigma"] = last.get("shell_i_sigma")
    d["outer_r_shell"] = last.get("r_shell")

    if d["rsym"] is None:
        overall = _parse_stat_table(ls, "Overall")
        d["rsym"] = overall[0]["rsym"] if overall else None

    # Per-run ("Batch#") statistics, with detection of outlier runs
    batches = [b for b in _parse_stat_table(ls, "Batch#") if b["n"]]
    rsym_values = [b["rsym"] for b in batches if b["rsym"] is not None]
    d["median_run_rsym"] = statistics.median(rsym_values) if rsym_values else None
    for batch in batches:
        batch["outlier"] = bool(len(rsym_values) >= 3 and batch["rsym"] is not None
                                and batch["rsym"] > RUN_OUTLIER_FACTOR * d["median_run_rsym"])
    d["batches"] = batches

    cell_refl = re.findall(r"^\s+\d+\.\d+\(\d+\)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s*$",
                           ls, re.MULTILINE)
    if cell_refl:
        used, two_theta_min, two_theta_max = cell_refl[-1][2], cell_refl[-1][5], cell_refl[-1][6]
        d["cell_reflns_used"], d["cell_2theta_range"] = int(used), (float(two_theta_min), float(two_theta_max))
    else:
        d["cell_reflns_used"] = d["cell_2theta_range"] = None

    if d["spots_predicted"] and d["spots_written"] is not None:
        d["ratio_spots"] = 100.0 * d["spots_written"] / d["spots_predicted"]
    else:
        d["ratio_spots"] = None
    return d


# =============================================================================
# SAINT .p4p file
# =============================================================================

def extract_p4p_data(p4p_file_path):
    """Extract mosaicity, cell and crystal description from the .p4p file."""
    content = read_text(p4p_file_path)
    records = {}
    for line in content.splitlines():
        parts = line.split()
        if parts and parts[0] not in records and not parts[0].startswith("REF"):
            records[parts[0]] = parts[1:]

    def numbers(key):
        return [to_float(x) for x in records.get(key, [])]

    d = {}
    mosaic = numbers("MOSAIC")
    d["mosaicity"] = mosaic[0] if mosaic else None
    d["mosaicity_2"] = mosaic[1] if len(mosaic) > 1 else None

    cell, cell_sd = numbers("CELL"), numbers("CELLSD")
    d["cell"] = cell if len(cell) >= 7 and None not in cell[:7] else None
    d["cell_sd"] = cell_sd if len(cell_sd) >= 7 else None

    source = records.get("SOURCE", [])
    d["target"] = source[0].capitalize() if source else None
    d["wavelength"] = to_float(source[1]) if len(source) > 1 else None
    d["voltage"] = to_float(source[5]) if len(source) > 5 else None
    d["current"] = to_float(source[6]) if len(source) > 6 else None

    d["formula"] = " ".join(records.get("CHEM", [])) or None
    d["shape"] = " ".join(records.get("MORPH", [])) or None
    d["colour"] = " ".join(records.get("CCOLOR", [])) or None
    bravais = records.get("BRAVAIS", [])
    d["bravais"] = " ".join(bravais) if bravais else None
    sizes = sorted((s for s in numbers("CSIZE")[:3] if s is not None), reverse=True)
    d["crystal_size"] = sizes if len(sizes) == 3 else None

    file_id = records.get("FILEID", [])
    date = next((x for x in file_id if re.fullmatch(r"\d\d/\d\d/\d\d", x)), None)
    time = next((x for x in file_id if re.fullmatch(r"\d\d:\d\d:\d\d", x)), None)
    d["integration_date"] = f"{date} {time}" if date and time else date
    return d


# =============================================================================
# Report
# =============================================================================

def _line(label, value, width=34):
    return f"  {label:<{width}}: {value}"


def _section(title):
    return ["", f"--- {title} " + "-" * max(3, REPORT_WIDTH - len(title) - 5)]


def generate_full_report(xml_data=None, ls_data=None, p4p_data=None, source_files=None, warnings=None):
    """Build the text report. Any of the three data dictionaries may be None."""
    x, s, p = xml_data or {}, ls_data or {}, p4p_data or {}
    out = []

    out.append("=" * REPORT_WIDTH)
    out.append("SINGLE-CRYSTAL X-RAY DIFFRACTION - EXPERIMENTAL REPORT (Bruker APEX6 / SAINT)")
    out.append("=" * REPORT_WIDTH)
    out.append(_line("Sample ID", fmt(x.get("entry_id"))))
    if x.get("created"):
        out.append(_line("Sample created (APEX)", x["created"]))
    if p.get("integration_date"):
        out.append(_line("Integration date (SAINT)", p["integration_date"] + " (MM/DD/YY)"))
    out.append(_line("Report generated", datetime.datetime.now().strftime("%Y-%m-%d %H:%M")))
    for label, path in (source_files or {}).items():
        if path:
            out.append(_line(f"{label} file", os.path.basename(path)))

    # ---------------------------------------------------------------- quality
    out += _section("QUALITY SUMMARY")
    overall = x.get("shell_overall") or {}
    outer = x["shells"][-1] if x.get("shells") else {}
    rows = []  # (label, value text, rating, criterion text)

    if xml_data is not None:
        rows.append(("Rint (XPREP, after scaling)", fmt(x.get("rint"), "{:.4f}"), rate(x.get("rint"), "rint"),
                     criteria_text("rint")))
        rows.append(("Completeness (XPREP)", fmt(overall.get("completeness"), "{:.1f} %"),
                     rate(overall.get("completeness"), "completeness"), criteria_text("completeness") + " %"))
        rows.append(("Mean I/sigma (XPREP)", fmt(overall.get("i_sigma"), "{:.1f}"),
                     rate(overall.get("i_sigma"), "i_sigma_scaled"), criteria_text("i_sigma_scaled")))
        stl = x.get("sin_theta_over_lambda")
        if stl is None:
            resolution_rating = "❓ not available"
        elif stl >= MIN_SIN_THETA_OVER_LAMBDA:
            resolution_rating = "✅ Good"
        else:
            resolution_rating = "❌ Poor"
        rows.append(("Resolution d_min", fmt(x.get("d_min"), "{:.3f} Å"), resolution_rating,
                     f"sin(θmax)/λ ≥ {MIN_SIN_THETA_OVER_LAMBDA:g} Å⁻¹ (d ≤ {0.5 / MIN_SIN_THETA_OVER_LAMBDA:.3f} Å)"))
    if ls_data is not None:
        saint_group = f", {s['point_group']}" if s.get("point_group") else ""
        rows.append((f"Completeness (SAINT{saint_group})", fmt(s.get("completeness"), "{:.2f} %"),
                     rate(s.get("completeness"), "completeness"), criteria_text("completeness") + " %"))
        rows.append(("Average I/sigma (SAINT)", fmt(s.get("avg_i_sigma"), "{:.2f}"),
                     rate(s.get("avg_i_sigma"), "i_sigma_saint"), criteria_text("i_sigma_saint")))
        rows.append(("% reflections < 2 sigma (SAINT)", fmt(s.get("pct_lt_2sigma"), "{:.2f} %"),
                     rate(s.get("pct_lt_2sigma"), "pct_lt_2sigma"), criteria_text("pct_lt_2sigma") + " %"))
        rows.append(("Spot-shape correlation (SAINT)", fmt(s.get("spot_shape"), "{:.3f}"),
                     rate(s.get("spot_shape"), "spot_shape"), criteria_text("spot_shape")))
    if p4p_data is not None:
        rows.append(("Mosaicity (P4P)", fmt(p.get("mosaicity"), "{:.2f}°"), rate(p.get("mosaicity"), "mosaicity"),
                     criteria_text("mosaicity") + "°"))

    for label, value, rating, _criterion in rows:
        out.append(f"  {label:<32}: {value:<9} → {rating}")
    out.append("")
    out.append("  Criteria:")
    for label, _value, _rating, criterion in rows:
        out.append(f"    {label:<32}  {criterion}")
    out.append("    (values beyond the 'Fair' limit are rated Poor)")

    flagged = [b for b in s.get("batches", []) if b["outlier"]]
    notes = []
    if flagged:
        notes.append("Run(s) " + ", ".join(str(int(b["label"])) for b in flagged) +
                     f" have a raw Rsym above {RUN_OUTLIER_FACTOR:g} x the median of all runs:"
                     " inspect these frames (see per-run table).")
    unique_scaled, unique_saint = overall.get("unique"), s.get("unique_observed")
    if unique_scaled and unique_saint and unique_scaled > 1.5 * unique_saint:
        notes.append(f"The XPREP statistics count Friedel pairs as independent reflections ({unique_scaled} unique"
                     f" against {unique_saint} in point group {fmt(s.get('point_group'))} for SAINT):"
                     " the two completeness values are not directly comparable.")
    inner = x["shells"][0] if x.get("shells") else {}
    if inner.get("completeness") is not None and inner["completeness"] < 90.0:
        note = (f"The lowest-resolution shell ({inner['d_low']:.2f}-{inner['d_high']:.2f} Å) is only"
                f" {inner['completeness']:.1f} % complete")
        overloads = sum(count for label, count in s.get("excluded", []) if "dynamic range" in label.lower())
        if overloads:
            note += f"; SAINT discarded {overloads} spots exceeding the detector dynamic range (overloads)"
        notes.append(note + ".")
    if x.get("centrosymmetric") is False:
        notes.append("Non-centrosymmetric space group: keep Friedel pairs unmerged for the absolute structure.")
    for note in list(warnings or []) + notes:
        out += textwrap.wrap(note, REPORT_WIDTH, initial_indent="  NOTE: ", subsequent_indent="        ")

    # ---------------------------------------------------------------- crystal
    formula = x.get("formula") or p.get("formula")
    colour, shape = x.get("colour") or p.get("colour"), x.get("shape") or p.get("shape")
    size = x.get("crystal_size") or p.get("crystal_size")
    out += _section("Chemical and crystal data")
    out.append(_line("Empirical formula", fmt(formula)))
    out.append(_line("Formula weight", fmt(x.get("formula_weight"), "{:.2f} g/mol")))
    out.append(_line("Crystallisation solvent", fmt(x.get("solvent"))))
    out.append(_line("Crystal colour / habit", f"{fmt(colour)} / {fmt(shape)}"))
    out.append(_line("Crystal size (max x mid x min)",
                     "{:.3f} x {:.3f} x {:.3f} mm".format(*size) if size else NOT_AVAILABLE))

    # ------------------------------------------------------------------- cell
    out += _section("Unit cell and symmetry")
    out.append(_line("Crystal system", fmt(x.get("crystal_system") or p.get("bravais"))))
    space_group = fmt(x.get("space_group"))
    if x.get("space_group_number") is not None:
        space_group += f" (No. {x['space_group_number']})"
    if x.get("centrosymmetric") is not None:
        space_group += ", centrosymmetric" if x["centrosymmetric"] else ", non-centrosymmetric"
    out.append(_line("Space group", space_group))
    out.append(_line("Hall symbol / Laue group", f"{fmt(x.get('hall_symbol'))} / {fmt(x.get('laue_group'))}"))

    names = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma", "volume")
    if x.get("cell_length_a") is not None:
        cell = [x.get(f"cell_{n}") for n in names]
        esd = [x.get(f"cell_{n}_esd") for n in names]
    elif p.get("cell"):
        cell, esd = p["cell"][:7], (p.get("cell_sd") or [None] * 7)[:7]
    else:
        cell, esd = [None] * 7, [None] * 7
    text = [with_esd(value, sd, 2 if i == 6 else (3 if i > 2 else 4)) for i, (value, sd) in enumerate(zip(cell, esd))]
    out.append(_line("a, b, c (Å)", f"{text[0]}, {text[1]}, {text[2]}"))
    out.append(_line("α, β, γ (°)", f"{text[3]}, {text[4]}, {text[5]}"))
    out.append(_line("Volume (Å³)", text[6]))
    out.append(_line("Z", fmt(x.get("z"), "{:g}")))
    out.append(_line("Calculated density", fmt(x.get("density"), "{:.3f} g/cm³")))
    used = x.get("cell_reflns_used") if x.get("cell_reflns_used") is not None else s.get("cell_reflns_used")
    theta_range = ""
    if x.get("cell_theta_min") is not None and x.get("cell_theta_max") is not None:
        theta_range = f" (θ = {x['cell_theta_min']:.2f} to {x['cell_theta_max']:.2f}°)"
    out.append(_line("Reflections used for cell", fmt(used) + theta_range))

    # -------------------------------------------------------- data collection
    out += _section("Data collection")
    target = x.get("target") or p.get("target")
    wavelength = x.get("wavelength") or p.get("wavelength")
    voltage = x.get("voltage") if x.get("voltage") is not None else p.get("voltage")
    current = x.get("current") if x.get("current") is not None else p.get("current")
    radiation = f"{target} Kα" if target else NOT_AVAILABLE
    if wavelength:
        radiation += f" (λ = {wavelength:.5f} Å)"
    out.append(_line("Radiation", radiation))
    generator = f"{fmt(voltage, '{:g} kV')}, {fmt(current, '{:g} mA')}"
    if voltage is not None and current is not None:
        generator += f" ({voltage * current:g} W)"
    out.append(_line("Generator settings", generator))
    out.append(_line("Temperature", fmt(x.get("temperature"), "{:.1f} K")))
    out.append(_line("Measurement method", fmt(x.get("method"))))
    out.append(_line("Detector distance", fmt(x.get("detector_distance"), "{:.1f} mm")))
    out.append(_line("Detector resolution", fmt(x.get("detector_resolution"), "{:.4f} pixels/mm")))

    runs = x.get("runs") or []
    if runs:
        images = [r["images"] for r in runs if r["images"] is not None]
        widths = sorted({r["width"] for r in runs if r["width"] is not None})
        times = sorted({r["time"] for r in runs if r["time"] is not None})
        n_phi = sum(1 for r in runs if str(r["axis"]).lower().startswith("phi"))
        n_omega = sum(1 for r in runs if str(r["axis"]).lower().startswith("omega"))
        out.append(_line("Number of runs", f"{len(runs)} ({n_omega} ω scans, {n_phi} φ scans)"))
        out.append(_line("Total number of frames", fmt(sum(images) if images else None)))
        out.append(_line("Frame width", " / ".join(f"{w:g}" for w in widths) + "°" if widths else NOT_AVAILABLE))
        out.append(_line("Exposure time per frame", " / ".join(f"{t:g}" for t in times) + " s" if times else NOT_AVAILABLE))
    else:
        out.append(_line("Frame width", fmt(s.get("frame_width"), "{:g}°")))
    exposure = x.get("exposure_total_s")
    out.append(_line("Total exposure time", f"{exposure / 3600:.2f} h ({exposure:.0f} s)" if exposure else NOT_AVAILABLE))

    # ------------------------------------------------------------ reflections
    if xml_data is not None:
        out += _section("Reflections (XPREP, after scaling)")
        out.append(_line("Reflections collected", fmt(x.get("reflns_number"))))
        observed = fmt(x.get("reflns_gt"))
        if to_float(x.get("reflns_gt")) and to_float(x.get("reflns_number")):
            observed += f" ({100.0 * x['reflns_gt'] / x['reflns_number']:.1f} %)"
        out.append(_line("Reflections with I > 2σ(I)", observed))
        out.append(_line("Unique reflections", fmt(overall.get("unique"))))
        out.append(_line("Redundancy", fmt(overall.get("redundancy"), "{:.2f}")))
        out.append(_line("θ max", fmt(x.get("theta_max"), "{:.2f}°")))
        resolution = fmt(x.get("d_min"), "{:.3f} Å")
        if x.get("sin_theta_over_lambda"):
            resolution += f" (sin θ/λ = {x['sin_theta_over_lambda']:.3f} Å⁻¹)"
        out.append(_line("Resolution d_min", resolution))
        out.append(_line("Rint", fmt(x.get("rint"), "{:.4f}")))
        out.append(_line("Completeness", fmt(overall.get("completeness"), "{:.1f} %")))
        out.append(_line("Mean I/σ(I)", fmt(overall.get("i_sigma"), "{:.2f}")))
        if outer:
            out.append(_line("Outer shell",
                             f"{fmt(outer.get('d_low'), '{:.2f}')}-{fmt(outer.get('d_high'), '{:.2f}')} Å: "
                             f"completeness {fmt(outer.get('completeness'), '{:.1f} %')}, "
                             f"I/σ {fmt(outer.get('i_sigma'), '{:.1f}')}, "
                             f"Rmerge {fmt(outer.get('rmerge'), '{:.3f}')}"))

    # --------------------------------------------------------- absorption
    if xml_data is not None:
        out += _section("Scaling and absorption correction")
        out.append(_line("Program", fmt(x.get("sw_scaling"))))
        out.append(_line("Correction type", fmt(x.get("absorpt_type"))))
        if x.get("n_faces"):
            out.append(_line("Indexed crystal faces", str(x["n_faces"])))
        out.append(_line("T_min / T_max", f"{fmt(x.get('t_min'), '{:.4f}')} / {fmt(x.get('t_max'), '{:.4f}')}"))
        out.append(_line("T_min/T_max ratio", fmt(x.get("t_ratio"), "{:.3f}")))

    # ------------------------------------------------------------ integration
    if ls_data is not None or p4p_data is not None:
        out += _section("Integration (SAINT, unscaled data)")
    if ls_data is not None:
        out.append(_line("Point group used for statistics", fmt(s.get("point_group"))))
        out.append(_line("Spots predicted", fmt(s.get("spots_predicted"))))
        out.append(_line("Spots integrated", f"{fmt(s.get('spots_written'))} ({fmt(s.get('ratio_spots'), '{:.1f} %')} of predicted)"))
        for label, count in s.get("excluded", []):
            share = f" ({100.0 * count / s['spots_predicted']:.1f} %)" if s.get("spots_predicted") else ""
            out.append(f"      excluded - {label}: {count}{share}")
        out.append(_line("Rejected (poor spot shape)", fmt(s.get("rejected_shape"))))
        out.append(_line("Reflections written", fmt(s.get("spots_final"))))
        out.append(_line("Spots with topped pixels", fmt(s.get("topped_spots"))))
        out.append(_line("Average I/sigma", fmt(s.get("avg_i_sigma"), "{:.2f}")))
        out.append(_line('% over "strong" threshold', fmt(s.get("pct_strong"), "{:.1f} %")))
        out.append(_line("% less than 2 sigma", fmt(s.get("pct_lt_2sigma"), "{:.2f} %")))
        out.append(_line("% spanning more than 1 frame", fmt(s.get("pct_multi_frame"), "{:.1f} %")))
        out.append(_line("Average spot-shape correlation", fmt(s.get("spot_shape"), "{:.3f}")))
        if s.get("rms_xyz"):
            out.append(_line("RMS positional errors X, Y, Z", "{:.2f}, {:.2f}, {:.2f} pixel".format(*s["rms_xyz"])))
        out.append(_line("Resolution limit", fmt(s.get("d_min"), "{:.3f} Å")))
        unique = fmt(s.get("unique_observed"))
        if s.get("unique_theory") is not None:
            unique += f" of {s['unique_theory']} possible"
        out.append(_line("Unique reflections", unique))
        out.append(_line("Completeness", fmt(s.get("completeness"), "{:.2f} %")))
        out.append(_line("Redundancy", fmt(s.get("redundancy"), "{:.2f}")))
        out.append(_line("Rsym, raw (all runs)", fmt(s.get("rsym"), "{:.3f}")))
        out.append(_line("Rsym, raw (median of the runs)", fmt(s.get("median_run_rsym"), "{:.3f}")))
        out.append(_line("Outer shell I/sigma, Rshell",
                         f"{fmt(s.get('outer_i_sigma'), '{:.2f}')}, {fmt(s.get('outer_r_shell'), '{:.3f}')}"))
        out.append("  (Raw Rsym is computed before inter-run scaling and absorption correction;")
        out.append("   it is given for information only - Rint after scaling is the quality criterion.)")
    if p4p_data is not None:
        mosaic = fmt(p.get("mosaicity"), "{:.2f}°")
        if p.get("mosaicity_2") is not None:
            mosaic += f" / {p['mosaicity_2']:.2f}°"
        out.append(_line("Mosaicity (P4P MOSAIC record)", mosaic))

    # ------------------------------------------------------------ per run
    batches = s.get("batches") or []
    if batches:
        out += _section("Per-run statistics (SAINT, unscaled data)")
        out.append("   Run  Axis    Width  Time  Frames   #Refl  %<2s    <I/s>    Rsym")
        for index, batch in enumerate(batches):
            run = runs[index] if len(runs) == len(batches) else {}
            out.append("  {:>4}  {:<6} {:>6} {:>5} {:>7} {:>7} {:>5} {:>8} {:>7}{}".format(
                int(batch["label"]), fmt(run.get("axis"), "{}", "-"), fmt(run.get("width"), "{:g}", "-"),
                fmt(run.get("time"), "{:g}", "-"), fmt(run.get("images"), "{}", "-"), int(batch["n"]),
                fmt(batch["pct_lt_2sigma"], "{:.1f}"), fmt(batch["i_sigma"], "{:.2f}"), fmt(batch["rsym"], "{:.3f}"),
                "  <-- check" if batch["outlier"] else ""))
        out.append(f"  (width in °, time in s/frame; flagged: Rsym > {RUN_OUTLIER_FACTOR:g} x median = "
                   f"{fmt(s.get('median_run_rsym'), '{:.3f}')})")

    # ------------------------------------------------------------ shells
    if x.get("shells"):
        out += _section("Merging statistics by resolution shell (XPREP, after scaling)")
        out.append("    Resolution (Å)   Unique  Compl.(%)  Redund.  <I/s>   Rmerge")
        for shell in x["shells"] + ([x["shell_overall"]] if x.get("shell_overall") else []):
            label = "{:>6} - {:<5}".format(fmt(shell["d_low"], "{:.2f}"), fmt(shell["d_high"], "{:.2f}"))
            if shell is x.get("shell_overall"):
                out.append("  " + "-" * 62)
            out.append("  {:>16} {:>8} {:>10} {:>8} {:>6} {:>8}".format(
                label, fmt(shell["unique"]), fmt(shell["completeness"], "{:.1f}"), fmt(shell["redundancy"], "{:.2f}"),
                fmt(shell["i_sigma"], "{:.2f}"), fmt(shell["rmerge"], "{:.4f}")))

    # ------------------------------------------------------------ software
    out += _section("Software")
    out.append(_line("Data collection", fmt(x.get("sw_collection"))))
    out.append(_line("Cell refinement", fmt(x.get("sw_cell") or (s.get("saint_version") and "SAINT " + s["saint_version"]))))
    out.append(_line("Data reduction", fmt(x.get("sw_reduction") or (s.get("saint_version") and "SAINT " + s["saint_version"]))))
    out.append(_line("Scaling / absorption correction", fmt(x.get("sw_scaling"))))

    out.append("")
    out.append("=" * REPORT_WIDTH)
    out.append("End of report")
    out.append("=" * REPORT_WIDTH)
    return "\n".join(out) + "\n"


def build_report(xml_path=None, ls_path=None, p4p_path=None):
    """Read the available files and return the report text. Raises ValueError on unusable input."""
    if not (xml_path or ls_path or p4p_path):
        raise ValueError("Select at least one input file.")

    xml_data = ls_data = p4p_data = None
    warnings = []
    if xml_path:
        try:
            values, sample_info, undecoded = decode_xml_file(xml_path)
        except ET.ParseError as error:
            raise ValueError(f"'{os.path.basename(xml_path)}' is not a valid XML file ({error}).") from error
        if not values:
            raise ValueError(f"No APEX audit-trail data found in '{os.path.basename(xml_path)}'.")
        xml_data = extract_key_data(values, sample_info)
        if undecoded:
            warnings.append("XML values that could not be decoded were ignored: " + ", ".join(undecoded[:6])
                            + (" ..." if len(undecoded) > 6 else ""))
    else:
        warnings.append("No XML file: chemical, symmetry, scaling and absorption data are missing.")
    if ls_path:
        ls_data = extract_ls_data(ls_path)
        if ls_data["spots_predicted"] is None and not ls_data["coverage"]:
            raise ValueError(f"'{os.path.basename(ls_path)}' does not look like a SAINT ._ls listing.")
    else:
        warnings.append("No ._ls file: SAINT integration statistics are missing.")
    if p4p_path:
        p4p_data = extract_p4p_data(p4p_path)
    else:
        warnings.append("No .p4p file: mosaicity is missing.")

    files = {"XML": xml_path, "LS": ls_path, "P4P": p4p_path}
    return generate_full_report(xml_data, ls_data, p4p_data, files, warnings)


# =============================================================================
# Graphical interface
# =============================================================================

def run_gui():
    import tkinter as tk
    from tkinter import filedialog, messagebox, scrolledtext

    root = tk.Tk()
    root.title("APEX6 / SAINT experimental report generator")

    paths = {"xml": tk.StringVar(), "ls": tk.StringVar(), "p4p": tk.StringVar()}
    fields = (
        ("xml", "APEX6 XML file:", [("XML files", "*.xml"), ("All files", "*.*")]),
        ("ls", "SAINT *_0m._ls file:", [("SAINT listing", "*._ls"), ("All files", "*.*")]),
        ("p4p", "SAINT *_0m.p4p file:", [("P4P files", "*.p4p"), ("All files", "*.*")]),
    )

    def browse(key, title, filetypes):
        current = next((v.get() for v in paths.values() if v.get()), "")
        path = filedialog.askopenfilename(title=title, filetypes=filetypes,
                                          initialdir=os.path.dirname(current) or None)
        if not path:
            return
        paths[key].set(path)
        # Pre-fill the companion SAINT file when it sits next to the selected one
        stem, companion = os.path.splitext(path)[0], {"ls": ("p4p", ".p4p"), "p4p": ("ls", "._ls")}.get(key)
        if companion and not paths[companion[0]].get() and os.path.isfile(stem + companion[1]):
            paths[companion[0]].set(stem + companion[1])

    for row, (key, label, filetypes) in enumerate(fields):
        tk.Label(root, text=label).grid(row=row, column=0, padx=10, pady=5, sticky="e")
        tk.Entry(root, textvariable=paths[key], width=70).grid(row=row, column=1, padx=10, pady=5, sticky="we")
        tk.Button(root, text="Browse...",
                  command=lambda k=key, t=label, f=filetypes: browse(k, t, f)).grid(row=row, column=2, padx=10, pady=5)

    result_text = scrolledtext.ScrolledText(root, width=100, height=32, wrap=tk.NONE, font=("Courier New", 9))
    result_text.grid(row=4, column=0, columnspan=3, padx=10, pady=10, sticky="nsew")
    root.grid_rowconfigure(4, weight=1)
    root.grid_columnconfigure(1, weight=1)

    def process_files():
        try:
            report = build_report(paths["xml"].get() or None, paths["ls"].get() or None, paths["p4p"].get() or None)
        except Exception as error:
            messagebox.showerror("Error", f"The report could not be generated:\n{error}")
            return

        result_text.delete("1.0", tk.END)
        result_text.insert(tk.END, report)

        reference = paths["xml"].get() or paths["ls"].get() or paths["p4p"].get()
        output_path = filedialog.asksaveasfilename(
            defaultextension=".txt", filetypes=[("Text files", "*.txt"), ("All files", "*.*")],
            initialdir=os.path.dirname(reference) or None, initialfile="sample.txt")
        if output_path:
            with open(output_path, "w", encoding="utf-8") as handle:
                handle.write(report)
            messagebox.showinfo("Success", f"Report saved to '{output_path}'.")

    buttons = tk.Frame(root)
    buttons.grid(row=3, column=0, columnspan=3, pady=10)
    tk.Button(buttons, text="Generate report", command=process_files, bg="#4CAF50", fg="white", width=18).pack(side=tk.LEFT, padx=10)
    tk.Button(buttons, text="Quit", command=root.destroy, bg="#f44336", fg="white", width=10).pack(side=tk.LEFT, padx=10)

    root.mainloop()


def main():
    parser = argparse.ArgumentParser(description="Generate an experimental report from Bruker APEX6 / SAINT files. "
                                                 "Without arguments the graphical interface is started.")
    parser.add_argument("--xml", help="APEX6 sample XML file")
    parser.add_argument("--ls", help="SAINT *_0m._ls listing")
    parser.add_argument("--p4p", help="SAINT *_0m.p4p file")
    parser.add_argument("-o", "--output", default="sample.txt", help="output text file (default: sample.txt)")
    args = parser.parse_args()

    if not (args.xml or args.ls or args.p4p):
        run_gui()
        return 0
    try:
        report = build_report(args.xml, args.ls, args.p4p)
    except (ValueError, OSError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write(report)
    print(f"Report saved to '{args.output}'.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
