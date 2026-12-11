"""
Per-entry summary for 3DBioNotes (BWS).

Reads what VRS produces for one EMDB entry and writes a small JSON with:
  - the input data (declared resolution, sampling),
  - local resolution statistics per method (from the <Method>.atom.pdb / <Method>.atom.cif files),
  - the local resolution consensus (same rule as original EMV; needs at least 2 methods),
  - the per-residue JSON files available for the viewer tracks.

Nothing is recomputed: it only reads files produced by the validation.

Which data exist depends on how the entry was launched (EMDBlauncher.py --level=...):
  - 0 or 0,1: no atomic model, no per-residue data -> no summary.
  - 0,A: DeepRes (level 0, only for resolutions in 2-13 A), MapQ and DAQ. MonoRes/BlocRes are level 1
    and FSC-Q needs half maps, so there is a single local resolution method and no consensus.
  - 0,1,A: DeepRes, MonoRes, BlocRes, FSC-Q, MapQ and DAQ.
  - User uploads (web): the BWS conversion is only done for EMDB entries -> no summary.

Usage:
  - During the validation: validationLevels.py calls write_summary(<project dir>, levels=...) after the
    BWS conversion; the file is registered in intermediateData.json and stored with the entry.
  - Offline, over stored entries (write the output outside the storage):
        python3 -m bws_interpo.summary /path/to/EMD-41510 [...] --output-dir /tmp/summaries
"""
import argparse
import datetime
import json
import logging
import os
import re
import statistics
import sys
from pathlib import Path

from .bws import read_atoms

logger = logging.getLogger(__name__)

SUMMARY_VERSION = 2

# The consensus is the EMV rule over several methods; with a single method it is not a consensus
MIN_CONSENSUS_METHODS = 2

# Local resolution methods used for the consensus: section in intermediateData.json -> Scipion protocol
LOCAL_RESOLUTION_METHODS = {
    "deepRes": "XmippProtDeepRes",
    "monoRes": "XmippProtMonoRes",
    "blocRes": "BsoftProtBlocres",
}

# Per-residue JSON files for the viewer tracks: track -> Scipion protocol
TRACK_PROTOCOLS = {
    **LOCAL_RESOLUTION_METHODS,
    "FSCQ": "XmippProtValFit",
}

TRACK_JSON_RE = re.compile(r"^(?P<protocol>[A-Za-z0-9]+)_(?P<emdb>EMD-\d+)_(?P<pdb>[A-Za-z0-9]+)\.json$")

# MapQ and DAQ are exported with the EMV naming: emd_<n>_pdb_<pdb>_emv_<mapq|daq>.json
EMV_JSON_RE = re.compile(r"^emd_(?P<emdb>\d+)_pdb_(?P<pdb>[A-Za-z0-9]+)_emv_(?P<track>mapq|daq)\.json$")
EMV_TRACKS = {"mapq": "MapQ", "daq": "DAQ"}


def find_intermediate_data(entry_dir):
    """
    intermediateData.json: in the entry root once stored (storeIntermediateData copies it there),
    in validationReport/ while the validation is running.
    """
    for path in (Path(entry_dir) / "intermediateData.json",
                 Path(entry_dir) / "validationReport" / "intermediateData.json"):
        if path.exists():
            return path
    return None


def read_intermediate_params(entry_dir, section):
    """Returns {param name: value} of one section of intermediateData.json ({} if missing)."""
    path = find_intermediate_data(entry_dir)
    if path is None:
        return {}
    with open(path) as f:
        data = json.load(f)
    params = data.get(section, {}).get("params", [])
    return {p.get("name"): p.get("value") for p in params if isinstance(p, dict)}


def find_atom_file(entry_dir, protocol):
    """<protocol>.atom.pdb, or <protocol>.atom.cif for models that do not fit the PDB format"""
    for ext in ("pdb", "cif"):
        path = Path(entry_dir) / f"{protocol}.atom.{ext}"
        if path.exists():
            return path
    return None


def read_atom_values(atom_path):
    """
    Values per atom of a <Method>.atom.pdb / .atom.cif written by xmipp_pdb_label_from_volume
    (ATOM records, occupancy column), read as in bws.save_for_bws.
    """
    return [atom.value for atom in read_atoms(atom_path)]


def describe(values):
    """Median and quartiles (same as numpy.percentile with linear interpolation)."""
    if len(values) == 1:
        q25 = median = q75 = values[0]
    else:
        q25, median, q75 = statistics.quantiles(values, n=4, method="inclusive")
    return {"median": round(median, 4), "q25": round(q25, 4), "q75": round(q75, 4)}


def method_stats(atom_pdb_path, nyquist):
    """
    Statistics of one method over the atoms of the model.
    Discards non-positive values (outside the mask) and values below Nyquist.
    """
    values = read_atom_values(atom_pdb_path)
    limit = nyquist if nyquist else 0
    valid = [v for v in values if v > 0 and v >= limit]
    if not valid:
        return None
    stats = describe(valid)
    stats.update(n_atoms=len(values), n_discarded=len(values) - len(valid))
    return stats


def consensus(methods):
    """
    EMV rule: median of the method medians, minimum q25 and maximum q75.
    With two methods the median is the mean of both. None with fewer than MIN_CONSENSUS_METHODS
    (e.g. level 0,A entries, where only DeepRes is available).
    """
    if len(methods) < MIN_CONSENSUS_METHODS:
        return None
    return {
        "median": round(statistics.median(m["median"] for m in methods.values()), 4),
        "q25": min(m["q25"] for m in methods.values()),
        "q75": max(m["q75"] for m in methods.values()),
        "methods": sorted(methods),
    }


def track_date(track_path):
    """Date written by VRS in the per-residue JSON (entry.date); file date if missing."""
    try:
        with open(track_path) as f:
            date = json.load(f).get("entry", {}).get("date")
        if date:
            return date
    except (OSError, ValueError, AttributeError):
        pass
    return datetime.date.fromtimestamp(os.path.getmtime(track_path)).isoformat()


def find_tracks(entry_dir):
    """Per-residue JSON files in the entry folder: {track: file name}, plus the EMDB and PDB ids."""
    protocol_to_track = {protocol: track for track, protocol in TRACK_PROTOCOLS.items()}
    tracks, emdb, pdb = {}, None, None
    for path in sorted(Path(entry_dir).glob("*.json")):
        match = TRACK_JSON_RE.match(path.name)
        if match and match["protocol"] in protocol_to_track:
            tracks[protocol_to_track[match["protocol"]]] = path.name
            emdb, pdb = match["emdb"], match["pdb"].lower()
            continue
        match = EMV_JSON_RE.match(path.name)
        if match:
            tracks[EMV_TRACKS[match["track"]]] = path.name
            emdb, pdb = emdb or "EMD-%s" % match["emdb"], pdb or match["pdb"].lower()
    return tracks, emdb, pdb


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def build_summary(entry_dir, levels=None):
    """
    Summary of one entry, or None if it has no per-residue data (no model / no level A).
    levels: validation levels ('0,A', '0,1,A'...) if known (written as is in the summary).
    """
    entry_dir = Path(entry_dir)
    if not entry_dir.is_dir():
        raise FileNotFoundError(entry_dir)
    tracks, emdb, pdb = find_tracks(entry_dir)
    if not tracks:
        return None

    input_data = read_intermediate_params(entry_dir, "inputData")
    sampling = to_float(input_data.get("sampling rate"))
    nyquist = 2 * sampling if sampling else None

    methods = {}
    for method, protocol in LOCAL_RESOLUTION_METHODS.items():
        atom_file = find_atom_file(entry_dir, protocol)
        if atom_file is None:
            continue
        stats = method_stats(atom_file, nyquist)
        if stats:
            methods[method] = stats
        else:
            logger.warning("%s: no valid values in %s", entry_dir.name, atom_file.name)

    return {
        "summary_version": SUMMARY_VERSION,
        "source": "VRS",
        "emdb": emdb,
        "pdb": pdb,
        "levels": levels,
        "date": track_date(entry_dir / tracks[sorted(tracks)[0]]),
        "declared_resolution": to_float(input_data.get("resolution")),
        "sampling": sampling,
        "nyquist": nyquist,
        "local_resolution": methods,
        "consensus": consensus(methods),
        "tracks": tracks,
    }


def summary_filename(summary):
    return f"{summary['emdb']}_{summary['pdb']}_bws_summary.json"


def write_summary(entry_dir, output_dir=None, levels=None):
    """
    Writes <EMD>_<pdb>_bws_summary.json in output_dir (default: the entry folder).
    Returns its path, or None if the entry has no per-residue data.
    """
    summary = build_summary(entry_dir, levels=levels)
    if summary is None:
        return None
    output_dir = Path(output_dir) if output_dir else Path(entry_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / summary_filename(summary)
    tmp_path = out_path.with_name(out_path.name + ".tmp")
    with open(tmp_path, "w") as f:
        json.dump(summary, f, indent=2)
    tmp_path.replace(out_path)
    return out_path


def main(argv=None):
    parser = argparse.ArgumentParser(description="Per-entry summary of VRS results for 3DBioNotes")
    parser.add_argument("entries", nargs="+", help="Entry folders (EMD-xxxxx)")
    parser.add_argument("--output-dir", required=True, help="Folder for the summaries (not inside the storage)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    written = skipped = failed = 0
    for entry in args.entries:
        try:
            out_path = write_summary(entry, output_dir)
        except Exception:
            logger.exception("%s: failed", entry)
            failed += 1
            continue
        if out_path is None:
            skipped += 1
            continue
        written += 1

    logger.info("%d summaries written, %d entries without per-residue data, %d failed", written, skipped, failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())