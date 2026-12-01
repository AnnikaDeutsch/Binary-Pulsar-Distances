"""Reading the ATNF pulsar catalogue: live via psrqpy, saved snapshots, or text exports."""

import os

import numpy as np
import pandas as pd
from astropy.coordinates import Angle, SkyCoord
import astropy.units as u

# Column positions (after whitespace-splitting one line) in ATNF psrcat's
# "long with errors" printout: each parameter is followed by its
# uncertainty and a reference code, e.g. "RAJ RAJ_ERR RAJ_REF".
_FIELD_INDEX = {
    "jname": 1,
    "raj": 3,
    "raj_err": 4,
    "decj": 6,
    "decj_err": 7,
    "pmra": 9,
    "pmra_err": 10,
    "pmra_ref": 11,
    "pmdec": 12,
    "pmdec_err": 13,
    "pmdec_ref": 14,
    "posepoch": 15,
    "dm": 17,
    "dm_err": 18,
    "binary_type": 20,
}


def _parse_value(raw):
    """Parse an ATNF numeric field, treating '*' (unmeasured) and '0'
    (ATNF's convention for an unmeasured uncertainty) as missing."""
    return np.nan if raw in ("*", "0") else float(raw)


def read_atnf_long_with_errors(path):
    """Parse an ATNF psrcat "long with errors" export into a DataFrame.

    Each pulsar becomes one row with columns: jname, raj_deg, raj_err_arcsec,
    decj_deg, decj_err_arcsec, pmra_masyr, pmra_err_masyr, pmdec_masyr,
    pmdec_err_masyr, pmra_ref, pmdec_ref, posepoch_mjd, dm, dm_err,
    binary_type, gl_deg, gb_deg.

    ``pmra_ref``/``pmdec_ref`` are ATNF's reference codes for where each
    proper motion came from (``'*'`` if ATNF gives none). They matter
    because some ATNF proper motions are optical measurements of the
    companion, not of the pulsar -- see
    :func:`Binary_Pulsar_Distances.eliminating.confirm_proper_motion`.

    RAJ_ERR is given by ATNF in seconds of time (since RAJ's sexagesimal
    unit is hours:minutes:seconds of time); it's converted here to arcsec
    (via 15 * cos(dec)) so it's directly comparable to DECJ_ERR, which ATNF
    already gives in arcsec.

    Args:
        path (str): Path to the ATNF "long with errors" text export.

    Returns:
        pandas.DataFrame: One row per pulsar.
    """
    rows = []
    with open(path) as f:
        for line in f:
            fields = line.split()
            if not fields:
                continue

            raj_angle = Angle(fields[_FIELD_INDEX["raj"]] + " hours")
            decj_angle = Angle(fields[_FIELD_INDEX["decj"]] + " degrees")

            raj_err_time_s = _parse_value(fields[_FIELD_INDEX["raj_err"]])
            raj_err_arcsec = (
                raj_err_time_s * 15.0 * np.cos(decj_angle.radian)
                if not np.isnan(raj_err_time_s)
                else np.nan
            )

            rows.append(
                {
                    "jname": fields[_FIELD_INDEX["jname"]],
                    "raj_deg": raj_angle.degree,
                    "raj_err_arcsec": raj_err_arcsec,
                    "decj_deg": decj_angle.degree,
                    "decj_err_arcsec": _parse_value(fields[_FIELD_INDEX["decj_err"]]),
                    "pmra_masyr": _parse_value(fields[_FIELD_INDEX["pmra"]]),
                    "pmra_err_masyr": _parse_value(fields[_FIELD_INDEX["pmra_err"]]),
                    "pmdec_masyr": _parse_value(fields[_FIELD_INDEX["pmdec"]]),
                    "pmdec_err_masyr": _parse_value(fields[_FIELD_INDEX["pmdec_err"]]),
                    "pmra_ref": fields[_FIELD_INDEX["pmra_ref"]],
                    "pmdec_ref": fields[_FIELD_INDEX["pmdec_ref"]],
                    "posepoch_mjd": _parse_value(fields[_FIELD_INDEX["posepoch"]]),
                    "dm": _parse_value(fields[_FIELD_INDEX["dm"]]),
                    "dm_err": _parse_value(fields[_FIELD_INDEX["dm_err"]]),
                    "binary_type": fields[_FIELD_INDEX["binary_type"]],
                }
            )

    return _add_galactic(pd.DataFrame(rows))


def _add_galactic(df):
    galactic = SkyCoord(
        ra=df["raj_deg"].to_numpy() * u.deg,
        dec=df["decj_deg"].to_numpy() * u.deg,
        frame="icrs",
    ).galactic
    df["gl_deg"] = galactic.l.degree
    df["gb_deg"] = galactic.b.degree
    return df


# ATNF parameters fetched by fetch_atnf_catalogue(). Beyond what the
# "long with errors" export gives, this includes orbital parameters, the
# companion type and ATNF's association field (e.g. "GC" for globular
# clusters), which the export lacks.
ATNF_PSRQPY_PARAMS = [
    "JNAME", "BNAME", "RAJ", "DECJ", "RAJD", "DECJD", "PMRA", "PMDEC",
    "POSEPOCH", "PEPOCH", "DM", "BINARY", "PB", "A1", "ECC", "BINCOMP",
    "ASSOC", "TYPE",
]

# Columns of an ATNF snapshot written by fetch_atnf_catalogue(), in order.
# The first 17 match read_atnf_long_with_errors()'s output exactly.
SNAPSHOT_COLUMNS = [
    "jname", "raj_deg", "raj_err_arcsec", "decj_deg", "decj_err_arcsec",
    "pmra_masyr", "pmra_err_masyr", "pmdec_masyr", "pmdec_err_masyr",
    "pmra_ref", "pmdec_ref", "posepoch_mjd", "dm", "dm_err", "binary_type",
    "gl_deg", "gb_deg",
    "bname", "pos_ref", "pb_d", "pb_err_d", "a1_lts", "a1_err_lts", "ecc",
    "ecc_err", "bincomp", "assoc", "psr_type", "atnf_version",
]


def _psrqpy_to_schema(table, version):
    """Converts a psrqpy table (as a DataFrame) to the pipeline's column schema.

    psrqpy reads errors from the catalogue in units of the last quoted
    digit, so a position given only to the arcminute gets an arcminute-sized
    error, and a very precise one keeps its tiny error. (The text export
    instead rounded some such errors to a bare ``0``.) An error that is
    still exactly 0 is treated as unknown (NaN).
    """
    def col(name):
        return table[name] if name in table.columns else pd.Series(np.nan, index=table.index)

    def nonzero(series):
        series = pd.to_numeric(series, errors="coerce")
        return series.where(series != 0)

    decj_deg = pd.to_numeric(col("DECJD"), errors="coerce")
    df = pd.DataFrame(
        {
            "jname": col("JNAME"),
            "raj_deg": pd.to_numeric(col("RAJD"), errors="coerce"),
            # RAJ_ERR is in seconds of time; convert to arcsec on the sky.
            "raj_err_arcsec": nonzero(col("RAJ_ERR")) * 15.0 * np.cos(np.radians(decj_deg)),
            "decj_deg": decj_deg,
            "decj_err_arcsec": nonzero(col("DECJ_ERR")),
            "pmra_masyr": pd.to_numeric(col("PMRA"), errors="coerce"),
            "pmra_err_masyr": nonzero(col("PMRA_ERR")),
            "pmdec_masyr": pd.to_numeric(col("PMDEC"), errors="coerce"),
            "pmdec_err_masyr": nonzero(col("PMDEC_ERR")),
            "pmra_ref": col("PMRA_REF").fillna("*"),
            "pmdec_ref": col("PMDEC_REF").fillna("*"),
            # psrcat's convention: with no POSEPOCH, the position is at PEPOCH.
            "posepoch_mjd": pd.to_numeric(col("POSEPOCH"), errors="coerce").fillna(
                pd.to_numeric(col("PEPOCH"), errors="coerce")
            ),
            "dm": pd.to_numeric(col("DM"), errors="coerce"),
            "dm_err": nonzero(col("DM_ERR")),
            "binary_type": col("BINARY").fillna("*"),
        }
    )
    df = _add_galactic(df)
    df["bname"] = col("BNAME")
    df["pos_ref"] = col("RAJ_REF")
    df["pb_d"] = pd.to_numeric(col("PB"), errors="coerce")
    df["pb_err_d"] = nonzero(col("PB_ERR"))
    df["a1_lts"] = pd.to_numeric(col("A1"), errors="coerce")
    df["a1_err_lts"] = nonzero(col("A1_ERR"))
    df["ecc"] = pd.to_numeric(col("ECC"), errors="coerce")
    df["ecc_err"] = nonzero(col("ECC_ERR"))
    df["bincomp"] = col("BINCOMP")
    df["assoc"] = col("ASSOC")
    df["psr_type"] = col("TYPE")
    df["atnf_version"] = version
    return df[SNAPSHOT_COLUMNS].reset_index(drop=True)


def atnf_snapshot_path(version, directory="."):
    """Standard file name for a saved ATNF snapshot, e.g. ``atnf_snapshot_v2.8.1.csv``."""
    return os.path.join(directory, f"atnf_snapshot_v{version}.csv")


def fetch_atnf_catalogue(snapshot_path=None, snapshot_dir=None, version="latest", checkupdate=True):
    """Fetches the ATNF catalogue via ``psrqpy`` and optionally saves a snapshot.

    ``psrqpy`` downloads ATNF's own full-database file (the same data behind
    the ATNF web page) and caches it locally. With ``checkupdate=True`` it
    re-downloads whenever ATNF has published a newer version, so this always
    returns the current catalogue. Saving a snapshot of what a run used
    keeps that run reproducible, since the live catalogue keeps changing,
    and lets environments without ``psrqpy`` (e.g. the ``pygedm`` env) read
    it with :func:`read_atnf_snapshot`.

    ``psrqpy`` is an optional dependency, imported only here.

    Args:
        snapshot_path (str, optional): Where to save the snapshot CSV.
        snapshot_dir (str, optional): Directory to save the snapshot in,
            under :func:`atnf_snapshot_path`'s standard name (which records
            the ATNF version). Ignored if ``snapshot_path`` is given.
        version (str, optional): ATNF catalogue version, e.g. ``"2.8.1"``,
            or ``"latest"``.
        checkupdate (bool, optional): Whether to check ATNF for a newer
            version than psrqpy's cached copy (only for ``"latest"``).

    Returns:
        pandas.DataFrame: One row per pulsar, with the same first 17 columns
            as :func:`read_atnf_long_with_errors` plus the extra columns in
            ``SNAPSHOT_COLUMNS`` (orbital parameters, companion type,
            association, ATNF version).
    """
    import psrqpy

    query = psrqpy.QueryATNF(
        params=ATNF_PSRQPY_PARAMS,
        include_errs=True,
        include_refs=True,
        version=version,
        checkupdate=checkupdate and version == "latest",
    )
    df = _psrqpy_to_schema(query.table.to_pandas(), query.get_version)

    if snapshot_path is None and snapshot_dir is not None:
        snapshot_path = atnf_snapshot_path(query.get_version, snapshot_dir)
    if snapshot_path is not None:
        df.to_csv(snapshot_path, index=False)
    return df


def read_atnf_snapshot(path):
    """Reads an ATNF snapshot saved by :func:`fetch_atnf_catalogue`.

    Needs no ``psrqpy``, so it works in any environment.

    Args:
        path (str): Path to the snapshot CSV.

    Returns:
        pandas.DataFrame: The snapshot, with ``SNAPSHOT_COLUMNS``.
    """
    text_columns = ["jname", "pmra_ref", "pmdec_ref", "binary_type", "bname", "pos_ref",
                    "bincomp", "assoc", "psr_type", "atnf_version"]
    return pd.read_csv(path, dtype={c: "string" for c in text_columns}).astype(
        {c: object for c in text_columns}
    )


def read_atnf(path):
    """Reads ATNF data from either a saved snapshot or a "long with errors" export.

    Tells them apart by the first line: a snapshot is a CSV whose header
    starts with ``jname,``.

    Args:
        path (str): Path to an ATNF snapshot (:func:`fetch_atnf_catalogue`)
            or text export (:func:`read_atnf_long_with_errors`).

    Returns:
        pandas.DataFrame: One row per pulsar.
    """
    with open(path) as f:
        first_line = f.readline()
    if first_line.startswith("jname,"):
        return read_atnf_snapshot(path)
    return read_atnf_long_with_errors(path)
