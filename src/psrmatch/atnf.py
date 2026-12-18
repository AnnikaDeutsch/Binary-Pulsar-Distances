"""Reading the ATNF pulsar catalogue: live via psrqpy, saved snapshots, or text exports."""

import io
import os
import tarfile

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
    :func:`psrmatch.eliminating.confirm_proper_motion`.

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
    "posepoch_ref", "astrometry_source",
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
    df["posepoch_ref"] = col("POSEPOCH_REF")
    df["astrometry_source"] = "psrqpy"
    return df[SNAPSHOT_COLUMNS].reset_index(drop=True)


# Obliquity used for pulsar-timing ecliptic coordinates (IERS2010). Timing
# codes and psrcat rotate by this angle directly, with no frame bias.
_OBLIQUITY_RAD = np.radians(84381.406 / 3600.0)


def parse_psrcat_db(text):
    """Parses ATNF's raw database file, keeping every line of each entry.

    Args:
        text (str): Contents of ``psrcat.db``.

    Returns:
        dict: JName -> list of ``(parameter, value, error, ref)`` in file
            order (``error`` in last-digit units, as a string, or ``None``).
    """
    entries, current = {}, []
    for line in text.splitlines():
        if line.startswith("#"):
            continue
        if line.startswith("@"):
            names = [f[1] for f in current if f[0] == "PSRJ"]
            if names:
                entries[names[-1]] = current
            current = []
            continue
        fields = line.split()
        if len(fields) < 2:
            continue
        error = ref = None
        if len(fields) > 2 and fields[2][0].isdigit():
            error, ref = fields[2], (fields[3] if len(fields) > 3 else None)
        elif len(fields) > 2:
            ref = fields[2]
        current.append((fields[0], fields[1], error, ref))
    return entries


def _last_digit_error(value, error):
    if error is None:
        return np.nan
    if "." in error:
        return float(error)
    mantissa, _, exponent = value.split(":")[-1].lower().replace("d", "e").partition("e")
    decimals = len(mantissa.partition(".")[2])
    result = float(error) * 10.0 ** (int(exponent or 0) - decimals)
    return result if result > 0 else np.nan


def _rotate_ecliptic(lon_deg, lat_deg):
    """RA, Dec (deg) and the local rotation (cos, sin) taking (E, N) ecliptic to equatorial."""
    lon, lat = np.radians(lon_deg), np.radians(lat_deg)
    ce, se = np.cos(_OBLIQUITY_RAD), np.sin(_OBLIQUITY_RAD)
    x, y, z = np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)
    ra, dec = np.arctan2(y * ce - z * se, x), np.arcsin(y * se + z * ce)
    c = (np.cos(lat) * ce - np.sin(lat) * np.sin(lon) * se) / np.cos(dec)
    s = -np.cos(lon) * se / np.cos(dec)
    return np.degrees(ra) % 360.0, np.degrees(dec), c, s


# Position references that are Gaia data releases, and the epoch (MJD) of their
# positions. ATNF doesn't always give a POSEPOCH for them, and the timing
# PEPOCH it then falls back on can be years off (J1036-4353: 6 yr, 74 mas).
GAIA_POSITION_EPOCHS = {
    "gaia18": 57205.875,  # DR2, J2015.5
    "gbv+21": 57388.5,  # EDR3, J2016.0
    "gvb+23": 57388.5,  # DR3, J2016.0
}


def _equatorial_to_ecliptic(raj, decj):
    coord = SkyCoord(raj, decj, unit=(u.hourangle, u.deg))
    ra, dec = coord.ra.rad, coord.dec.rad
    ce, se = np.cos(_OBLIQUITY_RAD), np.sin(_OBLIQUITY_RAD)
    x, y, z = np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)
    return np.degrees(np.arctan2(y * ce + z * se, x)) % 360.0, np.degrees(np.arcsin(z * ce - y * se))


def consistent_astrometry(entry):
    """Picks a position, its epoch and a proper motion that belong together.

    ATNF's database can list several positions for one pulsar (RA/Dec from
    one paper, ecliptic coordinates from another), each with its own
    POSEPOCH. psrqpy keeps the last POSEPOCH whatever position it keeps, so
    they can come from different papers (J0437-4715: 3700 days apart).
    ATNF's own psrcat drops the earlier position when it reads the later
    one, so this does the same, then takes that paper's POSEPOCH, and that
    paper's proper motion if it has one (otherwise RA/Dec proper motion if
    there is one).

    If the two coordinates of that later position come from different papers
    (J1024-0719: ELONG from one, ELAT from another, 190 mas off), the other
    position is used instead, when both of its coordinates share a paper. A
    position taken from a Gaia release with no POSEPOCH of its own gets that
    release's epoch (``GAIA_POSITION_EPOCHS``).

    Args:
        entry (list): One pulsar's lines from :func:`parse_psrcat_db`.

    Returns:
        dict or None: Snapshot columns to set, or ``None`` if the entry has
            no ambiguity (one equatorial position, at most one POSEPOCH, no
            ecliptic proper motion).
    """
    last = {f[0]: f for f in entry}
    has_eq, has_ecl = {"RAJ", "DECJ"} <= set(last), {"ELONG", "ELAT"} <= set(last)
    epochs = [f for f in entry if f[0] == "POSEPOCH"]
    has_ecl_pm = {"PMELONG", "PMELAT"} <= set(last)
    gaia_epoch = GAIA_POSITION_EPOCHS.get(last["RAJ"][3]) if has_eq else None
    if gaia_epoch and any(f[3] == last["RAJ"][3] for f in epochs):
        gaia_epoch = None
    if not (has_eq or has_ecl) or (
        not has_ecl and not has_ecl_pm and len(epochs) < 2 and gaia_epoch is None
    ):
        return None
    order = [f[0] for f in entry]
    if has_ecl and has_eq:
        def final(names):
            return max(len(order) - 1 - order[::-1].index(n) for n in names)
        use_ecl = final(("ELONG", "ELAT")) > final(("RAJ", "DECJ"))
        one_paper = {True: last["ELONG"][3] == last["ELAT"][3], False: last["RAJ"][3] == last["DECJ"][3]}
        if not one_paper[use_ecl] and one_paper[not use_ecl]:
            use_ecl = not use_ecl
    else:
        use_ecl = has_ecl

    a, b = (last["ELONG"], last["ELAT"]) if use_ecl else (last["RAJ"], last["DECJ"])
    refs = [x for x in (a[3], b[3]) if x is not None]
    out = {"pos_ref": a[3]}
    ea, eb = _last_digit_error(a[1], a[2]), _last_digit_error(b[1], b[2])
    if use_ecl:
        ra, dec, c, s = _rotate_ecliptic(float(a[1]), float(b[1]))
        ea, eb = ea * 3600.0 * np.cos(np.radians(float(b[1]))), eb * 3600.0
        ra_err, dec_err = np.hypot(c * ea, s * eb), np.hypot(s * ea, c * eb)
        out.update(raj_deg=ra, decj_deg=dec, raj_err_arcsec=ra_err, decj_err_arcsec=dec_err)

    matching = [f for f in epochs if f[3] in refs]
    if matching:
        # Prefer the epoch of the RA/longitude paper if the two differ.
        chosen = next((f for f in reversed(matching) if f[3] == a[3]), matching[-1])
        out.update(posepoch_mjd=float(chosen[1]), posepoch_ref=chosen[3])
        source = "same_paper"
    elif gaia_epoch and not use_ecl:
        out.update(posepoch_mjd=gaia_epoch, posepoch_ref=a[3])
        source = "gaia_position_epoch"
    else:
        chosen = epochs[-1] if epochs else last.get("PEPOCH")
        out.update(
            posepoch_mjd=float(chosen[1]) if chosen else np.nan, posepoch_ref=chosen[3] if chosen else None
        )
        source = "epoch_from_other_paper"

    eq_pm = (last["PMRA"], last["PMDEC"]) if {"PMRA", "PMDEC"} <= set(last) else None
    ecl_pm = (last["PMELONG"], last["PMELAT"]) if {"PMELONG", "PMELAT"} <= set(last) else None
    same = [pm for pm in (eq_pm, ecl_pm) if pm and pm[0][3] in refs and pm[1][3] in refs]
    pm = same[0] if same else (eq_pm or ecl_pm)
    if pm is not None:
        x, y = float(pm[0][1]), float(pm[1][1])
        ex, ey = (_last_digit_error(f[1], f[2]) for f in pm)
        if pm is ecl_pm:
            if has_ecl:
                lon, lat = float(last["ELONG"][1]), float(last["ELAT"][1])
            else:
                lon, lat = _equatorial_to_ecliptic(last["RAJ"][1], last["DECJ"][1])
            _, _, c, s = _rotate_ecliptic(lon, lat)
            x, y = c * x + s * y, -s * x + c * y
            ex, ey = np.hypot(c * ex, s * ey), np.hypot(s * ex, c * ey)
    if pm is not None:
        out.update(pmra_masyr=x, pmdec_masyr=y, pmra_err_masyr=ex, pmdec_err_masyr=ey,
                   pmra_ref=pm[0][3] or "*", pmdec_ref=pm[1][3] or "*")
        if not same:
            source += "+pm_from_other_paper"
    out["astrometry_source"] = source
    return out


def apply_consistent_astrometry(df, entries):
    """Replaces psrqpy's position, epoch and proper motion where they could be mismatched.

    Args:
        df (pandas.DataFrame): Snapshot-schema table.
        entries (dict): From :func:`parse_psrcat_db`.

    Returns:
        pandas.DataFrame: ``df`` with :func:`consistent_astrometry` applied.
            ``astrometry_source`` is ``psrqpy`` where nothing needed
            choosing, ``same_paper``, or says what came from another paper.
    """
    df = df.copy()
    position_changed = False
    for index, jname in df["jname"].items():
        values = consistent_astrometry(entries[jname]) if jname in entries else None
        if values:
            position_changed |= "raj_deg" in values
            for column, value in values.items():
                df.at[index, column] = value
    if position_changed:
        galactic = _add_galactic(df[["raj_deg", "decj_deg"]].copy())
        df["gl_deg"], df["gb_deg"] = galactic["gl_deg"], galactic["gb_deg"]
    return df


def _download_psrcat_db(version):
    """Text of ATNF's raw database; checked to be the version psrqpy returned."""
    import requests
    from psrqpy import config

    url = getattr(config, "ATNF_VERSION_TARBALL", None)
    url = config.ATNF_TARBALL if url is None else url.format(version)
    response = requests.get(url, timeout=120)
    response.raise_for_status()
    with tarfile.open(fileobj=io.BytesIO(response.content), mode="r:gz") as tar:
        member = next(m for m in tar.getmembers() if os.path.basename(m.name) == "psrcat.db")
        text = tar.extractfile(member).read().decode()
    found = text.split("\n", 1)[0].split()[-1]
    if found != str(version):
        raise ValueError(f"ATNF's raw database is version {found}, but psrqpy returned {version}")
    return text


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

    psrqpy can pair a position with another paper's epoch, so those values
    are taken from the raw database (:func:`apply_consistent_astrometry`).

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
    df = apply_consistent_astrometry(df, parse_psrcat_db(_download_psrcat_db(query.get_version)))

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
                    "bincomp", "assoc", "psr_type", "atnf_version",
                    "posepoch_ref", "astrometry_source"]
    df = pd.read_csv(path, dtype={c: "string" for c in text_columns})
    # Snapshots saved before 2026-12-02 lack the last two columns.
    return df.astype({c: object for c in text_columns if c in df.columns})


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
