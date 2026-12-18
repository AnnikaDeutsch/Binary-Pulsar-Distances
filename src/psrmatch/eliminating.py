import http.client
import os
import re
import threading
import time
import warnings
from concurrent.futures import Future, TimeoutError as FutureTimeoutError

import numpy as np
import pandas as pd
import requests
import astropy.units as u
from astropy.coordinates import SkyCoord
from dataclasses import dataclass, replace

from astropy.time import Time
from astroquery.gaia import Gaia

from .atnf import _add_galactic, read_atnf

# astroquery/the Gaia TAP+ client has no configurable request timeout, so a
# stalled server-side job or network black hole can hang a query forever.
# Each query runs in its own daemon thread, bounded by a wall-clock timeout;
# a hang is treated like any other transient failure (see psr_to_gaia). A
# stuck thread can't be killed, so it's abandoned. Threads aren't pooled:
# with a pool of 4, four hung queries filled it on 2026-12-02 and every later
# query timed out without being sent.
def _submit_query(function, *args):
    future = Future()

    def run():
        try:
            future.set_result(function(*args))
        except BaseException as exc:
            future.set_exception(exc)

    threading.Thread(target=run, daemon=True).start()
    return future


@dataclass(frozen=True)
class GaiaRelease:
    """What the pipeline needs to know about one Gaia data release.

    Attributes:
        name (str): Short name, used in output file names and the
            ``gaia_release`` column (e.g. ``"dr3"``).
        table (str): Gaia archive table to cone-search.
        epoch_jyear (float or None): Astrometric reference epoch (Julian
            year). Pulsar positions are propagated to this epoch before
            searching, so a wrong value shifts every search position by
            proper motion x epoch error. ``None`` means not yet confirmed.
        baseline_yr (float or None): Length of the release's astrometric
            observing window, in years (see :func:`add_orbital_pm_term`).
            ``None`` means not yet confirmed.
        all_source_table (str or None): Larger, less selective table to
            search in a second pass (see :func:`matching_pipeline`), if the
            release has one.
        flags_table (str or None): Table of per-source flags (binarity,
            which epoch data exist), see :func:`add_gaia_extras`.
        photometry_table (str or None): Table with photometry for sources in
            ``all_source_table``, which has no calibrated magnitudes.
    """

    name: str
    table: str
    epoch_jyear: float = None
    baseline_yr: float = None
    all_source_table: str = None
    flags_table: str = None
    photometry_table: str = None


# Only add or change a release's values from ESA's own documentation for
# that release, never from memory.
GAIA_RELEASES = {
    # Reference epoch J2016.0; astrometry spans 2014-07-25 to 2017-05-28.
    "dr3": GaiaRelease("dr3", "gaiadr3.gaia_source", epoch_jyear=2016.0, baseline_yr=2.84),
    # DR4 (release 2026-12-02). Reference epoch J2017.5 and time span
    # 2014-07-25 to 2020-01-20 (66 months) from ESA's DR4 content page,
    # https://www.cosmos.esa.int/web/gaia/dr4 (checked 2026-12-01). Table
    # names confirmed against the live archive's table list 2026-12-02.
    "dr4": GaiaRelease(
        "dr4",
        "gaiadr4.gaia_source",
        epoch_jyear=2017.5,
        baseline_yr=5.49,
        all_source_table="gaiadr4.all_source_astrometry",
        flags_table="gaiadr4.all_source_flags",
        photometry_table="gaiadr4.all_source_photometry",
    ),
}

DEFAULT_GAIA_RELEASE = "dr3"


def get_gaia_release(release=DEFAULT_GAIA_RELEASE):
    """Looks up a :class:`GaiaRelease`, refusing ones with unconfirmed values.

    Args:
        release (str or GaiaRelease): A key of ``GAIA_RELEASES`` (e.g.
            ``"dr3"``) or a :class:`GaiaRelease` instance.

    Returns:
        GaiaRelease: The release.

    Raises:
        ValueError: If the name is unknown, or the release's reference epoch
            or baseline hasn't been filled in yet.
    """
    if not isinstance(release, GaiaRelease):
        if release not in GAIA_RELEASES:
            raise ValueError(f"unknown Gaia release {release!r}; known: {sorted(GAIA_RELEASES)}")
        release = GAIA_RELEASES[release]
    missing = [field for field in ("epoch_jyear", "baseline_yr") if getattr(release, field) is None]
    if missing:
        raise ValueError(
            f"Gaia release {release.name!r} has no confirmed {', '.join(missing)} yet; "
            "fill them in GAIA_RELEASES from ESA's documentation for that release"
        )
    return release


def release_output_paths(release=DEFAULT_GAIA_RELEASE, prefix="full_crossmatch"):
    """Per-release file names for a full run, so releases can't overwrite each other.

    Args:
        release (str or GaiaRelease): See :func:`get_gaia_release`.
        prefix (str, optional): Path prefix (may include a directory).

    Returns:
        dict: ``"results"`` -> ``<prefix>_<release>_results.csv`` and
            ``"checkpoint"`` -> ``<prefix>_<release>_checkpoint.csv``, ready
            to pass as :func:`matching_pipeline`'s ``output_file`` and
            ``checkpoint_file``.
    """
    name = get_gaia_release(release).name
    return {
        "results": f"{prefix}_{name}_results.csv",
        "checkpoint": f"{prefix}_{name}_checkpoint.csv",
    }


class GaiaRateLimitError(RuntimeError):
    """The Gaia archive kept refusing queries for having too many queued jobs.

    Not specific to any one pulsar, so :func:`get_matches` lets it stop the
    run (progress is kept in the checkpoint) instead of marking pulsars as
    failed one after another.
    """


# The Gaia archive allows anonymous users 50 queued jobs and answers HTTP
# 429 beyond that. astroquery raises a bare requests HTTPError whose message
# starts "Error 429", with no status code attached.
_RATE_LIMIT_PATTERN = re.compile(r"\b429\b|too many requests|maximum number of jobs", re.IGNORECASE)


def _is_rate_limited(exc):
    return isinstance(exc, requests.exceptions.HTTPError) and bool(_RATE_LIMIT_PATTERN.search(str(exc)))


def filter_position_uncertainty(df, max_arcsec=1.0, keep_unknown=False):
    """Keep only pulsars with a confidently known position.

    Removes pulsars whose RA or Dec uncertainty is ``max_arcsec`` or more,
    since these can't be confidently matched against Gaia astrometry. One
    that is unmeasured (NaN) is removed too, unless ``keep_unknown``: the
    catalogue sometimes gives a good position without an error (e.g. PSR
    J0212+5321), so a missing error doesn't mean a poor position.

    Args:
        df (pandas.DataFrame): Pulsar table from :func:`read_atnf_long_with_errors`,
            with ``raj_err_arcsec`` and ``decj_err_arcsec`` columns.
        max_arcsec (float, optional): Maximum acceptable position uncertainty,
            in arcsec, on each axis.
        keep_unknown (bool, optional): Whether an unmeasured uncertainty
            passes. A measured one must still be below ``max_arcsec``.

    Returns:
        pandas.DataFrame: The rows that pass the cut.
    """
    mask = pd.Series(True, index=df.index)
    for column in ("raj_err_arcsec", "decj_err_arcsec"):
        passes = df[column] < max_arcsec
        if keep_unknown:
            passes |= df[column].isna()
        mask &= passes
    return df[mask].reset_index(drop=True)


def filter_binary(df):
    """Keep only pulsars known to be in a binary.

    Args:
        df (pandas.DataFrame): Pulsar table with a ``binary_type`` column,
            where ATNF marks isolated pulsars with ``'*'``.

    Returns:
        pandas.DataFrame: The rows that pass the cut.
    """
    return df[df["binary_type"] != "*"].reset_index(drop=True)


def filter_has_proper_motion(df):
    """Keep only pulsars with a measured proper motion.

    Both propagating a pulsar's position to the Gaia epoch and confirming a
    candidate by proper-motion agreement require a measured proper motion.
    Pulsars ATNF marks as unmeasured in PMRA or PMDEC can't be used by
    either step -- attempting to propagate a NaN proper motion produces a
    NaN sky position, which Gaia's archive deterministically rejects with
    an HTTP 500 (this was found by a real full-catalogue run crashing on
    exactly this case: PSR J0045-7319, which has no measured proper motion).

    Args:
        df (pandas.DataFrame): Pulsar table with ``pmra_masyr``/``pmdec_masyr`` columns.

    Returns:
        pandas.DataFrame: The rows that pass the cut.
    """
    mask = df["pmra_masyr"].notna() & df["pmdec_masyr"].notna()
    return df[mask].reset_index(drop=True)


def apply_pm_overrides(df, overrides_path=None):
    """Replaces ATNF proper motions with hand-compiled literature ones.

    Some ATNF proper motions are optical measurements of the companion, not
    of the pulsar (see ``OPTICAL_PM_REFERENCES``), which makes Gaia
    proper-motion agreement circular. ``independent_pm.csv`` (bundled)
    collects literature proper motions for those pulsars, each labelled
    with how it was measured: ``timing`` or ``VLBI`` (measurements of the
    pulsar, so independent of Gaia) or ``optical`` (another measurement of
    the companion, kept on record but not independent). Rows with no values
    are pulsars still lacking a literature PM and are ignored.

    Args:
        df (pandas.DataFrame): Pulsar table from :func:`read_atnf_long_with_errors`
            (or any table with the same ``jname`` and proper-motion columns,
            such as :func:`get_matches` output).
        overrides_path (str, optional): CSV with columns ``jname``,
            ``pmra_masyr``, ``pmra_err_masyr``, ``pmdec_masyr``,
            ``pmdec_err_masyr``, ``method``, ``ref``. Defaults to the bundled
            ``independent_pm.csv``.

    Returns:
        pandas.DataFrame: ``df`` with overridden proper motions, their
            ``pmra_ref``/``pmdec_ref`` set to the override's ``ref``, and a
            ``pm_method`` column (lower-case override method; NaN for rows
            that kept their ATNF proper motion).

    Raises:
        ValueError: If a row with proper-motion values has a missing or
            unrecognised ``method``.
    """
    if overrides_path is None:
        package_dir = os.path.dirname(os.path.abspath(__file__))
        overrides_path = os.path.join(package_dir, "data", "independent_pm.csv")
    pm_columns = ["pmra_masyr", "pmra_err_masyr", "pmdec_masyr", "pmdec_err_masyr"]
    overrides = pd.read_csv(overrides_path).dropna(subset=pm_columns + ["ref"]).set_index("jname")

    methods = overrides["method"].astype("string").str.strip().str.lower()
    bad = methods.isna() | ~methods.isin(PM_OVERRIDE_METHODS)
    if bad.any():
        raise ValueError(
            f"independent PM overrides need a method in {sorted(PM_OVERRIDE_METHODS)}; "
            f"check: {list(overrides.index[bad])}"
        )

    df = df.copy()
    if "pm_method" not in df.columns:
        df["pm_method"] = np.nan
    df["pm_method"] = df["pm_method"].astype(object)
    for jname, override in overrides.iterrows():
        mask = df["jname"] == jname
        for column in pm_columns:
            df.loc[mask, column] = override[column]
        df.loc[mask, ["pmra_ref", "pmdec_ref"]] = override["ref"]
        df.loc[mask, "pm_method"] = str(methods[jname])
    return df


def _load_globular_cluster_names(gc_names_path=None):
    if gc_names_path is None:
        package_dir = os.path.dirname(os.path.abspath(__file__))
        gc_names_path = os.path.join(package_dir, "data", "gc_pulsar_names.csv")
    with open(gc_names_path) as f:
        return {line.split()[0] for line in f if line.strip()}


_GC_ASSOC_PATTERN = r"\bGC\b"


def filter_in_globular(df, gc_names=None, use_assoc=True):
    """Remove pulsars known to live in a globular cluster.

    Globular clusters are crowded enough that a position/proper-motion
    cross-match against Gaia can't be trusted there.

    A pulsar is removed if its JName is in ``gc_names`` *or* (when the table
    has ATNF's ``assoc`` column, as snapshots from
    :func:`~psrmatch.atnf.fetch_atnf_catalogue` do) its
    association field says ``GC``. The static name list alone is
    incomplete: against ATNF v2.9.0 it missed 19 cluster pulsars (47 Tuc
    E/J/U/X, several in Terzan 5, M15 C, NGC 6752 A, ...), all of which
    ATNF's ``ASSOC`` flags as ``GC``.

    Args:
        df (pandas.DataFrame): Pulsar table with a ``jname`` column.
        gc_names (set, optional): Set of globular-cluster pulsar JNames to
            exclude. Defaults to the bundled ``gc_pulsar_names.csv``.
        use_assoc (bool, optional): Whether to also exclude pulsars whose
            ``assoc`` column mentions ``GC``.

    Returns:
        pandas.DataFrame: The rows that pass the cut.
    """
    if gc_names is None:
        gc_names = _load_globular_cluster_names()
    in_gc = df["jname"].isin(gc_names)
    if use_assoc and "assoc" in df.columns:
        in_gc = in_gc | df["assoc"].astype("string").str.contains(_GC_ASSOC_PATTERN, regex=True).fillna(False)
    return df[~in_gc.astype(bool)].reset_index(drop=True)


# Columns of known_optical_companions.csv that, when filled in, replace the
# catalogue's own values for that pulsar (or supply them, for a pulsar the
# catalogue doesn't have). raj/decj are sexagesimal strings and raj_err_s is
# in seconds of time, as pulsar papers quote them.
_KNOWN_COMPANION_NUMERIC = [
    "pmra_masyr", "pmra_err_masyr", "pmdec_masyr", "pmdec_err_masyr",
    "posepoch_mjd", "dm", "dm_err", "pb_d", "a1_lts", "ecc",
]


def load_known_companions(path=None):
    """Reads the must-query list of pulsars with known optical companions.

    Args:
        path (str, optional): CSV with a required ``name`` column (JName or
            BName) and optional columns that override or supply catalogue
            values: ``raj`` / ``decj`` (sexagesimal), ``raj_err_s`` (seconds
            of time), ``decj_err_arcsec``, ``pmra_masyr``, ``pmra_err_masyr``,
            ``pmdec_masyr``, ``pmdec_err_masyr``, ``posepoch_mjd``, ``dm``,
            ``dm_err``, ``pb_d``, ``a1_lts``, ``ecc``, ``binary_type``,
            ``pm_method`` (``timing``/``VLBI``/``optical``, required with a
            proper motion), ``companion_sep_arcsec`` (known distance of the
            real companion from the catalogue position, when that's too far
            for the normal search), ``ref``, ``gaia_dr3_source_id`` (the expected
            companion, for checking recovery) and ``notes``. Defaults to the
            bundled ``known_optical_companions.csv``.

    Returns:
        pandas.DataFrame: One row per pulsar, duplicates removed.
    """
    if path is None:
        package_dir = os.path.dirname(os.path.abspath(__file__))
        path = os.path.join(package_dir, "data", "known_optical_companions.csv")
    known = pd.read_csv(path, dtype={"gaia_dr3_source_id": "string", "raj": "string", "decj": "string"})
    known["name"] = known["name"].str.strip()
    return known.drop_duplicates(subset="name").reset_index(drop=True)


def add_known_companions(df, known=None, known_path=None):
    """Marks must-query pulsars, filling in or adding their parameters.

    Pulsars with an established optical companion must reach the Gaia query
    whatever the pre-query cuts say (poor catalogue position, no proper
    motion, catalogued as isolated, ...). This adds a ``forced_query``
    column, True for each pulsar on the list; :func:`matching_pipeline`
    unions those rows back in after the cuts. Values given in the list
    replace the catalogue's (e.g. a better literature position); a pulsar
    the catalogue doesn't have is appended, provided the list gives its
    position and position epoch.

    Args:
        df (pandas.DataFrame): Pulsar table (e.g. from
            :func:`~psrmatch.atnf.read_atnf`).
        known (pandas.DataFrame, optional): Output of
            :func:`load_known_companions`. Loaded from ``known_path`` (or
            the bundled list) if not given.
        known_path (str, optional): See :func:`load_known_companions`.

    Returns:
        pandas.DataFrame: ``df`` plus any appended pulsars, with added
            ``forced_query``, ``in_input_catalogue``,
            ``known_companion_ref``, ``expected_gaia_dr3_source_id`` and
            ``companion_sep_arcsec`` columns.

    Raises:
        ValueError: If a name matches more than one catalogue row, or a
            proper motion is given without a valid ``pm_method``.
    """
    if known is None:
        known = load_known_companions(known_path)
    df = df.copy()
    df["forced_query"] = False
    df["in_input_catalogue"] = True
    for column in ("known_companion_ref", "expected_gaia_dr3_source_id", "pm_method"):
        if column not in df.columns:
            df[column] = pd.Series(pd.NA, index=df.index, dtype=object)
        df[column] = df[column].astype(object)
    df["companion_sep_arcsec"] = np.nan

    new_rows = []
    for entry in known.itertuples(index=False):
        entry = entry._asdict()
        name = entry["name"]
        values = {c: entry[c] for c in _KNOWN_COMPANION_NUMERIC if c in entry and pd.notna(entry[c])}

        if pd.notna(entry.get("raj")) and pd.notna(entry.get("decj")):
            coord = SkyCoord(entry["raj"], entry["decj"], unit=(u.hourangle, u.deg), frame="icrs")
            values["raj_deg"] = coord.ra.deg
            values["decj_deg"] = coord.dec.deg
        if pd.notna(entry.get("raj_err_s")) and "decj_deg" in values:
            values["raj_err_arcsec"] = entry["raj_err_s"] * 15.0 * np.cos(np.radians(values["decj_deg"]))
        if pd.notna(entry.get("decj_err_arcsec")):
            values["decj_err_arcsec"] = entry["decj_err_arcsec"]
        if pd.notna(entry.get("binary_type")):
            values["binary_type"] = entry["binary_type"]
        if pd.notna(entry.get("pmra_masyr")) or pd.notna(entry.get("pmdec_masyr")):
            method = str(entry.get("pm_method", "")).strip().lower()
            if method not in PM_OVERRIDE_METHODS:
                raise ValueError(
                    f"{name}: a proper motion in the known-companions list needs pm_method "
                    f"in {sorted(PM_OVERRIDE_METHODS)}"
                )
            values["pm_method"] = method
            values["pmra_ref"] = values["pmdec_ref"] = entry.get("ref")
        if pd.notna(entry.get("companion_sep_arcsec")):
            values["companion_sep_arcsec"] = float(entry["companion_sep_arcsec"])
        values["known_companion_ref"] = entry.get("ref")
        values["expected_gaia_dr3_source_id"] = entry.get("gaia_dr3_source_id")

        mask = df["jname"] == name
        if "bname" in df.columns:
            mask = mask | (df["bname"] == name)
        if mask.sum() > 1:
            raise ValueError(f"{name} matches more than one catalogue row: {list(df.loc[mask, 'jname'])}")
        if mask.any():
            for column, value in values.items():
                if column not in df.columns:
                    df[column] = pd.Series(pd.NA, index=df.index, dtype=object)
                df.loc[mask, column] = value
            df.loc[mask, "forced_query"] = True
            continue

        if not {"raj_deg", "decj_deg", "posepoch_mjd"} <= set(values):
            warnings.warn(
                f"{name} is on the known-companions list but not in the input catalogue, and the "
                "list doesn't give its position (raj, decj) and posepoch_mjd; it can't be queried"
            )
            continue
        row = {"jname": name, "forced_query": True, "in_input_catalogue": False, **values}
        new_rows.append(row)

    if new_rows:
        added = _add_galactic(pd.DataFrame(new_rows))
        df = pd.concat([df, added], ignore_index=True)
    df["forced_query"] = df["forced_query"].astype(bool)
    df["in_input_catalogue"] = df["in_input_catalogue"].astype(bool)
    return df


def gaia_login(credentials_file="~/.gaia_credentials", max_retries=5, backoff_base_seconds=5.0):
    """Logs in to the Gaia archive, for its higher queue limits.

    The archive's queue for anonymous users fills up when it's busy (HTTP
    429), so log in before a large run. Being logged in on the archive's web
    page doesn't count; this logs in this Python session.

    Args:
        credentials_file (str, optional): File with the user name on the
            first line and the password on the second. Keep it outside the
            repository and private (``chmod 600``).
        max_retries (int, optional): Attempts if the connection drops.
        backoff_base_seconds (float, optional): Wait before the first retry
            (doubles each time).

    Raises:
        FileNotFoundError: If the file doesn't exist.
        PermissionError: If other users of this computer can read the file.
    """
    path = os.path.expanduser(credentials_file)
    if os.stat(path).st_mode & 0o077:
        raise PermissionError(f"{path} is readable by other users; run: chmod 600 {path}")
    for attempt in range(max_retries):
        try:
            Gaia.login(credentials_file=path)
            return
        except _TRANSIENT_ERRORS:
            # A dropped connection; wrong credentials aren't retried here.
            if attempt == max_retries - 1:
                raise
            time.sleep(backoff_base_seconds * 2**attempt)


def _lower_source_id(table):
    # The archive's capitalization of this one column has varied.
    return table.rename(columns={c: "source_id" for c in table.columns if c.lower() == "source_id"})


# A dropped connection reaches us as a plain http.client/socket error, not a
# requests one, because astroquery doesn't use requests for queries.
_TRANSIENT_ERRORS = (
    requests.exceptions.RequestException, FutureTimeoutError, http.client.HTTPException, ConnectionError, TimeoutError,
)


def _lists_to_text(table):
    """Turns array-valued cells (DR4's all-source table has some) into text.

    Arrays can't be compared for duplicates or saved to CSV cleanly.
    """
    for column in table.columns[table.dtypes == object]:
        table[column] = [
            " ".join(map(str, v)) if isinstance(v, (list, tuple, np.ndarray)) else v for v in table[column]
        ]
    return table


def _run_cone_search(coord, radius_arcsec, table_name=None):
    # Synchronous: these queries are tiny, and asynchronous jobs that time
    # out stay in the archive's queue and use up its job limit.
    job = Gaia.cone_search(
        coordinate=coord, radius=u.Quantity(radius_arcsec, u.arcsec), table_name=table_name
    )
    return _lower_source_id(_lists_to_text(job.get_results().to_pandas()))


def _run_adql(query, max_retries=5, backoff_base_seconds=5.0, query_timeout_seconds=120.0):
    for attempt in range(max_retries):
        try:
            job = _submit_query(lambda: Gaia.launch_job(query).get_results().to_pandas())
            return _lower_source_id(job.result(timeout=query_timeout_seconds))
        except _TRANSIENT_ERRORS:
            if attempt == max_retries - 1:
                raise
            time.sleep(backoff_base_seconds * 2**attempt)


def _check_ref_epoch(gaia_matches, release):
    """Warns if the archive's reference epoch isn't the one positions were propagated to."""
    if "ref_epoch" in gaia_matches.columns:
        # Sources with only a position (no proper motion) carry their own
        # epoch in DR4's all-source table, so they aren't part of the check.
        rows = gaia_matches[gaia_matches["pmra"].notna()] if "pmra" in gaia_matches.columns else gaia_matches
        found = pd.to_numeric(rows["ref_epoch"], errors="coerce").dropna().unique()
        if len(found) and not np.allclose(found.astype(float), release.epoch_jyear):
            warnings.warn(
                f"{release.table} has ref_epoch {sorted(found)}, but GAIA_RELEASES says "
                f"{release.epoch_jyear}; search positions were propagated to the wrong epoch"
            )
    return gaia_matches


# astroquery's cone search converts the position to FK5 but sends it as ICRS,
# moving the search centre by about 0.02-0.03 arcsec (seen in 0.4.11). Search
# slightly wider, then cut on our own separation, so it doesn't matter.
_CONE_PADDING_ARCSEC = 0.1


def _add_offsets(gaia_matches, coord, radius_arcsec=None):
    """Adds each Gaia source's offset from the pulsar, in arcsec.

    Computed from the source's own position rather than taken from the cone
    search's ``dist``, which is measured from the shifted search centre (see
    ``_CONE_PADDING_ARCSEC``). Sources beyond ``radius_arcsec`` are dropped.
    """
    if {"ra", "dec"} <= set(gaia_matches.columns) and len(gaia_matches) > 0:
        sources = SkyCoord(ra=gaia_matches["ra"].to_numpy() * u.deg, dec=gaia_matches["dec"].to_numpy() * u.deg)
        gaia_matches["offset_arcsec"] = coord.separation(sources).arcsec
        if radius_arcsec is not None:
            gaia_matches = gaia_matches[gaia_matches["offset_arcsec"] <= radius_arcsec]
            gaia_matches = gaia_matches.sort_values("offset_arcsec").reset_index(drop=True)
    else:
        gaia_matches["offset_arcsec"] = np.nan
    return gaia_matches


def psr_to_gaia(
    jname,
    raj_deg,
    decj_deg,
    pmra_masyr,
    pmdec_masyr,
    posepoch_mjd,
    radius_arcsec=1.0,
    max_retries=5,
    backoff_base_seconds=5.0,
    query_timeout_seconds=120.0,
    gaia_release=DEFAULT_GAIA_RELEASE,
    rate_limit_wait_seconds=300.0,
    max_rate_limit_waits=12,
):
    """Cone-searches Gaia for a possible companion to one pulsar.

    Propagates the pulsar's position from its ATNF timing epoch to the Gaia
    release's reference epoch using its proper motion, then searches that
    release's table for sources within ``radius_arcsec`` of the propagated
    position.

    Transient failures (network errors, an HTTP error from the Gaia archive,
    or the query hanging past ``query_timeout_seconds``) are retried with
    exponential backoff, since a large batch of queries is likely to hit at
    least one such failure.

    An HTTP 429 (too many queued jobs) is handled separately: it says the
    archive is busy, not that this pulsar's query is bad, so it waits
    ``rate_limit_wait_seconds`` (the queue took several minutes to drain
    when this was seen on 2026-11-13) without using up ``max_retries``.

    Args:
        jname (str): Name of the pulsar being checked for matches.
        raj_deg (float): Right ascension at ``posepoch_mjd``, in degrees.
        decj_deg (float): Declination at ``posepoch_mjd``, in degrees.
        pmra_masyr (float): Proper motion in RA, in mas/yr.
        pmdec_masyr (float): Proper motion in Dec, in mas/yr.
        posepoch_mjd (float): Epoch of ``raj_deg``/``decj_deg``, in MJD.
        radius_arcsec (float, optional): Radius of the Gaia cone search, in arcsec.
        max_retries (int, optional): Number of attempts before giving up.
        backoff_base_seconds (float, optional): Base delay for exponential
            backoff between retries (doubles each attempt).
        query_timeout_seconds (float, optional): Maximum time to wait for one
            attempt before treating it as failed and retrying. Needed because
            astroquery's Gaia client has no built-in request timeout, so a
            stalled server-side job would otherwise hang forever.
        gaia_release (str or GaiaRelease, optional): Which Gaia release to
            search (see ``GAIA_RELEASES``). Defaults to DR3.
        rate_limit_wait_seconds (float, optional): How long to wait after an
            HTTP 429 before trying again.
        max_rate_limit_waits (int, optional): How many 429s in a row to wait
            out before giving up with :class:`GaiaRateLimitError`.

    Returns:
        pandas.DataFrame: Gaia sources found in the search (may be empty),
            with an added ``offset_arcsec`` column (separation from the
            propagated pulsar position).

    Raises:
        requests.exceptions.RequestException: If every retry attempt fails.
        concurrent.futures.TimeoutError: If every retry attempt times out.
        GaiaRateLimitError: If the archive is still rate-limiting after
            ``max_rate_limit_waits`` waits.
    """
    release = get_gaia_release(gaia_release)
    gaia_epoch = release.epoch_jyear
    p_epoch = Time(posepoch_mjd, format="mjd").jyear
    year_diff = (gaia_epoch - p_epoch) * u.yr

    pmra_degyr = (pmra_masyr * u.mas / u.yr).to(u.deg / u.yr)
    pmdec_degyr = (pmdec_masyr * u.mas / u.yr).to(u.deg / u.yr)

    # Catalogue pmra includes the cos(dec) factor, so divide it out to get
    # the change in the RA coordinate.
    new_ra = raj_deg * u.deg + pmra_degyr * year_diff / np.cos(np.radians(decj_deg))
    new_dec = decj_deg * u.deg + pmdec_degyr * year_diff

    Gaia.ROW_LIMIT = 2000
    coord = SkyCoord(ra=new_ra, dec=new_dec, frame="icrs")

    attempt = 0
    rate_limit_waits = 0
    while True:
        try:
            future = _submit_query(
                _run_cone_search, coord, radius_arcsec + _CONE_PADDING_ARCSEC, release.table
            )
            gaia_matches = _check_ref_epoch(future.result(timeout=query_timeout_seconds), release)
            return _add_offsets(gaia_matches, coord, radius_arcsec)
        except _TRANSIENT_ERRORS as exc:
            if _is_rate_limited(exc):
                rate_limit_waits += 1
                if rate_limit_waits > max_rate_limit_waits:
                    raise GaiaRateLimitError(
                        f"Gaia archive still rate-limiting after {max_rate_limit_waits} waits "
                        f"of {rate_limit_wait_seconds:.0f}s (last: {exc})"
                    ) from exc
                print(
                    f"Gaia archive rate-limited the query for {jname} (too many queued jobs, "
                    f"wait {rate_limit_waits}/{max_rate_limit_waits}); waiting "
                    f"{rate_limit_wait_seconds:.0f}s"
                )
                time.sleep(rate_limit_wait_seconds)
                continue
            if attempt == max_retries - 1:
                raise
            reason = "timed out" if isinstance(exc, FutureTimeoutError) else "failed"
            wait_seconds = backoff_base_seconds * (2**attempt)
            print(
                f"Gaia query for {jname} {reason} (attempt {attempt + 1}/{max_retries}); "
                f"retrying in {wait_seconds:.0f}s"
            )
            time.sleep(wait_seconds)
            attempt += 1


def _check_checkpoint_release(checkpoint_file, release_name):
    """Refuses to resume a checkpoint made against a different Gaia release.

    The release is recorded in a ``<checkpoint_file>.release`` sidecar. A
    checkpoint that has progress but no sidecar predates this check, so its
    release can't be verified; write the sidecar by hand (one line, e.g.
    ``dr3``) to resume it.
    """
    sidecar = f"{checkpoint_file}.release"
    has_progress = os.path.exists(checkpoint_file) or os.path.exists(f"{checkpoint_file}.done")
    if os.path.exists(sidecar):
        with open(sidecar) as f:
            recorded = f.read().strip()
        if recorded != release_name:
            raise ValueError(
                f"checkpoint {checkpoint_file} is for Gaia {recorded}, not {release_name}; "
                "use a different checkpoint_file (see release_output_paths())"
            )
    elif has_progress:
        raise ValueError(
            f"checkpoint {checkpoint_file} has progress but no {sidecar} saying which Gaia "
            "release it was made against; if you know, write that release's name (e.g. 'dr3') "
            "into it to resume"
        )
    else:
        with open(sidecar, "w") as f:
            f.write(release_name + "\n")


def _check_output_release(output_file, release_name):
    """Refuses to overwrite a results file from a different Gaia release."""
    if not os.path.exists(output_file):
        return
    try:
        existing = pd.read_csv(output_file, usecols=["gaia_release"])["gaia_release"].dropna().unique()
    except (ValueError, pd.errors.EmptyDataError):
        existing = []
    if len(existing) == 0 or set(existing) != {release_name}:
        found = ", ".join(map(str, existing)) or "an unknown release"
        raise ValueError(
            f"{output_file} already holds results from {found}; refusing to overwrite it with "
            f"{release_name} results. Use a different output_file (see release_output_paths())"
        )


def get_matches(
    df,
    radius_arcsec=1.0,
    max_retries=5,
    backoff_base_seconds=5.0,
    query_timeout_seconds=120.0,
    checkpoint_file=None,
    gaia_release=DEFAULT_GAIA_RELEASE,
    rate_limit_wait_seconds=300.0,
    max_rate_limit_waits=12,
    no_pm_assumed_masyr=30.0,
    expand_radii_arcsec=(3.0, 10.0, 30.0),
    expand_column="forced_query",
    known_sep_margin_arcsec=1.0,
):
    """Cross-matches each pulsar in ``df`` against a Gaia release.

    **Position-only mode.** A pulsar with no measured proper motion can't be
    propagated to the Gaia epoch, so it's searched at its catalogue
    position, with the radius widened by ``no_pm_assumed_masyr`` times the
    time between its position epoch and the Gaia epoch (to allow for the
    unknown motion). Its matches get ``position_only=True``; there's no
    pulsar proper motion to confirm them with.

    **Expanding search radius.** For pulsars whose ``expand_column`` is True
    (by default the must-query list, see :func:`add_known_companions`), a
    search that finds nothing is repeated at each larger radius in
    ``expand_radii_arcsec`` until something is found. It stops at the first
    radius with any source, so a chance source close in can hide the real
    companion further out; check ``offset_arcsec`` against the literature.
    Every match row records its ``search_radius_arcsec`` and
    ``offset_arcsec``, and each pulsar's closest source gives its
    ``nearest_offset_arcsec``, so far-off matches are visible rather than
    silent.

    If the archive keeps rate-limiting (:class:`GaiaRateLimitError`), the
    run stops rather than marking every remaining pulsar as failed; with a
    ``checkpoint_file`` it can be resumed later.

    A pulsar whose query still fails after exhausting retries (e.g. because
    of some data problem specific to that pulsar, or a server-side hang) is
    skipped, not fatal to the whole run -- it's recorded in
    ``<checkpoint_file>.failed`` for later review, and matching continues
    with the remaining pulsars.

    Args:
        df (pandas.DataFrame): Pulsar table from :func:`read_atnf_long_with_errors`
            (optionally filtered by :func:`filter_position_uncertainty`,
            :func:`filter_binary`, :func:`filter_has_proper_motion`,
            :func:`filter_in_globular`).
        radius_arcsec (float, optional): Radius of the Gaia cone search, in arcsec.
        max_retries (int, optional): See :func:`psr_to_gaia`.
        backoff_base_seconds (float, optional): See :func:`psr_to_gaia`.
        query_timeout_seconds (float, optional): See :func:`psr_to_gaia`.
        checkpoint_file (str, optional): Path to a CSV to incrementally save
            progress to after each pulsar. If it already exists (from a
            previous run), pulsars already recorded there (successful or
            permanently failed) are skipped rather than re-queried, so an
            interrupted run can be resumed by calling this again with the
            same path. The Gaia release is recorded alongside it, and
            resuming against a different release is refused.
        gaia_release (str or GaiaRelease, optional): See :func:`psr_to_gaia`.
        rate_limit_wait_seconds (float, optional): See :func:`psr_to_gaia`.
        max_rate_limit_waits (int, optional): See :func:`psr_to_gaia`.
        no_pm_assumed_masyr (float, optional): Proper motion assumed when
            widening the search radius for a pulsar with none measured, in
            mas/yr (30 mas/yr is ~140 km/s at 1 kpc).
        expand_radii_arcsec (sequence of float, optional): Larger radii to
            try, in order, when a search finds nothing. Empty to disable.
        expand_column (str, optional): Boolean column of ``df`` choosing
            which pulsars get the expanding search. Pulsars are skipped if
            ``df`` has no such column.
        known_sep_margin_arcsec (float, optional): A pulsar with a
            ``companion_sep_arcsec`` is searched once, out to that plus this
            margin, instead of expanding. Its matches within the margin of
            that separation get ``at_known_separation=True``.

    Returns:
        pandas.DataFrame: One row per (pulsar, Gaia candidate) pair, with all
            of the pulsar's own columns carried through alongside Gaia's,
            plus ``gaia_release``, ``position_only``,
            ``search_radius_arcsec``, ``offset_arcsec`` and
            ``nearest_offset_arcsec`` columns. Empty if no pulsar had any
            candidates.

    Raises:
        GaiaRateLimitError: See above.
        ValueError: If ``checkpoint_file`` belongs to another Gaia release.
    """
    release = get_gaia_release(gaia_release)
    done_log = f"{checkpoint_file}.done" if checkpoint_file else None
    failed_log = f"{checkpoint_file}.failed" if checkpoint_file else None
    processed = set()
    frames = []

    if checkpoint_file is not None:
        _check_checkpoint_release(checkpoint_file, release.name)
        if os.path.exists(done_log):
            with open(done_log) as f:
                processed = {line.strip() for line in f if line.strip()}
        if os.path.exists(checkpoint_file):
            existing = pd.read_csv(checkpoint_file)
            if len(existing) > 0:
                frames.append(existing)

    for row in df.itertuples(index=False):
        pulsar_attrs = row._asdict()
        jname = pulsar_attrs["jname"]
        if jname in processed:
            continue

        pmra, pmdec = pulsar_attrs["pmra_masyr"], pulsar_attrs["pmdec_masyr"]
        posepoch_mjd = pulsar_attrs["posepoch_mjd"]
        position_only = pd.isna(pmra) or pd.isna(pmdec)
        radius = radius_arcsec
        if position_only:
            # Search at the catalogue position (zero motion), widened by the
            # distance an assumed proper motion could carry it to the Gaia
            # epoch. With no position epoch either, allow 30 years.
            if pd.isna(posepoch_mjd):
                gap_yr = 30.0
                posepoch_mjd = Time(release.epoch_jyear, format="jyear").mjd
            else:
                gap_yr = abs(release.epoch_jyear - Time(posepoch_mjd, format="mjd").jyear)
            pmra = pmdec = 0.0
            radius = radius_arcsec + no_pm_assumed_masyr * gap_yr / 1000.0
        radii = [radius]
        if bool(pulsar_attrs.get(expand_column, False)) and expand_radii_arcsec:
            radii += [r for r in expand_radii_arcsec if r > radius]
        known_sep = pulsar_attrs.get("companion_sep_arcsec", np.nan)
        if pd.notna(known_sep):
            # Reach the known companion in one search: expanding could stop
            # early at an unrelated star closer in.
            radii = [max(radius, known_sep + known_sep_margin_arcsec)]

        try:
            for radius in radii:
                gaia_matches = psr_to_gaia(
                    jname,
                    pulsar_attrs["raj_deg"],
                    pulsar_attrs["decj_deg"],
                    pmra,
                    pmdec,
                    posepoch_mjd,
                    radius_arcsec=radius,
                    max_retries=max_retries,
                    backoff_base_seconds=backoff_base_seconds,
                    query_timeout_seconds=query_timeout_seconds,
                    gaia_release=release,
                    rate_limit_wait_seconds=rate_limit_wait_seconds,
                    max_rate_limit_waits=max_rate_limit_waits,
                )
                if len(gaia_matches) > 0:
                    break
        except _TRANSIENT_ERRORS as exc:
            print(f"Giving up on {jname} after {max_retries} attempts ({exc}); skipping")
            processed.add(jname)
            if checkpoint_file is not None:
                with open(done_log, "a") as f:
                    f.write(jname + "\n")
                with open(failed_log, "a") as f:
                    f.write(jname + "\n")
            continue

        if len(gaia_matches) > 0:
            for key, value in pulsar_attrs.items():
                gaia_matches[key] = value
            gaia_matches["gaia_release"] = release.name
            gaia_matches["position_only"] = position_only
            gaia_matches["search_radius_arcsec"] = radius
            if pd.notna(known_sep):
                gaia_matches["at_known_separation"] = (
                    (gaia_matches["offset_arcsec"] - known_sep).abs() <= known_sep_margin_arcsec
                )
            if "offset_arcsec" not in gaia_matches.columns:
                gaia_matches["offset_arcsec"] = np.nan
            gaia_matches["nearest_offset_arcsec"] = gaia_matches["offset_arcsec"].min()
            frames.append(gaia_matches)

        processed.add(jname)
        if checkpoint_file is not None:
            combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
            combined.to_csv(checkpoint_file, index=False)
            with open(done_log, "a") as f:
                f.write(jname + "\n")

    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True).drop_duplicates()


def combine_passes(main_matches, all_source_matches):
    """Merges matches from a release's main table with those from its all-source table.

    A source found in both keeps its main-table values (that table holds the
    preferred astrometry), plus any columns only the all-source table has.

    Args:
        main_matches (pandas.DataFrame): :func:`get_matches` on the main table.
        all_source_matches (pandas.DataFrame): :func:`get_matches` on the
            release's ``all_source_table``.

    Returns:
        pandas.DataFrame: Every candidate from either table, with boolean
            ``found_in_gaia_source``, ``found_in_all_source`` and
            ``all_source_only`` (found only in the all-source table, so it
            isn't in the cleaner sample: check it carefully) columns, and
            ``nearest_offset_arcsec`` recomputed over both.
    """
    keys = ["jname", "source_id"]
    main, extra = main_matches.copy(), all_source_matches.copy()
    if len(main) == 0 and len(extra) == 0:
        return main
    if len(main) == 0:
        main = pd.DataFrame(columns=keys)
    if len(extra) == 0:
        extra = pd.DataFrame(columns=keys)

    main_keys = set(map(tuple, main[keys].to_numpy(dtype=object)))
    extra_keys = set(map(tuple, extra[keys].to_numpy(dtype=object)))
    new = extra[[key not in main_keys for key in map(tuple, extra[keys].to_numpy(dtype=object))]].copy()
    shared_index = [key in extra_keys for key in map(tuple, main[keys].to_numpy(dtype=object))]

    main["found_in_gaia_source"] = True
    main["found_in_all_source"] = shared_index
    new["found_in_gaia_source"] = False
    new["found_in_all_source"] = True
    if len(main) == 0:
        combined = new
    else:
        only_extra = [c for c in extra.columns if c not in main.columns]
        if only_extra:
            main = main.merge(extra[keys + only_extra].drop_duplicates(keys), on=keys, how="left")
        combined = main if len(new) == 0 else pd.concat([main, new], ignore_index=True)
    combined = combined.reset_index(drop=True)
    combined["all_source_only"] = ~combined["found_in_gaia_source"].astype(bool)
    if "offset_arcsec" in combined.columns:
        combined["nearest_offset_arcsec"] = combined.groupby("jname")["offset_arcsec"].transform("min")
    return combined


_EXTRA_FLAG_COLUMNS = (
    "in_gaia_source", "non_single_star", "has_epoch_astrometry", "has_epoch_photometry", "has_epoch_rv",
)
_EXTRA_PHOTOMETRY_COLUMNS = ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp")


def add_gaia_extras(matches_df, gaia_release=DEFAULT_GAIA_RELEASE, chunk_size=200):
    """Looks up flags and photometry that a release keeps in separate tables.

    In DR4, ``non_single_star`` and the flags saying which epoch data exist
    moved out of ``gaia_source``, and ``all_source_astrometry`` has no
    calibrated magnitudes. Values already present are never replaced.

    Args:
        matches_df (pandas.DataFrame): Matches with a ``source_id`` column.
        gaia_release (str or GaiaRelease, optional): See :func:`psr_to_gaia`.
        chunk_size (int, optional): Sources looked up per query.

    Returns:
        pandas.DataFrame: ``matches_df`` with those columns added. Unchanged
            for a release without such tables (DR3).
    """
    release = get_gaia_release(gaia_release)
    df = matches_df.copy()
    ids = sorted({int(i) for i in df["source_id"]}) if len(df) else []
    for table, columns in (
        (release.flags_table, _EXTRA_FLAG_COLUMNS),
        (release.photometry_table, _EXTRA_PHOTOMETRY_COLUMNS),
    ):
        if table is None or not ids:
            continue
        frames = []
        for start in range(0, len(ids), chunk_size):
            id_list = ",".join(map(str, ids[start:start + chunk_size]))
            frames.append(
                _run_adql(f"SELECT source_id, {', '.join(columns)} FROM {table} WHERE source_id IN ({id_list})")
            )
        found = pd.concat(frames, ignore_index=True).drop_duplicates("source_id").set_index("source_id")
        for column in columns:
            values = df["source_id"].map(found[column])
            df[column] = df[column].where(df[column].notna(), values) if column in df.columns else values
    return df


# Kept for backward compatibility; see GAIA_RELEASES.
GAIA_DR3_BASELINE_YR = GAIA_RELEASES["dr3"].baseline_yr

_LIGHT_SECONDS_PER_AU = 499.005


def fetch_atnf_binary_params(jnames):
    """Fetches binary orbital parameters from the live ATNF catalogue.

    The "long with errors" export read by :func:`read_atnf_long_with_errors`
    doesn't include orbital parameters, so this queries ATNF directly via
    ``psrqpy`` (an optional dependency, imported here only). Note it returns
    the *current* ATNF version, which may be newer than the export.

    Args:
        jnames (iterable of str): Pulsar JNames.

    Returns:
        pandas.DataFrame: One row per pulsar with ``jname``, ``pb_days``,
            ``a1_lts`` (projected semi-major axis of the pulsar's orbit, in
            light-seconds), ``ecc``, ``companion_mass_msun`` and
            ``companion_mass_incl_deg`` (ATNF's median companion mass, which
            assumes i = 60 deg, or its minimum mass, i = 90 deg, when no
            median is given).
    """
    import psrqpy

    query = psrqpy.QueryATNF(
        params=["JNAME", "PB", "A1", "ECC", "MINMASS", "MEDMASS"],
        psrs=sorted(set(jnames)),
    )
    atnf = query.table.to_pandas()
    use_median = atnf["MEDMASS"].notna()
    return pd.DataFrame(
        {
            "jname": atnf["JNAME"],
            "pb_days": atnf["PB"],
            "a1_lts": atnf["A1"],
            "ecc": atnf["ECC"].fillna(0.0),
            "companion_mass_msun": np.where(use_median, atnf["MEDMASS"], atnf["MINMASS"]),
            "companion_mass_incl_deg": np.where(use_median, 60.0, 90.0),
        }
    )


# GM_sun / c^3, in seconds.
_T_SUN_S = 4.925490947e-6


def _companion_mass(pb_days, a1_lts, pulsar_mass_msun=1.35, incl_deg=60.0):
    """Companion mass from the mass function, for an assumed pulsar mass and inclination.

    Solves ``f = (M_c sin i)^3 / (M_p + M_c)^2`` by bisection (the left side
    increases with ``M_c``). With ATNF's own assumptions (1.35 Msun, 60 deg)
    this is ATNF's MEDMASS.
    """
    pb_s = np.asarray(pb_days, dtype=float) * 86400.0
    a1 = np.asarray(a1_lts, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        mass_function = 4.0 * np.pi**2 * a1**3 / (_T_SUN_S * pb_s**2)
    sin_i = np.sin(np.radians(incl_deg))
    lo = np.zeros_like(mass_function)
    hi = np.full_like(mass_function, 1.0e4)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        too_small = (mid * sin_i) ** 3 / (pulsar_mass_msun + mid) ** 2 < mass_function
        lo = np.where(too_small, mid, lo)
        hi = np.where(too_small, hi, mid)
    valid = np.isfinite(mass_function) & (mass_function > 0)
    return np.where(valid, 0.5 * (lo + hi), np.nan)


def add_binary_params(matches_df, pulsar_mass_msun=1.35):
    """Adds :func:`add_orbital_pm_term`'s inputs from the catalogue's own orbital columns.

    An offline alternative to :func:`fetch_atnf_binary_params` for tables
    that already carry ``pb_d``, ``a1_lts`` and ``ecc`` (ATNF snapshots from
    :func:`~psrmatch.atnf.fetch_atnf_catalogue`, and pulsars
    added from the known-companions list), so it needs neither ``psrqpy``
    nor a live ATNF query, and uses the same ATNF version as the rest of
    the run. The companion mass is ATNF's median mass (pulsar mass 1.35
    Msun, i = 60 deg), computed from the mass function.

    Args:
        matches_df (pandas.DataFrame): Table with ``pb_d``, ``a1_lts`` and
            (optionally) ``ecc`` columns.
        pulsar_mass_msun (float, optional): Assumed pulsar mass.

    Returns:
        pandas.DataFrame: ``matches_df`` with ``pb_days``,
            ``companion_mass_msun`` and ``companion_mass_incl_deg`` added.
    """
    df = matches_df.copy()
    df["pb_days"] = pd.to_numeric(df["pb_d"], errors="coerce")
    df["a1_lts"] = pd.to_numeric(df["a1_lts"], errors="coerce")
    df["companion_mass_msun"] = _companion_mass(df["pb_days"], df["a1_lts"], pulsar_mass_msun)
    df["companion_mass_incl_deg"] = 60.0
    if "ecc" not in df.columns:
        df["ecc"] = 0.0
    return df


def add_orbital_pm_term(matches_df, gaia_baseline_yr=GAIA_DR3_BASELINE_YR, pulsar_mass_msun=1.35):
    """Bounds how much the companion's orbital motion can bias its Gaia PM.

    The pulsar's timing/VLBI proper motion is the binary's systemic motion,
    but Gaia measures the *companion*, and fits a straight line to its
    position over Gaia's observing window. That fitted proper motion is the
    systemic motion plus a weighted average of the companion's orbital
    velocity over the window (the least-squares slope's weights are
    positive and sum to one). So the orbital bias is at most:

    - the companion's peak orbital angular speed,
      ``2 pi alpha_c / P * sqrt((1 + e) / (1 - e))``; and
    - ``3 alpha_c / T`` (the slope of a linear fit to positions confined to
      an orbit of angular semi-major axis ``alpha_c``, over a window ``T``);
      and
    - ``18 alpha_c P / T**2``, which is much tighter for ``P << T``: the
      orbit is periodic, so integrating the fit's weights by parts once more
      leaves only the leftover partial orbit at the window's ends,

    whichever is smaller. These assume evenly spaced Gaia epochs, which is
    an approximation of Gaia's real scanning pattern. The companion's orbit is ``alpha_c = a_p * (M_p /
    M_c) / d``, with ``a_p = A1 / sin(i)``. Short orbits (most MSPs)
    average out and give ~0.01 mas/yr; only wide, long-period systems (e.g.
    Be-star binaries) get a large term.

    Every choice is made to *over*-estimate the bias, since it's used to
    loosen :func:`confirm_proper_motion`, never to tighten it: distance is
    the near side of the parallax (``parallax + 2 sigma``), and the
    companion mass is ATNF's median (or minimum) mass, which for massive
    companions is far below the true mass. Orbit orientation on the sky is
    unknown, so the full bound applies to each axis.

    Args:
        matches_df (pandas.DataFrame): Matches with Gaia's ``parallax``,
            ``parallax_error`` and the columns from
            :func:`fetch_atnf_binary_params`.
        gaia_baseline_yr (float, optional): Length of the Gaia data release's
            observing window, in years.
        pulsar_mass_msun (float, optional): Assumed pulsar mass (ATNF's own
            companion-mass estimates assume 1.35).

    Returns:
        pandas.DataFrame: ``matches_df`` with an added ``pm_orbital_masyr``
            column (NaN where any input is missing: not a binary with a
            known orbit, or no positive near-side parallax).
    """
    df = matches_df.copy()

    a_p_au = df["a1_lts"] / _LIGHT_SECONDS_PER_AU / np.sin(np.radians(df["companion_mass_incl_deg"]))
    a_c_au = a_p_au * pulsar_mass_msun / df["companion_mass_msun"]

    near_parallax_mas = df["parallax"] + 2.0 * df["parallax_error"]
    near_parallax_mas = near_parallax_mas.where(near_parallax_mas > 0)
    # 1 AU at 1 kpc subtends 1 mas, so alpha [mas] = a [AU] * parallax [mas].
    alpha_c_mas = a_c_au * near_parallax_mas

    pb_yr = df["pb_days"] / 365.25
    ecc = pd.to_numeric(df["ecc"], errors="coerce").fillna(0.0).clip(upper=0.999)
    peak_speed = 2.0 * np.pi * alpha_c_mas / pb_yr * np.sqrt((1.0 + ecc) / (1.0 - ecc))
    window_bound = 3.0 * alpha_c_mas / gaia_baseline_yr
    periodic_bound = 18.0 * alpha_c_mas * pb_yr / gaia_baseline_yr**2

    bound = np.fmin(np.fmin(peak_speed, window_bound), periodic_bound)
    df["pm_orbital_masyr"] = bound.where(peak_speed.notna())
    return df


# ATNF proper-motion reference codes that are *optical* measurements of the
# companion star, not radio (timing/VLBI) measurements of the pulsar. For a
# pulsar whose ATNF proper motion comes from one of these, comparing it
# against Gaia only compares the star to itself (e.g. Gaia DR3 vs. Gaia DR2),
# so agreement can't independently confirm the pulsar-companion association.
# Found by auditing every PM reference among the 139 pulsars queried in the
# 2026-09 full run (titles checked via psrqpy.utils.get_references()).
# How a hand-compiled override in independent_pm.csv was measured, and
# whether that makes it a measurement of the pulsar itself (independent of
# Gaia) or of the optical companion.
PM_OVERRIDE_METHODS = {"timing": "pulsar", "vlbi": "pulsar", "optical": "optical"}

OPTICAL_PM_REFERENCES = frozenset({
    "jkc+18",  # Jennings et al. 2018: Gaia DR2 binary pulsar companions
    "gaia18",  # Gaia Collaboration 2018: Gaia DR2
    "qyb+15",  # Qi et al. 2015: APOP optical photographic-plate proper motions
    # Added 2026-11-19 from an audit of every PM ref code in the live ATNF
    # catalogue (v2.8.1, 145 codes). Each was confirmed by its ATNF PM
    # matching a Gaia DR3 source's PM to the quoted precision.
    "gbv+21",  # Gaia Collaboration 2021: Gaia EDR3 (e.g. J2108+4516)
    "vb21",  # Vasiliev & Baumgardt 2021: Gaia EDR3 globular-cluster mean PMs
    "dbc+24",  # Dodge et al. 2024: TRAPUM redback J1910-5320 (Gaia DR3 PM)
    "vbj+24",  # van der Wateren et al. 2024: J0210+5845's B6 V companion (Gaia DR3 PM)
    # Added 2026-12-18 after reading each paper. These codes cover only the
    # pulsars named; papers that mix Gaia and timing PMs are handled per
    # pulsar in independent_pm.csv instead.
    "tcb+24",  # Thongmeearkom et al. 2024: J0838-2827, J0955-3947, J2333-5526 (Gaia priors)
    "cnv+21",  # Clark et al. 2021: J2039-5617 (Gaia DR2 values)
    "pbhg23",  # Perez et al. 2023: J0212+5321 (Gaia DR3 values)
})


def _pm_provenance(pmra_ref, pmdec_ref, optical_refs, method=None):
    if isinstance(method, str):
        return PM_OVERRIDE_METHODS[method]
    refs = {pmra_ref, pmdec_ref}
    if refs & optical_refs:
        return "optical"
    if refs <= {"*"} or any(pd.isna(r) for r in refs):
        return "unknown"
    return "pulsar"


def confirm_proper_motion(
    matches_df, n_sigma=3.0, optical_pm_refs=OPTICAL_PM_REFERENCES, gaia_pm_systematic_masyr=0.0
):
    """Flags Gaia candidates whose proper motion agrees with the pulsar's.

    Position alone doesn't confirm a physical association -- a true binary
    companion should also share the pulsar's proper motion. This compares
    each candidate's Gaia proper motion against the pulsar's ATNF proper
    motion, combining their uncertainties in quadrature.

    Some ATNF proper motions aren't measurements of the pulsar at all: they
    were taken from optical (often Gaia) measurements of the companion (see
    ``OPTICAL_PM_REFERENCES``). Agreement with Gaia is then circular, so
    each row also gets a ``pm_provenance`` (``"pulsar"`` for a radio
    timing/VLBI proper motion, ``"optical"``, or ``"unknown"`` when ATNF
    gives no reference or the reference columns are missing) and a
    ``pm_match_independent`` flag that only counts agreement with a
    ``"pulsar"`` proper motion. ``pm_match`` itself is unchanged. Rows
    overridden by :func:`apply_pm_overrides` take their provenance from its
    ``pm_method`` column instead of the reference code.

    Two optional terms are added in quadrature to the combined uncertainty,
    on each axis: ``gaia_pm_systematic_masyr`` (a floor for Gaia proper-
    motion systematics, e.g. for very bright stars), and, if the input has
    a ``pm_orbital_masyr`` column (from :func:`add_orbital_pm_term`), the
    bound on how far the companion's orbital motion can pull its Gaia
    proper motion away from the pulsar's (NaN counts as zero). The
    significances *without* either term are kept as ``pm_sigma_ra_formal``
    and ``pm_sigma_dec_formal``.

    Args:
        matches_df (pandas.DataFrame): Output of :func:`get_matches`. If it
            has ``pmra_ref``/``pmdec_ref`` columns (from
            :func:`read_atnf_long_with_errors`), they're used for provenance.
        n_sigma (float, optional): Maximum allowed combined-uncertainty
            significance, on each axis, to count as agreement.
        optical_pm_refs (set, optional): ATNF reference codes to treat as
            optical (non-independent) proper motions.
        gaia_pm_systematic_masyr (float, optional): Systematic floor added
            in quadrature to each axis's uncertainty, in mas/yr.

    Returns:
        pandas.DataFrame: ``matches_df`` with added ``pm_sigma_ra``,
            ``pm_sigma_dec``, ``pm_sigma_ra_formal``,
            ``pm_sigma_dec_formal``, ``pm_provenance`` (``"none"`` when the
            pulsar has no proper motion, e.g. a position-only match), and
            boolean ``pm_match`` and ``pm_match_independent`` columns.
    """
    df = matches_df.copy()

    formal_var_ra = df["pmra_error"] ** 2 + df["pmra_err_masyr"] ** 2
    formal_var_dec = df["pmdec_error"] ** 2 + df["pmdec_err_masyr"] ** 2
    extra_var = gaia_pm_systematic_masyr**2
    if "pm_orbital_masyr" in df.columns:
        extra_var = extra_var + df["pm_orbital_masyr"].fillna(0.0) ** 2

    diff_ra = np.abs(df["pmra"] - df["pmra_masyr"])
    diff_dec = np.abs(df["pmdec"] - df["pmdec_masyr"])
    df["pm_sigma_ra_formal"] = diff_ra / np.sqrt(formal_var_ra)
    df["pm_sigma_dec_formal"] = diff_dec / np.sqrt(formal_var_dec)
    df["pm_sigma_ra"] = diff_ra / np.sqrt(formal_var_ra + extra_var)
    df["pm_sigma_dec"] = diff_dec / np.sqrt(formal_var_dec + extra_var)
    df["pm_match"] = (df["pm_sigma_ra"] < n_sigma) & (df["pm_sigma_dec"] < n_sigma)

    if {"pmra_ref", "pmdec_ref"} <= set(df.columns):
        methods = df["pm_method"] if "pm_method" in df.columns else [None] * len(df)
        df["pm_provenance"] = [
            _pm_provenance(ra_ref, dec_ref, optical_pm_refs, method)
            for ra_ref, dec_ref, method in zip(df["pmra_ref"], df["pmdec_ref"], methods)
        ]
    else:
        df["pm_provenance"] = "unknown"
    no_pulsar_pm = df["pmra_masyr"].isna() | df["pmdec_masyr"].isna()
    df.loc[no_pulsar_pm, "pm_provenance"] = "none"
    df["pm_match_independent"] = df["pm_match"] & (df["pm_provenance"] == "pulsar")
    return df


def add_binarity_flags(matches_df, ruwe_threshold=1.4, excess_noise_sig_threshold=2.0):
    """Flags Gaia sources whose astrometry hints at orbital motion.

    A real companion *should* often show its orbit in Gaia's astrometry, so
    these are flags for follow-up (e.g. DR4 epoch astrometry or a Gaia
    non-single-star solution), never cuts. Gaia's columns are kept as they
    are; DR4's ``astrometry_origin`` (which pipeline a ``gaia_source``
    row's astrometry came from, possibly a binary model) is carried through
    automatically, since the cone search keeps every column.

    Args:
        matches_df (pandas.DataFrame): Output of :func:`get_matches`.
        ruwe_threshold (float, optional): RUWE above this is flagged (1.4
            is Gaia's usual threshold for a poor single-star fit).
        excess_noise_sig_threshold (float, optional): Significance of the
            astrometric excess noise above which it's flagged (Gaia
            documents > 2 as significant).

    Returns:
        pandas.DataFrame: ``matches_df`` with nullable boolean
            ``high_ruwe``, ``significant_excess_noise``,
            ``gaia_non_single_star`` (``non_single_star > 0``) and
            ``binarity_hint`` (any of them) columns. A flag is NA when its
            Gaia column is missing or empty; ``binarity_hint`` is NA only
            when all three are.
    """
    df = matches_df.copy()

    def flag(column, test):
        if column not in df.columns:
            return pd.Series(pd.NA, index=df.index, dtype="boolean")
        values = pd.to_numeric(df[column], errors="coerce")
        return test(values).astype("boolean").mask(values.isna())

    df["high_ruwe"] = flag("ruwe", lambda v: v > ruwe_threshold)
    df["significant_excess_noise"] = flag(
        "astrometric_excess_noise_sig", lambda v: v > excess_noise_sig_threshold
    )
    df["gaia_non_single_star"] = flag("non_single_star", lambda v: v > 0)
    # NA only if no indicator is available: DR4 has no excess-noise
    # significance, which shouldn't hide what the other two say.
    flags = df[["high_ruwe", "significant_excess_noise", "gaia_non_single_star"]]
    df["binarity_hint"] = flags.fillna(False).any(axis=1).astype("boolean").mask(flags.isna().all(axis=1))
    return df


def add_gaia_distance(matches_df, min_parallax_significance=3.0):
    """Adds a Gaia-based distance estimate to each match.

    Uses the inverse of the Gaia parallax as the primary distance. Gaia's
    own ``distance_gspphot`` (DR3) is only a backup, used when the parallax
    is missing or non-positive (so it can't be inverted) and a GSP-Phot
    distance exists.

    GSP-Phot is deliberately *not* preferred: it fits each source's BP/RP
    spectrum with single normal-star models that don't include white
    dwarfs. For a white-dwarf pulsar companion it can be badly wrong while
    reporting a deceptively tight uncertainty. For example, PSR J0337+1715's
    companion got ``distance_gspphot`` ~ 10.9 kpc (+/- ~70 pc), but its
    parallax (0.54 +/- 0.20 mas) gives ~1.8 kpc.

    A low- or negative-significance parallax (``parallax / parallax_error``
    below ``min_parallax_significance``) makes any distance estimate for
    that source unreliable -- and is itself a sign the match may be a chance
    alignment rather than a real companion. These rows are flagged, not
    dropped: even an unreliable match is worth keeping on record to revisit
    against future Gaia data releases or other optical surveys.

    Args:
        matches_df (pandas.DataFrame): Output of :func:`get_matches` (or
            :func:`confirm_proper_motion`), with Gaia's ``parallax``,
            ``parallax_error``, and (if present) ``distance_gspphot``,
            ``distance_gspphot_lower``, ``distance_gspphot_upper``,
            ``parallax_over_error`` columns.
        min_parallax_significance (float, optional): Minimum
            ``parallax / parallax_error`` to trust a distance estimate.

    Returns:
        pandas.DataFrame: ``matches_df`` with added ``gaia_distance_pc``,
            ``gaia_distance_lower_pc``, ``gaia_distance_upper_pc``,
            ``distance_method`` (``"parallax_inverse"`` or ``"gspphot"``),
            ``parallax_significance``, and boolean
            ``low_parallax_significance`` columns.
    """
    df = matches_df.copy()
    n = len(df)

    def _column_or_nan(name):
        return df[name] if name in df.columns else pd.Series([np.nan] * n, index=df.index)

    gspphot = _column_or_nan("distance_gspphot")
    gspphot_lower = _column_or_nan("distance_gspphot_lower")
    gspphot_upper = _column_or_nan("distance_gspphot_upper")

    parallax_dist = 1000.0 / df["parallax"]
    parallax_dist_err = np.abs(parallax_dist * df["parallax_error"] / df["parallax"])

    # A missing or non-positive parallax can't be inverted into a physical
    # distance; only then fall back to GSP-Phot, if Gaia has one.
    use_gspphot = ~(df["parallax"] > 0) & gspphot.notna()
    df["gaia_distance_pc"] = np.where(use_gspphot, gspphot, parallax_dist)
    df["gaia_distance_lower_pc"] = np.where(use_gspphot, gspphot_lower, parallax_dist - parallax_dist_err)
    df["gaia_distance_upper_pc"] = np.where(use_gspphot, gspphot_upper, parallax_dist + parallax_dist_err)
    df["distance_method"] = np.where(use_gspphot, "gspphot", "parallax_inverse")

    parallax_significance = _column_or_nan("parallax_over_error").fillna(df["parallax"] / df["parallax_error"])
    df["parallax_significance"] = parallax_significance
    df["low_parallax_significance"] = parallax_significance < min_parallax_significance
    return df


# 1 AU/yr in km/s: converts an angular proper motion times a distance into a
# physical transverse velocity (v [km/s] = this * mu ["/yr] * d [pc]).
_AU_PER_YEAR_IN_KM_PER_S = 4.74047


def add_transverse_velocity(matches_df):
    """Adds a plane-of-sky (transverse) velocity estimate to each match.

    Uses only the Gaia proper motion and ``gaia_distance_pc`` -- unlike
    Jennings et al. (2018) Table 2's three velocity columns, this does not
    apply a Lutz-Kelker distance correction or a differential-Galactic-
    rotation correction; it's a single, simpler barycentric estimate, a
    starting point for comparison rather than a full reproduction of their
    method.

    Args:
        matches_df (pandas.DataFrame): Output of :func:`add_gaia_distance`,
            with Gaia's ``pmra``, ``pmra_error``, ``pmdec``, ``pmdec_error``
            (mas/yr) and ``gaia_distance_pc``, ``gaia_distance_lower_pc``,
            ``gaia_distance_upper_pc`` columns.

    Returns:
        pandas.DataFrame: ``matches_df`` with added ``pm_total_masyr`` and
            ``transverse_velocity_kms`` (+ ``_err``) columns.
    """
    df = matches_df.copy()

    pm_total = np.sqrt(df["pmra"] ** 2 + df["pmdec"] ** 2)
    pm_total_err = np.sqrt((df["pmra"] * df["pmra_error"]) ** 2 + (df["pmdec"] * df["pmdec_error"]) ** 2) / pm_total

    distance_kpc = df["gaia_distance_pc"] / 1000.0
    distance_err_kpc = (df["gaia_distance_upper_pc"] - df["gaia_distance_lower_pc"]) / 2.0 / 1000.0

    velocity = _AU_PER_YEAR_IN_KM_PER_S * pm_total * distance_kpc
    relative_err = np.sqrt((pm_total_err / pm_total) ** 2 + (distance_err_kpc / distance_kpc) ** 2)

    df["pm_total_masyr"] = pm_total
    df["transverse_velocity_kms"] = velocity
    df["transverse_velocity_err_kms"] = np.abs(velocity * relative_err)
    return df


def add_dm_distance(matches_df, method="ymw16"):
    """Adds a dispersion-measure-based distance estimate to each match.

    Converts each pulsar's DM to a distance using a Galactic free-electron-
    density model, for comparison against the Gaia-based distance.

    Requires the optional ``pygedm`` dependency; install it separately
    (``pip install pygedm``) if this raises ``ImportError``.

    Args:
        matches_df (pandas.DataFrame): Output of :func:`get_matches`, with
            ``gl_deg``, ``gb_deg``, and ``dm`` columns.
        method (str, optional): Electron-density model to use (``"ymw16"``
            or ``"ne2001"``).

    Returns:
        pandas.DataFrame: ``matches_df`` with an added ``dm_distance_pc`` column.
    """
    import pygedm

    df = matches_df.copy()
    distances = []
    for gl, gb, dm in zip(df["gl_deg"], df["gb_deg"], df["dm"]):
        if np.isnan(dm):
            distances.append(np.nan)
            continue
        dist, _ = pygedm.dm_to_dist(gl * u.deg, gb * u.deg, dm, method=method)
        distances.append(dist.to(u.pc).value)
    df["dm_distance_pc"] = distances
    return df


def pretty_print(match_row, filename):
    """Appends a human-readable summary of one pulsar/Gaia match to a file.

    Args:
        match_row (pandas.Series): One row from a matches DataFrame that has
            been through :func:`confirm_proper_motion` and
            :func:`add_gaia_distance` (and, optionally, :func:`add_dm_distance`).
        filename (str): Base name of the text file to append to (``.txt`` is added).
    """
    with open(filename + ".txt", "a") as g:
        g.write(f"PSR JNAME: {match_row['jname']}\n")
        g.write("\n----Gaia Match Attributes----\n")
        g.write(f"Gaia Source ID: {match_row['source_id']}\n")
        g.write(f"Gaia PMRA: {match_row['pmra']} ± {match_row['pmra_error']} mas/yr\n")
        g.write(f"Gaia PMDEC: {match_row['pmdec']} ± {match_row['pmdec_error']} mas/yr\n")
        g.write(f"Gaia Parallax: {match_row['parallax']} ± {match_row['parallax_error']} mas\n")
        g.write(f"Gaia G-band mag: {match_row['phot_g_mean_mag']}\n")
        g.write(
            f"Gaia distance ({match_row['distance_method']}): {match_row['gaia_distance_pc']:.1f} pc "
            f"[{match_row['gaia_distance_lower_pc']:.1f}, {match_row['gaia_distance_upper_pc']:.1f}]\n"
        )
        g.write("\n----Pulsar Attributes----\n")
        g.write(f"ATNF DM: {match_row['dm']} pc/cm^3\n")
        if "dm_distance_pc" in match_row:
            g.write(f"ATNF DM distance: {match_row['dm_distance_pc']:.1f} pc\n")
        g.write(f"ATNF PMRA: {match_row['pmra_masyr']} ± {match_row['pmra_err_masyr']} mas/yr\n")
        g.write(f"ATNF PMDEC: {match_row['pmdec_masyr']} ± {match_row['pmdec_err_masyr']} mas/yr\n")
        g.write(
            f"Proper motion agreement: {'YES' if match_row['pm_match'] else 'no'} "
            f"(sigma_ra={match_row['pm_sigma_ra']:.1f}, sigma_dec={match_row['pm_sigma_dec']:.1f})\n"
        )
        g.write("\n-------------------------------------------------------------\n")


def pretty_print_matches(matches_df, filename):
    """Appends a human-readable summary of every row in ``matches_df``.

    Args:
        matches_df (pandas.DataFrame): See :func:`pretty_print`.
        filename (str): Base name of the text file to append to (``.txt`` is added).
    """
    for _, row in matches_df.iterrows():
        pretty_print(row, filename)


def matching_pipeline(
    input_file,
    output_file,
    max_pos_err_arcsec=1.0,
    radius_arcsec=1.0,
    n_sigma=3.0,
    min_parallax_significance=3.0,
    gc_names=None,
    include_dm_distance=True,
    pretty_print_output=False,
    max_retries=5,
    backoff_base_seconds=5.0,
    query_timeout_seconds=120.0,
    checkpoint_file=None,
    apply_independent_pm=True,
    pm_overrides_file=None,
    include_orbital_pm=True,
    gaia_baseline_yr=None,
    gaia_pm_systematic_masyr=0.0,
    gaia_release=DEFAULT_GAIA_RELEASE,
    rate_limit_wait_seconds=300.0,
    max_rate_limit_waits=12,
    require_proper_motion=False,
    force_known_companions=True,
    known_companions_file=None,
    no_pm_assumed_masyr=30.0,
    expand_radii_arcsec=(3.0, 10.0, 30.0),
    include_all_source=True,
    keep_unknown_position_error=True,
):
    """Runs the full ATNF-to-Gaia cross-match pipeline end to end.

    Reads ATNF data (a saved snapshot or a text export), filters to pulsars with a
    confident position that are in a binary and not in a globular cluster,
    adds back every pulsar on the must-query list of known optical
    companions (:func:`add_known_companions`) whatever the cuts said,
    cross-matches them against a Gaia release (DR3 by default),
    checks candidates for proper-motion agreement, flags astrometric hints
    of binarity, and adds Gaia- and DM-based distance estimates.

    The pipeline favours completeness over purity: pulsars without a
    proper motion are still queried, position-only (see
    :func:`get_matches`), and ``pm_match`` is a quality flag on each
    candidate, not a cut.

    For a full run, take ``output_file`` and ``checkpoint_file`` from
    :func:`release_output_paths` so each Gaia release gets its own files.
    An existing ``output_file`` holding another release's results (or of
    unknown release) is never overwritten.

    Args:
        input_file (str): Path to an ATNF snapshot saved by
            :func:`~psrmatch.atnf.fetch_atnf_catalogue`
            (recommended) or an ATNF "long with errors" text export.
        output_file (str): Path to write the final matches CSV to.
        max_pos_err_arcsec (float, optional): See :func:`filter_position_uncertainty`.
        radius_arcsec (float, optional): See :func:`get_matches`.
        n_sigma (float, optional): See :func:`confirm_proper_motion`.
        min_parallax_significance (float, optional): See :func:`add_gaia_distance`.
        gc_names (set, optional): See :func:`filter_in_globular`.
        include_dm_distance (bool, optional): Whether to add a DM-based
            distance via :func:`add_dm_distance` (requires ``pygedm``).
        pretty_print_output (bool, optional): Whether to also write a
            human-readable ``output_file + '.txt'`` via :func:`pretty_print_matches`.
        max_retries (int, optional): See :func:`get_matches`.
        backoff_base_seconds (float, optional): See :func:`get_matches`.
        query_timeout_seconds (float, optional): See :func:`get_matches`.
        checkpoint_file (str, optional): See :func:`get_matches` -- recommended
            for any large run, so it can be resumed if interrupted.
        apply_independent_pm (bool, optional): Whether to replace ATNF
            proper motions with hand-compiled radio ones via
            :func:`apply_pm_overrides` before matching.
        pm_overrides_file (str, optional): See :func:`apply_pm_overrides`.
        include_orbital_pm (bool, optional): Whether to loosen the proper-
            motion test by each companion's possible orbital-motion bias
            (:func:`add_orbital_pm_term`). Orbits come from the input's own
            ``pb_d``/``a1_lts``/``ecc`` columns (:func:`add_binary_params`)
            when it has them, as ATNF snapshots do; otherwise from a live
            ATNF query (:func:`fetch_atnf_binary_params`, needs ``psrqpy``),
            skipped with a warning if ``psrqpy`` isn't installed.
        gaia_baseline_yr (float, optional): See :func:`add_orbital_pm_term`.
            Defaults to the Gaia release's own baseline.
        gaia_pm_systematic_masyr (float, optional): See :func:`confirm_proper_motion`.
        gaia_release (str or GaiaRelease, optional): See :func:`psr_to_gaia`.
        rate_limit_wait_seconds (float, optional): See :func:`psr_to_gaia`.
        max_rate_limit_waits (int, optional): See :func:`psr_to_gaia`.
        require_proper_motion (bool, optional): Whether to drop pulsars
            without a measured proper motion before querying
            (:func:`filter_has_proper_motion`) instead of searching them
            position-only. Must-query pulsars are queried either way.
        force_known_companions (bool, optional): Whether to query every
            pulsar on the known-companions list regardless of the cuts.
        known_companions_file (str, optional): See :func:`load_known_companions`.
        no_pm_assumed_masyr (float, optional): See :func:`get_matches`.
        expand_radii_arcsec (sequence of float, optional): See
            :func:`get_matches`. Applies to must-query pulsars.
        include_all_source (bool, optional): Whether to search the release's
            larger all-source table in a second pass, if it has one (DR4
            does). Candidates found only there get ``all_source_only=True``
            (see :func:`combine_passes`). The second pass keeps its own
            checkpoint, ``<checkpoint_file>.all_source.csv``. To get
            main-table results sooner, run with this off and then again with
            it on: the finished first pass is read from its checkpoint.
        keep_unknown_position_error (bool, optional): Whether to query
            pulsars whose catalogue position has no stated error (see
            :func:`filter_position_uncertainty`). Their matches get
            ``position_error_unknown=True``. Their positions may be poor, so
            finding no match doesn't rule out a companion.

    Returns:
        pandas.DataFrame: The final matches table (also written to ``output_file``).
    """
    release = get_gaia_release(gaia_release)
    if gaia_baseline_yr is None:
        gaia_baseline_yr = release.baseline_yr
    _check_output_release(output_file, release.name)

    catalogue = read_atnf(input_file)
    if apply_independent_pm:
        catalogue = apply_pm_overrides(catalogue, overrides_path=pm_overrides_file)
    if force_known_companions:
        catalogue = add_known_companions(catalogue, known_path=known_companions_file)
    catalogue["position_error_unknown"] = (
        catalogue[["raj_err_arcsec", "decj_err_arcsec"]].isna().any(axis=1)
    )
    df = filter_position_uncertainty(
        catalogue, max_arcsec=max_pos_err_arcsec, keep_unknown=keep_unknown_position_error
    )
    df = filter_binary(df)
    if require_proper_motion:
        df = filter_has_proper_motion(df)
    df = filter_in_globular(df, gc_names=gc_names)
    if force_known_companions:
        forced = catalogue[catalogue["forced_query"] & ~catalogue["jname"].isin(df["jname"])]
        df = pd.concat([df, forced], ignore_index=True)

    query_options = dict(
        radius_arcsec=radius_arcsec,
        max_retries=max_retries,
        backoff_base_seconds=backoff_base_seconds,
        query_timeout_seconds=query_timeout_seconds,
        rate_limit_wait_seconds=rate_limit_wait_seconds,
        max_rate_limit_waits=max_rate_limit_waits,
        no_pm_assumed_masyr=no_pm_assumed_masyr,
        expand_radii_arcsec=expand_radii_arcsec,
    )
    matches = get_matches(df, checkpoint_file=checkpoint_file, gaia_release=release, **query_options)
    if include_all_source and release.all_source_table is not None:
        # A distinct name, so neither pass can resume the other's checkpoint.
        all_source = replace(release, name=f"{release.name}_all_source", table=release.all_source_table)
        all_source_matches = get_matches(
            df,
            checkpoint_file=f"{checkpoint_file}.all_source.csv" if checkpoint_file else None,
            gaia_release=all_source,
            **query_options,
        )
        if len(all_source_matches) > 0:
            all_source_matches["gaia_release"] = release.name
        matches = combine_passes(matches, all_source_matches)
    if len(matches) > 0:
        matches = add_gaia_extras(matches, gaia_release=release)
        if include_orbital_pm:
            if {"pb_d", "a1_lts"} <= set(matches.columns):
                matches = add_binary_params(matches)
                matches = add_orbital_pm_term(matches, gaia_baseline_yr=gaia_baseline_yr)
            else:
                try:
                    params = fetch_atnf_binary_params(matches["jname"])
                except ImportError:
                    warnings.warn(
                        "include_orbital_pm: the input has no orbital columns (use an ATNF "
                        "snapshot) and psrqpy isn't installed; skipping the orbital-motion term"
                    )
                else:
                    matches = matches.merge(params, on="jname", how="left")
                    matches = add_orbital_pm_term(matches, gaia_baseline_yr=gaia_baseline_yr)
        matches = confirm_proper_motion(
            matches, n_sigma=n_sigma, gaia_pm_systematic_masyr=gaia_pm_systematic_masyr
        )
        matches = add_binarity_flags(matches)
        matches = add_gaia_distance(matches, min_parallax_significance=min_parallax_significance)
        if include_dm_distance:
            matches = add_dm_distance(matches)

    matches.to_csv(output_file, index=False)

    if pretty_print_output and len(matches) > 0:
        pretty_print_matches(matches, output_file)

    return matches
