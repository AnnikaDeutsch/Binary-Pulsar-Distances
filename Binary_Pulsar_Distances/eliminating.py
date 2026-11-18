import os
import time
from concurrent.futures import ThreadPoolExecutor, TimeoutError as FutureTimeoutError

import numpy as np
import pandas as pd
import requests
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astroquery.gaia import Gaia

from .atnf import read_atnf_long_with_errors

# astroquery/the Gaia TAP+ client has no configurable request timeout, so a
# stalled server-side job or network black hole can hang a query forever.
# Queries are run in a worker thread and bounded by this wall-clock timeout
# instead; a hang is treated the same as any other transient failure (see
# psr_to_gaia). The thread itself can't be killed if it's genuinely stuck --
# it's abandoned and the underlying connection will eventually time out on
# its own -- but the calling loop is freed to retry or move on.
_QUERY_EXECUTOR = ThreadPoolExecutor(max_workers=4)


def filter_position_uncertainty(df, max_arcsec=1.0):
    """Keep only pulsars with a confidently known position.

    Removes pulsars whose RA or Dec uncertainty is unmeasured (NaN) or
    exceeds ``max_arcsec``, since these can't be confidently matched against
    Gaia astrometry.

    Args:
        df (pandas.DataFrame): Pulsar table from :func:`read_atnf_long_with_errors`,
            with ``raj_err_arcsec`` and ``decj_err_arcsec`` columns.
        max_arcsec (float, optional): Maximum acceptable position uncertainty,
            in arcsec, on each axis.

    Returns:
        pandas.DataFrame: The rows that pass the cut.
    """
    mask = (
        df["raj_err_arcsec"].notna()
        & df["decj_err_arcsec"].notna()
        & (df["raj_err_arcsec"] < max_arcsec)
        & (df["decj_err_arcsec"] < max_arcsec)
    )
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
    """Replaces ATNF proper motions with hand-compiled radio ones.

    Some ATNF proper motions are optical measurements of the companion, not
    of the pulsar (see ``OPTICAL_PM_REFERENCES``), which makes Gaia
    proper-motion agreement circular. ``independent_pm.csv`` (bundled)
    collects independent radio timing/VLBI proper motions from the
    literature for those pulsars. Rows there with no values yet are a
    to-do list and are ignored.

    Args:
        df (pandas.DataFrame): Pulsar table from :func:`read_atnf_long_with_errors`.
        overrides_path (str, optional): CSV with columns ``jname``,
            ``pmra_masyr``, ``pmra_err_masyr``, ``pmdec_masyr``,
            ``pmdec_err_masyr``, ``ref``. Defaults to the bundled
            ``independent_pm.csv``.

    Returns:
        pandas.DataFrame: ``df`` with overridden proper motions, their
            ``pmra_ref``/``pmdec_ref`` set to the override's ``ref``.
    """
    if overrides_path is None:
        package_dir = os.path.dirname(os.path.abspath(__file__))
        overrides_path = os.path.join(package_dir, "independent_pm.csv")
    pm_columns = ["pmra_masyr", "pmra_err_masyr", "pmdec_masyr", "pmdec_err_masyr"]
    overrides = pd.read_csv(overrides_path).dropna(subset=pm_columns + ["ref"]).set_index("jname")

    df = df.copy()
    for jname, override in overrides.iterrows():
        mask = df["jname"] == jname
        for column in pm_columns:
            df.loc[mask, column] = override[column]
        df.loc[mask, ["pmra_ref", "pmdec_ref"]] = override["ref"]
    return df


def _load_globular_cluster_names(gc_names_path=None):
    if gc_names_path is None:
        package_dir = os.path.dirname(os.path.abspath(__file__))
        gc_names_path = os.path.join(package_dir, "gc_pulsar_names.csv")
    with open(gc_names_path) as f:
        return {line.split()[0] for line in f if line.strip()}


def filter_in_globular(df, gc_names=None):
    """Remove pulsars known to live in a globular cluster.

    Globular clusters are crowded enough that a position/proper-motion
    cross-match against Gaia can't be trusted there.

    Args:
        df (pandas.DataFrame): Pulsar table with a ``jname`` column.
        gc_names (set, optional): Set of globular-cluster pulsar JNames to
            exclude. Defaults to the bundled ``gc_pulsar_names.csv``.

    Returns:
        pandas.DataFrame: The rows that pass the cut.
    """
    if gc_names is None:
        gc_names = _load_globular_cluster_names()
    return df[~df["jname"].isin(gc_names)].reset_index(drop=True)


def _run_cone_search(coord, radius_arcsec):
    job = Gaia.cone_search_async(coordinate=coord, radius=u.Quantity(radius_arcsec, u.arcsec))
    return job.get_results().to_pandas()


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
):
    """Cone-searches Gaia DR3 for a possible companion to one pulsar.

    Propagates the pulsar's position from its ATNF timing epoch to the Gaia
    DR3 reference epoch (2016.0) using its proper motion, then searches for
    Gaia sources within ``radius_arcsec`` of that propagated position.

    Transient failures (network errors, an HTTP error from the Gaia archive,
    or the query hanging past ``query_timeout_seconds``) are retried with
    exponential backoff, since a large batch of queries is likely to hit at
    least one such failure.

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

    Returns:
        pandas.DataFrame: Gaia DR3 sources found in the search (may be empty).

    Raises:
        requests.exceptions.RequestException: If every retry attempt fails.
        concurrent.futures.TimeoutError: If every retry attempt times out.
    """
    gaia_epoch = Time("2016.0", format="jyear").jyear
    p_epoch = Time(posepoch_mjd, format="mjd").jyear
    year_diff = (gaia_epoch - p_epoch) * u.yr

    pmra_degyr = (pmra_masyr * u.mas / u.yr).to(u.deg / u.yr)
    pmdec_degyr = (pmdec_masyr * u.mas / u.yr).to(u.deg / u.yr)

    new_ra = raj_deg * u.deg + pmra_degyr * year_diff
    new_dec = decj_deg * u.deg + pmdec_degyr * year_diff

    Gaia.ROW_LIMIT = 2000
    Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"
    coord = SkyCoord(ra=new_ra, dec=new_dec, frame="icrs")

    for attempt in range(max_retries):
        try:
            future = _QUERY_EXECUTOR.submit(_run_cone_search, coord, radius_arcsec)
            return future.result(timeout=query_timeout_seconds)
        except (requests.exceptions.RequestException, FutureTimeoutError) as exc:
            if attempt == max_retries - 1:
                raise
            reason = "timed out" if isinstance(exc, FutureTimeoutError) else "failed"
            wait_seconds = backoff_base_seconds * (2**attempt)
            print(
                f"Gaia query for {jname} {reason} (attempt {attempt + 1}/{max_retries}); "
                f"retrying in {wait_seconds:.0f}s"
            )
            time.sleep(wait_seconds)


def get_matches(
    df,
    radius_arcsec=1.0,
    max_retries=5,
    backoff_base_seconds=5.0,
    query_timeout_seconds=120.0,
    checkpoint_file=None,
):
    """Cross-matches each pulsar in ``df`` against Gaia DR3.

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
            same path.

    Returns:
        pandas.DataFrame: One row per (pulsar, Gaia candidate) pair, with all
            of the pulsar's own columns carried through alongside Gaia's.
            Empty if no pulsar had any candidates.
    """
    done_log = f"{checkpoint_file}.done" if checkpoint_file else None
    failed_log = f"{checkpoint_file}.failed" if checkpoint_file else None
    processed = set()
    frames = []

    if checkpoint_file is not None:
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

        try:
            gaia_matches = psr_to_gaia(
                jname,
                pulsar_attrs["raj_deg"],
                pulsar_attrs["decj_deg"],
                pulsar_attrs["pmra_masyr"],
                pulsar_attrs["pmdec_masyr"],
                pulsar_attrs["posepoch_mjd"],
                radius_arcsec=radius_arcsec,
                max_retries=max_retries,
                backoff_base_seconds=backoff_base_seconds,
                query_timeout_seconds=query_timeout_seconds,
            )
        except (requests.exceptions.RequestException, FutureTimeoutError) as exc:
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


# Gaia DR3's astrometry spans 2014-07-25 to 2017-05-28 (34 months).
GAIA_DR3_BASELINE_YR = 2.84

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
    ecc = df["ecc"].clip(upper=0.999)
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
OPTICAL_PM_REFERENCES = frozenset({
    "jkc+18",  # Jennings et al. 2018: Gaia DR2 binary pulsar companions
    "gaia18",  # Gaia Collaboration 2018: Gaia DR2
    "qyb+15",  # Qi et al. 2015: APOP optical photographic-plate proper motions
})


def _pm_provenance(pmra_ref, pmdec_ref, optical_refs):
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
    ``"pulsar"`` proper motion. ``pm_match`` itself is unchanged.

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
            ``pm_sigma_dec_formal``, ``pm_provenance``, and boolean
            ``pm_match`` and ``pm_match_independent`` columns.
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
        df["pm_provenance"] = [
            _pm_provenance(ra_ref, dec_ref, optical_pm_refs)
            for ra_ref, dec_ref in zip(df["pmra_ref"], df["pmdec_ref"])
        ]
    else:
        df["pm_provenance"] = "unknown"
    df["pm_match_independent"] = df["pm_match"] & (df["pm_provenance"] == "pulsar")
    return df


def add_gaia_distance(matches_df, min_parallax_significance=3.0):
    """Adds a Gaia-based distance estimate to each match.

    Uses the inverse of the Gaia parallax as the primary distance. Gaia
    DR3's own ``distance_gspphot`` is only a backup, used when the parallax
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
    include_orbital_pm=False,
    gaia_baseline_yr=GAIA_DR3_BASELINE_YR,
    gaia_pm_systematic_masyr=0.0,
):
    """Runs the full ATNF-to-Gaia cross-match pipeline end to end.

    Reads an ATNF "long with errors" export, filters to pulsars with a
    confident position that are in a binary and not in a globular cluster,
    cross-matches the survivors against Gaia DR3, confirms candidates by
    proper-motion agreement, and adds Gaia- and DM-based distance estimates.

    Args:
        input_file (str): Path to the ATNF "long with errors" text export.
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
            (:func:`fetch_atnf_binary_params` + :func:`add_orbital_pm_term`).
            Requires ``psrqpy`` and a live ATNF query.
        gaia_baseline_yr (float, optional): See :func:`add_orbital_pm_term`.
        gaia_pm_systematic_masyr (float, optional): See :func:`confirm_proper_motion`.

    Returns:
        pandas.DataFrame: The final matches table (also written to ``output_file``).
    """
    df = read_atnf_long_with_errors(input_file)
    if apply_independent_pm:
        df = apply_pm_overrides(df, overrides_path=pm_overrides_file)
    df = filter_position_uncertainty(df, max_arcsec=max_pos_err_arcsec)
    df = filter_binary(df)
    df = filter_has_proper_motion(df)
    df = filter_in_globular(df, gc_names=gc_names)

    matches = get_matches(
        df,
        radius_arcsec=radius_arcsec,
        max_retries=max_retries,
        backoff_base_seconds=backoff_base_seconds,
        query_timeout_seconds=query_timeout_seconds,
        checkpoint_file=checkpoint_file,
    )
    if len(matches) > 0:
        if include_orbital_pm:
            matches = matches.merge(fetch_atnf_binary_params(matches["jname"]), on="jname", how="left")
            matches = add_orbital_pm_term(matches, gaia_baseline_yr=gaia_baseline_yr)
        matches = confirm_proper_motion(
            matches, n_sigma=n_sigma, gaia_pm_systematic_masyr=gaia_pm_systematic_masyr
        )
        matches = add_gaia_distance(matches, min_parallax_significance=min_parallax_significance)
        if include_dm_distance:
            matches = add_dm_distance(matches)

    matches.to_csv(output_file, index=False)

    if pretty_print_output and len(matches) > 0:
        pretty_print_matches(matches, output_file)

    return matches
