import time as real_time
from concurrent.futures import TimeoutError as FutureTimeoutError
from pathlib import Path
from unittest.mock import MagicMock

import numpy as np
import pandas as pd
import pytest
import requests
from astropy.table import Table
from astropy.time import Time

import psrmatch.eliminating as eliminating_module
from psrmatch.atnf import (
    consistent_astrometry,
    parse_psrcat_db,
    SNAPSHOT_COLUMNS,
    _psrqpy_to_schema,
    fetch_atnf_catalogue,
    read_atnf,
    read_atnf_long_with_errors,
    read_atnf_snapshot,
)
from psrmatch.eliminating import (
    add_binarity_flags,
    add_binary_params,
    add_known_companions,
    add_dm_distance,
    add_gaia_distance,
    add_orbital_pm_term,
    add_transverse_velocity,
    apply_pm_overrides,
    confirm_proper_motion,
    filter_binary,
    filter_has_proper_motion,
    filter_in_globular,
    filter_position_uncertainty,
    GaiaRateLimitError,
    GaiaRelease,
    get_gaia_release,
    get_matches,
    load_known_companions,
    matching_pipeline,
    psr_to_gaia,
    release_output_paths,
)

FIXTURES = Path(__file__).resolve().parent / "data"


class TestReadAtnfLongWithErrors:

    def test_parses_positions_pm_and_binary_type(self):
        """
        e2_input.csv has 4 pulsars in ATNF's "long with errors" format; check
        that positions, proper motions, and binary type are parsed correctly
        for a fully-populated row.
        """
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")

        assert list(df["jname"]) == ["J0002+6216", "J0006+1834", "J0011+08", "J0023+0923"]

        row = df[df["jname"] == "J0023+0923"].iloc[0]
        assert row["pmra_masyr"] == pytest.approx(-12.44)
        assert row["pmdec_masyr"] == pytest.approx(-6.16)
        assert row["binary_type"] == "ELL1"

        isolated = df[df["jname"] == "J0002+6216"].iloc[0]
        assert np.isnan(isolated["pmra_masyr"])
        assert isolated["binary_type"] == "*"

    def test_keeps_proper_motion_reference_codes(self):
        """
        PM reference codes are needed to tell radio (pulsar) proper motions
        apart from optical (companion) ones. PSR J1431-4715's ATNF PM comes
        from jkc+18 (Jennings et al. 2018, Gaia DR2).
        """
        df = read_atnf_long_with_errors(FIXTURES / "all_atnf.csv")
        row = df[df["jname"] == "J1431-4715"].iloc[0]
        assert row["pmra_ref"] == "jkc+18"
        assert row["pmdec_ref"] == "jkc+18"

        no_ref = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        assert no_ref[no_ref["jname"] == "J0023+0923"].iloc[0]["pmra_ref"] == "*"

    def test_raj_err_converted_to_arcsec(self):
        """
        ATNF's RAJ_ERR is given in seconds of time; it should come out
        converted to arcsec (via 15 * cos(dec)), not left in time units.
        """
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        row = df[df["jname"] == "J0023+0923"].iloc[0]

        raj_err_time_s = 7.0e-06
        expected_arcsec = raj_err_time_s * 15.0 * np.cos(np.radians(row["decj_deg"]))
        assert row["raj_err_arcsec"] == pytest.approx(expected_arcsec)


class TestPsrqpyAtnf:

    @staticmethod
    def _psrqpy_like_table():
        """Shaped like psrqpy's QueryATNF(...).table.to_pandas(), with real
        values from ATNF v2.8.1 (checked 2026-11-19)."""
        return pd.DataFrame(
            {
                "JNAME": ["J1738+0333", "J1812-20", "J2108+4516"],
                "BNAME": [np.nan, np.nan, np.nan],
                "RAJD": [264.72486, 273.152417, 317.097263],
                "RAJ_ERR": [6e-06, 0.05, 1.5e-05],
                "RAJ_REF": ["abb+23", "ccb+20", "gbv+21"],
                "DECJD": [3.553019, -20.968333, 45.273602],
                "DECJ_ERR": [3e-05, 300.0, 0.0],
                "PMRA": [7.037, np.nan, -4.291],
                "PMRA_ERR": [0.005, np.nan, 0.015],
                "PMRA_REF": ["fwe+12", np.nan, "gbv+21"],
                "PMDEC": [5.073, np.nan, -4.912],
                "PMDEC_ERR": [0.012, np.nan, 0.015],
                "PMDEC_REF": ["fwe+12", np.nan, "gbv+21"],
                "POSEPOCH": [54600.0, np.nan, 59000.0],
                "PEPOCH": [54600.0, 57615.0, 59000.0],
                "DM": [33.77312, 245.0, 83.54],
                "DM_ERR": [4e-05, np.nan, np.nan],
                "BINARY": ["ELL1", np.nan, "DD"],
                "PB": [0.354791, np.nan, 269.435003],
                "BINCOMP": ["He", np.nan, "MS"],
                "ASSOC": ["OPT", np.nan, np.nan],
            }
        )

    def test_converts_to_pipeline_schema(self):
        """
        Found 2026-11-18/19: the text export rounded J1738+0333's tiny RA
        error to a bare 0 (parsed as NaN, so the position cut dropped it),
        and gave J1812-20's arcminute-precision Dec error as 0.5 "arcsec".
        psrqpy reads errors in units of the last quoted digit, so both come
        out right. An error that is exactly 0 is still treated as unknown.
        """
        df = _psrqpy_to_schema(self._psrqpy_like_table(), "2.8.1")
        assert list(df.columns) == SNAPSHOT_COLUMNS
        by_name = df.set_index("jname")

        j1738 = by_name.loc["J1738+0333"]
        assert j1738["raj_err_arcsec"] == pytest.approx(6e-06 * 15 * np.cos(np.radians(3.553019)))
        assert j1738["pmra_ref"] == "fwe+12"
        assert j1738["assoc"] == "OPT"

        j1812 = by_name.loc["J1812-20"]
        assert j1812["decj_err_arcsec"] == pytest.approx(300.0)
        assert j1812["binary_type"] == "*"
        assert j1812["pmra_ref"] == "*"
        assert j1812["posepoch_mjd"] == pytest.approx(57615.0)  # falls back to PEPOCH

        j2108 = by_name.loc["J2108+4516"]
        assert np.isnan(j2108["decj_err_arcsec"])  # exactly 0 -> unknown
        assert j2108["pb_d"] == pytest.approx(269.435003)
        assert j2108["bincomp"] == "MS"
        assert (df["atnf_version"] == "2.8.1").all()

    def test_snapshot_round_trip_and_read_atnf_dispatch(self, tmp_path):
        df = _psrqpy_to_schema(self._psrqpy_like_table(), "2.8.1")
        path = tmp_path / "atnf_snapshot_v2.8.1.csv"
        df.to_csv(path, index=False)

        back = read_atnf(path)
        pd.testing.assert_frame_equal(back, read_atnf_snapshot(path))
        pd.testing.assert_frame_equal(back, df, check_dtype=False)

        export = read_atnf(FIXTURES / "e2_input.csv")
        pd.testing.assert_frame_equal(export, read_atnf_long_with_errors(FIXTURES / "e2_input.csv"))

    def test_snapshot_works_with_filters(self, tmp_path):
        df = _psrqpy_to_schema(self._psrqpy_like_table(), "2.8.1")
        assert list(filter_binary(df)["jname"]) == ["J1738+0333", "J2108+4516"]
        assert list(filter_has_proper_motion(df)["jname"]) == ["J1738+0333", "J2108+4516"]

    def test_live_fetch(self, tmp_path):
        """Live: downloads (or reuses psrqpy's cache of) the real catalogue."""
        pytest.importorskip("psrqpy")
        df = fetch_atnf_catalogue(snapshot_dir=str(tmp_path), checkupdate=False)
        version = df["atnf_version"].iloc[0]
        assert (tmp_path / f"atnf_snapshot_v{version}.csv").exists()
        row = df[df["jname"] == "J2108+4516"].iloc[0]
        assert row["bincomp"] == "MS"
        assert row["pmra_masyr"] == pytest.approx(-4.291)


class TestConsistentAstrometry:
    # J0437-4715's real lines from ATNF v2.9.0.
    DB = """#CATALOGUE 2.9.0
PSRJ     J0437-4715                    jlh+93
RAJ      04:37:15.9284039         2    rbs+24
DECJ     -47:15:09.303707         2    rbs+24
POSEPOCH 55486                         rbs+24
PMRA     121.4429                 5    rbs+24
PMDEC    -71.4715                 5    rbs+24
ELONG    50.469059178             11   sbf+24
ELAT     -67.873319464            5    sbf+24
POSEPOCH 59187                         sbf+24
PMELONG  85.96                    2    sbf+24
PMELAT   -111.60                  2    sbf+24
PEPOCH   55486                         rbs+24
@-----
"""

    def test_position_epoch_and_pm_come_from_one_paper(self):
        out = consistent_astrometry(parse_psrcat_db(self.DB)["J0437-4715"])
        # The rbs+24 position moved to sbf+24's epoch by the proper motion.
        # (ATNF's website is 5.8 mas away: psrcat converts with an obliquity
        # of 84381.412", not the 84381.406" that fits this and 25 others.)
        dt = (59187 - 55486) / 365.25
        dec0 = -(47 + 15 / 60 + 9.303707 / 3600)
        ra = 15 * (4 + 37 / 60 + 15.9284039 / 3600) + 121.4429 * dt / 3.6e6 / np.cos(np.radians(dec0))
        dec = dec0 - 71.4715 * dt / 3.6e6
        assert abs(out["raj_deg"] - ra) * 3.6e6 < 0.5  # mas
        assert abs(out["decj_deg"] - dec) * 3.6e6 < 0.5
        assert out["posepoch_mjd"] == 59187 and out["posepoch_ref"] == "sbf+24"
        assert out["pmra_masyr"] == pytest.approx(121.44, abs=0.1)
        assert out["pmdec_masyr"] == pytest.approx(-71.47, abs=0.1)
        assert out["astrometry_source"] == "same_paper"

    def test_single_equatorial_position_is_left_alone(self):
        lines = [l for l in self.DB.splitlines() if "sbf+24" not in l]
        assert consistent_astrometry(parse_psrcat_db("\n".join(lines))["J0437-4715"]) is None

    def test_ecliptic_pm_with_equatorial_position(self):
        # J0700+6418 in v2.9.0. psrqpy gives no error for this PM.
        db = """PSRJ J0700+6418
RAJ 07:00:37.802 4 hlk+04
DECJ 64:18:11.20 4 hlk+04
POSEPOCH 48806.0 hlk+04
PMELONG -6 5 hllk05
PMELAT -8 8 hllk05
@-----
"""
        out = consistent_astrometry(parse_psrcat_db(db)["J0700+6418"])
        assert out["pmra_masyr"] == pytest.approx(-7.05, abs=0.01)
        assert out["pmdec_masyr"] == pytest.approx(-7.09, abs=0.01)
        assert 5 < out["pmra_err_masyr"] < 8 and 5 < out["pmdec_err_masyr"] < 8

    def test_equatorial_listed_last_wins(self):
        lines = self.DB.splitlines()
        swapped = lines[:2] + lines[7:12] + lines[2:7] + lines[12:]
        out = consistent_astrometry(parse_psrcat_db("\n".join(swapped))["J0437-4715"])
        assert "raj_deg" not in out and out["posepoch_mjd"] == 55486
        assert out["pmra_masyr"] == 121.4429 and out["pmra_err_masyr"] == pytest.approx(5e-4)

    def test_coordinates_from_two_papers_are_not_combined(self):
        # J1024-0719 in v2.9.0: ELONG and ELAT come from different papers.
        db = """PSRJ J1024-0719
RAJ 10:24:38.675394 3 abb+23
DECJ -07:19:19.43377 8 abb+23
POSEPOCH 55000 abb+23
PMRA -35.277 5 abb+23
PMDEC -48.230 10 abb+23
ELONG 160.734318047 8 sbf+24
ELAT -16.04469990 3 rsc+21
POSEPOCH 55614 rsc+21
PMELONG -14.391 9 rsc+21
PMELAT -58.00 3 rsc+21
@-----
"""
        out = consistent_astrometry(parse_psrcat_db(db)["J1024-0719"])
        assert "raj_deg" not in out  # keeps the RA/Dec position
        assert out["pos_ref"] == "abb+23" and out["posepoch_mjd"] == 55000
        assert out["pmra_masyr"] == -35.277 and out["pmra_ref"] == "abb+23"

    @pytest.mark.parametrize("own_epoch, expected", [("", 57388.5), ("POSEPOCH 57000 gvb+23\n", None)])
    def test_gaia_position_without_epoch_gets_gaia_epoch(self, own_epoch, expected):
        # J1036-4353 in v2.9.0: a Gaia DR3 position, with only a timing PEPOCH.
        db = f"""PSRJ J1036-4353
RAJ 10:36:30.21513 1 gvb+23
DECJ -43:53:08.7252 2 gvb+23
{own_epoch}PMRA -11.6 3 bnc+24
PMDEC 2.9 3 bnc+24
PEPOCH 59646.78438 bnc+24
@-----
"""
        out = consistent_astrometry(parse_psrcat_db(db)["J1036-4353"])
        if expected is None:
            assert out is None
        else:
            assert out["posepoch_mjd"] == expected and out["posepoch_ref"] == "gvb+23"
            assert out["pmra_masyr"] == -11.6


class TestFilterPositionUncertainty:

    def test_keeps_only_sub_arcsec_on_both_axes(self):
        """
        Of the 4 pulsars in e2_input.csv, only 2 have both RA and Dec
        uncertainty under 1 arcsec.
        """
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        filtered = filter_position_uncertainty(df, max_arcsec=1.0)

        assert set(filtered["jname"]) == {"J0002+6216", "J0023+0923"}

    def test_excludes_unmeasured_uncertainty(self):
        """
        A pulsar with no measured position uncertainty (NaN) should be
        excluded, not treated as passing the cut.
        """
        df = pd.DataFrame(
            {
                "jname": ["J0000+0000"],
                "raj_err_arcsec": [np.nan],
                "decj_err_arcsec": [0.1],
            }
        )
        filtered = filter_position_uncertainty(df, max_arcsec=1.0)
        assert len(filtered) == 0

    def test_keep_unknown_keeps_only_unmeasured_not_poor(self):
        """
        Found by comparing with another group's cross-match: ATNF gives no
        position error for PSR J0212+5321, whose position is good. With
        keep_unknown it passes, but a measured error of 1 arcsec or more on
        either axis still fails.
        """
        df = pd.DataFrame(
            {
                "jname": ["both_missing", "one_missing", "missing_and_poor", "poor", "good"],
                "raj_err_arcsec": [np.nan, 0.002, np.nan, 0.1, 0.1],
                "decj_err_arcsec": [np.nan, np.nan, 1.0, 5.0, 0.1],
            }
        )
        kept = filter_position_uncertainty(df, max_arcsec=1.0, keep_unknown=True)
        assert list(kept["jname"]) == ["both_missing", "one_missing", "good"]
        assert list(filter_position_uncertainty(df)["jname"]) == ["good"]


class TestFilterBinary:

    def test_keeps_only_binaries(self):
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        filtered = filter_binary(df)
        assert list(filtered["jname"]) == ["J0023+0923"]


class TestFilterHasProperMotion:

    def test_drops_pulsars_with_unmeasured_proper_motion(self):
        """
        Found via a real full-catalogue run: PSR J0045-7319 (and ~115 other
        real ATNF entries) have no measured PMRA/PMDEC at all. Propagating a
        NaN proper motion produces a NaN sky position, which Gaia's archive
        deterministically rejects -- so these must be filtered out before
        get_matches(), not just retried.
        """
        df = pd.DataFrame(
            {
                "jname": ["J0000+0000", "J0001+0000", "J0002+0000"],
                "pmra_masyr": [1.0, np.nan, 2.0],
                "pmdec_masyr": [1.0, 2.0, np.nan],
            }
        )
        filtered = filter_has_proper_motion(df)
        assert list(filtered["jname"]) == ["J0000+0000"]


class TestApplyPmOverrides:

    def _write(self, tmp_path, rows):
        overrides = tmp_path / "overrides.csv"
        overrides.write_text(
            "jname,pmra_masyr,pmra_err_masyr,pmdec_masyr,pmdec_err_masyr,method,ref,notes\n" + rows
        )
        return overrides

    def test_overrides_filled_rows_and_ignores_todo_rows(self, tmp_path):
        overrides = self._write(
            tmp_path,
            "J0023+0923,1.0,0.1,2.0,0.2,timing,abc+99,radio timing\n"
            "J0006+1834,,,,,,,still to compile\n",
        )
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        result = apply_pm_overrides(df, overrides_path=overrides)

        overridden = result[result["jname"] == "J0023+0923"].iloc[0]
        assert overridden["pmra_masyr"] == pytest.approx(1.0)
        assert overridden["pmdec_err_masyr"] == pytest.approx(0.2)
        assert overridden["pmra_ref"] == overridden["pmdec_ref"] == "abc+99"
        assert overridden["pm_method"] == "timing"

        untouched = result[result["jname"] == "J0006+1834"].iloc[0]
        original = df[df["jname"] == "J0006+1834"].iloc[0]
        assert untouched["pmra_ref"] == original["pmra_ref"]
        assert pd.isna(untouched["pm_method"])

    def test_method_sets_provenance(self, tmp_path):
        """
        Annika's 2026-11-19 literature search turned up optical PMs (PPMXL,
        UCAC4) as well as timing/VLBI ones. Optical ones are still
        measurements of the companion, so they must not count as
        independent even though their ref isn't in OPTICAL_PM_REFERENCES.
        """
        overrides = self._write(
            tmp_path,
            "J0000+0000,10.0,0.1,-5.0,0.1,optical,Roeser et al. (2010),\n"
            "J0000+0001,10.0,0.1,-5.0,0.1,VLBI,Ding et al. (2020b),\n",
        )
        matches = pd.DataFrame(
            {
                "jname": ["J0000+0000", "J0000+0001", "J0000+0002"],
                "pmra_masyr": [0.0] * 3, "pmra_err_masyr": [0.1] * 3,
                "pmdec_masyr": [0.0] * 3, "pmdec_err_masyr": [0.1] * 3,
                "pmra_ref": ["jkc+18"] * 3, "pmdec_ref": ["jkc+18"] * 3,
                "pmra": [10.0] * 3, "pmra_error": [0.1] * 3,
                "pmdec": [-5.0] * 3, "pmdec_error": [0.1] * 3,
            }
        )
        result = confirm_proper_motion(apply_pm_overrides(matches, overrides_path=overrides))

        assert list(result["pm_provenance"]) == ["optical", "pulsar", "optical"]
        assert list(result["pm_match"]) == [True, True, False]
        assert list(result["pm_match_independent"]) == [False, True, False]

    def test_missing_method_raises(self, tmp_path):
        overrides = self._write(tmp_path, "J0023+0923,1.0,0.1,2.0,0.2,,abc+99,\n")
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        with pytest.raises(ValueError, match="J0023\\+0923"):
            apply_pm_overrides(df, overrides_path=overrides)

    def test_bundled_overrides_file_loads(self):
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        assert len(apply_pm_overrides(df)) == len(df)


class TestFilterInGlobular:

    def test_removes_known_globular_cluster_pulsar(self):
        """
        globular_test_long.csv has one pulsar in a globular cluster
        (J2140-2310B, a real entry in gc_pulsar_names.csv) and one that
        isn't (J0023+0923); only the latter should remain.
        """
        df = read_atnf_long_with_errors(FIXTURES / "globular_test_long.csv")
        filtered = filter_in_globular(df)
        assert list(filtered["jname"]) == ["J0023+0923"]

    def test_removes_pulsars_atnf_associates_with_a_globular_cluster(self):
        """
        gc_pulsar_names.csv misses some cluster pulsars (e.g. 47 Tuc U),
        but ATNF's ASSOC column flags them as GC.
        """
        df = pd.DataFrame(
            {
                "jname": ["J0024-7204U", "J1012+5307", "J1302-6350"],
                "assoc": ["GC", pd.NA, "GRS"],
            }
        )
        assert list(filter_in_globular(df, gc_names=set())["jname"]) == ["J1012+5307", "J1302-6350"]
        assert len(filter_in_globular(df, gc_names=set(), use_assoc=False)) == 3


class TestKnownCompanions:

    def _catalogue(self):
        return pd.DataFrame(
            {
                "jname": ["J1302-6350", "J1012+5307"],
                "bname": ["B1259-63", pd.NA],
                "raj_deg": [195.7, 153.1],
                "decj_deg": [-63.8, 53.1],
                "pmra_masyr": [-7.01, 2.6],
                "pmdec_masyr": [-0.53, -25.5],
                "posepoch_mjd": [57000.0, 55000.0],
            }
        )

    @pytest.mark.filterwarnings("ignore:.*known-companions list")
    def test_bundled_list_has_j0435_from_its_paper(self):
        """
        J0435+3233 isn't in ATNF v2.9.0; its timing values are from Yang et
        al. 2026 (arXiv:2608.01227), Table 1. J2010+5845 was a typo for
        J0210+5845, so that name appears only once.
        """
        known = load_known_companions().set_index("name")
        assert "J2010+5845" not in known.index
        assert list(load_known_companions()["name"]).count("J0210+5845") == 1
        j0435 = add_known_companions(self._catalogue(), known=known.reset_index()).set_index("jname").loc["J0435+3233"]
        assert j0435["raj_deg"] == pytest.approx(15 * (4 + 35 / 60 + 33.760877 / 3600))
        assert j0435["decj_deg"] == pytest.approx(32 + 33 / 60 + 7.93339 / 3600)
        assert (j0435["pmra_masyr"], j0435["pmdec_masyr"]) == (1.31, -3.2)
        assert j0435["posepoch_mjd"] == 59997.5
        assert j0435["pm_method"] == "timing"
        assert not j0435["in_input_catalogue"]
        assert np.isfinite(j0435["gl_deg"])

    def test_marks_by_jname_or_bname_and_overrides_values(self, tmp_path):
        known = tmp_path / "known.csv"
        known.write_text(
            "name,pmra_masyr,pmra_err_masyr,pmdec_masyr,pmdec_err_masyr,pm_method,ref\n"
            "B1259-63,-7.1,0.1,-0.4,0.1,VLBI,a paper\n"
        )
        result = add_known_companions(self._catalogue(), known_path=str(known)).set_index("jname")
        assert result.loc["J1302-6350", "forced_query"]
        assert not result.loc["J1012+5307", "forced_query"]
        assert result.loc["J1302-6350", "pmra_masyr"] == -7.1
        assert result.loc["J1302-6350", "pm_method"] == "vlbi"
        assert result.loc["J1012+5307", "pmra_masyr"] == 2.6

    def test_unknown_pulsar_without_position_is_skipped_with_warning(self, tmp_path):
        known = tmp_path / "known.csv"
        known.write_text("name\nJ9999+9999\n")
        with pytest.warns(UserWarning, match="J9999\\+9999"):
            result = add_known_companions(self._catalogue(), known_path=str(known))
        assert len(result) == 2

    def test_proper_motion_needs_a_method(self, tmp_path):
        known = tmp_path / "known.csv"
        known.write_text("name,pmra_masyr,pmdec_masyr\nJ1012+5307,1,2\n")
        with pytest.raises(ValueError, match="pm_method"):
            add_known_companions(self._catalogue(), known_path=str(known))


class TestPositionOnlyAndExpandingSearch:

    def _record_radii(self, monkeypatch, found_at=None):
        calls = []

        def fake(jname, raj, decj, pmra, pmdec, posepoch, radius_arcsec=1.0, **kwargs):
            calls.append((jname, radius_arcsec, pmra, pmdec))
            if found_at is not None and radius_arcsec >= found_at:
                return pd.DataFrame({"source_id": [1, 2], "offset_arcsec": [radius_arcsec * 0.9, radius_arcsec * 0.5]})
            return pd.DataFrame()

        monkeypatch.setattr(eliminating_module, "psr_to_gaia", fake)
        return calls

    def test_pulsar_without_pm_is_searched_position_only_with_wider_radius(self, monkeypatch):
        calls = self._record_radii(monkeypatch, found_at=0.0)
        release = GaiaRelease("drx", "t", epoch_jyear=2016.0, baseline_yr=1.0)
        df = pd.DataFrame(
            {
                "jname": ["J0045-7319"],
                "raj_deg": [11.4],
                "decj_deg": [-73.3],
                "pmra_masyr": [np.nan],
                "pmdec_masyr": [np.nan],
                "posepoch_mjd": [Time(2006.0, format="jyear").mjd],
            }
        )
        result = get_matches(df, gaia_release=release, no_pm_assumed_masyr=30.0)
        (_, radius, pmra, pmdec), = calls
        assert radius == pytest.approx(1.0 + 30.0 * 10.0 / 1000.0)
        assert (pmra, pmdec) == (0.0, 0.0)
        assert result["position_only"].all()
        assert result["search_radius_arcsec"].iloc[0] == pytest.approx(1.3)

    def test_forced_pulsar_expands_until_something_is_found(self, monkeypatch):
        calls = self._record_radii(monkeypatch, found_at=10.0)
        df = pd.DataFrame(
            {
                "jname": ["J0210+5845", "J1012+5307"],
                "raj_deg": [32.7, 153.1],
                "decj_deg": [58.8, 53.1],
                "pmra_masyr": [-1.1, 2.6],
                "pmdec_masyr": [-0.5, -25.5],
                "posepoch_mjd": [58910.0, 55000.0],
                "forced_query": [True, False],
            }
        )
        result = get_matches(df, expand_radii_arcsec=(3.0, 10.0, 30.0))
        assert calls == [
            ("J0210+5845", 1.0, -1.1, -0.5),
            ("J0210+5845", 3.0, -1.1, -0.5),
            ("J0210+5845", 10.0, -1.1, -0.5),
            ("J1012+5307", 1.0, 2.6, -25.5),
        ]
        assert set(result["jname"]) == {"J0210+5845"}
        assert (result["search_radius_arcsec"] == 10.0).all()
        assert (result["nearest_offset_arcsec"] == 5.0).all()
        assert not result["position_only"].any()


    def test_known_separation_reaches_past_closer_stars(self, monkeypatch):
        radii = []

        def fake(jname, *args, radius_arcsec=1.0, **kwargs):
            radii.append(radius_arcsec)
            return pd.DataFrame({"source_id": [1, 2], "offset_arcsec": [5.1, 15.9]})

        monkeypatch.setattr(eliminating_module, "psr_to_gaia", fake)
        df = pd.DataFrame({"jname": ["J0210+5845"], "raj_deg": [32.7], "decj_deg": [58.8], "pmra_masyr": [-1.1],
                           "pmdec_masyr": [-0.5], "posepoch_mjd": [58910.0], "forced_query": [True],
                           "companion_sep_arcsec": [15.8]})
        result = get_matches(df)
        assert radii == [pytest.approx(16.8)]
        assert result["at_known_separation"].tolist() == [False, True]


class TestAddBinaryParams:

    def test_median_companion_mass_matches_atnf(self):
        """
        ATNF v2.9.0 MEDMASS (pulsar 1.35 Msun, i = 60 deg) for J1012+5307,
        J0437-4715 and B1259-63, checked via psrqpy on 2026-12-01.
        """
        df = pd.DataFrame(
            {
                "pb_d": [0.604673, 5.741046, 1236.724526],
                "a1_lts": [0.581818, 3.366715, 1296.27448],
                "ecc": [np.nan, 1.9e-5, 0.87],
            }
        )
        result = add_binary_params(df)
        np.testing.assert_allclose(result["companion_mass_msun"], [0.124641, 0.163681, 4.139869], rtol=1e-4)
        assert (result["companion_mass_incl_deg"] == 60.0).all()

    def test_no_orbit_gives_nan(self):
        result = add_binary_params(pd.DataFrame({"pb_d": [17000.0, np.nan], "a1_lts": [np.nan, 1.0]}))
        assert result["companion_mass_msun"].isna().all()


class TestAddBinarityFlags:

    def test_flags_and_missing_columns(self):
        df = pd.DataFrame(
            {
                "ruwe": [1.0, 2.0, 1.0, np.nan],
                "astrometric_excess_noise_sig": [0.0, 0.0, 28.0, np.nan],
                "non_single_star": [0, 0, 0, np.nan],
            }
        )
        result = add_binarity_flags(df)
        assert list(result["high_ruwe"].astype(object)) == [False, True, False, pd.NA]
        assert list(result["binarity_hint"].astype(object)) == [False, True, True, pd.NA]
        assert add_binarity_flags(pd.DataFrame({"ruwe": [1.0]}))["gaia_non_single_star"].isna().all()


class TestConfirmProperMotion:

    def _synthetic_matches(self):
        return pd.DataFrame(
            {
                "jname": ["J0000+0000", "J0000+0000"],
                "source_id": [111, 222],
                "pmra_masyr": [10.0, 10.0],
                "pmra_err_masyr": [0.1, 0.1],
                "pmdec_masyr": [-5.0, -5.0],
                "pmdec_err_masyr": [0.1, 0.1],
                "pmra": [10.05, 20.0],
                "pmra_error": [0.1, 0.1],
                "pmdec": [-5.05, 5.0],
                "pmdec_error": [0.1, 0.1],
            }
        )

    def test_flags_agreeing_and_disagreeing_proper_motion(self):
        result = confirm_proper_motion(self._synthetic_matches(), n_sigma=3.0)

        agreeing = result[result["source_id"] == 111].iloc[0]
        disagreeing = result[result["source_id"] == 222].iloc[0]

        assert agreeing["pm_match"]
        assert not disagreeing["pm_match"]


    def test_flags_optical_proper_motions_as_not_independent(self):
        """
        Found by auditing the 2026-09 full run: for 7 of the 13 pm_match
        pulsars, ATNF's proper motion came from optical measurements of the
        companion itself (e.g. jkc+18 = Jennings et al. 2018's Gaia DR2
        values), so Gaia agreement with it is circular.
        """
        matches = pd.concat([self._synthetic_matches().iloc[[0]]] * 4, ignore_index=True)
        matches["pmra_ref"] = ["rhc+16", "jkc+18", "*", "gaia18"]
        matches["pmdec_ref"] = ["rhc+16", "jkc+18", "*", "rhc+16"]
        result = confirm_proper_motion(matches)

        assert result["pm_match"].all()
        assert list(result["pm_provenance"]) == ["pulsar", "optical", "unknown", "optical"]
        assert list(result["pm_match_independent"]) == [True, False, False, False]

    def test_no_pulsar_pm_gives_provenance_none_and_no_match(self):
        df = self._synthetic_matches()
        df[["pmra_masyr", "pmdec_masyr", "pmra_err_masyr", "pmdec_err_masyr"]] = np.nan
        result = confirm_proper_motion(df)
        assert (result["pm_provenance"] == "none").all()
        assert not result["pm_match"].any()

    def test_provenance_unknown_without_reference_columns(self):
        result = confirm_proper_motion(self._synthetic_matches())
        assert (result["pm_provenance"] == "unknown").all()
        assert not result["pm_match_independent"].any()


    def test_systematic_floor_and_orbital_term_loosen_the_test(self):
        """
        A tiny-error Gaia PM (e.g. a bright Be-star companion) can disagree
        with the pulsar's PM by many formal sigma purely because of Gaia
        systematics or the companion's orbital motion. Extra terms added in
        quadrature should loosen the test, while the formal significance is
        kept for reference.
        """
        matches = self._synthetic_matches().iloc[[0]].copy()
        matches["pmdec"] = -5.0 + 0.2  # 0.2 mas/yr off, vs ~0.14 combined formal error
        matches["pmdec_error"] = 0.01
        matches["pmdec_err_masyr"] = 0.01

        formal = confirm_proper_motion(matches).iloc[0]
        assert not formal["pm_match"]
        assert formal["pm_sigma_dec"] == pytest.approx(formal["pm_sigma_dec_formal"])

        with_floor = confirm_proper_motion(matches, gaia_pm_systematic_masyr=0.1).iloc[0]
        assert with_floor["pm_match"]
        assert with_floor["pm_sigma_dec_formal"] == pytest.approx(formal["pm_sigma_dec_formal"])

        matches["pm_orbital_masyr"] = 0.1
        assert confirm_proper_motion(matches).iloc[0]["pm_match"]
        matches["pm_orbital_masyr"] = np.nan  # no orbit known -> no loosening
        assert not confirm_proper_motion(matches).iloc[0]["pm_match"]


class TestAddOrbitalPmTerm:

    def _orbit(self, **overrides):
        row = {
            "parallax": 1.0,
            "parallax_error": 0.0,
            "a1_lts": _AU_LTS,  # pulsar orbit: a_p sin i = 1 AU
            "companion_mass_incl_deg": 90.0,
            "companion_mass_msun": 1.35,  # equal masses -> a_c = a_p = 1 AU
            "ecc": 0.0,
            "pb_days": 365.25 * 100,
        }
        row.update(overrides)
        return pd.DataFrame([row])

    def test_long_period_limited_by_peak_orbital_speed(self):
        # P = 100 yr >> T: the bias is just the orbital speed, 2 pi a / P.
        result = add_orbital_pm_term(self._orbit(), gaia_baseline_yr=2.84).iloc[0]
        assert result["pm_orbital_masyr"] == pytest.approx(2 * np.pi * 1.0 / 100)

    def test_short_period_averages_out(self):
        # P = 1 day << T: the orbit averages out, bounded by 18 alpha P / T^2.
        result = add_orbital_pm_term(self._orbit(pb_days=1.0), gaia_baseline_yr=2.84).iloc[0]
        assert result["pm_orbital_masyr"] == pytest.approx(18 * 1.0 * (1 / 365.25) / 2.84**2)

    def test_period_near_baseline_limited_by_window(self):
        # P = 3 yr ~ T: neither the peak speed nor the periodic bound is tightest.
        result = add_orbital_pm_term(self._orbit(pb_days=3 * 365.25), gaia_baseline_yr=2.84).iloc[0]
        assert result["pm_orbital_masyr"] == pytest.approx(3 * 1.0 / 2.84)

    def test_uses_near_side_of_parallax(self):
        result = add_orbital_pm_term(self._orbit(parallax=1.0, parallax_error=0.5)).iloc[0]
        assert result["pm_orbital_masyr"] == pytest.approx(2 * np.pi * 2.0 / 100)

    def test_missing_orbit_or_unusable_parallax_gives_nan(self):
        assert np.isnan(add_orbital_pm_term(self._orbit(pb_days=np.nan)).iloc[0]["pm_orbital_masyr"])
        assert np.isnan(
            add_orbital_pm_term(self._orbit(parallax=-1.0, parallax_error=0.1)).iloc[0]["pm_orbital_masyr"]
        )

    def test_msp_orbit_is_negligible(self):
        """PSR J1012+5307's real orbit: P = 0.6 d, A1 = 0.58 lt-s, M_c = 0.125."""
        msp = self._orbit(
            parallax=1.745, parallax_error=0.0, a1_lts=0.5818, companion_mass_incl_deg=60.0,
            companion_mass_msun=0.1246, ecc=0.0, pb_days=0.6047,
        )
        assert add_orbital_pm_term(msp).iloc[0]["pm_orbital_masyr"] < 0.05


_AU_LTS = 499.005


class TestAddGaiaDistance:

    def test_prefers_parallax_inverse_and_falls_back_to_gspphot(self):
        """
        GSP-Phot assumes a normal single star, so it can be badly wrong for
        white-dwarf companions (PSR J0337+1715: gspphot ~10.9 kpc vs. ~1.8 kpc
        from parallax). Parallax must win whenever it's positive; GSP-Phot is
        only a backup for a missing or non-positive parallax.
        """
        matches = pd.DataFrame(
            {
                "parallax": [2.0, 0.5416, -0.1, np.nan],
                "parallax_error": [0.1, 0.1951, 0.5, np.nan],
                "distance_gspphot": [np.nan, 10929.4, 900.0, 1200.0],
                "distance_gspphot_lower": [np.nan, 10855.6, 850.0, 1100.0],
                "distance_gspphot_upper": [np.nan, 10999.3, 950.0, 1300.0],
            }
        )
        result = add_gaia_distance(matches)

        no_gspphot, both, negative_parallax, no_parallax = (result.iloc[i] for i in range(4))
        assert no_gspphot["distance_method"] == "parallax_inverse"
        assert no_gspphot["gaia_distance_pc"] == pytest.approx(500.0)
        assert both["distance_method"] == "parallax_inverse"
        assert both["gaia_distance_pc"] == pytest.approx(1000.0 / 0.5416)
        assert negative_parallax["distance_method"] == "gspphot"
        assert negative_parallax["gaia_distance_pc"] == pytest.approx(900.0)
        assert no_parallax["distance_method"] == "gspphot"
        assert no_parallax["gaia_distance_pc"] == pytest.approx(1200.0)

    def test_flags_but_keeps_low_and_negative_significance_parallax(self):
        """
        Found via a real full-catalogue run: PSR J1543-5149's match had a
        noisy parallax that inverted to a physically meaningless -56089 pc.
        Rather than dropping such rows, add_gaia_distance() should flag them
        (via low_parallax_significance) so they stay on record to revisit
        with future Gaia data releases or other optical surveys.
        """
        matches = pd.DataFrame(
            {
                "parallax": [2.0, -0.05, 1.0],
                "parallax_error": [0.1, 0.9, 5.0],
                "distance_gspphot": [np.nan, np.nan, np.nan],
                "distance_gspphot_lower": [np.nan, np.nan, np.nan],
                "distance_gspphot_upper": [np.nan, np.nan, np.nan],
            }
        )
        result = add_gaia_distance(matches, min_parallax_significance=3.0)

        good, negative, low_sig = result.iloc[0], result.iloc[1], result.iloc[2]
        assert not good["low_parallax_significance"]
        assert negative["low_parallax_significance"]
        assert low_sig["low_parallax_significance"]
        # Flagged rows are kept, not dropped, with their (possibly nonsensical) distance intact.
        assert len(result) == 3
        assert negative["gaia_distance_pc"] < 0


class TestAddTransverseVelocity:

    def test_matches_published_velocity_for_j1012plus5307(self):
        """
        PSR J1012+5307's transverse velocity is published as 82 km/s
        (Jennings et al. 2018, Table 2, v_perp,pi) from their Gaia DR2
        proper motion and distance. Feeding those same published inputs in
        should reproduce that value, as an independent check of the
        4.74047-km/s-per-(mas/yr * kpc) formula.
        """
        matches = pd.DataFrame(
            {
                "pmra": [2.98],
                "pmra_error": [0.52],
                "pmdec": [-26.94],
                "pmdec_error": [0.63],
                "gaia_distance_pc": [640.0],
                "gaia_distance_lower_pc": [570.0],
                "gaia_distance_upper_pc": [1060.0],
            }
        )
        result = add_transverse_velocity(matches)

        assert result["transverse_velocity_kms"].iloc[0] == pytest.approx(82.0, rel=0.02)


class TestAddDmDistance:

    def test_matches_published_vlbi_distance_for_j2222_0137(self):
        """
        PSR J2222-0137's distance has been independently measured via VLBI
        parallax at 267.3 +/- 1.2 pc (Guo et al. 2021). The YMW16 DM-distance
        computed here should land in the same ballpark (DM-distance methods
        are typically only good to ~20%, so this isn't a tight tolerance).
        """
        pytest.importorskip("pygedm")

        matches = pd.DataFrame(
            {"gl_deg": [62.018572], "gb_deg": [-46.075389], "dm": [3.2826]}
        )
        result = add_dm_distance(matches)

        assert result["dm_distance_pc"].iloc[0] == pytest.approx(267.3, rel=0.2)


class TestTwoPasses:

    def test_combine_flags_all_source_only(self):
        big = 4295806720123456789  # must survive exactly (no float round trip)
        main = pd.DataFrame({"jname": ["A", "B"], "source_id": [1, 2], "ra": [10.0, 20.0],
                             "offset_arcsec": [0.5, 0.2]})
        extra = pd.DataFrame({"jname": ["A", "A", "C"], "source_id": [1, big, 4], "ra": [99.0, 11.0, 30.0],
                              "offset_arcsec": [0.5, 0.1, 0.3], "quality_flag": [7, 8, 9]})
        out = eliminating_module.combine_passes(main, extra).set_index("source_id")
        assert set(out.index) == {1, 2, big, 4}
        assert out["all_source_only"].to_dict() == {1: False, 2: False, big: True, 4: True}
        assert out["found_in_all_source"].to_dict() == {1: True, 2: False, big: True, 4: True}
        assert out.loc[1, "ra"] == 10.0 and out.loc[1, "quality_flag"] == 7
        assert out.loc[1, "nearest_offset_arcsec"] == 0.1

    def test_array_cells_become_text(self):
        df = pd.DataFrame({"a": [1, 1]})
        df["ids"] = [np.ma.array([5, 6]), np.ma.array([5, 6])]
        out = eliminating_module._lists_to_text(df)
        assert out["ids"].tolist() == ["5 6", "5 6"]
        assert len(out.drop_duplicates()) == 1

    def test_combine_handles_empty_passes(self):
        one = pd.DataFrame({"jname": ["A"], "source_id": [1], "offset_arcsec": [0.5]})
        combine = eliminating_module.combine_passes
        assert combine(one, pd.DataFrame())["all_source_only"].tolist() == [False]
        assert combine(pd.DataFrame(), one)["all_source_only"].tolist() == [True]
        assert len(combine(pd.DataFrame(), pd.DataFrame())) == 0

    def test_extras_fill_gaps_without_replacing(self, monkeypatch):
        def fake(query):
            if "all_source_flags" in query:
                return pd.DataFrame({"source_id": [1, 2], "in_gaia_source": [True, False],
                                     "non_single_star": [0, 1], "has_epoch_astrometry": [True, True],
                                     "has_epoch_photometry": [True, True], "has_epoch_rv": [False, False]})
            return pd.DataFrame({"source_id": [1, 2], "phot_g_mean_mag": [99.0, 19.0],
                                 "phot_bp_mean_mag": [1.0, 2.0], "phot_rp_mean_mag": [1.0, 2.0],
                                 "bp_rp": [0.0, 0.0]})
        monkeypatch.setattr(eliminating_module, "_run_adql", fake)
        df = pd.DataFrame({"source_id": [1, 2], "phot_g_mean_mag": [15.0, np.nan]})
        out = eliminating_module.add_gaia_extras(df, gaia_release="dr4")
        assert out["phot_g_mean_mag"].tolist() == [15.0, 19.0]
        assert out["non_single_star"].tolist() == [0, 1]
        assert list(eliminating_module.add_gaia_extras(df, gaia_release="dr3").columns) == list(df.columns)

    def test_warns_on_wrong_reference_epoch(self):
        release = eliminating_module.get_gaia_release("dr4")
        with pytest.warns(UserWarning, match="ref_epoch"):
            eliminating_module._check_ref_epoch(pd.DataFrame({"ref_epoch": [2016.0]}), release)

    def test_pipeline_runs_both_passes_with_separate_checkpoints(self, tmp_path, monkeypatch):
        def fake(jname, *args, gaia_release=None, **kwargs):
            ids = [1, 2] if "all_source" in gaia_release.table else [1]
            return pd.DataFrame({"source_id": ids, "parallax": 1.0, "parallax_error": 0.1, "pmra": 0.0,
                                 "pmra_error": 0.1, "pmdec": 0.0, "pmdec_error": 0.1,
                                 "offset_arcsec": [0.1 * i for i in ids]})
        monkeypatch.setattr(eliminating_module, "psr_to_gaia", fake)
        monkeypatch.setattr(eliminating_module, "add_gaia_extras", lambda df, **kwargs: df)
        checkpoint = tmp_path / "check.csv"
        out = eliminating_module.matching_pipeline(
            str(FIXTURES / "small_atnf_known_binary.csv"), str(tmp_path / "out.csv"), gaia_release="dr4",
            checkpoint_file=str(checkpoint), include_dm_distance=False, include_orbital_pm=False,
            force_known_companions=False)
        assert out.set_index("source_id")["all_source_only"].to_dict() == {1: False, 2: True}
        assert set(out["gaia_release"]) == {"dr4"}
        assert (tmp_path / "check.csv.all_source.csv").exists()

    def test_login_retries_dropped_connection(self, tmp_path, monkeypatch):
        import http.client
        path = tmp_path / "credentials"
        path.write_text("user\npassword\n")
        path.chmod(0o600)
        calls = []

        def flaky(credentials_file):
            calls.append(credentials_file)
            if len(calls) == 1:
                raise http.client.RemoteDisconnected("closed")

        monkeypatch.setattr(eliminating_module.Gaia, "login", flaky)
        monkeypatch.setattr(eliminating_module.time, "sleep", lambda seconds: None)
        eliminating_module.gaia_login(str(path))
        assert len(calls) == 2

    def test_login_refuses_readable_credentials(self, tmp_path):
        path = tmp_path / "credentials"
        path.write_text("user\npassword\n")
        path.chmod(0o644)
        with pytest.raises(PermissionError):
            eliminating_module.gaia_login(str(path))


class TestPropagation:

    def test_ra_motion_includes_cos_dec(self, monkeypatch):
        seen = []
        def fake(coord, radius_arcsec, table_name=None):
            seen.append(coord)
            return pd.DataFrame()
        monkeypatch.setattr(eliminating_module, "_run_cone_search", fake)
        epoch = Time(2007.5, format="jyear").mjd
        eliminating_module.psr_to_gaia("X", 100.0, 60.0, 100.0, 0.0, epoch, gaia_release="dr4")
        # 10 yr at 100 mas/yr is 1" on the sky, which is 2" in RA at dec 60.
        assert (seen[0].ra.deg - 100.0) * 3600 == pytest.approx(2.0, rel=1e-6)


class TestPsrToGaiaRetry:

    def test_retries_on_transient_error_then_succeeds(self, monkeypatch):
        """
        psr_to_gaia() should retry a transient request failure (e.g. the live
        HTTP 500 the Gaia archive returned during Phase 1 development) and
        succeed once the underlying query stops failing.
        """
        call_count = {"n": 0}

        def flaky_cone_search_async(coordinate, radius, **kwargs):
            call_count["n"] += 1
            if call_count["n"] < 3:
                raise requests.exceptions.HTTPError("Error 500: null")
            job = MagicMock()
            job.get_results.return_value = Table({"source_id": [123]})
            return job

        monkeypatch.setattr(eliminating_module.Gaia, "cone_search", flaky_cone_search_async)
        monkeypatch.setattr(eliminating_module.time, "sleep", lambda seconds: None)

        result = psr_to_gaia("J0000+0000", 0.0, 0.0, 0.0, 0.0, 55000.0, max_retries=5)

        assert call_count["n"] == 3
        assert list(result["source_id"]) == [123]

    def test_raises_after_exhausting_retries(self, monkeypatch):
        def always_fails(coordinate, radius, **kwargs):
            raise requests.exceptions.HTTPError("Error 500: null")

        monkeypatch.setattr(eliminating_module.Gaia, "cone_search", always_fails)
        monkeypatch.setattr(eliminating_module.time, "sleep", lambda seconds: None)

        with pytest.raises(requests.exceptions.HTTPError):
            psr_to_gaia("J0000+0000", 0.0, 0.0, 0.0, 0.0, 55000.0, max_retries=3)

    def test_treats_a_hang_as_a_retryable_failure(self, monkeypatch):
        """
        Found via a real full-catalogue run: astroquery's Gaia client has no
        built-in request timeout, so a stalled server-side job hung a query
        forever (an ESTABLISHED connection sitting at 0% CPU for over an
        hour). psr_to_gaia() should bound each attempt with
        query_timeout_seconds and treat a hang the same as any other
        retryable failure, not block indefinitely.
        """

        def hangs(coord, radius_arcsec, table_name=None):
            real_time.sleep(0.5)
            return pd.DataFrame({"source_id": [1]})

        monkeypatch.setattr(eliminating_module, "_run_cone_search", hangs)
        # Note: can't monkeypatch eliminating_module.time.sleep to skip backoff
        # here, as in the other retry tests -- eliminating_module.time IS the
        # process-wide `time` module (import aliasing doesn't create a
        # separate copy), so doing that would also neuter hangs()'s own
        # real_time.sleep() call above. Use a tiny backoff instead.

        with pytest.raises(FutureTimeoutError):
            psr_to_gaia(
                "J0000+0000",
                0.0,
                0.0,
                0.0,
                0.0,
                55000.0,
                max_retries=2,
                backoff_base_seconds=0.01,
                query_timeout_seconds=0.1,
            )


class TestHungQueries:

    def test_dropped_connection_is_retried(self, monkeypatch):
        import http.client
        calls = []

        def flaky(coord, radius_arcsec, table_name=None):
            calls.append(1)
            if len(calls) == 1:
                raise http.client.RemoteDisconnected("closed")
            return pd.DataFrame()

        monkeypatch.setattr(eliminating_module, "_run_cone_search", flaky)
        monkeypatch.setattr(eliminating_module.time, "sleep", lambda seconds: None)
        eliminating_module.psr_to_gaia("X", 10.0, 10.0, 0.0, 0.0, 57000.0)
        assert len(calls) == 2

    def test_hung_queries_do_not_block_later_ones(self):
        import threading
        release = threading.Event()
        for _ in range(8):
            eliminating_module._submit_query(release.wait)
        assert eliminating_module._submit_query(lambda: 42).result(timeout=2) == 42
        release.set()


class TestGaiaReleases:

    def test_dr3_is_default_and_complete(self):
        release = get_gaia_release()
        assert release.name == "dr3"
        assert release.table == "gaiadr3.gaia_source"
        assert release.epoch_jyear == 2016.0

    def test_refuses_release_with_unconfirmed_epoch(self):
        """
        A release whose reference epoch isn't confirmed from ESA's docs
        must be refused, not defaulted: guessing would silently shift every
        search position by PM x epoch error.
        """
        with pytest.raises(ValueError, match="epoch_jyear"):
            get_gaia_release(GaiaRelease("drx", "gaiadrx.gaia_source", baseline_yr=1.0))
        with pytest.raises(ValueError, match="unknown Gaia release"):
            get_gaia_release("dr9")

    def test_dr4_values_from_esa(self):
        release = get_gaia_release("dr4")
        assert release.epoch_jyear == 2017.5
        assert release.baseline_yr == 5.49

    def test_release_output_paths_are_per_release(self):
        paths = release_output_paths(GaiaRelease("drx", "t", epoch_jyear=2016.0, baseline_yr=1.0))
        assert paths == {
            "results": "full_crossmatch_drx_results.csv",
            "checkpoint": "full_crossmatch_drx_checkpoint.csv",
        }

    def test_psr_to_gaia_uses_release_table_and_epoch(self, monkeypatch):
        captured = {}

        def fake_cone_search(coord, radius_arcsec, table_name=None):
            captured["dec"] = coord.dec.deg
            captured["table"] = table_name
            return pd.DataFrame({"source_id": [1]})

        monkeypatch.setattr(eliminating_module, "_run_cone_search", fake_cone_search)
        release = GaiaRelease("drx", "gaiadrx.gaia_source", epoch_jyear=2017.0, baseline_yr=1.0)
        posepoch_mjd = Time(2016.0, format="jyear").mjd

        # 1000 mas/yr = 1 arcsec/yr, propagated 1 yr from 2016.0 to 2017.0.
        psr_to_gaia("J0000+0000", 0.0, 0.0, 0.0, 1000.0, posepoch_mjd, gaia_release=release)

        assert captured["table"] == "gaiadrx.gaia_source"
        assert captured["dec"] * 3600 == pytest.approx(1.0, rel=1e-6)


class TestRateLimit:

    @staticmethod
    def _rate_limited():
        return requests.exceptions.HTTPError(
            "Error 429:\nmaximum number of jobs allowed per user in the queue (50)"
        )

    def test_waits_out_429_without_using_retries(self, monkeypatch):
        """
        Seen 2026-11-13: after a bout of timeouts, the Gaia archive answered
        HTTP 429 (anonymous users get 50 queued jobs) for several minutes.
        That's not this pulsar's fault, so it shouldn't count toward
        max_retries; wait longer and try again.
        """
        calls = {"n": 0}
        sleeps = []

        def fake_cone_search(coord, radius_arcsec, table_name=None):
            calls["n"] += 1
            if calls["n"] <= 3:
                raise self._rate_limited()
            return pd.DataFrame({"source_id": [7]})

        monkeypatch.setattr(eliminating_module, "_run_cone_search", fake_cone_search)
        monkeypatch.setattr(eliminating_module.time, "sleep", sleeps.append)

        result = psr_to_gaia(
            "J0000+0000", 0.0, 0.0, 0.0, 0.0, 55000.0, max_retries=1, rate_limit_wait_seconds=42.0
        )

        assert list(result["source_id"]) == [7]
        assert sleeps == [42.0, 42.0, 42.0]

    def test_persistent_429_stops_the_run_instead_of_failing_pulsars(self, tmp_path, monkeypatch):
        def always_rate_limited(coord, radius_arcsec, table_name=None):
            raise self._rate_limited()

        monkeypatch.setattr(eliminating_module, "_run_cone_search", always_rate_limited)
        monkeypatch.setattr(eliminating_module.time, "sleep", lambda seconds: None)
        checkpoint_file = tmp_path / "checkpoint.csv"
        df = pd.DataFrame(
            {
                "jname": ["J0000+0000"], "raj_deg": [0.0], "decj_deg": [0.0],
                "pmra_masyr": [0.0], "pmdec_masyr": [0.0], "posepoch_mjd": [55000.0],
            }
        )

        with pytest.raises(GaiaRateLimitError):
            get_matches(df, checkpoint_file=str(checkpoint_file), max_rate_limit_waits=2)

        assert not Path(f"{checkpoint_file}.failed").exists()

    def test_other_http_errors_are_not_rate_limits(self):
        assert not eliminating_module._is_rate_limited(requests.exceptions.HTTPError("Error 500: null"))
        assert eliminating_module._is_rate_limited(self._rate_limited())


class TestGetMatchesCheckpointing:

    def _pulsar_df(self):
        return pd.DataFrame(
            {
                "jname": ["J0000+0000", "J0001+0000"],
                "raj_deg": [0.0, 0.1],
                "decj_deg": [0.0, 0.1],
                "pmra_masyr": [0.0, 0.0],
                "pmdec_masyr": [0.0, 0.0],
                "posepoch_mjd": [55000.0, 55000.0],
            }
        )

    def test_resumes_without_requerying_already_completed_pulsars(self, tmp_path, monkeypatch):
        """
        If get_matches() is interrupted partway through by something other
        than a Gaia request failure (e.g. the process being killed -- a
        request failure is instead handled by the skip-and-continue behavior
        tested below, and no longer aborts the run), a second call with the
        same checkpoint_file should skip the pulsar already recorded as done
        and only query the remaining one.
        """
        calls = []

        def crash_on_second_pulsar(jname, *args, **kwargs):
            calls.append(jname)
            if jname == "J0001+0000":
                raise KeyboardInterrupt()
            return pd.DataFrame({"source_id": [1], "jname_echo": [jname]})

        checkpoint_file = tmp_path / "checkpoint.csv"
        monkeypatch.setattr(eliminating_module, "psr_to_gaia", crash_on_second_pulsar)

        with pytest.raises(KeyboardInterrupt):
            get_matches(self._pulsar_df(), checkpoint_file=str(checkpoint_file), max_retries=1)

        assert calls == ["J0000+0000", "J0001+0000"]

        calls.clear()

        def succeeds(jname, *args, **kwargs):
            calls.append(jname)
            return pd.DataFrame({"source_id": [1], "jname_echo": [jname]})

        monkeypatch.setattr(eliminating_module, "psr_to_gaia", succeeds)
        result = get_matches(self._pulsar_df(), checkpoint_file=str(checkpoint_file), max_retries=1)

        assert calls == ["J0001+0000"]
        assert sorted(result["jname_echo"]) == ["J0000+0000", "J0001+0000"]

    def test_skips_permanently_failing_pulsar_and_continues(self, tmp_path, monkeypatch):
        """
        Found via a real full-catalogue run: a pulsar whose query fails
        every retry (e.g. PSR J0045-7319, which has no measured proper
        motion) must not abort the whole batch -- later pulsars should
        still get queried, and the failure recorded in
        <checkpoint_file>.failed for review, and in <checkpoint_file>.done
        so it isn't retried forever on resume.
        """

        def one_bad_one_good(jname, *args, **kwargs):
            if jname == "J0000+0000":
                raise requests.exceptions.HTTPError("Error 500: null")
            return pd.DataFrame({"source_id": [1], "jname_echo": [jname]})

        monkeypatch.setattr(eliminating_module, "psr_to_gaia", one_bad_one_good)
        checkpoint_file = tmp_path / "checkpoint.csv"

        result = get_matches(
            self._pulsar_df(), checkpoint_file=str(checkpoint_file), max_retries=1
        )

        assert list(result["jname_echo"]) == ["J0001+0000"]
        with open(f"{checkpoint_file}.done") as f:
            assert f.read().split() == ["J0000+0000", "J0001+0000"]
        with open(f"{checkpoint_file}.failed") as f:
            assert f.read().split() == ["J0000+0000"]

    def test_skips_permanently_failing_pulsar_without_checkpointing(self, monkeypatch):
        """
        The skip-and-continue behavior is an unconditional resilience
        improvement -- it should also apply with checkpoint_file=None.
        """

        def one_bad_one_good(jname, *args, **kwargs):
            if jname == "J0000+0000":
                raise requests.exceptions.HTTPError("Error 500: null")
            return pd.DataFrame({"source_id": [1], "jname_echo": [jname]})

        monkeypatch.setattr(eliminating_module, "psr_to_gaia", one_bad_one_good)

        result = get_matches(self._pulsar_df(), max_retries=1)

        assert list(result["jname_echo"]) == ["J0001+0000"]


    def test_tags_matches_with_release(self, monkeypatch):
        monkeypatch.setattr(
            eliminating_module, "psr_to_gaia", lambda jname, *a, **k: pd.DataFrame({"source_id": [1]})
        )
        result = get_matches(self._pulsar_df())
        assert (result["gaia_release"] == "dr3").all()

    def test_refuses_to_resume_checkpoint_from_other_release(self, tmp_path, monkeypatch):
        """
        A DR4 run must never resume (and so skip pulsars recorded in) a DR3
        checkpoint, or vice versa.
        """
        monkeypatch.setattr(
            eliminating_module, "psr_to_gaia", lambda jname, *a, **k: pd.DataFrame({"source_id": [1]})
        )
        checkpoint_file = tmp_path / "checkpoint.csv"
        get_matches(self._pulsar_df(), checkpoint_file=str(checkpoint_file))
        assert Path(f"{checkpoint_file}.release").read_text().strip() == "dr3"

        other = GaiaRelease("drx", "t", epoch_jyear=2016.0, baseline_yr=1.0)
        with pytest.raises(ValueError, match="is for Gaia dr3"):
            get_matches(self._pulsar_df(), checkpoint_file=str(checkpoint_file), gaia_release=other)

    def test_refuses_checkpoint_of_unknown_release(self, tmp_path):
        checkpoint_file = tmp_path / "checkpoint.csv"
        Path(f"{checkpoint_file}.done").write_text("J0000+0000\n")
        with pytest.raises(ValueError, match="no .*release"):
            get_matches(self._pulsar_df(), checkpoint_file=str(checkpoint_file))

    def test_output_guard_refuses_other_or_unknown_release(self, tmp_path):
        check = eliminating_module._check_output_release
        results = tmp_path / "results.csv"
        check(str(results), "dr3")  # no file yet: fine

        pd.DataFrame({"jname": ["J0000+0000"], "gaia_release": ["dr3"]}).to_csv(results, index=False)
        check(str(results), "dr3")
        with pytest.raises(ValueError, match="dr3"):
            check(str(results), "dr4")

        pd.DataFrame({"jname": ["J0000+0000"]}).to_csv(results, index=False)
        with pytest.raises(ValueError, match="unknown release"):
            check(str(results), "dr3")


class TestMatchingPipeline:

    def test_pipeline_runs_end_to_end_against_a_real_pulsar(self, tmp_path):
        """
        Runs the full pipeline against a single real, well-known binary
        pulsar (J2222-0137, ATNF parameters fetched live via psrqpy) with
        real, live Gaia queries -- a plumbing/smoke test, not a check that
        this specific companion is Gaia-detectable (many pulsar white-dwarf
        companions are too faint for Gaia's sensitivity limit, so pm_match
        may legitimately be False for every candidate here).
        """
        try:
            import pygedm  # noqa: F401

            include_dm_distance = True
        except ImportError:
            include_dm_distance = False

        input_file = FIXTURES / "small_atnf_known_binary.csv"
        output_file = tmp_path / "matches.csv"

        matches = matching_pipeline(
            str(input_file),
            str(output_file),
            radius_arcsec=60.0,
            include_dm_distance=include_dm_distance,
            force_known_companions=False,
        )

        assert output_file.exists()
        if len(matches) > 0:
            expected_columns = ["pm_match", "pm_sigma_ra", "gaia_distance_pc", "distance_method"]
            if include_dm_distance:
                expected_columns.append("dm_distance_pc")
            for column in expected_columns:
                assert column in matches.columns


class TestOffsetFrame:

    def test_offset_ignores_shifted_cone_centre(self, monkeypatch):
        """
        astroquery's cone search converts the position to FK5 but queries it
        as ICRS, so its ``dist`` is off by ~0.03 arcsec. The offset must come
        from the positions themselves, and sources beyond the radius that
        only the padded search reaches must be dropped.
        """
        seen = {}

        def fake_search(coord, radius_arcsec, table_name=None):
            seen["radius"] = radius_arcsec
            return pd.DataFrame(
                {
                    "source_id": [1, 2, 3],
                    "ra": [150.0, 150.0, 150.0],
                    "dec": [0.99 / 3600, 1.05 / 3600, 0.0],
                    "dist": [0.96 / 3600, 1.02 / 3600, 0.03 / 3600],
                }
            )

        monkeypatch.setattr(eliminating_module, "_run_cone_search", fake_search)
        out = psr_to_gaia("J1000+0000", 150.0, 0.0, 0.0, 0.0, 57000.0, radius_arcsec=1.0)
        assert seen["radius"] > 1.0
        assert list(out["source_id"]) == [3, 1]
        assert out["offset_arcsec"].tolist() == pytest.approx([0.0, 0.99], abs=1e-6)
