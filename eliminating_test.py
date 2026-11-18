import time as real_time
from concurrent.futures import TimeoutError as FutureTimeoutError
from pathlib import Path
from unittest.mock import MagicMock

import numpy as np
import pandas as pd
import pytest
import requests
from astropy.table import Table

import Binary_Pulsar_Distances.eliminating as eliminating_module
from Binary_Pulsar_Distances.atnf import read_atnf_long_with_errors
from Binary_Pulsar_Distances.eliminating import (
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
    get_matches,
    matching_pipeline,
    psr_to_gaia,
)

FIXTURES = Path(__file__).resolve().parent / "Binary_Pulsar_Distances" / "text_files_test"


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

    def test_overrides_filled_rows_and_ignores_todo_rows(self, tmp_path):
        overrides = tmp_path / "overrides.csv"
        overrides.write_text(
            "jname,pmra_masyr,pmra_err_masyr,pmdec_masyr,pmdec_err_masyr,ref,notes\n"
            "J0023+0923,1.0,0.1,2.0,0.2,abc+99,radio timing\n"
            "J0006+1834,,,,,,still to compile\n"
        )
        df = read_atnf_long_with_errors(FIXTURES / "e2_input.csv")
        result = apply_pm_overrides(df, overrides_path=overrides)

        overridden = result[result["jname"] == "J0023+0923"].iloc[0]
        assert overridden["pmra_masyr"] == pytest.approx(1.0)
        assert overridden["pmdec_err_masyr"] == pytest.approx(0.2)
        assert overridden["pmra_ref"] == overridden["pmdec_ref"] == "abc+99"

        untouched = result[result["jname"] == "J0006+1834"].iloc[0]
        original = df[df["jname"] == "J0006+1834"].iloc[0]
        assert untouched["pmra_ref"] == original["pmra_ref"]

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


class TestPsrToGaiaRetry:

    def test_retries_on_transient_error_then_succeeds(self, monkeypatch):
        """
        psr_to_gaia() should retry a transient request failure (e.g. the live
        HTTP 500 the Gaia archive returned during Phase 1 development) and
        succeed once the underlying query stops failing.
        """
        call_count = {"n": 0}

        def flaky_cone_search_async(coordinate, radius):
            call_count["n"] += 1
            if call_count["n"] < 3:
                raise requests.exceptions.HTTPError("Error 500: null")
            job = MagicMock()
            job.get_results.return_value = Table({"source_id": [123]})
            return job

        monkeypatch.setattr(eliminating_module.Gaia, "cone_search_async", flaky_cone_search_async)
        monkeypatch.setattr(eliminating_module.time, "sleep", lambda seconds: None)

        result = psr_to_gaia("J0000+0000", 0.0, 0.0, 0.0, 0.0, 55000.0, max_retries=5)

        assert call_count["n"] == 3
        assert list(result["source_id"]) == [123]

    def test_raises_after_exhausting_retries(self, monkeypatch):
        def always_fails(coordinate, radius):
            raise requests.exceptions.HTTPError("Error 500: null")

        monkeypatch.setattr(eliminating_module.Gaia, "cone_search_async", always_fails)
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

        def hangs(coord, radius_arcsec):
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
        )

        assert output_file.exists()
        if len(matches) > 0:
            expected_columns = ["pm_match", "pm_sigma_ra", "gaia_distance_pc", "distance_method"]
            if include_dm_distance:
                expected_columns.append("dm_distance_pc")
            for column in expected_columns:
                assert column in matches.columns
