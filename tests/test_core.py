"""Unit tests for wise2mbh.core — all public functions."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from wise2mbh.wise2mbh import (
    agn_fraction,
    array_montecarlo,
    bulge_to_mbh,
    clipping_dist,
    comp_mbh,
    distance_modulus_dist,
    distance_modulus_z,
    drop_irregulars,
    get_correction_factor,
    keep_first_and_non_capitals,
    kcorr_table,
    lumdist_z,
    morph_to_bulge_ratio,
    param_montecarlo,
    w1w2_treshold_qso,
    w2w3_to_morph,
    w3_to_SFR,
    wise_to_logsm,
)


# ---------------------------------------------------------------------------
# param_montecarlo
# ---------------------------------------------------------------------------


class TestParamMontecarlo:
    def test_shape(self):
        result = param_montecarlo(nominal=5.0, std=0.1, n=500)
        assert result.shape == (500,)

    def test_mean_close_to_nominal(self):
        result = param_montecarlo(nominal=10.0, std=0.01, n=100000)
        assert_allclose(result.mean(), 10.0, atol=0.01)

    def test_std_close_to_input(self):
        result = param_montecarlo(nominal=0.0, std=2.0, n=100000)
        assert_allclose(result.std(), 2.0, atol=0.05)

    def test_zero_std(self):
        result = param_montecarlo(nominal=7.0, std=0.0, n=100)
        assert_allclose(result, 7.0)


# ---------------------------------------------------------------------------
# array_montecarlo
# ---------------------------------------------------------------------------


class TestArrayMontecarlo:
    def test_shape(self):
        nominal = np.array([1.0, 2.0, 3.0])
        std = np.array([0.1, 0.2, 0.3])
        result = array_montecarlo(nominal, std, n=200)
        assert result.shape == (3, 200)

    def test_means(self):
        rng = np.random.default_rng(12345)
        nominal = rng.uniform(0, 10, 50)
        std = rng.uniform(0.01, 0.5, 50)
        result = array_montecarlo(nominal, std, n=50000)
        assert_allclose(result.mean(axis=1), nominal, atol=0.05)

    def test_stds(self):
        nominal = np.zeros(10)
        std = np.ones(10) * 0.5
        result = array_montecarlo(nominal, std, n=50000)
        assert_allclose(result.std(axis=1), 0.5, atol=0.02)

    def test_single_source(self):
        result = array_montecarlo(np.array([5.0]), np.array([0.1]), n=100)
        assert result.shape == (1, 100)


# ---------------------------------------------------------------------------
# clipping_dist
# ---------------------------------------------------------------------------


class TestClippingDist:
    def test_clip_from_above(self):
        rng = np.random.default_rng(42)
        arr = rng.normal(0.8, 0.05, (10, 1000))
        clipped = clipping_dist(arr, 0.6)
        means = np.mean(clipped, axis=1)
        assert np.all(means <= 0.6 + 0.02)

    def test_clip_from_below(self):
        rng = np.random.default_rng(42)
        arr = rng.normal(0.1, 0.05, (10, 1000))
        clipped = clipping_dist(arr, 0.3, greater_than=False)
        means = np.mean(clipped, axis=1)
        assert np.all(means >= 0.3 - 0.02)

    def test_already_in_range(self):
        rng = np.random.default_rng(42)
        arr = rng.normal(0.5, 0.01, (5, 1000))
        clipped = clipping_dist(arr, 0.6)
        assert_allclose(np.mean(clipped), np.mean(arr), atol=0.02)

    def test_preserves_shape(self):
        arr = np.ones((3, 500))
        result = clipping_dist(arr, 0.5)
        assert result.shape == (3, 500)


# ---------------------------------------------------------------------------
# distance functions
# ---------------------------------------------------------------------------


class TestDistanceFunctions:
    def test_distance_modulus_z_empty(self):
        result = distance_modulus_z(np.array([]))
        assert result.size == 0

    def test_lumdist_z_empty(self):
        result = lumdist_z(np.array([]))
        assert result.size == 0

    def test_distance_modulus_dist_empty(self):
        result = distance_modulus_dist(np.array([]))
        assert result.size == 0

    def test_distance_modulus_z_known(self):
        # At z=0.1, luminosity distance ~470 Mpc (Planck18)
        mu = distance_modulus_z(np.array([0.1]))
        assert 38 < mu[0] < 39

    def test_distance_modulus_dist_consistency(self):
        dist_mpc = np.array([100.0])
        mu = distance_modulus_dist(dist_mpc)
        expected = 5 * np.log10(100.0 * 1e6) - 5
        assert_allclose(mu[0], expected)

    def test_lumdist_z_positive(self):
        result = lumdist_z(np.array([0.1, 0.5, 1.0]))
        assert np.all(result > 0)


# ---------------------------------------------------------------------------
# w2w3_to_morph
# ---------------------------------------------------------------------------


class TestW2w3ToMorph:
    def test_output_shape(self):
        color = np.array([2.0, 3.0, 4.0])
        result = w2w3_to_morph(color)
        assert result.shape == (3,)

    def test_bounds_clamped(self):
        # Very low colour should clamp to -5
        low = w2w3_to_morph(np.array([0.1]))
        assert low[0] == -5.0

        # Very high colour should clamp to 8
        high = w2w3_to_morph(np.array([5.0]))
        assert high[0] == 8.0

    def test_monotonic_in_valid_range(self):
        # colour_desp_norm must stay in (0, 1) for logit to be finite
        # (color - 0.746) / 2.710 < 1 => color < 3.456
        colors = np.linspace(1.0, 3.4, 50)
        t_values = w2w3_to_morph(colors)
        diffs = np.diff(t_values)
        assert np.all(diffs > 0)

    def test_list_input(self):
        result = w2w3_to_morph([2.5, 3.5])
        assert result.shape == (2,)

    def test_mc_mode_shape(self):
        color = np.array([2.0, 3.0])
        result = w2w3_to_morph(color, mc=True, n=100)
        assert result.shape == (2, 100)

    def test_mc_2d_input_shape(self):
        color = np.array([[2.0, 2.0, 2.0], [3.0, 3.0, 3.0]])
        result = w2w3_to_morph(color, mc=True, n=3)
        assert result.shape == (2, 3)


# ---------------------------------------------------------------------------
# wise_to_logsm
# ---------------------------------------------------------------------------


class TestWiseToLogsm:
    def test_output_shape(self):
        w1abs = np.array([20.0, 21.0])
        w1w2 = np.array([0.1, 0.2])
        result = wise_to_logsm(w1abs, w1w2)
        assert result.shape == (2,)

    def test_brighter_means_more_mass(self):
        bright = wise_to_logsm(np.array([18.0]), np.array([0.2]))
        faint = wise_to_logsm(np.array([22.0]), np.array([0.2]))
        assert bright[0] > faint[0]

    def test_resolved_different_slope(self):
        w1abs = np.array([20.0])
        w1w2 = np.array([0.3])
        standard = wise_to_logsm(w1abs, w1w2, resolved=False)
        resolved = wise_to_logsm(w1abs, w1w2, resolved=True)
        assert standard[0] != resolved[0]

    def test_known_value(self):
        # At w1abs=3.26 (solar), w1w2=0: log(M/L)=-0.03, log(L)=0 => log(M)=-0.03
        result = wise_to_logsm(np.array([3.26]), np.array([0.0]))
        assert_allclose(result[0], -0.03, atol=0.01)


# ---------------------------------------------------------------------------
# morph_to_bulge_ratio
# ---------------------------------------------------------------------------


class TestMorphToBulgeRatio:
    def test_elliptical_high_bt(self):
        bt = morph_to_bulge_ratio(np.array([-5.0]))
        assert bt[0] > 0.3

    def test_spiral_low_bt(self):
        bt = morph_to_bulge_ratio(np.array([5.0]))
        assert bt[0] < 0.2

    def test_never_exceeds_one(self):
        t_vals = np.linspace(-10, 10, 100)
        bt = morph_to_bulge_ratio(t_vals)
        assert np.all(bt <= 1.0)

    def test_output_shape(self):
        result = morph_to_bulge_ratio(np.array([-2, 0, 3]))
        assert result.shape == (3,)


# ---------------------------------------------------------------------------
# bulge_to_mbh
# ---------------------------------------------------------------------------


class TestBulgeToMbh:
    def test_nominal_relation(self):
        # At bulgemass=11, mbh should be exactly 8.8
        result = bulge_to_mbh(np.array([11.0]))
        assert_allclose(result[0], 8.8)

    def test_linear_slope(self):
        # Slope is 1.24
        low = bulge_to_mbh(np.array([10.0]))
        high = bulge_to_mbh(np.array([12.0]))
        slope = (high[0] - low[0]) / 2.0
        assert_allclose(slope, 1.24)

    def test_mc_mode_shape(self):
        result = bulge_to_mbh(np.array([10.0, 11.0]), mc=True, n=500)
        assert result.shape == (2, 500)

    def test_mc_mean_close_to_nominal(self):
        bulgemass = np.array([11.0])
        result = bulge_to_mbh(bulgemass, mc=True, n=50000)
        expected = 1.24 * (11.0 - 11) + 8.8
        assert_allclose(result.mean(), expected, atol=0.1)

    def test_mc_2d_input_shape(self):
        bulgemass = np.array([[10.0, 10.0, 10.0], [11.0, 11.0, 11.0]])
        result = bulge_to_mbh(bulgemass, mc=True, n=3)
        assert result.shape == (2, 3)


# ---------------------------------------------------------------------------
# comp_mbh
# ---------------------------------------------------------------------------


class TestCompMbh:
    def test_identity_at_zero(self):
        # comp_par = -0.10378699*0 + 0.98153064 = 0.98153064
        # result = 0 + 0.98153064
        result = comp_mbh(np.array([0.0]))
        assert_allclose(result[0], 0.98153064, atol=0.01)

    def test_output_shape(self):
        result = comp_mbh(np.array([8.0, 9.0, 10.0]))
        assert result.shape == (3,)


# ---------------------------------------------------------------------------
# get_correction_factor
# ---------------------------------------------------------------------------


class TestGetCorrectionFactor:
    def test_scalar_redshift(self):
        table = kcorr_table("E")
        result = get_correction_factor(table, 0.1, "W2-W3")
        assert isinstance(result, float)

    def test_array_redshift(self):
        table = kcorr_table("E")
        result = get_correction_factor(table, np.array([0.1, 0.2]), "W2-W3")
        assert isinstance(result, list)
        assert len(result) == 2

    def test_extrapolation(self):
        table = kcorr_table("E")
        # Redshift beyond table range should still return a value
        result = get_correction_factor(table, 5.0, "W2-W3")
        assert isinstance(result, float)

    def test_all_tables_work(self):
        for mtype in ["E", "L", "S"]:
            table = kcorr_table(mtype)
            result = get_correction_factor(table, 0.5, "W1-W2")
            assert isinstance(result, float)


# ---------------------------------------------------------------------------
# w1w2_treshold_qso
# ---------------------------------------------------------------------------


class TestW1w2TresholdQso:
    def test_linear(self):
        w2w3 = np.array([2.0, 3.0, 4.0])
        result = w1w2_treshold_qso(w2w3)
        expected = 0.05 * w2w3 + 0.38
        assert_allclose(result, expected)

    def test_output_shape(self):
        result = w1w2_treshold_qso(np.array([1.0, 2.0]))
        assert result.shape == (2,)


# ---------------------------------------------------------------------------
# w3_to_SFR
# ---------------------------------------------------------------------------


class TestW3ToSFR:
    def test_deterministic_shape(self):
        w3 = np.array([5.0, 6.0])
        w2w3 = np.array([3.0, 2.5])
        z = np.array([0.1, 0.5])
        result = w3_to_SFR(w3, w2w3, z)
        assert result.shape == (2,)

    def test_mc_shape(self):
        w3 = np.array([5.0])
        w2w3 = np.array([3.0])
        z = np.array([0.1])
        result = w3_to_SFR(w3, w2w3, z, mc=True, n=100)
        assert result.shape == (1, 100)

    def test_ulirgs_branch(self):
        w3 = np.array([5.0])
        w2w3 = np.array([3.0])
        z = np.array([0.1])
        standard = w3_to_SFR(w3, w2w3, z)
        ulirg = w3_to_SFR(w3, w2w3, z, ulirgs=True)
        # ULIRG and standard should differ
        assert standard[0] != ulirg[0]

    def test_reasonable_range(self):
        # A typical galaxy at z=0.1 with W3~6
        w3 = np.array([6.0])
        w2w3 = np.array([2.5])
        z = np.array([0.1])
        result = w3_to_SFR(w3, w2w3, z)
        # SFR should be positive (log SFR > -5 for a real galaxy)
        assert result[0] > -5

    def test_mc_ulirgs_shape(self):
        w3 = np.array([5.0])
        w2w3 = np.array([3.0])
        z = np.array([0.1])
        result = w3_to_SFR(w3, w2w3, z, ulirgs=True, mc=True, n=100)
        assert result.shape == (1, 100)

    def test_mc_2d_input_shape(self):
        w3 = np.array([[5.0, 5.0, 5.0], [6.0, 6.0, 6.0]])
        w2w3 = np.array([[3.0, 3.0, 3.0], [2.5, 2.5, 2.5]])
        z = np.array([[0.1], [0.2]])
        result = w3_to_SFR(w3, w2w3, z, mc=True, n=3)
        assert result.shape == (2, 3)

    def test_mc_2d_input_ulirgs_shape(self):
        w3 = np.array([[5.0, 5.0, 5.0]])
        w2w3 = np.array([[3.0, 3.0, 3.0]])
        z = np.array([[0.1]])
        result = w3_to_SFR(w3, w2w3, z, ulirgs=True, mc=True, n=3)
        assert result.shape == (1, 3)


# ---------------------------------------------------------------------------
# agn_fraction
# ---------------------------------------------------------------------------


class TestAgnFraction:
    def test_known_values(self):
        w1w2 = np.array([0.5, 1.0, 1.2])
        result = agn_fraction(w1w2)
        expected = 0.12 - 0.26 * np.log10(w1w2)
        assert_allclose(result, expected)

    def test_negative_for_bright_agn(self):
        # For w1w2 > 10^(0.12/0.26) ~ 2.09, fraction goes negative
        result = agn_fraction(np.array([3.0]))
        assert result[0] < 0

    def test_output_shape(self):
        result = agn_fraction(np.array([0.5, 1.0]))
        assert result.shape == (2,)


# ---------------------------------------------------------------------------
# WXSC helpers
# ---------------------------------------------------------------------------


class TestWXSCHelpers:
    def test_drop_irregulars(self):
        strings = np.array(["Sa", "Sb", "Sc", "Im", "E0"])
        result = drop_irregulars(strings)
        # "Im" starts with 'I' => filtered (False)
        assert result[0] == True  # Sa
        assert result[1] == True  # Sb
        assert result[2] == True  # Sc
        assert result[3] == False  # Im
        assert result[4] == True  # E0

    def test_keep_first_and_non_capitals(self):
        strings = np.array(["Sab", "S0", "Scd"])
        result = keep_first_and_non_capitals(strings)
        assert result[0] == "Sab"
        assert result[1] == "S0"
        assert result[2] == "Scd"


# ---------------------------------------------------------------------------
# kcorr_table
# ---------------------------------------------------------------------------


class TestKcorrTable:
    def test_default_is_E(self):
        table = kcorr_table()
        assert table is not None
        assert "z" in table.columns

    def test_spiral(self):
        table = kcorr_table("S")
        assert "z" in table.columns

    def test_lenticular(self):
        table = kcorr_table("L")
        assert "z" in table.columns
