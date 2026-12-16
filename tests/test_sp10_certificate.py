import math

import pytest

from certification.sp10_heat_tail_certificate import certify_single_discarded_mode


def test_sp10_single_mode_certificate_matches_sharp_bounds():
    cert = certify_single_discarded_mode(
        amplitude=0.2,
        wave_number=4,
        mu_min=0.0,
        mu_max=1.0,
        time_horizon=1.0,
    )
    assert cert.state_bound == pytest.approx(0.2)
    assert cert.sensitivity_bound == pytest.approx(0.4 / math.e)
    assert cert.discarded_initial_norm == pytest.approx(0.2)
    assert cert.primal_residual_bound == 0.0
    assert cert.sensitivity_initial_norm == 0.0
    assert cert.maximizer_mu == 0.0
    assert cert.maximizer_time == pytest.approx(1.0 / 16.0)


def test_sp10_sensitivity_maximizer_is_clipped_to_horizon():
    cert = certify_single_discarded_mode(
        amplitude=0.2,
        wave_number=4,
        mu_min=0.0,
        mu_max=1.0,
        time_horizon=0.02,
    )
    expected = 0.2 * 16.0 * 0.02 * math.exp(-16.0 * 0.5 * 0.02)
    assert cert.sensitivity_bound == pytest.approx(expected)
    assert cert.maximizer_time == pytest.approx(0.02)


def test_sp10_certificate_rejects_nonpositive_diffusivity():
    with pytest.raises(ValueError):
        certify_single_discarded_mode(
            amplitude=0.2,
            wave_number=4,
            mu_min=-1.0,
            mu_max=1.0,
            time_horizon=1.0,
        )
