import numpy as np
import pytest

from bsm_pricer import bsm_price, forward_and_df


def test_put_call_parity(): #test if put call parity holds for given parameters
    s, k, t, r, q, b, vol = 100.0, 105.0, 1.0, 0.05, 0.02, 0.01, 0.25
    call = bsm_price(s, k, t, r, vol, q, b, "call")
    put = bsm_price(s, k, t, r, vol, q, b, "put")
    fwd, df = forward_and_df(s, t, r, q, b)
    assert np.isclose(call - put, df * (fwd - k), atol=1e-10)


def test_vectorized_option_types(): #test if bsm_price can handle vectorized option types
    prices = bsm_price(100.0, 100.0, 1.0, 0.05, 0.20, option_type=["call", "put"])
    assert prices.shape == (2,)
    assert prices[0] > prices[1]  # r > 0, q = 0 时 Call > Put


def test_boundary_zero_vol_and_zero_ttm(): #test boundary conditions for zero vol and zero TTM
    # T = 0: should yield intrinsic value
    assert np.isclose(bsm_price(110.0, 100.0, 0.0, 0.05, 0.20, option_type="call"), 10.0)
    assert np.isclose(bsm_price(110.0, 100.0, 0.0, 0.05, 0.20, option_type="put"), 0.0)
    # vol = 0: should yield discounted intrinsic value
    fwd, df = forward_and_df(100.0, 1.0, 0.05)
    assert np.isclose(bsm_price(100.0, 100.0, 1.0, 0.05, 0.0, option_type="call"), df * (fwd - 100.0))


def test_invalid_inputs_raise(): #test that invalid inputs raise ValueError
    with pytest.raises(ValueError):
        bsm_price(100.0, 100.0, 1.0, 0.05, 0.20, option_type="straddle")
    with pytest.raises(ValueError):
        bsm_price(np.nan, 100.0, 1.0, 0.05, 0.20)