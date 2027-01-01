from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import norm

OptionType = Literal["call", "put"]
@dataclass(frozen=True)
class BSMResult:
    """Container for BSM option price and analytical Greeks."""
    price: NDArray[np.float64]
    delta: NDArray[np.float64]
    gamma: NDArray[np.float64]
    vega: NDArray[np.float64]
    theta: NDArray[np.float64]
    rho: NDArray[np.float64]
    div_rho: NDArray[np.float64]
    vanna: NDArray[np.float64]
    volga: NDArray[np.float64]

def forward_and_df(
    spot: ArrayLike,
    time_to_expiry: ArrayLike,
    rate: ArrayLike,
    div_yield: ArrayLike = 0.0, #default to 0.0 if not provided
    borrow: ArrayLike = 0.0 #default to 0.0 if not provided
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """ 
    Compute forward price = F = S * exp((r-q-b) * T) and discount factor DF = exp(-r * T))
    
    Parameters:
        spot (float): Underlying spot price.
        time_to_expiry (float): TTM in years.
        rate (float): Annualized continuously compounded risk-free rate.
        div_yield (float): Annualized continuous dividend yield. Defaults to 0.0.
        borrow (float): Annualized stock borrow fee, continuously compounded. +ive value lowers the fwd.
    Returns:
        tuple[NDArray[np.float64], NDArray[np.float64]]: A tuple containing the fwd price and discount factor.
    """
    s = np.asarray(spot, dtype=float)
    t = np.asarray(time_to_expiry, dtype=float)
    r = np.asarray(rate, dtype=float)
    q = np.asarray(div_yield, dtype=float)
    b = np.asarray(borrow, dtype=float)

    fwd = s * np.exp((r - q - b) * t)
    df = np.exp(-r * t)
    return fwd, df

def bsm_price(
    spot: ArrayLike,
    strike: ArrayLike,
    time_to_expiry: ArrayLike,
    rate: ArrayLike,
    vol: ArrayLike,
    div_yield: ArrayLike = 0.0,
    borrow: ArrayLike = 0.0,
    option_type: OptionType | ArrayLike = "call", #option_type can be a single value or an array of values, default to "call" if not defined
) -> NDArray[np.float64]:
    """
    Compute European call or put option price under Black-Scholes-Merton using the forward-based representation.
    Parameters:
        spot (ArrayLike): Underlying spot price (> 0).
        strike (ArrayLike): Option strike price (> 0).
        time_to_expiry (ArrayLike): TTM in years (>= 0).
        rate (ArrayLike): Annualized continuously compounded risk-free rate.
        vol (ArrayLike): Annualized volatility in decimal, e.g. 0.20 for 20% (>= 0).
        div_yield (ArrayLike): Annualized continuous dividend yield. Defaults to 0.0.
        borrow (ArrayLike): Annualized stock borrow fee. +ive value lowers fwd. Defaults to 0.0.
        option_type (OptionType): 'call' or 'put'. Defaults to 'call'.
    Returns:
        NDArray[np.float64]: Theoretical option price(s).
    Example input: bsm_price(100, 100, 1.0, 0.05, 0.2, option_type=["call", "put"])
    """
    s = np.asarray(spot, dtype=float)
    k = np.asarray(strike, dtype=float)
    t = np.asarray(time_to_expiry, dtype=float)
    r = np.asarray(rate, dtype=float)
    sigma = np.asarray(vol, dtype=float)
    q = np.asarray(div_yield, dtype=float)
    b = np.asarray(borrow, dtype=float)
    opt = np.asanyarray(np.char.strip(np.char.lower(np.asarray(option_type, dtype=str)))) #force option_type to be lower case and strip whitespace

    # Validate inputs
    is_valid = np.isin(opt, ["call", "put"])  # True for each valid element
    if not np.all(is_valid):
        bad_values = opt[~is_valid] # bad values are everything that is not "call" or "put", for array we use ~ instead of 'not'
        bad_index = np.flatnonzero(~is_valid) #return everything that is not zero/TRUE
        raise ValueError(f"invalid option_type {bad_values[:5]} at index {bad_index[:5]}")

    for name, x in [("spot", s), ("strike", k), ("time_to_expiry", t),
                    ("rate", r), ("vol", sigma), ("div_yield", q), ("borrow", b)]: #test if all inputs are valid numbers
        if not np.all(np.isfinite(x)):
            raise ValueError(f"{name} contains NaN or inf")

    if np.any(s <= 0) or np.any(k <= 0) or np.any(t < 0) or np.any(sigma < 0): #test if spot, strike are > 0; TTM and vol are >= 0
        raise ValueError("spot and strike must be > 0; time_to_expiry and vol must be >= 0")

    # Compute forward price and discount factor
    fwd, df = forward_and_df(s, t, r, q, b)
    
    # Compute d1 and d2
    vol_sqrt_t = sigma * np.sqrt(t)
    safe_vol_sqrt_t = np.where(vol_sqrt_t > 0.0, vol_sqrt_t, 1.0)

    d2 = (np.log(fwd / k) - 0.5 * sigma**2 * t) / safe_vol_sqrt_t
    d1 = d2 + safe_vol_sqrt_t

    # Compute option price using BSM
    phi = np.where(opt == "call", 1.0, -1.0) #if call, phi = 1; if put, phi = -1
    bsm_val = df * phi * (fwd * norm.cdf(phi * d1) - k * norm.cdf(phi * d2))
    det_val = df * np.maximum(phi * (fwd - k), 0.0) #deterministic value if vol = 0 or TTM = 0
    
    return np.where(vol_sqrt_t > 0.0, bsm_val, det_val)

def bsm_greeks(
    spot: ArrayLike,
    strike: ArrayLike,
    time_to_expiry: ArrayLike,
    rate: ArrayLike,
    vol: ArrayLike,
    div_yield: ArrayLike = 0.0,
    borrow: ArrayLike = 0.0,
    option_type: OptionType | ArrayLike = "call",
) -> BSMResult:
    """
    Compute European option price and analytical Greeks under BSM.
    Conventions (raw mathmatical derivatives):
        - vega: dPrice / dSigma (multiply by 0.01 to get per 1% vol move)
        - theta: -dPrice / dT (per year; divide by 365 for 1-day decay)
        - 
    """
