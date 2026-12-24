import numpy as np
from numpy.typing import ArrayLike, NDArray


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
        rate (float): Annualized risk-free rate.
        div_yield (float): Annualized dividend yield.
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






