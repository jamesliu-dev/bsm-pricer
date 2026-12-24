import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import norm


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


def bsm_price(
    spot: ArrayLike,
    strike: ArrayLike,
    time_to_expiry: ArrayLike,
    rate: ArrayLike,
    vol: ArrayLike,
    div_yield: ArrayLike = 0.0, #default to 0.0 if not provided
    borrow: ArrayLike = 0.0, #default to 0.0 if not provided
    option_type: str = "call" #default to call if not provided
) -> NDArray[np.float64]:
    """ 
        Compute BSM price for European options.
        
        Parameters:
            spot (float): Underlying spot price.
            strike (float): Option strike price.
            time_to_expiry (float): TTM in years.
            rate (float): Annualized risk-free rate.
            vol (float): Annualized volatility of the underlier.
            div_yield (float): Annualized dividend yield.
            borrow (float): Annualized stock borrow fee, continuously compounded. +ive value lowers the fwd.
            option_type (str): Type of option, either 'call' or 'put'.
            
        Returns:
            NDArray[np.float64]: The BSM price of the option.
        """





def bsm_price(
    spot: ArrayLike,
    strike: ArrayLike,
    time_to_expiry: ArrayLike,
    rate: ArrayLike,
    vol: ArrayLike,
    div_yield: ArrayLike = 0.0, #default to 0.0 if not provided
    borrow: ArrayLike = 0.0, #default to 0.0 if not provided
    option_type: str = "call" #default to call if not provided
) -> NDArray[np.float64]:
    """ 
    Compute BSM price for European options.
    
    Parameters:
        spot (float): Underlying spot price.
        strike (float): Option strike price.
        time_to_expiry (float): TTM in years.
        rate (float): Annualized risk-free rate.
        vol (float): Annualized volatility of the underlier.
        div_yield (float): Annualized dividend yield.
        borrow (float): Annualized stock borrow fee, continuously compounded. +ive value lowers the fwd.
        option_type (str): Type of option, either 'call' or 'put'.
        
    Returns:
        NDArray[np.float64]: The BSM price of the option.
    """
    fwd, df = forward_and_df(spot, time_to_expiry, rate, div_yield, borrow)
    
    d1 = (np.log(fwd / strike) + 0.5 * vol**2 * time_to_expiry) / (vol * np.sqrt(time_to_expiry))
    d2 = d1 - vol * np.sqrt(time_to_expiry)
    
    if option_type.lower() == "call":
        price = df * (fwd * norm.cdf(d1) - strike * norm.cdf(d2))
    elif option_type.lower() == "put":
        price = df * (strike * norm.cdf(-d2) - fwd * norm.cdf(-d1))
    else:
        raise ValueError("option_type must be either 'call' or 'put'")
    
    return price




