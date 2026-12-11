# bsm-pricer
Black-Scholes-Merton option pricing, Greeks, and implied volatility solver in Python

# Behind the Codes
A recap on the very simple European option payoff at time T:

$$
\text{Call payoff} = (S_T - K)^+ = \max(S_T - K, 0)
$$
$$
\text{Put payoff} = (K - S_T)^+ = \max(K - S_T, 0)
$$