# bsm-pricer
Black-Scholes-Merton option pricing, Greeks, and implied volatility solver in Python

# A Few Words on Risk Neutrality 
Let me start off with a question that I've found people stumbled upon:






So I believe it is worth it to address some of the basics below, for my and readers' (if any) benefit，on the two parallel universes, Physical measure (P) and Risk Neutral measure (Q).


Let's start with a main assumption of BSM, **Geometric Brownian Motion (GBM)** which is an SDE chosen to model the spot price:

$$
\frac{dS}{S} = \mu \, dt + \sigma \, dW_t
$$

Or

'''math
\text{dS} = \mu \, S, dt + \sigma \, S, dW_t
'''

where 

$$
\mu\ = \text{Physical World annual expected return, noisy and hard to get}
\mu\,S,dt$ =\text{Drift}
\sigma\,S,dW_t$ = \text{Diffusion}
$$




# Behind the Codes
A recap on the very simple European option payoff at time T:

$$
\text{Call payoff} = (S_T - K)^+ = \max(S_T - K, 0)
$$
$$
\text{Put payoff} = (K - S_T)^+ = \max(K - S_T, 0)
$$






