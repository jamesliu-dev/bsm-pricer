# bsm-pricer
Black-Scholes-Merton option pricing, Greeks, and implied volatility solver in Python

# A Few Words on Risk Neutrality 
Let me start off with a question that I've found people stumbled upon:

A stock Alpha that can only be 70 and 120 after 5 years, with initial spot at 100. Major equity analysts covering this stock consider there is a 60% chance spot price will be 120, and 40% chance becoming 70.

What would be the fair price C of a 5-year European ATM Call on Alpha? Assuming i = 0 and q = 0. 

If one calculates the fair price $S_t$ being:

```math
S_t = 120 \times 60\% + 70 \times 40 \% = 100
```

Then this will yield C = 0, which does not make sense. The trick here is that the analysts' probabilities are not a risk neutral measure. 


So I believe it is worth it to address some of the basics below, for my and readers' (if any) benefit，on the two parallel universes, Physical measure (P) and Risk Neutral measure (Q).


Let's start with a main assumption of BSM, **Geometric Brownian Motion (GBM)** which is an SDE chosen to model the spot price:

```math
\frac{dS}{S} = \mu \, dt + \sigma \, dW_t
```

Or

```math
dS = \mu S \, dt + \sigma S \, dW_t
```

where 

```math
\begin {aligned}
\mu\ = \text{Physical World annual expected return, noisy and hard to get} \\
\mu S \, dt =\text{Drift}\\
\sigma S \, dW_t = \text{Diffusion}
\end {aligned}
```

Add explain on Wt which is Brownian factor
then expand to Ito which is dV
then construct delta hedged portfolio Pi = V - Delta*S
which cancel out mu
then we land on risk free rate as risk neutal return


# Behind the Codes
A recap on the very simple European option payoff at time T:

```math
\text{Call payoff} = (S_T - K)^+ = \max(S_T - K, 0)
```
```math
\text{Put payoff} = (K - S_T)^+ = \max(K - S_T, 0)
```






