# bsm-pricer
Black-Scholes-Merton option pricing, Greeks, and implied volatility solver in Python

# A Few Words on Risk Neutrality 
Let me start off with a question that I've found people stumbled upon:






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






