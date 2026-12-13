# bsm-pricer
Black-Scholes-Merton option pricing, Greeks, and implied volatility solver in Python

# A Few Words on Risk Neutrality 
Say there is a stock Alpha that can only be 70 and 120 after 5 years, with initial spot at 100. All major equity analysts including yourself covering this stock consider there is a 70% chance spot price will be 120, and 30% chance becoming 70.

What would be the fair price C of a 5-year European ATM Call on Alpha? Assuming i = 0 and q = 0. 

If one calculates:

```math
C = (120-100) \times 70\% + 0 \times 30\% = 14
```

This is wrong and the correct C should be 12. The trick here is that the analysts' probabilities are not a risk neutral measure. The risk-neutral probability $p$ solves $120p + 70(1-p) = 100$, so $p = 60\%$, and:

```math
C = p \times (120 - 100) = 0.6 \times 20 = 12
```

I think it is worth to address some of the basics below on the two parallel universes, Physical measure (P) and Risk Neutral measure (Q).

## Geometric Broanian Motion (GBM)

Let's start with a main assumption of BSM, **Geometric Brownian Motion (GBM)** which is an SDE chosen to model the spot price:

```math
\frac{dS}{S} = \mu \, dt + \sigma \, dW_t
```

This can be interpreted as the return% of $S$ in a very short time $dt$, equals the expected annualized return% in $dt$ (this will be the drift) plus a random shock (i.e. diffusion). We can also rewrite the formula to:

```math
dS = \mu S \, dt + \sigma S \, dW_t
```
- $\mu$: annualized expected return under the real-world measure (noisy and hard to estimate)
- $dt$: an infinitesimal time step, i.e. an instant
- $\sigma$: volatility, i.e. the strength of the random shocks
- $W_t$: Brownian motion, a random variable stands for the source of randomness. $W$ is a stochastic process and $W_0 = 0$ with independent increments evolving to time $t$. $W_t \sim \mathcal{N}(0, t)$
- $dW_t$: increment of $W$ over $dt$, independent of history, with $dW_t \sim \mathcal{N}(0, dt)$ (think of it as news arriving in the next instant)
- $`\mu S\,dt`$: drift
- $`\sigma S\,dW_t`$: diffusion

One note on $dt$ which is an instant - why it has to be an instant and why it can't be, say, a year? Technically $dt$ can be however long you want, but it will just be inaccurate. Setting dt to one year is really applying the whole year's percentage change once to the start price in one large step. In reality $S$ will update continuously throughout a year. To correctly compute, we will need to use Itô's Lemma with the help of Itô Correction (a convexity adjustment of $\frac{1}{2}\sigma^2$). This will be discussed later.

Another note on $W_t$, why it is defined to $\sim \mathcal{N}(0, t)$? It is relatively easy to understand why mean is expected to be 0 given it is supposed to include unpredictable surprise. If it is non-zero, that bias can simply be incorporated in $\mu$ instead. For variance = $t$, consider finding the relationship between $t$ and $Wt$, and further decompose $t$ to time $s + u$:

```math
\begin{aligned}
f(t) &= \mathrm{Var}(W_t) \\
W_{s+u} &= W_s + \underbrace{(W_{s+u} - W_s)}_{\text{increment over the next } u}
\end{aligned}
```
The increment $W_{s+u}-W_s$ is independent of $W_s$ and has the same distribution as $W_u$. Variances of independent things add, so:

```math
f(s+u) = f(s) + f(u)
```

which means $\mathrm{Var}(W_t)$ scales linearly with time, i.e. $f(t) = c \times t$. $c$ is further defined as just 1 because the existence of $\sigma$ in GBM which carries all the scaling.

## Itô Lemma 
Oprion price can be deemed as a function $V(S,t)$ of Spot price $S$ and time $t$. We apply Taylor Expansion on the function:

```math
dV = V_t\,dt + V_S\,dS + \frac{1}{2} V_{SS}(dS)^2 + V_{St}\,dS\,dt + \frac{1}{2} V_{tt}(dt)^2 + \cdots
```

where

| Item | Interpretation | what it means for option|
|---|---|---|
| $V_t\,dt$ | only time moved by $dt$ (1st derivative) | $\text{Theta} \times dt$ |
| $V_s\,dS$ | only spot moved by $ds$ (1st derivative) | $\text{Delta} \times dt$ |
| $\frac{1}{2}V_{SS}(dS)^2$ | converxity adjustment on $S$ (2nd derivative) | $\frac{1}{2}\Gamma(dS)^2$|
| $V_{St}\,dS\,dt$ | cross item if $S$ and $t$ both move | Delta change with time, Charm |
| $\frac{1}{2}V_{tt}(dt)^2$ | convexity adjustment on $t$ (2nd derivative) | Psi $\psi$, second order Theta|
| $\cdots$ | Third derivative and beyond | very tiny |


*TODO*
then expand to Ito which is dV
explain why some items can be ignored
then construct delta hedged portfolio Pi = V - Delta*S
which cancel out mu
then we land on risk free rate as risk neutral return


# Behind the Codes
A recap on the very simple European option payoff at time T:

```math
\text{Call payoff} = (S_T - K)^+ = \max(S_T - K, 0)
```
```math
\text{Put payoff} = (K - S_T)^+ = \max(K - S_T, 0)
```






