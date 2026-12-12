# bsm-pricer
Black-Scholes-Merton option pricing, Greeks, and implied volatility solver in Python

# A Few Words on Risk Neutrality 
Say there is a stock Alpha that can only be 70 and 120 after 5 years, with initial spot at 100. All major equity analysts including yourself covering this stock consider there is a 60% chance spot price will be 120, and 40% chance becoming 70.

What would be the fair price C of a 5-year European ATM Call on Alpha? Assuming i = 0 and q = 0. 

If one calculates the fair price $S_t$ being:

```math
S_t = 120 \times 60\% + 70 \times 40 \% = 100
```

Then this will yield C = 0, which does not make sense. The trick here is that the analysts' probabilities are not a risk neutral measure. 

So I believe it is worth it to address some of the basics below on the two parallel universes, Physical measure (P) and Risk Neutral measure (Q).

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
- $\mu S\,dt$: drift
- $\sigma S\,dW_t$: diffusion

One note on $dt$ which is an instant - why it has to be an instant and why it can't be, say, a year? Technically $dt$ can be however long you want, but it will just be inaccurate. Setting dt to one year is really applying the whole year's percentage change once to the start price in one large step. In reality $S$ will update continuously throughout a year. To correctly compute, we will need to use Itô's Lemma with the help of Itô Correction (a convexity adjustment of $\frac{1}{2}\sigma^2$). This will be discussed later.

Another note on $W_t$, why it is defined to $\sim \mathcal{N}(0, t)$? It is relatively easy to understand why mean is expected to be 0 given it is supposed to include unpredictable surprise. If it is non-zero, that bias can simply be incorporated in $\mu$ instead. For variance = $t$, consider finding the relationship between $t$ and $Wt$, and further decompose $t$ to time $s + u$:

```math
\begin{aligned}
f(t) &= \mathrm{Var}(W_t) \\
W_{s+u} &= W_s + \underbrace{(W_{s+u} - W_s)}_{\text{increment over the next } u}
\end{aligned}
```

$W_{s+u}$ and $W_s$ are independent and have the same distribution as $W_u$. Given variance of independent things can add, so we know the variance of $W_t$ scales **linearly** with time i.e. $c \times t$, $c$ is a constant. $c$ is further defined as just 1 because the existance of $\sigma$ in GBM which carries all the scaling.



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






