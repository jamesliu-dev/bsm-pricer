# Methodology
*I told my girlfriend I'm a Black-Scholes kind of guy: calm, with constant volatility.*
*She said, "Then explain your smile."*

This essay serves as the backbone of this project.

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

In just a few words: Risk neutral measure (Q) is really a parallel universe created for ease of calculation. In physical world (i.e. Physical measure P), we usually apply a risk premium to risky asset such as stocks. For example, usually we would see in a world with risk-free rate of 5%, a stock is expected to return 11%. This means the stock has a risk premium of 6%. So if stock is $100 now, it is expected to be $111.

That 6% is assumed to be nil in Q. Instead in Q it is expected the stock will be $105. The risk premium is not reflected in return, but instead reflected in the probabilities of the stock going up or down. As demonstrated in the example above. Q is only good for pricing. When it comes to risk management, PnL forecasting, we have to still use P.

## Geometric Brownian Motion (GBM)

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

which means $\mathrm{Var}(W_t)$ scales linearly with time, i.e. $f(t) = c \times t$. $c$ is further defined as just 1 because the existence of $\sigma$ in GBM which carries all the scaling. This important to keep in mind as we later refer back to BSM in Itô's Lemma.

## Itô's Lemma 
Itô's Lemma is really just Taylor Expansion applied on GBM witha filter on the order of magnitude.

Option price can be deemed as a function $V(S,t)$ of Spot price $S$ and time $t$. We apply Taylor Expansion on the function:

```math
dV = V_t\,dt + V_S\,dS + \frac{1}{2} V_{SS}(dS)^2 + V_{St}\,dS\,dt + \frac{1}{2} V_{tt}(dt)^2 + \cdots
```

where

| Term | Interpretation | what it means for option|
|---|---|---|
| $V_tdt$ | only time moved by $dt$ (1st derivative) | $\text{Theta} \times dt$ |
| $V_SdS$ | only spot moved by $dS$ (1st derivative) | $\text{Delta} \times dS$ |
| $\frac{1}{2}V_{SS}(dS)^2$ | convexity adjustment on $S$ (2nd derivative) | $\frac{1}{2}\Gamma(dS)^2$|
| $V_{St}\,dSdt$ | cross term if $S$ and $t$ both move | Delta change with time, Charm |
| $\frac{1}{2}V_{tt}(dt)^2$ | convexity adjustment on $t$ (2nd derivative) | Second order Theta |
| $\cdots$ | Third derivative and beyond | very tiny |

Usually we consider any term that is of higher order than $dt$ is safe to ignore, in the limit as $dt \to 0$ since those terms vanish. Let's test $dt = 10^{-4}$, anything with lower magnitude can be removed:

| Term | Magnitude | Test Result | Comment |
|---|---|---|---|
| $V_SdS$ (Delta) | $\sqrt{dt}$ | $10^{-2}$ | Keep |
| $V_tdt$ (Theta) | $dt$ | $10^{-4}$ | Keep |
| $\frac{1}{2}V_{SS}(dS)^2$ (Gamma) | $(\sqrt{dt})^2 = dt$ | $10^{-4}$ | Keep |
| $V_{St}dSdt$ (Charm) | $\sqrt{dt} \cdot dt = dt^{1.5}$ | $10^{-6}$ | Remove |
| $\frac{1}{2}V_{tt}(dt)^2$（Second order time term） | $dt^2$ | $10^{-8}$ | Remove |
| Third derivative, say $\frac{1}{6}V_{SSS}(dS)^3$ | $(\sqrt{dt})^3 = dt^{1.5}$ | $10^{-6}$ | Remove |

Why $dt = 10^{-4}$? If $dt = 1$ (i.e. one year), all terms above will not vanish?
If time spans a year, it is correct that Charm and $Vtt$$ are non-zero. In fact even for daily PnL attribution where $dt = 1/252$ Charm can serve useful to monitor the drift in Delta for hedging purposes. Say a call option that is around strike price (more specifically, $\sigma\sqrt{t}$ up or down vs strike) and is expiring tomorrow, Charm can be very large. An important note here is: In real life time is discrete, for example hedging is conducted on a daily basis. But in BSM time is continuous, so as $dt \to 0$ Delta and Theta will be updated automatically in the next instant, so the contribution of the Charm term and $Vtt$ vanishes.

Why anything with higher order than $dt = 10^{-4}$ can be removed?
Given BSM considers time is continuous, if an term has a magnitude that is smaller than $dt$, as $dt \to 0$ that term will $\to 0$, hence we can safely remove that term.

Why $dt$ is so special here that we use it as the threshold?
The meaning of $dV$ here is really the option price change in an instant. What we really care about is how much option price change from time 0 to time $T$. This involves integrate $dV$ over $[0,T]$ as the limit of a sum of $N = \frac{T}{dt}$ infinitesimal steps ($dt\to0$). Over $[0,T]$ there are $N=T/dt$ steps. A term of size $dt^k$ sums to at most order $N\,dt^k = T\,dt^{k-1}$, which vanishes as $dt\to0$ if $k>1$. Terms of order $dt$ or larger must be kept.

Hence after removing the smaller term we arrive at this:

```math
dV = V_t\,dt + V_S\,dS + \frac{1}{2} V_{SS}(dS)^2
```

Next we square the GBM formula $dS = \mu S \, dt + \sigma S \, dW_t$ and arrive at:

```math
(dS)^2 = (\mu S\,dt + \sigma S\,dW_t)^2 = \mu^2 S^2 (dt)^2 + 2\mu\sigma S^2\,dt\,dW_t + \sigma^2 S^2 (dW_t)^2
```
We are going to put $(dS)^2$ into $dV$ later so we can do the same materiality test $dt = 10^{-4}$ for order of magnitude $\lt dt$:

| Term | Magnitude | Test Result | Comment |
|---|---|---|---|
| $\mu^2 S^2 (dt)^2$ | $(dt)^2$ | $10^{-8}$ | Remove |
| $2\mu\sigma S^2dtdW_t$ | $dt \cdot \sqrt{dt} = dt^{1.5}$| $10^{-6}$ | Remove |
| $\sigma^2 S^2 (dW_t)^2$ | $(\sqrt{dt})^2 = dt$ | $10^{-4}$ | Keep |

We also know $(dW_t)^2 = dt$, so we are left with:
```math
(dS)^2 = \sigma^2 S^2\,dt
```

Now we bring back $dS = \mu S dt + \sigma S dW_t$ and $(dS)^2 = \sigma^2 S^2 dt$ to $dV$:

```math
dV = V_t\,dt + V_S\,dS + \frac{1}{2} V_{SS}(dS)^2
```
We have:

```math
dV = V_t\,dt + V_S\,(\mu S \, dt + \sigma S \, dW_t) + \frac{1}{2} V_{SS}(\sigma^2 S^2\,dt)
```

We can finally rewrite to:

```math
dV = \left(V_t + \mu S V_S + \frac{1}{2}\sigma^2 S^2 V_{SS}\right) dt + \sigma S V_S dW_t
```

## Delta Hedged Portfolio $\Pi = V - \Delta S$

Just looking at an option V, it has random risk ($dWt$). Depend on different risk preference of investors, it is hard to give an option a "fair" price. 

Hence we establish a Delta hedged portfolio to mathematically prove that the randomness of options can be perfectly replicated/hedged using stock and cash. 

Once $dWt$ is hedged out, the portfolio $\Pi$ becomes a risk-free portfolio. Under a market of no arbitrage, any risk-free portfolio should yield a risk-free return $r$. In this way we remove the subjective risk preference and real-world expected return $\mu$ and lock in the fair price of an option. 

**In reality options are not always Delta hedged, does that void the Q measure?**
The answer is **No** - because the option price is determined by market makers, instead of speculators who do not hedge and take directional bet. Whenever you buy an option from the market makers, that option itself is Delta hedged by the market makers. If the market price is higher than what it is under the Q measure, sell-side banks will just arbitrage by selling the option at the higher price and hedge the Delta, and vice versa.
So the "cost" of that option is calculated under the Q measure from the sell-side. This enforces the **Law of One Price**. 

In real life, it is impossible for market makers to perfectly hedge continuously. In practice the hedge is usually discrete and is done only on a daily basis. This resulted in hedging PnL and model risk the desk will have to manage. Even with these limitations, the Q measure remains the common frame of reference for the entire derivatives world. The more sophisticated models (Local Vol, Heston, SLV) and PnL attributions are all an extension on this framework. 

A Delta hedged portfolio is ($\Delta = V_s$):

```math
\Pi = V - \Delta S
```

with the assumption that $\Delta$ does not change in the instant between $[t, t+dt]$:

```math
d\Pi = dV - \Delta_t dS
```
We need that assumption since technically speaking, $d\Pi = dV - \Delta dS - S d\Delta - d\Delta dS$. But here the definition of $d\Pi$ is interpreted as how much this portfolio has earned, not how much the portfolio value has changed. 

We can rewrite $d\Pi = dV - \Delta dS - S d\Delta - d\Delta dS$ to: 

```math
\underbrace{d(V - \Delta S)}_{\text{Portfolio Value Change}} = \underbrace{dV - \Delta dS}_{\text{P\&L}} - \underbrace{(S + dS) d\Delta}_{\text{Rebalancing with self financing}}
```

Here for the rebalancing term - this is done through self-financing where you short less stocks through borrowing money or vice versa. Of course here we are assuming no transaction cost. The rebalancing results in only an in-and-out between cash balance and stock, hence does not impact the portfolio gain. To consider the transaction cost, one way we can use is using Leland adjusted volatility (I won't go too deep in this project):

```math
\hat\sigma^2=\sigma^2\left(1\pm\sqrt{\frac{2}{\pi}}\,\frac{2c}{\sigma\sqrt{\delta t}}\right)
```

- $\hat{\sigma}$: cost-adjusted volatility
- $\sigma$: underlying volatility (annualized)
- $c$: one-way proportional transaction cost rate
- $\delta t$: rebalancing interval (in years)
- $+$: for the hedger who is short a vanilla option (short Gamma); transaction costs mean the option must be sold at a higher price
- $-$: for the hedger who is long the option

In another way to interpret this - in an instant between $[t,t+dt]$, at time $t$ we are Delta hedged using $\Delta t$ shares of stock, that amount of shares will not change in an instant. After time $dt$ at time $t + dt$, stock value changed by $dS$, option value changed by $dV$, hence my PnL is just simply $dV - \Delta tdS$.

Now we can finally piece the puzzles together, we know:

```math
d\Pi = dV - \Delta_t dS
```
where:
```math
dV = \left(V_t + \mu S V_S + \frac{1}{2}\sigma^2 S^2 V_{SS}\right) dt + \sigma S V_S dW_t
```
```math
\Delta = V_s
```
```math
dS = \mu S \, dt + \sigma S \, dW_t
```
so we get:
```math
d\Pi =  \left(V_t + \mu S V_S + \frac{1}{2}\sigma^2 S^2 V_{SS}\right) dt + \sigma S V_S dW_t - V_s(\mu S \, dt + \sigma S \, dW_t)
```
which is:
```math
d\Pi =  V_t dt + \underbrace{\mu S V_S dt}_{\text{cancelled}} + \frac{1}{2}\sigma^2 S^2 V_{SS} dt + \underbrace{\sigma S V_S dW_t}_{\text{cancelled}} - \underbrace{\mu S V_S dt}_{\text{cancelled}} - \underbrace{\sigma S V_S dW_t}_{\text{cancelled}}
```
or
```math
d\Pi =  V_t dt + \frac{1}{2}\sigma^2 S^2 V_{SS} dt
```
i.e.
```math
d\Pi =  \left(V_t + \frac{1}{2}\sigma^2 S^2 V_{SS}\right) dt
```
**We have just removed the Physical expected return $\mu$ and randomness $dW_t$ from the return of a delta hedged portfolio!!!**

In $\Pi = V - \Delta S$ we shorted $\Delta$ shares of stock. If there is dividend, we need to pay the dividend back to the ones lent us the shares. In a time of $dt$, each share pays $qSdt$ dividend. So the cash outflow of shorting $\Delta$ shares of stock is:

```math
-\Delta \cdot qS dt = -qS V_S dt
```
So if there is dividend, we should update $d\Pi$ to:
```math
d\Pi =  (V_t + \frac{1}{2}\sigma^2 S^2 V_{SS} - qSV_S) dt
```

## No Arbitrage condition

Assuming there can not be any arbitrage opportunity, a Delta hedged portfolio is risk-free, which means it has to earn the risk-free rate ($r$):

```math
d\Pi = r\Pi dt
```
We know $\Pi = V - \Delta S = V - V_S S$, so
```math
d\Pi = r (V - V_S S$) dt = (rV - rSV_S) dt
```
Plug in the $d\Pi =  \left(V_t + \frac{1}{2}\sigma^2 S^2 V_{SS}\right) dt$ from prior section:
```math
(V_t + \frac{1}{2}\sigma^2 S^2 V_{SS} - qSV_S) dt = (rV - rSV_S) dt
```
$dt$ cancels out:
```math
V_t + \frac{1}{2}\sigma^2 S^2 V_{SS} - qSV_S = rV - rSV_S
```
**We now arrive at the Black-Scholes PDE**
```math
\underbrace{V_t}_{\text{Theta decay}} + \underbrace{(r-q)S V_S}_{\text{Carry: financing cost of holding the } \Delta \text{ shares}} + \underbrace{\frac{1}{2}\sigma^2 S^2 V_{SS}}_{\text{Gamma return}} = rV
```
This describes if you spend $V$ dollar to buy an option and is Delta hedged, the P&L from the risk-free portfolio (Theta + Carry + Gamma) must equal the risk free return as if we deposit that $V$ dollar in the bank and deduct the carry cost of shorting the stock for Delta hedge.

## Feynman-Kac Formula

With the previous in mind, we can now understand that the option value at time 0 need to follow the below，because the value today is really the Risk-Neutral Measure pay off (Q) discounted back using risk-free rate (if having question why we can use risk-free rate without explicitly defining we are delta hedged in the formula, refer to prior section on Delta Hedged Portfolio):

```math
V_0 = e^{-rT} \mathbb{E}^{\mathbb{Q}}[\text{Payoff}(S_T)]
```
where
```math
\mathbb{E}^{\mathbb{Q}}[S_T] = F = S_0 e^{(r-q)T}
```

We can jump to the next section already with the above in mind. But for fun let's prove the above mathematically. This is the Feynman-Kac Formula, which is the bridge that shows why pricing a derivative by solving the Blakc-Scholes PDE yields the exact same value as taking a discounted risk-neutral expectation vis Monte Carlo simulation.

we can write the option value expectation at time $t$ as:
```math
V(S_t, t) = e^{-r(T-t)} \mathbb{E}_t^{\mathbb{Q}}[\text{Payoff}(S_T)]
```
or the present value of that option at time 0 as:

```math
\tilde{V}_t \equiv e^{-rt} V(S_t, t) = e^{-rT} \mathbb{E}_t^{\mathbb{Q}}[\text{Payoff}(S_T)]
```
where:
```math
\tilde{V}_t \equiv e^{-rt} V_t
```

for a small change in $\tilde{V}_t$ we can write it as a standard SDE:

```math
d\tilde{V}_t = (\text{Drift}) dt + (\text{Diffusion}) dW_t
```

$\tilde{V}_t$ is called a Martingale, where the best guess of its future value is just its value today given everything you know today. (e.g. You have earned $20 now. Flipping a coin and you earn $10 for head and lose $10 for tail, your holding is expected to follow a flat trend, which means the process is a Martingale).

So since $\tilde{V}_t$ is a Martingale and is not expected to go either up or down, and $dW_t$ has an expected value of $0$, $d\tilde{V}_t$ must have a drift of $0$. i.e. $\mathbb{E}_t[d\tilde{V}_t] = 0$

Per Ito's Lemma:

```math
df = f_t\,dt + f_S\,dS_t + 0.5\,f_{SS}\,(dS_t)^2
```
where:

```math
f_t = (e^{-rt})_t\,V + e^{-rt}\,V_t = \left(-r\,e^{-rt}\right)V + e^{-rt}\,V_t = e^{-rt}\left(-rV + V_t\right)
```
```math
f_S = e^{-rt}\,V_S
```
```math
f_{SS} = e^{-rt}\,V_{SS}
```
And we know

```math
dS_t = (r-q)\,S_t\,dt + \sigma S_t\,dW_t^{\mathbb{Q}}, \qquad (dS_t)^2 = \sigma^2 S_t^2\,dt
```

We get:

```math
d\left(e^{-rt}V\right) = e^{-rt}\left(-rV + V_t + (r-q)S\,V_S + \tfrac{1}{2}\sigma^2 S^2 V_{SS}\right)dt + e^{-rt}\,\sigma S\,V_S\,dW_t^{\mathbb{Q}}
```

We know $(-rV + V_t + (r-q)S\,V_S + \tfrac{1}{2}\sigma^2 S^2 V_{SS})$ has to be 0, and moving $-rV$ to the right, we have:

```math
V_t + (r-q)\,S\,V_S + \frac{1}{2}\,\sigma^2 S^2 V_{SS} = rV
```
**This is exactly the Black-Scholes PDE.**

# Black-Scholes-Merton Formula

In P measure, we know:

```math
dS_t = (\mu - q) S_t dt + \sigma S_t dW_t
```

In Q measure, we know:
```math
dS_t = (r - q) S_t dt + \sigma S_t dW_t
```
and 
```math
\frac{dS_t}{S_t} = (r - q) dt + \sigma dW_t^{\mathbb{Q}}
```
We know Itô's formula is:
```math
df = f'(S_t) dS_t + \frac{1}{2} f''(S_t) (dS_t)^2
```
We apply this on $\ln S_t$:
```math
d(\ln S_t) = \frac{1}{S_t} \left((r - q) S_t dt + \sigma S_t dW_t^{\mathbb{Q}}\right) + \frac{1}{2} \left(-\frac{1}{S_t^2}\right) \left(\sigma^2 S_t^2 dt\right)
```
- $f'(S_t) = \frac{1}{S_t}$
- $f''(S_t) = -\frac{1}{S_t^2}$
- $(dS_t)^2 = \sigma^2 S_t^2 (dW_t^{\mathbb{Q}})^2 = \sigma^2 S_t^2 dt$ (we remove any term that has an order of magnitude less than $dt$)

We can rewrite to:
```math
d(\ln S_t) = \left(r - q - \frac{1}{2}\sigma^2\right) dt + \sigma dW_t^{\mathbb{Q}}
```
Our ultimate goal is to calculate option price:

```math
C = DF \cdot \mathbb{E}^{\mathbb{Q}}[\max(S_T - K, 0)]
```
```math
P = DF \cdot \mathbb{E}^{\mathbb{Q}}[\max(K - S_T, 0)]
```
So to calculate this, we need to know what does $S_T$ looks like at time $T$. We now have the instantaneous change $d(\ln S_t)$, so we need to integrate all the small cahnges from $t = 0$ to $T$ to recover $S_T$.

Why can't we just integrate $d(S_t)$? You can try：

```math
S_T - S_0 = \color{red}{\int_0^T (r - q) S_t dt + \int_0^T \sigma S_t dW_t^{\mathbb{Q}}}
```
You'll see we indeed land on $S_T - S_0$ on the left side, but the the problem is that **the unknown $S_t$ also appears inside the integrals on the right**, so it doesn't give you $S_T$. This is why we have to resort to $d(\ln S_t)$ and calculates in the following:

```math
\ln S_T - \ln S_0 = \ln \frac{S_T}{S_0} = \int_0^T \left(r - q - \frac{1}{2}\sigma^2\right) dt + \int_0^T \sigma dW_t^{\mathbb{Q}} = \left(r - q - \frac{1}{2}\sigma^2\right) T + \sigma W_T^{\mathbb{Q}}
```

Brownian motion at time $T$ is normally distributed with $W_T^{\mathbb{Q}} \sim \mathcal{N}(0, T)$. Hence it can be rewritten as $\sqrt{T} Z$ where $Z \sim \mathcal{N}(0, 1)$. We can also take the EXP on both sides:

```math
S_T = S_0 \exp\left((r - q)T - \frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z\right)
```
One note on rewriting $W_T^{\mathbb{Q}} \sim \mathcal{N}(0, T)$ as $\sqrt{T} Z$ with $Z \sim \mathcal{N}(0, 1)$. We implement the standard normal distribution $Z$ for convience (mean = 0, variance = std dev = 1). IF we backtest it and we can see see it still yields $T$ as the variance.

```math
\mathop{\mathrm{Var}}(\sqrt{T} Z) = (\sqrt{T})^2 \cdot \mathop{\mathrm{Var}}(Z) = T \cdot 1 = T
```
This is also what the "Square-Root-of-Time Rule" comes from in finance, which says volatility scales with the square root of the time horizon, while varaince scales linearly with time:

```math
\sigma_T = \sigma_1 \sqrt{T}
```

- $\sigma_1$: volatility of the one-period (e.g. daily) log return
- $T$: number of periods
- $\sigma_T$: volatility of the $T$-period log return

This has the below application

- Daily volatility $\times \sqrt{252}$ = annualized volatility;
```math
\sigma_{\text{annual}} = 1\% \times \sqrt{252} \approx 15.87\%
```
This is the trader's "rule of 16": 16% annualised vol is about a 1% daily standard deviation.

- 1-day VaR $\times \sqrt{10} \approx$ 10-day VaR;
- The $\sigma\sqrt{T}$ in the denominator of the BSM formula.

As of here we can also make several observationas and identify some BIG assumptions of BSM:

- $\sigma$, i.e. volatility, is deemed as a constant here while we know it is constantly changing in real life. When spot goes down usually Vol goes up. If we are to graph the volatility skew, essentially what we would derive from this assumption is a straight flat line! In reality vol definitely does not behave like that and there is volatility skew/smile.

This is mitigated with models such as Local Vol and Stochastic Vol, which I will touch on in later projects.

- The Log return of $S_T$，i.e. $\ln \frac{S_T}{S_0}$, follows a normal distribution. The return of $S_T$ follows lognormal distribution. In reality stocks usually behave a fatter tail with extreme ups and downs happen much more often than what we would expected under normal distribution. For example:

Let's say SPX has an annualized vol of 20% (hence a daily vol of $\frac{\sigma_{\text{annual}}}{\sqrt{252}} = \frac{20\%}{15.87} \approx 1.26\%$). I am overstating here since in reality the vol is even lower. As per normal distribution expected, the below **actual** single day move probability is calcualted as:

| Date | SPX one-day move | In $\sigma$ | Expected once every ... under Normal Distribution |
|---|---|---|---|
| 2008-10-13 | +11.6% | $8.7\sigma$ | ~ $10^{15}$ years |
| 2008-10-28 | +10.8% | $8.1\sigma$ | ~ $10^{13}$ years |
| 2020-03-24 | +9.4% | $7.1\sigma$ | ~ $10^{10}$ years |
| 2025-04-09 | +9.5% | $7.2\sigma$ | ~ $10^{10}$ years |

The life of the universe is $1.4 \times 10^{10}$ years, and the above happened within 20 years.

Since $e^{A+B} = e^A \cdot e^B$, we can rewrite the formula to reflect Forward $F$ as $S_0 e^{(r-q)T}$:

```math
S_T = \underbrace{S_0 e^{(r-q)T}}_{F} \cdot \exp\left(-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z\right), \quad Z \sim \mathcal{N}(0, 1)
```

i.e.
```math
S_T = F \exp\left(-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z\right)
```
$Z$ stands for the random variable itself, when we are calculating for each possible $Z$, we write it as $z$:
```math
S_T(z) = F \exp\left(-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} z\right)
```

In real life a desk usually bases its pricing based on Forward $F$ and uses $e^{-(r-q)T}$ to discount back to Spot, because a stock distributes its dividend discretely, instead of continuously. There is also borrow/repo rate that need to be considered on top of risk-free rate $r$. All of that can be defined in the scope of $F$ (for example $F = (S_0 - \mathrm{PV}(\text{Divs})) e^{rT}$ to consider discrete dividend).

For a call to receive a payoff at expiry, we need $S_T>K$, i.e.
```math
F \exp\left(-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z\right) > K
```
Divide both sides by $F$. Since $F$ is positive, the inequality direction is unchanged:

```math
\exp\left(-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z\right) > \frac{K}{F}
```

Take $\ln$ of both sides. Since $\ln$ is increasing, the direction is again unchanged:

```math
-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z > \ln\left(\frac{K}{F}\right)
```
```math
-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} Z > -\ln\left(\frac{F}{K}\right)
```
Move the constant term to the right-hand side:

```math
\sigma\sqrt{T} Z > -\ln\left(\frac{F}{K}\right) + \frac{1}{2}\sigma^2 T
```
Divide both sides by the positive term to get:

```math
Z > -\frac{\ln\left(\frac{F}{K}\right) - \frac{1}{2}\sigma^2 T}{\sigma\sqrt{T}}
```

**Now we give a name to the right side of the equation, $d_2$**
```math
\boldsymbol{d_2 = \frac{\ln\left(\frac{F}{K}\right) - \frac{1}{2}\sigma^2 T}{\sigma\sqrt{T}}}
```
which means our prior equation is:
```math
Z > -d_2
```
As of here, it should be very clear that for a call option to have value (i.e. in-the-money), $Z$ needs to be larger than $-d_2$. So later when we calculate $\boldsymbol{N(d_2)}$, it is really just **the risk-neutral probability of being exercised (ITM) at expiry**. 
```math
P(S_T > K) = P(Z > -d_2) = P(Z < d_2) = N(d_2)
```
Let's also define $d_1$ which we will use later:
```math
\boldsymbol{d_1 = d_2 + \sigma\sqrt{T} = \frac{\ln\left(\frac{F}{K}\right) + \frac{1}{2}\sigma^2 T}{\sigma\sqrt{T}}}
```
Now for a call option, we can write its value now as the integral of all expected payoff, and discounted back:
```math
C = DF \int_{-\infty}^{+\infty} \max(S_T(z) - K, 0) \phi(z) dz
```

with

```math
\phi(z) = \frac{1}{\sqrt{2\pi}} e^{-\frac{z^2}{2}}, \quad DF = e^{-rT}
```
$\phi(z)$ here is just the Probability Density Function for a standard normal distribution, i.e. the height of the bell curve given value of $z$. $d_z$ is a very narrow width of $z$ on the horizontal axis of the bell curve. Mutiplying both and integrating gives us the area under the bell curve, i.e. the probability.

And we know when $z$ is less than $-d_2$ the pay off is $0$, so we can write the lower limit of the integral to $-d_2$:

```math
C = DF \int_{-d_2}^{+\infty} \max(S_T(z) - K, 0) \phi(z) dz
```

Now we can split the integral into two parts:
```math
C = DF \left( \underbrace{\int_{-d_2}^{+\infty} S_T(z) \phi(z) dz}_{I_1} - K \underbrace{\int_{-d_2}^{+\infty} \phi(z) dz}_{I_2} \right)
```

$I_2$ can be written as below, because normal distribution is symmetrical, so the area of integrating from $-d_2$ to $+\infty$, is equavalent to integrating from $-\infty$ to $d_2$.

```math
I_2 = P(Z > -d_2) = P(Z < d_2) = N(d_2)
```

For $I_1$, we know:
```math
S_T(z) = F \exp\left(-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T} z\right), \quad \phi(z) = \frac{1}{\sqrt{2\pi}} e^{-\frac{z^2}{2}}
```
Plug into $I_1$:
```math
I_1 = F \int_{-d_2}^{+\infty} e^{-\frac{1}{2}\sigma^2 T + \sigma\sqrt{T}z} \cdot \frac{1}{\sqrt{2\pi}} e^{-\frac{z^2}{2}} dz
```
Combine the two exponents and factor out $-\frac{1}{2}$:
```math
I_1 = F \int_{-d_2}^{+\infty} \frac{1}{\sqrt{2\pi}} \exp\left[-\frac{1}{2}\left(z^2 - 2\sigma\sqrt{T}z + \sigma^2 T\right)\right] dz
```
The expression in parentheses is exactly the perfect square $(z - \sigma\sqrt{T})^2$:
```math
I_1 = F \int_{-d_2}^{+\infty} \frac{1}{\sqrt{2\pi}} \exp\left[-\frac{1}{2}(z - \sigma\sqrt{T})^2\right] dz
```
Let

```math
u = z - \sigma\sqrt{T}, \quad du = dz
```
The lower limit of integration changes too. When $z$ equals $-d_2$:

```math
u = -d_2 - \sigma\sqrt{T} = -(d_2 + \sigma\sqrt{T}) = -d_1
```

The upper limit is still $+\infty$. So:

```math
I_1 = F \int_{-d_1}^{+\infty} \phi(u) du
```
Again, because normal distribution is symmetrical, so the area of integrating from $-d_1$ to $+\infty$, is equavalent to integrating from $-\infty$ to $d_1$.

```math
I_1 = F N(d_1)
```
We land on:
```math
C = DF \left[ F N(d_1) - K N(d_2) \right]
```
with 
```math
DF \cdot F = e^{-rT} \cdot S_0 e^{(r-q)T} = S_0 e^{-qT}
```
**We arrive at the BSM formula**
```math
C = S_0 e^{-qT} N(d_1) - K e^{-rT} N(d_2)
```
And for puts ($\text{Put payoff} = (K - S_T)^+ = \max(K - S_T, 0)$ and the integrated area is the other side of what is being used for Call):
```math
P = K e^{-rT} N(-d_2) - S_0 e^{-qT} N(-d_1)
```

# Greeks

If we write option value $V$ in one formula with $\phi = +1$ as Call, and $\phi = -1$ as Put:

```math
V = \phi \left[ S e^{-(q+b)T} N(\phi d_1) - K e^{-rT} N(\phi d_2) \right]
```

Before deducting the formula for each Greek, there is an important equation to go over first:
```math
S e^{-(q+b)T} n(d_1) = K e^{-rT} n(d_2)
```
- $n(d_1)$ is the the Probability Density Function for a standard normal distribution, similar to what I defined before as $\phi(z)$. The formula for $n(x)$ is:
```math
n(x) = \frac{1}{\sqrt{2\pi}} e^{-\frac{x^2}{2}}
```
We know:
```math
F = S e^{(r-q-b)T}
```

```math
d_1 = \frac{\ln\left(\frac{F}{K}\right) + \frac{1}{2}\sigma^2 T}{\sigma\sqrt{T}}
```

```math
d_2 = d_1 - \sigma\sqrt{T} = \frac{\ln\left(\frac{F}{K}\right) - \frac{1}{2}\sigma^2 T}{\sigma\sqrt{T}}
```
Now we let $n(d_1)$ divided by $n(d_2)$:

```math
\begin{aligned}
\frac{n(d_1)}{n(d_2)} &= \frac{\frac{1}{\sqrt{2\pi}} e^{-\frac{d_1^2}{2}}}{\frac{1}{\sqrt{2\pi}} e^{-\frac{d_2^2}{2}}} \\
&= e^{-\frac{d_1^2}{2} + \frac{d_2^2}{2}} \\
&= e^{-\frac{d_1^2 - d_2^2}{2}}
\end{aligned}
```
We know:
```math
d_1^2 - d_2^2 = (d_1 - d_2)(d_1 + d_2)
```
And:
```math
d_1 - d_2 = d_1 - \left(d_1 - \sigma\sqrt{T}\right) = \sigma\sqrt{T}
```
```math
d_1 + d_2 = \frac{2\ln\left(\frac{F}{K}\right)}{\sigma\sqrt{T}}
```
Hence:
```math
d_1^2 - d_2^2 = \sigma\sqrt{T} \times \frac{2\ln\left(\frac{F}{K}\right)}{\sigma\sqrt{T}} = 2\ln\left(\frac{F}{K}\right)
```
So we cam deduct:
```math
\begin{aligned}
F n(d_1) &= K n(d_2) \\
F e^{-rT} n(d_1) &= K e^{-rT} n(d_2) \\
F e^{-rT} &= S e^{(r-q-b)T} e^{-rT} = S e^{-(q+b)T} \\
\boxed{S e^{-(q+b)T} n(d_1) = K e^{-rT} n(d_2)}
\end{aligned}
```
## Delta
We know:
```math
C = S e^{-(q+b)T} N(d_1) - K e^{-rT} N(d_2)
```
And：
```math
d_1 = \frac{\ln\left(\frac{F}{K}\right) + \frac{1}{2}\sigma^2 T}{\sigma\sqrt{T}}
```

```math
\ln\left(\frac{F}{K}\right) = \ln\left(\frac{S e^{(r-q-b)T}}{K}\right) = \ln S - \ln K + (r-q-b)T
```

```math
d_1 = \frac{\ln S - \ln K + \left(r-q-b+\frac{1}{2}\sigma^2\right)T}{\sigma\sqrt{T}}, \qquad d_2 = d_1 - \sigma\sqrt{T}
```
Delta is taking the partial derivative of V with respect to S, so for the first term of Call ($N(d_1)$ is a function of $S$, $(u \cdot v)' = u'v + uv'$):
```math
\frac{\partial}{\partial S}\left[S e^{-(q+b)T} N(d_1)\right] = e^{-(q+b)T} N(d_1) + S e^{-(q+b)T} \frac{\partial N(d_1)}{\partial S}
```
Because $N'(x) = n(x)$：
```math
\frac{\partial N(d_1)}{\partial S} = n(d_1) \frac{\partial d_1}{\partial S}
```
For the second term of the call, $K e^{-rT}$ does not include $S$:
```math
\frac{\partial}{\partial S}\left[K e^{-rT} N(d_2)\right] = K e^{-rT} n(d_2) \frac{\partial d_2}{\partial S}
```
Both $d_1$ and $d_2$ only have $\ln S$ that contains S, and $\frac{d\ln S}{dS} = \frac{1}{S}$, so:
```math
\frac{\partial d_1}{\partial S} = \frac{1}{S\sigma\sqrt{T}}
```

```math
\frac{\partial d_2}{\partial S} = \frac{1}{S\sigma\sqrt{T}}
```
We arrive at the below after considering everything above:
```math
\frac{\partial C}{\partial S} = e^{-(q+b)T} N(d_1) + \left[S e^{-(q+b)T} n(d_1) - K e^{-rT} n(d_2)\right] \frac{1}{S\sigma\sqrt{T}}
```
The value in the bracket is 0, so: 
```math
\Delta_{\text{call}} = e^{-(q+b)T} N(d_1)
```
And based on put-call parity:
```math
C - P = S e^{-(q+b)T} - K e^{-rT}
```
Differentiate both sides with respect to $S$:
```math
\Delta_{\text{call}} - \Delta_{\text{put}} = e^{-(q+b)T}
```
So:
```math
\Delta_{\text{put}} = e^{-(q+b)T}\left[N(d_1)-1\right] = -e^{-(q+b)T} N(-d_1)
```
Or 
```math
\color{red}{\boldsymbol{\Delta = \phi e^{-(q+b)T} N(\phi d_1)}}
```

```math
\phi = \begin{cases} +1 & \text{call} \\ -1 & \text{put} \end{cases}
```

## Gamma
We take the derivative again on Delta with respect to S (recall $\frac{\partial N(d_1)}{\partial S} = n(d_1) \frac{\partial d_1}{\partial S}$ and $\frac{\partial d_1}{\partial S} = \frac{1}{S\sigma\sqrt{T}}$):

```math
\Gamma = \phi e^{-(q+b)T} n(\phi d_1) \cdot \phi \frac{\partial d_1}{\partial S} = \color{red}{\frac{e^{-(q+b)T} n(d_1)}{S\sigma\sqrt{T}}}
```

Note $\phi$ here is squared and become $+1$ no matter it is put or call. The $\phi$ within the Probability Density Function is squared (it is an even function and symmetric with respect to y-axis).

```math
n(x) = \frac{1}{\sqrt{2\pi}} e^{-\frac{x^2}{2}}
```
```math
(\phi d_1)^2 = \phi^2 d_1^2 = d_1^2
```
This shows Gamma is the same for the same options no matter if it is put or call. 

## Vega

Again, we know:
```math
C = S e^{-(q+b)T} N(d_1) - K e^{-rT} N(d_2)
```
```math
d_1 = \frac{\ln S - \ln K + \left(r-q-b+\frac{1}{2}\sigma^2\right)T}{\sigma\sqrt{T}}, \qquad d_2 = d_1 - \sigma\sqrt{T}
```
Given $N'(x) = n(x)$ and $d_1$ and $d_2$ are the only two variables include $\sigma$：
```math
\frac{\partial C}{\partial \sigma} = S e^{-(q+b)T} n(d_1) \frac{\partial d_1}{\partial \sigma} - K e^{-rT} n(d_2) \frac{\partial d_2}{\partial \sigma}
```
We know $n(x) = \frac{1}{\sqrt{2\pi}} e^{-\frac{x^2}{2}}$, we can write:
```math
n(d_2) = \frac{1}{\sqrt{2\pi}} e^{-\frac{(d_1-\sigma\sqrt{T})^2}{2}}
```
And because:
```math
-\frac{(d_1-\sigma\sqrt{T})^2}{2} = -\frac{d_1^2-2d_1\sigma\sqrt{T}+\sigma^2 T}{2} = -\frac{d_1^2}{2} + d_1\sigma\sqrt{T} - \frac{\sigma^2 T}{2}
```
We can prove:
```math
n(d_2) = \frac{1}{\sqrt{2\pi}} e^{-\frac{(d_1-\sigma\sqrt{T})^2}{2}} = \frac{1}{\sqrt{2\pi}} e^{-\frac{d_1^2}{2} + d_1\sigma\sqrt{T} - \frac{\sigma^2 T}{2}} = n(d_1) e^{d_1\sigma\sqrt{T}-\frac{\sigma^2 T}{2}}
```
We can rewrite the exponent:
```math
d_1\sigma\sqrt{T} - \frac{\sigma^2 T}{2} = \ln\frac{S}{K} + (r-q-b)T
```
Hence:
```math
n(d_2) = n(d_1) \frac{S}{K} e^{(r-q-b)T}
```
Multiply both sides by $K e^{-rT}$:
```math
K e^{-rT} n(d_2) = S e^{-(q+b)T} n(d_1)
```
Hence we can rewrite the previous $\frac{\partial C}{\partial \sigma}$ equation:
```math
\frac{\partial C}{\partial \sigma} = S e^{-(q+b)T} n(d_1) \frac{\partial d_1}{\partial \sigma} - K e^{-rT} n(d_2) \frac{\partial d_2}{\partial \sigma}
```
```math
\frac{\partial C}{\partial \sigma} = S e^{-(q+b)T} n(d_1) \frac{\partial d_1}{\partial \sigma} - S e^{-(q+b)T} n(d_1) \frac{\partial d_2}{\partial \sigma}
```
```math
\frac{\partial C}{\partial \sigma} = S e^{-(q+b)T} n(d_1) \left(\frac{\partial d_1}{\partial \sigma} - \frac{\partial d_2}{\partial \sigma}\right)
```
We can simplify:
```math
\frac{\partial (d_1-d_2)}{\partial \sigma} = \frac{\partial (\sigma\sqrt{T})}{\partial \sigma} = \sqrt{T} \cdot \frac{\partial \sigma}{\partial \sigma} = \sqrt{T} \cdot 1 = \sqrt{T}
```
Finally we conclude:
```math
\color{red}{\text{Vega} = \frac{\partial C}{\partial \sigma} = S e^{-(q+b)T} \sqrt{T} n(d_1)}
```
We know both Put and Call have the same Vega if their terms are identical. This is because if you take the derivative with respect to $\sigma$ in put call parity you will see they are the same:
```math
C - P = S e^{-(q+b)T} - K e^{-rT}
```
```math
\frac{\partial C}{\partial \sigma} - \frac{\partial P}{\partial \sigma} = 0
```
A math example:
Say $S=K=100$, $r=5\%$, $q=2\%$, $b=1\%$, $\sigma=20\%$, $T=1$:

- $d_1 = 0.2$，$n(d_1) \approx 0.3910$
- $\text{Vega} = 100 \times e^{-0.03} \times 1 \times 0.3910 \approx 37.95$

**This is the Vega for $\sigma$ chaning by $1.00$ (100 vol points).** Usually a desk will report Vega in terms of 1 vol point change. So we need to divide the result by 100 and arrive at 0.379. 

## Rho
We know:
```math
V = \phi S e^{-(q+b)T} N(\phi d_1) - \phi K e^{-rT} N(\phi d_2)
```
```math
d_1 = \frac{\ln\frac{S}{K} + \left(r-q-b+\frac{\sigma^2}{2}\right)T}{\sigma\sqrt{T}}, \qquad d_2 = d_1 - \sigma\sqrt{T}
```
$d_1$ only has $r$ in the denominator where it has $rT$:
```math
\frac{\partial d_1}{\partial r} = \frac{T}{\sigma\sqrt{T}} = \frac{\sqrt{T}}{\sigma}
```
And we know $d_1$ and $d_2$ only has a difference of $\sigma\sqrt{T}$ which does not have $r$:
```math
\frac{\partial d_2}{\partial r} = \frac{\sqrt{T}}{\sigma}
```
Now we take the derivative with respect to $r$ for the first half of the $V$ equation:
```math
\frac{\partial}{\partial r}\left[\phi S e^{-(q+b)T} N(\phi d_1)\right] = \phi S e^{-(q+b)T} n(\phi d_1) \phi \frac{\partial d_1}{\partial r}
```
Because $\phi^2 = 1$，$n(-x) = n(x)$ we can write it as:
```math
S e^{-(q+b)T} n(d_1) \frac{\sqrt{T}}{\sigma}
```
Now we take the derivative with respect to $r$ for the second half of the $V$ equation (note both $e^{-rT}$ and $d_2$ have $r$ so we need to use product rule):
```math
\frac{\partial}{\partial r}\left[-\phi K e^{-rT} N(\phi d_2)\right] = \phi K T e^{-rT} N(\phi d_2) - K e^{-rT} n(d_2) \frac{\sqrt{T}}{\sigma}
```
So $\rho$ can be written as:
```math
\rho = \frac{\sqrt{T}}{\sigma}\left[S e^{-(q+b)T} n(d_1) - K e^{-rT} n(d_2)\right] + \phi K T e^{-rT} N(\phi d_2)
```
The value in the bracket is zero. We know $n(x) = \frac{1}{\sqrt{2\pi}} e^{-x^2/2}$ so we can write:
```math
\frac{n(d_2)}{n(d_1)} = e^{\frac{d_1^2-d_2^2}{2}}
```
And we know:
```math
\frac{d_1^2-d_2^2}{2} = \frac{(d_1-d_2)(d_1+d_2)}{2} = \frac{\sigma\sqrt{T}(2d_1-\sigma\sqrt{T})}{2} = d_1\sigma\sqrt{T} - \frac{\sigma^2 T}{2}
```
Bring in the $d_1$ formula from the start of this Rho section:
```math
d_1\sigma\sqrt{T} - \frac{\sigma^2 T}{2} = \ln\frac{S}{K} + (r-q-b)T
```
Hence:
```math
\frac{n(d_2)}{n(d_1)} = e^{\frac{d_1^2-d_2^2}{2}} = e^{\ln\frac{S}{K} + (r-q-b)T}
```
```math
n(d_2) = n(d_1) \frac{S}{K} e^{(r-q-b)T}
```
Multiply both sides by $K e^{-rT}$:
```math
K e^{-rT} n(d_2) = S e^{-(q+b)T} n(d_1)
```
We have proven the formula in the bracket has a value of 0, so we can write $\rho$ as:
```math
\color{red}{\rho = \phi K T e^{-rT} N(\phi d_2)}
```
Long call has a positive rho, long put has a negative rho. With a math example: $S=K=100$, $r=5\%$, $q=2\%$, $b=0$, $\sigma=20\%$, $T=1$:
- $d_1$ = 0.25, $d_2$ = 0.05
- $\rho_{\text{call}} = 100e^{-0.05} N(0.05) \approx 49.46$
Hence for every 1 bps, rho is ~0.00495

## DivRho (Diva)

We know:
```math
\begin{aligned}
V &= \phi \left[ S e^{-(q+b)T} N(\phi d_1) - K e^{-rT} N(\phi d_2) \right] \\
d_1 &= \frac{\ln\frac{S}{K} + \left(r-q-b+\frac{\sigma^2}{2}\right)T}{\sigma\sqrt{T}}, \qquad d_2 = d_1 - \sigma\sqrt{T}
\end{aligned}
```
We can write:
```math
\frac{\partial V}{\partial q} = -\phi T S e^{-(q+b)T} N(\phi d_1) + S e^{-(q+b)T} n(d_1) \frac{\partial d_1}{\partial q} - K e^{-rT} n(d_2) \frac{\partial d_2}{\partial q}
```
We can deduct that:
```math
\frac{\partial d_1}{\partial q} = \frac{\partial d_2}{\partial q} = -\frac{\sqrt{T}}{\sigma}
```
And we know the below is true from our Rho section:
```math
S e^{-(q+b)T} n(d_1) = K e^{-rT} n(d_2)
```
This means we can cancel out the last two terms of the $\frac{\partial V}{\partial q} $ equation:
```math
\frac{\partial V}{\partial q} = -\phi T S e^{-(q+b)T} N(\phi d_1)
```
And we know $\Delta = \phi e^{-(q+b)T} N(\phi d_1)$:
```math
\color{red}{\text{DivRho} = -T S \Delta}
```

Because in our model dividend and borrow appear together as $q+b$, we can conclude that (only if both are continuous, which is not true in practice where many dividend is discrete):
```math
\color{red}{\frac{\partial V}{\partial q} = \frac{\partial V}{\partial b}}
```
```math
\color{red}{\text{DivRho} = \text{BorrowRho}}
```

Math example: Call, $S=K=100$, $r=5\%$, $q=2\%$, $b=0$, $\sigma=20\%$, $T=1$:
```math
\begin{aligned}
d_1 &= 0.25, \qquad \Delta = e^{-0.02} N(0.25) \approx 0.5869 \\
\text{DivRho} &\approx -58.69
\end{aligned}
```
- This is $q$ change by 100%. For 1% increase in $q$, $V$ will change by ~-0.587, for 1bp increase, change by ~-0.00587
- A call has negative DivRho because higher $q$ will lower the forward. You can also think that the hedge cost of the call sellers is lower, so they will charge a lower call premium.

## Theta
We know:
```math
V = \phi S e^{-(q+b)T} N(\phi d_1) - \phi K e^{-rT} N(\phi d_2)
```
```math
d_1 = \frac{\ln\frac{S}{K} + \left(r-q-b+\frac{\sigma^2}{2}\right)T}{\sigma\sqrt{T}}, \qquad d_2 = d_1 - \sigma\sqrt{T}
```
We take the derivative with respect to $T$ in $V$ equation:
```math
\begin{aligned}
\frac{\partial V}{\partial T} = \phi \big[&-(q+b)S e^{-(q+b)T} N(\phi d_1) + S e^{-(q+b)T} n(\phi d_1) \phi \frac{\partial d_1}{\partial T} \\
&+ rK e^{-rT} N(\phi d_2) - K e^{-rT} n(\phi d_2) \phi \frac{\partial d_2}{\partial T}\big]
\end{aligned}
```
We already know:
```math
S e^{-(q+b)T} n(d_1) = K e^{-rT} n(d_2)
```
Hence we can simplify the $\frac{\partial V}{\partial T}$ formula a bit:
```math
S e^{-(q+b)T} n(\phi d_1) \phi \frac{\partial d_1}{\partial T} - K e^{-rT} n(\phi d_2) \phi \frac{\partial d_2}{\partial T} = S e^{-(q+b)T} n(d_1) \left(\frac{\partial d_1}{\partial T} - \frac{\partial d_2}{\partial T}\right) = \frac{S e^{-(q+b)T} n(d_1) \sigma}{2\sqrt{T}}
```
So we arrive at the below for Theta:
```math
\color{red}{\Theta = -\frac{S e^{-(q+b)T} n(d_1) \sigma}{2\sqrt{T}} - \phi r K e^{-rT} N(\phi d_2) + \phi (q+b) S e^{-(q+b)T} N(\phi d_1)}
```
A math example: $S=K=100$, $T=1$, $r=5\%$, $q=2\%$, $b=0$, $\sigma=20\%$, which gives $d_1=0.25$, $d_2=0.05$.
```math
\Theta \approx -3.790 - 2.473 + 1.174 = -5.089 \quad \text{ (annual)}
```
If reporting in trading day, need to divide it by 252.

I want to comment here on the day convention of 365 and 252. It makes sense if you divide the Theta by both of them, they just tell you different things:
- Divide by 365: Mathmatically speaking, the time we use in our BSM formula is based on a full year which is 365 days. Dividend ($q$), interest rate ($r$), borrow ($b$) are all calculated base on 365 days. So this gives the literal one-day decay of option value $V$
- Then why divide by 252? This is because market is not open on the weekend. So if we log 3-day worth of Theta on Monday, it will create a PnL noise. So the desk may look at $\frac{Theta}{252}$ to see how much P&L from other Greeks (e.g. Gamma, Vega) they need to make to cover their Theta decay. 
- In our Py script we will calculate the per annum Theta, so we have the flexbility to define however we want in terms of daily Theta.

## $\text{Vanna} \left(\frac{\partial \Delta}{\partial \sigma}\right)$
we already know the formula for $\Delta$
```math
\Delta = \phi e^{-(q+b)T} N(\phi d_1)
```
So Vanna can be written as:
```math
\frac{\partial \Delta}{\partial \sigma} = \phi e^{-(q+b)T} n(\phi d_1) \cdot \phi \frac{\partial d_1}{\partial \sigma}
```
We calculate $\frac{\partial d_1}{\partial \sigma}$:
```math
\frac{\partial d_1}{\partial \sigma} = -\frac{\ln(F/K)}{\sigma^2\sqrt{T}} + \frac{1}{2}\sqrt{T} = -\frac{1}{\sigma}\left(\frac{\ln(F/K)}{\sigma\sqrt{T}} - \frac{1}{2}\sigma\sqrt{T}\right) = -\frac{d_2}{\sigma}
```
So we can simplify Vanna to the below ($\phi^2 = 1$):
```math
\color{red}{\text{Vanna} = -e^{-(q+b)T} n(d_1) \frac{d_2}{\sigma}}
```
Math example:
$S=K=100$, $T=1$, $r=5\%$, $q=2\%$, $b=0$, $\sigma=20\%$:
- $d_1=0.25$，$d_2=0.05$，$n(d_1)\approx0.3867$
- $\text{Vanna}\approx-0.0947$ (for 100 vol points change)
- For each vol point, $\Delta$ changes by ~0.000947

## $\text{Volga} \left(\frac{\partial \text{Vega}}{\partial \sigma}\right)$

We know Vega is:
```math
\text{Vega} = S e^{-(q+b)T} \sqrt{T} n(d_1)
```
Then Volga can be written as ($d_1$ is the only term that has $\sigma$):
```math
\text{Volga} = \frac{\partial \text{Vega}}{\partial \sigma} = S e^{-(q+b)T} \sqrt{T} n'(d_1) \frac{\partial d_1}{\partial \sigma}
```
We know:
```math
n(x) = \frac{1}{\sqrt{2\pi}} e^{-x^2/2}
```
```math
n'(x) = -x n(x)
```
So we can rewrite:
```math
n'(d_1) = n(d_1)(-d_1)\frac{\partial d_1}{\partial \sigma}
```
Now we tackle $\frac{\partial d_1}{\partial \sigma}$ like the below:
```math
\begin{aligned}
d_1 &= \frac{\ln\frac{S}{K} + (r-q-b)T}{\sigma\sqrt{T}} + \frac{\sigma\sqrt{T}}{2} \\
\frac{\partial d_1}{\partial \sigma} &= -\frac{\ln\frac{S}{K} + (r-q-b)T}{\sigma^2\sqrt{T}} + \frac{\sqrt{T}}{2} = -\frac{d_2}{\sigma}
\end{aligned}
```
So finally we can write Volga as:
```math
\color{red}{\text{Volga} = \text{Vega} \cdot \frac{d_1 d_2}{\sigma}}
```
Math example: $S=100$, $K=120$, $T=1$, $\sigma=20\%$, $r=q=b=0$
- $d_1=-0.812$，$d_2=-1.012$
- $\text{Vega}=28.70$, $\text{Volga}=117.8$(per 100 vol points change)
- Hence for each vol point change, Vega(1%) is 0.287, Volga will be 0.0118 (i.e. $\text{Volga} \times 10^{-4}$)
- i.e. for 1 vol point change, Vega(1%) will change by 0.0118
