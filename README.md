# MCMC Sampling with q/KDB+ · Chapter Six: Latent States, Online

Stochastic volatility by particle MCMC, in q, written to be read beside its pseudo-code. A particle
filter carries a cloud of guesses at each day's volatility through the returns: resample, move, weigh.
Its by-product is an unbiased estimate of the likelihood with the volatility path integrated out.
Put into Chapter One's Metropolis–Hastings unchanged, that gives particle marginal Metropolis–Hastings,
which is exact for any number of particles. Pin one particle to the current path and the filter becomes
a Gibbs step for the whole path: particle Gibbs, with ancestor sampling. Then the filter runs alone,
online: volatility a day at a time on returns the fit never saw, and spread, volatility and the
efficient price a print at a time, behind a tickerplant.

**Read it:** <https://rohanshiloh.github.io/mcmc-particle/>

## Files

| File | What it is |
|---|---|
| `index.html` | The document: the slow introduction, the filter, PMMH, particle Gibbs, pseudo-code ↔ q, the labs |
| `mcmc.q` | Chapter One's engine, `.mc`, unchanged: PMMH is its `.mc.brw`, the pilot its `.mc.am` |
| `gibbs.q` | Chapter Two's `.gb`, unchanged: the driver particle Gibbs runs in, and the ESS |
| `pf.q` | `.pf`: resampling (`syst`, `mult`), the filter (`start`, `step`, `ll`, `run`, `runE`), `pmmh`, `pilot`, conditional SMC (`csmc`) |
| `models.q` | The labs' models as `pf.q` wants them: `.lin .svb .svl .on .tk`, and Chapter Two's `.svm .ksc` for comparison |
| `rt.q` | The filter as a tickerplant subscriber: `upd`, one particle cloud per sym, a `latent` table |
| `dump.q` | Runs every lab on seed 42: `pfDump[]` writes `pfData.txt`, `chainDump[]` writes `bench/*.csv` |
| `pf_check.py` | The PyKX check: the filter and conditional SMC matched exactly by NumPy on the same draws, unbiasedness against Kalman, the prior against SciPy |
| `charts.py` | Draws the *Measured* charts and puts every quoted number into `index.html`, from `bench/` |

## Run it

```
cd ~/Code/mcmc-particle && printf 'pfDump[]\nchainDump[]\n\\\\\n' | q dump.q
cd ~/Code/mcmc-particle && python3 pf_check.py    # ends: all checks passed
cd ~/Code/mcmc-particle && python3 charts.py      # charts and numbers into index.html
```

About twenty minutes for `dump.q`, most of it the PMMH labs. `pf_check.py` needs `pykx numpy scipy`;
`charts.py` needs `numpy pandas`. Behind a chained tickerplant on 5010:

```
cd ~/Code/mcmc-particle && q rt.q localhost:5010 -p 5013
```

## The labs

| Lab | Question | Method |
|---|---|---|
| A1 | Is the filter's likelihood right? | against the Kalman filter, where it is exact |
| A2 | Why resample, and how? | never, multinomial, systematic, systematic below N/2 |
| A3 | How many particles, and why keep the estimate? | PMMH at N = 10 … 320; the refreshed chain, for contrast |
| B1 | One posterior, four ways | Chapter Two's single-site and seven-normal samplers, PMMH, particle Gibbs |
| B2 | Does the whole path move? | particle Gibbs with and without ancestor sampling |
| B3 | Leverage: a model Chapter Two could not sample | PMMH with ρ; tomorrow's volatility after a fall |
| C1 | Online, on days the fit never saw | one filter step a day; forecast quantiles by regime |
| C2 | Spread, volatility and the efficient price, print by print | the filter in `rt.q`'s `upd`, against Roll's moment estimate |

## Companions

- [Chapter One: Metropolis–Hastings](https://rohanshiloh.github.io/mcmc-metropolis-hastings/)
- [Chapter Two: Gibbs Sampling](https://rohanshiloh.github.io/mcmc-gibbs-sampling/): the stochastic-volatility samplers Lab B1 runs beside these
- [Chapter Three: Gradients](https://rohanshiloh.github.io/mcmc-gradients/)
- [Anatomy of a Fill](https://rohanshiloh.github.io/exec-tca-stack/): the trade table `rt.q` subscribes to
