# SIR model of Canada's Omicron wave (Dec 2021 – May 2022)

A MATLAB project that fits a basic SIR (Susceptible–Infected–Recovered) model to weekly
reported COVID-19 cases in Canada during the Omicron wave, and reports how well, and where, it fits.

![Fitted SIR model vs reported weekly cases](figs/fit_vs_data.png)
*The model reproduces the first Omicron wave (R² = 0.90, Dec–Feb) but, as a single-wave
model, misses the March plateau and the BA.2 wave in April (R² = 0.71 over all 26 weeks).*

## Data
- Our World in Data COVID-19 dataset, final GitHub snapshot (OWID stopped updating it on
  19 Aug 2024). Canada rows for 1 Nov 2021 – 30 Jun 2022 are in
  `data/canada_owid_2021-11-01_2022-06-30.csv`; provenance and a command to recreate the
  file are in `data/README.md`.
- In this version, case counts come from the WHO COVID-19 Dashboard and are **weekly totals**
  dated on Sundays. The fit uses the 26 weeks ending 5 Dec 2021 to 29 May 2022: 2,080,542
  reported cases (5.4% of the population of 38,454,328).
- Licence: CC BY 4.0. Data: Our World in Data (https://ourworldindata.org/coronavirus);
  case counts originally from the WHO COVID-19 Dashboard.

## Method
- **Model:** dS/dt = −βSI, dI/dt = βSI − γI, dR/dt = γI, as fractions of the population,
  with nobody immune at the start.
- **Observation:** the model's new infections in each week (population × drop in S) are
  compared with reported weekly cases, assuming every infection is reported.
- **Fitting:** β, γ and the initial infected fraction I0 (t = 0 on Mon 29 Nov 2021) by least
  squares, using `lsqnonlin` with wide bounds, or `fminsearch` on log-transformed parameters
  if the Optimization Toolbox is unavailable, from 60 starting guesses.
- **Uncertainty:** moving-block residual bootstrap (200 replicates, 4-week blocks).

## Results
|  | Estimate | Bootstrap 95% interval |
|---|---|---|
| β | 5.40 per day | 2.09 – 6.18 |
| γ | 5.30 per day | 2.04 – 6.07 |
| β/γ | 1.019 | 1.018 – 1.029 |
| 1/γ (infectious period) | 4.5 hours | 4.0 – 11.8 hours |
| I0 | 342 people | 184 – 4,241 |

58 of 60 starting guesses reach the same best fit.

| Period | RMSE (cases/week) | R² | Model total vs reported |
|---|---|---|---|
| All 26 weeks | 38,258 | 0.71 | 70% |
| First wave (weeks ending 5 Dec – 27 Feb) | 26,923 | 0.90 | 97% |
| Later (6 Mar – 29 May) | 46,931 | −8.6 | 2% |

Reported cases peaked in the week ending 9 Jan 2022 (293,833); the model peaks in the week
ending 16 Jan (257,284): one week late and 12.4% low. The model's two highest weeks differ
by only 0.7% and its infection rate peaks on 10 Jan, so the one-week timing error is fragile.

![Bootstrap refits of beta and gamma](figs/bootstrap_beta_gamma.png)
*Each dot is one bootstrap refit. They fall on a line: the data pin down the ratio β/γ but not β and γ separately.*

## Limitations
- **No prior immunity and no reporting fraction.** With everyone susceptible and every
  infection reported, the model's epidemic must burn out after infecting about 4% of
  Canadians, which forces β/γ close to 1 and an infectious period of hours. The fitted rates
  describe the shape of the reported curve, not Omicron's biology; β/γ should not be read
  as Omicron's R0.
- **Single wave.** A constant-parameter SIR model produces one peak, so the March plateau
  and the BA.2 wave in April are missed (the model has 2% of reported cases from March on).
- **Testing changes.** Several provinces restricted PCR testing around the turn of 2022, so
  reported cases understate infections, especially around and after the peak.
- **Weekly, report-date data.** Weeks are assumed to run Monday–Sunday; timing cannot be
  resolved better than a week.
- **Bootstrap intervals** measure how stable the fit is to resampled residuals, not
  uncertainty in true transmission parameters. The residuals are mostly systematic misfit,
  and 13% of resampled values were clipped at 0.
- **No out-of-sample test.** The model was not used to forecast.

## How to run
Run `run_spreadmodel.m` in MATLAB (tested with R2025b). It takes about 1.5–2 minutes, prints
the fit, metrics and intervals, and saves figures to `figs/`. Set `nBoot = 0` in the script to
skip the bootstrap. The Optimization Toolbox is optional. `demo_sir.m` shows an illustrative SIR
run with textbook parameters.

## Files
| File | Purpose |
|---|---|
| `run_spreadmodel.m` | Main script: data, fit, metrics, bootstrap, figures |
| `sir_model.m` | SIR equations |
| `simulate_sir.m` | Solves the model and returns weekly incidence (3 s limit per solve) |
| `fit_residuals.m`, `fit_sir.m` | Residuals and multistart least-squares fit |
| `fit_metrics.m` | RMSE, R², peak timing and height |
| `bootstrap_sir.m` | Moving-block residual bootstrap |
| `demo_sir.m` | Illustrative SIR run |
| `data/` | Data extract and provenance |
| `figs/` | Saved figures |
