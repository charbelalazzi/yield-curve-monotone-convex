# GBP SONIA Curve - Monotone-Convex Interpolation

A from-scratch bootstrapping + interpolation engine that builds an arbitrage-free
GBP SONIA discount / forward curve from market instruments.
An interest-rate curve builder of the kind used on a trading/risk desk, implemented from scratch.

![GBP SONIA monotone-convex forward curve](sonia_curve.png)

## Overview
- Builds a complete 0–30Y GBP SONIA curve end to end: market quotes (illustrative — not a live or proprietary feed) → bootstrapped zero rates → continuous instantaneous forward curve.
- Core interpolation (Hagan–West monotone convex, 2006) implemented from scratch — no curve libraries.
- Realistic instrument structure: money-market deposits (short end) + OIS par swaps
  (mid/long end), including gapped long-end tenors (15 / 20 / 30Y).
- Stress Scenario instrument structure: feeding a synthetic humped/inverted zero curve straight into build_curve and analyzing the results

## Pipeline
market rates → calibrate (bootstrap) → zero rates at pillars → monotone-convex
interpolation → continuous forward curve → Stress test

## Features
- **Instrument-generic calibration** — a type-agnostic loop; each instrument (Deposit / OIS) solves its own node. Deposits are bootstrapped using a closed-form formula; OIS pillars are bootstrapped iteratively via root-finding(brentq).
- **Long-end gap handling** — OIS whose annual cashflows fall on non-pillar years (11–14, 16–19, 21–29) are bootstrapped iteratively against the interpolated curve — bootstrap and interpolation treated as one coupled system.
- **Monotone-convex interpolation** — Interpolates forwards that are positive, continuous, local, and reprice the inputs; using a localized four-case quadratic reshaping formula for monotonicity + a node "collar" for positivity.
- **Validation** — repricing (avg forward per interval = discrete forward) and rate recovery (integrate forward → input zero rate)Input zero rates are recovered to ~1e-7; the forward is 
- **Comparison** — overlay against raw (piecewise-constant) interpolation.
- **Stress testing** — legal humped/inverted curves stay positive (case-4 peak capping); arbitrageable curves are flagged (negative forwards), not hidden.

## Talking points
- Why monotone-convex over cubic splines: guaranteed positive forwards, locality, and stable (non-leaking) bucket hedges.
- The *conditional* positivity guarantee — positive forwards only when the discrete forwards are positive; the stress tests show both sides.
- The forward-leads-spot relationship, read directly off the curve.

## Tech stack
Python · NumPy · SciPy (brentq) · Matplotlib · Jupyter

## How to run
Open `monotone_convex.ipynb` and run top to bottom.
Requires: numpy, scipy, matplotlib.

## Limitations
- Illustrative market data (not live/proprietary).
- Simplified conventions: ACT/365, annual OIS, no business-day adjustment or stub periods.
- Pedagogical implementation — clarity over production speed.
- No real-time instrument pricing.
- integrated numerically (trapezoidal) when computing zero rates Known refinement, not implemented: the per-interval integral is analytic. Since ∫g dx = 0 over any complete interval, the integral of the forward across it is exactly f_d × h, so zero rates at pillars could be evaluated in closed form rather than sampled — making recovery exact and cutting calibration time by roughly an order of magnitude.

## Reference
P. Hagan & G. West, *Interpolation Methods for Curve Construction* (2006).