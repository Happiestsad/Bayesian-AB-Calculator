# Bayesian A/B Calculator

A zero-dependency web application implementing pure mathematical engines for **Bayesian A/B Testing**, **Sample Size Estimation**, **Anti-Peeking Sequential Testing**, and **Multi-Armed Bandit Simulations**.

## Features

1. **Bayesian A/B Hypothesis Calculator** ([src/bayesian.js](src/bayesian.js))
   - **Conversion Rate (Beta-Binomial)**: Conjugate Beta posteriors with exact 1D adaptive Gauss-Legendre numerical integration for $P(B > A)$, Expected Loss $\mathcal{L}(A), \mathcal{L}(B)$, ROPE decomposition, exact Credible Intervals for $p_B - p_A$ and relative lift, and closed-form Bayes Factor $BF_{10}$.
   - **Continuous / Revenue (Student-t)**: Exact Student-t marginal posteriors with Welch-approximated Bayes Factor, ROPE, and Expected Loss.
2. **Sample Size & Assurance Estimation** ([src/sampleSize.js](src/sampleSize.js))
   - Compares **Bayesian Assurance**, **Bayesian Expected Loss target**, **Bayesian Credible Interval Precision**, and **Frequentist Two-Proportion Power** with unequal allocation support, test duration estimates, and MDE sensitivity curves.
3. **Sequential Testing (Anti-Peeking)** ([src/sequential.js](src/sequential.js))
   - **mSPRT (Mixture Sequential Probability Ratio Test)**: Always-valid e-values, always-valid $p$-values, and always-valid confidence sequences immune to continuous peeking.
   - **Group Sequential Boundaries**: Exact Lan-DeMets **O'Brien-Fleming** and **Pocock** $z$-boundaries solved via recursive numerical integration.
   - **Monte Carlo Peeking Error Lab**: Simulates A/A or A/B streams to demonstrate Type I error inflation under naive peeking versus mSPRT and Group Sequential control.
4. **Multi-Armed Bandit Simulations** ([src/bandit.js](src/bandit.js))
   - Interactive $K$-arm simulations supporting **Thompson Sampling**, **Bayes-UCB**, **UCB1**, and **Epsilon-Greedy**, benchmarked against a **Fixed Equal A/B/n** baseline with cumulative regret and traffic allocation curves.

## Running Locally

Open [index.html](index.html) directly in any modern browser, or serve over HTTP with Python:

```bash
python -m http.server 8000
```

Then visit `http://localhost:8000` (and `http://localhost:8000/tests/math-tests.html` to run the in-browser math test suite).
