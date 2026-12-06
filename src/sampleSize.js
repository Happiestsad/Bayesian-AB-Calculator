/**
 * Sample Size Estimation Engine:
 *  - Frequentist Two-Proportion Power (unequal allocation supported)
 *  - Bayesian Assurance (Posterior Probability & Expected Loss criteria with prior)
 *  - Bayesian Precision (Credible Interval width target)
 *  - MDE Sensitivity Curve & Test Duration Estimator
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory(require('./math.js'));
  } else {
    root.BayesSampleSize = factory(root.BayesMath);
  }
}(typeof self !== 'undefined' ? self : this, function (M) {
  'use strict';

  function frequentistTwoProportionN(p1, p2, alpha, power, ratio = 1, twoSided = true) {
    const delta = Math.abs(p2 - p1);
    if (delta <= 1e-9) return Infinity;
    const zAlpha = M.normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
    const zBeta = M.normalQuantile(power);
    const pBar = (p1 + ratio * p2) / (1 + ratio);
    const term1 = zAlpha * Math.sqrt(pBar * (1 - pBar) * (1 + 1 / ratio));
    const term2 = zBeta * Math.sqrt(p1 * (1 - p1) + (p2 * (1 - p2)) / ratio);
    const nA = Math.ceil(Math.pow(term1 + term2, 2) / (delta * delta));
    const nB = Math.ceil(ratio * nA);
    return { nA, nB, total: nA + nB };
  }

  function bayesianAssuranceN(params) {
    const {
      p1,
      p2,
      probThreshold = 0.95,
      assurance = 0.80,
      ratio = 1,
      priorAlpha = 1,
      priorBeta = 1
    } = params;

    const delta = p2 - p1;
    if (Math.abs(delta) <= 1e-9) return { nA: Infinity, nB: Infinity, total: Infinity };

    const zTau = M.normalQuantile(probThreshold);
    const zAssur = M.normalQuantile(assurance);
    const priorN = priorAlpha + priorBeta;
    const priorMean = priorAlpha / priorN;

    // Account for prior shrinkage: posterior mean difference is weighted by n / (n + priorN)
    const varSum = p1 * (1 - p1) + (p2 * (1 - p2)) / ratio;

    function achievedAssurance(nA) {
      const nB = ratio * nA;
      const effA = nA + priorN;
      const effB = nB + priorN;
      const postMeanA = (nA * p1 + priorAlpha) / effA;
      const postMeanB = (nB * p2 + priorAlpha) / effB;
      const expectedPostDiff = Math.abs(postMeanB - postMeanA);
      // Sampling SD of posterior difference
      const seSampling = Math.sqrt(
        (nA * nA * p1 * (1 - p1)) / (effA * effA * Math.max(nA, 1)) +
        (nB * nB * p2 * (1 - p2)) / (effB * effB * Math.max(nB, 1))
      );
      const postVarA = (postMeanA * (1 - postMeanA)) / (effA + 1);
      const postVarB = (postMeanB * (1 - postMeanB)) / (effB + 1);
      const postSd = Math.sqrt(postVarA + postVarB);
      if (seSampling <= 1e-12) return 0;
      const zScore = (expectedPostDiff - zTau * postSd) / seSampling;
      return M.normalCdf(zScore);
    }

    // Closed-form starting guess
    let nGuess = Math.ceil(Math.pow(zTau + zAssur, 2) * varSum / (delta * delta));
    nGuess = Math.max(10, nGuess);

    // Binary search for exact nA incorporating prior shrinkage
    let lo = 5;
    let hi = Math.max(nGuess * 2, 100);
    while (achievedAssurance(hi) < assurance && hi < 5e7) {
      hi *= 2;
    }
    if (achievedAssurance(hi) < assurance) {
      return { nA: Infinity, nB: Infinity, total: Infinity, priorMean };
    }

    while (lo < hi) {
      const mid = Math.floor((lo + hi) / 2);
      if (achievedAssurance(mid) >= assurance) {
        hi = mid;
      } else {
        lo = mid + 1;
      }
    }

    const nA = lo;
    const nB = Math.ceil(ratio * nA);
    return { nA, nB, total: nA + nB };
  }

  function bayesianExpectedLossN(params) {
    const {
      p1,
      p2,
      lossThreshold = 0.001,
      assurance = 0.80,
      ratio = 1
    } = params;

    const delta = Math.abs(p2 - p1);
    if (delta <= 1e-9) return { nA: Infinity, nB: Infinity, total: Infinity };

    const varSum = p1 * (1 - p1) + (p2 * (1 - p2)) / ratio;

    // For two normal posteriors with diff ~ N(dHat, sigma^2),
    // expected loss of choosing winner is sigma * (phi(u) - u * (1 - Phi(u))) where u = |dHat|/sigma.
    function lossAtRatio(u) {
      return M.normalPdf(u) - u * (1 - M.normalCdf(u));
    }

    function expectedLossAtN(nA) {
      const sigma = Math.sqrt(varSum / nA);
      // At the assurance quantile (1 - assurance) of sampling distribution of |dHat|
      const zAssur = M.normalQuantile(assurance);
      const conservativeDiff = delta - zAssur * sigma;
      if (conservativeDiff <= 0) return sigma * lossAtRatio(0);
      const u = conservativeDiff / sigma;
      return sigma * lossAtRatio(u);
    }

    let lo = 10;
    let hi = 1000;
    while (expectedLossAtN(hi) > lossThreshold && hi < 5e7) {
      hi *= 2;
    }
    if (expectedLossAtN(hi) > lossThreshold) {
      return { nA: Infinity, nB: Infinity, total: Infinity };
    }

    while (lo < hi) {
      const mid = Math.floor((lo + hi) / 2);
      if (expectedLossAtN(mid) <= lossThreshold) {
        hi = mid;
      } else {
        lo = mid + 1;
      }
    }

    const nA = lo;
    const nB = Math.ceil(ratio * nA);
    return { nA, nB, total: nA + nB };
  }

  function bayesianPrecisionN(p1, p2, credibleLevel = 0.95, targetWidth = 0.01, ratio = 1) {
    if (targetWidth <= 0) return { nA: Infinity, nB: Infinity, total: Infinity };
    const z = M.normalQuantile(1 - (1 - credibleLevel) / 2);
    const varSum = p1 * (1 - p1) + (p2 * (1 - p2)) / ratio;
    const nA = Math.ceil(Math.pow((2 * z) / targetWidth, 2) * varSum);
    const nB = Math.ceil(ratio * nA);
    return { nA, nB, total: nA + nB };
  }

  function estimateSampleSize(params) {
    const baselineRate = Number(params.baselineRate);
    const mdeValue = Number(params.mdeValue);
    const mdeType = params.mdeType || 'relative'; // 'relative' | 'absolute'
    const alpha = Number(params.alpha ?? 0.05);
    const power = Number(params.power ?? 0.80);
    const probThreshold = Number(params.probThreshold ?? 0.95);
    const assurance = Number(params.assurance ?? 0.80);
    const lossThreshold = Number(params.lossThreshold ?? 0.001);
    const precisionWidth = Number(params.precisionWidth ?? 0.01);
    const ratio = Number(params.ratio ?? 1);
    const priorAlpha = Number(params.priorAlpha ?? 1);
    const priorBeta = Number(params.priorBeta ?? 1);
    const dailyVisitors = Math.max(1, Number(params.dailyVisitors ?? 2000));
    const trafficShare = Math.min(1, Math.max(0.01, Number(params.trafficShare ?? 1)));

    if (baselineRate <= 0 || baselineRate >= 1) {
      throw new Error('Baseline conversion rate must be strictly between 0% and 100%.');
    }
    if (mdeValue <= 0) {
      throw new Error('Minimum Detectable Effect (MDE) must be positive.');
    }

    const p1 = baselineRate;
    const p2 = mdeType === 'relative'
      ? Math.min(0.9999, p1 * (1 + mdeValue))
      : Math.min(0.9999, p1 + mdeValue);

    const freq = frequentistTwoProportionN(p1, p2, alpha, power, ratio, true);
    const bayesAssur = bayesianAssuranceN({
      p1,
      p2,
      probThreshold,
      assurance,
      ratio,
      priorAlpha,
      priorBeta
    });
    const bayesLoss = bayesianExpectedLossN({
      p1,
      p2,
      lossThreshold,
      assurance,
      ratio
    });
    const bayesPrec = bayesianPrecisionN(p1, p2, 1 - alpha, precisionWidth, ratio);

    const effectiveDaily = dailyVisitors * trafficShare;

    function withDays(res) {
      return {
        ...res,
        days: Number.isFinite(res.total) ? Math.ceil(res.total / effectiveDaily) : Infinity
      };
    }

    // MDE Sensitivity curve: relative lifts from 3% to 40%
    const curve = [];
    const relSteps = [0.03, 0.05, 0.075, 0.10, 0.125, 0.15, 0.20, 0.25, 0.30, 0.40];
    for (const rel of relSteps) {
      const pTarget = Math.min(0.9999, p1 * (1 + rel));
      const fN = frequentistTwoProportionN(p1, pTarget, alpha, power, ratio, true);
      const bN = bayesianAssuranceN({
        p1,
        p2: pTarget,
        probThreshold,
        assurance,
        ratio,
        priorAlpha,
        priorBeta
      });
      curve.push({
        relMde: rel,
        absMde: pTarget - p1,
        freqTotal: fN.total,
        bayesTotal: bN.total
      });
    }

    return {
      p1,
      p2,
      absDelta: p2 - p1,
      relDelta: (p2 - p1) / p1,
      frequentist: withDays(freq),
      bayesianAssurance: withDays(bayesAssur),
      bayesianLoss: withDays(bayesLoss),
      bayesianPrecision: withDays(bayesPrec),
      curve
    };
  }

  return {
    frequentistTwoProportionN,
    bayesianAssuranceN,
    bayesianExpectedLossN,
    bayesianPrecisionN,
    estimateSampleSize
  };
}));
