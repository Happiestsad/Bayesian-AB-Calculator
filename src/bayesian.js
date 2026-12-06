/**
 * Bayesian A/B Testing Engines:
 *  1) Beta-Binomial conjugate model for Conversion Rates (exact 1D adaptive Gauss-Legendre quadrature)
 *  2) Student-t marginal posterior model for Continuous / Revenue metrics
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory(require('./math.js'));
  } else {
    root.BayesAB = factory(root.BayesMath);
  }
}(typeof self !== 'undefined' ? self : this, function (M) {
  'use strict';

  function uniqueSortedBreakpoints(points, minVal = 0, maxVal = 1) {
    const clamped = points
      .filter((v) => Number.isFinite(v))
      .map((v) => Math.max(minVal, Math.min(maxVal, v)));
    clamped.push(minVal, maxVal);
    clamped.sort((a, b) => a - b);
    const out = [clamped[0]];
    for (let i = 1; i < clamped.length; i++) {
      if (clamped[i] - out[out.length - 1] > 1e-12) {
        out.push(clamped[i]);
      }
    }
    return out;
  }

  function integrateAdaptive(fn, breakpoints, order = 64) {
    let total = 0;
    for (let i = 0; i < breakpoints.length - 1; i++) {
      total += M.integrateGL(fn, breakpoints[i], breakpoints[i + 1], order);
    }
    return total;
  }

  function interpretBayesFactor(bf10) {
    if (!Number.isFinite(bf10)) return 'Decisive evidence for H1 (difference)';
    if (bf10 >= 100) return 'Decisive evidence for H1 (difference)';
    if (bf10 >= 30) return 'Very strong evidence for H1';
    if (bf10 >= 10) return 'Strong evidence for H1';
    if (bf10 >= 3) return 'Moderate evidence for H1';
    if (bf10 > 1) return 'Anecdotal evidence for H1';
    if (bf10 === 1) return 'No preference between H0 and H1';
    const bf01 = 1 / bf10;
    if (bf01 >= 100) return 'Decisive evidence for H0 (no difference)';
    if (bf01 >= 30) return 'Very strong evidence for H0';
    if (bf01 >= 10) return 'Strong evidence for H0';
    if (bf01 >= 3) return 'Moderate evidence for H0';
    return 'Anecdotal evidence for H0';
  }

  function betaStats(a, b, credibleLevel) {
    const mean = a / (a + b);
    const variance = (a * b) / ((a + b) * (a + b) * (a + b + 1));
    const sd = Math.sqrt(variance);
    const tail = 0.5 * (1 - credibleLevel);
    const ciLow = M.betaQuantile(tail, a, b);
    const ciHigh = M.betaQuantile(1 - tail, a, b);
    return { alpha: a, beta: b, mean, sd, ciLow, ciHigh };
  }

  function solveMonotoneDecreasingCdf(probAboveFn, targetProb, lo, hi) {
    // probAboveFn(d) = P(X > d) is decreasing in d; we want P(X <= d) = targetProb => P(X > d) = 1 - targetProb
    const targetAbove = 1 - targetProb;
    let a = lo;
    let b = hi;
    for (let i = 0; i < 60; i++) {
      const mid = 0.5 * (a + b);
      const val = probAboveFn(mid);
      if (Math.abs(val - targetAbove) < 1e-9 || b - a < 1e-10) return mid;
      if (val > targetAbove) a = mid;
      else b = mid;
    }
    return 0.5 * (a + b);
  }

  function analyzeConversionAB(params) {
    const nA = Number(params.nA);
    const cA = Number(params.cA);
    const nB = Number(params.nB);
    const cB = Number(params.cB);
    const priorAlpha = Number(params.priorAlpha ?? 1);
    const priorBeta = Number(params.priorBeta ?? 1);
    const credibleLevel = Number(params.credibleLevel ?? 0.95);
    const rope = Math.max(0, Number(params.rope ?? 0.005));
    const lossThreshold = Math.max(0, Number(params.lossThreshold ?? 0.001));

    if (!Number.isFinite(nA) || nA <= 0 || !Number.isFinite(nB) || nB <= 0) {
      throw new Error('Visitors for A and B must be positive numbers.');
    }
    if (cA < 0 || cA > nA || cB < 0 || cB > nB) {
      throw new Error('Conversions must be between 0 and total visitors.');
    }
    if (priorAlpha <= 0 || priorBeta <= 0) {
      throw new Error('Prior parameters alpha and beta must be positive.');
    }

    const alphaA = priorAlpha + cA;
    const betaA = priorBeta + (nA - cA);
    const alphaB = priorAlpha + cB;
    const betaB = priorBeta + (nB - cB);

    const postA = betaStats(alphaA, betaA, credibleLevel);
    const postB = betaStats(alphaB, betaB, credibleLevel);

    // Adaptive breakpoints covering both posteriors' support with high resolution
    const bpB = uniqueSortedBreakpoints([
      postB.mean - 10 * postB.sd,
      postB.mean - 4 * postB.sd,
      postB.mean,
      postB.mean + 4 * postB.sd,
      postB.mean + 10 * postB.sd,
      postA.mean - 6 * postA.sd,
      postA.mean + 6 * postA.sd
    ], 0, 1);

    const bpA = uniqueSortedBreakpoints([
      postA.mean - 10 * postA.sd,
      postA.mean - 4 * postA.sd,
      postA.mean,
      postA.mean + 4 * postA.sd,
      postA.mean + 10 * postA.sd,
      postB.mean - 6 * postB.sd,
      postB.mean + 6 * postB.sd
    ], 0, 1);

    // Exact P(pB > pA) = int_0^1 fB(x) * FA(x) dx
    const probBBeatsA = Math.min(1, Math.max(0, integrateAdaptive(
      (x) => M.betaPdf(x, alphaB, betaB) * M.betaCdf(x, alphaA, betaA),
      bpB,
      64
    )));
    const probABeatsB = 1 - probBBeatsA;

    // Exact Expected Loss of choosing B: E[max(pA - pB, 0)]
    const expectedLossB = Math.max(0, integrateAdaptive((x) => {
      const fb = M.betaPdf(x, alphaB, betaB);
      if (fb === 0) return 0;
      const tailMeanA = postA.mean * (1 - M.betaCdf(x, alphaA + 1, betaA));
      const tailProbA = 1 - M.betaCdf(x, alphaA, betaA);
      return fb * (tailMeanA - x * tailProbA);
    }, bpB, 64));

    // Exact Expected Loss of choosing A: E[max(pB - pA, 0)]
    const expectedLossA = Math.max(0, integrateAdaptive((x) => {
      const fa = M.betaPdf(x, alphaA, betaA);
      if (fa === 0) return 0;
      const tailMeanB = postB.mean * (1 - M.betaCdf(x, alphaB + 1, betaB));
      const tailProbB = 1 - M.betaCdf(x, alphaB, betaB);
      return fa * (tailMeanB - x * tailProbB);
    }, bpA, 64));

    // Exact P(pB - pA > d) for any d in [-1, 1]
    function probDiffGreaterThan(d) {
      if (d >= 1) return 0;
      if (d <= -1) return 1;
      const start = Math.max(0, d);
      const bp = uniqueSortedBreakpoints([
        start,
        postB.mean - 9 * postB.sd,
        postB.mean,
        postB.mean + 9 * postB.sd,
        postA.mean + d - 6 * postA.sd,
        postA.mean + d + 6 * postA.sd
      ], start, 1);
      return Math.min(1, Math.max(0, integrateAdaptive(
        (x) => M.betaPdf(x, alphaB, betaB) * M.betaCdf(x - d, alphaA, betaA),
        bp,
        48
      )));
    }

    const probBGreaterRope = probDiffGreaterThan(rope);
    const probAGreaterRope = 1 - probDiffGreaterThan(-rope);
    const probInRope = Math.max(0, 1 - probBGreaterRope - probAGreaterRope);

    const diffMean = postB.mean - postA.mean;
    const diffSd = Math.sqrt(postA.sd * postA.sd + postB.sd * postB.sd);
    const tail = 0.5 * (1 - credibleLevel);
    const diffSearchLo = Math.max(-1, diffMean - 8 * diffSd);
    const diffSearchHi = Math.min(1, diffMean + 8 * diffSd);
    const diffLow = solveMonotoneDecreasingCdf(probDiffGreaterThan, tail, diffSearchLo, diffSearchHi);
    const diffMedian = solveMonotoneDecreasingCdf(probDiffGreaterThan, 0.5, diffSearchLo, diffSearchHi);
    const diffHigh = solveMonotoneDecreasingCdf(probDiffGreaterThan, 1 - tail, diffSearchLo, diffSearchHi);

    // Exact Relative Lift P((pB - pA)/pA > r) = int_0^1 fB(x) * FA(x / (1 + r)) dx
    function probRelLiftGreaterThan(r) {
      if (r <= -1) return 1;
      const denom = 1 + r;
      return Math.min(1, Math.max(0, integrateAdaptive(
        (x) => M.betaPdf(x, alphaB, betaB) * M.betaCdf(x / denom, alphaA, betaA),
        bpB,
        48
      )));
    }

    const relMeanApprox = postA.mean > 0 ? (postB.mean - postA.mean) / postA.mean : 0;
    const relLoBound = Math.max(-0.9999, relMeanApprox - 10 * (diffSd / Math.max(postA.mean, 1e-4)));
    const relHiBound = Math.min(20, relMeanApprox + 10 * (diffSd / Math.max(postA.mean, 1e-4)));
    const relLow = solveMonotoneDecreasingCdf(probRelLiftGreaterThan, tail, relLoBound, relHiBound);
    const relMedian = solveMonotoneDecreasingCdf(probRelLiftGreaterThan, 0.5, relLoBound, relHiBound);
    const relHigh = solveMonotoneDecreasingCdf(probRelLiftGreaterThan, 1 - tail, relLoBound, relHiBound);

    // Bayes Factor BF10 (exact closed form)
    const logBF10 =
      M.logBeta(alphaA, betaA) +
      M.logBeta(alphaB, betaB) -
      M.logBeta(priorAlpha, priorBeta) -
      M.logBeta(priorAlpha + cA + cB, priorBeta + (nA - cA) + (nB - cB));
    const bayesFactor10 = logBF10 > 700 ? Infinity : Math.exp(logBF10);

    // Plot curves
    const xMin = Math.max(0, Math.min(postA.mean - 4.5 * postA.sd, postB.mean - 4.5 * postB.sd));
    const xMax = Math.min(1, Math.max(postA.mean + 4.5 * postA.sd, postB.mean + 4.5 * postB.sd));
    const numPts = 180;
    const curveA = [];
    const curveB = [];
    for (let i = 0; i <= numPts; i++) {
      const x = xMin + (i / numPts) * (xMax - xMin);
      curveA.push({ x, y: M.betaPdf(x, alphaA, betaA) });
      curveB.push({ x, y: M.betaPdf(x, alphaB, betaB) });
    }

    // Difference PDF curve via exact convolution f_Delta(d) = int fB(x) * fA(x - d) dx
    const dMin = Math.max(-1, diffMean - 4.5 * diffSd);
    const dMax = Math.min(1, diffMean + 4.5 * diffSd);
    const diffCurve = [];
    const diffPts = 120;
    for (let i = 0; i <= diffPts; i++) {
      const d = dMin + (i / diffPts) * (dMax - dMin);
      const start = Math.max(0, d);
      const end = Math.min(1, 1 + d);
      let density = 0;
      if (end > start) {
        const bp = uniqueSortedBreakpoints([
          postB.mean - 6 * postB.sd,
          postB.mean,
          postB.mean + 6 * postB.sd,
          postA.mean + d - 6 * postA.sd,
          postA.mean + d + 6 * postA.sd
        ], start, end);
        density = integrateAdaptive(
          (x) => M.betaPdf(x, alphaB, betaB) * M.betaPdf(x - d, alphaA, betaA),
          bp,
          24
        );
      }
      diffCurve.push({ x: d, y: density });
    }

    // Decision recommendation
    let verdict = 'Keep Collecting Data';
    let verdictTone = 'neutral';
    let verdictReason = `Expected loss for both variants exceeds threshold (${(lossThreshold * 100).toFixed(2)} pp).`;
    if (probInRope >= 0.95) {
      verdict = 'Practical Equivalence (ROPE)';
      verdictTone = 'neutral';
      verdictReason = `${(probInRope * 100).toFixed(1)}% of posterior difference lies within +/-${(rope * 100).toFixed(2)} pp.`;
    } else if (expectedLossB <= lossThreshold && probBBeatsA > 0.5) {
      verdict = 'Deploy Variant B';
      verdictTone = 'win-b';
      verdictReason = `Expected loss of choosing B (${(expectedLossB * 100).toFixed(3)} pp) is below threshold (${(lossThreshold * 100).toFixed(3)} pp).`;
    } else if (expectedLossA <= lossThreshold && probABeatsB > 0.5) {
      verdict = 'Keep Variant A';
      verdictTone = 'win-a';
      verdictReason = `Expected loss of choosing A (${(expectedLossA * 100).toFixed(3)} pp) is below threshold (${(lossThreshold * 100).toFixed(3)} pp).`;
    }

    return {
      mode: 'conversion',
      observedRateA: cA / nA,
      observedRateB: cB / nB,
      postA,
      postB,
      probBBeatsA,
      probABeatsB,
      expectedLossA,
      expectedLossB,
      diff: {
        mean: diffMean,
        median: diffMedian,
        sd: diffSd,
        ciLow: diffLow,
        ciHigh: diffHigh
      },
      relativeLift: {
        mean: relMeanApprox,
        median: relMedian,
        ciLow: relLow,
        ciHigh: relHigh
      },
      rope: {
        threshold: rope,
        probBGreater: probBGreaterRope,
        probInRope,
        probAGreater: probAGreaterRope
      },
      bayesFactor10,
      logBF10,
      bfInterpretation: interpretBayesFactor(bayesFactor10),
      verdict,
      verdictTone,
      verdictReason,
      curves: {
        xMin,
        xMax,
        curveA,
        curveB,
        dMin,
        dMax,
        diffCurve
      }
    };
  }

  function analyzeContinuousAB(params) {
    const nA = Number(params.nA);
    const meanA = Number(params.meanA);
    const sdA = Number(params.sdA);
    const nB = Number(params.nB);
    const meanB = Number(params.meanB);
    const sdB = Number(params.sdB);
    const credibleLevel = Number(params.credibleLevel ?? 0.95);
    const rope = Math.max(0, Number(params.rope ?? 0.5));
    const lossThreshold = Math.max(0, Number(params.lossThreshold ?? 0.1));

    if (nA < 2 || nB < 2) {
      throw new Error('Sample sizes must be at least 2 for continuous variance estimation.');
    }
    if (sdA <= 0 || sdB <= 0) {
      throw new Error('Standard deviations must be positive.');
    }

    const dfA = nA - 1;
    const dfB = nB - 1;
    const seA = sdA / Math.sqrt(nA);
    const seB = sdB / Math.sqrt(nB);

    const tail = 0.5 * (1 - credibleLevel);
    const postA = {
      df: dfA,
      mean: meanA,
      sd: seA,
      ciLow: M.studentTQuantile(tail, dfA, meanA, seA),
      ciHigh: M.studentTQuantile(1 - tail, dfA, meanA, seA)
    };
    const postB = {
      df: dfB,
      mean: meanB,
      sd: seB,
      ciLow: M.studentTQuantile(tail, dfB, meanB, seB),
      ciHigh: M.studentTQuantile(1 - tail, dfB, meanB, seB)
    };

    const loInt = meanB - 12 * seB;
    const hiInt = meanB + 12 * seB;
    const bpB = uniqueSortedBreakpoints([
      meanB - 5 * seB,
      meanB,
      meanB + 5 * seB,
      meanA - 5 * seA,
      meanA + 5 * seA
    ], loInt, hiInt);

    const probBBeatsA = Math.min(1, Math.max(0, integrateAdaptive(
      (x) => M.studentTPdf(x, dfB, meanB, seB) * M.studentTCdf(x, dfA, meanA, seA),
      bpB,
      64
    )));
    const probABeatsB = 1 - probBBeatsA;

    // Expected Loss B = int fB(x) * [ int_x^inf (y - x) fA(y) dy ] dx
    // Using Student-t partial expectation identity: int_x^inf y fA(y) dy
    function studentTUpperPartialMean(x, df, loc, scale) {
      if (df <= 1) return NaN;
      const t = (x - loc) / scale;
      const pdfT = M.studentTPdf(t, df, 0, 1);
      const upperT = (df + t * t) / (df - 1) * pdfT;
      const tailProb = 1 - M.studentTCdf(t, df, 0, 1);
      return loc * tailProb + scale * upperT;
    }

    const expectedLossB = Math.max(0, integrateAdaptive((x) => {
      const fb = M.studentTPdf(x, dfB, meanB, seB);
      const upperY = studentTUpperPartialMean(x, dfA, meanA, seA);
      const tailProbA = 1 - M.studentTCdf(x, dfA, meanA, seA);
      return fb * (upperY - x * tailProbA);
    }, bpB, 64));

    const bpA = uniqueSortedBreakpoints([
      meanA - 5 * seA,
      meanA,
      meanA + 5 * seA,
      meanB - 5 * seB,
      meanB + 5 * seB
    ], meanA - 12 * seA, meanA + 12 * seA);

    const expectedLossA = Math.max(0, integrateAdaptive((x) => {
      const fa = M.studentTPdf(x, dfA, meanA, seA);
      const upperY = studentTUpperPartialMean(x, dfB, meanB, seB);
      const tailProbB = 1 - M.studentTCdf(x, dfB, meanB, seB);
      return fa * (upperY - x * tailProbB);
    }, bpA, 64));

    function probDiffGreaterThan(d) {
      const bp = uniqueSortedBreakpoints([
        meanB - 5 * seB,
        meanB,
        meanB + 5 * seB,
        meanA + d - 5 * seA,
        meanA + d + 5 * seA
      ], loInt, hiInt);
      return Math.min(1, Math.max(0, integrateAdaptive(
        (x) => M.studentTPdf(x, dfB, meanB, seB) * M.studentTCdf(x - d, dfA, meanA, seA),
        bp,
        48
      )));
    }

    const probBGreaterRope = probDiffGreaterThan(rope);
    const probAGreaterRope = 1 - probDiffGreaterThan(-rope);
    const probInRope = Math.max(0, 1 - probBGreaterRope - probAGreaterRope);

    const diffMean = meanB - meanA;
    const diffSd = Math.sqrt(seA * seA + seB * seB);
    const searchLo = diffMean - 12 * diffSd;
    const searchHi = diffMean + 12 * diffSd;
    const diffLow = solveMonotoneDecreasingCdf(probDiffGreaterThan, tail, searchLo, searchHi);
    const diffMedian = solveMonotoneDecreasingCdf(probDiffGreaterThan, 0.5, searchLo, searchHi);
    const diffHigh = solveMonotoneDecreasingCdf(probDiffGreaterThan, 1 - tail, searchLo, searchHi);

    // BIC-approximated Bayes Factor BF10 for Student-t two-sample mean
    const tStat = (meanB - meanA) / diffSd;
    const dfWelch = Math.pow(seA * seA + seB * seB, 2) /
      (Math.pow(seA, 4) / dfA + Math.pow(seB, 4) / dfB);
    const nEff = nA + nB;
    const logBF10 = 0.5 * ((dfWelch + 1) * Math.log(1 + (tStat * tStat) / dfWelch) - Math.log(nEff));
    const bayesFactor10 = logBF10 > 700 ? Infinity : Math.exp(logBF10);

    const xMin = Math.min(meanA - 4.5 * seA, meanB - 4.5 * seB);
    const xMax = Math.max(meanA + 4.5 * seA, meanB + 4.5 * seB);
    const curveA = [];
    const curveB = [];
    for (let i = 0; i <= 180; i++) {
      const x = xMin + (i / 180) * (xMax - xMin);
      curveA.push({ x, y: M.studentTPdf(x, dfA, meanA, seA) });
      curveB.push({ x, y: M.studentTPdf(x, dfB, meanB, seB) });
    }

    const dMin = diffMean - 4.5 * diffSd;
    const dMax = diffMean + 4.5 * diffSd;
    const diffCurve = [];
    for (let i = 0; i <= 120; i++) {
      const d = dMin + (i / 120) * (dMax - dMin);
      const bp = uniqueSortedBreakpoints([
        meanB - 5 * seB,
        meanB,
        meanB + 5 * seB,
        meanA + d - 5 * seA,
        meanA + d + 5 * seA
      ], meanB - 10 * seB, meanB + 10 * seB);
      const density = integrateAdaptive(
        (x) => M.studentTPdf(x, dfB, meanB, seB) * M.studentTPdf(x - d, dfA, meanA, seA),
        bp,
        24
      );
      diffCurve.push({ x: d, y: density });
    }

    let verdict = 'Keep Collecting Data';
    let verdictTone = 'neutral';
    let verdictReason = `Expected loss for both variants exceeds threshold (${lossThreshold.toFixed(3)}).`;
    if (probInRope >= 0.95) {
      verdict = 'Practical Equivalence (ROPE)';
      verdictTone = 'neutral';
      verdictReason = `${(probInRope * 100).toFixed(1)}% of posterior difference lies within +/-${rope}.`;
    } else if (expectedLossB <= lossThreshold && probBBeatsA > 0.5) {
      verdict = 'Deploy Variant B';
      verdictTone = 'win-b';
      verdictReason = `Expected loss of choosing B (${expectedLossB.toFixed(4)}) is below threshold (${lossThreshold}).`;
    } else if (expectedLossA <= lossThreshold && probABeatsB > 0.5) {
      verdict = 'Keep Variant A';
      verdictTone = 'win-a';
      verdictReason = `Expected loss of choosing A (${expectedLossA.toFixed(4)}) is below threshold (${lossThreshold}).`;
    }

    return {
      mode: 'continuous',
      observedMeanA: meanA,
      observedMeanB: meanB,
      postA,
      postB,
      probBBeatsA,
      probABeatsB,
      expectedLossA,
      expectedLossB,
      diff: {
        mean: diffMean,
        median: diffMedian,
        sd: diffSd,
        ciLow: diffLow,
        ciHigh: diffHigh
      },
      relativeLift: {
        mean: meanA !== 0 ? diffMean / Math.abs(meanA) : 0,
        median: meanA !== 0 ? diffMedian / Math.abs(meanA) : 0,
        ciLow: meanA !== 0 ? diffLow / Math.abs(meanA) : 0,
        ciHigh: meanA !== 0 ? diffHigh / Math.abs(meanA) : 0
      },
      rope: {
        threshold: rope,
        probBGreater: probBGreaterRope,
        probInRope,
        probAGreater: probAGreaterRope
      },
      bayesFactor10,
      logBF10,
      bfInterpretation: interpretBayesFactor(bayesFactor10),
      verdict,
      verdictTone,
      verdictReason,
      curves: {
        xMin,
        xMax,
        curveA,
        curveB,
        dMin,
        dMax,
        diffCurve
      }
    };
  }

  return {
    analyzeConversionAB,
    analyzeContinuousAB,
    interpretBayesFactor
  };
}));
