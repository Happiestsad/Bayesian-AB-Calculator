/**
 * Sequential Testing Engine (Anti-Peeking):
 *  1) mSPRT Always-Valid E-value / Always-Valid p-value & Confidence Sequence
 *  2) Lan-DeMets Group Sequential Boundaries (O'Brien-Fleming & Pocock via exact recursive integration)
 *  3) Naive Fixed-Horizon Z-test (to contrast peeking error inflation)
 *  4) Bayesian Sequential Monitoring & Peeking Monte Carlo Simulator
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory(require('./math.js'));
  } else {
    root.BayesSequential = factory(root.BayesMath);
  }
}(typeof self !== 'undefined' ? self : this, function (M) {
  'use strict';

  function alphaSpending(type, t, alpha) {
    if (t <= 0) return 0;
    const tc = Math.min(1, t);
    if (type === 'pocock') {
      return alpha * Math.log(1 + (Math.E - 1) * tc);
    }
    // Default: Lan-DeMets O'Brien-Fleming approximation
    const z = M.normalQuantile(1 - alpha / 2);
    return 2 * (1 - M.normalCdf(z / Math.sqrt(tc)));
  }

  /**
   * Computes exact two-sided Group Sequential z-boundaries via recursive numerical integration
   * of Brownian motion increments W_k ~ N(W_{k-1}, t_k - t_{k-1}).
   */
  function computeGroupSequentialBoundaries(fractions, alpha = 0.05, spendingType = 'obf') {
    const K = fractions.length;
    if (K === 0) return [];
    const sorted = fractions.map((t, idx) => ({ t: Math.min(1, Math.max(1e-4, t)), idx }));

    const boundaries = [];
    let prevSpent = 0;
    let prevT = 0;
    let gridW = null;
    let gridDensity = null;
    let prevContProb = 1;

    const N_GRID = 121;

    for (let k = 0; k < K; k++) {
      const t = sorted[k].t;
      const spent = alphaSpending(spendingType, t, alpha);
      const deltaAlpha = Math.max(1e-12, spent - prevSpent);
      const dt = Math.max(1e-6, t - prevT);
      const sdStep = Math.sqrt(dt);

      let ck;
      if (k === 0) {
        const tailP = Math.min(0.499999, Math.max(1e-12, deltaAlpha / 2));
        ck = M.normalQuantile(1 - tailP);
        const halfW = ck * Math.sqrt(t);
        gridW = new Float64Array(N_GRID);
        gridDensity = new Float64Array(N_GRID);
        for (let i = 0; i < N_GRID; i++) {
          const w = -halfW + (2 * halfW * i) / (N_GRID - 1);
          gridW[i] = w;
          gridDensity[i] = M.normalPdf(w, 0, Math.sqrt(t));
        }
        prevContProb = 1 - deltaAlpha;
      } else {
        // Compute exit probability for candidate boundary c
        function evaluateContinuation(c) {
          const halfW = c * Math.sqrt(t);
          const newW = new Float64Array(N_GRID);
          const newG = new Float64Array(N_GRID);
          const dwPrev = gridW[1] - gridW[0];

          for (let i = 0; i < N_GRID; i++) {
            const w = -halfW + (2 * halfW * i) / (N_GRID - 1);
            newW[i] = w;
            let integral = 0;
            for (let j = 0; j < N_GRID; j++) {
              const weight = (j === 0 || j === N_GRID - 1) ? 0.5 : 1;
              integral += weight * gridDensity[j] * M.normalPdf(w - gridW[j], 0, sdStep);
            }
            newG[i] = integral * dwPrev;
          }

          const dwNew = newW[1] - newW[0];
          let cont = 0;
          for (let i = 0; i < N_GRID; i++) {
            const weight = (i === 0 || i === N_GRID - 1) ? 0.5 : 1;
            cont += weight * newG[i];
          }
          cont *= dwNew;
          return { cont, newW, newG };
        }

        const targetCont = Math.max(1e-12, prevContProb - deltaAlpha);
        let lo = 0.2;
        let hi = 12;
        for (let iter = 0; iter < 36; iter++) {
          const mid = 0.5 * (lo + hi);
          const { cont } = evaluateContinuation(mid);
          if (cont < targetCont) lo = mid;
          else hi = mid;
          if (hi - lo < 1e-4) break;
        }
        ck = 0.5 * (lo + hi);
        const finalRes = evaluateContinuation(ck);
        gridW = finalRes.newW;
        gridDensity = finalRes.newG;
        prevContProb = finalRes.cont;
      }

      boundaries.push({
        look: k + 1,
        fraction: t,
        cumulativeAlpha: spent,
        incrementalAlpha: deltaAlpha,
        zBoundary: ck
      });

      prevSpent = spent;
      prevT = t;
    }

    return boundaries;
  }

  /**
   * Computes mSPRT likelihood ratio (e-value), always-valid p-value, and confidence sequence radius.
   */
  function msprtStep(nA, cA, nB, cB, tau = 0.02, alpha = 0.05) {
    const pA = cA / nA;
    const pB = cB / nB;
    const diff = pB - pA;
    const pPool = (cA + cB) / (nA + nB);
    const v = Math.max(1e-12, pPool * (1 - pPool) * (1 / nA + 1 / nB));
    const tau2 = tau * tau;

    const logLambda =
      0.5 * Math.log(v / (v + tau2)) +
      (diff * diff * tau2) / (2 * v * (v + tau2));
    const eValue = logLambda > 700 ? Infinity : Math.exp(logLambda);
    const ciRadius = Math.sqrt(
      v * ((v + tau2) / tau2) * (2 * Math.log(1 / alpha) + Math.log((v + tau2) / v))
    );

    return {
      pA,
      pB,
      diff,
      se: Math.sqrt(v),
      eValue,
      logLambda,
      ciLow: diff - ciRadius,
      ciHigh: diff + ciRadius
    };
  }

  function naiveZTest(nA, cA, nB, cB) {
    const pA = cA / nA;
    const pB = cB / nB;
    const pPool = (cA + cB) / (nA + nB);
    const se = Math.sqrt(Math.max(1e-12, pPool * (1 - pPool) * (1 / nA + 1 / nB)));
    const z = (pB - pA) / se;
    const pValue = 2 * (1 - M.normalCdf(Math.abs(z)));
    return { z, pValue };
  }

  // Fast normal approximation for Bayesian sequential tracking across many checkpoints
  function fastBayesSummary(nA, cA, nB, cB, priorAlpha = 1, priorBeta = 1) {
    const aA = priorAlpha + cA;
    const bA = priorBeta + (nA - cA);
    const aB = priorAlpha + cB;
    const bB = priorBeta + (nB - cB);

    const muA = aA / (aA + bA);
    const muB = aB / (aB + bB);
    const varA = (aA * bA) / ((aA + bA) * (aA + bA) * (aA + bA + 1));
    const varB = (aB * bB) / ((aB + bB) * (aB + bB) * (aB + bB + 1));

    const diffMean = muB - muA;
    const diffSd = Math.sqrt(Math.max(1e-12, varA + varB));
    const probBBeatsA = M.normalCdf(diffMean / diffSd);

    // Normal approximation to E[max(pA - pB, 0)] and E[max(pB - pA, 0)]
    const uB = diffMean / diffSd;
    const expectedLossB = diffSd * (M.normalPdf(uB) - uB * (1 - M.normalCdf(uB)));
    const uA = -uB;
    const expectedLossA = diffSd * (M.normalPdf(uA) - uA * (1 - M.normalCdf(uA)));

    return {
      probBBeatsA,
      expectedLossB: Math.max(0, expectedLossB),
      expectedLossA: Math.max(0, expectedLossA)
    };
  }

  /**
   * Analyzes a sequence of checkpoints [{ label, nA, cA, nB, cB }, ...]
   */
  function analyzeSequentialPeeks(params) {
    const checkpoints = params.checkpoints || [];
    const alpha = Number(params.alpha ?? 0.05);
    const tau = Math.max(1e-4, Number(params.tau ?? 0.02));
    const plannedTotalN = Math.max(1, Number(params.plannedTotalN ?? 10000));
    const spendingType = params.spendingType || 'obf';
    const priorAlpha = Number(params.priorAlpha ?? 1);
    const priorBeta = Number(params.priorBeta ?? 1);
    const lossThreshold = Number(params.lossThreshold ?? 0.001);

    if (checkpoints.length === 0) {
      return { rows: [], summary: {} };
    }

    // Compute information fractions for Group Sequential boundaries
    const fractions = checkpoints.map((cp, idx) => {
      const totalN = Number(cp.nA) + Number(cp.nB);
      const raw = totalN / plannedTotalN;
      return Math.max(0.01 * (idx + 1), Math.min(1, raw));
    });
    // Ensure strictly increasing fractions for GS computation
    for (let i = 1; i < fractions.length; i++) {
      if (fractions[i] <= fractions[i - 1]) {
        fractions[i] = Math.min(1, fractions[i - 1] + 0.01);
      }
    }
    const gsBoundaries = computeGroupSequentialBoundaries(fractions, alpha, spendingType);

    let maxEValue = 1;
    let naiveFirstTrigger = null;
    let msprtFirstTrigger = null;
    let gsFirstTrigger = null;
    let bayesFirstTrigger = null;

    const rows = checkpoints.map((cp, idx) => {
      const nA = Math.max(1, Number(cp.nA));
      const cA = Math.min(nA, Math.max(0, Number(cp.cA)));
      const nB = Math.max(1, Number(cp.nB));
      const cB = Math.min(nB, Math.max(0, Number(cp.cB)));

      const msprt = msprtStep(nA, cA, nB, cB, tau, alpha);
      if (msprt.eValue > maxEValue) maxEValue = msprt.eValue;
      const alwaysValidP = Math.min(1, 1 / maxEValue);

      const naive = naiveZTest(nA, cA, nB, cB);
      const gsBound = gsBoundaries[idx];
      const bayes = fastBayesSummary(nA, cA, nB, cB, priorAlpha, priorBeta);

      const naiveRejected = naive.pValue < alpha;
      const msprtRejected = alwaysValidP <= alpha;
      const gsRejected = Math.abs(naive.z) >= gsBound.zBoundary;
      const bayesTriggered = (bayes.expectedLossB <= lossThreshold && bayes.probBBeatsA > 0.5) ||
                             (bayes.expectedLossA <= lossThreshold && bayes.probBBeatsA < 0.5);

      if (naiveRejected && !naiveFirstTrigger) naiveFirstTrigger = cp.label || `Peek ${idx + 1}`;
      if (msprtRejected && !msprtFirstTrigger) msprtFirstTrigger = cp.label || `Peek ${idx + 1}`;
      if (gsRejected && !gsFirstTrigger) gsFirstTrigger = cp.label || `Peek ${idx + 1}`;
      if (bayesTriggered && !bayesFirstTrigger) bayesFirstTrigger = cp.label || `Peek ${idx + 1}`;

      return {
        index: idx + 1,
        label: cp.label || `Peek ${idx + 1}`,
        nA,
        cA,
        nB,
        cB,
        totalN: nA + nB,
        fraction: gsBound.fraction,
        pA: msprt.pA,
        pB: msprt.pB,
        diff: msprt.diff,
        zStat: naive.z,
        naiveP: naive.pValue,
        naiveRejected,
        eValue: msprt.eValue,
        maxEValue,
        alwaysValidP,
        msprtRejected,
        ciLow: msprt.ciLow,
        ciHigh: msprt.ciHigh,
        gsZBoundary: gsBound.zBoundary,
        gsRejected,
        probBBeatsA: bayes.probBBeatsA,
        expectedLossMin: Math.min(bayes.expectedLossA, bayes.expectedLossB),
        bayesTriggered
      };
    });

    return {
      rows,
      summary: {
        alpha,
        tau,
        spendingType,
        naiveFirstTrigger,
        msprtFirstTrigger,
        gsFirstTrigger,
        bayesFirstTrigger
      }
    };
  }

  /**
   * Simulates M A/A or A/B experiments with K sequential peeks to quantify peeking Type I error vs power.
   */
  function simulatePeekingExperiment(params) {
    const numRuns = Math.min(1000, Math.max(50, Number(params.numRuns ?? 400)));
    const numPeeks = Math.min(30, Math.max(2, Number(params.numPeeks ?? 10)));
    const nPerArmMax = Math.max(100, Number(params.nPerArmMax ?? 5000));
    const pA = Number(params.pA ?? 0.05);
    const pB = Number(params.pB ?? 0.05); // equal => A/A null test!
    const alpha = Number(params.alpha ?? 0.05);
    const tau = Number(params.tau ?? 0.02);
    const spendingType = params.spendingType || 'obf';
    const seed = Number(params.seed ?? 12345);

    const rng = M.createRng(seed);
    const fractions = [];
    for (let k = 1; k <= numPeeks; k++) {
      fractions.push(k / numPeeks);
    }
    const gsBounds = computeGroupSequentialBoundaries(fractions, alpha, spendingType);

    const stepN = Math.max(10, Math.floor(nPerArmMax / numPeeks));

    let naiveRejects = 0;
    let msprtRejects = 0;
    let gsRejects = 0;
    let bayesNaiveRejects = 0;

    // Also track cumulative rejection rate by peek index for plotting!
    const cumNaive = new Array(numPeeks).fill(0);
    const cumMsprt = new Array(numPeeks).fill(0);
    const cumGs = new Array(numPeeks).fill(0);
    const cumBayes = new Array(numPeeks).fill(0);

    function sampleBinomial(n, p) {
      // Fast exact for small n, normal approx for large n*p*(1-p) > 25
      if (n * p * (1 - p) > 25) {
        const val = Math.round(n * p + Math.sqrt(n * p * (1 - p)) * M.sampleNormal(rng));
        return Math.min(n, Math.max(0, val));
      }
      let hits = 0;
      for (let i = 0; i < n; i++) {
        if (rng() < p) hits++;
      }
      return hits;
    }

    for (let r = 0; r < numRuns; r++) {
      let cA = 0;
      let cB = 0;
      let nA = 0;
      let nB = 0;
      let hitNaive = false;
      let hitMsprt = false;
      let hitGs = false;
      let hitBayes = false;
      let maxE = 1;

      for (let k = 0; k < numPeeks; k++) {
        cA += sampleBinomial(stepN, pA);
        cB += sampleBinomial(stepN, pB);
        nA += stepN;
        nB += stepN;

        const naive = naiveZTest(nA, cA, nB, cB);
        const msprt = msprtStep(nA, cA, nB, cB, tau, alpha);
        if (msprt.eValue > maxE) maxE = msprt.eValue;

        if (!hitNaive && naive.pValue < alpha) hitNaive = true;
        if (!hitMsprt && 1 / maxE <= alpha) hitMsprt = true;
        if (!hitGs && Math.abs(naive.z) >= gsBounds[k].zBoundary) hitGs = true;

        const bayes = fastBayesSummary(nA, cA, nB, cB, 1, 1);
        if (!hitBayes && (bayes.probBBeatsA >= 1 - alpha / 2 || bayes.probBBeatsA <= alpha / 2)) {
          hitBayes = true;
        }

        if (hitNaive) cumNaive[k]++;
        if (hitMsprt) cumMsprt[k]++;
        if (hitGs) cumGs[k]++;
        if (hitBayes) cumBayes[k]++;
      }

      if (hitNaive) naiveRejects++;
      if (hitMsprt) msprtRejects++;
      if (hitGs) gsRejects++;
      if (hitBayes) bayesNaiveRejects++;
    }

    return {
      isNullAA: Math.abs(pA - pB) < 1e-9,
      numRuns,
      numPeeks,
      alpha,
      rates: {
        naive: naiveRejects / numRuns,
        msprt: msprtRejects / numRuns,
        gs: gsRejects / numRuns,
        bayesUnadjusted: bayesNaiveRejects / numRuns
      },
      trajectory: fractions.map((f, idx) => ({
        peek: idx + 1,
        fraction: f,
        naive: cumNaive[idx] / numRuns,
        msprt: cumMsprt[idx] / numRuns,
        gs: cumGs[idx] / numRuns,
        bayesUnadjusted: cumBayes[idx] / numRuns
      }))
    };
  }

  return {
    alphaSpending,
    computeGroupSequentialBoundaries,
    msprtStep,
    naiveZTest,
    analyzeSequentialPeeks,
    simulatePeekingExperiment
  };
}));
