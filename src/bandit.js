/**
 * Multi-Armed Bandit (MAB) Simulation Engine:
 *  - Thompson Sampling (Beta-Bernoulli posterior sampling)
 *  - Bayes-UCB (Beta posterior upper quantile 1 - 1/t)
 *  - UCB1 (Frequentist Upper Confidence Bound)
 *  - Epsilon-Greedy (fixed or decaying)
 *  - Fixed Equal Split (A/B/n control baseline)
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory(require('./math.js'));
  } else {
    root.BayesBandit = factory(root.BayesMath);
  }
}(typeof self !== 'undefined' ? self : this, function (M) {
  'use strict';

  function fastBetaQuantile(p, a, b) {
    if (a + b < 40) return M.betaQuantile(p, a, b);
    const mean = a / (a + b);
    const sd = Math.sqrt((a * b) / ((a + b) * (a + b) * (a + b + 1)));
    let x = mean + M.normalQuantile(p) * sd;
    x = Math.min(0.999999, Math.max(1e-6, x));
    // Two Newton steps for tight accuracy
    for (let i = 0; i < 3; i++) {
      const err = M.betaCdf(x, a, b) - p;
      const pdf = M.betaPdf(x, a, b);
      if (pdf > 1e-12 && Number.isFinite(pdf)) {
        const next = x - err / pdf;
        if (next > 0 && next < 1) x = next;
      }
    }
    return x;
  }

  function selectArm(algorithm, state, t, rng, params) {
    const K = state.pulls.length;
    const { priorAlpha, priorBeta, ucbC, epsilon, decayEpsilon } = params;

    if (algorithm === 'equal') {
      return (t - 1) % K;
    }

    if (algorithm === 'ucb1') {
      for (let k = 0; k < K; k++) {
        if (state.pulls[k] === 0) return k;
      }
      let bestArm = 0;
      let bestScore = -Infinity;
      const logT = Math.log(Math.max(2, t));
      for (let k = 0; k < K; k++) {
        const mean = state.wins[k] / state.pulls[k];
        const bonus = ucbC * Math.sqrt(logT / state.pulls[k]);
        const score = mean + bonus;
        if (score > bestScore) {
          bestScore = score;
          bestArm = k;
        }
      }
      return bestArm;
    }

    if (algorithm === 'eps_greedy') {
      for (let k = 0; k < K; k++) {
        if (state.pulls[k] === 0) return k;
      }
      const effEps = decayEpsilon
        ? Math.min(1, (epsilon * K) / Math.sqrt(Math.max(1, t)))
        : epsilon;
      if (rng() < effEps) {
        return Math.floor(rng() * K);
      }
      let bestArm = 0;
      let bestMean = -1;
      for (let k = 0; k < K; k++) {
        const m = state.wins[k] / state.pulls[k];
        if (m > bestMean) {
          bestMean = m;
          bestArm = k;
        }
      }
      return bestArm;
    }

    if (algorithm === 'bayes_ucb') {
      const q = 1 - 1 / Math.max(2, t);
      let bestArm = 0;
      let bestScore = -Infinity;
      for (let k = 0; k < K; k++) {
        const a = priorAlpha + state.wins[k];
        const b = priorBeta + (state.pulls[k] - state.wins[k]);
        const score = fastBetaQuantile(q, a, b);
        if (score > bestScore) {
          bestScore = score;
          bestArm = k;
        }
      }
      return bestArm;
    }

    // Default: Thompson Sampling
    let bestArm = 0;
    let bestSample = -1;
    for (let k = 0; k < K; k++) {
      const a = priorAlpha + state.wins[k];
      const b = priorBeta + (state.pulls[k] - state.wins[k]);
      const sample = M.sampleBeta(a, b, rng);
      if (sample > bestSample) {
        bestSample = sample;
        bestArm = k;
      }
    }
    return bestArm;
  }

  function runSingleAlgorithm(arms, algorithm, config) {
    const K = arms.length;
    const horizon = Math.max(50, Math.floor(Number(config.horizon ?? 5000)));
    const batchSize = Math.max(1, Math.min(horizon, Math.floor(Number(config.batchSize ?? 10))));
    const numRuns = Math.max(1, Math.min(200, Math.floor(Number(config.numRuns ?? 40))));
    const priorAlpha = Number(config.priorAlpha ?? 1);
    const priorBeta = Number(config.priorBeta ?? 1);
    const ucbC = Number(config.ucbC ?? 1.414);
    const epsilon = Math.min(1, Math.max(0, Number(config.epsilon ?? 0.1)));
    const decayEpsilon = Boolean(config.decayEpsilon ?? true);
    const seed = Number(config.seed ?? 2026);

    let bestTrueRate = -1;
    let optimalArmIdx = 0;
    for (let k = 0; k < K; k++) {
      if (arms[k].trueRate > bestTrueRate) {
        bestTrueRate = arms[k].trueRate;
        optimalArmIdx = k;
      }
    }

    const numSteps = Math.ceil(horizon / batchSize);
    const sampleInterval = Math.max(1, Math.floor(numSteps / 100));

    const timelineIndices = [];
    for (let s = 0; s < numSteps; s++) {
      if (s % sampleInterval === 0 || s === numSteps - 1) {
        timelineIndices.push(s);
      }
    }
    const T_POINTS = timelineIndices.length;
    const stepToPlotIdx = new Map();
    timelineIndices.forEach((s, idx) => stepToPlotIdx.set(s, idx));

    const sumRegret = new Float64Array(T_POINTS);
    const sumOptShare = new Float64Array(T_POINTS);
    const sumArmAlloc = Array.from({ length: K }, () => new Float64Array(T_POINTS));
    const sumTime = new Float64Array(T_POINTS);

    const totalPulls = new Float64Array(K);
    const totalWins = new Float64Array(K);
    let lastRunState = null;

    const algParams = { priorAlpha, priorBeta, ucbC, epsilon, decayEpsilon };

    for (let r = 0; r < numRuns; r++) {
      const rng = M.createRng(seed + r * 9973);
      const state = {
        pulls: new Float64Array(K),
        wins: new Float64Array(K)
      };
      let cumRegret = 0;
      let tTotal = 0;

      for (let s = 0; s < numSteps; s++) {
        const remaining = horizon - tTotal;
        const curBatch = Math.min(batchSize, remaining);
        const chosenArm = selectArm(algorithm, state, tTotal + 1, rng, algParams);
        const trueP = arms[chosenArm].trueRate;

        let batchWins = 0;
        for (let b = 0; b < curBatch; b++) {
          if (rng() < trueP) batchWins++;
        }

        state.pulls[chosenArm] += curBatch;
        state.wins[chosenArm] += batchWins;
        tTotal += curBatch;
        cumRegret += curBatch * (bestTrueRate - trueP);

        const plotIdx = stepToPlotIdx.get(s);
        if (plotIdx !== undefined) {
          sumTime[plotIdx] = tTotal;
          sumRegret[plotIdx] += cumRegret;
          sumOptShare[plotIdx] += state.pulls[optimalArmIdx] / tTotal;
          for (let k = 0; k < K; k++) {
            sumArmAlloc[k][plotIdx] += state.pulls[k] / tTotal;
          }
        }
      }

      for (let k = 0; k < K; k++) {
        totalPulls[k] += state.pulls[k];
        totalWins[k] += state.wins[k];
      }
      if (r === numRuns - 1) {
        lastRunState = state;
      }
    }

    const timeline = [];
    for (let i = 0; i < T_POINTS; i++) {
      const armShares = [];
      for (let k = 0; k < K; k++) {
        armShares.push(sumArmAlloc[k][i] / numRuns);
      }
      timeline.push({
        t: sumTime[i],
        regret: sumRegret[i] / numRuns,
        optimalShare: sumOptShare[i] / numRuns,
        armShares
      });
    }

    // Compute posterior summary on average counts (or last run counts)
    const armSummaries = arms.map((arm, k) => {
      const avgPulls = totalPulls[k] / numRuns;
      const avgWins = totalWins[k] / numRuns;
      const a = priorAlpha + avgWins;
      const b = priorBeta + (avgPulls - avgWins);
      return {
        name: arm.name,
        trueRate: arm.trueRate,
        isOptimal: k === optimalArmIdx,
        avgPulls,
        avgWins,
        trafficShare: avgPulls / horizon,
        empiricalRate: avgPulls > 0 ? avgWins / avgPulls : 0,
        postMean: a / (a + b),
        ciLow: M.betaQuantile(0.025, a, b),
        ciHigh: M.betaQuantile(0.975, a, b),
        probBest: 0
      };
    });

    // Estimate P(arm k is best) via Monte Carlo from average posterior
    const mcRng = M.createRng(seed + 777);
    const MC = 2000;
    const bestCounts = new Int32Array(K);
    for (let m = 0; m < MC; m++) {
      let bestK = 0;
      let bestDraw = -1;
      for (let k = 0; k < K; k++) {
        const a = priorAlpha + totalWins[k] / numRuns;
        const b = priorBeta + (totalPulls[k] - totalWins[k]) / numRuns;
        const draw = M.sampleBeta(a, b, mcRng);
        if (draw > bestDraw) {
          bestDraw = draw;
          bestK = k;
        }
      }
      bestCounts[bestK]++;
    }
    for (let k = 0; k < K; k++) {
      armSummaries[k].probBest = bestCounts[k] / MC;
    }

    const totalAvgConversions = armSummaries.reduce((acc, a) => acc + a.avgWins, 0);
    const finalRegret = timeline[timeline.length - 1].regret;
    const oracleConversions = horizon * bestTrueRate;

    return {
      algorithm,
      horizon,
      numRuns,
      optimalArmIdx,
      bestTrueRate,
      finalRegret,
      totalAvgConversions,
      oracleConversions,
      timeline,
      arms: armSummaries,
      lastRunState
    };
  }

  function simulateBanditComparison(arms, primaryAlgorithm, config) {
    if (!arms || arms.length < 2) {
      throw new Error('At least 2 arms are required for a bandit simulation.');
    }
    for (const arm of arms) {
      if (arm.trueRate < 0 || arm.trueRate > 1) {
        throw new Error(`Arm "${arm.name}" conversion rate must be between 0% and 100%.`);
      }
    }

    const primary = runSingleAlgorithm(arms, primaryAlgorithm, config);
    const baseline = primaryAlgorithm === 'equal'
      ? primary
      : runSingleAlgorithm(arms, 'equal', config);

    // Optional lightweight comparison across all adaptive policies if requested
    let benchmarks = null;
    if (config.compareAll) {
      const algos = ['thompson', 'bayes_ucb', 'ucb1', 'eps_greedy', 'equal'];
      benchmarks = algos.map((alg) => {
        if (alg === primaryAlgorithm) return primary;
        if (alg === 'equal') return baseline;
        return runSingleAlgorithm(arms, alg, config);
      });
    }

    const regretSaved = baseline.finalRegret - primary.finalRegret;
    const regretReductionPct = baseline.finalRegret > 0
      ? (regretSaved / baseline.finalRegret) * 100
      : 0;
    const extraConversions = primary.totalAvgConversions - baseline.totalAvgConversions;

    return {
      primary,
      baseline,
      benchmarks,
      regretSaved,
      regretReductionPct,
      extraConversions
    };
  }

  return {
    runSingleAlgorithm,
    simulateBanditComparison
  };
}));
