(function (root) {
  'use strict';

  const M = root.BayesMath;
  const AB = root.BayesAB;
  const SS = root.BayesSampleSize;
  const SEQ = root.BayesSequential;
  const MAB = root.BayesBandit;

  const results = [];

  function assert(name, cond, detail = '') {
    results.push({ name, pass: Boolean(cond), detail });
    if (!cond) {
      console.error('FAIL:', name, detail);
    }
  }

  function assertClose(name, actual, expected, tol = 1e-6) {
    const diff = Math.abs(actual - expected);
    assert(name, Number.isFinite(actual) && diff <= tol, `got ${actual}, expected ${expected} (diff=${diff})`);
  }

  // 1. Math primitives
  assertClose('logGamma(5) = ln(24)', M.logGamma(5), Math.log(24), 1e-12);
  assertClose('logGamma(0.5) = 0.5*ln(pi)', M.logGamma(0.5), 0.5 * Math.log(Math.PI), 1e-12);
  assertClose('betaCdf(0.2, 2, 3) = 0.1808', M.betaCdf(0.2, 2, 3), 0.1808, 1e-10);
  assertClose('betaCdf symmetry', M.betaCdf(0.37, 3.5, 7.2) + M.betaCdf(0.63, 7.2, 3.5), 1, 1e-12);
  const q = M.betaQuantile(0.975, 45, 955);
  assertClose('betaQuantile round-trip', M.betaCdf(q, 45, 955), 0.975, 1e-10);
  assertClose('normalQuantile(0.975)', M.normalQuantile(0.975), 1.959963984540054, 1e-6);
  assertClose('studentTCdf(1, df=1) = 0.75', M.studentTCdf(1, 1), 0.75, 1e-10);

  // 2. Bayesian A/B exact quadrature
  const sym = AB.analyzeConversionAB({ nA: 2000, cA: 100, nB: 2000, cB: 100, priorAlpha: 1, priorBeta: 1 });
  assertClose('Symmetric P(B>A) = 0.5', sym.probBBeatsA, 0.5, 1e-10);
  assertClose('Symmetric ExpectedLoss equality', sym.expectedLossA, sym.expectedLossB, 1e-10);
  assert('Symmetric BF10 < 1 (favors H0)', sym.bayesFactor10 < 0.2, `BF10=${sym.bayesFactor10}`);

  const lift = AB.analyzeConversionAB({ nA: 5000, cA: 240, nB: 5000, cB: 295, priorAlpha: 0.5, priorBeta: 0.5, rope: 0.002 });
  assert('Clear lift P(B>A) > 0.99', lift.probBBeatsA > 0.99, `P=${lift.probBBeatsA}`);
  assert('Expected loss B < Expected loss A', lift.expectedLossB < lift.expectedLossA);
  assertClose(
    'ROPE probabilities sum to 1',
    lift.rope.probAGreater + lift.rope.probInRope + lift.rope.probBGreater,
    1,
    1e-6
  );

  const contSym = AB.analyzeContinuousAB({ nA: 500, meanA: 50, sdA: 12, nB: 500, meanB: 50, sdB: 12 });
  assertClose('Continuous symmetric P(B>A) = 0.5', contSym.probBBeatsA, 0.5, 1e-8);

  // 3. Sample size monotonicity
  const ss10 = SS.estimateSampleSize({ baselineRate: 0.05, mdeType: 'relative', mdeValue: 0.10 });
  const ss20 = SS.estimateSampleSize({ baselineRate: 0.05, mdeType: 'relative', mdeValue: 0.20 });
  assert('Smaller MDE requires larger Bayes N', ss10.bayesianAssurance.total > ss20.bayesianAssurance.total);
  assert('Smaller MDE requires larger Freq N', ss10.frequentist.total > ss20.frequentist.total);

  // 4. Sequential boundaries & Peeking control
  const obf5 = SEQ.computeGroupSequentialBoundaries([0.2, 0.4, 0.6, 0.8, 1.0], 0.05, 'obf');
  assert('OBF boundaries strictly decrease', obf5[0].zBoundary > obf5[1].zBoundary && obf5[3].zBoundary > obf5[4].zBoundary);
  assert('OBF look 5 boundary in [1.98, 2.12]', obf5[4].zBoundary >= 1.98 && obf5[4].zBoundary <= 2.12, `z5=${obf5[4].zBoundary}`);

  const peekSim = SEQ.simulatePeekingExperiment({
    numRuns: 400,
    numPeeks: 12,
    nPerArmMax: 5000,
    pA: 0.05,
    pB: 0.05,
    alpha: 0.05,
    tau: 0.015,
    spendingType: 'obf',
    seed: 999
  });
  assert('Naive peeking inflates false positives (>12%)', peekSim.rates.naive > 0.12, `naive=${peekSim.rates.naive}`);
  assert('mSPRT controls Type I error (<=7%)', peekSim.rates.msprt <= 0.07, `msprt=${peekSim.rates.msprt}`);
  assert('Group Sequential controls Type I error (<=7%)', peekSim.rates.gs <= 0.07, `gs=${peekSim.rates.gs}`);

  // 5. Multi-armed bandit convergence
  const mabRes = MAB.simulateBanditComparison(
    [
      { name: 'A', trueRate: 0.04 },
      { name: 'B', trueRate: 0.05 },
      { name: 'C', trueRate: 0.08 }
    ],
    'thompson',
    { horizon: 5000, batchSize: 10, numRuns: 25, compareAll: false, seed: 42 }
  );
  assert('Thompson Sampling reduces regret vs Equal A/B', mabRes.primary.finalRegret < 0.6 * mabRes.baseline.finalRegret,
    `TS=${mabRes.primary.finalRegret}, AB=${mabRes.baseline.finalRegret}`);
  assert('Optimal arm C gets >60% traffic', mabRes.primary.arms[2].trafficShare > 0.60,
    `share=${mabRes.primary.arms[2].trafficShare}`);

  root.TEST_RESULTS = {
    total: results.length,
    passed: results.filter((r) => r.pass).length,
    failed: results.filter((r) => !r.pass).length,
    results
  };

  if (typeof document !== 'undefined') {
    const summaryEl = document.getElementById('test-summary');
    const listEl = document.getElementById('test-list');
    if (summaryEl && listEl) {
      summaryEl.textContent = `${root.TEST_RESULTS.passed} / ${root.TEST_RESULTS.total} tests passed (${root.TEST_RESULTS.failed} failed)`;
      summaryEl.style.color = root.TEST_RESULTS.failed === 0 ? '#059669' : '#dc2626';
      listEl.innerHTML = results.map((r) => `
        <li style="margin:6px 0;color:${r.pass ? '#065f46' : '#991b1b'};">
          <strong>[${r.pass ? 'PASS' : 'FAIL'}]</strong> ${r.name} ${r.detail ? `— <code>${r.detail}</code>` : ''}
        </li>
      `).join('');
    }
  }
}(typeof self !== 'undefined' ? self : this));
