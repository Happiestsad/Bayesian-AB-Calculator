/**
 * Frontend Controller for Bayesian A/B Workbench.
 */
(function () {
  'use strict';

  const AB = window.BayesAB;
  const SS = window.BayesSampleSize;
  const SEQ = window.BayesSequential;
  const MAB = window.BayesBandit;
  const CH = window.BayesCharts;

  // ---------- Helpers ----------
  function $(id) {
    return document.getElementById(id);
  }

  function showError(id, msg) {
    const el = $(id);
    if (!el) return;
    if (msg) {
      el.textContent = msg;
      el.classList.add('visible');
    } else {
      el.textContent = '';
      el.classList.remove('visible');
    }
  }

  function fmtPct(v, digits = 2) {
    return (v * 100).toFixed(digits) + '%';
  }

  function fmtSignedPct(v, digits = 2) {
    const sign = v >= 0 ? '+' : '';
    return sign + (v * 100).toFixed(digits) + '%';
  }

  function fmtSignedPp(v, digits = 2) {
    const sign = v >= 0 ? '+' : '';
    return sign + (v * 100).toFixed(digits) + ' pp';
  }

  function fmtNum(v, digits = 2) {
    if (!Number.isFinite(v)) return 'Inf';
    return v.toLocaleString(undefined, { maximumFractionDigits: digits });
  }

  // ---------- Tab Navigation ----------
  let activeTab = 'ab-tab';
  document.querySelectorAll('.tab-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.tab-btn').forEach((b) => {
        b.classList.remove('active');
        b.setAttribute('aria-selected', 'false');
      });
      document.querySelectorAll('.tab-panel').forEach((p) => p.classList.remove('active'));
      btn.classList.add('active');
      btn.setAttribute('aria-selected', 'true');
      activeTab = btn.dataset.tab;
      $(activeTab).classList.add('active');

      // Re-render visible canvases after layout becomes visible
      requestAnimationFrame(() => {
        if (activeTab === 'ab-tab') updateAB();
        if (activeTab === 'sample-tab') updateSampleSize();
        if (activeTab === 'seq-tab') {
          updateSequential();
          if (lastSimResult) CH.drawPeekingSimChart($('chart-seq-sim'), lastSimResult);
        }
        if (activeTab === 'bandit-tab' && lastMabResult) {
          CH.drawBanditRegretChart($('chart-mab-regret'), lastMabResult);
          CH.drawBanditAllocationChart($('chart-mab-alloc'), lastMabResult.primary);
        }
      });
    });
  });

  // =========================================================================
  // TAB 1: BAYESIAN A/B TEST
  // =========================================================================
  let abMode = 'conversion';

  function setAbMode(mode) {
    abMode = mode;
    document.querySelectorAll('#ab-mode-switch .seg-btn').forEach((b) => {
      b.classList.toggle('active', b.dataset.mode === mode);
    });
    $('ab-conv-inputs').style.display = mode === 'conversion' ? 'block' : 'none';
    $('ab-cont-inputs').style.display = mode === 'continuous' ? 'block' : 'none';
    $('lbl-rope').textContent = mode === 'conversion' ? 'ROPE (+/- pp)' : 'ROPE (+/- units)';
    $('lbl-loss').textContent = mode === 'conversion' ? 'Loss Thresh (pp)' : 'Loss Thresh';
    if (mode === 'conversion') {
      if (Number($('ab-rope').value) > 5) $('ab-rope').value = '0.3';
      if (Number($('ab-loss-thresh').value) >= 0.5) $('ab-loss-thresh').value = '0.1';
    } else {
      if (Number($('ab-rope').value) < 0.5) $('ab-rope').value = '0.5';
      if (Number($('ab-loss-thresh').value) < 0.2) $('ab-loss-thresh').value = '0.2';
    }
    updateAB();
  }

  document.querySelectorAll('#ab-mode-switch .seg-btn').forEach((btn) => {
    btn.addEventListener('click', () => setAbMode(btn.dataset.mode));
  });

  $('ab-prior-preset').addEventListener('change', (e) => {
    const v = e.target.value;
    if (v === 'uniform') {
      $('ab-prior-a').value = '1';
      $('ab-prior-b').value = '1';
    } else if (v === 'jeffreys') {
      $('ab-prior-a').value = '0.5';
      $('ab-prior-b').value = '0.5';
    } else if (v === 'weak5') {
      $('ab-prior-a').value = '1';
      $('ab-prior-b').value = '19';
    }
    updateAB();
  });

  document.querySelectorAll('#ab-presets .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      const p = btn.dataset.preset;
      if (p === 'rev') {
        setAbMode('continuous');
        $('ab-cont-na').value = '1200';
        $('ab-cont-ma').value = '48.5';
        $('ab-cont-sda').value = '18.2';
        $('ab-cont-nb').value = '1200';
        $('ab-cont-mb').value = '51.4';
        $('ab-cont-sdb').value = '19.0';
        $('ab-rope').value = '0.5';
        $('ab-loss-thresh').value = '0.15';
        updateAB();
        return;
      }
      setAbMode('conversion');
      if (p === 'lift') {
        $('ab-na').value = '5000'; $('ab-ca').value = '240';
        $('ab-nb').value = '5000'; $('ab-cb').value = '295';
        $('ab-rope').value = '0.3'; $('ab-loss-thresh').value = '0.1';
      } else if (p === 'close') {
        $('ab-na').value = '1500'; $('ab-ca').value = '75';
        $('ab-nb').value = '1500'; $('ab-cb').value = '84';
        $('ab-rope').value = '0.3'; $('ab-loss-thresh').value = '0.05';
      } else if (p === 'rope') {
        $('ab-na').value = '18000'; $('ab-ca').value = '900';
        $('ab-nb').value = '18000'; $('ab-cb').value = '908';
        $('ab-rope').value = '0.5'; $('ab-loss-thresh').value = '0.05';
      }
      updateAB();
    });
  });

  function updateAB() {
    showError('ab-error', '');
    try {
      const ciLevel = Number($('ab-ci-level').value);
      let result;

      if (abMode === 'conversion') {
        const nA = Number($('ab-na').value);
        const cA = Number($('ab-ca').value);
        const nB = Number($('ab-nb').value);
        const cB = Number($('ab-cb').value);
        $('badge-rate-a').textContent = nA > 0 ? fmtPct(cA / nA) : '—';
        $('badge-rate-b').textContent = nB > 0 ? fmtPct(cB / nB) : '—';

        result = AB.analyzeConversionAB({
          nA,
          cA,
          nB,
          cB,
          priorAlpha: Number($('ab-prior-a').value),
          priorBeta: Number($('ab-prior-b').value),
          credibleLevel: ciLevel,
          rope: Number($('ab-rope').value) / 100,
          lossThreshold: Number($('ab-loss-thresh').value) / 100
        });
      } else {
        result = AB.analyzeContinuousAB({
          nA: Number($('ab-cont-na').value),
          meanA: Number($('ab-cont-ma').value),
          sdA: Number($('ab-cont-sda').value),
          nB: Number($('ab-cont-nb').value),
          meanB: Number($('ab-cont-mb').value),
          sdB: Number($('ab-cont-sdb').value),
          credibleLevel: ciLevel,
          rope: Number($('ab-rope').value),
          lossThreshold: Number($('ab-loss-thresh').value)
        });
      }

      const banner = $('ab-verdict-banner');
      banner.className = `verdict-banner ${result.verdictTone}`;
      $('ab-verdict-title').textContent = result.verdict;
      $('ab-verdict-desc').textContent = result.verdictReason;
      const bfStr = Number.isFinite(result.bayesFactor10)
        ? (result.bayesFactor10 >= 1000 ? result.bayesFactor10.toExponential(2) : result.bayesFactor10.toFixed(2))
        : '>1e300';
      $('ab-bf-badge').textContent = `BF10: ${bfStr} (${result.bfInterpretation})`;

      $('kpi-prob-b').textContent = fmtPct(result.probBBeatsA);
      $('kpi-prob-a').textContent = `P(A > B): ${fmtPct(result.probABeatsB)}`;

      const isConv = result.mode === 'conversion';
      $('kpi-loss-b').textContent = isConv ? fmtPct(result.expectedLossB, 3) : result.expectedLossB.toFixed(3);
      $('kpi-loss-a').textContent = `Loss(Choose A): ${isConv ? fmtPct(result.expectedLossA, 3) : result.expectedLossA.toFixed(3)}`;

      $('kpi-diff-mean').textContent = isConv ? fmtSignedPp(result.diff.mean) : (result.diff.mean >= 0 ? '+' : '') + result.diff.mean.toFixed(3);
      $('kpi-diff-ci').textContent = `${Math.round(ciLevel * 100)}% CrI: [${isConv ? fmtSignedPp(result.diff.ciLow) : result.diff.ciLow.toFixed(3)}, ${isConv ? fmtSignedPp(result.diff.ciHigh) : result.diff.ciHigh.toFixed(3)}]`;

      $('kpi-rel-lift').textContent = fmtSignedPct(result.relativeLift.median);
      $('kpi-rel-ci').textContent = `${Math.round(ciLevel * 100)}% CrI: [${fmtSignedPct(result.relativeLift.ciLow)}, ${fmtSignedPct(result.relativeLift.ciHigh)}]`;

      // ROPE bar
      const pA = result.rope.probAGreater * 100;
      const pEq = result.rope.probInRope * 100;
      const pB = result.rope.probBGreater * 100;
      $('rope-bar-a').style.width = `${pA.toFixed(2)}%`;
      $('rope-bar-eq').style.width = `${pEq.toFixed(2)}%`;
      $('rope-bar-b').style.width = `${pB.toFixed(2)}%`;
      $('rope-lbl-a').textContent = `A meaningfully better: ${pA.toFixed(1)}%`;
      $('rope-lbl-eq').textContent = `Equivalent (ROPE): ${pEq.toFixed(1)}%`;
      $('rope-lbl-b').textContent = `B meaningfully better: ${pB.toFixed(1)}%`;

      // Summary table
      const fmtVal = (v) => (isConv ? fmtPct(v) : v.toFixed(3));
      const obsA = isConv ? result.observedRateA : result.observedMeanA;
      const obsB = isConv ? result.observedRateB : result.observedMeanB;
      $('ab-summary-tbody').innerHTML = `
        <tr>
          <td><strong>Variant A (Control)</strong></td>
          <td class="num">${fmtVal(obsA)}</td>
          <td class="num">${fmtVal(result.postA.mean)}</td>
          <td class="num">${fmtVal(result.postA.sd)}</td>
          <td class="num">[${fmtVal(result.postA.ciLow)}, ${fmtVal(result.postA.ciHigh)}]</td>
          <td class="num">${isConv ? fmtPct(result.expectedLossA, 3) : result.expectedLossA.toFixed(3)}</td>
        </tr>
        <tr>
          <td><strong>Variant B (Treatment)</strong></td>
          <td class="num">${fmtVal(obsB)}</td>
          <td class="num">${fmtVal(result.postB.mean)}</td>
          <td class="num">${fmtVal(result.postB.sd)}</td>
          <td class="num">[${fmtVal(result.postB.ciLow)}, ${fmtVal(result.postB.ciHigh)}]</td>
          <td class="num">${isConv ? fmtPct(result.expectedLossB, 3) : result.expectedLossB.toFixed(3)}</td>
        </tr>
      `;

      CH.drawPosteriorChart($('chart-ab-post'), result);
      CH.drawDifferenceChart($('chart-ab-diff'), result);
    } catch (err) {
      showError('ab-error', err.message);
    }
  }

  ['ab-na', 'ab-ca', 'ab-nb', 'ab-cb', 'ab-prior-a', 'ab-prior-b',
   'ab-cont-na', 'ab-cont-ma', 'ab-cont-sda', 'ab-cont-nb', 'ab-cont-mb', 'ab-cont-sdb',
   'ab-ci-level', 'ab-rope', 'ab-loss-thresh'].forEach((id) => {
    $(id).addEventListener('input', updateAB);
    $(id).addEventListener('change', updateAB);
  });

  // =========================================================================
  // TAB 2: SAMPLE SIZE ESTIMATION
  // =========================================================================
  function updateSampleSize() {
    showError('ss-error', '');
    try {
      const mdeType = $('ss-mde-type').value;
      const rawMde = Number($('ss-mde-val').value);
      const mdeValue = rawMde / 100;

      const res = SS.estimateSampleSize({
        baselineRate: Number($('ss-baseline').value) / 100,
        mdeType,
        mdeValue,
        alpha: Number($('ss-alpha').value) / 100,
        power: Number($('ss-power').value) / 100,
        probThreshold: Number($('ss-prob-thresh').value) / 100,
        assurance: Number($('ss-assurance').value) / 100,
        lossThreshold: Number($('ss-loss-target').value) / 100,
        precisionWidth: Number($('ss-prec-width').value) / 100,
        ratio: Number($('ss-ratio').value),
        priorAlpha: Number($('ab-prior-a').value || 1),
        priorBeta: Number($('ab-prior-b').value || 1),
        dailyVisitors: Number($('ss-daily').value),
        trafficShare: Number($('ss-share').value) / 100
      });

      $('kpi-ss-bayes').textContent = fmtNum(res.bayesianAssurance.total, 0);
      $('kpi-ss-bayes-sub').textContent = `${res.bayesianAssurance.days} days (nA=${fmtNum(res.bayesianAssurance.nA, 0)})`;

      $('kpi-ss-freq').textContent = fmtNum(res.frequentist.total, 0);
      $('kpi-ss-freq-sub').textContent = `${res.frequentist.days} days (nA=${fmtNum(res.frequentist.nA, 0)})`;

      $('kpi-ss-loss').textContent = fmtNum(res.bayesianLoss.total, 0);
      $('kpi-ss-loss-sub').textContent = `${res.bayesianLoss.days} days`;

      $('kpi-ss-prec').textContent = fmtNum(res.bayesianPrecision.total, 0);
      $('kpi-ss-prec-sub').textContent = `${res.bayesianPrecision.days} days`;

      const rows = [
        { name: `Bayesian Assurance (P(B>A)>=${$('ss-prob-thresh').value}% with ${$('ss-assurance').value}% prob)`, d: res.bayesianAssurance },
        { name: `Frequentist Power (alpha=${$('ss-alpha').value}%, power=${$('ss-power').value}%)`, d: res.frequentist },
        { name: `Bayesian Expected Loss (<= ${$('ss-loss-target').value} pp)`, d: res.bayesianLoss },
        { name: `Bayesian Precision (CrI width <= ${$('ss-prec-width').value} pp)`, d: res.bayesianPrecision }
      ];

      $('ss-tbody').innerHTML = rows.map((r) => `
        <tr>
          <td>${r.name}</td>
          <td class="num">${fmtNum(r.d.nA, 0)}</td>
          <td class="num">${fmtNum(r.d.nB, 0)}</td>
          <td class="num"><strong>${fmtNum(r.d.total, 0)}</strong></td>
          <td class="num">${Number.isFinite(r.d.days) ? r.d.days + ' days' : 'Inf'}</td>
        </tr>
      `).join('');

      CH.drawSampleSizeCurve($('chart-ss-curve'), res);
    } catch (err) {
      showError('ss-error', err.message);
    }
  }

  ['ss-baseline', 'ss-ratio', 'ss-mde-type', 'ss-mde-val', 'ss-prob-thresh',
   'ss-assurance', 'ss-alpha', 'ss-power', 'ss-loss-target', 'ss-prec-width',
   'ss-daily', 'ss-share'].forEach((id) => {
    $(id).addEventListener('input', updateSampleSize);
    $(id).addEventListener('change', updateSampleSize);
  });

  // =========================================================================
  // TAB 3: SEQUENTIAL TESTING (ANTI-PEEKING)
  // =========================================================================
  let seqCheckpoints = [
    { label: 'Day 1', nA: 800, cA: 36, nB: 800, cB: 44 },
    { label: 'Day 2', nA: 1600, cA: 72, nB: 1600, cB: 92 },
    { label: 'Day 3', nA: 2400, cA: 120, nB: 2400, cB: 128 },
    { label: 'Day 4', nA: 3200, cA: 160, nB: 3200, cB: 166 },
    { label: 'Day 5', nA: 4200, cA: 212, nB: 4200, cB: 215 },
    { label: 'Day 6', nA: 5000, cA: 250, nB: 5000, cB: 254 }
  ];

  const SEQ_AA_TRAP = [
    { label: 'Peek 1', nA: 800, cA: 38, nB: 800, cB: 41 },
    { label: 'Peek 2', nA: 1600, cA: 71, nB: 1600, cB: 96 }, // Naive p < 0.05 false alarm!
    { label: 'Peek 3', nA: 2400, cA: 118, nB: 2400, cB: 129 },
    { label: 'Peek 4', nA: 3400, cA: 170, nB: 3400, cB: 173 },
    { label: 'Peek 5', nA: 5000, cA: 250, nB: 5000, cB: 252 }
  ];

  const SEQ_TRUE_LIFT = [
    { label: 'Day 1', nA: 800, cA: 40, nB: 800, cB: 50 },
    { label: 'Day 2', nA: 1800, cA: 90, nB: 1800, cB: 118 },
    { label: 'Day 3', nA: 3000, cA: 150, nB: 3000, cB: 204 },
    { label: 'Day 4', nA: 4200, cA: 210, nB: 4200, cB: 288 },
    { label: 'Day 5', nA: 5000, cA: 250, nB: 5000, cB: 345 }
  ];

  let lastSimResult = null;

  function renderCheckpointTable(analysisRows) {
    const tbody = $('seq-tbody');
    tbody.innerHTML = '';
    analysisRows.forEach((row, idx) => {
      const tr = document.createElement('tr');
      let badgeHtml = '<span class="status-pill hold">Continue</span>';
      if (row.msprtRejected || row.gsRejected) {
        badgeHtml = '<span class="status-pill pass">Safe Stop</span>';
      } else if (row.naiveRejected) {
        badgeHtml = '<span class="status-pill warn">Naive False Alarm</span>';
      }

      tr.innerHTML = `
        <td><strong>${row.label}</strong></td>
        <td class="num"><input type="number" class="checkpoint-input" data-idx="${idx}" data-field="nA" value="${row.nA}" min="1" /></td>
        <td class="num"><input type="number" class="checkpoint-input" data-idx="${idx}" data-field="cA" value="${row.cA}" min="0" /></td>
        <td class="num"><input type="number" class="checkpoint-input" data-idx="${idx}" data-field="nB" value="${row.nB}" min="1" /></td>
        <td class="num"><input type="number" class="checkpoint-input" data-idx="${idx}" data-field="cB" value="${row.cB}" min="0" /></td>
        <td class="num">${row.zStat.toFixed(2)}</td>
        <td class="num">+/-${row.gsZBoundary.toFixed(2)}</td>
        <td class="num" style="color:${row.naiveRejected ? 'var(--danger)' : 'inherit'};font-weight:${row.naiveRejected ? '700' : '400'}">${row.naiveP.toFixed(4)}</td>
        <td class="num" style="color:${row.msprtRejected ? 'var(--emerald)' : 'inherit'};font-weight:${row.msprtRejected ? '700' : '400'}">${row.alwaysValidP.toFixed(4)}</td>
        <td>${badgeHtml}</td>
      `;
      tbody.appendChild(tr);
    });

    tbody.querySelectorAll('.checkpoint-input').forEach((inp) => {
      inp.addEventListener('change', (e) => {
        const idx = Number(e.target.dataset.idx);
        const field = e.target.dataset.field;
        seqCheckpoints[idx][field] = Number(e.target.value);
        updateSequential();
      });
    });
  }

  function updateSequential() {
    showError('seq-error', '');
    try {
      const alpha = Number($('seq-alpha').value) / 100;
      const tau = Number($('seq-tau').value);
      const plannedTotalN = Number($('seq-max-n').value);
      const spendingType = $('seq-spending').value;

      const res = SEQ.analyzeSequentialPeeks({
        checkpoints: seqCheckpoints,
        alpha,
        tau,
        plannedTotalN,
        spendingType
      });

      const last = res.rows[res.rows.length - 1];
      $('kpi-seq-avp').textContent = last ? last.alwaysValidP.toFixed(4) : '—';
      $('kpi-seq-e').textContent = last ? `Max E-value: ${last.maxEValue.toFixed(2)} (Stop >= ${(1 / alpha).toFixed(1)})` : '—';

      $('kpi-seq-gs').textContent = res.summary.gsFirstTrigger ? `Stop @ ${res.summary.gsFirstTrigger}` : 'Continue';
      $('kpi-seq-gs-sub').textContent = `${spendingType === 'obf' ? "O'Brien-Fleming" : 'Pocock'} (alpha=${(alpha * 100).toFixed(1)}%)`;

      $('kpi-seq-naive').textContent = res.summary.naiveFirstTrigger ? `Triggered @ ${res.summary.naiveFirstTrigger}` : 'No Trigger';
      $('kpi-seq-ci').textContent = last ? `[${fmtSignedPp(last.ciLow)}, ${fmtSignedPp(last.ciHigh)}]` : '—';
      $('kpi-seq-bayes').textContent = last ? `Bayes P(B>A): ${fmtPct(last.probBBeatsA)}` : '—';

      renderCheckpointTable(res.rows);
      CH.drawSequentialBoundaryChart($('chart-seq-bounds'), res.rows, alpha);
    } catch (err) {
      showError('seq-error', err.message);
    }
  }

  function runPeekingSimulation() {
    const pA = Number($('sim-pa').value) / 100;
    const pB = Number($('sim-pb').value) / 100;
    const numPeeks = Number($('sim-peeks').value);
    const numRuns = Number($('sim-runs').value);
    const alpha = Number($('seq-alpha').value) / 100;
    const tau = Number($('seq-tau').value);
    const spendingType = $('seq-spending').value;

    lastSimResult = SEQ.simulatePeekingExperiment({
      pA,
      pB,
      numPeeks,
      numRuns,
      alpha,
      tau,
      spendingType,
      nPerArmMax: Math.max(500, Math.round(Number($('seq-max-n').value) / 2))
    });

    $('sim-mode-tag').textContent = lastSimResult.isNullAA ? 'A/A Null — Type I Error' : 'A/B Lift — Power';
    const r = lastSimResult.rates;
    $('sim-rates-summary').textContent =
      `False/Rejection Rate across ${numPeeks} peeks: Naive=${fmtPct(r.naive, 1)} | Unadj Bayes=${fmtPct(r.bayesUnadjusted, 1)} | GS=${fmtPct(r.gs, 1)} | mSPRT=${fmtPct(r.msprt, 1)}`;

    CH.drawPeekingSimChart($('chart-seq-sim'), lastSimResult);
  }

  $('btn-seq-aa').addEventListener('click', () => {
    seqCheckpoints = SEQ_AA_TRAP.map((x) => ({ ...x }));
    updateSequential();
  });

  $('btn-seq-ab').addEventListener('click', () => {
    seqCheckpoints = SEQ_TRUE_LIFT.map((x) => ({ ...x }));
    updateSequential();
  });

  $('btn-seq-add-row').addEventListener('click', () => {
    const last = seqCheckpoints[seqCheckpoints.length - 1];
    seqCheckpoints.push({
      label: `Peek ${seqCheckpoints.length + 1}`,
      nA: last.nA + 1000,
      cA: last.cA + Math.round(1000 * (last.cA / last.nA)),
      nB: last.nB + 1000,
      cB: last.cB + Math.round(1000 * (last.cB / last.nB))
    });
    updateSequential();
  });

  $('btn-run-peek-sim').addEventListener('click', runPeekingSimulation);
  ['seq-alpha', 'seq-tau', 'seq-spending', 'seq-max-n'].forEach((id) => {
    $(id).addEventListener('change', () => {
      updateSequential();
      runPeekingSimulation();
    });
  });

  // =========================================================================
  // TAB 4: MULTI-ARMED BANDIT
  // =========================================================================
  let mabArms = [
    { name: 'Control (A)', trueRate: 0.045 },
    { name: 'Layout B', trueRate: 0.052 },
    { name: 'Pricing C (Best)', trueRate: 0.068 },
    { name: 'Hero D', trueRate: 0.039 }
  ];
  let lastMabResult = null;

  function renderMabArmsList() {
    const container = $('mab-arms-list');
    container.innerHTML = '';
    mabArms.forEach((arm, idx) => {
      const div = document.createElement('div');
      div.className = 'arm-row';
      div.innerHTML = `
        <input type="text" value="${arm.name}" data-idx="${idx}" data-key="name" />
        <input type="number" value="${(arm.trueRate * 100).toFixed(2)}" min="0" max="100" step="0.2" data-idx="${idx}" data-key="rate" />
        <button class="icon-btn" title="Remove arm" data-idx="${idx}" ${mabArms.length <= 2 ? 'disabled' : ''}>x</button>
      `;
      container.appendChild(div);
    });

    container.querySelectorAll('input').forEach((inp) => {
      inp.addEventListener('change', (e) => {
        const idx = Number(e.target.dataset.idx);
        const key = e.target.dataset.key;
        if (key === 'name') mabArms[idx].name = e.target.value || `Arm ${idx + 1}`;
        else mabArms[idx].trueRate = Math.min(1, Math.max(0, Number(e.target.value) / 100));
      });
    });

    container.querySelectorAll('.icon-btn').forEach((btn) => {
      btn.addEventListener('click', (e) => {
        const idx = Number(e.target.dataset.idx);
        if (mabArms.length > 2) {
          mabArms.splice(idx, 1);
          renderMabArmsList();
          runBanditSim();
        }
      });
    });
  }

  $('btn-mab-add-arm').addEventListener('click', () => {
    if (mabArms.length >= 8) return;
    const letter = String.fromCharCode(65 + mabArms.length);
    mabArms.push({ name: `Variant ${letter}`, trueRate: 0.05 });
    renderMabArmsList();
    runBanditSim();
  });

  function runBanditSim() {
    showError('mab-error', '');
    try {
      const algorithm = $('mab-algo').value;
      const horizon = Number($('mab-horizon').value);
      const batchSize = Number($('mab-batch').value);
      const numRuns = Number($('mab-runs').value);
      const priorAlpha = Number($('mab-pa').value);
      const priorBeta = Number($('mab-pb').value);
      const compareAll = $('mab-compare-all').checked;

      lastMabResult = MAB.simulateBanditComparison(mabArms, algorithm, {
        horizon,
        batchSize,
        numRuns,
        priorAlpha,
        priorBeta,
        compareAll
      });

      const p = lastMabResult.primary;
      const optArm = p.arms[p.optimalArmIdx];

      $('kpi-mab-regret').textContent = p.finalRegret.toFixed(1);
      $('kpi-mab-regret-sub').textContent = `Reduced by ${lastMabResult.regretReductionPct.toFixed(1)}% vs A/B`;
      $('kpi-mab-conv').textContent = fmtNum(p.totalAvgConversions, 1);
      $('kpi-mab-extra').textContent = `Extra vs Equal A/B: ${lastMabResult.extraConversions >= 0 ? '+' : ''}${lastMabResult.extraConversions.toFixed(1)}`;
      $('kpi-mab-opt').textContent = fmtPct(optArm.trafficShare, 1);
      $('kpi-mab-opt-name').textContent = `Optimal: ${optArm.name}`;
      $('kpi-mab-base-regret').textContent = lastMabResult.baseline.finalRegret.toFixed(1);

      $('mab-tbody').innerHTML = p.arms.map((a) => `
        <tr>
          <td><strong>${a.name}</strong> ${a.isOptimal ? '<span class="status-pill pass">True Best</span>' : ''}</td>
          <td class="num">${fmtPct(a.trueRate)}</td>
          <td class="num">${fmtNum(a.avgPulls, 0)}</td>
          <td class="num"><strong>${fmtPct(a.trafficShare, 1)}</strong></td>
          <td class="num">${fmtPct(a.postMean)}</td>
          <td class="num">[${fmtPct(a.ciLow)}, ${fmtPct(a.ciHigh)}]</td>
          <td class="num">${fmtPct(a.probBest, 1)}</td>
        </tr>
      `).join('');

      CH.drawBanditRegretChart($('chart-mab-regret'), lastMabResult);
      CH.drawBanditAllocationChart($('chart-mab-alloc'), p);
    } catch (err) {
      showError('mab-error', err.message);
    }
  }

  $('btn-run-mab').addEventListener('click', runBanditSim);
  $('mab-algo').addEventListener('change', runBanditSim);
  $('mab-compare-all').addEventListener('change', runBanditSim);

  // ---------- Initial Boot ----------
  renderMabArmsList();
  updateAB();
  updateSampleSize();
  updateSequential();
  runPeekingSimulation();
  runBanditSim();

  window.addEventListener('resize', () => {
    if (activeTab === 'ab-tab') updateAB();
    if (activeTab === 'sample-tab') updateSampleSize();
    if (activeTab === 'seq-tab') {
      updateSequential();
      if (lastSimResult) CH.drawPeekingSimChart($('chart-seq-sim'), lastSimResult);
    }
    if (activeTab === 'bandit-tab' && lastMabResult) {
      CH.drawBanditRegretChart($('chart-mab-regret'), lastMabResult);
      CH.drawBanditAllocationChart($('chart-mab-alloc'), lastMabResult.primary);
    }
  });
})();
