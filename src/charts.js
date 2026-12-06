/**
 * Pure Canvas Charting Helpers (Zero external dependencies, Retina DPI aware).
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.BayesCharts = factory();
  }
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const PALETTE = {
    a: '#2563eb',       // Blue
    aFill: 'rgba(37, 99, 235, 0.16)',
    b: '#059669',       // Emerald
    bFill: 'rgba(5, 150, 105, 0.16)',
    diff: '#7c3aed',    // Violet
    diffFill: 'rgba(124, 58, 237, 0.16)',
    rope: 'rgba(245, 158, 11, 0.18)',
    ropeStroke: '#d97706',
    danger: '#dc2626',
    slate: '#475569',
    grid: '#e2e8f0',
    axis: '#94a3b8',
    text: '#1e293b',
    muted: '#64748b',
    arms: ['#2563eb', '#059669', '#d97706', '#7c3aed', '#db2777', '#0891b2', '#65a30d', '#ea580c']
  };

  function setupCanvas(canvas) {
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.getBoundingClientRect();
    const width = Math.max(320, Math.floor(rect.width || canvas.width || 600));
    const height = Math.max(200, Math.floor(rect.height || canvas.height || 260));
    canvas.width = width * dpr;
    canvas.height = height * dpr;
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, width, height);
    return { ctx, width, height };
  }

  function niceTicks(min, max, count = 5) {
    if (!Number.isFinite(min) || !Number.isFinite(max) || max <= min) {
      return [min || 0];
    }
    const range = max - min;
    const rough = range / Math.max(1, count - 1);
    const pow10 = Math.pow(10, Math.floor(Math.log10(rough)));
    const frac = rough / pow10;
    let step;
    if (frac <= 1.5) step = 1 * pow10;
    else if (frac <= 3) step = 2 * pow10;
    else if (frac <= 7) step = 5 * pow10;
    else step = 10 * pow10;

    const start = Math.ceil(min / step) * step;
    const ticks = [];
    for (let v = start; v <= max + step * 1e-6; v += step) {
      ticks.push(v);
    }
    return ticks;
  }

  function formatCompact(v) {
    if (Math.abs(v) >= 1e6) return (v / 1e6).toFixed(1) + 'M';
    if (Math.abs(v) >= 1e3) return (v / 1e3).toFixed(1) + 'k';
    if (Math.abs(v) >= 10) return v.toFixed(0);
    if (Math.abs(v) >= 0.1) return v.toFixed(2);
    return v.toFixed(3);
  }

  function drawAxesAndGrid(ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap, xFmt, yFmt) {
    ctx.strokeStyle = PALETTE.grid;
    ctx.lineWidth = 1;
    ctx.font = '11px Inter, system-ui, -apple-system, sans-serif';
    ctx.fillStyle = PALETTE.muted;

    // Horizontal gridlines
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (const yt of yTicks) {
      const py = yMap(yt);
      ctx.beginPath();
      ctx.moveTo(pad.left, py);
      ctx.lineTo(pad.left + plotW, py);
      ctx.stroke();
      if (yFmt) ctx.fillText(yFmt(yt), pad.left - 8, py);
    }

    // Vertical gridlines
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    for (const xt of xTicks) {
      const px = xMap(xt);
      ctx.beginPath();
      ctx.moveTo(px, pad.top);
      ctx.lineTo(px, pad.top + plotH);
      ctx.stroke();
      if (xFmt) ctx.fillText(xFmt(xt), px, pad.top + plotH + 6);
    }

    // Baseline axes
    ctx.strokeStyle = PALETTE.axis;
    ctx.beginPath();
    ctx.moveTo(pad.left, pad.top);
    ctx.lineTo(pad.left, pad.top + plotH);
    ctx.lineTo(pad.left + plotW, pad.top + plotH);
    ctx.stroke();
  }

  function layoutLegend(ctx, items, startX, maxX) {
    ctx.font = '600 11px Inter, system-ui, -apple-system, sans-serif';
    const placements = [];
    let curX = startX;
    let row = 0;
    for (const item of items) {
      const itemW = 17 + ctx.measureText(item.label).width + 14;
      if (curX > startX && curX + itemW > maxX) {
        row += 1;
        curX = startX;
      }
      placements.push({ item, x: curX, row });
      curX += itemW;
    }
    return { rows: row + 1, placements };
  }

  function drawLegend(ctx, items, x, y, maxX = 1000) {
    const { placements } = layoutLegend(ctx, items, x, maxX);
    ctx.font = '600 11px Inter, system-ui, -apple-system, sans-serif';
    ctx.textBaseline = 'middle';
    ctx.textAlign = 'left';
    for (const p of placements) {
      const py = y + p.row * 17;
      ctx.fillStyle = p.item.color;
      ctx.fillRect(p.x, py - 4, 12, 8);
      ctx.fillStyle = PALETTE.text;
      ctx.fillText(p.item.label, p.x + 16, py);
    }
  }

  function drawPosteriorChart(canvas, result) {
    const { ctx, width, height } = setupCanvas(canvas);
    const pad = { top: 30, right: 20, bottom: 32, left: 48 };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    const { xMin, xMax, curveA, curveB } = result.curves;
    const maxY = Math.max(
      ...curveA.map((p) => (Number.isFinite(p.y) ? p.y : 0)),
      ...curveB.map((p) => (Number.isFinite(p.y) ? p.y : 0)),
      1e-6
    ) * 1.12;

    const xMap = (x) => pad.left + ((x - xMin) / Math.max(1e-12, xMax - xMin)) * plotW;
    const yMap = (y) => pad.top + plotH - (y / maxY) * plotH;

    const isPct = result.mode === 'conversion';
    const xTicks = niceTicks(xMin, xMax, 6);
    const yTicks = niceTicks(0, maxY, 4);
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => isPct ? (v * 100).toFixed(2) + '%' : formatCompact(v),
      (v) => formatCompact(v)
    );

    function drawCurve(curve, post, strokeColor, fillColor) {
      // Shaded 95% CrI area
      ctx.beginPath();
      let started = false;
      for (const pt of curve) {
        if (pt.x >= post.ciLow && pt.x <= post.ciHigh) {
          const px = xMap(pt.x);
          const py = yMap(Number.isFinite(pt.y) ? pt.y : 0);
          if (!started) {
            ctx.moveTo(px, yMap(0));
            ctx.lineTo(px, py);
            started = true;
          } else {
            ctx.lineTo(px, py);
          }
        }
      }
      if (started) {
        const endX = Math.min(xMax, post.ciHigh);
        ctx.lineTo(xMap(endX), yMap(0));
        ctx.closePath();
        ctx.fillStyle = fillColor;
        ctx.fill();
      }

      // Full PDF line
      ctx.beginPath();
      curve.forEach((pt, idx) => {
        const px = xMap(pt.x);
        const py = yMap(Number.isFinite(pt.y) ? pt.y : 0);
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = strokeColor;
      ctx.lineWidth = 2.25;
      ctx.stroke();

      // Mean dashed line
      ctx.save();
      ctx.setLineDash([4, 4]);
      ctx.strokeStyle = strokeColor;
      ctx.lineWidth = 1.25;
      ctx.beginPath();
      ctx.moveTo(xMap(post.mean), pad.top);
      ctx.lineTo(xMap(post.mean), pad.top + plotH);
      ctx.stroke();
      ctx.restore();
    }

    drawCurve(curveA, result.postA, PALETTE.a, PALETTE.aFill);
    drawCurve(curveB, result.postB, PALETTE.b, PALETTE.bFill);

    drawLegend(ctx, [
      { label: 'Variant A (Control)', color: PALETTE.a },
      { label: 'Variant B (Treatment)', color: PALETTE.b }
    ], pad.left, 14);
  }

  function drawDifferenceChart(canvas, result) {
    const { ctx, width, height } = setupCanvas(canvas);
    const pad = { top: 30, right: 20, bottom: 32, left: 48 };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    const { dMin, dMax, diffCurve } = result.curves;
    const ropeT = result.rope.threshold;
    const minX = Math.min(dMin, -ropeT * 1.1);
    const maxX = Math.max(dMax, ropeT * 1.1);
    const maxY = Math.max(...diffCurve.map((p) => (Number.isFinite(p.y) ? p.y : 0)), 1e-6) * 1.12;

    const xMap = (x) => pad.left + ((x - minX) / Math.max(1e-12, maxX - minX)) * plotW;
    const yMap = (y) => pad.top + plotH - (y / maxY) * plotH;

    const isPct = result.mode === 'conversion';
    const xTicks = niceTicks(minX, maxX, 6);
    const yTicks = niceTicks(0, maxY, 4);
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => isPct ? (v >= 0 ? '+' : '') + (v * 100).toFixed(2) + 'pp' : formatCompact(v),
      (v) => formatCompact(v)
    );

    // ROPE band
    if (ropeT > 0) {
      const rx1 = Math.max(pad.left, xMap(-ropeT));
      const rx2 = Math.min(pad.left + plotW, xMap(ropeT));
      if (rx2 > rx1) {
        ctx.fillStyle = PALETTE.rope;
        ctx.fillRect(rx1, pad.top, rx2 - rx1, plotH);
      }
    }

    // Zero reference line
    if (0 >= minX && 0 <= maxX) {
      ctx.save();
      ctx.setLineDash([5, 4]);
      ctx.strokeStyle = PALETTE.slate;
      ctx.lineWidth = 1.25;
      ctx.beginPath();
      ctx.moveTo(xMap(0), pad.top);
      ctx.lineTo(xMap(0), pad.top + plotH);
      ctx.stroke();
      ctx.restore();
    }

    // Shaded CrI of difference
    ctx.beginPath();
    let started = false;
    for (const pt of diffCurve) {
      if (pt.x >= result.diff.ciLow && pt.x <= result.diff.ciHigh) {
        const px = xMap(pt.x);
        const py = yMap(pt.y);
        if (!started) {
          ctx.moveTo(px, yMap(0));
          ctx.lineTo(px, py);
          started = true;
        } else {
          ctx.lineTo(px, py);
        }
      }
    }
    if (started) {
      ctx.lineTo(xMap(Math.min(maxX, result.diff.ciHigh)), yMap(0));
      ctx.closePath();
      ctx.fillStyle = PALETTE.diffFill;
      ctx.fill();
    }

    // PDF curve
    ctx.beginPath();
    diffCurve.forEach((pt, idx) => {
      const px = xMap(pt.x);
      const py = yMap(pt.y);
      if (idx === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.strokeStyle = PALETTE.diff;
    ctx.lineWidth = 2.25;
    ctx.stroke();

    drawLegend(ctx, [
      { label: 'Posterior Lift (B - A)', color: PALETTE.diff },
      { label: 'ROPE Band', color: PALETTE.ropeStroke }
    ], pad.left, 14);
  }

  function drawSampleSizeCurve(canvas, result) {
    const { ctx, width, height } = setupCanvas(canvas);
    const pad = { top: 30, right: 20, bottom: 34, left: 60 };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    const curve = result.curve;
    const xMin = curve[0].relMde;
    const xMax = curve[curve.length - 1].relMde;
    const maxN = Math.max(...curve.map((c) => Math.max(c.freqTotal, c.bayesTotal))) * 1.1;

    const xMap = (x) => pad.left + ((x - xMin) / (xMax - xMin)) * plotW;
    const yMap = (y) => pad.top + plotH - (y / Math.max(1, maxN)) * plotH;

    const xTicks = niceTicks(xMin, xMax, 6);
    const yTicks = niceTicks(0, maxN, 5);
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => (v * 100).toFixed(0) + '%',
      (v) => formatCompact(v)
    );

    function plotLine(key, color, dashed = false) {
      ctx.save();
      if (dashed) ctx.setLineDash([6, 4]);
      ctx.beginPath();
      curve.forEach((pt, i) => {
        const px = xMap(pt.relMde);
        const py = yMap(pt[key]);
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = color;
      ctx.lineWidth = 2.25;
      ctx.stroke();
      ctx.restore();

      ctx.fillStyle = color;
      for (const pt of curve) {
        ctx.beginPath();
        ctx.arc(xMap(pt.relMde), yMap(pt[key]), 3.2, 0, Math.PI * 2);
        ctx.fill();
      }
    }

    plotLine('bayesTotal', PALETTE.b, false);
    plotLine('freqTotal', PALETTE.a, true);

    // Highlight current selected MDE
    if (result.relDelta >= xMin && result.relDelta <= xMax) {
      ctx.save();
      ctx.setLineDash([3, 3]);
      ctx.strokeStyle = PALETTE.diff;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.moveTo(xMap(result.relDelta), pad.top);
      ctx.lineTo(xMap(result.relDelta), pad.top + plotH);
      ctx.stroke();
      ctx.restore();
    }

    drawLegend(ctx, [
      { label: 'Bayesian Assurance N', color: PALETTE.b },
      { label: 'Frequentist Power N', color: PALETTE.a }
    ], pad.left, 14);
  }

  function drawSequentialBoundaryChart(canvas, rows, alpha) {
    const { ctx, width, height } = setupCanvas(canvas);
    const zFixed = 1.95996;
    const legendItems = [
      { label: 'Observed Z', color: PALETTE.a },
      { label: 'GS Bound', color: PALETTE.b },
      { label: `Fixed (+/-${zFixed.toFixed(2)})`, color: PALETTE.danger }
    ];
    const padLeft = 48;
    const padRight = 16;
    const legendMeta = layoutLegend(ctx, legendItems, padLeft, width - padRight);
    const pad = { top: 14 + legendMeta.rows * 17, right: padRight, bottom: 32, left: padLeft };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    if (!rows || rows.length === 0) return;

    const xMin = rows[0].fraction;
    const xMax = Math.max(1, rows[rows.length - 1].fraction);
    const maxAbsZ = Math.max(
      3.5,
      ...rows.map((r) => Math.max(Math.abs(r.zStat), Math.min(6, r.gsZBoundary)))
    ) * 1.1;

    const xMap = (x) => pad.left + ((x - xMin) / Math.max(1e-6, xMax - xMin)) * plotW;
    const yMap = (y) => pad.top + plotH - ((y + maxAbsZ) / (2 * maxAbsZ)) * plotH;

    const xTicks = niceTicks(xMin, xMax, 5);
    const yTicks = niceTicks(-maxAbsZ, maxAbsZ, 5);
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => (v * 100).toFixed(0) + '%',
      (v) => v.toFixed(1)
    );

    // Fixed horizon z = +/- 1.96 (for alpha)
    ctx.save();
    ctx.setLineDash([5, 4]);
    ctx.strokeStyle = PALETTE.danger;
    ctx.lineWidth = 1.2;
    [zFixed, -zFixed].forEach((zv) => {
      ctx.beginPath();
      ctx.moveTo(pad.left, yMap(zv));
      ctx.lineTo(pad.left + plotW, yMap(zv));
      ctx.stroke();
    });
    ctx.restore();

    // Group Sequential +boundary and -boundary
    [1, -1].forEach((sign) => {
      ctx.beginPath();
      rows.forEach((r, i) => {
        const px = xMap(r.fraction);
        const py = yMap(sign * Math.min(maxAbsZ, r.gsZBoundary));
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = PALETTE.b;
      ctx.lineWidth = 2;
      ctx.stroke();
    });

    // Observed Z trajectory
    ctx.beginPath();
    rows.forEach((r, i) => {
      const px = xMap(r.fraction);
      const py = yMap(r.zStat);
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.strokeStyle = PALETTE.a;
    ctx.lineWidth = 2.5;
    ctx.stroke();

    ctx.fillStyle = PALETTE.a;
    for (const r of rows) {
      ctx.beginPath();
      ctx.arc(xMap(r.fraction), yMap(r.zStat), 3.5, 0, Math.PI * 2);
      ctx.fill();
    }

    drawLegend(ctx, legendItems, pad.left, 12, width - pad.right);
  }

  function drawPeekingSimChart(canvas, simResult) {
    const { ctx, width, height } = setupCanvas(canvas);
    const legendItems = [
      { label: 'Naive Peeking', color: PALETTE.danger },
      { label: 'Unadj. Bayes', color: PALETTE.ropeStroke },
      { label: 'Group Seq', color: PALETTE.a },
      { label: 'mSPRT', color: PALETTE.b }
    ];
    const padLeft = 52;
    const padRight = 16;
    const legendMeta = layoutLegend(ctx, legendItems, padLeft, width - padRight);
    const pad = { top: 14 + legendMeta.rows * 17, right: padRight, bottom: 32, left: padLeft };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    const traj = simResult.trajectory;
    const xMin = 1;
    const xMax = Math.max(2, traj.length);
    const maxY = Math.max(
      0.15,
      ...traj.map((t) => Math.max(t.naive, t.msprt, t.gs, t.bayesUnadjusted))
    ) * 1.12;

    const xMap = (x) => pad.left + ((x - xMin) / (xMax - xMin)) * plotW;
    const yMap = (y) => pad.top + plotH - (y / maxY) * plotH;

    const xTicks = niceTicks(xMin, xMax, Math.min(6, traj.length));
    const yTicks = niceTicks(0, maxY, 5);
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => '#' + Math.round(v),
      (v) => (v * 100).toFixed(0) + '%'
    );

    // Target alpha line
    ctx.save();
    ctx.setLineDash([5, 4]);
    ctx.strokeStyle = PALETTE.slate;
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.moveTo(pad.left, yMap(simResult.alpha));
    ctx.lineTo(pad.left + plotW, yMap(simResult.alpha));
    ctx.stroke();
    ctx.restore();

    function drawSeries(key, color) {
      ctx.beginPath();
      traj.forEach((pt, i) => {
        const px = xMap(pt.peek);
        const py = yMap(pt[key]);
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = color;
      ctx.lineWidth = 2.3;
      ctx.stroke();
    }

    drawSeries('naive', PALETTE.danger);
    drawSeries('bayesUnadjusted', PALETTE.ropeStroke);
    drawSeries('gs', PALETTE.a);
    drawSeries('msprt', PALETTE.b);

    drawLegend(ctx, legendItems, pad.left, 12, width - pad.right);
  }

  function drawBanditRegretChart(canvas, simOutput) {
    const { ctx, width, height } = setupCanvas(canvas);
    const seriesList = simOutput.benchmarks
      ? simOutput.benchmarks
      : (simOutput.primary === simOutput.baseline ? [simOutput.primary] : [simOutput.primary, simOutput.baseline]);

    const algoMeta = {
      thompson: { label: 'Thompson', color: PALETTE.b },
      bayes_ucb: { label: 'Bayes-UCB', color: PALETTE.diff },
      ucb1: { label: 'UCB1', color: PALETTE.a },
      eps_greedy: { label: 'Eps-Greedy', color: PALETTE.ropeStroke },
      equal: { label: 'Fixed A/B', color: PALETTE.danger }
    };
    const legendItems = seriesList.map((s) => algoMeta[s.algorithm] || { label: s.algorithm, color: PALETTE.slate });

    const padLeft = 54;
    const padRight = 16;
    const legendMeta = layoutLegend(ctx, legendItems, padLeft, width - padRight);
    const pad = { top: 14 + legendMeta.rows * 17, right: padRight, bottom: 32, left: padLeft };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    const xMin = 0;
    const xMax = simOutput.primary.horizon;
    const maxY = Math.max(
      1,
      ...seriesList.flatMap((s) => s.timeline.map((p) => p.regret))
    ) * 1.1;

    const xMap = (x) => pad.left + ((x - xMin) / Math.max(1, xMax - xMin)) * plotW;
    const yMap = (y) => pad.top + plotH - (y / maxY) * plotH;

    const xTicks = niceTicks(xMin, xMax, 6);
    const yTicks = niceTicks(0, maxY, 5);
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => formatCompact(v),
      (v) => formatCompact(v)
    );

    for (const s of seriesList) {
      const meta = algoMeta[s.algorithm] || { label: s.algorithm, color: PALETTE.slate };
      ctx.save();
      if (s.algorithm === 'equal') ctx.setLineDash([6, 4]);
      ctx.beginPath();
      s.timeline.forEach((pt, idx) => {
        const px = xMap(pt.t);
        const py = yMap(pt.regret);
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = meta.color;
      ctx.lineWidth = s.algorithm === simOutput.primary.algorithm ? 2.6 : 1.8;
      ctx.stroke();
      ctx.restore();
    }

    drawLegend(ctx, legendItems, pad.left, 12, width - pad.right);
  }

  function drawBanditAllocationChart(canvas, primaryResult) {
    const { ctx, width, height } = setupCanvas(canvas);
    const tl = primaryResult.timeline;
    const K = primaryResult.arms.length;

    const legendItems = primaryResult.arms.slice(0, 8).map((arm, k) => ({
      label: arm.name,
      color: PALETTE.arms[k % PALETTE.arms.length]
    }));

    const padLeft = 48;
    const padRight = 16;
    const legendMeta = layoutLegend(ctx, legendItems, padLeft, width - padRight);
    const pad = { top: 14 + legendMeta.rows * 17, right: padRight, bottom: 32, left: padLeft };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;

    const xMin = 0;
    const xMax = primaryResult.horizon;

    const xMap = (x) => pad.left + ((x - xMin) / Math.max(1, xMax - xMin)) * plotW;
    const yMap = (y) => pad.top + plotH - y * plotH;

    const xTicks = niceTicks(xMin, xMax, 6);
    const yTicks = [0, 0.25, 0.5, 0.75, 1];
    drawAxesAndGrid(
      ctx, pad, plotW, plotH, xTicks, yTicks, xMap, yMap,
      (v) => formatCompact(v),
      (v) => (v * 100).toFixed(0) + '%'
    );

    for (let k = 0; k < K; k++) {
      const color = PALETTE.arms[k % PALETTE.arms.length];
      ctx.beginPath();
      tl.forEach((pt, idx) => {
        const px = xMap(pt.t);
        const py = yMap(pt.armShares[k]);
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = color;
      ctx.lineWidth = primaryResult.arms[k].isOptimal ? 2.8 : 2;
      ctx.stroke();
    }

    drawLegend(ctx, legendItems, pad.left, 12, width - pad.right);
  }

  return {
    drawPosteriorChart,
    drawDifferenceChart,
    drawSampleSizeCurve,
    drawSequentialBoundaryChart,
    drawPeekingSimChart,
    drawBanditRegretChart,
    drawBanditAllocationChart
  };
}));
