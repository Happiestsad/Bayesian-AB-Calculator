/**
 * Pure Mathematical Primitives for Bayesian Inference, Sequential Testing, and Bandits.
 * Zero external dependencies. UMD-compatible (browser global + CommonJS).
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.BayesMath = factory();
  }
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const LOG_SQRT_2PI = 0.5 * Math.log(2 * Math.PI);
  const INV_SQRT_2PI = 1 / Math.sqrt(2 * Math.PI);

  // Lanczos approximation coefficients (g = 7, n = 9)
  const LANCZOS_P = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7
  ];

  function logGamma(z) {
    if (z <= 0) {
      if (Number.isInteger(z)) return Infinity;
      return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * z))) - logGamma(1 - z);
    }
    if (z < 0.5) {
      return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
    }
    z -= 1;
    let x = LANCZOS_P[0];
    for (let i = 1; i < LANCZOS_P.length; i++) {
      x += LANCZOS_P[i] / (z + i);
    }
    const t = z + 7.5;
    return LOG_SQRT_2PI + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }

  function logBeta(a, b) {
    return logGamma(a) + logGamma(b) - logGamma(a + b);
  }

  function betaPdf(x, a, b) {
    if (x <= 0 || x >= 1) {
      if (x === 0 && a === 1) return b;
      if (x === 1 && b === 1) return a;
      if ((x === 0 && a < 1) || (x === 1 && b < 1)) return Infinity;
      return 0;
    }
    return Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) - logBeta(a, b));
  }

  // Modified Lentz's method for incomplete beta continued fraction
  function betaContinuedFraction(a, b, x) {
    const MAX_ITER = 300;
    const EPS = 3e-14;
    const FPMIN = 1e-300;

    const qab = a + b;
    const qap = a + 1;
    const qam = a - 1;
    let c = 1;
    let d = 1 - (qab * x) / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;

    for (let m = 1; m <= MAX_ITER; m++) {
      const m2 = 2 * m;
      let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      h *= d * c;

      aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }

  function betaCdf(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    if (a <= 0 || b <= 0) return NaN;

    const bt = Math.exp(
      logGamma(a + b) - logGamma(a) - logGamma(b) +
      a * Math.log(x) + b * Math.log(1 - x)
    );

    if (x < (a + 1) / (a + b + 2)) {
      return (bt * betaContinuedFraction(a, b, x)) / a;
    }
    return 1 - (bt * betaContinuedFraction(b, a, 1 - x)) / b;
  }

  function betaQuantile(p, a, b) {
    if (p <= 0) return 0;
    if (p >= 1) return 1;
    if (a === 1 && b === 1) return p;

    let lo = 0;
    let hi = 1;
    // Good initial guess from mean or normal approximation
    const mean = a / (a + b);
    const sd = Math.sqrt((a * b) / ((a + b) * (a + b) * (a + b + 1)));
    let x = mean;
    if (a > 1 && b > 1 && sd > 0) {
      x = mean + normalQuantile(p) * sd;
      if (x <= 0 || x >= 1) x = mean;
    }

    const TOL = 1e-12;
    for (let i = 0; i < 100; i++) {
      const cdf = betaCdf(x, a, b);
      const err = cdf - p;
      if (Math.abs(err) < TOL) return x;
      if (err < 0) lo = x;
      else hi = x;

      const pdf = betaPdf(x, a, b);
      if (pdf > 1e-14 && Number.isFinite(pdf)) {
        const next = x - err / pdf;
        if (next > lo && next < hi) {
          if (Math.abs(next - x) < TOL) return next;
          x = next;
          continue;
        }
      }
      x = 0.5 * (lo + hi);
      if (hi - lo < TOL) return x;
    }
    return x;
  }

  // High-precision erfc & erf (W. J. Cody 1969 rational Chebyshev approximation, ~1e-15 accuracy)
  function erfc(x) {
    const ax = Math.abs(x);
    let res;
    if (ax <= 0.46875) {
      const a = [3.16112374387056560, 1.13864154151050156e2, 3.77485237685302021e2, 3.20937758913846947e3, 1.85777706184603153e-1];
      const b = [2.36012909523441209e1, 2.44024637934444173e2, 1.28261652607737228e3, 2.84423683343917062e3];
      const ysq = ax * ax;
      const xnum = (((a[4] * ysq + a[0]) * ysq + a[1]) * ysq + a[2]) * ysq + a[3];
      const xden = (((ysq + b[0]) * ysq + b[1]) * ysq + b[2]) * ysq + b[3];
      res = 1 - (ax * xnum) / xden;
    } else if (ax <= 4.0) {
      const c = [5.64188496988670089e-1, 8.88314979438837594, 6.61191906371416295e1, 2.98635138197400131e2, 8.81952221241769090e2, 1.71204761263407058e3, 2.05107837782607147e3, 1.23033935479799725e3, 2.15311535474403846e-8];
      const d = [1.57449261107098347e1, 1.17693950891312499e2, 5.37181101862009858e2, 1.62138957456669019e3, 3.29079923573345963e3, 4.36261909014324716e3, 3.43936767414372164e3, 1.23033935480374942e3];
      let xnum = c[8] * ax;
      let xden = ax;
      for (let i = 0; i < 7; i++) {
        xnum = (xnum + c[i]) * ax;
        xden = (xden + d[i]) * ax;
      }
      res = ((xnum + c[7]) / (xden + d[7])) * Math.exp(-ax * ax);
    } else if (ax < 26.5) {
      const p = [3.05326634961232344e-1, 3.60344899949804439e-1, 1.25781726111229246e-1, 1.60837851487422766e-2, 6.58749161529837803e-4, 1.63153871373020978e-2];
      const q = [2.56852019228982235, 1.87295284992346047, 5.27905102951428412e-1, 6.05183413124413191e-2, 2.33520497626869185e-3];
      const ysq = 1 / (ax * ax);
      let xnum = p[5] * ysq;
      let xden = ysq;
      for (let i = 0; i < 4; i++) {
        xnum = (xnum + p[i]) * ysq;
        xden = (xden + q[i]) * ysq;
      }
      res = (Math.exp(-ax * ax) / ax) * (1 / Math.sqrt(Math.PI) - (ysq * (xnum + p[4])) / (xden + q[4]));
    } else {
      res = 0;
    }
    return x < 0 ? 2 - res : res;
  }

  function erf(x) {
    return 1 - erfc(x);
  }

  function normalPdf(x, mu = 0, sigma = 1) {
    const z = (x - mu) / sigma;
    return (INV_SQRT_2PI / sigma) * Math.exp(-0.5 * z * z);
  }

  function normalCdf(x, mu = 0, sigma = 1) {
    const z = (x - mu) / (sigma * Math.SQRT2);
    return 0.5 * erfc(-z);
  }

  // Acklam's rational approximation for standard normal quantile + Newton polish
  function normalQuantile(p, mu = 0, sigma = 1) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    if (p === 0.5) return mu;

    const a = [
      -3.969683028665376e+01,
       2.209460984245205e+02,
      -2.759285104469687e+02,
       1.383577518672690e+02,
      -3.066479806614716e+01,
       2.506628277459239e+00
    ];
    const b = [
      -5.447609879822406e+01,
       1.615858368580409e+02,
      -1.556989798598866e+02,
       6.680131188771972e+01,
      -1.328068155288572e+01
    ];
    const c = [
      -7.784894002430293e-03,
      -3.223964580411365e-01,
      -2.400758277161838e+00,
      -2.549732539343734e+00,
       4.374664141464968e+00,
       2.938163982698783e+00
    ];
    const d = [
       7.784695709041462e-03,
       3.224671290700398e-01,
       2.445134137142996e+00,
       3.754408661907416e+00
    ];

    const pLow = 0.02425;
    const pHigh = 1 - pLow;
    let z;

    if (p < pLow) {
      const q = Math.sqrt(-2 * Math.log(p));
      z = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
          ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    } else if (p <= pHigh) {
      const q = p - 0.5;
      const r = q * q;
      z = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
          (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    } else {
      const q = Math.sqrt(-2 * Math.log(1 - p));
      z = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
           ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }

    // One Halley/Newton refinement step
    const err = normalCdf(z) - p;
    z -= err / Math.max(normalPdf(z), 1e-300);

    return mu + sigma * z;
  }

  function studentTPdf(x, df, loc = 0, scale = 1) {
    const t = (x - loc) / scale;
    const logCoeff = logGamma(0.5 * (df + 1)) - logGamma(0.5 * df) - 0.5 * Math.log(df * Math.PI) - Math.log(scale);
    return Math.exp(logCoeff - 0.5 * (df + 1) * Math.log(1 + (t * t) / df));
  }

  function studentTCdf(x, df, loc = 0, scale = 1) {
    const t = (x - loc) / scale;
    const xVal = df / (df + t * t);
    const ib = betaCdf(xVal, 0.5 * df, 0.5);
    return t >= 0 ? 1 - 0.5 * ib : 0.5 * ib;
  }

  function studentTQuantile(p, df, loc = 0, scale = 1) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    if (p === 0.5) return loc;
    const sign = p < 0.5 ? -1 : 1;
    const symP = p < 0.5 ? 2 * p : 2 * (1 - p);
    const xVal = betaQuantile(symP, 0.5 * df, 0.5);
    const tMag = Math.sqrt((df * (1 - xVal)) / Math.max(xVal, 1e-300));
    return loc + sign * tMag * scale;
  }

  // Gauss-Legendre nodes and weights on [-1, 1], cached by order n
  const GL_CACHE = new Map();

  function getGaussLegendre(n = 64) {
    if (GL_CACHE.has(n)) return GL_CACHE.get(n);
    const nodes = new Float64Array(n);
    const weights = new Float64Array(n);
    const m = Math.floor((n + 1) / 2);

    for (let i = 0; i < m; i++) {
      let z = Math.cos((Math.PI * (i + 0.75)) / (n + 0.5));
      let pp = 0;
      for (let iter = 0; iter < 50; iter++) {
        let p1 = 1;
        let p2 = 0;
        for (let j = 1; j <= n; j++) {
          const p3 = p2;
          p2 = p1;
          p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j;
        }
        pp = (n * (z * p1 - p2)) / (z * z - 1);
        const z1 = z;
        z = z1 - p1 / pp;
        if (Math.abs(z - z1) < 1e-15) break;
      }
      nodes[i] = -z;
      nodes[n - 1 - i] = z;
      const w = 2 / ((1 - z * z) * pp * pp);
      weights[i] = w;
      weights[n - 1 - i] = w;
    }

    const res = { nodes, weights };
    GL_CACHE.set(n, res);
    return res;
  }

  function integrateGL(fn, a, b, n = 64) {
    if (b <= a) return 0;
    const { nodes, weights } = getGaussLegendre(n);
    const mid = 0.5 * (a + b);
    const half = 0.5 * (b - a);
    let sum = 0;
    for (let i = 0; i < n; i++) {
      sum += weights[i] * fn(mid + half * nodes[i]);
    }
    return half * sum;
  }

  // Deterministic PRNG (Mulberry32)
  function createRng(seed = 42) {
    let state = seed >>> 0;
    return function next() {
      state |= 0;
      state = (state + 0x6D2B79F5) | 0;
      let t = Math.imul(state ^ (state >>> 15), 1 | state);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function sampleNormal(rng) {
    let u1 = rng();
    while (u1 <= 1e-12) u1 = rng();
    const u2 = rng();
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
  }

  // Marsaglia and Tsang's method for Gamma(alpha, 1)
  function sampleGamma(alpha, rng) {
    if (alpha <= 0) return NaN;
    if (alpha < 1) {
      let u = rng();
      while (u <= 1e-12) u = rng();
      return sampleGamma(alpha + 1, rng) * Math.pow(u, 1 / alpha);
    }
    const d = alpha - 1 / 3;
    const c = 1 / Math.sqrt(9 * d);
    while (true) {
      let x = sampleNormal(rng);
      let v = 1 + c * x;
      if (v <= 0) continue;
      v = v * v * v;
      const u = rng();
      if (u < 1 - 0.0331 * x * x * x * x) return d * v;
      if (Math.log(Math.max(u, 1e-15)) < 0.5 * x * x + d * (1 - v + Math.log(v))) {
        return d * v;
      }
    }
  }

  function sampleBeta(a, b, rng) {
    const g1 = sampleGamma(a, rng);
    const g2 = sampleGamma(b, rng);
    const sum = g1 + g2;
    if (sum === 0) return 0.5;
    return g1 / sum;
  }

  return {
    logGamma,
    logBeta,
    betaPdf,
    betaCdf,
    betaQuantile,
    erf,
    normalPdf,
    normalCdf,
    normalQuantile,
    studentTPdf,
    studentTCdf,
    studentTQuantile,
    integrateGL,
    createRng,
    sampleNormal,
    sampleGamma,
    sampleBeta
  };
}));
