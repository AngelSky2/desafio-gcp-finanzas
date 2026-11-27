// =====================================================================
// datasci.js — Aporte de la mención (IA y Ciencia de Datos):
// simulación de series de rendimientos, análisis exploratorio,
// estimación de covarianzas/correlaciones y sensibilidad.
// =====================================================================
import { cholesky, zeros } from "./linalg.js";

/** PRNG reproducible (mulberry32) */
export function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
/** Normal estándar (Box–Muller) */
export function gaussian(rand) {
  let u = 0;
  while (u === 0) u = rand();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rand());
}

/**
 * Genera T rendimientos mensuales r_t ~ N(μ/12, Σ/12) usando la
 * factorización de Cholesky de Σ (r = μ + L z).
 */
export function simulateReturns(mu, Sigma, T = 120, seed = 2026) {
  const n = mu.length, rand = mulberry32(seed);
  const Lm = cholesky(Sigma.map((r) => r.map((v) => v / 12)));
  const data = [];
  for (let t = 0; t < T; t++) {
    const z = Array.from({ length: n }, () => gaussian(rand));
    data.push(mu.map((m, i) => {
      let s = m / 12;
      for (let k = 0; k <= i; k++) s += Lm[i][k] * z[k];
      return s;
    }));
  }
  return data;
}

/** Estadística descriptiva por columna */
export function describe(data) {
  const T = data.length, n = data[0].length;
  return Array.from({ length: n }, (_, j) => {
    const col = data.map((r) => r[j]).sort((a, b) => a - b);
    const mean = col.reduce((s, v) => s + v, 0) / T;
    const sd = Math.sqrt(col.reduce((s, v) => s + (v - mean) ** 2, 0) / (T - 1));
    const q = (p) => col[Math.min(T - 1, Math.floor(p * (T - 1)))];
    return { mean, sd, min: col[0], q1: q(0.25), median: q(0.5), q3: q(0.75), max: col[T - 1], meanAnnual: mean * 12, sdAnnual: sd * Math.sqrt(12) };
  });
}

/** Matriz de covarianza muestral (anualizada ×12) y correlaciones */
export function sampleCovariance(data, annualize = 12) {
  const T = data.length, n = data[0].length;
  const mean = zeros(n);
  data.forEach((r) => r.forEach((v, j) => (mean[j] += v / T)));
  const S = Array.from({ length: n }, () => zeros(n));
  for (const r of data)
    for (let i = 0; i < n; i++)
      for (let j = 0; j < n; j++) S[i][j] += ((r[i] - mean[i]) * (r[j] - mean[j])) / (T - 1);
  const cov = S.map((row) => row.map((v) => v * annualize));
  const corr = cov.map((row, i) => row.map((v, j) => v / Math.sqrt(cov[i][i] * cov[j][j])));
  return { mean: mean.map((m) => m * annualize), cov, corr };
}
