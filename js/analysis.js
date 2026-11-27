// =====================================================================
// analysis.js — Validación de entrada + pipeline completo de análisis
// (método directo, GC, GCP, errores, condicionamiento).
// Es puro (sin DOM): lo usan la página web, el módulo QA y los tests Node.
// =====================================================================
import {
  asymmetry, leadingMinors, eigSym, solveCholesky, solveLU, norm2, sub, matVec, cond1,
} from "./linalg.js";
import { pcg, makePreconditioner, precondCondition } from "./solvers.js";

export const SYM_TOL = 1e-10;

/**
 * Valida A y b. Nunca lanza excepciones: devuelve { ok, errors, warnings, info }.
 */
export function validateSystem(A, b, { minN = 4 } = {}) {
  const errors = [], warnings = [], info = {};
  if (!Array.isArray(A) || A.length === 0) return { ok: false, errors: ["La matriz A está vacía."], warnings, info };
  const n = A.length;
  info.n = n;
  if (n < minN) errors.push(`El sistema debe tener n ≥ ${minN} ecuaciones (n = ${n}).`);
  if (A.some((row) => !Array.isArray(row) || row.length !== n)) {
    errors.push("A debe ser cuadrada (n × n).");
    return { ok: false, errors, warnings, info };
  }
  if (!Array.isArray(b) || b.length !== n) {
    errors.push(`b debe tener ${n} componentes.`);
    return { ok: false, errors, warnings, info };
  }
  const bad = [];
  A.forEach((row, i) => row.forEach((v, j) => { if (!Number.isFinite(v)) bad.push(`a${i + 1}${j + 1}`); }));
  b.forEach((v, i) => { if (!Number.isFinite(v)) bad.push(`b${i + 1}`); });
  if (bad.length) {
    errors.push(`Valores no numéricos o vacíos en: ${bad.slice(0, 8).join(", ")}${bad.length > 8 ? "…" : ""}.`);
    return { ok: false, errors, warnings, info };
  }
  // Simetría
  info.asym = asymmetry(A);
  info.symmetric = info.asym <= SYM_TOL;
  if (!info.symmetric) {
    const pairs = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++)
      if (Math.abs(A[i][j] - A[j][i]) > SYM_TOL * Math.max(1, Math.abs(A[i][j]))) pairs.push(`a${i + 1}${j + 1} ≠ a${j + 1}${i + 1}`);
    errors.push(`A no es simétrica (A ≠ Aᵀ): ${pairs.slice(0, 4).join("; ")}${pairs.length > 4 ? "…" : ""}. GC/GCP requieren A = Aᵀ.`);
  }
  // Definida positiva: Sylvester + autovalores (sobre la parte simétrica si no lo es)
  info.minors = leadingMinors(A);
  const Asym = info.symmetric ? A : A.map((r, i) => r.map((v, j) => (v + A[j][i]) / 2));
  info.eig = eigSym(Asym).values;
  info.sylvester = info.minors.every((d) => d > 0);
  info.spd = info.eig[0] > 0 && info.sylvester;
  if (info.symmetric && !info.spd) {
    const k = info.minors.findIndex((d) => !(d > 0));
    errors.push(`A no es definida positiva: ${k >= 0 ? `el menor principal Δ${k + 1} = ${fmtE(info.minors[k])} ≤ 0` : ""}${k >= 0 ? " y " : ""}λ_min = ${fmtE(info.eig[0])}. GC/GCP pueden diverger.`);
  }
  if (norm2(b) === 0) warnings.push("b = 0: la solución es trivial x = 0 (el residuo relativo no está definido).");
  return { ok: errors.length === 0, errors, warnings, info };
}

const fmtE = (v) => (Number.isFinite(v) ? v.toExponential(3) : String(v));

/**
 * Pipeline completo. Si la validación falla devuelve { ok:false, validation } sin lanzar.
 */
export function analyze(A, b, { x0 = null, tol = 1e-6, maxIter = 1000, precond = "jacobi", omega = 1.2 } = {}) {
  const validation = validateSystem(A, b);
  if (!validation.ok) return { ok: false, validation };
  const n = A.length;
  try {
    // 1) Solución numérica de referencia: Cholesky (A = LLᵀ) y verificación con LU
    const t0 = performance.now();
    const chol = solveCholesky(A, b);
    const t1 = performance.now();
    const luSol = solveLU(A, b);
    const xref = chol.x;
    const refResidual = norm2(sub(b, matVec(A, xref))) / (norm2(b) || 1);
    const cholVsLU = norm2(sub(chol.x, luSol.x)) / (norm2(chol.x) || 1);

    // 2) GC simple y GCP
    const pre = makePreconditioner(A, precond, { omega });
    const opts = { x0, tol, maxIter };
    const gc = pcg(A, b, { ...opts, pre: makePreconditioner(A, "none") });
    const gcp = pcg(A, b, { ...opts, pre });

    // 3) Errores por componente
    const errors = xref.map((xr, i) => {
      const ea = Math.abs(xr - gcp.x[i]);
      const er = xr === 0 ? null : ea / Math.abs(xr);
      const eaGC = Math.abs(xr - gc.x[i]);
      return { i, xref: xr, xgcp: gcp.x[i], xgc: gc.x[i], ea, er, ep: er === null ? null : er * 100, eaGC };
    });

    // 4) Condicionamiento
    const eig = validation.info.eig;
    const kappaA = eig[n - 1] / eig[0];
    const kappaPre = precondCondition(A, pre);
    return {
      ok: true, validation, n,
      reference: { x: xref, L: chol.L, lu: luSol, residual: refResidual, cholVsLU, timeMs: t1 - t0 },
      gc, gcp, pre: { type: precond, label: pre.label },
      errors,
      maxEa: Math.max(...errors.map((e) => e.ea)),
      cond: { kappaA, kappa1: cond1(A), lmin: eig[0], lmax: eig[n - 1], eig, kappaMA: kappaPre.kappa, eigMA: kappaPre.values },
    };
  } catch (err) {
    return { ok: false, validation: { ...validation, ok: false, errors: [...validation.errors, `Error numérico: ${err.message}`] } };
  }
}

/**
 * Sensibilidad: perturba b con un vector relativo δ y compara
 * ‖Δx‖/‖x‖ con la cota teórica κ(A)·‖Δb‖/‖b‖.
 */
export function sensitivity(A, b, rel = 0.01, seed = 7) {
  let s = seed;
  const rnd = () => ((s = (s * 16807) % 2147483647) / 2147483647) * 2 - 1;
  const x = solveCholesky(A, b).x;
  const db = b.map(() => rnd());
  const k = (rel * norm2(b)) / norm2(db);
  const bp = b.map((v, i) => v + k * db[i]);
  const xp = solveCholesky(A, bp).x;
  const relX = norm2(sub(xp, x)) / norm2(x);
  const eig = eigSym(A).values;
  const kappa = eig[eig.length - 1] / eig[0];
  // peor caso: Δb en la dirección del autovector de λ_min, b en la de λ_max
  return { x, xp, bp, relB: rel, relX, amplification: relX / rel, bound: kappa * rel, kappa };
}
