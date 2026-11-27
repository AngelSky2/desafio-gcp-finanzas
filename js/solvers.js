// =====================================================================
// solvers.js — Gradientes Conjugados (GC) y Gradientes Conjugados
// Precondicionado (GCP) según Suñagua (2020), más precondicionadores.
// =====================================================================
import {
  zeros, zerosM, dot, norm2, matVec, sub, cholesky, forwardSub, backSubT,
  eigSym, matMul, transpose, inverse,
} from "./linalg.js";

// ---------------------------------------------------------------------
// Precondicionadores. Cada uno expone:
//   apply(r) -> z  (resuelve M z = r)
//   matrix()       (M explícita, para calcular κ(M⁻¹A))
// ---------------------------------------------------------------------

export const PRECONDITIONERS = {
  none: "Ninguno (M = I)",
  jacobi: "Jacobi (diagonal)",
  ssor: "SSOR (ω)",
  ic0: "Cholesky Incompleto IC(0)",
};

export function makePreconditioner(A, type = "jacobi", { omega = 1.2 } = {}) {
  const n = A.length;
  if (type === "none") {
    return { type, label: PRECONDITIONERS.none, apply: (r) => r.slice(), matrix: () => zerosM(n).map((r, i) => (r[i] = 1, r)) };
  }
  if (type === "jacobi") {
    const d = A.map((r, i) => r[i]);
    if (d.some((v) => !(v > 0))) throw new Error("Jacobi requiere diagonal positiva.");
    return {
      type, label: PRECONDITIONERS.jacobi,
      apply: (r) => r.map((ri, i) => ri / d[i]),
      matrix: () => zerosM(n).map((row, i) => (row[i] = d[i], row)),
    };
  }
  if (type === "ssor") {
    if (!(omega > 0 && omega < 2)) throw new Error("SSOR requiere 0 < ω < 2.");
    // K = D/ω + L (triangular inferior);  M = ω/(2-ω) · K (D/ω)⁻¹ Kᵀ
    const K = zerosM(n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < i; j++) K[i][j] = A[i][j];
      K[i][i] = A[i][i] / omega;
    }
    const f = (2 - omega) / omega;
    return {
      type, label: `SSOR (ω = ${omega})`,
      apply: (r) => {
        const y = forwardSub(K, r);                     // K y = r
        const w = y.map((yi, i) => yi * K[i][i]);       // (D/ω) y
        return backSubT(K, w).map((v) => v * f);        // Kᵀ z = w
      },
      matrix: () => {
        const Dinv = zerosM(n).map((row, i) => (row[i] = 1 / K[i][i], row));
        return matMul(matMul(K, Dinv), transpose(K)).map((row) => row.map((v) => v / f));
      },
    };
  }
  if (type === "ic0") {
    // IC(0): Cholesky restringido al patrón de no ceros de A (sin relleno).
    const L = zerosM(n);
    for (let j = 0; j < n; j++) {
      let s = A[j][j];
      for (let k = 0; k < j; k++) s -= L[j][k] ** 2;
      if (!(s > 0)) throw new Error("IC(0) se interrumpe (pivote no positivo).");
      L[j][j] = Math.sqrt(s);
      for (let i = j + 1; i < n; i++) {
        if (A[i][j] === 0) continue; // posición fuera del patrón → se descarta
        let t = A[i][j];
        for (let k = 0; k < j; k++) t -= L[i][k] * L[j][k];
        L[i][j] = t / L[j][j];
      }
    }
    return {
      type, label: PRECONDITIONERS.ic0,
      apply: (r) => backSubT(L, forwardSub(L, r)),
      matrix: () => matMul(L, transpose(L)),
    };
  }
  throw new Error(`Precondicionador desconocido: ${type}`);
}

/**
 * κ₂(M⁻¹A). Como M = C Cᵀ es SPD, M⁻¹A es semejante a C⁻¹ A C⁻ᵀ (simétrica),
 * así que κ = λmax/λmin de esa matriz.
 */
export function precondCondition(A, pre) {
  const M = pre.matrix();
  const C = cholesky(M);
  const Ci = inverse(C);
  const S = matMul(matMul(Ci, A), transpose(Ci));
  // simetrizar para eliminar ruido de redondeo
  const n = S.length;
  for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) S[i][j] = S[j][i] = (S[i][j] + S[j][i]) / 2;
  const { values } = eigSym(S);
  return { kappa: values[n - 1] / values[0], values };
}

// ---------------------------------------------------------------------
// Algoritmo GCP (Suñagua, 2020)
//   r0 = b − A x0 ;  M z0 = r0 ;  p0 = z0
//   para k = 0,1,…
//     αk   = (rkᵀ zk) / (pkᵀ A pk)
//     xk+1 = xk + αk pk
//     rk+1 = rk − αk A pk
//     si ‖rk+1‖₂/‖b‖₂ < tol → parar
//     M zk+1 = rk+1
//     βk   = (rk+1ᵀ zk+1) / (rkᵀ zk)
//     pk+1 = zk+1 + βk pk
// GC simple = GCP con M = I.
// ---------------------------------------------------------------------
export function pcg(A, b, { x0 = null, tol = 1e-6, maxIter = 1000, pre = null } = {}) {
  const n = b.length;
  const P = pre || makePreconditioner(A, "none");
  let x = x0 ? x0.slice() : zeros(n);
  const bnorm = norm2(b);
  const t0 = (typeof performance !== "undefined" ? performance : Date).now();
  let r = sub(b, matVec(A, x));
  const history = [];   // ‖rk‖/‖b‖ por iteración
  const log = [];       // detalle por iteración
  if (bnorm === 0) {
    return { x: zeros(n), iterations: 0, converged: true, relres: 0, history: [0], log, note: "b = 0 ⇒ x = 0", timeMs: 0, precond: P.label };
  }
  let rel = norm2(r) / bnorm;
  history.push(rel);
  if (rel < tol) {
    return { x, iterations: 0, converged: true, relres: rel, history, log, timeMs: 0, precond: P.label };
  }
  let z = P.apply(r);
  let p = z.slice();
  let rz = dot(r, z);
  let k = 0, converged = false;
  while (k < maxIter) {
    const Ap = matVec(A, p);
    const pAp = dot(p, Ap);
    if (!(pAp > 0)) { // A no es definida positiva en la dirección p
      log.push({ k, error: "pᵀAp ≤ 0" });
      break;
    }
    const alpha = rz / pAp;
    for (let i = 0; i < n; i++) { x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; }
    k++;
    rel = norm2(r) / bnorm;
    history.push(rel);
    if (rel < tol) { log.push({ k, alpha, beta: null, rel }); converged = true; break; }
    z = P.apply(r);
    const rzNew = dot(r, z);
    const beta = rzNew / rz;
    for (let i = 0; i < n; i++) p[i] = z[i] + beta * p[i];
    rz = rzNew;
    log.push({ k, alpha, beta, rel });
  }
  const t1 = (typeof performance !== "undefined" ? performance : Date).now();
  // residuo verdadero (no recursivo) para el reporte final
  const trueRel = norm2(sub(b, matVec(A, x))) / bnorm;
  return { x, iterations: k, converged, relres: trueRel, recursiveRelres: rel, history, log, timeMs: t1 - t0, precond: P.label };
}

export const cg = (A, b, opts = {}) => pcg(A, b, { ...opts, pre: makePreconditioner(A, "none") });
