// =====================================================================
// linalg.js — Álgebra lineal básica (sin dependencias externas)
// Matrices como arreglos de arreglos (row-major), vectores como arreglos.
// =====================================================================

export const zeros = (n) => new Array(n).fill(0);
export const zerosM = (n, m = n) => Array.from({ length: n }, () => zeros(m));
export const identity = (n) => zerosM(n).map((row, i) => (row[i] = 1, row));
export const clone = (A) => A.map((r) => r.slice());

export const dot = (u, v) => {
  let s = 0;
  for (let i = 0; i < u.length; i++) s += u[i] * v[i];
  return s;
};
export const norm2 = (v) => Math.sqrt(dot(v, v));
export const add = (u, v) => u.map((x, i) => x + v[i]);
export const sub = (u, v) => u.map((x, i) => x - v[i]);
export const scale = (a, v) => v.map((x) => a * x);
export const axpy = (a, x, y) => y.map((yi, i) => yi + a * x[i]); // a*x + y

export const matVec = (A, x) => A.map((row) => dot(row, x));
export const matMul = (A, B) => {
  const n = A.length, m = B[0].length, k = B.length;
  const C = zerosM(n, m);
  for (let i = 0; i < n; i++)
    for (let j = 0; j < m; j++) {
      let s = 0;
      for (let t = 0; t < k; t++) s += A[i][t] * B[t][j];
      C[i][j] = s;
    }
  return C;
};
export const transpose = (A) => A[0].map((_, j) => A.map((r) => r[j]));

/** Máxima asimetría relativa: max|a_ij - a_ji| / max|a_ij| */
export function asymmetry(A) {
  let maxDiff = 0, maxAbs = 0;
  for (let i = 0; i < A.length; i++)
    for (let j = 0; j < A.length; j++) {
      maxDiff = Math.max(maxDiff, Math.abs(A[i][j] - A[j][i]));
      maxAbs = Math.max(maxAbs, Math.abs(A[i][j]));
    }
  return maxAbs === 0 ? 0 : maxDiff / maxAbs;
}

/** Determinante por eliminación gaussiana con pivoteo parcial */
export function det(A) {
  const M = clone(A), n = M.length;
  let d = 1;
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(M[i][k]) > Math.abs(M[p][k])) p = i;
    if (M[p][k] === 0) return 0;
    if (p !== k) { [M[p], M[k]] = [M[k], M[p]]; d = -d; }
    d *= M[k][k];
    for (let i = k + 1; i < n; i++) {
      const f = M[i][k] / M[k][k];
      for (let j = k; j < n; j++) M[i][j] -= f * M[k][j];
    }
  }
  return d;
}

/** Menores principales líderes Δ1..Δn (Criterio de Sylvester) */
export const leadingMinors = (A) =>
  A.map((_, k) => det(A.slice(0, k + 1).map((r) => r.slice(0, k + 1))));

// ---------------------------------------------------------------------
// Métodos directos
// ---------------------------------------------------------------------

/** Factorización de Cholesky A = L Lᵀ. Lanza error si A no es SPD. */
export function cholesky(A) {
  const n = A.length, L = zerosM(n);
  for (let j = 0; j < n; j++) {
    let s = A[j][j];
    for (let k = 0; k < j; k++) s -= L[j][k] * L[j][k];
    if (!(s > 0)) throw new Error(`Cholesky falla en el pivote ${j + 1} (valor ${s.toExponential(3)} ≤ 0): A no es definida positiva.`);
    L[j][j] = Math.sqrt(s);
    for (let i = j + 1; i < n; i++) {
      let t = A[i][j];
      for (let k = 0; k < j; k++) t -= L[i][k] * L[j][k];
      L[i][j] = t / L[j][j];
    }
  }
  return L;
}

/** Sustitución hacia adelante L y = b (L triangular inferior) */
export function forwardSub(L, b) {
  const n = b.length, y = zeros(n);
  for (let i = 0; i < n; i++) {
    let s = b[i];
    for (let k = 0; k < i; k++) s -= L[i][k] * y[k];
    y[i] = s / L[i][i];
  }
  return y;
}
/** Sustitución hacia atrás Lᵀ x = y usando L (inferior) */
export function backSubT(L, y) {
  const n = y.length, x = zeros(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = y[i];
    for (let k = i + 1; k < n; k++) s -= L[k][i] * x[k];
    x[i] = s / L[i][i];
  }
  return x;
}
/** Sustitución hacia atrás U x = y (U triangular superior) */
export function backSub(U, y) {
  const n = y.length, x = zeros(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = y[i];
    for (let k = i + 1; k < n; k++) s -= U[i][k] * x[k];
    x[i] = s / U[i][i];
  }
  return x;
}

export function solveCholesky(A, b) {
  const L = cholesky(A);
  return { x: backSubT(L, forwardSub(L, b)), L };
}

/** Factorización LU con pivoteo parcial PA = LU */
export function lu(A) {
  const n = A.length, U = clone(A), L = identity(n);
  const perm = [...Array(n).keys()];
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(U[i][k]) > Math.abs(U[p][k])) p = i;
    if (Math.abs(U[p][k]) < 1e-300) throw new Error("Matriz singular (LU).");
    if (p !== k) {
      [U[p], U[k]] = [U[k], U[p]];
      [perm[p], perm[k]] = [perm[k], perm[p]];
      for (let j = 0; j < k; j++) [L[p][j], L[k][j]] = [L[k][j], L[p][j]];
    }
    for (let i = k + 1; i < n; i++) {
      L[i][k] = U[i][k] / U[k][k];
      for (let j = k; j < n; j++) U[i][j] -= L[i][k] * U[k][j];
      U[i][k] = 0;
    }
  }
  return { L, U, perm };
}
export function solveLU(A, b) {
  const { L, U, perm } = lu(A);
  const pb = perm.map((i) => b[i]);
  return { x: backSub(U, forwardSub(L, pb)), L, U, perm };
}

export function inverse(A) {
  const n = A.length, { L, U, perm } = lu(A);
  const cols = [];
  for (let j = 0; j < n; j++) {
    const e = zeros(n); e[j] = 1;
    cols.push(backSub(U, forwardSub(L, perm.map((i) => e[i]))));
  }
  return transpose(cols);
}

// ---------------------------------------------------------------------
// Autovalores de matrices simétricas: método de Jacobi cíclico
// ---------------------------------------------------------------------
export function eigSym(Ain, { tol = 1e-14, maxSweeps = 100 } = {}) {
  const n = Ain.length, A = clone(Ain), V = identity(n);
  for (let sweep = 0; sweep < maxSweeps; sweep++) {
    let off = 0, total = 0;
    for (let i = 0; i < n; i++)
      for (let j = 0; j < n; j++) {
        total += A[i][j] ** 2;
        if (i !== j) off += A[i][j] ** 2;
      }
    if (off <= tol * tol * total) break;
    for (let p = 0; p < n - 1; p++)
      for (let q = p + 1; q < n; q++) {
        if (A[p][q] === 0) continue;
        const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) {
          const akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - s * akq;
          A[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - s * aqk;
          A[q][k] = s * apk + c * aqk;
        }
        for (let k = 0; k < n; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - s * vkq;
          V[k][q] = s * vkp + c * vkq;
        }
      }
  }
  const values = A.map((r, i) => r[i]);
  const order = [...values.keys()].sort((a, b) => values[a] - values[b]);
  return { values: order.map((i) => values[i]), vectors: order.map((i) => V.map((r) => r[i])) };
}

/** κ₂(A) = λmax/λmin para A simétrica definida positiva */
export function cond2SPD(A) {
  const { values } = eigSym(A);
  const lmin = values[0], lmax = values[values.length - 1];
  return { kappa: lmax / lmin, lmin, lmax, values };
}

/** Norma 1 inducida (máx. suma de columnas) */
export const norm1 = (A) => Math.max(...A[0].map((_, j) => A.reduce((s, r) => s + Math.abs(r[j]), 0)));
/** κ₁(A) = ‖A‖₁ ‖A⁻¹‖₁ */
export const cond1 = (A) => norm1(A) * norm1(inverse(A));
