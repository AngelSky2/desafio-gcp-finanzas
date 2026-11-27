// =====================================================================
// scenarios.js — Modelo de cartera media-varianza (Markowitz / Merton)
//
//   max_x  (μ − r_f·1)ᵀ x − (γ/2) xᵀ Σ x
//   ⇒ condición de primer orden:  γ Σ x = μ − r_f·1
//   ⇒ sistema lineal  A x = b  con  A = γ Σ  (simétrica, definida positiva)
//                                   b = μ − r_f·1 (primas de riesgo)
//
// x_i = fracción del capital invertida en el activo i. Lo que no se
// invierte (1 − Σx_i) queda en el activo libre de riesgo (DPF a 1 año).
// =====================================================================

export const ASSETS = [
  { key: "x1", name: "Bonos del TGN", short: "TGN", desc: "Bonos soberanos en bolivianos emitidos por el Tesoro General de la Nación." },
  { key: "x2", name: "Bonos corporativos", short: "Corp.", desc: "Bonos de empresas inscritas en la Bolsa Boliviana de Valores (BBV)." },
  { key: "x3", name: "Acciones", short: "Acc.", desc: "Acciones de empresas cotizadas (banca, industria, servicios)." },
  { key: "x4", name: "Fondo inmobiliario", short: "F.Inm.", desc: "Cuotas de un Fondo de Inversión Cerrado con activos inmobiliarios." },
  { key: "x5", name: "Oro / ETF internacional", short: "Oro", desc: "Cobertura internacional: oro o un ETF diversificado en USD." },
];

const R_IDEAL = [
  [1.00, 0.25, 0.10, 0.15, 0.05],
  [0.25, 1.00, 0.20, 0.20, 0.05],
  [0.10, 0.20, 1.00, 0.30, 0.10],
  [0.15, 0.20, 0.30, 1.00, 0.10],
  [0.05, 0.05, 0.10, 0.10, 1.00],
];
const R_STRESS = [
  [1.00, 0.45, 0.35, 0.40, 0.15],
  [0.45, 1.00, 0.50, 0.50, 0.20],
  [0.35, 0.50, 1.00, 0.60, 0.25],
  [0.40, 0.50, 0.60, 1.00, 0.25],
  [0.15, 0.20, 0.25, 0.25, 1.00],
];
const R_ILL = [
  [1.00, 0.30, 0.10, 0.15, 0.05],
  [0.30, 1.00, 0.20, 0.20, 0.05],
  [0.10, 0.20, 1.000, 0.998, 0.10],
  [0.15, 0.20, 0.998, 1.000, 0.10],
  [0.05, 0.05, 0.10, 0.10, 1.00],
];

export const SCENARIOS = {
  ideal: {
    id: "ideal",
    title: "Escenario 1 · Ideal",
    color: "var(--c-ideal)",
    gamma: 15, rf: 0.035,
    sigma: [0.06, 0.08, 0.12, 0.10, 0.11],
    mu: [0.055, 0.070, 0.100, 0.085, 0.075],
    R: R_IDEAL,
    precond: "jacobi",
    summary: "Mercado estable: volatilidades moderadas y comparables (6 %–12 %), correlaciones bajas (0,05–0,30) y primas de riesgo positivas.",
    justification: [
      "Volatilidades anuales del mismo orden de magnitud ⇒ la diagonal de A está bien escalada.",
      "Correlaciones bajas ⇒ A es casi diagonal dominante ⇒ κ(A) pequeño.",
      "Tasa libre de riesgo r_f = 3,5 % (rango típico de DPF a 1 año en bolivianos).",
      "Aversión al riesgo γ = 15, calibrada para que el inversionista coloque ≈ 95 % del capital en activos riesgosos.",
    ],
    financial: "Cartera diversificada casi equiponderada (≈ 17–21 % por activo) con ≈ 3–4 % en DPF. Sin apalancamiento ni posiciones cortas: decisión robusta.",
  },
  stress: {
    id: "stress",
    title: "Escenario 2 · Bajo estrés",
    color: "var(--c-stress)",
    gamma: 15, rf: 0.055,
    sigma: [0.09, 0.13, 0.22, 0.17, 0.16],
    mu: [0.065, 0.075, 0.085, 0.080, 0.095],
    R: R_STRESS,
    precond: "jacobi",
    summary: "Choque inflacionario y de tasas: la tasa libre de riesgo sube a 5,5 %, las volatilidades aumentan ≈ 50–80 % y las correlaciones suben (contagio).",
    justification: [
      "Inflación ⇒ el BCB y la banca suben tasas: r_f pasa de 3,5 % a 5,5 % ⇒ las primas de riesgo b_i = μ_i − r_f se reducen.",
      "Incertidumbre ⇒ volatilidades σ_i se multiplican por 1,5–1,8 ⇒ los elementos de A crecen.",
      "Contagio financiero ⇒ correlaciones suben a 0,15–0,60 (en crisis los activos se mueven juntos).",
      "El oro actúa como refugio: su prima de riesgo sube (μ₅ = 9,5 %).",
    ],
    financial: "El inversionista se refugia: solo ≈ 17 % queda en activos riesgosos (principalmente oro) y ≈ 83 % pasa al DPF. El punto de equilibrio se desplaza fuertemente, pero κ(A) solo crece moderadamente.",
  },
  ill: {
    id: "ill",
    title: "Escenario 3 · Mal condicionado",
    color: "var(--c-ill)",
    gamma: 15, rf: 0.035,
    sigma: [0.002, 0.08, 0.30, 0.29, 0.11],
    mu: [0.0355, 0.070, 0.100, 0.098, 0.075],
    R: R_ILL,
    precond: "jacobi",
    summary: "Mal escalamiento + alta interdependencia: el TGN pasa a emitir letras casi sin riesgo (σ₁ = 0,2 %), mientras acciones y fondo inmobiliario (σ ≈ 30 %) pertenecen al mismo grupo económico (ρ₃₄ = 0,998).",
    justification: [
      "Mal escalamiento: σ₁ = 0,002 frente a σ₃ = 0,30 ⇒ la diagonal de A varía en un factor ≈ 22 500.",
      "Interdependencia: ρ₃₄ = 0,998 ⇒ las filas 3 y 4 de A son casi colineales ⇒ λ_min ≈ 0.",
      "Ambos efectos combinados producen κ(A) ≈ 1,6 × 10⁵ ≫ 1.",
      "Jacobi corrige el mal escalamiento (κ cae ≈ 45 veces); SSOR ataca además el acoplamiento fuera de la diagonal.",
    ],
    financial: "La solución pide apalancarse 11 veces en letras del TGN y tomar posiciones opuestas (+0,90 / −0,91) en dos activos casi idénticos: una ‘cuasi-arbitraje’ muy sensible a los datos. Cambiar μ₁ en solo 0,03 puntos porcentuales invierte el signo de x₁: la cartera no es confiable aunque el método numérico converja.",
  },
};

/** Σ_ij = ρ_ij σ_i σ_j  →  A = γ Σ ;  b = μ − r_f */
export function buildSystem(sc) {
  const { sigma, R, gamma, mu, rf } = sc;
  const round = (v) => +v.toPrecision(8);
  const A = sigma.map((si, i) => sigma.map((sj, j) => round(gamma * R[i][j] * si * sj)));
  const b = mu.map((m) => round(m - rf));
  return { A, b };
}

export const covariance = (sc) => sc.sigma.map((si, i) => sc.sigma.map((sj, j) => sc.R[i][j] * si * sj));
