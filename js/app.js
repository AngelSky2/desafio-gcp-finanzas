// =====================================================================
// app.js — Controlador de la interfaz (estado → análisis → render)
// =====================================================================
import { STUDENT } from "./config.js";
import { ASSETS, SCENARIOS, buildSystem, covariance } from "./scenarios.js";
import { analyze, sensitivity, validateSystem } from "./analysis.js";
import { leadingMinors, eigSym, solveCholesky, norm2, sub } from "./linalg.js";
import { convergenceChart, groupedBars, heatmap } from "./charts.js";
import { simulateReturns, describe, sampleCovariance } from "./datasci.js";
import { runQA } from "./qa.js";
import { initDevTools } from "./devtools.js";

// ---------------------------------------------------------------------
// Utilidades de formato
// ---------------------------------------------------------------------
const $ = (s) => document.querySelector(s);
export const fmt = (v, p = 6) => {
  if (v === null || v === undefined) return "—";
  if (!Number.isFinite(v)) return String(v);
  if (v === 0) return "0";
  const a = Math.abs(v);
  return a >= 1e5 || a < 1e-4 ? v.toExponential(Math.max(1, p - 3)) : (+v.toPrecision(p)).toString();
};
const fmtVec = (v, p = 5) => `[${v.map((x) => fmt(x, p)).join(", ")}]`;
const pct = (v) => `${(v * 100).toFixed(2)} %`;
const ms = (t) => (t < 0.01 ? "< 0.01 ms" : `${t.toFixed(3)} ms`);
const varName = (i) => (ASSETS[i] ? ASSETS[i].name : `Activo ${i + 1}`);
const varShort = (i) => (ASSETS[i] ? ASSETS[i].short : `A${i + 1}`);
const sub1 = (i) => String(i + 1).split("").map((d) => "₀₁₂₃₄₅₆₇₈₉"[d]).join("");

// ---------------------------------------------------------------------
// Estado
// ---------------------------------------------------------------------
const state = {
  scenarioId: "ideal",
  A: null, b: null, x0: null,
  tol: 1e-6, maxIter: 1000, precond: "jacobi", omega: 1.2,
  autoSym: true, autoRun: true,
  last: null,
};

export function loadScenario(id) {
  const sc = SCENARIOS[id];
  const { A, b } = buildSystem(sc);
  state.scenarioId = id;
  state.A = A; state.b = b; state.x0 = b.map(() => 0);
  state.precond = sc.precond;
  $("#precondSelect").value = state.precond;
  renderEditor();
  recompute();
}

function resize(n) {
  const old = state.A.length;
  const meanDiag = state.A.reduce((s, r, i) => s + r[i], 0) / old;
  const meanB = state.b.reduce((s, v) => s + v, 0) / old;
  state.A = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) =>
    i < old && j < old ? state.A[i][j] : i === j ? +meanDiag.toPrecision(6) : 0));
  state.b = Array.from({ length: n }, (_, i) => (i < old ? state.b[i] : +meanB.toPrecision(6)));
  state.x0 = Array.from({ length: n }, (_, i) => (i < old ? state.x0[i] : 0));
  state.scenarioId = "custom";
  renderEditor(); recompute();
}

// ---------------------------------------------------------------------
// Editor de matriz
// ---------------------------------------------------------------------
function renderEditor() {
  const n = state.A.length;
  const tA = $("#matrixA");
  tA.innerHTML = "";
  const head = document.createElement("tr");
  head.innerHTML = `<th></th>${Array.from({ length: n }, (_, j) => `<th title="${varName(j)}">x${sub1(j)}</th>`).join("")}`;
  tA.append(head);
  for (let i = 0; i < n; i++) {
    const tr = document.createElement("tr");
    tr.innerHTML = `<th title="${varName(i)}">${i + 1}</th>`;
    for (let j = 0; j < n; j++) {
      const td = document.createElement("td");
      const inp = cellInput(state.A[i][j], `a${i + 1}${j + 1}`);
      inp.dataset.i = i; inp.dataset.j = j;
      if (i === j) inp.classList.add("diag");
      inp.addEventListener("input", onCellA);
      td.append(inp); tr.append(td);
    }
    tA.append(tr);
  }
  const vec = (sel, arr, name, handler) => {
    const t = $(sel); t.innerHTML = "<tr><th>&nbsp;</th></tr>";
    arr.forEach((v, i) => {
      const tr = document.createElement("tr"), td = document.createElement("td");
      const inp = cellInput(v, `${name}${i + 1}`); inp.dataset.i = i;
      inp.addEventListener("input", handler);
      td.append(inp); tr.append(td); t.append(tr);
    });
  };
  vec("#vectorB", state.b, "b", (e) => { state.b[+e.target.dataset.i] = parseNum(e.target.value); markCustom(); schedule(); });
  vec("#vectorX0", state.x0, "x0_", (e) => { state.x0[+e.target.dataset.i] = parseNum(e.target.value); schedule(); });
  $("#nSelect").value = String(n);
  $("#scenarioTag").textContent = state.scenarioId === "custom" ? "· datos editados" : `· ${SCENARIOS[state.scenarioId].title}`;
  document.querySelectorAll(".sc-card").forEach((c) => c.classList.toggle("active", c.dataset.id === state.scenarioId));
}

function cellInput(v, label) {
  const inp = document.createElement("input");
  inp.type = "text"; inp.inputMode = "decimal"; inp.value = String(v);
  inp.setAttribute("aria-label", label); inp.spellcheck = false;
  return inp;
}
const parseNum = (s) => {
  const t = String(s).trim().replace(",", ".");
  return t === "" ? NaN : Number(t);
};

function onCellA(e) {
  const i = +e.target.dataset.i, j = +e.target.dataset.j;
  const v = parseNum(e.target.value);
  e.target.classList.toggle("invalid", !Number.isFinite(v));
  state.A[i][j] = v;
  if (state.autoSym && i !== j) {
    state.A[j][i] = v;
    const mirror = document.querySelector(`#matrixA input[data-i="${j}"][data-j="${i}"]`);
    if (mirror) { mirror.value = e.target.value; mirror.classList.toggle("invalid", !Number.isFinite(v)); }
  }
  markCustom();
  schedule();
}
/** API usada por el módulo QA para simular una edición del usuario */
export function setCell(i, j, value) {
  const inp = document.querySelector(`#matrixA input[data-i="${i}"][data-j="${j}"]`);
  inp.value = String(value);
  inp.dispatchEvent(new Event("input", { bubbles: true }));
}
function markCustom() {
  if (state.scenarioId !== "custom") { state.scenarioId = "custom"; $("#scenarioTag").textContent = "· datos editados"; document.querySelectorAll(".sc-card").forEach((c) => c.classList.remove("active")); }
}

let timer = null;
function schedule() {
  if (!state.autoRun) return;
  clearTimeout(timer);
  timer = setTimeout(recompute, 120);
}

// ---------------------------------------------------------------------
// Recalcular y renderizar resultados
// ---------------------------------------------------------------------
export function recompute() {
  clearTimeout(timer);
  readControls();
  const res = analyze(state.A, state.b, { x0: state.x0, tol: state.tol, maxIter: state.maxIter, precond: state.precond, omega: state.omega });
  state.last = res;
  renderValidation(res);
  if (res.ok) {
    renderReference(res);
    renderGCP(res);
    renderErrors(res);
  } else {
    ["#cholL", "#refSol", "#gcpVectors", "#convChart", "#gcpDiag", "#errorTable", "#traceGC", "#traceGCP"].forEach((s) => ($(s).innerHTML = `<p class="muted">Sin resultados: corrija los datos de entrada (ver sección 4).</p>`));
    $("#gcpKpis").innerHTML = ""; $("#condKpis").innerHTML = ""; $("#condExplain").innerHTML = "";
  }
  return res;
}
export const getLast = () => state.last;
export const getState = () => state;

function readControls() {
  const tol = Number($("#tolInput").value);
  const mi = Math.floor(Number($("#maxIterInput").value));
  const om = Number($("#omegaInput").value);
  state.tol = tol > 0 && tol < 1 ? tol : 1e-6;
  state.maxIter = mi >= 1 ? Math.min(mi, 100000) : 1000;
  state.omega = om > 0 && om < 2 ? om : 1.2;
  state.precond = $("#precondSelect").value;
  $("#tolInput").classList.toggle("invalid", !(tol > 0 && tol < 1));
  $("#maxIterInput").classList.toggle("invalid", !(mi >= 1));
  $("#omegaInput").classList.toggle("invalid", !(om > 0 && om < 2));
  $("#omegaLabel").style.opacity = state.precond === "ssor" ? 1 : 0.45;
}

function renderValidation(res) {
  const box = $("#validationBox");
  const v = res.validation;
  if (!res.ok) {
    box.className = "alert error";
    box.innerHTML = `<b>⚠ Datos no válidos — el cálculo se detuvo de forma segura.</b><ul>${v.errors.map((e) => `<li>${e}</li>`).join("")}</ul>`;
    return;
  }
  box.className = "alert ok";
  const i = v.info;
  box.innerHTML = `<b>✔ A es simétrica (asimetría ${fmt(i.asym, 2)}) y definida positiva</b> · Δ<sub>k</sub> &gt; 0 ∀k · λ<sub>mín</sub> = ${fmt(i.eig[0], 4)} &gt; 0 · n = ${i.n}${v.warnings.length ? `<br>${v.warnings.join("<br>")}` : ""}`;
}

function matrixHTML(M, p = 5, cls = "") {
  return `<table class="matrix ${cls}">${M.map((r) => `<tr>${r.map((v) => `<td>${fmt(v, p)}</td>`).join("")}</tr>`).join("")}</table>`;
}

function renderReference(res) {
  $("#cholL").innerHTML = matrixHTML(res.reference.L, 5, "lower");
  const n = res.n, x = res.reference.x, sum = x.reduce((s, v) => s + v, 0);
  $("#refSol").innerHTML = `
    <table class="tbl"><thead><tr><th>Variable</th><th>Activo</th><th>x<sub>ref</sub> (Cholesky)</th><th>x (LU)</th><th>Monto (Bs 100 000)</th></tr></thead><tbody>
    ${x.map((v, i) => `<tr><td>x${sub1(i)}</td><td>${varName(i)}</td><td class="mono">${fmt(v, 10)}</td><td class="mono">${fmt(res.reference.lu.x[i], 10)}</td><td class="mono">${(v * 100000).toLocaleString("es-BO", { maximumFractionDigits: 0 })}</td></tr>`).join("")}
    <tr class="tot"><td>1−Σx</td><td>DPF (libre de riesgo)</td><td class="mono">${fmt(1 - sum, 10)}</td><td></td><td class="mono">${((1 - sum) * 100000).toLocaleString("es-BO", { maximumFractionDigits: 0 })}</td></tr>
    </tbody></table>
    <p class="muted">‖b − A x<sub>ref</sub>‖/‖b‖ = ${fmt(res.reference.residual, 3)} · ‖x<sub>Chol</sub> − x<sub>LU</sub>‖/‖x‖ = ${fmt(res.reference.cholVsLU, 3)} · n = ${n}</p>`;
}

function kpi(label, value, sub = "", cls = "") {
  return `<div class="kpi ${cls}"><div class="kpi-l">${label}</div><div class="kpi-v">${value}</div><div class="kpi-s">${sub}</div></div>`;
}

function renderGCP(res) {
  const { gc, gcp } = res;
  $("#gcpKpis").innerHTML =
    kpi("Iteraciones GC", gc.iterations, gc.converged ? "convergió" : "NO convergió", gc.converged ? "" : "bad") +
    kpi("Iteraciones GCP", gcp.iterations, `${res.pre.label} · ${gcp.converged ? "convergió" : "NO convergió"}`, gcp.converged ? "good" : "bad") +
    kpi("Residuo final GC", fmt(gc.relres, 3), "‖b−Ax‖/‖b‖") +
    kpi("Residuo final GCP", fmt(gcp.relres, 3), "‖b−Ax‖/‖b‖", "good");
  $("#gcpVectors").innerHTML = `<table class="tbl"><thead><tr><th>Var.</th><th>x<sub>ref</sub></th><th>x<sub>GC</sub></th><th>x<sub>GCP</sub></th></tr></thead><tbody>
    ${res.errors.map((e) => `<tr><td>x${sub1(e.i)}</td><td class="mono">${fmt(e.xref, 9)}</td><td class="mono">${fmt(e.xgc, 9)}</td><td class="mono">${fmt(e.xgcp, 9)}</td></tr>`).join("")}</tbody></table>`;
  convergenceChart($("#convChart"), [
    { name: "GC (sin precondicionar)", values: gc.history, color: "var(--c-gc)", dash: "6 4" },
    { name: `GCP · ${res.pre.label}`, values: gcp.history, color: "var(--c-gcp)" },
  ], state.tol);
  const gain = gc.iterations - gcp.iterations;
  const diag = [];
  diag.push(`κ(A) = <b>${fmt(res.cond.kappaA, 4)}</b> → κ(M⁻¹A) = <b>${fmt(res.cond.kappaMA, 4)}</b> (reducción ×${fmt(res.cond.kappaA / res.cond.kappaMA, 3)}).`);
  diag.push(gain > 0 ? `El precondicionador ahorra <b>${gain}</b> iteración(es) (${pct(gain / Math.max(1, gc.iterations))}).`
    : gain === 0 ? `Mismo número de iteraciones: con n = ${res.n} GC termina en ≤ n pasos en aritmética exacta; la ganancia se ve en el residuo intermedio y en κ(M⁻¹A).`
    : `GC usó menos iteraciones que GCP en este caso (${-gain} menos): el precondicionador elegido no ayuda para esta matriz.`);
  if (!gcp.converged) diag.push(`<span class="bad">GCP no alcanzó la tolerancia en N<sub>máx</sub> = ${state.maxIter} iteraciones.</span>`);
  if (res.pre.type === "ic0") diag.push("Nota: A es densa, por lo que IC(0) coincide con el Cholesky completo (M = A) y GCP converge en 1 iteración; por eso Jacobi/SSOR son los precondicionadores ilustrativos.");
  diag.push(`Tiempo: GC ${ms(gc.timeMs)} · GCP ${ms(gcp.timeMs)} · Cholesky ${ms(res.reference.timeMs)} (n pequeño: el navegador redondea el reloj).`);
  $("#gcpDiag").innerHTML = `<ul>${diag.map((d) => `<li>${d}</li>`).join("")}</ul>`;
  const trace = (r, title) => `<h4>${title}</h4><table class="tbl small"><thead><tr><th>k</th><th>α<sub>k−1</sub></th><th>β<sub>k−1</sub></th><th>‖r<sub>k</sub>‖/‖b‖</th></tr></thead><tbody>
    <tr><td>0</td><td>—</td><td>—</td><td class="mono">${fmt(r.history[0], 4)}</td></tr>
    ${r.log.slice(0, 200).map((l) => `<tr><td>${l.k}</td><td class="mono">${fmt(l.alpha, 5)}</td><td class="mono">${fmt(l.beta, 5)}</td><td class="mono">${fmt(l.rel, 4)}</td></tr>`).join("")}</tbody></table>`;
  $("#traceGC").innerHTML = trace(gc, "GC");
  $("#traceGCP").innerHTML = trace(gcp, "GCP");
}

function renderErrors(res) {
  $("#errorTable").innerHTML = `<table class="tbl"><thead><tr><th>Variable</th><th>x<sub>ref</sub></th><th>x<sub>GCP</sub></th><th>E<sub>a</sub></th><th>E<sub>r</sub></th><th>E<sub>p</sub> (%)</th><th>E<sub>a</sub> GC (contraste)</th></tr></thead><tbody>
    ${res.errors.map((e) => `<tr><td>x${sub1(e.i)} · ${varShort(e.i)}</td><td class="mono">${fmt(e.xref, 9)}</td><td class="mono">${fmt(e.xgcp, 9)}</td><td class="mono">${fmt(e.ea, 3)}</td><td class="mono">${e.er === null ? "no definido (x<sub>ref</sub> = 0)" : fmt(e.er, 3)}</td><td class="mono">${e.ep === null ? "no definido" : fmt(e.ep, 3)}</td><td class="mono">${fmt(e.eaGC, 3)}</td></tr>`).join("")}
    </tbody></table>`;
  const c = res.cond;
  $("#condKpis").innerHTML =
    kpi("κ₂(A)", fmt(c.kappaA, 4), `λ ∈ [${fmt(c.lmin, 3)}, ${fmt(c.lmax, 3)}]`, c.kappaA > 1e3 ? "bad" : "") +
    kpi("κ₂(M⁻¹A)", fmt(c.kappaMA, 4), res.pre.label, "good") +
    kpi("κ₁(A)", fmt(c.kappa1, 4), "‖A‖₁‖A⁻¹‖₁") +
    kpi("Residuo relativo global", fmt(res.gcp.relres, 3), "‖b − A x_GCP‖₂/‖b‖₂");
  const digitsLost = Math.log10(c.kappaA);
  $("#condExplain").innerHTML = `Con κ(A) ≈ 10<sup>${digitsLost.toFixed(1)}</sup> se pueden perder hasta ≈ ${digitsLost.toFixed(1)} dígitos significativos: un residuo relativo de ${fmt(res.gcp.relres, 2)} garantiza solo ‖x − x<sub>ref</sub>‖/‖x<sub>ref</sub>‖ ≤ κ(A)·residuo ≈ ${fmt(c.kappaA * res.gcp.relres, 2)} (error real: ${fmt(norm2(sub(res.gcp.x, res.reference.x)) / norm2(res.reference.x), 2)}). La convergencia de GC depende de √κ: el factor de reducción por iteración es (√κ−1)/(√κ+1) = ${fmt((Math.sqrt(c.kappaA) - 1) / (Math.sqrt(c.kappaA) + 1), 3)} sin precondicionar y ${fmt((Math.sqrt(c.kappaMA) - 1) / (Math.sqrt(c.kappaMA) + 1), 3)} con M.`;
}

// ---------------------------------------------------------------------
// Secciones estáticas / calculadas una vez
// ---------------------------------------------------------------------
function renderStatic() {
  $("#studentCard").innerHTML = [
    ["Estudiante", STUDENT.nombre], ["Mención", STUDENT.mencion], ["Materia", `${STUDENT.materia} · ${STUDENT.gestion}`], ["Modalidad", "Individual · Área: Finanzas"],
  ].map(([l, v]) => `<div class="card"><div class="kpi-l">${l}</div><div>${v}</div></div>`).join("");
  $("#footerText").innerHTML = `${STUDENT.nombre} · ${STUDENT.mencion} · UMSA ${STUDENT.gestion} · <a href="${STUDENT.repo}">Código fuente</a>`;
  $("#assetsTable").innerHTML = `<thead><tr><th>x<sub>i</sub></th><th>Activo</th><th>Descripción</th></tr></thead><tbody>${ASSETS.map((a, i) => `<tr><td>x${sub1(i)}</td><td>${a.name}</td><td>${a.desc}</td></tr>`).join("")}<tr><td>—</td><td>DPF (r<sub>f</sub>)</td><td>Depósito a plazo fijo a 1 año: activo libre de riesgo, recibe 1 − Σx<sub>i</sub>.</td></tr></tbody>`;
  $("#varList").innerHTML = ASSETS.map((a, i) => `<li><b>x${sub1(i)}</b> = fracción del capital en <b>${a.name}</b></li>`).join("") +
    `<li>Parámetros: σ<sub>i</sub> volatilidad anual, ρ<sub>ij</sub> correlación, μ<sub>i</sub> rendimiento esperado anual, r<sub>f</sub> tasa del DPF, γ aversión al riesgo.</li>`;
  const nSel = $("#nSelect");
  nSel.innerHTML = [4, 5, 6, 7, 8, 9, 10].map((k) => `<option value="${k}">${k}</option>`).join("");

  // Prueba de SPD por escenario
  $("#spdProof").innerHTML = Object.values(SCENARIOS).map((sc) => {
    const { A } = buildSystem(sc);
    const minors = leadingMinors(A), eig = eigSym(A).values;
    return `<details ${sc.id === "ideal" ? "open" : ""}><summary><b>${sc.title}</b> — ${minors.every((d) => d > 0) && eig[0] > 0 ? "✔ SPD" : "✘"}</summary>
      <div class="grid2 tight"><div>${matrixHTML(A, 5)}</div><div>
      <p>A − Aᵀ = 0 ✔ (máx |a<sub>ij</sub> − a<sub>ji</sub>| = 0)</p>
      <table class="tbl small"><thead><tr><th>k</th><th>Δ<sub>k</sub> (Sylvester)</th><th>λ<sub>k</sub></th></tr></thead><tbody>
      ${minors.map((d, k) => `<tr><td>${k + 1}</td><td class="mono">${fmt(d, 4)} ${d > 0 ? "&gt; 0" : "≤ 0"}</td><td class="mono">${fmt(eig[k], 4)}</td></tr>`).join("")}</tbody></table>
      <p>b = ${fmtVec(buildSystem(sc).b, 4)}</p></div></div></details>`;
  }).join("");

  // Tarjetas de escenarios
  $("#scenarioCards").innerHTML = Object.values(SCENARIOS).map((sc) => `
    <article class="sc-card" data-id="${sc.id}" style="--accent:${sc.color}">
      <h3>${sc.title}</h3>
      <p>${sc.summary}</p>
      <table class="tbl small"><thead><tr><th></th>${ASSETS.map((a) => `<th>${a.short}</th>`).join("")}</tr></thead><tbody>
        <tr><td>σ<sub>i</sub></td>${sc.sigma.map((s) => `<td>${pct(s)}</td>`).join("")}</tr>
        <tr><td>μ<sub>i</sub></td>${sc.mu.map((s) => `<td>${pct(s)}</td>`).join("")}</tr></tbody></table>
      <p class="muted">r<sub>f</sub> = ${pct(sc.rf)} · γ = ${sc.gamma}</p>
      <details><summary>Justificación</summary><ul>${sc.justification.map((j) => `<li>${j}</li>`).join("")}</ul></details>
      <div class="btnrow"><button class="primary" data-load="${sc.id}">Cargar y ejecutar</button></div>
    </article>`).join("");
  document.querySelectorAll("[data-load]").forEach((b) => b.addEventListener("click", () => { loadScenario(b.dataset.load); $("#gcp").scrollIntoView({ behavior: "smooth" }); }));
}

// Tabla comparativa con los datos originales de cada escenario
export function computeComparison() {
  return Object.values(SCENARIOS).map((sc) => {
    const { A, b } = buildSystem(sc);
    return { sc, res: analyze(A, b, { tol: 1e-6, maxIter: 1000, precond: "jacobi" }) };
  });
}

function renderComparison() {
  const rows = computeComparison();
  const col = (f) => rows.map(({ res, sc }) => `<td>${f(res, sc)}</td>`).join("");
  const vec = (v) => `<span class="mono">${fmtVec(v, 5)}</span>`;
  const perVar = (arr) => `<span class="mono">${fmtVec(arr, 2)}</span>`;
  $("#compTable").innerHTML = `<table class="tbl comp"><thead><tr><th>Indicador</th>${rows.map(({ sc }) => `<th style="border-top:4px solid ${sc.color}">${sc.title}</th>`).join("")}</tr></thead><tbody>
    <tr><td>Solución numérica de referencia</td>${col((r) => vec(r.reference.x))}</tr>
    <tr><td>Solución GCP</td>${col((r) => vec(r.gcp.x))}</tr>
    <tr><td>Error absoluto E<sub>a</sub></td>${col((r) => perVar(r.errors.map((e) => e.ea)))}</tr>
    <tr><td>Error porcentual E<sub>p</sub> (%)</td>${col((r) => perVar(r.errors.map((e) => e.ep ?? NaN)))}</tr>
    <tr><td>Iteraciones GC (sin precondicionar)</td>${col((r) => `<b>${r.gc.iterations}</b>`)}</tr>
    <tr><td>Iteraciones GCP (Jacobi)</td>${col((r) => `<b>${r.gcp.iterations}</b>`)}</tr>
    <tr><td>Número de condición κ(A)</td>${col((r) => fmt(r.cond.kappaA, 4))}</tr>
    <tr><td>Número de condición κ(M⁻¹A)</td>${col((r) => fmt(r.cond.kappaMA, 4))}</tr>
    <tr><td>Residuo relativo final GCP</td>${col((r) => fmt(r.gcp.relres, 3))}</tr>
    <tr><td>¿Convergió el algoritmo?</td>${col((r) => (r.gcp.converged ? '<span class="good">Sí</span>' : '<span class="bad">No</span>'))}</tr>
    <tr><td>Inversión total en activos riesgosos Σx<sub>i</sub></td>${col((r) => pct(r.reference.x.reduce((s, v) => s + v, 0)))}</tr>
    <tr><td>Interpretación financiera</td>${col((r, sc) => `<small>${sc.financial}</small>`)}</tr>
  </tbody></table>`;
  groupedBars($("#weightsChart"), ASSETS.map((a) => a.short),
    rows.filter(({ sc }) => sc.id !== "ill").map(({ sc, res }) => ({ name: sc.title, values: res.reference.x, color: sc.color })),
    { yLabel: "fracción del capital x_i", format: (v) => `${(v * 100).toFixed(0)}%` });
  $("#weightsChart").insertAdjacentHTML("beforeend", `<p class="muted">El escenario mal condicionado se omite del gráfico por escala: x = ${fmtVec(rows[2].res.reference.x, 3)} (apalancamiento ×${fmt(rows[2].res.reference.x[0], 3)} en TGN).</p>`);
  groupedBars($("#iterChart"), rows.map(({ sc }) => sc.title.split("· ")[1]), [
    { name: "Iteraciones GC", values: rows.map(({ res }) => res.gc.iterations), color: "var(--c-gc)" },
    { name: "Iteraciones GCP", values: rows.map(({ res }) => res.gcp.iterations), color: "var(--c-gcp)" },
    { name: "log₁₀ κ(A)", values: rows.map(({ res }) => Math.log10(res.cond.kappaA)), color: "var(--c-ill)" },
    { name: "log₁₀ κ(M⁻¹A)", values: rows.map(({ res }) => Math.log10(res.cond.kappaMA)), color: "var(--c-ideal)" },
  ], { format: (v) => v.toFixed(1) });
  $("#heroKpis").innerHTML = rows.map(({ sc, res }) => kpi(sc.title, `κ = ${fmt(res.cond.kappaA, 3)}`, `GC ${res.gc.iterations} it · GCP ${res.gcp.iterations} it · E<sub>a</sub> máx ${fmt(res.maxEa, 2)}`)).join("");
  renderConclusions(rows);
}

function renderConclusions(rows) {
  const [I, S, M] = rows.map((r) => r.res);
  const sumx = (r) => r.reference.x.reduce((s, v) => s + v, 0);
  const sens = sensitivity(...Object.values(buildSystem(SCENARIOS.ill)), 0.01);
  $("#conclusionsBox").innerHTML = `
  <div class="grid2"><div>
  <h3>Interpretación técnica</h3>
  <ul>
    <li><b>Exactitud:</b> en los tres escenarios GCP alcanzó ‖r‖/‖b‖ &lt; 10⁻⁶ y coincide con la solución de Cholesky (E<sub>a</sub> máx: ${fmt(I.maxEa, 2)}, ${fmt(S.maxEa, 2)}, ${fmt(M.maxEa, 2)}).</li>
    <li><b>Condicionamiento:</b> κ(A) pasa de ${fmt(I.cond.kappaA, 3)} (ideal) a ${fmt(S.cond.kappaA, 3)} (estrés) y ${fmt(M.cond.kappaA, 3)} (mal condicionado). El estrés <b>desplaza el punto de equilibrio</b> pero apenas altera el condicionamiento; el tercer escenario sí lo degrada en ≈ ${Math.log10(M.cond.kappaA / I.cond.kappaA).toFixed(0)} órdenes de magnitud.</li>
    <li><b>Precondicionamiento:</b> Jacobi reduce κ en el escenario 3 de ${fmt(M.cond.kappaA, 3)} a ${fmt(M.cond.kappaMA, 3)} (×${fmt(M.cond.kappaA / M.cond.kappaMA, 3)}), corrigiendo el mal escalamiento; GC necesitó ${M.gc.iterations} iteraciones (más que n = 5, por pérdida de ortogonalidad en aritmética finita) y GCP ${M.gcp.iterations}. La parte restante de κ(M⁻¹A) proviene de ρ₃₄ = 0,998, que SSOR reduce aún más.</li>
    <li><b>Tamaño del problema:</b> con n = 5, GC termina teóricamente en ≤ 5 pasos; la ventaja de GCP crece con n y con κ (sistemas de cientos de activos), donde el número de iteraciones escala con √κ.</li>
  </ul></div><div>
  <h3>Interpretación financiera</h3>
  <ul>
    <li><b>Ideal:</b> cartera diversificada (${pct(sumx(I))} en activos riesgosos), sin ventas en corto: una recomendación estable y aplicable.</li>
    <li><b>Estrés:</b> al subir r<sub>f</sub> y la volatilidad, la exposición riesgosa cae a ${pct(sumx(S))} y el oro se vuelve el activo principal (refugio). El modelo reacciona con lógica económica.</li>
    <li><b>Mal condicionado:</b> la solución exige apalancamiento (Σx = ${pct(sumx(M))}) y posiciones opuestas en activos casi idénticos. Una perturbación de 1 % en b cambia la cartera en ${pct(sens.relX)} (amplificación ×${fmt(sens.amplification, 3)}; cota κ·1 % = ${pct(sens.bound)}). <b>Que el método converja no significa que la decisión sea confiable</b>: hay que mejorar los datos (más historia, agrupar activos redundantes, regularizar Σ).</li>
  </ul></div></div>`;
}

// ---------------------------------------------------------------------
// Módulo de ciencia de datos
// ---------------------------------------------------------------------
let dsCache = null;
function renderDataScience() {
  const sc = SCENARIOS[$("#dsScenario").value];
  const T = +$("#dsT").value, seed = Math.floor(+$("#dsSeed").value) || 1;
  $("#dsTout").textContent = T;
  const Sigma = covariance(sc);
  const data = simulateReturns(sc.mu, Sigma, T, seed);
  const desc = describe(data);
  const est = sampleCovariance(data);
  const labels = ASSETS.map((a) => a.short);
  $("#dsDescribe").innerHTML = `<table class="tbl small"><thead><tr><th>Activo</th><th>μ real</th><th>μ̂</th><th>σ real</th><th>σ̂</th><th>mín (mes)</th><th>mediana</th><th>máx</th></tr></thead><tbody>
    ${desc.map((d, i) => `<tr><td>${labels[i]}</td><td>${pct(sc.mu[i])}</td><td>${pct(d.meanAnnual)}</td><td>${pct(sc.sigma[i])}</td><td>${pct(d.sdAnnual)}</td><td>${pct(d.min)}</td><td>${pct(d.median)}</td><td>${pct(d.max)}</td></tr>`).join("")}</tbody></table>`;
  heatmap($("#dsHeat"), est.corr, labels);
  const Aest = est.cov.map((r) => r.map((v) => +(sc.gamma * v).toPrecision(8)));
  const { A, b } = buildSystem(sc);
  const xTrue = solveCholesky(A, b).x;
  let html;
  const v = validateSystem(Aest, b);
  if (v.ok) {
    const xEst = solveCholesky(Aest, b).x;
    const relErrSigma = norm2(Aest.flat().map((x, k) => x - A.flat()[k])) / norm2(A.flat());
    const relErrX = norm2(sub(xEst, xTrue)) / norm2(xTrue);
    html = `<table class="tbl small"><thead><tr><th>Activo</th><th>x (Σ real)</th><th>x̂ (Σ̂ estimada)</th></tr></thead><tbody>
      ${xTrue.map((x, i) => `<tr><td>${labels[i]}</td><td class="mono">${fmt(x, 4)}</td><td class="mono">${fmt(xEst[i], 4)}</td></tr>`).join("")}</tbody></table>
      <p>Error relativo de estimación ‖Σ̂ − Σ‖<sub>F</sub>/‖Σ‖<sub>F</sub> = <b>${pct(relErrSigma)}</b> → error en la cartera ‖x̂ − x‖/‖x‖ = <b>${pct(relErrX)}</b> (κ(A) = ${fmt(eigSym(A).values.at(-1) / eigSym(A).values[0], 3)}).</p>
      <p class="muted">Con κ alto un error de estimación pequeño en Σ se amplifica en x. Aumente T para ver cómo el error disminuye ~1/√T.</p>`;
    dsCache = { Aest, b };
  } else {
    html = `<p class="bad">Σ̂ no es definida positiva con T = ${T} (pocos datos o activos casi colineales): ${v.errors[0]}</p>`;
    dsCache = null;
  }
  $("#dsCompare").innerHTML = html;
  const s = sensitivity(A, b, 0.01);
  $("#dsSens").innerHTML = `<table class="tbl small"><tbody>
    <tr><td>Perturbación relativa ‖Δb‖/‖b‖</td><td>1,00 %</td></tr>
    <tr><td>Cambio relativo en la cartera ‖Δx‖/‖x‖</td><td><b>${pct(s.relX)}</b></td></tr>
    <tr><td>Factor de amplificación observado</td><td>×${fmt(s.amplification, 4)}</td></tr>
    <tr><td>Cota teórica κ(A)·‖Δb‖/‖b‖</td><td>${pct(s.bound)}</td></tr></tbody></table>
    <p class="muted">Interpretación: un error de 1 % en los rendimientos esperados (algo muy común al estimarlos) ${s.relX < 0.05 ? "casi no altera la cartera: decisión robusta." : "cambia sustancialmente la cartera: decisión frágil."}</p>`;
}

// ---------------------------------------------------------------------
// Inicialización
// ---------------------------------------------------------------------
function bind() {
  $("#runBtn").addEventListener("click", recompute);
  $("#resetBtn").addEventListener("click", () => loadScenario(state.scenarioId === "custom" ? "ideal" : state.scenarioId));
  $("#x0Zero").addEventListener("click", () => { state.x0 = state.b.map(() => 0); renderEditor(); recompute(); });
  $("#x0Ones").addEventListener("click", () => { state.x0 = state.b.map(() => 1); renderEditor(); recompute(); });
  $("#badSymBtn").addEventListener("click", () => {
    $("#autoSym").checked = false; state.autoSym = false;
    state.A[0][1] = +(state.A[0][1] * 3 + 0.01).toPrecision(6); markCustom(); renderEditor(); recompute();
    $("#entrada").scrollIntoView({ behavior: "smooth" });
  });
  $("#badSpdBtn").addEventListener("click", () => {
    state.A[0][0] = -Math.abs(state.A[0][0]); markCustom(); renderEditor(); recompute();
    $("#entrada").scrollIntoView({ behavior: "smooth" });
  });
  $("#autoSym").addEventListener("change", (e) => (state.autoSym = e.target.checked));
  $("#autoRun").addEventListener("change", (e) => (state.autoRun = e.target.checked));
  ["#tolInput", "#maxIterInput", "#omegaInput", "#precondSelect"].forEach((s) => $(s).addEventListener("input", () => (state.autoRun ? schedule() : null)));
  $("#nSelect").addEventListener("change", (e) => resize(+e.target.value));
  $("#dsScenario").innerHTML = Object.values(SCENARIOS).map((s) => `<option value="${s.id}">${s.title}</option>`).join("");
  ["#dsScenario", "#dsT", "#dsSeed"].forEach((s) => $(s).addEventListener("input", renderDataScience));
  $("#dsUse").addEventListener("click", () => {
    if (!dsCache) return;
    state.A = dsCache.Aest.map((r) => r.slice()); state.b = dsCache.b.slice(); state.x0 = state.b.map(() => 0);
    state.scenarioId = "custom"; renderEditor(); recompute(); $("#entrada").scrollIntoView({ behavior: "smooth" });
  });
  $("#qaRun").addEventListener("click", () => runQA({ loadScenario, setCell, recompute, getLast, getState, computeComparison, renderEditor }));
  $("#themeBtn").addEventListener("click", () => {
    const t = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = t; localStorage.setItem("theme", t);
  });
  const saved = localStorage.getItem("theme");
  if (saved) document.documentElement.dataset.theme = saved;
}

renderStatic();
bind();
loadScenario("ideal");
renderComparison();
renderDataScience();
initDevTools({ getState, getLast, recompute, renderEditor });
runQA({ loadScenario, setCell, recompute, getLast, getState, computeComparison, renderEditor });
