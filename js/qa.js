// =====================================================================
// qa.js — Módulo de pruebas de software ejecutado en el navegador.
// Cada caso: Entrada · Resultado esperado · Resultado obtenido · Conclusión
// =====================================================================
import { SCENARIOS, buildSystem } from "./scenarios.js";
import { analyze } from "./analysis.js";

const $ = (s) => document.querySelector(s);
const f = (v) => (Number.isFinite(v) ? (Math.abs(v) < 1e-3 || Math.abs(v) >= 1e5 ? v.toExponential(2) : +v.toPrecision(5)) : String(v));

/** Casos que no dependen del DOM (los reutiliza tests/run-tests.mjs) */
export function coreCases() {
  const cases = [];
  // 1. Carga de escenarios
  for (const sc of Object.values(SCENARIOS)) {
    const { A, b } = buildSystem(sc);
    const r = analyze(A, b, { tol: 1e-6, precond: sc.precond });
    const pass = r.ok && r.gcp.converged && r.gcp.relres < 1e-6 && r.maxEa < 1e-4;
    cases.push({
      id: `T1-${sc.id}`, name: `Carga de escenario: ${sc.title}`,
      input: `A, b de “${sc.title}”, x₀ = 0, tol = 1e-6, M = Jacobi`,
      expected: "Validación OK, GCP converge con ‖r‖/‖b‖ < 1e-6 y coincide con Cholesky (E_a < 1e-4)",
      obtained: r.ok ? `${r.gcp.iterations} it, residuo ${f(r.gcp.relres)}, E_a máx ${f(r.maxEa)}, κ(A) = ${f(r.cond.kappaA)}` : r.validation.errors.join("; "),
      pass,
    });
  }
  // 2a. Matriz no simétrica
  {
    const { A, b } = buildSystem(SCENARIOS.ideal);
    A[0][1] = A[0][1] * 3 + 0.01;
    let threw = false, r;
    try { r = analyze(A, b); } catch { threw = true; }
    const pass = !threw && r && !r.ok && r.validation.errors.some((e) => e.includes("simétrica"));
    cases.push({
      id: "T2-sym", name: "Validación: matriz NO simétrica",
      input: "Escenario ideal con a₁₂ ← 3·a₁₂ + 0.01 (a₁₂ ≠ a₂₁)",
      expected: "Se detecta A ≠ Aᵀ, se notifica al usuario y no se lanza excepción",
      obtained: threw ? "Excepción no controlada" : r.ok ? "No detectado" : r.validation.errors[0],
      pass,
    });
  }
  // 2b. Matriz no definida positiva
  {
    const A = [[1, 2, 0, 0], [2, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], b = [1, 1, 1, 1];
    let threw = false, r;
    try { r = analyze(A, b); } catch { threw = true; }
    const pass = !threw && r && !r.ok && r.validation.errors.some((e) => e.includes("definida positiva"));
    cases.push({
      id: "T2-spd", name: "Validación: matriz simétrica NO definida positiva",
      input: "A = [[1,2,0,0],[2,1,0,0],[0,0,1,0],[0,0,0,1]] (λ = −1, 1, 1, 3), b = 1",
      expected: "Se detecta Δ₂ = −3 ≤ 0 / λ_min < 0, se notifica y no colapsa",
      obtained: threw ? "Excepción no controlada" : r.ok ? "No detectado" : r.validation.errors[0],
      pass,
    });
  }
  // 2c. Entrada no numérica y dimensión < 4
  {
    const A = [[1, 0, 0, 0], [0, NaN, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], b = [1, 1, 1, 1];
    const r1 = analyze(A, b);
    const r2 = analyze([[2, 0, 0], [0, 2, 0], [0, 0, 2]], [1, 1, 1]);
    const pass = !r1.ok && !r2.ok;
    cases.push({
      id: "T2-input", name: "Validación: celda vacía/no numérica y n < 4",
      input: "a₂₂ = NaN (celda vacía) ; sistema 3×3",
      expected: "Ambos rechazados con mensaje claro",
      obtained: `${r1.ok ? "aceptado" : r1.validation.errors[0]} | ${r2.ok ? "aceptado" : r2.validation.errors[0]}`,
      pass,
    });
  }
  // 4. Comparativa de precondicionamiento (mal condicionado)
  {
    const { A, b } = buildSystem(SCENARIOS.ill);
    const r = analyze(A, b, { tol: 1e-6, precond: "jacobi" });
    const pass = r.ok && r.gcp.converged && r.gcp.iterations <= r.gc.iterations && r.cond.kappaMA < r.cond.kappaA;
    cases.push({
      id: "T4-pre", name: "Comparativa de precondicionamiento (escenario mal condicionado)",
      input: `Escenario 3, κ(A) = ${f(r.cond?.kappaA)}, GC vs GCP-Jacobi, tol = 1e-6`,
      expected: "iter(GCP) ≤ iter(GC) y κ(M⁻¹A) < κ(A)",
      obtained: r.ok ? `GC: ${r.gc.iterations} it · GCP: ${r.gcp.iterations} it · κ(M⁻¹A) = ${f(r.cond.kappaMA)}` : "error",
      pass,
    });
  }
  // Extra: Cholesky vs LU
  {
    const res = Object.values(SCENARIOS).map((sc) => { const { A, b } = buildSystem(sc); return analyze(A, b).reference.cholVsLU; });
    cases.push({
      id: "T5-direct", name: "Método directo: Cholesky vs LU",
      input: "Los tres escenarios",
      expected: "‖x_Chol − x_LU‖/‖x‖ < 1e-9",
      obtained: res.map(f).join(" · "),
      pass: res.every((v) => v < 1e-9),
    });
  }
  // Extra: todos los precondicionadores convergen en el escenario 3
  {
    const { A, b } = buildSystem(SCENARIOS.ill);
    const out = ["none", "jacobi", "ssor", "ic0"].map((p) => [p, analyze(A, b, { precond: p })]);
    cases.push({
      id: "T6-precs", name: "Precondicionadores Jacobi, SSOR e IC(0)",
      input: "Escenario 3 con cada M",
      expected: "Todos convergen y κ(M⁻¹A) ≤ κ(A)",
      obtained: out.map(([p, r]) => `${p}: ${r.gcp.iterations} it, κ=${f(r.cond.kappaMA)}`).join(" · "),
      pass: out.every(([, r]) => r.ok && r.gcp.converged && r.cond.kappaMA <= r.cond.kappaA * (1 + 1e-9)),
    });
  }
  // Extra: b = 0
  {
    const { A } = buildSystem(SCENARIOS.ideal);
    const r = analyze(A, [0, 0, 0, 0, 0]);
    cases.push({
      id: "T7-b0", name: "Caso borde: b = 0",
      input: "A ideal, b = 0",
      expected: "x = 0 sin división entre cero; aviso al usuario",
      obtained: r.ok ? `x = [${r.gcp.x.join(", ")}], aviso: ${r.validation.warnings[0] || "—"}` : r.validation.errors[0],
      pass: r.ok && r.gcp.x.every((v) => v === 0) && r.validation.warnings.length > 0,
    });
  }
  return cases;
}

/** Prueba de edición dinámica: usa la interfaz real (dispara eventos input) */
async function dynamicEditCase(ctx) {
  const saved = JSON.parse(JSON.stringify({ A: ctx.getState().A, b: ctx.getState().b, x0: ctx.getState().x0, id: ctx.getState().scenarioId }));
  ctx.loadScenario("ideal");
  const before = ctx.getLast().reference.x.slice();
  const old = ctx.getState().A[2][2];
  const newVal = +(old * 1.5).toPrecision(6);
  ctx.setCell(2, 2, newVal);              // simula al usuario escribiendo en a₃₃
  await new Promise((r) => setTimeout(r, 300)); // espera el recálculo automático (debounce)
  const after = ctx.getLast();
  const shown = document.querySelector("#refSol td.mono")?.textContent;
  const changed = after.ok && Math.abs(after.reference.x[2] - before[2]) > 1e-6;
  const pass = changed && after.gcp.converged && after.maxEa < 1e-4 && shown === String(+after.reference.x[0].toPrecision(10));
  const out = {
    id: "T3-edit", name: "Edición dinámica en la interfaz",
    input: `Escenario ideal; se escribe a₃₃: ${old} → ${newVal} en la celda (evento input)`,
    expected: "Recálculo automático: x_ref, x_GCP y errores se actualizan sin pulsar ‘Ejecutar’",
    obtained: after.ok ? `x₃: ${f(before[2])} → ${f(after.reference.x[2])}; GCP ${after.gcp.iterations} it; E_a máx ${f(after.maxEa)}; tabla actualizada: ${shown ? "sí" : "no"}` : "error",
    pass,
  };
  // restaurar estado del usuario
  if (saved.id !== "custom") ctx.loadScenario(saved.id);
  else { Object.assign(ctx.getState(), { A: saved.A, b: saved.b, x0: saved.x0, scenarioId: "custom" }); ctx.renderEditor(); ctx.recompute(); }
  return out;
}

export async function runQA(ctx) {
  $("#qaSummary").textContent = "Ejecutando…";
  const cases = coreCases();
  try { cases.splice(3, 0, await dynamicEditCase(ctx)); }
  catch (e) { cases.push({ id: "T3-edit", name: "Edición dinámica", input: "—", expected: "—", obtained: `Excepción: ${e.message}`, pass: false }); }
  const passed = cases.filter((c) => c.pass).length;
  $("#qaSummary").innerHTML = `<b>${passed}/${cases.length}</b> pruebas superadas · ${new Date().toLocaleTimeString("es-BO")}`;
  $("#qaTable").innerHTML = `<table class="tbl qa"><thead><tr><th>ID</th><th>Caso de prueba</th><th>Entrada</th><th>Resultado esperado</th><th>Resultado obtenido</th><th>Conclusión</th></tr></thead><tbody>
    ${cases.map((c) => `<tr><td>${c.id}</td><td>${c.name}</td><td>${c.input}</td><td>${c.expected}</td><td class="mono small">${c.obtained}</td><td class="${c.pass ? "good" : "bad"}"><b>${c.pass ? "✔ APROBADO" : "✘ FALLÓ"}</b></td></tr>`).join("")}
  </tbody></table>`;
  return cases;
}
