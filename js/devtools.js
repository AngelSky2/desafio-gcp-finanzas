// =====================================================================
// devtools.js — Aporte de la mención (Desarrollo e Innovación /
// Desarrollo de Sistemas): importación/exportación de datos, descarga de
// resultados y prueba de escalabilidad GC vs GCP con n grande.
// =====================================================================
import { pcg, makePreconditioner } from "./solvers.js";
import { validateSystem } from "./analysis.js";
import { mulberry32 } from "./datasci.js";

const $ = (s) => document.querySelector(s);

/** Matriz SPD aleatoria de tamaño n, mal escalada: A = D (BᵀB/n + δI) D */
export function randomSPD(n, { seed = 1, scaleDecades = 3, delta = 0.05 } = {}) {
  const rnd = mulberry32(seed);
  const B = Array.from({ length: n }, () => Array.from({ length: n }, () => rnd() * 2 - 1));
  const S = Array.from({ length: n }, () => new Array(n).fill(0));
  for (let i = 0; i < n; i++)
    for (let j = i; j < n; j++) {
      let s = 0;
      for (let k = 0; k < n; k++) s += B[k][i] * B[k][j];
      S[i][j] = S[j][i] = s / n + (i === j ? delta : 0);
    }
  const d = Array.from({ length: n }, () => 10 ** ((rnd() - 0.5) * scaleDecades));
  const A = S.map((row, i) => row.map((v, j) => d[i] * v * d[j]));
  const b = Array.from({ length: n }, () => rnd() * 2 - 1);
  return { A, b };
}

export function benchmark(sizes, { scaleDecades = 3, tol = 1e-6 } = {}) {
  return sizes.map((n, idx) => {
    const { A, b } = randomSPD(n, { seed: 100 + idx, scaleDecades });
    const maxIter = 20 * n;
    const out = { n };
    for (const p of ["none", "jacobi", "ssor"]) {
      const t0 = performance.now();
      const r = pcg(A, b, { tol, maxIter, pre: makePreconditioner(A, p, { omega: 1.2 }) });
      out[p] = { it: r.iterations, conv: r.converged, ms: performance.now() - t0, relres: r.relres };
    }
    return out;
  });
}

function download(name, text, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = Object.assign(document.createElement("a"), { href: url, download: name });
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

export function initDevTools(ctx) {
  // Exportar sistema actual
  $("#exportJson").addEventListener("click", () => {
    const s = ctx.getState();
    download("sistema-gcp.json", JSON.stringify({ A: s.A, b: s.b, x0: s.x0, tol: s.tol, maxIter: s.maxIter, precond: s.precond, omega: s.omega }, null, 2), "application/json");
  });
  // Exportar resultados (CSV)
  $("#exportCsv").addEventListener("click", () => {
    const r = ctx.getLast();
    if (!r || !r.ok) { $("#ioMsg").innerHTML = `<span class="bad">No hay resultados válidos para exportar.</span>`; return; }
    const lines = ["variable,x_ref,x_gcp,x_gc,Ea,Er,Ep"];
    r.errors.forEach((e) => lines.push([`x${e.i + 1}`, e.xref, e.xgcp, e.xgc, e.ea, e.er ?? "", e.ep ?? ""].join(",")));
    lines.push("", `iter_GC,${r.gc.iterations}`, `iter_GCP,${r.gcp.iterations}`, `kappa_A,${r.cond.kappaA}`, `kappa_MA,${r.cond.kappaMA}`, `residuo_GCP,${r.gcp.relres}`, `precondicionador,${r.pre.label}`);
    download("resultados-gcp.csv", lines.join("\n"), "text/csv");
  });
  // Importar sistema desde JSON (con validación)
  $("#importJson").addEventListener("change", async (ev) => {
    const file = ev.target.files[0];
    if (!file) return;
    try {
      const data = JSON.parse(await file.text());
      if (!Array.isArray(data.A) || !Array.isArray(data.b)) throw new Error("El archivo debe contener los campos A (matriz) y b (vector).");
      const A = data.A.map((r) => r.map(Number)), b = data.b.map(Number);
      if (A.length < 4 || A.length > 10) throw new Error(`El editor admite 4 ≤ n ≤ 10 (archivo: n = ${A.length}).`);
      const v = validateSystem(A, b);
      const s = ctx.getState();
      s.A = A; s.b = b; s.x0 = Array.isArray(data.x0) && data.x0.length === b.length ? data.x0.map(Number) : b.map(() => 0);
      s.scenarioId = "custom";
      if (data.precond) $("#precondSelect").value = data.precond;
      ctx.renderEditor(); ctx.recompute();
      $("#ioMsg").innerHTML = v.ok ? `<span class="good">✔ Sistema ${A.length}×${A.length} importado y validado.</span>` : `<span class="bad">Importado, pero no es válido: ${v.errors[0]}</span>`;
    } catch (e) {
      $("#ioMsg").innerHTML = `<span class="bad">✘ No se pudo importar: ${e.message}</span>`;
    }
    ev.target.value = "";
  });
  // Prueba de escalabilidad
  $("#benchRun").addEventListener("click", () => {
    $("#benchOut").innerHTML = `<p class="muted">Ejecutando…</p>`;
    setTimeout(() => {
      const dec = Number($("#benchScale").value);
      const res = benchmark([10, 25, 50, 100, 200], { scaleDecades: dec });
      const cell = (o) => `${o.conv ? o.it : `<span class="bad">${o.it}✘</span>`} <span class="muted">(${o.ms.toFixed(1)} ms)</span>`;
      $("#benchOut").innerHTML = `<table class="tbl"><thead><tr><th>n</th><th>GC (sin precond.)</th><th>GCP Jacobi</th><th>GCP SSOR</th><th>Ahorro con Jacobi</th></tr></thead><tbody>
        ${res.map((r) => `<tr><td>${r.n}</td><td>${cell(r.none)}</td><td>${cell(r.jacobi)}</td><td>${cell(r.ssor)}</td><td><b>${r.none.it ? Math.round((1 - r.jacobi.it / r.none.it) * 100) : 0} %</b></td></tr>`).join("")}
        </tbody></table><p class="muted">Matrices SPD aleatorias A = D(BᵀB/n + 0,05 I)D con diagonal D repartida en ${dec} décadas (mal escalamiento), tol = 10⁻⁶ y N<sub>máx</sub> = 20n. ✘ = no convergió. Con n grande se ve la ventaja del precondicionador que con n = 5 casi no se nota.</p>`;
    }, 30);
  });
}
