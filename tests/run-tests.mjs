// Ejecuta los casos de prueba del módulo QA (los que no requieren DOM) en Node.
// Uso: npm test
import { coreCases } from "../js/qa.js";
import { SCENARIOS, buildSystem } from "../js/scenarios.js";
import { analyze } from "../js/analysis.js";

const cases = coreCases();
let fail = 0;
for (const c of cases) {
  console.log(`${c.pass ? "✔" : "✘"} ${c.id.padEnd(10)} ${c.name}\n    obtenido: ${c.obtained}`);
  if (!c.pass) fail++;
}
console.log("\nResumen de escenarios:");
for (const sc of Object.values(SCENARIOS)) {
  const { A, b } = buildSystem(sc);
  const r = analyze(A, b);
  console.log(`  ${sc.title.padEnd(32)} κ(A)=${r.cond.kappaA.toExponential(3)} κ(M⁻¹A)=${r.cond.kappaMA.toExponential(3)} GC=${r.gc.iterations} GCP=${r.gcp.iterations} x=[${r.reference.x.map((v) => v.toFixed(4)).join(", ")}]`);
}
console.log(`\n${cases.length - fail}/${cases.length} pruebas superadas`);
process.exit(fail ? 1 : 0);
