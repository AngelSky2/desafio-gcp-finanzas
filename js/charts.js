// =====================================================================
// charts.js — Gráficos SVG livianos (sin librerías externas)
// =====================================================================
const NS = "http://www.w3.org/2000/svg";
const el = (tag, attrs = {}, text) => {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text !== undefined) e.textContent = text;
  return e;
};
const svgRoot = (w, h, label) => el("svg", { viewBox: `0 0 ${w} ${h}`, role: "img", "aria-label": label, class: "chart" });

/**
 * Convergencia: log10(‖r_k‖/‖b‖) vs k para varias series.
 * series: [{ name, values:[...], color, dash }]
 */
export function convergenceChart(container, series, tol) {
  const W = 640, H = 300, m = { l: 56, r: 16, t: 16, b: 40 };
  const svg = svgRoot(W, H, "Historial de convergencia");
  const all = series.flatMap((s) => s.values).filter((v) => v > 0);
  const maxK = Math.max(1, ...series.map((s) => s.values.length - 1));
  let lo = Math.floor(Math.log10(Math.min(...all, tol)));
  let hi = Math.ceil(Math.log10(Math.max(...all)));
  lo = Math.max(lo, -18); if (hi <= lo) hi = lo + 1;
  const x = (k) => m.l + (k / maxK) * (W - m.l - m.r);
  const y = (v) => m.t + ((hi - Math.log10(Math.max(v, 10 ** lo))) / (hi - lo)) * (H - m.t - m.b);
  const g = el("g", { class: "axis" });
  for (let e = lo; e <= hi; e += Math.max(1, Math.ceil((hi - lo) / 8))) {
    g.append(el("line", { x1: m.l, x2: W - m.r, y1: y(10 ** e), y2: y(10 ** e), class: "grid" }));
    g.append(el("text", { x: m.l - 6, y: y(10 ** e) + 4, "text-anchor": "end" }, `1e${e}`));
  }
  const step = Math.max(1, Math.ceil(maxK / 12));
  for (let k = 0; k <= maxK; k += step) g.append(el("text", { x: x(k), y: H - m.b + 16, "text-anchor": "middle" }, k));
  g.append(el("text", { x: (W + m.l) / 2, y: H - 6, "text-anchor": "middle", class: "axis-title" }, "iteración k"));
  g.append(el("text", { x: 14, y: H / 2, transform: `rotate(-90 14 ${H / 2})`, "text-anchor": "middle", class: "axis-title" }, "‖r_k‖₂ / ‖b‖₂"));
  svg.append(g);
  // línea de tolerancia
  svg.append(el("line", { x1: m.l, x2: W - m.r, y1: y(tol), y2: y(tol), class: "tol-line" }));
  svg.append(el("text", { x: W - m.r - 4, y: y(tol) - 5, "text-anchor": "end", class: "tol-label" }, `tol = ${tol.toExponential(0)}`));
  for (const s of series) {
    const d = s.values.map((v, k) => `${k ? "L" : "M"}${x(k).toFixed(1)},${y(v).toFixed(1)}`).join(" ");
    svg.append(el("path", { d, fill: "none", stroke: s.color, "stroke-width": 2.5, "stroke-dasharray": s.dash || "" }));
    s.values.forEach((v, k) => svg.append(el("circle", { cx: x(k), cy: y(v), r: 3.5, fill: s.color }, undefined)));
  }
  container.replaceChildren(svg, legend(series));
}

/** Barras agrupadas: groups = etiquetas del eje x, series = [{name, values, color}] */
export function groupedBars(container, groups, series, { yLabel = "", format = (v) => v.toFixed(2) } = {}) {
  const W = 640, H = 300, m = { l: 56, r: 16, t: 16, b: 48 };
  const svg = svgRoot(W, H, "Gráfico de barras");
  const vals = series.flatMap((s) => s.values);
  let lo = Math.min(0, ...vals), hi = Math.max(0, ...vals);
  if (hi === lo) hi = lo + 1;
  const pad = (hi - lo) * 0.08; hi += pad; if (lo < 0) lo -= pad;
  const y = (v) => m.t + ((hi - v) / (hi - lo)) * (H - m.t - m.b);
  const gw = (W - m.l - m.r) / groups.length, bw = (gw * 0.8) / series.length;
  const g = el("g", { class: "axis" });
  const ticks = niceTicks(lo, hi, 6);
  for (const t of ticks) {
    g.append(el("line", { x1: m.l, x2: W - m.r, y1: y(t), y2: y(t), class: t === 0 ? "zero" : "grid" }));
    g.append(el("text", { x: m.l - 6, y: y(t) + 4, "text-anchor": "end" }, format(t)));
  }
  groups.forEach((name, gi) => g.append(el("text", { x: m.l + gw * gi + gw / 2, y: H - m.b + 18, "text-anchor": "middle" }, name)));
  if (yLabel) g.append(el("text", { x: 14, y: H / 2, transform: `rotate(-90 14 ${H / 2})`, "text-anchor": "middle", class: "axis-title" }, yLabel));
  svg.append(g);
  series.forEach((s, si) => s.values.forEach((v, gi) => {
    const x0 = m.l + gw * gi + gw * 0.1 + bw * si;
    const r = el("rect", { x: x0 + 1, y: Math.min(y(v), y(0)), width: Math.max(1, bw - 2), height: Math.abs(y(v) - y(0)), fill: s.color, rx: 2 });
    r.append(el("title", {}, `${s.name} · ${groups[gi]}: ${format(v)}`));
    svg.append(r);
  }));
  container.replaceChildren(svg, legend(series));
}

/** Mapa de calor de una matriz (p. ej. correlaciones en [-1, 1]) */
export function heatmap(container, M, labels, { min = -1, max = 1, digits = 2 } = {}) {
  const n = M.length, cell = 56, m = { l: 70, t: 30 };
  const W = m.l + n * cell + 10, H = m.t + n * cell + 10;
  const svg = svgRoot(W, H, "Mapa de calor");
  const color = (v) => {
    const t = Math.max(-1, Math.min(1, (2 * (v - min)) / (max - min) - 1));
    // azul (negativo) – neutro – naranja (positivo)
    const a = Math.abs(t);
    return t >= 0 ? `rgba(234, 120, 40, ${0.12 + 0.88 * a})` : `rgba(45, 110, 220, ${0.12 + 0.88 * a})`;
  };
  M.forEach((row, i) => {
    svg.append(el("text", { x: m.l - 8, y: m.t + i * cell + cell / 2 + 4, "text-anchor": "end", class: "hm-label" }, labels[i]));
    svg.append(el("text", { x: m.l + i * cell + cell / 2, y: m.t - 10, "text-anchor": "middle", class: "hm-label" }, labels[i]));
    row.forEach((v, j) => {
      svg.append(el("rect", { x: m.l + j * cell, y: m.t + i * cell, width: cell - 2, height: cell - 2, fill: color(v), rx: 4 }));
      svg.append(el("text", { x: m.l + j * cell + cell / 2 - 1, y: m.t + i * cell + cell / 2 + 4, "text-anchor": "middle", class: "hm-val" }, v.toFixed(digits)));
    });
  });
  container.replaceChildren(svg);
}

function legend(series) {
  const div = document.createElement("div");
  div.className = "legend";
  for (const s of series) {
    const item = document.createElement("span");
    item.innerHTML = `<i style="background:${s.color}"></i>${s.name}`;
    div.append(item);
  }
  return div;
}

function niceTicks(lo, hi, count) {
  const span = hi - lo, raw = span / count;
  const mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((f) => f * mag).find((s) => s >= raw) || raw;
  const out = [];
  for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-12; t += step) out.push(+t.toPrecision(10));
  return out;
}
