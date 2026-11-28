// The NURBS playground: a curve to pull about, with what a course says
// about it drawn on top — the control polygon, the knots, the basis
// functions, the de Boor construction, the curvature — and what the
// library can do to it: insert a knot, elevate the degree, measure how far
// it is from another curve.
//
// Every number comes from the `nurbs` crate, compiled to WebAssembly: the
// page draws, the library computes.

import init, { NurbsCurve } from "./pkg/nurbs";
import "./style.css";

await init();

// --- state ------------------------------------------------------------------

type Pt = [number, number];

/** The curve being edited, and the optional second one to measure against. */
let curve: NurbsCurve = preset("bspline");
let second: NurbsCurve | null = null;
/** Which control point is picked: of which curve, and its index. */
let picked: { which: 0 | 1; index: number } | null = null;
let t = 0.4;
/** The view: model coordinates at the centre, and pixels per unit. */
let view = { cx: 0, cy: 0, scale: 120 };

const $ = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const canvas = $<HTMLCanvasElement>("view");
const basisCanvas = $<HTMLCanvasElement>("basis");
const checked = (id: string) => $<HTMLInputElement>(id).checked;

/** Replace a curve, freeing the old one's memory in the module. */
function replace(next: NurbsCurve, which: 0 | 1 = 0) {
  if (which === 0) {
    if (next !== curve) curve.free();
    curve = next;
  } else {
    if (second && next !== second) second.free();
    second = next;
  }
}

/** Do something to the curve that may be refused, and say why if it is. */
function attempt(f: () => void) {
  try {
    f();
    $("error").textContent = "";
  } catch (e) {
    $("error").textContent = e instanceof Error ? e.message : String(e);
  }
  draw();
}

// --- presets ----------------------------------------------------------------

function preset(name: string): NurbsCurve {
  const flat = (pts: Pt[]) => pts.flatMap(([x, y]) => [x, y, 0]);
  switch (name) {
    case "bezier":
      return NurbsCurve.uniform(3, new Float64Array(flat([[-2, -1], [-1, 1.5], [1, 1.5], [2, -1]])));
    case "conic":
      // Three points and the middle weight: under one an ellipse, at one a
      // parabola, over one a hyperbola.
      return new NurbsCurve(
        2,
        new Float64Array([0, 0, 0, 1, 1, 1]),
        new Float64Array(flat([[-2, -1], [0, 1.5], [2, -1]])),
        new Float64Array([1, 0.7, 1]),
      );
    case "circle":
      return NurbsCurve.circle(0, 0, 1.5);
    case "knots":
      // A cubic with a knot of multiplicity two, then three: the curve is
      // C¹ at the first and only C⁰ — a corner — at the second.
      return new NurbsCurve(
        3,
        new Float64Array([0, 0, 0, 0, 0.3, 0.3, 0.6, 0.6, 0.6, 1, 1, 1, 1]),
        new Float64Array(
          flat([[-3, -1], [-2.5, 1], [-1.5, 1.5], [-0.8, 0], [0, -1], [0.6, 1.2], [1.4, 1.2], [2.2, -0.5], [3, 1]]),
        ),
        new Float64Array(9).fill(1),
      );
    default:
      return NurbsCurve.uniform(
        3,
        new Float64Array(flat([[-3, -1], [-2, 1], [-1, -0.5], [0, 1.5], [1, -1], [2, 1], [3, 0]])),
      );
  }
}

// --- coordinates ------------------------------------------------------------

function size(c: HTMLCanvasElement) {
  const r = c.getBoundingClientRect();
  const dpr = window.devicePixelRatio || 1;
  if (c.width !== Math.round(r.width * dpr) || c.height !== Math.round(r.height * dpr)) {
    c.width = Math.round(r.width * dpr);
    c.height = Math.round(r.height * dpr);
  }
  const ctx = c.getContext("2d")!;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w: r.width, h: r.height };
}

function toScreen([x, y]: Pt): Pt {
  const r = canvas.getBoundingClientRect();
  return [r.width / 2 + (x - view.cx) * view.scale, r.height / 2 - (y - view.cy) * view.scale];
}

function toModel(sx: number, sy: number): Pt {
  const r = canvas.getBoundingClientRect();
  return [view.cx + (sx - r.width / 2) / view.scale, view.cy - (sy - r.height / 2) / view.scale];
}

function pts(flat: Float64Array, stride = 3): Pt[] {
  const out: Pt[] = [];
  for (let i = 0; i + 1 < flat.length; i += stride) out.push([flat[i], flat[i + 1]]);
  return out;
}

const css = (name: string) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();

/** A colour per control point, the same in the view and in the basis plot. */
function hue(i: number, n: number) {
  return `hsl(${Math.round((i * 360) / Math.max(n, 1) + 200) % 360} 70% 50%)`;
}

/** The parameter `t` stands for, in the curve's own domain. */
function param(c: NurbsCurve, s: number) {
  const [a, b] = c.domain();
  return a + (b - a) * s;
}

// --- drawing ----------------------------------------------------------------

function polyline(ctx: CanvasRenderingContext2D, points: Pt[]) {
  ctx.beginPath();
  points.forEach((p, i) => {
    const [x, y] = toScreen(p);
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  });
  ctx.stroke();
}

function dot(ctx: CanvasRenderingContext2D, p: Pt, r: number, fill: string, ring?: string) {
  const [x, y] = toScreen(p);
  ctx.beginPath();
  ctx.arc(x, y, r, 0, Math.PI * 2);
  ctx.fillStyle = fill;
  ctx.fill();
  if (ring) {
    ctx.lineWidth = 2;
    ctx.strokeStyle = ring;
    ctx.stroke();
  }
}

function grid(ctx: CanvasRenderingContext2D, w: number, h: number) {
  ctx.strokeStyle = css("--grid");
  ctx.lineWidth = 1;
  const [x0, y1] = toModel(0, 0);
  const [x1, y0] = toModel(w, h);
  const step = view.scale > 60 ? 0.5 : 1;
  ctx.beginPath();
  for (let x = Math.ceil(x0 / step) * step; x <= x1; x += step) {
    const [sx] = toScreen([x, 0]);
    ctx.moveTo(sx, 0);
    ctx.lineTo(sx, h);
  }
  for (let y = Math.ceil(y0 / step) * step; y <= y1; y += step) {
    const [, sy] = toScreen([0, y]);
    ctx.moveTo(0, sy);
    ctx.lineTo(w, sy);
  }
  ctx.stroke();
}

function drawCurve(ctx: CanvasRenderingContext2D, c: NurbsCurve, which: 0 | 1) {
  const control = pts(c.points());
  const n = control.length;
  const color = which === 0 ? css("--curve") : css("--second");
  if (checked("show-polygon")) {
    ctx.strokeStyle = css("--dim");
    ctx.lineWidth = 1;
    ctx.setLineDash(which === 0 ? [] : [4, 4]);
    polyline(ctx, control);
    ctx.setLineDash([]);
  }
  ctx.strokeStyle = color;
  ctx.lineWidth = which === 0 ? 2.5 : 2;
  polyline(ctx, pts(c.sample(600)));
  if (which === 0 && checked("show-knots")) {
    const knots = [...new Set(Array.from(c.knots()))];
    const [a, b] = c.domain();
    for (const k of knots) {
      if (k < a || k > b) continue;
      const p = c.eval(k);
      dot(ctx, [p[0], p[1]], 3.5, css("--panel"), color);
    }
  }
  control.forEach((p, i) => {
    const isPicked = picked?.which === which && picked.index === i;
    dot(ctx, p, isPicked ? 7 : 5, which === 0 ? hue(i, n) : css("--second"), isPicked ? css("--fg") : undefined);
  });
}

function drawComb(ctx: CanvasRenderingContext2D) {
  const comb = curve.curvatureComb(240);
  const scale = Number($<HTMLInputElement>("comb").value);
  const tips: Pt[] = [];
  ctx.strokeStyle = css("--accent");
  ctx.globalAlpha = 0.5;
  ctx.lineWidth = 1;
  ctx.beginPath();
  for (let i = 0; i < comb.length; i += 6) {
    // Drawn on the outside of the bend: away from the centre of curvature.
    const p: Pt = [comb[i], comb[i + 1]];
    const tip: Pt = [p[0] - comb[i + 3] * scale, p[1] - comb[i + 4] * scale];
    const [ax, ay] = toScreen(p);
    const [bx, by] = toScreen(tip);
    ctx.moveTo(ax, ay);
    ctx.lineTo(bx, by);
    tips.push(tip);
  }
  ctx.stroke();
  ctx.globalAlpha = 1;
  polyline(ctx, tips);
}

function drawParameter(ctx: CanvasRenderingContext2D) {
  const u = param(curve, t);
  const p = curve.degree();
  if (checked("show-deboor")) {
    const flat = curve.deBoor(u);
    let at = 0;
    for (let level = 0; level <= p; level++) {
      const count = p + 1 - level;
      const points = pts(flat.subarray(at * 3, (at + count) * 3));
      at += count;
      ctx.strokeStyle = css("--deboor");
      ctx.globalAlpha = 0.35 + (0.65 * level) / Math.max(p, 1);
      ctx.lineWidth = 1.5;
      if (points.length > 1) polyline(ctx, points);
      for (const q of points) dot(ctx, q, 3, css("--deboor"));
    }
    ctx.globalAlpha = 1;
  }
  const at = curve.eval(u);
  const here: Pt = [at[0], at[1]];
  if (checked("show-tangent")) {
    const tan = curve.tangent(u);
    ctx.strokeStyle = css("--accent");
    ctx.lineWidth = 1.5;
    polyline(ctx, [
      [here[0] - tan[0], here[1] - tan[1]],
      [here[0] + tan[0], here[1] + tan[1]],
    ]);
    // The osculating circle: the curvature vector points at its centre,
    // and is one over its radius long.
    const k = curve.curvature(u);
    const kn = Math.hypot(k[0], k[1]);
    if (kn > 1e-9 && 1 / kn < 50) {
      const r = 1 / kn;
      const centre: Pt = [here[0] + (k[0] / kn) * r, here[1] + (k[1] / kn) * r];
      const [sx, sy] = toScreen(centre);
      ctx.globalAlpha = 0.6;
      ctx.beginPath();
      ctx.arc(sx, sy, r * view.scale, 0, Math.PI * 2);
      ctx.stroke();
      ctx.globalAlpha = 1;
    }
  }
  dot(ctx, here, 6, css("--accent"), css("--panel"));
}

function drawDistance(ctx: CanvasRenderingContext2D) {
  const box = $("distance");
  if (!second) {
    box.innerHTML = "";
    return;
  }
  const d = curve.distanceTo(second);
  // The Hausdorff distance projects a hundred points: a tenth of a second,
  // too slow to redo at every step of a drag. Worked out once the curves
  // have stopped changing, and shown greyed until then.
  const key = Array.from(curve.points()).join() + Array.from(curve.weights()).join() + Array.from(curve.knots()).join() +
    Array.from(second.points()).join();
  if (key !== hausdorffKey) {
    hausdorffKey = key;
    hausdorffValue = null;
    clearTimeout(hausdorffTimer);
    hausdorffTimer = window.setTimeout(() => {
      if (!second) return;
      hausdorffValue = curve.hausdorffTo(second, 96);
      draw();
    }, 150);
  }
  const h = hausdorffValue;
  ctx.strokeStyle = css("--accent");
  ctx.lineWidth = 2;
  ctx.setLineDash([3, 3]);
  polyline(ctx, [
    [d[3], d[4]],
    [d[6], d[7]],
  ]);
  ctx.setLineDash([]);
  dot(ctx, [d[3], d[4]], 4, css("--accent"));
  dot(ctx, [d[6], d[7]], 4, css("--accent"));
  box.innerHTML =
    `<dt>nearest</dt><dd data-test="nearest">${d[0].toFixed(4)}</dd>` +
    `<dt>at s, t</dt><dd>${d[1].toFixed(4)}, ${d[2].toFixed(4)}</dd>` +
    `<dt>Hausdorff</dt><dd data-test="hausdorff">${h === null ? "<span class=\"hint\">…</span>" : h.toFixed(4)}</dd>`;
}

let hausdorffKey = "";
let hausdorffValue: number | null = null;
let hausdorffTimer = 0;

function drawBasis() {
  const { ctx, w, h } = size(basisCanvas);
  ctx.clearRect(0, 0, w, h);
  const [a, b] = curve.domain();
  const n = curve.points().length / 3;
  const count = 300;
  const values = curve.basis(count, checked("rational"));
  const pad = { l: 12, r: 12, t: 10, b: 30 };
  const X = (u: number) => pad.l + ((u - a) / (b - a)) * (w - pad.l - pad.r);
  const Y = (v: number) => pad.t + (1 - v) * (h - pad.t - pad.b);
  ctx.strokeStyle = css("--line");
  ctx.beginPath();
  ctx.moveTo(pad.l, Y(0));
  ctx.lineTo(w - pad.r, Y(0));
  ctx.stroke();
  for (let i = 0; i < n; i++) {
    ctx.strokeStyle = hue(i, n);
    ctx.lineWidth = picked?.which === 0 && picked.index === i ? 3 : 1.5;
    ctx.beginPath();
    for (let s = 0; s < count; s++) {
      const u = a + ((b - a) * s) / (count - 1);
      const v = values[s * n + i];
      if (s === 0) ctx.moveTo(X(u), Y(v));
      else ctx.lineTo(X(u), Y(v));
    }
    ctx.stroke();
  }
  // The knots, stacked by multiplicity; the interior ones can be dragged.
  const knots = Array.from(curve.knots());
  const seen = new Map<number, number>();
  knotMarks = [];
  knots.forEach((k, i) => {
    const level = seen.get(k) ?? 0;
    seen.set(k, level + 1);
    const x = X(Math.min(Math.max(k, a), b));
    const y = Y(0) + 8 + level * 7;
    const free = isInteriorKnot(i);
    ctx.fillStyle = free ? css("--fg") : css("--dim");
    ctx.beginPath();
    ctx.moveTo(x, y - 4);
    ctx.lineTo(x - 4, y + 3);
    ctx.lineTo(x + 4, y + 3);
    ctx.closePath();
    ctx.fill();
    knotMarks.push({ index: i, x, y });
  });
  // Where t is.
  ctx.strokeStyle = css("--accent");
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(X(param(curve, t)), pad.t);
  ctx.lineTo(X(param(curve, t)), Y(0));
  ctx.stroke();
  basisScale = { a, b, X0: pad.l, X1: w - pad.r };
}

let knotMarks: { index: number; x: number; y: number }[] = [];
let basisScale = { a: 0, b: 1, X0: 0, X1: 1 };

function isInteriorKnot(i: number) {
  const p = curve.degree();
  return i > p && i < curve.knots().length - p - 1;
}

function drawFacts() {
  const p = curve.degree();
  const n = curve.points().length / 3;
  const knots = Array.from(curve.knots());
  $("facts").innerHTML =
    `<dt>degree</dt><dd data-test="degree">${p}</dd>` +
    `<dt>control points</dt><dd data-test="points">${n}</dd>` +
    `<dt>knots</dt><dd>${knots.length} = ${n} + ${p} + 1</dd>`;
  // The knot vector, each value with its multiplicity.
  const groups: [number, number][] = [];
  for (const k of knots) {
    const last = groups[groups.length - 1];
    if (last && last[0] === k) last[1]++;
    else groups.push([k, 1]);
  }
  $("knot-vector").innerHTML =
    "U = { " +
    groups
      .map(([k, m]) => `${+k.toFixed(3)}${m > 1 ? `<span class="mult"><sup>×${m}</sup></span>` : ""}`)
      .join(", ") +
    " }";
  $("t-value").textContent = param(curve, t).toFixed(3);
}

function drawSelected() {
  const box = $("selected");
  if (!picked) {
    box.innerHTML = `<h2>Control point</h2><p class="hint">Click a control point to weigh it.</p>`;
    return;
  }
  const c = picked.which === 0 ? curve : second!;
  const w = c.weights()[picked.index];
  const p = pts(c.points())[picked.index];
  box.innerHTML =
    `<h2>Control point ${picked.index}${picked.which === 1 ? " of the second curve" : ""}</h2>` +
    `<dl class="facts"><dt>at</dt><dd>${p[0].toFixed(3)}, ${p[1].toFixed(3)}</dd>` +
    `<dt>weight</dt><dd data-test="weight">${w.toFixed(3)}</dd></dl>` +
    `<label class="slider">weight <input type="range" id="weight" min="-2" max="2" step="0.01" value="${Math.log2(w)}" data-test="weight-slider" /></label>` +
    `<p class="hint">A weight above one pulls the curve towards its point; below one lets it go.</p>`;
  $<HTMLInputElement>("weight").addEventListener("input", (e) => {
    if (!picked) return;
    const value = 2 ** Number((e.target as HTMLInputElement).value);
    const which = picked.which;
    const target = which === 0 ? curve : second!;
    attempt(() => replace(target.withWeight(picked!.index, value), which));
    drawSelected();
  });
}

function draw() {
  const { ctx, w, h } = size(canvas);
  ctx.clearRect(0, 0, w, h);
  grid(ctx, w, h);
  if (second) drawCurve(ctx, second, 1);
  drawCurve(ctx, curve, 0);
  if (checked("show-comb")) drawComb(ctx);
  drawParameter(ctx);
  drawDistance(ctx);
  drawBasis();
  drawFacts();
}

/** Frame the control points, with a margin. */
function fit() {
  const all = pts(curve.points()).concat(second ? pts(second.points()) : []);
  const xs = all.map((p) => p[0]);
  const ys = all.map((p) => p[1]);
  const [x0, x1, y0, y1] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
  const r = canvas.getBoundingClientRect();
  view.cx = (x0 + x1) / 2;
  view.cy = (y0 + y1) / 2;
  view.scale = Math.min(r.width / ((x1 - x0) * 1.3 || 1), r.height / ((y1 - y0) * 1.3 || 1), 400);
}

// --- pointer ----------------------------------------------------------------

let dragging: { kind: "point"; which: 0 | 1; index: number } | { kind: "pan"; from: Pt; view: typeof view } | null =
  null;

function nearestControl(sx: number, sy: number): { which: 0 | 1; index: number } | null {
  let best: { which: 0 | 1; index: number; d: number } | null = null;
  const consider = (c: NurbsCurve, which: 0 | 1) =>
    pts(c.points()).forEach((p, index) => {
      const [x, y] = toScreen(p);
      const d = Math.hypot(x - sx, y - sy);
      if (d < 10 && (!best || d < best.d)) best = { which, index, d };
    });
  consider(curve, 0);
  if (second) consider(second, 1);
  return best;
}

canvas.addEventListener("pointerdown", (e) => {
  const r = canvas.getBoundingClientRect();
  const hit = nearestControl(e.clientX - r.left, e.clientY - r.top);
  canvas.setPointerCapture(e.pointerId);
  if (hit) {
    picked = hit;
    dragging = { kind: "point", ...hit };
    drawSelected();
  } else {
    dragging = { kind: "pan", from: [e.clientX, e.clientY], view: { ...view } };
  }
  draw();
});

canvas.addEventListener("pointermove", (e) => {
  if (!dragging) return;
  if (dragging.kind === "pan") {
    view.cx = dragging.view.cx - (e.clientX - dragging.from[0]) / view.scale;
    view.cy = dragging.view.cy + (e.clientY - dragging.from[1]) / view.scale;
  } else {
    const r = canvas.getBoundingClientRect();
    const [x, y] = toModel(e.clientX - r.left, e.clientY - r.top);
    const { which, index } = dragging;
    const target = which === 0 ? curve : second!;
    replace(target.withPoint(index, x, y, 0), which);
    drawSelected();
  }
  draw();
});

canvas.addEventListener("pointerup", () => {
  dragging = null;
});

canvas.addEventListener("dblclick", (e) => {
  // A new control point at the end, the knots spread evenly again.
  const r = canvas.getBoundingClientRect();
  const [x, y] = toModel(e.clientX - r.left, e.clientY - r.top);
  const flat = [...curve.points(), x, y, 0];
  attempt(() => replace(NurbsCurve.uniform(curve.degree(), new Float64Array(flat))));
});

canvas.addEventListener(
  "wheel",
  (e) => {
    e.preventDefault();
    const r = canvas.getBoundingClientRect();
    const before = toModel(e.clientX - r.left, e.clientY - r.top);
    view.scale *= Math.exp(-e.deltaY * 0.0015);
    view.scale = Math.min(Math.max(view.scale, 10), 2000);
    const after = toModel(e.clientX - r.left, e.clientY - r.top);
    view.cx += before[0] - after[0];
    view.cy += before[1] - after[1];
    draw();
  },
  { passive: false },
);

// Dragging a knot along the basis axis, held between its neighbours.
let knotDrag: number | null = null;
basisCanvas.addEventListener("pointerdown", (e) => {
  const r = basisCanvas.getBoundingClientRect();
  const sx = e.clientX - r.left;
  const sy = e.clientY - r.top;
  const hit = knotMarks
    .filter((m) => isInteriorKnot(m.index))
    .map((m) => ({ m, d: Math.hypot(m.x - sx, m.y - sy) }))
    .filter(({ d }) => d < 9)
    .sort((x, y) => x.d - y.d)[0];
  if (hit) {
    knotDrag = hit.m.index;
    basisCanvas.setPointerCapture(e.pointerId);
  } else {
    // Anywhere else on the plot moves t there.
    const { a, b, X0, X1 } = basisScale;
    const u = a + ((sx - X0) / (X1 - X0)) * (b - a);
    t = Math.min(Math.max((u - a) / (b - a), 0), 1);
    $<HTMLInputElement>("t").value = String(t);
    draw();
  }
});

basisCanvas.addEventListener("pointermove", (e) => {
  if (knotDrag === null) return;
  const r = basisCanvas.getBoundingClientRect();
  const { a, b, X0, X1 } = basisScale;
  const u = a + ((e.clientX - r.left - X0) / (X1 - X0)) * (b - a);
  const knots = Array.from(curve.knots());
  const i = knotDrag;
  knots[i] = Math.min(Math.max(u, knots[i - 1]), knots[i + 1]);
  // A knot more times than the degree would break the curve in two: the
  // library refuses it, and the drag simply stops there.
  try {
    replace(curve.withKnots(new Float64Array(knots)));
    $("error").textContent = "";
  } catch (err) {
    $("error").textContent = err instanceof Error ? err.message : String(err);
  }
  draw();
});

basisCanvas.addEventListener("pointerup", () => {
  knotDrag = null;
});

// --- controls ---------------------------------------------------------------

$<HTMLSelectElement>("preset").addEventListener("change", (e) => {
  picked = null;
  replace(preset((e.target as HTMLSelectElement).value));
  fit();
  drawSelected();
  draw();
});

$<HTMLInputElement>("t").addEventListener("input", (e) => {
  t = Number((e.target as HTMLInputElement).value);
  draw();
});

$("insert").addEventListener("click", () => attempt(() => replace(curve.insertKnot(param(curve, t)))));
$("elevate").addEventListener("click", () => attempt(() => replace(curve.elevate(1))));
$("remove").addEventListener("click", () =>
  attempt(() => {
    const flat = Array.from(curve.points()).slice(0, -3);
    picked = null;
    replace(NurbsCurve.uniform(curve.degree(), new Float64Array(flat)));
    drawSelected();
  }),
);

$<HTMLInputElement>("second").addEventListener("change", (e) => {
  if ((e.target as HTMLInputElement).checked) {
    second = NurbsCurve.circle(0.5, 2.6, 0.8);
    fit();
  } else {
    second?.free();
    second = null;
    if (picked?.which === 1) picked = null;
  }
  drawSelected();
  draw();
});

for (const id of ["show-deboor", "show-tangent", "show-polygon", "show-knots", "show-comb", "comb", "rational"]) {
  $(id).addEventListener("input", () => {
    $("basis-kind").innerHTML = checked("rational") ? "R<sub>i,p</sub>(u)" : "N<sub>i,p</sub>(u)";
    draw();
  });
}

window.addEventListener("resize", draw);
fit();
draw();

// For a test, or a curious reader at the console.
(window as unknown as { __nurbs: unknown }).__nurbs = {
  curve: () => ({
    degree: curve.degree(),
    knots: Array.from(curve.knots()),
    points: Array.from(curve.points()),
    weights: Array.from(curve.weights()),
  }),
  distance: () => (second ? Array.from(curve.distanceTo(second)) : null),
};
