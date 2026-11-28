// The NURBS playground: a curve to pull about, with what a course says
// about it drawn on top — the control polygon, the knots, the basis
// functions, the de Boor construction, the curvature — and what the
// library can do to it: insert a knot, elevate the degree, measure how far
// it is from another curve.
//
// Every number comes from the `nurbs` crate, compiled to WebAssembly: the
// page draws, the library computes.

import { NurbsCurve } from "./pkg/nurbs";
import { basisPlot, css, hue } from "./basis";
import { Sketch, type V3 } from "./sketch";

export function startCurves() {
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
const sketch = new Sketch(canvas, "flat");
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

/** The parameter `t` stands for, in the curve's own domain. */
function param(c: NurbsCurve, s: number) {
  const [a, b] = c.domain();
  return a + (b - a) * s;
}

// --- drawing ----------------------------------------------------------------

const lift = (p: Pt, z = 0): V3 => [p[0], p[1], z];

function polyline(points: Pt[], color: string, width: number, extra: { dash?: boolean; alpha?: number } = {}) {
  sketch.line(points.map((p) => lift(p)), { color, width, onTop: true, ...extra });
}

function dot(p: Pt, r: number, fill: string, ring?: string) {
  sketch.dot(lift(p), r, fill, ring);
}

function grid() {
  const { w, h } = sketch.size();
  const [x0, y1] = toModel(0, 0);
  const [x1, y0] = toModel(w, h);
  const step = view.scale > 60 ? 0.5 : 1;
  const lines: V3[][] = [];
  for (let x = Math.ceil(x0 / step) * step; x <= x1; x += step) lines.push([[x, y0, 1], [x, y1, 1]]);
  for (let y = Math.ceil(y0 / step) * step; y <= y1; y += step) lines.push([[x0, y, 1], [x1, y, 1]]);
  sketch.lines(lines, { color: css("--grid"), width: 1 });
}

function drawCurve(c: NurbsCurve, which: 0 | 1) {
  const control = pts(c.points());
  const n = control.length;
  const color = which === 0 ? css("--curve") : css("--second");
  if (checked("show-polygon")) polyline(control, css("--dim"), 1.2, { dash: which === 1 });
  polyline(pts(c.sample(600)), color, which === 0 ? 3 : 2.5);
  if (which === 0 && checked("show-knots")) {
    const knots = [...new Set(Array.from(c.knots()))];
    const [a, b] = c.domain();
    for (const k of knots) {
      if (k < a || k > b) continue;
      const p = c.eval(k);
      dot([p[0], p[1]], 3.5, css("--panel"), color);
    }
  }
  control.forEach((p, i) => {
    const isPicked = picked?.which === which && picked.index === i;
    dot(p, isPicked ? 7 : 5, which === 0 ? hue(i, n) : css("--second"), isPicked ? css("--fg") : undefined);
  });
}

function drawComb() {
  const comb = curve.curvatureComb(240);
  const scale = Number($<HTMLInputElement>("comb").value);
  const tips: Pt[] = [];
  const teeth: V3[][] = [];
  for (let i = 0; i < comb.length; i += 6) {
    // Drawn on the outside of the bend: away from the centre of curvature.
    const p: Pt = [comb[i], comb[i + 1]];
    const tip: Pt = [p[0] - comb[i + 3] * scale, p[1] - comb[i + 4] * scale];
    teeth.push([lift(p), lift(tip)]);
    tips.push(tip);
  }
  sketch.lines(teeth, { color: css("--accent"), width: 1, alpha: 0.5, onTop: true });
  polyline(tips, css("--accent"), 1.5);
}

function drawParameter() {
  const u = param(curve, t);
  const p = curve.degree();
  if (checked("show-deboor")) {
    const flat = curve.deBoor(u);
    let at = 0;
    for (let level = 0; level <= p; level++) {
      const count = p + 1 - level;
      const points = pts(flat.subarray(at * 3, (at + count) * 3));
      at += count;
      const alpha = 0.35 + (0.65 * level) / Math.max(p, 1);
      if (points.length > 1) polyline(points, css("--deboor"), 1.8, { alpha });
      for (const q of points) dot(q, 3, css("--deboor"));
    }
  }
  const at = curve.eval(u);
  const here: Pt = [at[0], at[1]];
  if (checked("show-tangent")) {
    const tan = curve.tangent(u);
    polyline(
      [
        [here[0] - tan[0], here[1] - tan[1]],
        [here[0] + tan[0], here[1] + tan[1]],
      ],
      css("--accent"),
      2,
    );
    // The osculating circle: the curvature vector points at its centre,
    // and is one over its radius long.
    const k = curve.curvature(u);
    const kn = Math.hypot(k[0], k[1]);
    if (kn > 1e-9 && 1 / kn < 50) {
      const r = 1 / kn;
      const centre: Pt = [here[0] + (k[0] / kn) * r, here[1] + (k[1] / kn) * r];
      const ring: Pt[] = Array.from({ length: 121 }, (_, i) => {
        const a = (i / 120) * Math.PI * 2;
        return [centre[0] + r * Math.cos(a), centre[1] + r * Math.sin(a)];
      });
      polyline(ring, css("--accent"), 1.5, { alpha: 0.6 });
    }
  }
  dot(here, 6, css("--accent"), css("--panel"));
}

function drawDistance() {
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
  polyline(
    [
      [d[3], d[4]],
      [d[6], d[7]],
    ],
    css("--accent"),
    2,
    { dash: true },
  );
  dot([d[3], d[4]], 4, css("--accent"));
  dot([d[6], d[7]], 4, css("--accent"));
  box.innerHTML =
    `<dt>nearest</dt><dd data-test="nearest">${d[0].toFixed(4)}</dd>` +
    `<dt>at s, t</dt><dd>${d[1].toFixed(4)}, ${d[2].toFixed(4)}</dd>` +
    `<dt>Hausdorff</dt><dd data-test="hausdorff">${h === null ? "<span class=\"hint\">…</span>" : h.toFixed(4)}</dd>`;
}

let hausdorffKey = "";
let hausdorffValue: number | null = null;
let hausdorffTimer = 0;

const basis = basisPlot(basisCanvas, {
  curve: () => curve,
  knots: (k) => replace(curve.withKnots(k)),
  param: (u) => {
    const [a, b] = curve.domain();
    t = (u - a) / (b - a);
    $<HTMLInputElement>("t").value = String(t);
  },
  redraw: () => draw(),
  error: (m) => {
    $("error").textContent = m;
  },
});

function drawBasis() {
  basis.draw(curve, {
    at: param(curve, t),
    rational: checked("rational"),
    highlight: picked?.which === 0 ? picked.index : null,
  });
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
  sketch.frame(view.cx, view.cy, view.scale);
  sketch.clear();
  grid();
  if (second) drawCurve(second, 1);
  drawCurve(curve, 0);
  if (checked("show-comb")) drawComb();
  drawParameter();
  drawDistance();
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

// For a test, or a curious reader at the console.
(window as unknown as { __nurbs: unknown }).__nurbs = {
  curve: () => ({
    degree: curve.degree(),
    knots: Array.from(curve.knots()),
    points: Array.from(curve.points()),
    weights: Array.from(curve.weights()),
  }),
  distance: () => (second ? Array.from(curve.distanceTo(second)) : null),
  /** Where control point `i` is on the canvas, in CSS pixels. */
  screen: (i: number) => toScreen(pts(curve.points())[i]),
  /** Where the curve is at share `s` of its domain, in CSS pixels. */
  onCurve: (s: number) => toScreen(pts(curve.eval(param(curve, s)))[0]),
  scene: () => sketch.scene,
  /** Whether the last redraw is on screen yet. */
  settled: () => sketch.settled,
};

return { draw, fit };
}
