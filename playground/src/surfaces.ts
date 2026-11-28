// The surface page: a tensor-product surface to turn round and pull about,
// with what a course says about it drawn on top — the control net, the
// curves at its knots, the frame at a point, the two curve evaluations a
// point of a surface is — and what the library can do to it: insert a knot
// or elevate the degree in either direction, measure how far it is from a
// sphere or a circle.

import { NurbsCurve, NurbsSurface } from "./pkg/nurbs";
import { ArcRotateCamera } from "@babylonjs/core/Cameras/arcRotateCamera";
import { Vector3 } from "@babylonjs/core/Maths/math.vector";
import { basisPlot, css, hue } from "./basis";
import { Sketch, type V3 } from "./sketch";

export function startSurfaces() {
  const $ = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
  const checked = (id: string) => $<HTMLInputElement>(id).checked;
  const canvas = $<HTMLCanvasElement>("s-view");
  const sketch = new Sketch(canvas, "orbit");
  const camera = sketch.camera as ArcRotateCamera;

  let surf: NurbsSurface = preset("patch");
  let second: NurbsSurface | NurbsCurve | null = null;
  let picked: { i: number; j: number } | null = null;
  /** The parameters looked at, as shares of each domain. */
  let su = 0.35;
  let sv = 0.6;

  function replace(next: NurbsSurface) {
    if (next !== surf) surf.free();
    surf = next;
  }

  function attempt(f: () => void) {
    try {
      f();
      $("s-error").textContent = "";
    } catch (e) {
      $("s-error").textContent = e instanceof Error ? e.message : String(e);
    }
    draw();
  }

  // --- presets ----------------------------------------------------------------

  function preset(name: string): NurbsSurface {
    switch (name) {
      case "saddle": {
        // Four corners, degree one each way: a hyperbolic paraboloid —
        // straight lines both ways, and curved all the same.
        const k = new Float64Array([0, 0, 1, 1]);
        const points = [-2, -2, 1, -2, 2, -1, 2, -2, -1, 2, 2, 1];
        return new NurbsSurface(1, 1, k, k, 2, new Float64Array(points), new Float64Array(4).fill(1));
      }
      case "sphere":
        return NurbsSurface.sphere(1.6);
      case "cylinder":
        return NurbsSurface.cylinder(1.2, 3);
      case "cone":
        return NurbsSurface.cone(1.6, 0.4, 3);
      case "torus":
        return NurbsSurface.torus(2, 0.7);
      default: {
        // A bicubic patch on a 5 × 5 net, gently waved.
        const n = 5;
        const points: number[] = [];
        for (let i = 0; i < n; i++) {
          for (let j = 0; j < n; j++) {
            const x = -2 + i;
            const y = -2 + j;
            points.push(x, y, 0.8 * Math.sin(x * 0.9) * Math.cos(y * 0.8));
          }
        }
        const k = new Float64Array([0, 0, 0, 0, 0.5, 1, 1, 1, 1]);
        return new NurbsSurface(3, 3, k, k, n, new Float64Array(points), new Float64Array(n * n).fill(1));
      }
    }
  }

  // --- helpers ----------------------------------------------------------------

  const triples = (flat: Float64Array): V3[] => {
    const out: V3[] = [];
    for (let i = 0; i + 2 < flat.length; i += 3) out.push([flat[i], flat[i + 1], flat[i + 2]]);
    return out;
  };

  const params = (): [number, number] => {
    const [a, b, c, d] = surf.domain();
    return [a + (b - a) * su, c + (d - c) * sv];
  };

  // --- drawing ----------------------------------------------------------------

  const N = 48;

  /** A surface as a mesh, with a checkerboard of its parameters if asked. */
  function shaded(s: NurbsSurface, base: string, checker: boolean) {
    const grid = triples(s.sample(N, N));
    const cells = (i: number, j: number) =>
      checker && (Math.floor((i * 8) / (N - 1)) + Math.floor((j * 8) / (N - 1))) % 2 ? 0.75 : 1;
    sketch.surface(grid, N, N, base, cells);
  }

  function distinctInterior(knots: Float64Array, p: number) {
    const inner = Array.from(knots).slice(p + 1, knots.length - p - 1);
    return [...new Set(inner)];
  }

  function draw() {
    sketch.clear();
    shaded(surf, css("--shade"), checked("s-checker"));
    if (second instanceof NurbsSurface) shaded(second, css("--shade2"), false);
    if (second instanceof NurbsCurve) sketch.line(triples(second.sample(200)), { color: css("--second"), width: 3 });

    const [deg, degV] = surf.degree();
    // The curves at the knots, where the surface's pieces meet: on the
    // surface, hidden where it hides them.
    if (checked("s-knots")) {
      const along = (knots: number[], iso: (k: number) => NurbsCurve) =>
        knots.map((k) => {
          const c = iso(k);
          const points = triples(c.sample(80));
          c.free();
          return points;
        });
      sketch.lines(
        along(distinctInterior(surf.knotsU(), deg), (k) => surf.isoV(k)),
        { color: css("--curve"), width: 2 },
      );
      sketch.lines(
        along(distinctInterior(surf.knotsV(), degV), (k) => surf.isoU(k)),
        { color: css("--accent"), width: 2 },
      );
    }

    // The control net, over everything.
    const [nu, nv] = surf.counts();
    const net = triples(surf.points());
    if (checked("s-net")) {
      const rows: V3[][] = [];
      for (let i = 0; i < nu; i++) rows.push(net.slice(i * nv, (i + 1) * nv));
      for (let j = 0; j < nv; j++) rows.push(Array.from({ length: nu }, (_, i) => net[i * nv + j]));
      sketch.lines(rows, { color: css("--dim"), width: 1, onTop: true, alpha: 0.55 });
      net.forEach((p, k) => {
        const i = Math.floor(k / nv);
        const j = k % nv;
        const isPicked = picked?.i === i && picked.j === j;
        sketch.dot(p, isPicked ? 6 : 4, hue(i, nu), isPicked ? css("--fg") : undefined);
      });
    }

    // The point at (u, v), and how it is worked out.
    const [u, v] = params();
    if (checked("s-steps")) {
      // First step: every column of the net, evaluated at u, is a control
      // point of the curve of constant u. Second: that curve at v.
      const iso = surf.isoV(u);
      const polygon = triples(iso.points());
      sketch.line(polygon, { color: css("--deboor"), width: 1.8, dash: true, onTop: true });
      for (const p of polygon) sketch.dot(p, 3.5, css("--deboor"));
      sketch.line(triples(iso.sample(120)), { color: css("--deboor"), width: 3 });
      iso.free();
      const other = surf.isoU(v);
      sketch.line(triples(other.sample(120)), { color: css("--deboor"), width: 2, alpha: 0.5 });
      other.free();
    }
    const frame = surf.frame(u, v);
    const here: V3 = [frame[0], frame[1], frame[2]];
    if (checked("s-frame")) {
      const n = surf.normal(u, v);
      const arrow = (d: V3, len: number, color: string) => {
        const l = Math.hypot(d[0], d[1], d[2]) || 1;
        const tip: V3 = [here[0] + (d[0] / l) * len, here[1] + (d[1] / l) * len, here[2] + (d[2] / l) * len];
        sketch.line([here, tip], { color, width: 3, onTop: true });
      };
      arrow([frame[3], frame[4], frame[5]], 0.9, css("--curve"));
      arrow([frame[6], frame[7], frame[8]], 0.9, css("--accent"));
      arrow([n[0], n[1], n[2]], 1.2, css("--fg"));
    }
    sketch.dot(here, 6, css("--accent"), css("--panel"));

    drawDistance();
    drawBases();
    drawFacts();
  }

  let hausdorffKey = "";
  let hausdorffValue: number | null = null;
  let hausdorffTimer = 0;

  function drawDistance() {
    const box = $("s-distance");
    if (!second) {
      box.innerHTML = "";
      return;
    }
    let d: Float64Array;
    let text: string;
    if (second instanceof NurbsSurface) {
      d = surf.distanceTo(second);
      text = `<dt>at u, v</dt><dd>${d[1].toFixed(3)}, ${d[2].toFixed(3)}</dd>`;
      // The Hausdorff distance of two surfaces projects hundreds of points:
      // worked out once things have stopped moving.
      const key = Array.from(surf.points()).join() + Array.from(surf.weights()).join() + Array.from(second.points()).join();
      if (key !== hausdorffKey) {
        hausdorffKey = key;
        hausdorffValue = null;
        clearTimeout(hausdorffTimer);
        hausdorffTimer = window.setTimeout(() => {
          if (!(second instanceof NurbsSurface)) return;
          hausdorffValue = surf.hausdorffTo(second, 12);
          draw();
        }, 200);
      }
      text +=
        `<dt>Hausdorff</dt><dd data-test="s-hausdorff">` +
        (hausdorffValue === null ? `<span class="hint">…</span>` : hausdorffValue.toFixed(4)) +
        `</dd>`;
    } else {
      d = surf.distanceToCurve(second);
      text = `<dt>at u, v; t</dt><dd>${d[1].toFixed(3)}, ${d[2].toFixed(3)}; ${d[3].toFixed(3)}</dd>`;
    }
    const n = d.length;
    const a: V3 = [d[n - 6], d[n - 5], d[n - 4]];
    const b: V3 = [d[n - 3], d[n - 2], d[n - 1]];
    sketch.line([a, b], { color: css("--accent"), width: 2.5, dash: true, onTop: true });
    sketch.dot(a, 4, css("--accent"));
    sketch.dot(b, 4, css("--accent"));
    box.innerHTML = `<dt>nearest</dt><dd data-test="s-nearest">${d[0].toFixed(4)}</dd>` + text;
  }

  // The basis in each direction is the basis of an iso-curve running that
  // way: the curve of constant v has the surface's knots in u, and so on.
  let alongU: NurbsCurve | null = null;
  let alongV: NurbsCurve | null = null;
  const plotU = basisPlot($<HTMLCanvasElement>("s-basis-u"), {
    curve: () => alongU!,
    knots: (k) => replace(surf.withKnots(0, k)),
    param: (x) => {
      const [a, b] = surf.domain();
      su = (x - a) / (b - a);
      $<HTMLInputElement>("s-u").value = String(su);
    },
    redraw: () => draw(),
    error: (m) => {
      $("s-error").textContent = m;
    },
  });
  const plotV = basisPlot($<HTMLCanvasElement>("s-basis-v"), {
    curve: () => alongV!,
    knots: (k) => replace(surf.withKnots(1, k)),
    param: (x) => {
      const [, , c, d] = surf.domain();
      sv = (x - c) / (d - c);
      $<HTMLInputElement>("s-v").value = String(sv);
    },
    redraw: () => draw(),
    error: (m) => {
      $("s-error").textContent = m;
    },
  });

  function drawBases() {
    const [u, v] = params();
    alongU?.free();
    alongV?.free();
    alongU = surf.isoU(v);
    alongV = surf.isoV(u);
    const rational = checked("s-rational");
    plotU.draw(alongU, { at: u, rational, highlight: picked?.i ?? null });
    plotV.draw(alongV, { at: v, rational, highlight: picked?.j ?? null });
  }

  function knotText(knots: Float64Array) {
    const groups: [number, number][] = [];
    for (const k of knots) {
      const last = groups[groups.length - 1];
      if (last && last[0] === k) last[1]++;
      else groups.push([k, 1]);
    }
    return (
      "{ " +
      groups.map(([k, m]) => `${+k.toFixed(3)}${m > 1 ? `<span class="mult"><sup>×${m}</sup></span>` : ""}`).join(", ") +
      " }"
    );
  }

  function drawFacts() {
    const [p, q] = surf.degree();
    const [nu, nv] = surf.counts();
    const [u, v] = params();
    $("s-facts").innerHTML =
      `<dt>degree</dt><dd data-test="s-degree">${p} × ${q}</dd>` +
      `<dt>control points</dt><dd data-test="s-points">${nu} × ${nv}</dd>`;
    $("s-knot-vector").innerHTML = `U = ${knotText(surf.knotsU())}<br>V = ${knotText(surf.knotsV())}`;
    $("s-u-value").textContent = u.toFixed(3);
    $("s-v-value").textContent = v.toFixed(3);
  }

  function drawSelected() {
    const box = $("s-selected");
    if (!picked) {
      box.innerHTML = `<h2>Control point</h2><p class="hint">Click a control point to weigh it; drag it to move it in the plane of the screen.</p>`;
      return;
    }
    const nv = surf.counts()[1];
    const k = picked.i * nv + picked.j;
    const w = surf.weights()[k];
    box.innerHTML =
      `<h2>Control point ${picked.i}, ${picked.j}</h2>` +
      `<dl class="facts"><dt>weight</dt><dd data-test="s-weight">${w.toFixed(3)}</dd></dl>` +
      `<label class="slider">weight <input type="range" id="s-weight" min="-2" max="2" step="0.01" value="${Math.log2(w)}" /></label>`;
    $<HTMLInputElement>("s-weight").addEventListener("input", (e) => {
      if (!picked) return;
      const value = 2 ** Number((e.target as HTMLInputElement).value);
      attempt(() => replace(surf.withWeight(picked!.i, picked!.j, value)));
      const label = box.querySelector('[data-test="s-weight"]');
      if (label) label.textContent = value.toFixed(3);
    });
  }

  function fit() {
    const points = triples(surf.points());
    if (second) points.push(...triples(second.points()));
    const lo = [Infinity, Infinity, Infinity];
    const hi = [-Infinity, -Infinity, -Infinity];
    for (const p of points) {
      for (let k = 0; k < 3; k++) {
        lo[k] = Math.min(lo[k], p[k]);
        hi[k] = Math.max(hi[k], p[k]);
      }
    }
    camera.target = new Vector3((lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, (lo[2] + hi[2]) / 2);
    camera.radius = Math.max(Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) * 1.4, 2);
  }

  // --- pointer ----------------------------------------------------------------

  // A control point is dragged in the plane through it square to the eye;
  // anywhere else the camera turns, pans and zooms as Babylon's own does.
  // Caught before the camera sees the press, so a press on a point does not
  // turn the view as well.
  let dragging: { i: number; j: number; through: V3 } | null = null;

  canvas.addEventListener(
    "pointerdown",
    (e) => {
      if (!checked("s-net") || e.button !== 0) return;
      const r = canvas.getBoundingClientRect();
      const sx = e.clientX - r.left;
      const sy = e.clientY - r.top;
      const nv = surf.counts()[1];
      let best: { k: number; d: number } | null = null;
      triples(surf.points()).forEach((p, k) => {
        const [x, y] = sketch.project(p);
        const d = Math.hypot(x - sx, y - sy);
        if (d < 9 && (!best || d < best.d)) best = { k, d };
      });
      if (!best) return;
      const { k } = best;
      picked = { i: Math.floor(k / nv), j: k % nv };
      dragging = { ...picked, through: triples(surf.points())[k] };
      camera.detachControl();
      canvas.setPointerCapture(e.pointerId);
      e.stopPropagation();
      drawSelected();
      draw();
    },
    { capture: true },
  );

  canvas.addEventListener("pointermove", (e) => {
    if (!dragging) return;
    const r = canvas.getBoundingClientRect();
    const to = sketch.dragTo(e.clientX - r.left, e.clientY - r.top, dragging.through);
    if (!to) return;
    replace(surf.withPoint(dragging.i, dragging.j, to[0], to[1], to[2]));
    draw();
  });

  const release = () => {
    if (!dragging) return;
    dragging = null;
    camera.attachControl(canvas, true);
  };
  canvas.addEventListener("pointerup", release);
  canvas.addEventListener("pointercancel", release);

  // --- controls ---------------------------------------------------------------

  $<HTMLSelectElement>("s-preset").addEventListener("change", (e) => {
    picked = null;
    replace(preset((e.target as HTMLSelectElement).value));
    fit();
    drawSelected();
    draw();
  });

  $<HTMLInputElement>("s-u").addEventListener("input", (e) => {
    su = Number((e.target as HTMLInputElement).value);
    draw();
  });
  $<HTMLInputElement>("s-v").addEventListener("input", (e) => {
    sv = Number((e.target as HTMLInputElement).value);
    draw();
  });

  $("s-insert-u").addEventListener("click", () => attempt(() => replace(surf.insertKnotU(params()[0]))));
  $("s-insert-v").addEventListener("click", () => attempt(() => replace(surf.insertKnotV(params()[1]))));
  $("s-elevate-u").addEventListener("click", () => attempt(() => replace(surf.elevateU(1))));
  $("s-elevate-v").addEventListener("click", () => attempt(() => replace(surf.elevateV(1))));

  function placeSecond() {
    second?.free();
    second = null;
    const kind = $<HTMLSelectElement>("s-second").value;
    const offset = Number($<HTMLInputElement>("s-offset").value);
    if (kind === "sphere") {
      const ball = NurbsSurface.sphere(0.9);
      second = ball.moved(offset, 0, 1.2);
      ball.free();
    } else if (kind === "circle") {
      const ring = NurbsCurve.circle(0, 0, 1.2);
      second = ring.moved(offset, 0, 1.5);
      ring.free();
    }
  }

  $<HTMLSelectElement>("s-second").addEventListener("change", () => {
    placeSecond();
    fit();
    draw();
  });
  $<HTMLInputElement>("s-offset").addEventListener("input", () => {
    placeSecond();
    draw();
  });

  for (const id of ["s-net", "s-knots", "s-steps", "s-frame", "s-checker", "s-rational"]) {
    $(id).addEventListener("input", () => draw());
  }

  window.addEventListener("resize", () => draw());
  fit();
  drawSelected();

  // For a test, or a curious reader at the console.
  (window as unknown as { __surfaces: unknown }).__surfaces = {
    surface: () => ({
      degree: Array.from(surf.degree()),
      counts: Array.from(surf.counts()),
      knotsU: Array.from(surf.knotsU()),
      knotsV: Array.from(surf.knotsV()),
      weights: Array.from(surf.weights()),
    }),
    /** Where control point `(i, j)` is on the canvas, in CSS pixels. */
    screen: (i: number, j: number) => sketch.project(triples(surf.points())[i * surf.counts()[1] + j]),
    points: () => Array.from(surf.points()),
    /** Where the surface is at shares `s`, `t` of its domain, in CSS pixels. */
    onSurface: (s: number, t: number) => {
      const [a, b, c, d] = surf.domain();
      const p = surf.eval(a + (b - a) * s, c + (d - c) * t);
      return sketch.project([p[0], p[1], p[2]]);
    },
    camera: () => ({ alpha: camera.alpha, beta: camera.beta, radius: camera.radius }),
    scene: () => sketch.scene,
    /** Whether the last redraw is on screen yet. */
    settled: () => sketch.settled,
    distance: () =>
      second === null
        ? null
        : Array.from(second instanceof NurbsSurface ? surf.distanceTo(second) : surf.distanceToCurve(second)),
  };

  return { draw, fit };
}
