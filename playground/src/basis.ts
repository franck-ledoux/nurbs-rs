// The basis functions of a curve, plotted over its parameter, with its
// knots under the axis — stacked by multiplicity, the interior ones there
// to be dragged — and the parameter being looked at. Shared by the curve
// page and by each direction of the surface page, where the curve is an
// iso-curve and its knots are the surface's in that direction.

import type { NurbsCurve } from "./pkg/nurbs";

/** A colour per control point, the same in a view and in its basis plot. */
export function hue(i: number, n: number) {
  return `hsl(${Math.round((i * 360) / Math.max(n, 1) + 200) % 360} 70% 50%)`;
}

export const css = (name: string) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();

/** A canvas sized to the screen's pixels, drawn on in CSS pixels. */
export function size(c: HTMLCanvasElement) {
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

export interface BasisOptions {
  /** The parameter being looked at, in the curve's own domain. */
  at: number;
  rational: boolean;
  /** A control point to draw thicker. */
  highlight: number | null;
}

export interface BasisHooks {
  /** The curve whose basis is drawn, as it is now. */
  curve(): NurbsCurve;
  /** The knot vector after a drag; throws if the library refuses it. */
  knots(knots: Float64Array): void;
  /** A click on the plot, away from a knot: the parameter there. */
  param(u: number): void;
  /** Redraw everything — the plot included — after a change. */
  redraw(): void;
  /** Say why a change was refused, or nothing. */
  error(message: string): void;
}

export interface BasisPlot {
  draw(curve: NurbsCurve, options: BasisOptions): void;
}

export function basisPlot(canvas: HTMLCanvasElement, hooks: BasisHooks): BasisPlot {
  let marks: { index: number; x: number; y: number }[] = [];
  let scale = { a: 0, b: 1, X0: 0, X1: 1 };
  let dragging: number | null = null;

  const interior = (c: NurbsCurve, i: number) => {
    const p = c.degree();
    return i > p && i < c.knots().length - p - 1;
  };
  const toParam = (sx: number) => {
    const { a, b, X0, X1 } = scale;
    return a + ((sx - X0) / (X1 - X0)) * (b - a);
  };

  canvas.addEventListener("pointerdown", (e) => {
    const r = canvas.getBoundingClientRect();
    const sx = e.clientX - r.left;
    const sy = e.clientY - r.top;
    const c = hooks.curve();
    const hit = marks
      .filter((m) => interior(c, m.index))
      .map((m) => ({ m, d: Math.hypot(m.x - sx, m.y - sy) }))
      .filter(({ d }) => d < 9)
      .sort((x, y) => x.d - y.d)[0];
    if (hit) {
      dragging = hit.m.index;
      canvas.setPointerCapture(e.pointerId);
    } else {
      const { a, b } = scale;
      hooks.param(Math.min(Math.max(toParam(sx), a), b));
      hooks.redraw();
    }
  });

  canvas.addEventListener("pointermove", (e) => {
    if (dragging === null) return;
    const r = canvas.getBoundingClientRect();
    const knots = Array.from(hooks.curve().knots());
    const i = dragging;
    // Held between its neighbours: knots never pass each other.
    knots[i] = Math.min(Math.max(toParam(e.clientX - r.left), knots[i - 1]), knots[i + 1]);
    try {
      hooks.knots(new Float64Array(knots));
      hooks.error("");
    } catch (err) {
      // A knot more times than the degree: refused, and the drag stops.
      hooks.error(err instanceof Error ? err.message : String(err));
    }
    hooks.redraw();
  });

  canvas.addEventListener("pointerup", () => {
    dragging = null;
  });

  return {
    draw(curve, { at, rational, highlight }) {
      const { ctx, w, h } = size(canvas);
      ctx.clearRect(0, 0, w, h);
      const [a, b] = curve.domain();
      const n = curve.points().length / 3;
      const count = 300;
      const values = curve.basis(count, rational);
      const pad = { l: 12, r: 12, t: 10, b: 30 };
      const X = (u: number) => pad.l + ((u - a) / (b - a)) * (w - pad.l - pad.r);
      const Y = (v: number) => pad.t + (1 - v) * (h - pad.t - pad.b);
      ctx.strokeStyle = css("--line");
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(pad.l, Y(0));
      ctx.lineTo(w - pad.r, Y(0));
      ctx.stroke();
      for (let i = 0; i < n; i++) {
        ctx.strokeStyle = hue(i, n);
        ctx.lineWidth = highlight === i ? 3 : 1.5;
        ctx.beginPath();
        for (let s = 0; s < count; s++) {
          const u = a + ((b - a) * s) / (count - 1);
          const v = values[s * n + i];
          if (s === 0) ctx.moveTo(X(u), Y(v));
          else ctx.lineTo(X(u), Y(v));
        }
        ctx.stroke();
      }
      const knots = Array.from(curve.knots());
      const seen = new Map<number, number>();
      marks = [];
      knots.forEach((k, i) => {
        const level = seen.get(k) ?? 0;
        seen.set(k, level + 1);
        const x = X(Math.min(Math.max(k, a), b));
        const y = Y(0) + 8 + level * 7;
        ctx.fillStyle = interior(curve, i) ? css("--fg") : css("--dim");
        ctx.beginPath();
        ctx.moveTo(x, y - 4);
        ctx.lineTo(x - 4, y + 3);
        ctx.lineTo(x + 4, y + 3);
        ctx.closePath();
        ctx.fill();
        marks.push({ index: i, x, y });
      });
      ctx.strokeStyle = css("--accent");
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(X(at), pad.t);
      ctx.lineTo(X(at), Y(0));
      ctx.stroke();
      scale = { a, b, X0: pad.l, X1: w - pad.r };
    },
  };
}
