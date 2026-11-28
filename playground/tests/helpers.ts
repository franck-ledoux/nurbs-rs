import { expect, type Page } from "@playwright/test";

export type Pt = [number, number];

/** Open the page on one tab, the module loaded and the first frame drawn. */
export async function open(page: Page, tab: "curves" | "surfaces") {
  const errors: string[] = [];
  page.on("pageerror", (e) => errors.push(e.message));
  page.on("console", (m) => {
    if (m.type() === "error") errors.push(m.text());
  });
  // The tab to open on — once: a reload in the test keeps what it chose.
  await page.addInitScript((mode) => {
    if (sessionStorage.getItem("seeded")) return;
    sessionStorage.setItem("seeded", "1");
    localStorage.setItem("nurbs-mode", mode);
  }, tab);
  await page.goto("/");
  const hook = tab === "curves" ? "__nurbs" : "__surfaces";
  await page.waitForFunction((h) => h in window, hook);
  await settle(page);
  return errors;
}

/** Whatever was drawn last is on the canvas: each view shows a redraw only
 *  once all of it is ready, so wait for that, then for one frame more. */
export async function settle(page: Page) {
  await page.waitForFunction(() => {
    const w = window as any;
    return (w.__nurbs?.settled() ?? true) && (w.__surfaces?.settled() ?? true);
  });
  await page.evaluate(
    () => new Promise<void>((r) => requestAnimationFrame(() => requestAnimationFrame(() => r()))),
  );
}

/**
 * How many pixels of a small square around `at` (CSS pixels on the canvas)
 * differ from the canvas's background: drawn, or not. The WebGL canvas keeps
 * its drawing buffer, so it can be copied onto a 2D one and read.
 */
export async function inked(page: Page, canvas: string, at: Pt, half = 3) {
  await settle(page);
  return page.evaluate(
    ([id, [x, y], h]) => {
      const gl = document.getElementById(id) as HTMLCanvasElement;
      const k = gl.width / gl.getBoundingClientRect().width;
      const c = document.createElement("canvas");
      c.width = gl.width;
      c.height = gl.height;
      const ctx = c.getContext("2d")!;
      ctx.drawImage(gl, 0, 0);
      // The background: the lightest corner, in case a grid line crosses one.
      const corners = [
        [2, 2],
        [c.width - 3, 2],
        [2, c.height - 3],
        [c.width - 3, c.height - 3],
      ].map(([cx, cy]) => ctx.getImageData(cx, cy, 1, 1).data);
      const bg = corners.reduce((a, b) => (b[0] + b[1] + b[2] > a[0] + a[1] + a[2] ? b : a));
      const box = ctx.getImageData(Math.round(x * k) - h, Math.round(y * k) - h, 2 * h + 1, 2 * h + 1).data;
      let n = 0;
      for (let i = 0; i < box.length; i += 4) {
        const d = Math.abs(box[i] - bg[0]) + Math.abs(box[i + 1] - bg[1]) + Math.abs(box[i + 2] - bg[2]);
        // Over 80: the curve and the surface, not the faint grid.
        if (d > 80) n++;
      }
      return n;
    },
    [canvas, at, half] as const,
  );
}

/** Drag with the mouse from one canvas point to another, in steps. */
export async function drag(page: Page, canvas: string, from: Pt, to: Pt, button: "left" | "right" = "left") {
  const box = (await page.locator(`#${canvas}`).boundingBox())!;
  await page.mouse.move(box.x + from[0], box.y + from[1]);
  await page.mouse.down({ button });
  for (let s = 1; s <= 8; s++) {
    await page.mouse.move(box.x + from[0] + ((to[0] - from[0]) * s) / 8, box.y + from[1] + ((to[1] - from[1]) * s) / 8);
  }
  await page.mouse.up({ button });
}

/** Within a pixel: what a pointer event, in whole pixels, can be off by. */
export const near = (a: Pt, b: Pt, tol = 1) => {
  expect(Math.hypot(a[0] - b[0], a[1] - b[1]), `${a} should be at ${b}`).toBeLessThan(tol);
};

/**
 * Over a drag, at every frame drawn: how many meshes were shown but not
 * ready (so missing from the frame), and how few were drawn at all. A
 * redraw shown before its materials are ready flickers.
 */
export async function frames(page: Page, hook: "__nurbs" | "__surfaces", during: () => Promise<void>) {
  await page.evaluate((h) => {
    const w = window as any;
    w.__frames = [];
    w[h].scene().onAfterRenderObservable.add((scene: any) => {
      const shown = scene.meshes.filter((m: any) => m.isVisible);
      w.__frames.push([shown.filter((m: any) => !m.isReady(true)).length, shown.length]);
    });
  }, hook);
  await during();
  const log = await page.evaluate(() => (window as any).__frames as [number, number][]);
  return {
    count: log.length,
    missing: Math.max(0, ...log.map(([n]) => n)),
    fewest: Math.min(...log.map(([, n]) => n)),
  };
}
