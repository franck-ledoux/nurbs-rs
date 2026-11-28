import { expect, test, type Page } from "@playwright/test";
import { drag, frames, inked, near, open, settle, type Pt } from "./helpers";

type Camera = { alpha: number; beta: number; radius: number };
const screen = (page: Page, i: number, j: number) =>
  page.evaluate(([i, j]) => (window as any).__surfaces.screen(i, j) as Pt, [i, j]);
const onSurface = (page: Page, s: number, t: number) =>
  page.evaluate(([s, t]) => (window as any).__surfaces.onSurface(s, t) as Pt, [s, t]);
const camera = (page: Page) => page.evaluate(() => (window as any).__surfaces.camera() as Camera);
const samples = (page: Page) =>
  Promise.all(
    [
      [0.2, 0.3],
      [0.5, 0.5],
      [0.8, 0.6],
      [0.4, 0.9],
    ].map(([s, t]) => onSurface(page, s, t)),
  );

test("the page opens on a bicubic patch, drawn, with nothing in the console", async ({ page }) => {
  const errors = await open(page, "surfaces");
  await expect(page.getByTestId("s-degree")).toHaveText("3 × 3");
  await expect(page.getByTestId("s-points")).toHaveText("5 × 5");
  for (const p of await samples(page)) expect(await inked(page, "s-view", p)).toBeGreaterThan(0);
  expect(await inked(page, "s-view", [30, 30])).toBe(0);
  expect(errors).toEqual([]);
});

test("on a first visit, the lines are made for the size the view is drawn at", async ({ page }) => {
  await open(page, "curves");
  await page.getByTestId("tab-surfaces").click();
  await settle(page);
  const sizes = await page.evaluate(() => {
    const scene = (window as any).__surfaces.scene();
    const engine = scene.getEngine();
    return {
      drawn: [engine.getRenderWidth(), engine.getRenderHeight()],
      lines: scene.meshes.filter((m: any) => m.name === "line").map((m: any) => m.material.resolution.asArray()),
    };
  });
  expect(sizes.drawn[0]).toBeGreaterThan(300);
  expect(sizes.lines.length).toBeGreaterThan(0);
  for (const r of sizes.lines) expect(r).toEqual(sizes.drawn);
});

test("a dragged control point lands under the pointer, and the camera stays put", async ({ page }) => {
  await open(page, "surfaces");
  const eye = await camera(page);
  const from = await screen(page, 3, 1);
  const to: Pt = [from[0] + 50, from[1] - 40];
  await drag(page, "s-view", from, to);
  near(await screen(page, 3, 1), to);
  expect(await camera(page)).toEqual(eye);
  for (const p of await samples(page)) expect(await inked(page, "s-view", p)).toBeGreaterThan(0);
});

test("a drag never shows a frame with part of the picture missing", async ({ page }) => {
  await open(page, "surfaces");
  const from = await screen(page, 3, 1);
  const seen = await frames(page, "__surfaces", () => drag(page, "s-view", from, [from[0] + 60, from[1] - 50]));
  expect(seen.count).toBeGreaterThan(4);
  expect(seen.missing).toBe(0);
  expect(seen.fewest).toBeGreaterThan(10);
});

test("moving u along its slider never shows a frame with part of the picture missing", async ({ page }) => {
  await open(page, "surfaces");
  const slider = page.getByTestId("s-u");
  const seen = await frames(page, "__surfaces", async () => {
    for (let k = 0; k <= 20; k++) await slider.fill(String(+(0.2 + k * 0.03).toFixed(3)));
  });
  expect(seen.missing).toBe(0);
  expect(seen.fewest).toBeGreaterThan(10);
});

test("dragging away from the points turns the camera", async ({ page }) => {
  await open(page, "surfaces");
  const eye = await camera(page);
  await drag(page, "s-view", [60, 60], [200, 120]);
  const now = await camera(page);
  expect(Math.abs(now.alpha - eye.alpha) + Math.abs(now.beta - eye.beta)).toBeGreaterThan(0.1);
});

test("inserting a knot and elevating the degree leave the surface where it was", async ({ page }) => {
  await open(page, "surfaces");
  const before = await samples(page);
  await page.getByTestId("s-insert-u").click();
  await expect(page.getByTestId("s-points")).toHaveText("6 × 5");
  await page.getByTestId("s-elevate-v").click();
  await expect(page.getByTestId("s-degree")).toHaveText("3 × 4");
  // One more point in v for each of its two spans.
  await expect(page.getByTestId("s-points")).toHaveText("6 × 7");
  (await samples(page)).forEach((p, k) => near(p, before[k], 0.01));
});

test("a torus and a circle over it are exactly one apart", async ({ page }) => {
  await open(page, "surfaces");
  await page.getByTestId("s-preset").selectOption("torus");
  await page.getByTestId("s-second").selectOption("circle");
  await page.locator("#s-offset").fill("0");
  // Radii 2 and 0.7; the circle, of 1.2, is 1.5 above: √(0.8² + 1.5²) − 0.7.
  await expect(page.getByTestId("s-nearest")).toHaveText("1.0000");
  const d = await page.evaluate(() => (window as any).__surfaces.distance() as number[]);
  expect(d[0]).toBeCloseTo(1, 9);
});

test("two spheres: the nearest distance is exact, and the Hausdorff one follows", async ({ page }) => {
  await open(page, "surfaces");
  await page.getByTestId("s-preset").selectOption("sphere");
  await page.getByTestId("s-second").selectOption("sphere");
  // Radius 1.6 at the origin, 0.9 at (2.5, 0, 1.2).
  const exact = Math.hypot(2.5, 1.2) - 1.6 - 0.9;
  await expect(page.getByTestId("s-nearest")).toHaveText(exact.toFixed(4));
  await expect(page.getByTestId("s-hausdorff")).toHaveText(/^\d+\.\d{4}$/);
});
