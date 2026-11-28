import { expect, test, type Page } from "@playwright/test";
import { drag, frames, inked, near, open, settle, type Pt } from "./helpers";

type Curve = { degree: number; knots: number[]; points: number[]; weights: number[] };
const curve = (page: Page) => page.evaluate(() => (window as any).__nurbs.curve() as Curve);
const screen = (page: Page, i: number) => page.evaluate((i) => (window as any).__nurbs.screen(i) as Pt, i);
const onCurve = (page: Page, s: number) => page.evaluate((s) => (window as any).__nurbs.onCurve(s) as Pt, s);
const samples = (page: Page) => Promise.all([0.1, 0.3, 0.5, 0.7, 0.9].map((s) => onCurve(page, s)));

test("the page opens on a cubic B-spline, drawn, with nothing in the console", async ({ page }) => {
  const errors = await open(page, "curves");
  await expect(page.getByTestId("degree")).toHaveText("3");
  await expect(page.getByTestId("points")).toHaveText("7");
  for (const p of await samples(page)) expect(await inked(page, "view", p)).toBeGreaterThan(0);
  expect(errors).toEqual([]);
});

test("a dragged control point lands under the pointer, and the curve is drawn again", async ({ page }) => {
  await open(page, "curves");
  const from = await screen(page, 3);
  const to: Pt = [from[0] + 60, from[1] + 45];
  await drag(page, "view", from, to);
  near(await screen(page, 3), to);
  // Every line is rebuilt at each step of a drag: still drawn after it.
  for (const p of await samples(page)) expect(await inked(page, "view", p)).toBeGreaterThan(0);
  // And somewhere the curve is not, nothing is.
  expect(await inked(page, "view", [40, 40])).toBe(0);
});

test("a drag never shows a frame with part of the picture missing", async ({ page }) => {
  await open(page, "curves");
  const from = await screen(page, 3);
  const seen = await frames(page, "__nurbs", () => drag(page, "view", from, [from[0] + 80, from[1] + 40]));
  expect(seen.count).toBeGreaterThan(4);
  expect(seen.missing).toBe(0);
  // The grid, the curve, its polygon, the points: never an empty frame.
  expect(seen.fewest).toBeGreaterThan(10);
});

test("inserting a knot adds a point and leaves the curve where it was", async ({ page }) => {
  await open(page, "curves");
  const before = await samples(page);
  await page.getByTestId("insert").click();
  await expect(page.getByTestId("points")).toHaveText("8");
  expect((await curve(page)).knots).toHaveLength(12);
  (await samples(page)).forEach((p, k) => near(p, before[k], 0.01));
});

test("elevating the degree leaves the curve where it was", async ({ page }) => {
  await open(page, "curves");
  const before = await samples(page);
  await page.getByTestId("elevate").click();
  await expect(page.getByTestId("degree")).toHaveText("4");
  (await samples(page)).forEach((p, k) => near(p, before[k], 0.01));
});

test("a knot already there as many times as the degree is refused, and said so", async ({ page }) => {
  await open(page, "curves");
  await page.getByTestId("preset").selectOption("knots");
  const knots = (await curve(page)).knots;
  await page.getByTestId("t").fill("0.6");
  await page.getByTestId("insert").click();
  await expect(page.getByTestId("error")).not.toBeEmpty();
  expect((await curve(page)).knots).toEqual(knots);
});

test("a weight pulls the curve towards its point", async ({ page }) => {
  await open(page, "curves");
  const p = await screen(page, 3);
  const mid = await onCurve(page, 0.5);
  await page.locator("#view").click({ position: { x: p[0], y: p[1] } });
  await page.getByTestId("weight-slider").fill("2");
  await expect(page.getByTestId("weight")).toHaveText("4.000");
  expect((await curve(page)).weights[3]).toBe(4);
  const after = await onCurve(page, 0.5);
  expect(Math.hypot(after[0] - p[0], after[1] - p[1])).toBeLessThan(Math.hypot(mid[0] - p[0], mid[1] - p[1]));
});

test("the distance between two circles is the exact one", async ({ page }) => {
  await open(page, "curves");
  await page.getByTestId("preset").selectOption("circle");
  await page.getByTestId("second").check();
  // A circle of 1.5 at the origin, one of 0.8 at (0.5, 2.6).
  const exact = Math.hypot(0.5, 2.6) - 1.5 - 0.8;
  const d = await page.evaluate(() => (window as any).__nurbs.distance() as number[]);
  expect(d[0]).toBeCloseTo(exact, 9);
  await expect(page.getByTestId("distance")).toContainText(exact.toFixed(4));
});

test("the tab shown is remembered", async ({ page }) => {
  await open(page, "curves");
  await page.getByTestId("tab-surfaces").click();
  await expect(page.locator("#surfaces")).toBeVisible();
  await page.reload();
  await expect(page.locator("#surfaces")).toBeVisible();
  await expect(page.locator("#curves")).toBeHidden();
  await settle(page);
});
