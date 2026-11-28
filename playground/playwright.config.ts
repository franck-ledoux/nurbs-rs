import { defineConfig, devices } from "@playwright/test";

/**
 * The built page, served by `vite preview` on 4174 — not 4173, which is
 * gecko's, so a preview left running there is never the thing tested —
 * or on `NURBS_PORT`, beside a preview of one's own.
 * Rendered in software (SwiftShader), as in gecko: slower, and the same on
 * any machine.
 */
const port = Number(process.env.NURBS_PORT ?? 4174);

export default defineConfig({
  testDir: "tests",
  workers: 2,
  retries: process.env.CI ? 1 : 0,
  timeout: 60_000,
  fullyParallel: true,
  forbidOnly: !!process.env.CI,
  reporter: process.env.CI ? "github" : "list",
  webServer: {
    command: `npx vite preview --port ${port} --strictPort`,
    url: `http://localhost:${port}`,
    reuseExistingServer: false,
    timeout: 60_000,
  },
  use: {
    baseURL: `http://localhost:${port}`,
    // The page marks what a test reaches for with `data-test`.
    testIdAttribute: "data-test",
    trace: "retain-on-failure",
    launchOptions: {
      args: ["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
    },
  },
  projects: [{ name: "chromium", use: { ...devices["Desktop Chrome"], viewport: { width: 1280, height: 800 } } }],
});
