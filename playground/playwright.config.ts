import { defineConfig, devices } from "@playwright/test";

/**
 * The built page, served by `vite preview` on 4174 — not 4173, which is
 * gecko's, so a preview left running there is never the thing tested.
 * Rendered in software (SwiftShader), as in gecko: slower, and the same on
 * any machine.
 */
export default defineConfig({
  testDir: "tests",
  workers: 2,
  retries: process.env.CI ? 1 : 0,
  timeout: 60_000,
  fullyParallel: true,
  forbidOnly: !!process.env.CI,
  reporter: process.env.CI ? "github" : "list",
  webServer: {
    command: "npm run preview",
    url: "http://localhost:4174",
    reuseExistingServer: false,
    timeout: 60_000,
  },
  use: {
    baseURL: "http://localhost:4174",
    // The page marks what a test reaches for with `data-test`.
    testIdAttribute: "data-test",
    trace: "retain-on-failure",
    launchOptions: {
      args: ["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
    },
  },
  projects: [{ name: "chromium", use: { ...devices["Desktop Chrome"], viewport: { width: 1280, height: 800 } } }],
});
