// Drive bench.html in headless Chrome.
// node e2e/bench.mjs --file <fasta> [--backend cpu|gpu] [--iters N] [--threads T] [--out contacts.csv]
//                    [--preview] [--url http://host:port/ (use a running server)] [--chrome <path>] [--headed]
import { writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright-core";

const arg = (name, dflt) => {
  const i = process.argv.indexOf(`--${name}`);
  return i > 0 ? process.argv[i + 1] : dflt;
};
const root = fileURLToPath(new URL("..", import.meta.url));
const file = arg("file");
if (!file) throw new Error("--file is required");
const usePreview = process.argv.includes("--preview");

const external = arg("url");
let server = null;
if (!external) {
  const { createServer, preview } = await import("vite");
  server = usePreview
    ? await preview({ root, preview: { port: 5199, strictPort: true } })
    : await createServer({ root, server: { port: 5199, strictPort: true }, logLevel: "warn" }).then((s) => s.listen());
}
const base = external ?? "http://localhost:5199/";

const browser = await chromium.launch({
  executablePath: arg("chrome", process.env.CHROME ?? "/usr/bin/google-chrome"),
  headless: !process.argv.includes("--headed"),
  args: arg("chrome-args", process.platform === "win32"
    ? "--enable-unsafe-webgpu --ignore-gpu-blocklist --enable-gpu --use-angle=d3d11"
    : "--enable-unsafe-webgpu --enable-features=Vulkan --ignore-gpu-blocklist --use-angle=vulkan").split(" "),
});
try {
  const page = await browser.newPage();
  page.on("console", (m) => { if (m.type() === "error" || m.type() === "warning") console.error(`[console.${m.type()}] ${m.text()}`); });
  page.on("pageerror", (e) => console.error(`[pageerror] ${e.message}`));
  await page.goto(base + "bench.html");
  console.log(await page.textContent("#env"));
  await page.setInputFiles("#file", file);
  await page.selectOption("#backend", arg("backend", "cpu"));
  await page.fill("#iters", arg("iters", "100"));
  if (arg("threads")) await page.fill("#threads", arg("threads"));
  await page.click("#run");
  let printed = 0;
  for (;;) {
    await page.waitForTimeout(500);
    const lines = (await page.textContent("#log")).split("\n");
    for (; printed < lines.length - 1; printed++) console.log(lines[printed]);
    const status = await page.evaluate(() => window.__bench?.status);
    if (status && status !== "running") break;
  }
  const out = arg("out");
  if (out) writeFileSync(out, await page.evaluate(() => window.__bench?.csv ?? ""));
} finally {
  await browser.close();
  if (server) await (server.close?.() ?? server.httpServer?.close());
}
