import { fileURLToPath } from "node:url";
import { defineConfig } from "vite";

// Cross-origin isolation (needed for SharedArrayBuffer / WASM threads).
// GitHub Pages cannot send these headers, so production uses coi-serviceworker.
const isolation = {
  "Cross-Origin-Opener-Policy": "same-origin",
  "Cross-Origin-Embedder-Policy": "require-corp",
};

export default defineConfig({
  base: "./",
  // Report templates and examples live in the Python package / repo root.
  server: {
    headers: isolation,
    fs: { allow: [fileURLToPath(new URL("..", import.meta.url))] },
    // File events don't reach WSL from Windows drives (/mnt/c); set VITE_POLL=1 there.
    watch: process.env.VITE_POLL ? { usePolling: true, interval: 500 } : undefined,
  },
  preview: { headers: isolation },
  worker: { format: "es" },
  build: {
    target: "es2022",
    rollupOptions: {
      input: {
        main: fileURLToPath(new URL("./index.html", import.meta.url)),
        bench: fileURLToPath(new URL("./bench.html", import.meta.url)),
      },
    },
  },
});
