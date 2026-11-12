import { loadPyodide } from "https://cdn.jsdelivr.net/pyodide/v0.29.3/full/pyodide.mjs";

const indexURL = "https://cdn.jsdelivr.net/pyodide/v0.29.3/full/";
let pyodidePromise;

async function loadRuntime() {
  if (!pyodidePromise) {
    pyodidePromise = (async () => {
      try {
        self.postMessage({ type: "status", message: "Loading Python runtime…", progress: 0.1 });
        const pyodide = await loadPyodide({ indexURL });
        
        self.postMessage({ type: "status", message: "Loading NumPy…", progress: 0.5 });
        await pyodide.loadPackage("numpy");
        
        self.postMessage({ type: "status", message: "Loading GREMLIN module…", progress: 0.8 });
        const sourceURL = new URL("./gremlin_numpy.py", import.meta.url);
        const response = await fetch(sourceURL);
        if (!response.ok) {
          throw new Error(`Could not load the NumPy GREMLIN module (${response.status}).`);
        }
        pyodide.FS.writeFile("/gremlin_numpy.py", await response.text());
        pyodide.runPython("import sys; sys.path.insert(0, '/')");
        
        self.postMessage({ type: "status", message: "Ready for analysis…", progress: 1 });
        return pyodide;
      } catch (error) {
        self.postMessage({ type: "error", message: error?.message ?? String(error) });
        throw error;
      }
    })();
  }
  return pyodidePromise;
}

self.onmessage = async (event) => {
  if (event.data.type !== "analyze") return;
  const { fasta, config } = event.data;

  try {
    self.postMessage({ type: "status", message: "Loading Python and NumPy…", progress: 0 });
    const pyodide = await loadRuntime();
    self.postMessage({ type: "progress", message: "Preparing the alignment…", fraction: 0.05 });

    pyodide.globals.set("fasta_text", fasta);
    pyodide.globals.set("config_json", JSON.stringify(config));
    pyodide.globals.set("progress_callback", (message, fraction) => {
      self.postMessage({ type: "progress", message, fraction });
    });
    const result = pyodide.runPython(`
import json
import gremlin_numpy
json.dumps(gremlin_numpy.analyze(
    fasta_text,
    json.loads(config_json),
    progress_callback=progress_callback,
))
`);
    self.postMessage({ type: "result", result: JSON.parse(result) });
  } catch (error) {
    self.postMessage({ type: "error", message: error?.message ?? String(error) });
  }
};
