# EvoGuide browser GREMLIN

This is a static GitHub Pages app. It uses Pyodide to run Python and NumPy in
a module Web Worker; FASTA input is processed locally and is not uploaded.

## Run locally

Serve this directory over HTTP (ES modules and WebAssembly do not work from a
`file://` URL):

```bash
python -m http.server 8000 --directory webapp
```

Open <http://localhost:8000/>.

## Deploy to GitHub Pages

The repository workflow in `.github/workflows/pages.yml` publishes this
directory when code is pushed to `main`. In the repository's **Settings ->
Pages**, select **GitHub Actions** as the build and deployment source.

## Browser limits and method

The optimizer implements the GREMLIN pseudolikelihood objective, gap handling,
sequence reweighting, L2 regularization, and the project's scalar-variance
Adam updates using NumPy. Contact scores use the Frobenius norm, average
product correction, and Box-Cox normalization. It is intended for small,
exploratory alignments, not as a substitute for the full TensorFlow pipeline.

The dense coupling tensor scales as `4 * (columns * 20)^2` bytes, before
temporary arrays and optimizer state; compute grows approximately with
`sequences * columns^2 * iterations`. To avoid likely browser memory and runtime
failures, this app supports up to 96 modeled columns and 1,000 sequences, and
rejects runs over its estimated-compute budget. No alignment data is sent to
GitHub or another service; Pyodide and NumPy are downloaded from the CDN when
the first analysis starts.
