// Message-passing Web Worker runner for CPU-intensive ReNMR jobs.
// Works on both GitHub Pages (HTTP) and single-file offline ReNMR.html (file://)
// without requiring SharedArrayBuffer or COOP/COEP headers.

let readyPromise = null;
let active = null;
let cancelledUpTo = 0;

function decodeBase64(b64) {
  const raw = atob(b64);
  const bytes = new Uint8Array(raw.length);
  for (let i = 0; i < raw.length; i++) {
    bytes[i] = raw.charCodeAt(i);
  }
  return bytes;
}

function makeWorkerBlobUrl(glueSource) {
  const driver =
    `\n;self.onmessageerror = () => {\n` +
    `  self.postMessage({ ok: false, error: "Background worker received an unreadable request." });\n` +
    `};\n` +
    `self.onmessage = async (event) => {\n` +
    `  try {\n` +
    `    const { module, payload } = event.data;\n` +
    `    await wasm_bindgen({ module_or_path: module });\n` +
    `    const out = wasm_bindgen.run_job(payload);\n` +
    `    const copy = new Uint8Array(out);\n` +
    `    self.postMessage({ ok: true, out: copy }, [copy.buffer]);\n` +
    `  } catch (error) {\n` +
    `    const message = error instanceof WebAssembly.RuntimeError\n` +
    `      ? "Background calculation aborted unexpectedly."\n` +
    `      : String((error && error.message) || error);\n` +
    `    self.postMessage({ ok: false, error: message });\n` +
    `  }\n` +
    `};\n`;
  return URL.createObjectURL(
    new Blob([glueSource, driver], { type: "text/javascript" })
  );
}

async function ensureWorkerAssets() {
  if (!readyPromise) {
    readyPromise = (async () => {
      if (
        typeof globalThis.__RENMR_WORKER_GLUE__ === "string" &&
        typeof globalThis.__RENMR_WORKER_WASM__ === "string"
      ) {
        const bytes = decodeBase64(globalThis.__RENMR_WORKER_WASM__);
        const module = await WebAssembly.compile(bytes);
        const blobUrl = makeWorkerBlobUrl(globalThis.__RENMR_WORKER_GLUE__);
        return { module, blobUrl };
      }
      const base = new URL("./pkg/worker/", document.baseURI);
      const [glueResp, wasmResp] = await Promise.all([
        fetch(new URL("renmr_worker.js", base)),
        fetch(new URL("renmr_worker_bg.wasm", base)),
      ]);
      if (!glueResp.ok || !wasmResp.ok) {
        throw new Error("Could not load ReNMR background worker assets.");
      }
      const [glueSource, wasmBytes] = await Promise.all([
        glueResp.text(),
        wasmResp.arrayBuffer(),
      ]);
      const module = await WebAssembly.compile(wasmBytes);
      const blobUrl = makeWorkerBlobUrl(glueSource);
      return { module, blobUrl };
    })().catch((err) => {
      readyPromise = null;
      throw err;
    });
  }
  return readyPromise;
}

export function cancelWorker(jobId) {
  const id = Number(jobId) || 0;
  if (id > cancelledUpTo) {
    cancelledUpTo = id;
  }
  if (active && active.id <= id) {
    const prev = active;
    active = null;
    try {
      prev.worker.terminate();
    } catch (_) {}
    prev.reject(new Error("Cancelled"));
  }
}

export async function runWorker(jobId, payload) {
  // Copy out of WASM linear memory synchronously before any await so memory
  // growth while loading worker assets cannot detach the incoming view.
  const owned = new Uint8Array(payload);
  const id = Number(jobId) || 0;
  if (id <= cancelledUpTo) {
    throw new Error("Cancelled");
  }
  if (active) {
    cancelWorker(active.id);
  }
  const { module, blobUrl } = await ensureWorkerAssets();
  if (id <= cancelledUpTo) {
    throw new Error("Cancelled");
  }
  return await new Promise((resolve, reject) => {
    const worker = new Worker(blobUrl);
    const entry = { id, worker, reject };
    active = entry;
    const cleanup = () => {
      if (active === entry) {
        active = null;
      }
      try {
        worker.terminate();
      } catch (_) {}
    };
    worker.onmessage = (event) => {
      cleanup();
      const msg = event.data;
      if (msg && msg.ok && msg.out instanceof Uint8Array) {
        resolve(msg.out);
      } else {
        reject(new Error((msg && msg.error) || "Background worker failed."));
      }
    };
    worker.onerror = (event) => {
      cleanup();
      reject(new Error(event.message || "Background worker crashed."));
    };
    worker.onmessageerror = () => {
      cleanup();
      reject(new Error("Background worker returned an unreadable message."));
    };
    try {
      worker.postMessage({ module, payload: owned }, [owned.buffer]);
    } catch (err) {
      cleanup();
      reject(err);
    }
  });
}
