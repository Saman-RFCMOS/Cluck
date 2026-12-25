import { useEffect, useState } from "react";

interface RuntimeProbe {
  crossOriginIsolated: boolean;
  sharedArrayBuffer: boolean;
  wasmSimd: boolean;
  webGpu: string;
  cores: number;
  stackupStatus: string;
}

function detectWasmSimd(): boolean {
  try {
    // Minimal valid WASM module containing a v128.const SIMD instruction
    const bytes = new Uint8Array([
      0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 10,
      1, 8, 0, 65, 0, 253, 15, 253, 98, 11,
    ]);
    return WebAssembly.validate(bytes);
  } catch {
    return false;
  }
}

export function App() {
  const [probe, setProbe] = useState<RuntimeProbe | null>(null);

  useEffect(() => {
    (async () => {
      let webGpu = "unavailable (will use WASM SIMD fallback)";
      const nav = navigator as Navigator & {
        gpu?: { requestAdapter: () => Promise<{ name?: string } | null> };
      };
      if (nav.gpu) {
        try {
          const adapter = await nav.gpu.requestAdapter();
          webGpu = adapter ? "available" : "no adapter";
        } catch {
          webGpu = "blocked";
        }
      }

      let stackupStatus = "failed";
      try {
        const res = await fetch(`${import.meta.env.BASE_URL}data/SG13G2_300um.xml`);
        const text = await res.text();
        stackupStatus =
          res.ok && text.includes("TopMetal2")
            ? `loaded (${text.length} bytes)`
            : `HTTP ${res.status}`;
      } catch (e) {
        stackupStatus = String(e);
      }

      setProbe({
        crossOriginIsolated: window.crossOriginIsolated,
        sharedArrayBuffer: typeof SharedArrayBuffer !== "undefined",
        wasmSimd: detectWasmSimd(),
        webGpu,
        cores: navigator.hardwareConcurrency || 1,
        stackupStatus,
      });
    })();
  }, []);

  return (
    <main style={{ maxWidth: 760, margin: "48px auto", padding: "0 20px" }}>
      <h1 style={{ marginBottom: 4 }}>Cluck — IHP SG13G2 Web EM Extractor</h1>
      <p style={{ color: "#94a3b8", marginTop: 0 }}>
        Stage 1 Runtime &amp; Stackup Verification Probe
      </p>

      <section
        style={{
          background: "#111936",
          border: "1px solid #24325c",
          borderRadius: 10,
          padding: 20,
          marginTop: 24,
        }}
      >
        <h2 style={{ marginTop: 0, fontSize: 16 }}>Browser Compute Diagnostics</h2>
        {!probe ? (
          <p>Probing browser capabilities…</p>
        ) : (
          <table style={{ width: "100%", borderCollapse: "collapse" }}>
            <tbody>
              {[
                ["Cross-Origin Isolated (COOP/COEP)", String(probe.crossOriginIsolated)],
                ["SharedArrayBuffer (WASM Threads)", String(probe.sharedArrayBuffer)],
                ["WebAssembly SIMD128", String(probe.wasmSimd)],
                ["WebGPU Compute", probe.webGpu],
                ["CPU Logical Cores", String(probe.cores)],
                ["SG13G2_300um.xml Asset", probe.stackupStatus],
              ].map(([k, v]) => (
                <tr key={k} style={{ borderBottom: "1px solid #1e294d" }}>
                  <td style={{ padding: "8px 0", color: "#94a3b8" }}>{k}</td>
                  <td style={{ padding: "8px 0", textAlign: "right", fontWeight: 600 }}>
                    {v}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        )}
      </section>
    </main>
  );
}
