import { useCallback, useEffect, useRef, useState } from "react";
import { MeshViewer3D } from "./components/MeshViewer3D";
import { RfPlots, SmithChart } from "./components/RfPlots";
import type {
  BenchmarkName,
  GreensMode,
  LutInfo,
  MeshGeometry,
  MeshQuality,
  MeshStats,
  PointExport,
  SweepExport,
  SweepSummary,
  TouchstoneFmt,
  WorkerRequest,
  WorkerResponse,
} from "./types";

interface RuntimeProbe {
  crossOriginIsolated: boolean;
  sharedArrayBuffer: boolean;
  wasmSimd: boolean;
  webGpu: string;
  cores: number;
  stackupStatus: string;
  lutStatus: string;
}

const BENCHMARKS: Array<{ id: BenchmarkName; label: string; hint: string }> = [
  { id: "ind2t", label: "ind2t", hint: "2T Spiral (SRF)" },
  { id: "ind1t", label: "ind1t", hint: "1T Octagonal" },
  { id: "txline", label: "txline", hint: "Shorted U-Stub" },
  { id: "bar", label: "bar", hint: "200 µm Bar" },
];

function detectWasmSimd(): boolean {
  try {
    const bytes = new Uint8Array([
      0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 10,
      1, 8, 0, 65, 0, 253, 15, 253, 98, 11,
    ]);
    return WebAssembly.validate(bytes);
  } catch {
    return false;
  }
}

function downloadBlob(filename: string, data: BlobPart, mime: string) {
  const blob = new Blob([data], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function computePartialSummary(pts: PointExport[]): SweepSummary | null {
  if (pts.length === 0) return null;
  let qPeak: number | null = null;
  let fQPeak: number | null = null;
  let maxRecip = 0;
  let minPassiv = Infinity;
  let srfGhz: number | null = null;

  for (const p of pts) {
    maxRecip = Math.max(maxRecip, p.reciprocity_err);
    minPassiv = Math.min(minPassiv, p.min_passivity_margin);
    if (p.q_diff !== null && p.q_diff > 0 && (qPeak === null || p.q_diff > qPeak)) {
      qPeak = p.q_diff;
      fQPeak = p.freq_ghz;
    }
  }
  const lLow = pts.find((p) => p.l_diff_nh !== null)?.l_diff_nh ?? null;

  for (let i = 0; i + 1 < pts.length; i++) {
    const a = pts[i];
    const b = pts[i + 1];
    if (a.q_diff !== null && b.q_diff !== null && a.q_diff > 0 && b.q_diff <= 0) {
      const t = a.q_diff / (a.q_diff - b.q_diff);
      srfGhz = a.freq_ghz + t * (b.freq_ghz - a.freq_ghz);
      break;
    }
  }

  return {
    r_dc_ohm: null,
    l_low_nh: lLow,
    q_peak: qPeak,
    f_q_peak_ghz: fQPeak,
    srf_ghz: srfGhz,
    max_reciprocity_err: maxRecip,
    min_passivity_margin: Number.isFinite(minPassiv) ? minPassiv : 0,
  };
}

export function App() {
  const workerRef = useRef<Worker | null>(null);
  const reqIdRef = useRef(1);
  const lutBytesRef = useRef<ArrayBuffer | null>(null);
  const customGdsRef = useRef<{ label: string; bytes: ArrayBuffer } | null>(null);
  const autoStartedRef = useRef(false);

  const [workerReady, setWorkerReady] = useState(false);
  const [backend, setBackend] = useState("initializing…");
  const [lutInfo, setLutInfo] = useState<LutInfo | null>(null);
  const [error, setError] = useState<string | null>(null);

  // Controls
  const [sourceMode, setSourceMode] = useState<"benchmark" | "gds">("benchmark");
  const [benchmark, setBenchmark] = useState<BenchmarkName>("ind2t");
  const [gdsFileName, setGdsFileName] = useState<string | null>(null);
  const [topCell, setTopCell] = useState("");
  const [maxCellUm, setMaxCellUm] = useState(30);
  const [dragActive, setDragActive] = useState(false);

  const [substrateUm, setSubstrateUm] = useState(300);
  const [greensMode, setGreensMode] = useState<GreensMode>("stratified");
  const [epsRHomog, setEpsRHomog] = useState(4.1);
  const [quality, setQuality] = useState<MeshQuality>("interactive");

  const [fStartGhz, setFStartGhz] = useState(0.1);
  const [fStopGhz, setFStopGhz] = useState(65);
  const [pointsCount, setPointsCount] = useState(13);
  const [logSpaced, setLogSpaced] = useState(true);
  const [z0Ohm, setZ0Ohm] = useState(50);
  const [tsFmt, setTsFmt] = useState<TouchstoneFmt>("ri");

  // Solver outputs
  const [stats, setStats] = useState<MeshStats | null>(null);
  const [geometry, setGeometry] = useState<MeshGeometry | null>(null);
  const [livePoints, setLivePoints] = useState<PointExport[]>([]);
  const [sweepResult, setSweepResult] = useState<SweepExport | null>(null);
  const [running, setRunning] = useState(false);
  const [progress, setProgress] = useState({ done: 0, total: 0, elapsedMs: 0 });
  const [lastElapsedMs, setLastElapsedMs] = useState<number | null>(null);

  // Diagnostics
  const [showDiag, setShowDiag] = useState(false);
  const [probe, setProbe] = useState<RuntimeProbe | null>(null);

  const pendingExportRef = useRef<TouchstoneFmt | null>(null);
  const statsRef = useRef<MeshStats | null>(null);
  const pendingAfterMeshRef = useRef<null | {
    fStartHz: number;
    fStopHz: number;
    points: number;
    logSpaced: boolean;
    z0Ohm: number;
    format: TouchstoneFmt;
  }>(null);

  const postToWorker = useCallback((msg: WorkerRequest, transfer?: Transferable[]) => {
    const w = workerRef.current;
    if (!w) return;
    if (transfer && transfer.length > 0) {
      w.postMessage(msg, transfer);
    } else {
      w.postMessage(msg);
    }
  }, []);

  const spawnWorker = useCallback(
    (lutCopy: ArrayBuffer | null, mode: GreensMode, epsR: number, onReadyAction?: () => void) => {
      if (workerRef.current) {
        workerRef.current.terminate();
      }
      setWorkerReady(false);
      const w = new Worker(new URL("./workers/solver.worker.ts", import.meta.url), {
        type: "module",
      });
      workerRef.current = w;

      w.onmessage = (ev: MessageEvent<WorkerResponse>) => {
        const msg = ev.data;
        switch (msg.type) {
          case "ready": {
            setBackend(msg.backend);
            setLutInfo(msg.lutInfo);
            setWorkerReady(true);
            setError(null);
            if (onReadyAction) onReadyAction();
            break;
          }
          case "greensUpdated": {
            setLutInfo(msg.lutInfo);
            setError(null);
            break;
          }
          case "meshLoaded": {
            statsRef.current = msg.stats;
            setStats(msg.stats);
            setGeometry({ filaments: msg.filaments, panels: msg.panels });
            setError(null);
            const auto = pendingAfterMeshRef.current;
            if (auto) {
              pendingAfterMeshRef.current = null;
              setLivePoints([]);
              setSweepResult(null);
              setRunning(true);
              setProgress({ done: 0, total: auto.points, elapsedMs: 0 });
              w.postMessage({
                type: "sweep",
                id: reqIdRef.current++,
                ...auto,
              } satisfies WorkerRequest);
            }
            break;
          }
          case "benchmarkGdsBytes": {
            downloadBlob(`${msg.name}_sg13g2.gds`, msg.bytes, "application/octet-stream");
            break;
          }
          case "sweepProgress": {
            setProgress({ done: msg.done, total: msg.total, elapsedMs: msg.elapsedMs });
            setLivePoints((prev) => [...prev, msg.point]);
            break;
          }
          case "sweepDone": {
            setRunning(false);
            setLastElapsedMs(msg.elapsedMs);
            setSweepResult(msg.result);
            setLivePoints(msg.result.points);
            setProgress({
              done: msg.result.points.length,
              total: msg.result.points.length,
              elapsedMs: msg.elapsedMs,
            });
            break;
          }
          case "touchstone": {
            const cur = statsRef.current;
            const np = cur?.n_ports ?? 2;
            const label = cur?.label || "cluck";
            const ext = `s${np}p`;
            downloadBlob(`${label}.${ext}`, msg.content, "text/plain;charset=utf-8");
            pendingExportRef.current = null;
            break;
          }
          case "error": {
            setRunning(false);
            pendingAfterMeshRef.current = null;
            setError(msg.message);
            break;
          }
        }
      };

      const initPayload: WorkerRequest = {
        type: "init",
        id: reqIdRef.current++,
        lutBytes: mode === "stratified" && lutCopy ? lutCopy.slice(0) : null,
        epsRHomogeneous: epsR,
      };
      w.postMessage(initPayload);
    },
    []
  );

  // Initial fetch of CLKG v1 LUT + runtime diagnostics probe
  useEffect(() => {
    let cancelled = false;
    (async () => {
      let webGpu = "unavailable (WASM CPU fallback)";
      const nav = navigator as Navigator & {
        gpu?: { requestAdapter: () => Promise<{ name?: string } | null> };
      };
      if (nav.gpu) {
        try {
          const adapter = await nav.gpu.requestAdapter();
          webGpu = adapter ? "available (f64 CPU used for conditioning)" : "no adapter";
        } catch {
          webGpu = "blocked";
        }
      }

      const base = new URL(import.meta.env.BASE_URL, window.location.origin).href;
      let stackupStatus = "failed";
      try {
        const res = await fetch(new URL("data/SG13G2_300um.xml", base).href);
        const text = await res.text();
        stackupStatus = res.ok && text.includes("TopMetal2") ? `loaded (${text.length} B)` : `HTTP ${res.status}`;
      } catch (e) {
        stackupStatus = String(e);
      }

      let lutStatus = "failed";
      let lutBytes: ArrayBuffer | null = null;
      try {
        const res = await fetch(new URL("data/sg13g2_greens_v1.bin", base).href);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        lutBytes = await res.arrayBuffer();
        lutBytesRef.current = lutBytes;
        lutStatus = `loaded (${(lutBytes.byteLength / 1024 / 1024).toFixed(2)} MB)`;
      } catch (e) {
        lutStatus = String(e);
        if (!cancelled) {
          setGreensMode("homogeneous");
          setError(`Could not load sg13g2_greens_v1.bin (${String(e)}); falling back to homogeneous εr=4.1.`);
        }
      }

      if (cancelled) return;
      setProbe({
        crossOriginIsolated: window.crossOriginIsolated,
        sharedArrayBuffer: typeof SharedArrayBuffer !== "undefined",
        wasmSimd: detectWasmSimd(),
        webGpu,
        cores: navigator.hardwareConcurrency || 1,
        stackupStatus,
        lutStatus,
      });

      const mode: GreensMode = lutBytes ? "stratified" : "homogeneous";
      spawnWorker(lutBytes, mode, 4.1, () => {
        if (!autoStartedRef.current) {
          autoStartedRef.current = true;
          pendingAfterMeshRef.current = {
            fStartHz: 0.1e9,
            fStopHz: 65e9,
            points: 13,
            logSpaced: true,
            z0Ohm: 50,
            format: "ri",
          };
          workerRef.current?.postMessage({
            type: "loadBenchmark",
            id: reqIdRef.current++,
            name: "ind2t",
            substrateUm: 300,
            quality: "interactive",
            fMaxHz: 65e9,
          } satisfies WorkerRequest);
        }
      });
    })();

    return () => {
      cancelled = true;
      workerRef.current?.terminate();
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const handleLoadBenchmark = (name: BenchmarkName, autoRun = true) => {
    setSourceMode("benchmark");
    setBenchmark(name);
    setError(null);
    if (!workerReady || running) return;
    postToWorker({
      type: "setGreens",
      id: reqIdRef.current++,
      mode: greensMode,
      epsR: epsRHomog,
      lutBytes: greensMode === "stratified" && lutBytesRef.current ? lutBytesRef.current.slice(0) : undefined,
    });
    if (autoRun) {
      pendingAfterMeshRef.current = {
        fStartHz: fStartGhz * 1e9,
        fStopHz: fStopGhz * 1e9,
        points: Math.max(1, Math.min(81, Math.round(pointsCount))),
        logSpaced,
        z0Ohm,
        format: tsFmt,
      };
    }
    postToWorker({
      type: "loadBenchmark",
      id: reqIdRef.current++,
      name,
      substrateUm,
      quality,
      fMaxHz: Math.max(fStopGhz, 1) * 1e9,
    });
  };

  const handleGdsFile = async (file: File) => {
    const buf = await file.arrayBuffer();
    customGdsRef.current = { label: file.name, bytes: buf };
    setGdsFileName(file.name);
    setSourceMode("gds");
    setError(null);
    if (!workerReady || running) return;
    postToWorker(
      {
        type: "loadGds",
        id: reqIdRef.current++,
        label: file.name,
        bytes: buf.slice(0),
        topCell: topCell.trim() || null,
        substrateUm,
        quality,
        maxCellUm: Math.max(2, maxCellUm),
        fMaxHz: Math.max(fStopGhz, 1) * 1e9,
      },
      []
    );
  };

  const handleRunSweep = () => {
    if (!workerReady || running) return;
    if (fStartGhz <= 0 || fStopGhz < fStartGhz) {
      setError("Require 0 < f_start ≤ f_stop [GHz].");
      return;
    }
    setError(null);

    // Ensure current greens, stackup, and mesh settings are applied before sweeping
    const sweepPayload = {
      fStartHz: fStartGhz * 1e9,
      fStopHz: fStopGhz * 1e9,
      points: Math.max(1, Math.min(81, Math.round(pointsCount))),
      logSpaced,
      z0Ohm: Math.max(1, z0Ohm),
      format: tsFmt,
    };

    postToWorker({
      type: "setGreens",
      id: reqIdRef.current++,
      mode: greensMode,
      epsR: epsRHomog,
      lutBytes: greensMode === "stratified" && lutBytesRef.current ? lutBytesRef.current.slice(0) : undefined,
    });

    pendingAfterMeshRef.current = sweepPayload;
    if (sourceMode === "benchmark") {
      postToWorker({
        type: "loadBenchmark",
        id: reqIdRef.current++,
        name: benchmark,
        substrateUm,
        quality,
        fMaxHz: Math.max(fStopGhz, 1) * 1e9,
      });
    } else if (customGdsRef.current) {
      postToWorker({
        type: "loadGds",
        id: reqIdRef.current++,
        label: customGdsRef.current.label,
        bytes: customGdsRef.current.bytes.slice(0),
        topCell: topCell.trim() || null,
        substrateUm,
        quality,
        maxCellUm: Math.max(2, maxCellUm),
        fMaxHz: Math.max(fStopGhz, 1) * 1e9,
      });
    } else {
      pendingAfterMeshRef.current = null;
      setError("Upload a .gds file or select a built-in benchmark.");
    }
  };

  const handleCancel = () => {
    setRunning(false);
    pendingAfterMeshRef.current = null;
    setProgress({ done: 0, total: 0, elapsedMs: 0 });
    spawnWorker(lutBytesRef.current, greensMode, epsRHomog, () => {
      if (sourceMode === "benchmark") {
        postToWorker({
          type: "loadBenchmark",
          id: reqIdRef.current++,
          name: benchmark,
          substrateUm,
          quality,
          fMaxHz: Math.max(fStopGhz, 1) * 1e9,
        });
      } else if (customGdsRef.current) {
        postToWorker({
          type: "loadGds",
          id: reqIdRef.current++,
          label: customGdsRef.current.label,
          bytes: customGdsRef.current.bytes.slice(0),
          topCell: topCell.trim() || null,
          substrateUm,
          quality,
          maxCellUm: Math.max(2, maxCellUm),
          fMaxHz: Math.max(fStopGhz, 1) * 1e9,
        });
      }
    });
  };

  const handleDownloadTouchstone = () => {
    if (!sweepResult) return;
    pendingExportRef.current = tsFmt;
    postToWorker({ type: "exportTouchstone", id: reqIdRef.current++, format: tsFmt });
  };

  const activePoints = sweepResult ? sweepResult.points : livePoints;
  const displaySummary = sweepResult ? sweepResult.summary : computePartialSummary(livePoints);
  const pct = progress.total > 0 ? Math.min(100, (progress.done / progress.total) * 100) : 0;
  const msPerPt =
    lastElapsedMs !== null && sweepResult && sweepResult.points.length > 0
      ? lastElapsedMs / sweepResult.points.length
      : progress.done > 0
        ? progress.elapsedMs / progress.done
        : null;

  return (
    <div className="app-shell">
      <header className="topbar">
        <div className="brand">
          <h1>Cluck</h1>
          <span className="tag">2.5D Stratified PEEC · IHP SG13G2 Browser EM Extractor</span>
        </div>
        <div className="status-pills">
          <span className={`pill ${lutInfo && greensMode === "stratified" ? "ok" : "warn"}`}>
            {greensMode === "stratified" && lutInfo
              ? `CLKG v1 · ${lutInfo.n_z}z · PEC`
              : `Homogeneous εr=${epsRHomog.toFixed(1)}`}
          </span>
          <span className={`pill ${workerReady ? "ok" : "warn"}`}>
            {workerReady ? backend : "loading wasm…"}
          </span>
          <button type="button" className="btn-ghost" onClick={() => setShowDiag((v) => !v)}>
            {showDiag ? "Hide Diagnostics" : "Diagnostics"}
          </button>
        </div>
      </header>

      {running && (
        <div className="progress-track">
          <div className="progress-fill" style={{ width: `${pct}%` }} />
        </div>
      )}

      <div className="layout">
        <aside className="sidebar">
          <section className="panel">
            <h2>Geometry Source</h2>
            <div className="bench-grid">
              {BENCHMARKS.map((b) => (
                <button
                  key={b.id}
                  type="button"
                  className={`bench-btn ${sourceMode === "benchmark" && benchmark === b.id ? "active" : ""}`}
                  disabled={running}
                  onClick={() => handleLoadBenchmark(b.id, true)}
                  title={b.hint}
                >
                  {b.label}
                </button>
              ))}
            </div>

            <div
              className={`dropzone ${dragActive ? "drag" : ""}`}
              onDragOver={(e) => {
                e.preventDefault();
                setDragActive(true);
              }}
              onDragLeave={() => setDragActive(false)}
              onDrop={(e) => {
                e.preventDefault();
                setDragActive(false);
                const f = e.dataTransfer.files?.[0];
                if (f) void handleGdsFile(f);
              }}
              onClick={() => document.getElementById("gds-upload-input")?.click()}
            >
              <input
                id="gds-upload-input"
                type="file"
                accept=".gds,.gds2,.gdsii"
                hidden
                onChange={(e) => {
                  const f = e.target.files?.[0];
                  if (f) void handleGdsFile(f);
                  e.currentTarget.value = "";
                }}
              />
              {gdsFileName && sourceMode === "gds"
                ? `Loaded: ${gdsFileName}`
                : "Drop .gds / .gds2 or click to upload"}
            </div>

            {sourceMode === "gds" && (
              <div className="field-row" style={{ marginTop: 8, marginBottom: 0 }}>
                <div className="field" style={{ marginBottom: 0 }}>
                  <label>Top Cell (opt.)</label>
                  <input value={topCell} onChange={(e) => setTopCell(e.target.value)} placeholder="auto" />
                </div>
                <div className="field" style={{ marginBottom: 0 }}>
                  <label>Max Cell [µm]</label>
                  <input
                    type="number"
                    min={2}
                    max={150}
                    step={1}
                    value={maxCellUm}
                    onChange={(e) => setMaxCellUm(Number(e.target.value))}
                  />
                </div>
              </div>
            )}
          </section>

          <section className="panel">
            <h2>Stackup &amp; Kernel</h2>
            <div className="seg">
              <button
                type="button"
                className={greensMode === "stratified" ? "active" : ""}
                disabled={!lutBytesRef.current}
                onClick={() => setGreensMode("stratified")}
              >
                Stratified CLKG
              </button>
              <button
                type="button"
                className={greensMode === "homogeneous" ? "active" : ""}
                onClick={() => setGreensMode("homogeneous")}
              >
                Homogeneous
              </button>
            </div>

            <div className="field-row">
              <div className="field">
                <label>Si Bulk [µm]</label>
                <select value={substrateUm} onChange={(e) => setSubstrateUm(Number(e.target.value))}>
                  <option value={300}>300 µm</option>
                  <option value={200}>200 µm</option>
                </select>
              </div>
              <div className="field">
                <label>Mesh Quality</label>
                <select value={quality} onChange={(e) => setQuality(e.target.value as MeshQuality)}>
                  <option value="interactive">interactive</option>
                  <option value="uniform">uniform</option>
                  <option value="signoff">signoff</option>
                </select>
              </div>
            </div>

            {greensMode === "homogeneous" && (
              <div className="field">
                <label>Relative Permittivity (εr)</label>
                <input
                  type="number"
                  step={0.1}
                  min={1}
                  max={25}
                  value={epsRHomog}
                  onChange={(e) => setEpsRHomog(Number(e.target.value))}
                />
              </div>
            )}
          </section>

          <section className="panel">
            <h2>Frequency Sweep</h2>
            <div className="field-row">
              <div className="field">
                <label>f_start [GHz]</label>
                <input
                  type="number"
                  step={0.1}
                  min={0.01}
                  value={fStartGhz}
                  onChange={(e) => setFStartGhz(Number(e.target.value))}
                />
              </div>
              <div className="field">
                <label>f_stop [GHz]</label>
                <input
                  type="number"
                  step={1}
                  min={0.05}
                  value={fStopGhz}
                  onChange={(e) => setFStopGhz(Number(e.target.value))}
                />
              </div>
            </div>

            <div className="field-row">
              <div className="field">
                <label>Points</label>
                <input
                  type="number"
                  min={1}
                  max={81}
                  value={pointsCount}
                  onChange={(e) => setPointsCount(Number(e.target.value))}
                />
              </div>
              <div className="field">
                <label>Ref Z₀ [Ω]</label>
                <input
                  type="number"
                  min={1}
                  max={500}
                  value={z0Ohm}
                  onChange={(e) => setZ0Ohm(Number(e.target.value))}
                />
              </div>
            </div>

            <div className="seg">
              <button type="button" className={logSpaced ? "active" : ""} onClick={() => setLogSpaced(true)}>
                Log Spacing
              </button>
              <button type="button" className={!logSpaced ? "active" : ""} onClick={() => setLogSpaced(false)}>
                Linear
              </button>
            </div>

            {running ? (
              <button type="button" className="btn-danger" onClick={handleCancel}>
                Cancel ({progress.done}/{progress.total})
              </button>
            ) : (
              <button type="button" className="btn-primary" disabled={!workerReady} onClick={handleRunSweep}>
                Run Sweep
              </button>
            )}
          </section>

          <section className="panel">
            <h2>Exports</h2>
            <div className="seg">
              <button type="button" className={tsFmt === "ri" ? "active" : ""} onClick={() => setTsFmt("ri")}>
                Touchstone RI
              </button>
              <button type="button" className={tsFmt === "ma" ? "active" : ""} onClick={() => setTsFmt("ma")}>
                Touchstone MA
              </button>
            </div>
            <div className="export-row">
              <button type="button" className="btn-secondary" disabled={!sweepResult} onClick={handleDownloadTouchstone}>
                .s{stats?.n_ports ?? 2}p
              </button>
              <button
                type="button"
                className="btn-secondary"
                disabled={!sweepResult}
                onClick={() =>
                  sweepResult &&
                  downloadBlob(`${sweepResult.label}.csv`, sweepResult.csv, "text/csv;charset=utf-8")
                }
              >
                .csv
              </button>
              <button
                type="button"
                className="btn-secondary"
                disabled={!workerReady || sourceMode !== "benchmark"}
                onClick={() =>
                  postToWorker({ type: "benchmarkGds", id: reqIdRef.current++, name: benchmark })
                }
              >
                .gds
              </button>
            </div>
          </section>
        </aside>

        <main className="main-col">
          {error && (
            <div className="error-banner">
              <span>{error}</span>
              <button type="button" className="btn-ghost" onClick={() => setError(null)}>
                Dismiss
              </button>
            </div>
          )}

          {showDiag && (
            <section className="card">
              <div className="card-head">
                <span className="card-title">Browser Compute &amp; Asset Diagnostics</span>
              </div>
              <div className="diag-grid mono">
                <div className="diag-item"><span>COOP/COEP Isolated</span><span>{probe ? String(probe.crossOriginIsolated) : "…"}</span></div>
                <div className="diag-item"><span>SharedArrayBuffer</span><span>{probe ? String(probe.sharedArrayBuffer) : "…"}</span></div>
                <div className="diag-item"><span>WASM SIMD128</span><span>{probe ? String(probe.wasmSimd) : "…"}</span></div>
                <div className="diag-item"><span>WebGPU</span><span>{probe ? probe.webGpu : "…"}</span></div>
                <div className="diag-item"><span>CPU Cores</span><span>{probe ? probe.cores : "…"}</span></div>
                <div className="diag-item"><span>SG13G2_300um.xml</span><span>{probe ? probe.stackupStatus : "…"}</span></div>
                <div className="diag-item"><span>sg13g2_greens_v1.bin</span><span>{probe ? probe.lutStatus : "…"}</span></div>
                <div className="diag-item"><span>Solver Backend</span><span>{backend}</span></div>
              </div>
            </section>
          )}

          <section className="kpi-strip">
            <div className="kpi">
              <div className="kpi-label">R_dc</div>
              <div className="kpi-value">
                {displaySummary?.r_dc_ohm != null ? `${displaySummary.r_dc_ohm.toFixed(4)} Ω` : "—"}
              </div>
              <div className="kpi-sub">DC 2-port</div>
            </div>
            <div className="kpi">
              <div className="kpi-label">L_low</div>
              <div className="kpi-value">
                {displaySummary?.l_low_nh != null ? `${displaySummary.l_low_nh.toFixed(4)} nH` : "—"}
              </div>
              <div className="kpi-sub">f_start diff</div>
            </div>
            <div className="kpi">
              <div className="kpi-label">Q_peak</div>
              <div className="kpi-value">
                {displaySummary?.q_peak != null ? displaySummary.q_peak.toFixed(2) : "—"}
              </div>
              <div className="kpi-sub">
                {displaySummary?.f_q_peak_ghz != null ? `@ ${displaySummary.f_q_peak_ghz.toFixed(2)} GHz` : "—"}
              </div>
            </div>
            <div className="kpi">
              <div className="kpi-label">SRF</div>
              <div className="kpi-value">
                {displaySummary?.srf_ghz != null
                  ? `${displaySummary.srf_ghz.toFixed(2)} GHz`
                  : activePoints.length > 0
                    ? `> ${activePoints[activePoints.length - 1].freq_ghz.toFixed(0)} GHz`
                    : "—"}
              </div>
              <div className="kpi-sub">Im(Z_diff) = 0</div>
            </div>
            <div className="kpi">
              <div className="kpi-label">Reciprocity Err</div>
              <div className="kpi-value">
                {displaySummary ? displaySummary.max_reciprocity_err.toExponential(2) : "—"}
              </div>
              <div className="kpi-sub">max |Sᵢⱼ − Sⱼᵢ|</div>
            </div>
            <div className="kpi">
              <div className="kpi-label">Passivity Min</div>
              <div className="kpi-value">
                {displaySummary ? displaySummary.min_passivity_margin.toExponential(2) : "—"}
              </div>
              <div className="kpi-sub">min(1 − Σ|S|²)</div>
            </div>
            <div className="kpi">
              <div className="kpi-label">Speed</div>
              <div className="kpi-value">{msPerPt !== null ? `${msPerPt.toFixed(0)} ms/pt` : "—"}</div>
              <div className="kpi-sub">
                {running
                  ? `${progress.done}/${progress.total} pts`
                  : lastElapsedMs !== null
                    ? `${(lastElapsedMs / 1000).toFixed(2)} s total`
                    : "idle"}
              </div>
            </div>
          </section>

          <section className="top-split">
            <MeshViewer3D geometry={geometry} stats={stats} />
            <SmithChart points={activePoints} />
          </section>

          <RfPlots points={activePoints} summary={displaySummary} />

          <section className="card">
            <div className="card-head">
              <div>
                <span className="card-title">Sweep Results</span>
                <span className="card-sub">
                  {activePoints.length} point{activePoints.length === 1 ? "" : "s"}
                  {running ? " (streaming…)" : ""}
                </span>
              </div>
            </div>
            <div className="table-wrap">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>f [GHz]</th>
                    <th>R_diff [Ω]</th>
                    <th>L_diff [nH]</th>
                    <th>Q_diff</th>
                    <th>S11 [dB]</th>
                    <th>S21 [dB]</th>
                    <th>RecipErr</th>
                    <th>PassivMin</th>
                  </tr>
                </thead>
                <tbody>
                  {activePoints.map((p) => (
                    <tr key={p.freq_hz}>
                      <td>{p.freq_ghz.toFixed(3)}</td>
                      <td>{p.r_diff_ohm !== null ? p.r_diff_ohm.toFixed(4) : "—"}</td>
                      <td>{p.l_diff_nh !== null ? p.l_diff_nh.toFixed(4) : "—"}</td>
                      <td>{p.q_diff !== null ? p.q_diff.toFixed(2) : "—"}</td>
                      <td>{p.s11_db.toFixed(2)}</td>
                      <td>{p.s21_db !== null ? p.s21_db.toFixed(2) : "—"}</td>
                      <td>{p.reciprocity_err.toExponential(2)}</td>
                      <td>{p.min_passivity_margin.toExponential(2)}</td>
                    </tr>
                  ))}
                  {activePoints.length === 0 && (
                    <tr>
                      <td colSpan={8} style={{ textAlign: "center", color: "#64748b", padding: "18px" }}>
                        Waiting for sweep points…
                      </td>
                    </tr>
                  )}
                </tbody>
              </table>
            </div>
          </section>
        </main>
      </div>
    </div>
  );
}
