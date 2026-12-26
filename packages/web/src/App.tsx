import { useCallback, useEffect, useRef, useState } from "react";
import { IconDownload, IconPlay, IconSliders, IconStop, IconUpload, IconX } from "./components/Icons";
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
  { id: "ind2t", label: "ind2t", hint: "2-turn spiral with SRF" },
  { id: "ind1t", label: "ind1t", hint: "1-turn octagonal inductor" },
  { id: "ind_ct", label: "ind_ct", hint: "3-port center-tapped inductor" },
  { id: "txline", label: "txline", hint: "Shorted U-stub" },
  { id: "xfmr_planar", label: "xfmr_planar", hint: "4-port planar transformer" },
  { id: "xfmr_stacked", label: "xfmr_stacked", hint: "4-port stacked transformer" },
  { id: "balun", label: "balun", hint: "4->3 stacked balun" },
  { id: "bar", label: "bar", hint: "200 um straight bar" },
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

  let ctSymMax: number | null = null;
  let lpLow: number | null = null;
  let lsLow: number | null = null;
  let kLow: number | null = null;
  let kqPeak: number | null = null;
  let fKqPeak: number | null = null;
  let ilBest: number | null = null;
  let fIlBest: number | null = null;
  let balunIlBest: number | null = null;
  let fBalunBest: number | null = null;
  let balunCmrrBest: number | null = null;
  let balunAmpBest: number | null = null;
  let balunPhaseBest: number | null = null;

  for (const p of pts) {
    maxRecip = Math.max(maxRecip, p.reciprocity_err);
    minPassiv = Math.min(minPassiv, p.min_passivity_margin);
    if (p.q_diff !== null && p.q_diff > 0 && (qPeak === null || p.q_diff > qPeak)) {
      qPeak = p.q_diff;
      fQPeak = p.freq_ghz;
    }
    if (p.ind_ct?.ct_sym_err != null) {
      ctSymMax = ctSymMax === null ? p.ind_ct.ct_sym_err : Math.max(ctSymMax, p.ind_ct.ct_sym_err);
    }
    if (p.xfmr) {
      if (kLow === null) {
        lpLow = p.xfmr.lp_nh;
        lsLow = p.xfmr.ls_nh;
        kLow = p.xfmr.k;
      }
      if (p.xfmr.k_sqrt_qp_qs > 0 && (kqPeak === null || p.xfmr.k_sqrt_qp_qs > kqPeak)) {
        kqPeak = p.xfmr.k_sqrt_qp_qs;
        fKqPeak = p.freq_ghz;
      }
      if (p.xfmr.il_min_db != null && (ilBest === null || p.xfmr.il_min_db < ilBest)) {
        ilBest = p.xfmr.il_min_db;
        fIlBest = p.freq_ghz;
      }
    }
    if (p.balun && (balunIlBest === null || p.balun.il_diff_db < balunIlBest)) {
      balunIlBest = p.balun.il_diff_db;
      fBalunBest = p.freq_ghz;
      balunCmrrBest = p.balun.cmrr_db;
      balunAmpBest = p.balun.amp_imb_db;
      balunPhaseBest = p.balun.phase_imb_deg;
    }
  }
  const lLow = pts.find((p) => p.l_diff_nh !== null)?.l_diff_nh ?? null;

  for (let i = 0; i + 1 < pts.length; i++) {
    const a = pts[i];
    const b = pts[i + 1];
    const la = a.ind_ct?.l_diff_nh ?? a.l_diff_nh;
    const lb = b.ind_ct?.l_diff_nh ?? b.l_diff_nh;
    if (la !== null && lb !== null && la > 0 && lb <= 0) {
      const t = la / (la - lb);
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
    ct_sym_err_max: ctSymMax,
    lp_low_nh: lpLow,
    ls_low_nh: lsLow,
    k_low: kLow,
    k_sqrt_qp_qs_peak: kqPeak,
    f_kq_peak_ghz: fKqPeak,
    il_min_best_db: ilBest,
    f_il_min_ghz: fIlBest,
    balun_il_best_db: balunIlBest,
    f_balun_il_best_ghz: fBalunBest,
    balun_cmrr_at_best_db: balunCmrrBest,
    balun_amp_imb_at_best_db: balunAmpBest,
    balun_phase_imb_at_best_deg: balunPhaseBest,
  };
}

export function App() {
  const workerRef = useRef<Worker | null>(null);
  const reqIdRef = useRef(1);
  const lutBytesRef = useRef<ArrayBuffer | null>(null);
  const customGdsRef = useRef<{ label: string; bytes: ArrayBuffer } | null>(null);
  const autoStartedRef = useRef(false);
  const statsRef = useRef<MeshStats | null>(null);
  const fileInputRef = useRef<HTMLInputElement | null>(null);

  const [workerReady, setWorkerReady] = useState(false);
  const [hasLut, setHasLut] = useState(false);
  const [backend, setBackend] = useState("initializing");
  const [lutInfo, setLutInfo] = useState<LutInfo | null>(null);
  const [error, setError] = useState<string | null>(null);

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

  const [stats, setStats] = useState<MeshStats | null>(null);
  const [geometry, setGeometry] = useState<MeshGeometry | null>(null);
  const [livePoints, setLivePoints] = useState<PointExport[]>([]);
  const [sweepResult, setSweepResult] = useState<SweepExport | null>(null);
  const [running, setRunning] = useState(false);
  const [progress, setProgress] = useState({ done: 0, total: 0, elapsedMs: 0 });
  const [lastElapsedMs, setLastElapsedMs] = useState<number | null>(null);

  const [showDiag, setShowDiag] = useState(false);
  const [probe, setProbe] = useState<RuntimeProbe | null>(null);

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
            downloadBlob(`${label}.s${np}p`, msg.content, "text/plain;charset=utf-8");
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

  useEffect(() => {
    let cancelled = false;
    (async () => {
      let webGpu = "unavailable (CPU fallback)";
      const nav = navigator as Navigator & {
        gpu?: { requestAdapter: () => Promise<{ name?: string } | null> };
      };
      if (nav.gpu) {
        try {
          const adapter = await nav.gpu.requestAdapter();
          webGpu = adapter ? "available (f64 CPU active)" : "no adapter";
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
          setError(`Could not load sg13g2_greens_v1.bin (${String(e)}); using homogeneous εr = 4.1.`);
        }
      }

      if (cancelled) return;
      setHasLut(lutBytes !== null);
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
  }, [spawnWorker]);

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
    postToWorker({
      type: "loadGds",
      id: reqIdRef.current++,
      label: file.name,
      bytes: buf.slice(0),
      topCell: topCell.trim() || null,
      substrateUm,
      quality,
      maxCellUm: Math.max(2, maxCellUm),
      fMaxHz: Math.max(fStopGhz, 1) * 1e9,
    });
  };

  const handleRunSweep = () => {
    if (!workerReady || running) return;
    if (fStartGhz <= 0 || fStopGhz < fStartGhz) {
      setError("Require 0 < f_start ≤ f_stop [GHz].");
      return;
    }
    setError(null);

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

  const activePoints = sweepResult ? sweepResult.points : livePoints;
  const displaySummary = sweepResult ? sweepResult.summary : computePartialSummary(livePoints);
  const pct = progress.total > 0 ? Math.min(100, (progress.done / progress.total) * 100) : 0;
  const msPerPt =
    lastElapsedMs !== null && sweepResult && sweepResult.points.length > 0
      ? lastElapsedMs / sweepResult.points.length
      : progress.done > 0
        ? progress.elapsedMs / progress.done
        : null;

  const shortBackend = backend.includes("wasm") ? "wasm-cpu-f64" : backend;

  return (
    <div className="app-shell">
      <header className="topbar">
        <div className="brand">
          <h1>Cluck</h1>
          <span className="brand-meta">2.5D stratified PEEC · IHP SG13G2</span>
        </div>
        <div className="topbar-right">
          <span className="status-item" title={lutInfo ? `CLKG v1, ${lutInfo.n_z} z-planes, PEC bottom` : "Homogeneous dielectric"}>
            <i className={`status-dot ${greensMode === "stratified" && lutInfo ? "ok" : "warn"}`} />
            {greensMode === "stratified" && lutInfo
              ? `CLKG v1 · ${lutInfo.n_z}z`
              : `Homog εr=${epsRHomog.toFixed(1)}`}
          </span>
          <span className="status-item" title={backend}>
            <i className={`status-dot ${workerReady ? "ok" : "warn"}`} />
            {workerReady ? shortBackend : "loading wasm"}
          </span>
          <button
            type="button"
            className={`btn-ghost ${showDiag ? "active" : ""}`}
            onClick={() => setShowDiag((v) => !v)}
          >
            <IconSliders size={13} />
            <span>Diagnostics</span>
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
          <section className="rail-section">
            <h2 className="section-label">Geometry</h2>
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
                  <span>{b.label}</span>
                </button>
              ))}
            </div>

            <input
              ref={fileInputRef}
              type="file"
              accept=".gds,.gds2,.gdsii"
              hidden
              onChange={(e) => {
                const f = e.target.files?.[0];
                if (f) void handleGdsFile(f);
                e.currentTarget.value = "";
              }}
            />
            <button
              type="button"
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
              onClick={() => fileInputRef.current?.click()}
            >
              <IconUpload size={14} />
              <span className="dropzone-label">
                {gdsFileName && sourceMode === "gds" ? gdsFileName : "Upload .gds / .gds2"}
              </span>
            </button>

            {sourceMode === "gds" && (
              <div className="field-row" style={{ marginTop: 12 }}>
                <div className="field">
                  <label htmlFor="top-cell">Top cell</label>
                  <input
                    id="top-cell"
                    value={topCell}
                    onChange={(e) => setTopCell(e.target.value)}
                    placeholder="auto"
                  />
                </div>
                <div className="field">
                  <label htmlFor="max-cell">Max cell [µm]</label>
                  <input
                    id="max-cell"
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

          <section className="rail-section">
            <h2 className="section-label">Stackup &amp; kernel</h2>
            <div className="seg">
              <button
                type="button"
                className={greensMode === "stratified" ? "active" : ""}
                disabled={!hasLut || Math.abs(substrateUm - 300) > 0.5}
                title={Math.abs(substrateUm - 300) > 0.5 ? "Bundled CLKG v1 LUT is baked for 300 um bulk" : undefined}
                onClick={() => setGreensMode("stratified")}
              >
                Stratified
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
                <label htmlFor="sub-h">Si bulk [µm]</label>
                <select id="sub-h" value={substrateUm} onChange={(e) => {
                  const h = Number(e.target.value);
                  setSubstrateUm(h);
                  if (Math.abs(h - 300) > 0.5 && greensMode === "stratified") {
                    setGreensMode("homogeneous");
                  }
                }}>
                  <option value={300}>300</option>
                  <option value={200}>200</option>
                </select>
              </div>
              <div className="field">
                <label htmlFor="mesh-q">Mesh preset</label>
                <select id="mesh-q" value={quality} onChange={(e) => setQuality(e.target.value as MeshQuality)}>
                  <option value="interactive">interactive</option>
                  <option value="uniform">uniform</option>
                  <option value="signoff">signoff</option>
                </select>
              </div>
            </div>

            {Math.abs(substrateUm - 300) > 0.5 && (
              <div style={{ fontSize: 11, color: "#d98a2b", marginTop: 6, lineHeight: 1.35 }}>
                Bundled CLKG v1 LUT is baked for 300 µm bulk; using homogeneous εr for {substrateUm} µm.
              </div>
            )}

            {greensMode === "homogeneous" && (
              <div className="field">
                <label htmlFor="eps-r">Relative permittivity (εr)</label>
                <input
                  id="eps-r"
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

          <section className="rail-section">
            <h2 className="section-label">Frequency sweep</h2>
            <div className="field-row">
              <div className="field">
                <label htmlFor="f-start">Start [GHz]</label>
                <input
                  id="f-start"
                  type="number"
                  step={0.1}
                  min={0.01}
                  value={fStartGhz}
                  onChange={(e) => setFStartGhz(Number(e.target.value))}
                />
              </div>
              <div className="field">
                <label htmlFor="f-stop">Stop [GHz]</label>
                <input
                  id="f-stop"
                  type="number"
                  step={1}
                  min={0.05}
                  value={fStopGhz}
                  onChange={(e) => setFStopGhz(Number(e.target.value))}
                />
              </div>
            </div>

            {(() => {
              const pts = sweepResult?.points ?? livePoints;
              const failPt = pts.find((p) => p.min_passivity_margin < 0);
              const tone =
                failPt || fStopGhz > 110
                  ? { color: "#f87171", bg: "rgba(248,113,113,0.10)", border: "rgba(248,113,113,0.32)" }
                  : fStopGhz > 65
                  ? { color: "#fbbf24", bg: "rgba(251,191,36,0.10)", border: "rgba(251,191,36,0.32)" }
                  : { color: "#34d399", bg: "rgba(52,211,153,0.08)", border: "rgba(52,211,153,0.28)" };
              const text = failPt
                ? `Non-passive at ${failPt.freq_ghz.toFixed(1)} GHz (eig ${failPt.min_passivity_margin.toExponential(2)})`
                : fStopGhz > 110
                ? "Above 110 GHz experimental ceiling"
                : fStopGhz > 80
                ? "Experimental W-band (80–110 GHz): check CM passivity"
                : fStopGhz > 65
                ? "Extended band (65–80 GHz): verify CM margin"
                : "Verified universal band (0.1–65 GHz)";
              return (
                <div
                  role="status"
                  style={{
                    fontSize: "11px",
                    lineHeight: 1.35,
                    padding: "5px 8px",
                    borderRadius: "6px",
                    color: tone.color,
                    background: tone.bg,
                    border: `1px solid ${tone.border}`,
                  }}
                >
                  {text}
                </div>
              );
            })()}

            <div className="field-row">
              <div className="field">
                <label htmlFor="pts-count">Points</label>
                <input
                  id="pts-count"
                  type="number"
                  min={1}
                  max={81}
                  value={pointsCount}
                  onChange={(e) => setPointsCount(Number(e.target.value))}
                />
              </div>
              <div className="field">
                <label htmlFor="z0-ohm">Z₀ [Ω]</label>
                <input
                  id="z0-ohm"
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
                Log
              </button>
              <button type="button" className={!logSpaced ? "active" : ""} onClick={() => setLogSpaced(false)}>
                Linear
              </button>
            </div>

            {running ? (
              <button type="button" className="btn-danger" onClick={handleCancel}>
                <IconStop size={13} />
                <span>Cancel ({progress.done}/{progress.total})</span>
              </button>
            ) : (
              <button type="button" className="btn-primary" disabled={!workerReady} onClick={handleRunSweep}>
                <IconPlay size={13} />
                <span>Run sweep</span>
              </button>
            )}
          </section>

          <section className="rail-section">
            <h2 className="section-label">Exports</h2>
            <div className="seg">
              <button type="button" className={tsFmt === "ri" ? "active" : ""} onClick={() => setTsFmt("ri")}>
                RI
              </button>
              <button type="button" className={tsFmt === "ma" ? "active" : ""} onClick={() => setTsFmt("ma")}>
                MA
              </button>
            </div>
            <div className="export-row">
              <button
                type="button"
                className="btn-secondary"
                disabled={!sweepResult}
                onClick={() => postToWorker({ type: "exportTouchstone", id: reqIdRef.current++, format: tsFmt })}
              >
                <IconDownload size={13} />
                <span>.s{stats?.n_ports ?? 2}p</span>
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
                <IconDownload size={13} />
                <span>.csv</span>
              </button>
              <button
                type="button"
                className="btn-secondary"
                disabled={!workerReady || sourceMode !== "benchmark"}
                onClick={() => postToWorker({ type: "benchmarkGds", id: reqIdRef.current++, name: benchmark })}
              >
                <IconDownload size={13} />
                <span>.gds</span>
              </button>
            </div>
          </section>
        </aside>

        <main className="main-col">
          {error && (
            <div className="error-banner" role="alert">
              <span>{error}</span>
              <button type="button" className="btn-ghost" onClick={() => setError(null)}>
                <IconX size={12} />
                <span>Dismiss</span>
              </button>
            </div>
          )}

          {showDiag && (
            <section className="card">
              <div className="card-head">
                <span className="card-title">Runtime diagnostics</span>
              </div>
              <div className="diag-grid mono">
                <div className="diag-item"><span>COOP/COEP isolation</span><span>{probe ? String(probe.crossOriginIsolated) : "…"}</span></div>
                <div className="diag-item"><span>SharedArrayBuffer</span><span>{probe ? String(probe.sharedArrayBuffer) : "…"}</span></div>
                <div className="diag-item"><span>WASM SIMD128</span><span>{probe ? String(probe.wasmSimd) : "…"}</span></div>
                <div className="diag-item"><span>WebGPU</span><span>{probe ? probe.webGpu : "…"}</span></div>
                <div className="diag-item"><span>CPU cores</span><span>{probe ? probe.cores : "…"}</span></div>
                <div className="diag-item"><span>SG13G2_300um.xml</span><span>{probe ? probe.stackupStatus : "…"}</span></div>
                <div className="diag-item"><span>sg13g2_greens_v1.bin</span><span>{probe ? probe.lutStatus : "…"}</span></div>
                <div className="diag-item"><span>Backend</span><span>{backend}</span></div>
              </div>
            </section>
          )}

          <section className="kpi-strip">
            {(() => {
              const nPorts = activePoints[0]?.n_ports ?? stats?.n_ports ?? 2;
              const isBalunView = nPorts === 4 && sourceMode === "benchmark" && benchmark === "balun";
              const solveCard = (
                <div className="kpi">
                  <div className="kpi-label">Solve time</div>
                  <div className="kpi-value">
                    {msPerPt !== null ? (
                      <>
                        {msPerPt.toFixed(0)}
                        <span className="kpi-unit">ms/pt</span>
                      </>
                    ) : "—"}
                  </div>
                  <div className="kpi-sub">
                    {running
                      ? `${progress.done}/${progress.total} pts`
                      : lastElapsedMs !== null
                        ? `${(lastElapsedMs / 1000).toFixed(2)} s total`
                        : "idle"}
                  </div>
                </div>
              );
              const recipCard = (
                <div className="kpi">
                  <div className="kpi-label">Reciprocity err</div>
                  <div className="kpi-value">
                    {displaySummary ? displaySummary.max_reciprocity_err.toExponential(2) : "—"}
                  </div>
                  <div className="kpi-sub">max |Sᵢⱼ − Sⱼᵢ|</div>
                </div>
              );
              const passivCard = (
                <div className="kpi">
                  <div className="kpi-label">Passivity margin</div>
                  <div className="kpi-value">
                    {displaySummary ? displaySummary.min_passivity_margin.toExponential(2) : "—"}
                  </div>
                  <div className="kpi-sub">min(1 − Σ|S|²)</div>
                </div>
              );

              if (isBalunView) {
                return (
                  <>
                    <div className="kpi">
                      <div className="kpi-label">IL_diff (best)</div>
                      <div className="kpi-value">
                        {displaySummary?.balun_il_best_db != null ? (
                          <>
                            {displaySummary.balun_il_best_db.toFixed(2)}
                            <span className="kpi-unit">dB</span>
                          </>
                        ) : "—"}
                      </div>
                      <div className="kpi-sub">
                        {displaySummary?.f_balun_il_best_ghz != null
                          ? `@ ${displaySummary.f_balun_il_best_ghz.toFixed(1)} GHz`
                          : "4→3 reduction"}
                      </div>
                    </div>
                    <div className="kpi">
                      <div className="kpi-label">CMRR @ best</div>
                      <div className="kpi-value">
                        {displaySummary?.balun_cmrr_at_best_db != null ? (
                          <>
                            {displaySummary.balun_cmrr_at_best_db.toFixed(1)}
                            <span className="kpi-unit">dB</span>
                          </>
                        ) : "—"}
                      </div>
                      <div className="kpi-sub">diff / comm</div>
                    </div>
                    <div className="kpi">
                      <div className="kpi-label">ΔA / Δφ</div>
                      <div className="kpi-value">
                        {displaySummary?.balun_amp_imb_at_best_db != null &&
                        displaySummary?.balun_phase_imb_at_best_deg != null
                          ? `${displaySummary.balun_amp_imb_at_best_db >= 0 ? "+" : ""}${displaySummary.balun_amp_imb_at_best_db.toFixed(2)} / ${displaySummary.balun_phase_imb_at_best_deg >= 0 ? "+" : ""}${displaySummary.balun_phase_imb_at_best_deg.toFixed(1)}°`
                          : "—"}
                      </div>
                      <div className="kpi-sub">dB / deg @ best</div>
                    </div>
                    <div className="kpi">
                      <div className="kpi-label">k_low</div>
                      <div className="kpi-value">
                        {displaySummary?.k_low != null ? displaySummary.k_low.toFixed(3) : "—"}
                      </div>
                      <div className="kpi-sub">coupling coeff</div>
                    </div>
                    {recipCard}
                    {passivCard}
                    {solveCard}
                  </>
                );
              }

              if (nPorts === 4) {
                return (
                  <>
                    <div className="kpi">
                      <div className="kpi-label">Lp / Ls</div>
                      <div className="kpi-value">
                        {displaySummary?.lp_low_nh != null && displaySummary?.ls_low_nh != null ? (
                          <>
                            {displaySummary.lp_low_nh.toFixed(3)} / {displaySummary.ls_low_nh.toFixed(3)}
                            <span className="kpi-unit">nH</span>
                          </>
                        ) : "—"}
                      </div>
                      <div className="kpi-sub">f_start self L</div>
                    </div>
                    <div className="kpi">
                      <div className="kpi-label">k_low</div>
                      <div className="kpi-value">
                        {displaySummary?.k_low != null ? displaySummary.k_low.toFixed(3) : "—"}
                      </div>
                      <div className="kpi-sub">M / √(Lp·Ls)</div>
                    </div>
                    <div className="kpi">
                      <div className="kpi-label">|k|√(QpQs)</div>
                      <div className="kpi-value">
                        {displaySummary?.k_sqrt_qp_qs_peak != null ? displaySummary.k_sqrt_qp_qs_peak.toFixed(2) : "—"}
                      </div>
                      <div className="kpi-sub">
                        {displaySummary?.f_kq_peak_ghz != null ? `@ ${displaySummary.f_kq_peak_ghz.toFixed(1)} GHz` : "peak FoM"}
                      </div>
                    </div>
                    <div className="kpi">
                      <div className="kpi-label">IL_min (best)</div>
                      <div className="kpi-value">
                        {displaySummary?.il_min_best_db != null ? (
                          <>
                            {displaySummary.il_min_best_db.toFixed(2)}
                            <span className="kpi-unit">dB</span>
                          </>
                        ) : "—"}
                      </div>
                      <div className="kpi-sub">
                        {displaySummary?.f_il_min_ghz != null ? `@ ${displaySummary.f_il_min_ghz.toFixed(1)} GHz` : "G_max"}
                      </div>
                    </div>
                    {recipCard}
                    {passivCard}
                    {solveCard}
                  </>
                );
              }

              return (
                <>
                  <div className="kpi">
                    <div className="kpi-label">{nPorts === 3 ? "CT sym err" : "R_dc"}</div>
                    <div className="kpi-value">
                      {nPorts === 3 ? (
                        displaySummary?.ct_sym_err_max != null ? (
                          <>
                            {(displaySummary.ct_sym_err_max * 100).toFixed(2)}
                            <span className="kpi-unit">%</span>
                          </>
                        ) : "—"
                      ) : displaySummary?.r_dc_ohm != null ? (
                        <>
                          {displaySummary.r_dc_ohm.toFixed(4)}
                          <span className="kpi-unit">Ω</span>
                        </>
                      ) : "—"}
                    </div>
                    <div className="kpi-sub">{nPorts === 3 ? "max |S11−S22|" : "2-port DC"}</div>
                  </div>
                  <div className="kpi">
                    <div className="kpi-label">L_low</div>
                    <div className="kpi-value">
                      {displaySummary?.l_low_nh != null ? (
                        <>
                          {displaySummary.l_low_nh.toFixed(4)}
                          <span className="kpi-unit">nH</span>
                        </>
                      ) : "—"}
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
                      {displaySummary?.srf_ghz != null ? (
                        <>
                          {displaySummary.srf_ghz.toFixed(2)}
                          <span className="kpi-unit">GHz</span>
                        </>
                      ) : activePoints.length > 0 ? (
                        <>
                          &gt;{activePoints[activePoints.length - 1].freq_ghz.toFixed(0)}
                          <span className="kpi-unit">GHz</span>
                        </>
                      ) : "—"}
                    </div>
                    <div className="kpi-sub">Im(Z_diff) = 0</div>
                  </div>
                  {recipCard}
                  {passivCard}
                  {solveCard}
                </>
              );
            })()}
          </section>

          <section className="top-split">
            <MeshViewer3D geometry={geometry} stats={stats} />
            <SmithChart points={activePoints} />
          </section>

          <RfPlots points={activePoints} summary={displaySummary} isBalun={sourceMode === "benchmark" && benchmark === "balun"} />

          <section className="card">
            <div className="card-head">
              <div className="card-heading">
                <span className="card-title">Sweep data</span>
                <span className="card-sub">
                  {activePoints.length} point{activePoints.length === 1 ? "" : "s"}
                  {running ? " · streaming" : ""}
                </span>
              </div>
            </div>
            <div className="table-wrap">
              {(() => {
                const nPorts = activePoints[0]?.n_ports ?? stats?.n_ports ?? 2;
                const isBalunView = nPorts === 4 && sourceMode === "benchmark" && benchmark === "balun";
                if (isBalunView) {
                  return (
                    <table className="data-table">
                      <thead>
                        <tr>
                          <th>f [GHz]</th>
                          <th>IL_diff [dB]</th>
                          <th>S11 [dB]</th>
                          <th>ΔA [dB]</th>
                          <th>Δφ [deg]</th>
                          <th>CMRR [dB]</th>
                          <th>Recip err</th>
                          <th>Passiv min</th>
                        </tr>
                      </thead>
                      <tbody>
                        {activePoints.map((p) => (
                          <tr key={p.freq_hz}>
                            <td>{p.freq_ghz.toFixed(3)}</td>
                            <td>{p.balun ? p.balun.il_diff_db.toFixed(2) : "—"}</td>
                            <td>{p.balun ? p.balun.s11_db.toFixed(2) : "—"}</td>
                            <td>{p.balun ? p.balun.amp_imb_db.toFixed(3) : "—"}</td>
                            <td>{p.balun ? p.balun.phase_imb_deg.toFixed(2) : "—"}</td>
                            <td>{p.balun ? p.balun.cmrr_db.toFixed(1) : "—"}</td>
                            <td>{p.reciprocity_err.toExponential(2)}</td>
                            <td>{p.min_passivity_margin.toExponential(2)}</td>
                          </tr>
                        ))}
                        {activePoints.length === 0 && (
                          <tr><td colSpan={8} className="table-empty">No sweep points yet.</td></tr>
                        )}
                      </tbody>
                    </table>
                  );
                }
                if (nPorts === 4) {
                  return (
                    <table className="data-table">
                      <thead>
                        <tr>
                          <th>f [GHz]</th>
                          <th>Lp [nH]</th>
                          <th>Ls [nH]</th>
                          <th>k</th>
                          <th>|k|√(QpQs)</th>
                          <th>IL_min [dB]</th>
                          <th>Recip err</th>
                          <th>Passiv min</th>
                        </tr>
                      </thead>
                      <tbody>
                        {activePoints.map((p) => (
                          <tr key={p.freq_hz}>
                            <td>{p.freq_ghz.toFixed(3)}</td>
                            <td>{p.xfmr ? p.xfmr.lp_nh.toFixed(4) : "—"}</td>
                            <td>{p.xfmr ? p.xfmr.ls_nh.toFixed(4) : "—"}</td>
                            <td>{p.xfmr ? p.xfmr.k.toFixed(4) : "—"}</td>
                            <td>{p.xfmr ? p.xfmr.k_sqrt_qp_qs.toFixed(2) : "—"}</td>
                            <td>{p.xfmr?.il_min_db != null ? p.xfmr.il_min_db.toFixed(2) : "—"}</td>
                            <td>{p.reciprocity_err.toExponential(2)}</td>
                            <td>{p.min_passivity_margin.toExponential(2)}</td>
                          </tr>
                        ))}
                        {activePoints.length === 0 && (
                          <tr><td colSpan={8} className="table-empty">No sweep points yet.</td></tr>
                        )}
                      </tbody>
                    </table>
                  );
                }
                return (
                  <table className="data-table">
                    <thead>
                      <tr>
                        <th>f [GHz]</th>
                        <th>R_diff [Ω]</th>
                        <th>L_diff [nH]</th>
                        <th>Q_diff</th>
                        <th>S11 [dB]</th>
                        <th>S21 [dB]</th>
                        <th>Recip err</th>
                        <th>Passiv min</th>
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
                        <tr><td colSpan={8} className="table-empty">No sweep points yet.</td></tr>
                      )}
                    </tbody>
                  </table>
                );
              })()}
            </div>
          </section>
        </main>
      </div>
    </div>
  );
}
