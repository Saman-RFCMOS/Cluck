/// <reference lib="webworker" />

import initWasm, { WasmCluckSolver } from "../wasm/em_wasm.js";
import wasmUrl from "../wasm/em_wasm_bg.wasm?url";
import type { LutInfo, MeshStats, PointExport, SweepExport, WorkerRequest, WorkerResponse } from "../types";

const ctx: DedicatedWorkerGlobalScope = self as unknown as DedicatedWorkerGlobalScope;

let solver: WasmCluckSolver | null = null;
let wasmReady = false;

function post(msg: WorkerResponse, transfer?: Transferable[]) {
  if (transfer && transfer.length > 0) {
    ctx.postMessage(msg, transfer);
  } else {
    ctx.postMessage(msg);
  }
}

function sendMesh(id: number, stats: MeshStats) {
  if (!solver) throw new Error("Solver not initialized");
  const filaments = new Float32Array(solver.filament_geometry_f32());
  const panels = new Float32Array(solver.panel_geometry_f32());
  post(
    {
      type: "meshLoaded",
      id,
      stats,
      filaments,
      panels,
    },
    [filaments.buffer as ArrayBuffer, panels.buffer as ArrayBuffer]
  );
}

ctx.onmessage = async (ev: MessageEvent<WorkerRequest>) => {
  const req = ev.data;
  try {
    if (req.type === "init") {
      if (!wasmReady) {
        await initWasm({ module_or_path: wasmUrl });
        wasmReady = true;
      }
      solver = new WasmCluckSolver();
      let lutInfo: LutInfo | null = null;
      if (req.lutBytes) {
        const infoJson = solver.load_greens_lut(new Uint8Array(req.lutBytes));
        lutInfo = JSON.parse(infoJson) as LutInfo;
      } else {
        solver.set_homogeneous(req.epsRHomogeneous);
      }
      post({
        type: "ready",
        id: req.id,
        backend: solver.backend_info(),
        lutInfo,
      });
      return;
    }

    if (!solver) {
      throw new Error("Solver is not initialized yet");
    }

    switch (req.type) {
      case "setGreens": {
        let lutInfo: LutInfo | null = null;
        if (req.mode === "stratified") {
          if (!req.lutBytes) throw new Error("CLKG LUT bytes missing");
          lutInfo = JSON.parse(solver.load_greens_lut(new Uint8Array(req.lutBytes))) as LutInfo;
        } else {
          solver.set_homogeneous(req.epsR);
        }
        post({ type: "greensUpdated", id: req.id, lutInfo, mode: req.mode });
        return;
      }
      case "loadBenchmark": {
        const raw = solver.load_benchmark(req.name, req.substrateUm, req.quality, req.fMaxHz);
        sendMesh(req.id, JSON.parse(raw) as MeshStats);
        return;
      }
      case "loadGds": {
        const raw = solver.load_gds(
          req.label,
          new Uint8Array(req.bytes),
          req.topCell,
          req.substrateUm,
          req.quality,
          req.maxCellUm,
          req.fMaxHz
        );
        sendMesh(req.id, JSON.parse(raw) as MeshStats);
        return;
      }
      case "benchmarkGds": {
        const bytes = new Uint8Array(WasmCluckSolver.benchmark_gds_bytes(req.name));
        post(
          {
            type: "benchmarkGdsBytes",
            id: req.id,
            name: req.name,
            bytes: bytes.buffer as ArrayBuffer,
          },
          [bytes.buffer as ArrayBuffer]
        );
        return;
      }
      case "sweep": {
        const t0 = performance.now();
        const raw = solver.solve_sweep_json(
          req.fStartHz,
          req.fStopHz,
          req.points,
          req.logSpaced,
          req.z0Ohm,
          req.format,
          (payload: string) => {
            const parsed = JSON.parse(payload) as {
              done: number;
              total: number;
              point: PointExport;
            };
            post({
              type: "sweepProgress",
              id: req.id,
              done: parsed.done,
              total: parsed.total,
              elapsedMs: performance.now() - t0,
              point: parsed.point,
            });
          }
        );
        const result = JSON.parse(raw) as SweepExport;
        post({
          type: "sweepDone",
          id: req.id,
          elapsedMs: performance.now() - t0,
          result,
        });
        return;
      }
      case "exportTouchstone": {
        const content = solver.export_touchstone(req.format);
        post({
          type: "touchstone",
          id: req.id,
          format: req.format,
          content,
        });
        return;
      }
    }
  } catch (err) {
    post({
      type: "error",
      id: req.id,
      message: err instanceof Error ? err.message : String(err),
    });
  }
};
