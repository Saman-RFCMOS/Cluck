export type BenchmarkName = "bar" | "ind1t" | "ind2t" | "txline";
export type MeshQuality = "interactive" | "uniform" | "signoff";
export type TouchstoneFmt = "ri" | "ma";
export type GreensMode = "stratified" | "homogeneous";

export interface ComplexVal {
  re: number;
  im: number;
}

export interface LutInfo {
  eps_ref: number;
  bottom_is_pec: boolean;
  n_z: number;
  n_rho: number;
  n_freq: number;
  n_conf: number;
}

export interface MeshStats {
  label: string;
  substrate_um: number;
  n_filaments: number;
  n_panels: number;
  n_nodes: number;
  system_dim: number;
  n_ports: number;
  bbox_um: [number, number, number, number, number, number];
}

export interface PointExport {
  freq_hz: number;
  freq_ghz: number;
  n_ports: number;
  r_diff_ohm: number | null;
  l_diff_nh: number | null;
  q_diff: number | null;
  s11_db: number;
  s21_db: number | null;
  reciprocity_err: number;
  min_passivity_margin: number;
  s_matrix: ComplexVal[];
  z_matrix: ComplexVal[];
}

export interface SweepSummary {
  r_dc_ohm: number | null;
  l_low_nh: number | null;
  q_peak: number | null;
  f_q_peak_ghz: number | null;
  srf_ghz: number | null;
  max_reciprocity_err: number;
  min_passivity_margin: number;
}

export interface SweepExport {
  label: string;
  z0_ohm: number;
  summary: SweepSummary;
  points: PointExport[];
  touchstone_snp: string;
  csv: string;
}

export interface MeshGeometry {
  filaments: Float32Array;
  panels: Float32Array;
}

export type WorkerRequest =
  | {
      type: "init";
      id: number;
      lutBytes: ArrayBuffer | null;
      epsRHomogeneous: number;
    }
  | {
      type: "setGreens";
      id: number;
      mode: GreensMode;
      epsR: number;
      lutBytes?: ArrayBuffer;
    }
  | {
      type: "loadBenchmark";
      id: number;
      name: BenchmarkName;
      substrateUm: number;
      quality: MeshQuality;
      fMaxHz: number;
    }
  | {
      type: "loadGds";
      id: number;
      label: string;
      bytes: ArrayBuffer;
      topCell: string | null;
      substrateUm: number;
      quality: MeshQuality;
      maxCellUm: number;
      fMaxHz: number;
    }
  | {
      type: "benchmarkGds";
      id: number;
      name: BenchmarkName;
    }
  | {
      type: "sweep";
      id: number;
      fStartHz: number;
      fStopHz: number;
      points: number;
      logSpaced: boolean;
      z0Ohm: number;
      format: TouchstoneFmt;
    }
  | {
      type: "exportTouchstone";
      id: number;
      format: TouchstoneFmt;
    };

export type WorkerResponse =
  | {
      type: "ready";
      id: number;
      backend: string;
      lutInfo: LutInfo | null;
    }
  | {
      type: "greensUpdated";
      id: number;
      lutInfo: LutInfo | null;
      mode: GreensMode;
    }
  | {
      type: "meshLoaded";
      id: number;
      stats: MeshStats;
      filaments: Float32Array;
      panels: Float32Array;
    }
  | {
      type: "benchmarkGdsBytes";
      id: number;
      name: BenchmarkName;
      bytes: ArrayBuffer;
    }
  | {
      type: "sweepProgress";
      id: number;
      done: number;
      total: number;
      elapsedMs: number;
      point: PointExport;
    }
  | {
      type: "sweepDone";
      id: number;
      elapsedMs: number;
      result: SweepExport;
    }
  | {
      type: "touchstone";
      id: number;
      format: TouchstoneFmt;
      content: string;
    }
  | {
      type: "error";
      id: number;
      message: string;
    };
