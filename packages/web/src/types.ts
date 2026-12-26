export type BenchmarkName =
  | "bar"
  | "ind1t"
  | "ind2t"
  | "txline"
  | "ind_ct"
  | "xfmr_planar"
  | "xfmr_stacked"
  | "balun";
export type MeshQuality = "interactive" | "uniform" | "signoff";
export type TouchstoneFmt = "ri" | "ma";
export type GreensMode = "stratified" | "homogeneous";

export interface ComplexVal {
  re: number;
  im: number;
}

export interface IndCtMetrics {
  r_diff_ohm: number;
  l_diff_nh: number;
  q_diff: number;
  l_diff_ct_gnd_nh: number | null;
  ct_sym_err: number | null;
}

export interface TransformerMetrics {
  lp_nh: number;
  ls_nh: number;
  m_nh: number;
  k: number;
  qp: number;
  qs: number;
  k_sqrt_qp_qs: number;
  il_min_db: number | null;
}

export interface BalunMetrics {
  il_diff_db: number;
  s11_db: number;
  amp_imb_db: number;
  phase_imb_deg: number;
  cmrr_db: number;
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
  ind_ct: IndCtMetrics | null;
  xfmr: TransformerMetrics | null;
  balun: BalunMetrics | null;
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
  ct_sym_err_max: number | null;
  lp_low_nh: number | null;
  ls_low_nh: number | null;
  k_low: number | null;
  k_sqrt_qp_qs_peak: number | null;
  f_kq_peak_ghz: number | null;
  il_min_best_db: number | null;
  f_il_min_ghz: number | null;
  balun_il_best_db: number | null;
  f_balun_il_best_ghz: number | null;
  balun_cmrr_at_best_db: number | null;
  balun_amp_imb_at_best_db: number | null;
  balun_phase_imb_at_best_deg: number | null;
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
