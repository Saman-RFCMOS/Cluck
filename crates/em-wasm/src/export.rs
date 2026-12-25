//! Touchstone v1.0, CSV, frequency grid, and JSON result payloads for browser UI.

use em_solver::{FreqPointResult, C64};
use serde::Serialize;
use std::fmt::Write;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TouchstoneFormat {
    Ri,
    Ma,
}

impl TouchstoneFormat {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "ri" => Ok(Self::Ri),
            "ma" => Ok(Self::Ma),
            other => Err(format!("invalid touchstone format '{other}' (expected 'ri' or 'ma')")),
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct PointExport {
    pub freq_hz: f64,
    pub freq_ghz: f64,
    pub n_ports: usize,
    pub r_diff_ohm: Option<f64>,
    pub l_diff_nh: Option<f64>,
    pub q_diff: Option<f64>,
    pub s11_db: f64,
    pub s21_db: Option<f64>,
    pub reciprocity_err: f64,
    pub min_passivity_margin: f64,
    pub s_matrix: Vec<C64>,
    pub z_matrix: Vec<C64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct SweepSummary {
    pub r_dc_ohm: Option<f64>,
    pub l_low_nh: Option<f64>,
    pub q_peak: Option<f64>,
    pub f_q_peak_ghz: Option<f64>,
    pub srf_ghz: Option<f64>,
    pub max_reciprocity_err: f64,
    pub min_passivity_margin: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct SweepExport {
    pub label: String,
    pub z0_ohm: f64,
    pub summary: SweepSummary,
    pub points: Vec<PointExport>,
    pub touchstone_snp: String,
    pub csv: String,
}

#[derive(Debug, Clone)]
pub struct TouchstoneMeta<'a> {
    pub label: &'a str,
    pub substrate_um: f64,
    pub greens_desc: &'a str,
    pub z0_ohm: f64,
    pub format: TouchstoneFormat,
    pub summary: &'a SweepSummary,
}

fn mag_to_db(mag: f64) -> f64 {
    20.0 * mag.max(1e-15).log10()
}

pub fn build_freq_grid(f_start_hz: f64, f_stop_hz: f64, points: usize, log_spaced: bool) -> Vec<f64> {
    let n = points.max(1);
    if n == 1 || (f_stop_hz - f_start_hz).abs() <= 1e-12 {
        return vec![f_start_hz];
    }
    if log_spaced && f_start_hz > 0.0 && f_stop_hz > f_start_hz {
        let log_a = f_start_hz.ln();
        let log_b = f_stop_hz.ln();
        (0..n)
            .map(|i| {
                let t = i as f64 / (n - 1) as f64;
                (log_a + t * (log_b - log_a)).exp()
            })
            .collect()
    } else {
        (0..n)
            .map(|i| {
                let t = i as f64 / (n - 1) as f64;
                f_start_hz + t * (f_stop_hz - f_start_hz)
            })
            .collect()
    }
}

pub fn to_point_export(pt: &FreqPointResult) -> PointExport {
    let min_passiv = (0..pt.n_ports)
        .map(|c| pt.passivity_margin_col(c))
        .fold(f64::INFINITY, f64::min);
    let s11_db = mag_to_db(pt.s(0, 0).abs());
    let s21_db = if pt.n_ports >= 2 {
        Some(mag_to_db(pt.s(1, 0).abs()))
    } else {
        None
    };

    PointExport {
        freq_hz: pt.freq_hz,
        freq_ghz: pt.freq_hz * 1e-9,
        n_ports: pt.n_ports,
        r_diff_ohm: pt.r_diff_ohm(),
        l_diff_nh: pt.l_diff_h().map(|l| l * 1e9),
        q_diff: pt.q_diff(),
        s11_db,
        s21_db,
        reciprocity_err: pt.reciprocity_err(),
        min_passivity_margin: if min_passiv.is_finite() { min_passiv } else { 0.0 },
        s_matrix: pt.s_matrix.clone(),
        z_matrix: pt.z_matrix.clone(),
    }
}

pub fn summarize_sweep(results: &[FreqPointResult], r_dc_ohm: Option<f64>) -> SweepSummary {
    let mut max_recip = 0.0_f64;
    let mut min_passiv = f64::INFINITY;
    let mut q_peak: Option<(f64, f64)> = None;
    let mut srf_ghz: Option<f64> = None;

    for pt in results {
        max_recip = max_recip.max(pt.reciprocity_err());
        for col in 0..pt.n_ports {
            min_passiv = min_passiv.min(pt.passivity_margin_col(col));
        }
        if let Some(q) = pt.q_diff() {
            if q > 0.0 && q_peak.map(|(qp, _)| q > qp).unwrap_or(true) {
                q_peak = Some((q, pt.freq_hz * 1e-9));
            }
        }
    }

    for pair in results.windows(2) {
        if let (Some(z0), Some(z1)) = (pair[0].z_diff, pair[1].z_diff) {
            if z0.im > 0.0 && z1.im <= 0.0 {
                let t = z0.im / (z0.im - z1.im);
                let f = pair[0].freq_hz + t * (pair[1].freq_hz - pair[0].freq_hz);
                srf_ghz = Some(f * 1e-9);
                break;
            }
        }
    }

    let l_low_nh = results.iter().find_map(|pt| pt.l_diff_h().map(|l| l * 1e9));

    SweepSummary {
        r_dc_ohm,
        l_low_nh,
        q_peak: q_peak.map(|x| x.0),
        f_q_peak_ghz: q_peak.map(|x| x.1),
        srf_ghz,
        max_reciprocity_err: max_recip,
        min_passivity_margin: if min_passiv.is_finite() { min_passiv } else { 0.0 },
    }
}

fn push_pair(out: &mut String, val: C64, format: TouchstoneFormat) {
    match format {
        TouchstoneFormat::Ri => {
            let _ = write!(out, "  {:+.8e} {:+.8e}", val.re, val.im);
        }
        TouchstoneFormat::Ma => {
            let mag = val.abs();
            let ang_deg = val.im.atan2(val.re).to_degrees();
            let _ = write!(out, "  {:.8e} {:+.6}", mag, ang_deg);
        }
    }
}

pub fn format_touchstone(results: &[FreqPointResult], meta: &TouchstoneMeta<'_>) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "! Cluck 2.5D Stratified PEEC Solver (em-wasm v0.1.0)");
    let _ = writeln!(out, "! Stackup: IHP SG13G2 ({:.0} um bulk)", meta.substrate_um);
    let _ = writeln!(out, "! Greens: {}", meta.greens_desc);
    let _ = writeln!(out, "! Cell: {}", meta.label);
    let r_dc_str = meta
        .summary
        .r_dc_ohm
        .map(|v| format!("{v:.4} Ohm"))
        .unwrap_or_else(|| "N/A".into());
    let l_str = meta
        .summary
        .l_low_nh
        .map(|v| format!("{v:.4} nH"))
        .unwrap_or_else(|| "N/A".into());
    let q_str = match (meta.summary.q_peak, meta.summary.f_q_peak_ghz) {
        (Some(q), Some(fq)) => format!("{q:.2} @ {fq:.2} GHz"),
        _ => "N/A".into(),
    };
    let srf_str = meta
        .summary
        .srf_ghz
        .map(|f| format!("{f:.2} GHz"))
        .unwrap_or_else(|| "out of band".into());
    let _ = writeln!(
        out,
        "! R_dc: {r_dc_str} | L_low: {l_str} | Q_peak: {q_str} | SRF: {srf_str}"
    );

    let fmt_tok = match meta.format {
        TouchstoneFormat::Ri => "RI",
        TouchstoneFormat::Ma => "MA",
    };
    let _ = writeln!(out, "# GHZ S {fmt_tok} R {:.3}", meta.z0_ohm);

    for pt in results {
        let f_ghz = pt.freq_hz * 1e-9;
        let np = pt.n_ports;
        let _ = write!(out, "{f_ghz:.8}");

        if np == 1 {
            push_pair(&mut out, pt.s(0, 0), meta.format);
            out.push('\n');
        } else if np == 2 {
            // Touchstone v1.0 2-port order: S11, S21, S12, S22
            push_pair(&mut out, pt.s(0, 0), meta.format);
            push_pair(&mut out, pt.s(1, 0), meta.format);
            push_pair(&mut out, pt.s(0, 1), meta.format);
            push_pair(&mut out, pt.s(1, 1), meta.format);
            out.push('\n');
        } else {
            for row in 0..np {
                if row > 0 {
                    out.push_str("          ");
                }
                for col in 0..np {
                    if col > 0 && col % 4 == 0 {
                        out.push_str("\n          ");
                    }
                    push_pair(&mut out, pt.s(row, col), meta.format);
                }
                out.push('\n');
            }
        }
    }
    out
}

pub fn format_csv(results: &[FreqPointResult]) -> String {
    let mut out = String::from(
        "freq_ghz,r_diff_ohm,l_diff_nh,q_diff,reciprocity_err,min_passivity_margin,s11_db,s21_db\n",
    );
    for pt in results {
        let f_ghz = pt.freq_hz * 1e-9;
        let r_diff = pt.r_diff_ohm().map(|v| format!("{v:.6}")).unwrap_or_default();
        let l_diff = pt
            .l_diff_h()
            .map(|v| format!("{:.6}", v * 1e9))
            .unwrap_or_default();
        let q_diff = pt.q_diff().map(|v| format!("{v:.4}")).unwrap_or_default();
        let recip = pt.reciprocity_err();
        let passiv = (0..pt.n_ports)
            .map(|c| pt.passivity_margin_col(c))
            .fold(f64::INFINITY, f64::min);
        let s11_db = mag_to_db(pt.s(0, 0).abs());
        let s21_db = if pt.n_ports >= 2 {
            format!("{:.4}", mag_to_db(pt.s(1, 0).abs()))
        } else {
            String::new()
        };
        let _ = writeln!(
            out,
            "{f_ghz:.6},{r_diff},{l_diff},{q_diff},{recip:.3e},{passiv:.3e},{s11_db:.4},{s21_db}"
        );
    }
    out
}
