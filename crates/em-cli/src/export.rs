//! Frequency grids, RF summary extraction (peak Q, SRF), CSV export, and console tables.

use em_solver::FreqPointResult;
use std::fmt::Write;
use std::fs;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct SweepSummary {
    pub r_dc_ohm: Option<f64>,
    pub l_low_nh: Option<f64>,
    pub q_peak: Option<f64>,
    pub f_q_peak_ghz: Option<f64>,
    pub srf_ghz: Option<f64>,
    pub max_reciprocity_err: f64,
    pub min_passivity_margin: f64,
}

/// Build an ascending frequency grid [Hz] (log-spaced if `log_spaced` and `f_start > 0`).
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

/// Extract peak Q, low-frequency L, linear-interpolated SRF, reciprocity, and passivity margins.
pub fn summarize_sweep(results: &[FreqPointResult], r_dc_ohm: Option<f64>) -> SweepSummary {
    let mut max_recip = 0.0_f64;
    let mut min_passiv = f64::INFINITY;
    let mut q_peak: Option<(f64, f64)> = None;
    let mut srf_ghz: Option<f64> = None;

    // First inductive (Im(Y) < 0) -> capacitive (Im(Y) >= 0) zero crossing of Im(Y_diff).
    let diff_z = |pt: &FreqPointResult| -> Option<em_solver::C64> {
        if pt.z_diff.is_some() {
            pt.z_diff
        } else if pt.n_ports >= 3 {
            Some(pt.z(0, 0) + pt.z(1, 1) - pt.z(0, 1) - pt.z(1, 0))
        } else {
            None
        }
    };
    for pair in results.windows(2) {
        if let (Some(z0), Some(z1)) = (diff_z(&pair[0]), diff_z(&pair[1])) {
            if z0.norm_sq() > 1e-36 && z1.norm_sq() > 1e-36 {
                let y0_im = z0.inv().im;
                let y1_im = z1.inv().im;
                if y0_im.is_finite() && y1_im.is_finite() && y0_im < 0.0 && y1_im >= 0.0 {
                    let t = -y0_im / (y1_im - y0_im);
                    let f = pair[0].freq_hz + t * (pair[1].freq_hz - pair[0].freq_hz);
                    srf_ghz = Some(f * 1e-9);
                    break;
                }
            }
        }
    }
    let srf_limit_ghz = srf_ghz.unwrap_or(f64::INFINITY);

    for pt in results {
        max_recip = max_recip.max(pt.reciprocity_err());
        min_passiv = min_passiv.min(pt.min_passivity_eig());
        let f_ghz = pt.freq_hz * 1e-9;
        if f_ghz < srf_limit_ghz {
            if let Some(q) = pt.q_diff() {
                if q > 0.0 && q_peak.map(|(qp, _)| q > qp).unwrap_or(true) {
                    q_peak = Some((q, f_ghz));
                }
            }
        }
    }

    let l_low_nh = results
        .iter()
        .find_map(|pt| pt.l_diff_h().map(|l| l * 1e9));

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

fn mag_to_db(mag: f64) -> f64 {
    20.0 * mag.max(1e-15).log10()
}

pub fn format_csv(results: &[FreqPointResult]) -> String {
    let mut out = String::from(
        "freq_ghz,r_diff_ohm,l_diff_nh,q_diff,reciprocity_err,min_passivity_margin,s11_db,s21_db\n",
    );
    for pt in results {
        let f_ghz = pt.freq_hz * 1e-9;
        let r_diff = pt.r_diff_ohm().map(|v| format!("{v:.6}")).unwrap_or_default();
        let l_diff = pt.l_diff_h().map(|v| format!("{:.6}", v * 1e9)).unwrap_or_default();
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

pub fn write_csv(path: impl AsRef<Path>, results: &[FreqPointResult]) -> std::io::Result<()> {
    let path = path.as_ref();
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    fs::write(path, format_csv(results))
}

pub fn format_console_table(results: &[FreqPointResult]) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "{:>9} | {:>10} | {:>10} | {:>8} | {:>9} | {:>9} | {:>9} | {:>9}",
        "f [GHz]", "R_diff[Ω]", "L_diff[nH]", "Q_diff", "S11 [dB]", "S21 [dB]", "RecipErr", "PassivMin"
    );
    let _ = writeln!(out, "{}", "-".repeat(94));
    for pt in results {
        let f_ghz = pt.freq_hz * 1e-9;
        let r_s = pt
            .r_diff_ohm()
            .map(|v| format!("{v:.4}"))
            .unwrap_or_else(|| "-".into());
        let l_s = pt
            .l_diff_h()
            .map(|v| format!("{:.4}", v * 1e9))
            .unwrap_or_else(|| "-".into());
        let q_s = pt
            .q_diff()
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "-".into());
        let s11_s = format!("{:.2}", mag_to_db(pt.s(0, 0).abs()));
        let s21_s = if pt.n_ports >= 2 {
            format!("{:.2}", mag_to_db(pt.s(1, 0).abs()))
        } else {
            "-".into()
        };
        let recip = pt.reciprocity_err();
        let passiv = (0..pt.n_ports)
            .map(|c| pt.passivity_margin_col(c))
            .fold(f64::INFINITY, f64::min);
        let _ = writeln!(
            out,
            "{f_ghz:>9.3} | {r_s:>10} | {l_s:>10} | {q_s:>8} | {s11_s:>9} | {s21_s:>9} | {recip:>9.2e} | {passiv:>9.2e}"
        );
    }
    out
}
