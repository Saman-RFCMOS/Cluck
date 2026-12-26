//! Multi-port RF figures of merit: mixed-mode S_dd, transformer k/IL_min,
//! center-tap inductor symmetry, and S-domain 4->3 port balun reduction.

use em_solver::{FreqPointResult, C64};
use serde::Serialize;
use std::f64::consts::{PI, SQRT_2};

#[inline]
fn c_add(a: C64, b: C64) -> C64 {
    C64::new(a.re + b.re, a.im + b.im)
}

#[inline]
fn c_sub(a: C64, b: C64) -> C64 {
    C64::new(a.re - b.re, a.im - b.im)
}

#[inline]
fn c_mul(a: C64, b: C64) -> C64 {
    C64::new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}

#[inline]
fn c_div(a: C64, b: C64) -> Option<C64> {
    let d = b.re * b.re + b.im * b.im;
    if d <= 1e-36 || !d.is_finite() {
        None
    } else {
        Some(C64::new((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d))
    }
}

#[inline]
fn wrap_deg_180(deg: f64) -> f64 {
    let mut d = (deg + 180.0).rem_euclid(360.0) - 180.0;
    if d <= -180.0 {
        d += 360.0;
    }
    d
}

#[inline]
fn to_db(mag: f64) -> f64 {
    20.0 * mag.max(1e-18).log10()
}

/// 3-port center-tapped inductor figures of merit (port order: 0=P+, 1=P-, 2=CT).
#[derive(Debug, Clone, Serialize)]
pub struct IndCtMetrics {
    /// Floating-CT differential resistance [Ohm].
    pub r_diff_ohm: f64,
    /// Floating-CT differential inductance [nH].
    pub l_diff_nh: f64,
    /// Floating-CT differential quality factor.
    pub q_diff: f64,
    /// Grounded-CT differential inductance [nH] (Schur elimination of port 3).
    pub l_diff_ct_gnd_nh: Option<f64>,
    /// Relative symmetry error |Z11^(3g) - Z22^(3g)| / mean(|Z11^(3g)|, |Z22^(3g)|).
    pub ct_sym_err: Option<f64>,
    /// Grounded-CT half-winding resistance mismatch |R11^(3g) - R22^(3g)| [Ohm].
    pub ct_r_asym_ohm: Option<f64>,
    /// Grounded-CT reactance symmetry error |X11^(3g) - X22^(3g)| / mean(|X11^(3g)|, |X22^(3g)|).
    pub ct_x_sym_err: Option<f64>,
}

pub fn extract_ind_ct_metrics(pt: &FreqPointResult) -> Option<IndCtMetrics> {
    if pt.n_ports < 3 {
        return None;
    }
    let omega = 2.0 * PI * pt.freq_hz;
    if omega <= 0.0 {
        return None;
    }
    let z = |r, c| pt.z(r, c);
    let z_diff = c_sub(c_sub(c_add(z(0, 0), z(1, 1)), z(0, 1)), z(1, 0));
    let r_diff_ohm = z_diff.re;
    let l_diff_nh = (z_diff.im / omega) * 1e9;
    let q_diff = if z_diff.re.abs() > 1e-18 {
        z_diff.im / z_diff.re
    } else {
        0.0
    };

    let (l_diff_ct_gnd_nh, ct_sym_err, ct_r_asym_ohm, ct_x_sym_err) =
        if let Some(inv_z22) = c_div(C64::ONE, z(2, 2)) {
            let zg = |r, c| c_sub(z(r, c), c_mul(c_mul(z(r, 2), z(2, c)), inv_z22));
            let z00 = zg(0, 0);
            let z11 = zg(1, 1);
            let z01 = zg(0, 1);
            let z10 = zg(1, 0);
            let zdg = c_sub(c_sub(c_add(z00, z11), z01), z10);
            let denom = 0.5 * (z00.abs() + z11.abs());
            let sym = if denom > 1e-18 {
                Some(c_sub(z00, z11).abs() / denom)
            } else {
                None
            };
            let r_asym = Some((z00.re - z11.re).abs());
            let x_denom = 0.5 * (z00.im.abs() + z11.im.abs());
            let x_sym = if x_denom > 1e-18 {
                Some((z00.im - z11.im).abs() / x_denom)
            } else {
                None
            };
            (Some((zdg.im / omega) * 1e9), sym, r_asym, x_sym)
        } else {
            (None, None, None, None)
        };

    Some(IndCtMetrics {
        r_diff_ohm,
        l_diff_nh,
        q_diff,
        l_diff_ct_gnd_nh,
        ct_sym_err,
        ct_r_asym_ohm,
        ct_x_sym_err,
    })
}

/// 4-port differential transformer figures of merit (0=P+, 1=P-, 2=S+, 3=S-).
#[derive(Debug, Clone, Serialize)]
pub struct TransformerMetrics {
    pub lp_nh: f64,
    pub ls_nh: f64,
    pub m_nh: f64,
    /// Magnetic coupling coefficient k = M / sqrt(Lp * Ls).
    pub k: f64,
    pub qp: f64,
    pub qs: f64,
    /// Magnetic quality metric |k| * sqrt(max(Qp, 0) * max(Qs, 0)).
    pub k_sqrt_qp_qs: f64,
    /// Rollett stability factor of differential 2-port S_dd.
    pub rollett_k: Option<f64>,
    /// Minimum differential insertion loss (conjugate-matched G_max) [dB].
    pub il_min_db: Option<f64>,
    /// Differential-mode 2x2 S-matrix [Sdd11, Sdd12, Sdd21, Sdd22] at Z0_d = 2*Z0.
    pub s_dd: [C64; 4],
}

pub fn extract_transformer_metrics(pt: &FreqPointResult) -> Option<TransformerMetrics> {
    if pt.n_ports < 4 {
        return None;
    }
    let omega = 2.0 * PI * pt.freq_hz;
    if omega <= 0.0 {
        return None;
    }
    let z = |r, c| pt.z(r, c);
    let zp = c_sub(c_sub(c_add(z(0, 0), z(1, 1)), z(0, 1)), z(1, 0));
    let zs = c_sub(c_sub(c_add(z(2, 2), z(3, 3)), z(2, 3)), z(3, 2));
    let zm = c_add(c_sub(c_sub(z(2, 0), z(2, 1)), z(3, 0)), z(3, 1));

    let lp_nh = (zp.im / omega) * 1e9;
    let ls_nh = (zs.im / omega) * 1e9;
    let m_nh = (zm.im / omega) * 1e9;
    let k = if lp_nh > 0.0 && ls_nh > 0.0 {
        m_nh / (lp_nh * ls_nh).sqrt()
    } else {
        0.0
    };
    let qp = if zp.re.abs() > 1e-18 { zp.im / zp.re } else { 0.0 };
    let qs = if zs.re.abs() > 1e-18 { zs.im / zs.re } else { 0.0 };
    let k_sqrt_qp_qs = k.abs() * (qp.max(0.0) * qs.max(0.0)).sqrt();

    let s = |r, c| pt.s(r, c);
    let sdd11 = c_sub(c_sub(c_add(s(0, 0), s(1, 1)), s(0, 1)), s(1, 0)).scale(0.5);
    let sdd12 = c_sub(c_sub(c_add(s(0, 2), s(1, 3)), s(0, 3)), s(1, 2)).scale(0.5);
    let sdd21 = c_sub(c_sub(c_add(s(2, 0), s(3, 1)), s(2, 1)), s(3, 0)).scale(0.5);
    let sdd22 = c_sub(c_sub(c_add(s(2, 2), s(3, 3)), s(2, 3)), s(3, 2)).scale(0.5);

    let prod = sdd12.abs() * sdd21.abs();
    let (rollett_k, il_min_db) = if prod > 1e-18 {
        let delta = c_sub(c_mul(sdd11, sdd22), c_mul(sdd12, sdd21));
        let k_raw = (1.0 - sdd11.norm_sq() - sdd22.norm_sq() + delta.norm_sq()) / (2.0 * prod);
        let k_val = if k_raw >= 1.0 - 1e-12 {
            k_raw.max(1.0)
        } else {
            k_raw
        };
        let il = if k_val >= 1.0 {
            let g_max = (sdd21.abs() / sdd12.abs().max(1e-18)) * (k_val - (k_val * k_val - 1.0).sqrt());
            Some(-10.0 * g_max.max(1e-18).log10())
        } else {
            None
        };
        (Some(k_val), il)
    } else {
        (None, None)
    };

    Some(TransformerMetrics {
        lp_nh,
        ls_nh,
        m_nh,
        k,
        qp,
        qs,
        k_sqrt_qp_qs,
        rollett_k,
        il_min_db,
        s_dd: [sdd11, sdd12, sdd21, sdd22],
    })
}

/// 3-port balun figures of merit extracted from a 4-port S-matrix by shorting
/// port 2 (Pri-, index 1) directly in the S-domain: S_bal[i,j] = S[i,j] - S[i,2]S[2,j]/(1 + S[2,2]).
#[derive(Debug, Clone, Serialize)]
pub struct BalunMetrics {
    /// Differential insertion loss -20 log10 |S_d2,s1| [dB].
    pub il_diff_db: f64,
    /// Single-ended input return loss 20 log10 |S11_bal| [dB].
    pub s11_db: f64,
    /// Amplitude imbalance 20 log10(|S21_bal| / |S31_bal|) [dB].
    pub amp_imb_db: f64,
    /// Phase imbalance wrap(angle(S21_bal / S31_bal) - 180 deg) [deg].
    pub phase_imb_deg: f64,
    /// Common-mode rejection ratio 20 log10(|S_d2,s1| / |S_c2,s1|) [dB].
    pub cmrr_db: f64,
    /// Reduced 3x3 row-major balun S-matrix ordered (Pri+, Sec+, Sec-).
    pub s_bal: [C64; 9],
}

pub fn extract_balun_metrics_from_s4(s4: &[C64]) -> Option<BalunMetrics> {
    if s4.len() < 16 {
        return None;
    }
    let s = |r: usize, c: usize| s4[r * 4 + c];
    let denom = c_add(C64::ONE, s(1, 1));
    let keep = [0usize, 2, 3];
    let mut s_bal = [C64::ZERO; 9];
    for (ri, &r) in keep.iter().enumerate() {
        for (ci, &c) in keep.iter().enumerate() {
            let term = c_div(c_mul(s(r, 1), s(1, c)), denom)?;
            s_bal[ri * 3 + ci] = c_sub(s(r, c), term);
        }
    }

    let s11 = s_bal[0];
    let s21 = s_bal[3];
    let s31 = s_bal[6];
    let s_d2_s1 = c_sub(s21, s31).scale(1.0 / SQRT_2);
    let s_c2_s1 = c_add(s21, s31).scale(1.0 / SQRT_2);

    let il_diff_db = -to_db(s_d2_s1.abs());
    let s11_db = to_db(s11.abs());
    let amp_imb_db = to_db(s21.abs().max(1e-18) / s31.abs().max(1e-18));
    let phase_imb_deg = if let Some(ratio) = c_div(s21, s31) {
        wrap_deg_180(ratio.im.atan2(ratio.re).to_degrees() - 180.0)
    } else {
        0.0
    };
    let cmrr_db = to_db(s_d2_s1.abs().max(1e-18) / s_c2_s1.abs().max(1e-18));

    Some(BalunMetrics {
        il_diff_db,
        s11_db,
        amp_imb_db,
        phase_imb_deg,
        cmrr_db,
        s_bal,
    })
}

pub fn extract_balun_metrics(pt: &FreqPointResult) -> Option<BalunMetrics> {
    if pt.n_ports < 4 {
        return None;
    }
    extract_balun_metrics_from_s4(&pt.s_matrix)
}
