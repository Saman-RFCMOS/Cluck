//! Analytical partial inductance (GMD / Neumann / staggered cross-section quadrature)
//! and exact Wilton (1984) rectangular panel scalar potential kernels.

use crate::complex::{C64, EPS0, MU0};
use crate::greens::GreensModel;
use peec_mesher::{ChargePanel, Filament};
use std::f64::consts::PI;

// 2-point Gauss-Legendre on [-0.5, +0.5]
const GL2_X: [f64; 2] = [-0.288_675_134_594_812_9, 0.288_675_134_594_812_9];
const GL2_W: [f64; 2] = [0.5, 0.5];

// 3-point Gauss-Legendre on [-0.5, +0.5]
const GL3_X: [f64; 3] = [-0.387_298_334_620_741_7, 0.0, 0.387_298_334_620_741_7];
const GL3_W: [f64; 3] = [
    5.0 / 18.0,
    8.0 / 18.0,
    5.0 / 18.0,
];

// 4-point Gauss-Legendre on [-0.5, +0.5] (staggered against GL3 to avoid exact rho == 0)
const GL4_X: [f64; 4] = [
    -0.430_568_155_797_026_3,
    -0.169_990_521_792_428_13,
    0.169_990_521_792_428_13,
    0.430_568_155_797_026_3,
];
const GL4_W: [f64; 4] = [
    0.173_927_422_568_726_92,
    0.326_072_577_431_273_1,
    0.326_072_577_431_273_1,
    0.173_927_422_568_726_92,
];

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub3(a, b);
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Exact Maxwell (1873) / Rosa geometric mean distance (GMD) of a rectangle `(w, t)`.
pub fn rect_self_gmd(w: f64, t: f64) -> f64 {
    let (a, b) = if w >= t { (w, t) } else { (t, w) };
    if a <= 0.0 {
        return 0.0;
    }
    // Thin-strip limit b/a -> 0 gives exact GMD = a * exp(-3/2)
    let r = b / a;
    if r < 1e-6 {
        return a * (-1.5_f64).exp();
    }
    let r2 = r * r;
    let inv_r2 = 1.0 / r2;
    let ln_norm = (1.0 + r2).ln();
    let ln_gmd_over_a = ln_norm * (0.5 - inv_r2 / 12.0 - r2 / 12.0)
        + (r2 / 6.0) * r.ln()
        + (2.0 / (3.0 * r)) * r.atan()
        + (2.0 * r / 3.0) * (1.0 / r).atan()
        - 25.0 / 12.0;
    a * ln_gmd_over_a.exp()
}

/// Exact analytical mutual inductance [H] between two parallel 1D filaments of lengths `l1, l2`,
/// longitudinal center offset `delta`, and transverse center separation `rho` [all in meters].
pub fn parallel_line_mutual_h(l1: f64, l2: f64, delta: f64, rho: f64) -> f64 {
    let z = [
        delta - 0.5 * (l1 + l2),
        delta - 0.5 * (l1 - l2),
        delta + 0.5 * (l1 - l2),
        delta + 0.5 * (l1 + l2),
    ];
    let s = [1.0, -1.0, -1.0, 1.0];
    let mut sum = 0.0;
    for k in 0..4 {
        let zk = z[k];
        let r = zk.hypot(rho);
        let term = if rho <= 1e-18 {
            // Avoid 0 * inf; only happens for zero-separation endpoints (never called in practice)
            -r
        } else {
            zk * (zk / rho).asinh() - r
        };
        sum += s[k] * term;
    }
    (MU0 / (4.0 * PI)) * sum
}

/// Static partial inductance `L_p0` [H] between two rectangular filaments (exact self-GMD,
/// staggered cross-section quadrature for close parallel bars, GL Neumann for angled segments).
pub fn static_partial_inductance_h(f1: &Filament, f2: &Filament) -> f64 {
    let tdot = dot3(f1.tangent, f2.tangent);
    if tdot.abs() < 1e-12 {
        return 0.0;
    }

    let l1 = f1.length_um * 1e-6;
    let l2 = f2.length_um * 1e-6;
    let w1 = f1.width_um * 1e-6;
    let t1 = f1.thick_um * 1e-6;
    let w2 = f2.width_um * 1e-6;
    let t2 = f2.thick_um * 1e-6;

    // Self-inductance of rectangular bar via exact Maxwell GMD
    if f1.id == f2.id {
        let rho_eff = rect_self_gmd(w1, t1);
        return parallel_line_mutual_h(l1, l1, 0.0, rho_eff);
    }

    let c1 = [
        f1.center_um[0] * 1e-6,
        f1.center_um[1] * 1e-6,
        f1.center_um[2] * 1e-6,
    ];
    let c2 = [
        f2.center_um[0] * 1e-6,
        f2.center_um[1] * 1e-6,
        f2.center_um[2] * 1e-6,
    ];
    let dc = sub3(c2, c1);
    let r_ctr = dist3(c1, c2);
    let max_xsec = w1.max(t1).max(w2).max(t2);
    let sign = if tdot >= 0.0 { 1.0 } else { -1.0 };

    // Parallel / anti-parallel filaments
    if tdot.abs() > 0.999 {
        let delta = dot3(dc, f1.tangent);
        let perp_vec = [
            dc[0] - delta * f1.tangent[0],
            dc[1] - delta * f1.tangent[1],
            dc[2] - delta * f1.tangent[2],
        ];
        let rho = (perp_vec[0] * perp_vec[0] + perp_vec[1] * perp_vec[1] + perp_vec[2] * perp_vec[2])
            .sqrt();

        // Far apart transversely -> exact analytical 1D parallel formula
        if rho > 2.5 * max_xsec {
            return sign * parallel_line_mutual_h(l1, l2, delta, rho);
        }

        // Close parallel / touching skin filaments -> staggered GL3 x GL4 cross-section quadrature
        // guarantees strict interior evaluation with non-zero separation even on shared edges.
        let mut acc = 0.0;
        for (iw1, &xw1) in GL3_X.iter().enumerate() {
            for (it1, &xt1) in GL3_X.iter().enumerate() {
                let p1 = [
                    c1[0] + xw1 * w1 * f1.width_dir[0] + xt1 * t1 * f1.thick_dir[0],
                    c1[1] + xw1 * w1 * f1.width_dir[1] + xt1 * t1 * f1.thick_dir[1],
                    c1[2] + xw1 * w1 * f1.width_dir[2] + xt1 * t1 * f1.thick_dir[2],
                ];
                let wt1 = GL3_W[iw1] * GL3_W[it1];
                for (iw2, &xw2) in GL4_X.iter().enumerate() {
                    for (it2, &xt2) in GL4_X.iter().enumerate() {
                        let p2 = [
                            c2[0] + xw2 * w2 * f2.width_dir[0] + xt2 * t2 * f2.thick_dir[0],
                            c2[1] + xw2 * w2 * f2.width_dir[1] + xt2 * t2 * f2.thick_dir[1],
                            c2[2] + xw2 * w2 * f2.width_dir[2] + xt2 * t2 * f2.thick_dir[2],
                        ];
                        let wt2 = GL4_W[iw2] * GL4_W[it2];
                        let d12 = sub3(p2, p1);
                        let del12 = dot3(d12, f1.tangent);
                        let px = d12[0] - del12 * f1.tangent[0];
                        let py = d12[1] - del12 * f1.tangent[1];
                        let pz = d12[2] - del12 * f1.tangent[2];
                        let rho12 = (px * px + py * py + pz * pz).sqrt().max(1e-12);
                        acc += wt1 * wt2 * parallel_line_mutual_h(l1, l2, del12, rho12);
                    }
                }
            }
        }
        return sign * acc;
    }

    // General angled filaments (e.g. 45° octagonal segments)
    let max_len = l1.max(l2);
    if r_ctr > 4.0 * max_len {
        return (MU0 / (4.0 * PI)) * tdot * l1 * l2 / r_ctr;
    }
    let mut inv_r_sum = 0.0;
    for (i1, &s1) in GL3_X.iter().enumerate() {
        let p1 = [
            c1[0] + s1 * l1 * f1.tangent[0],
            c1[1] + s1 * l1 * f1.tangent[1],
            c1[2] + s1 * l1 * f1.tangent[2],
        ];
        for (i2, &s2) in GL3_X.iter().enumerate() {
            let p2 = [
                c2[0] + s2 * l2 * f2.tangent[0],
                c2[1] + s2 * l2 * f2.tangent[1],
                c2[2] + s2 * l2 * f2.tangent[2],
            ];
            let r = dist3(p1, p2).max(0.25 * max_xsec);
            inv_r_sum += GL3_W[i1] * GL3_W[i2] / r;
        }
    }
    (MU0 / (4.0 * PI)) * tdot * l1 * l2 * inv_r_sum
}

/// Complex frequency-dependent partial inductance `L_p(omega)` [H] including homogeneous
/// retardation `(e^{-j k_ox R} - 1)/R` and stratified TE scattered kernel `G_A_scat`.
pub fn dynamic_partial_inductance_h(
    f1: &Filament,
    f2: &Filament,
    lp0_h: f64,
    freq_hz: f64,
    greens: &GreensModel,
) -> C64 {
    if lp0_h == 0.0 || freq_hz <= 0.0 {
        return C64::from_real(lp0_h);
    }
    let tdot = dot3(f1.tangent, f2.tangent);
    let l1 = f1.length_um * 1e-6;
    let l2 = f2.length_um * 1e-6;
    let k_ref = greens.k_ref(freq_hz);
    let scale = (MU0 / (4.0 * PI)) * tdot * l1 * l2;

    // Smooth retardation correction: (exp(-j*k*R) - 1) / R -> -j*k as R -> 0
    let dx_um = f2.center_um[0] - f1.center_um[0];
    let dy_um = f2.center_um[1] - f1.center_um[1];
    let dz_um = f2.center_um[2] - f1.center_um[2];
    let rho_um = dx_um.hypot(dy_um);
    let r_m = (rho_um * rho_um + dz_um * dz_um).sqrt() * 1e-6;

    let ret_kernel = if r_m * k_ref < 1e-5 {
        C64::new(-0.5 * k_ref * k_ref * r_m, -k_ref)
    } else {
        (C64::exp_i(-k_ref * r_m) - C64::ONE).scale(1.0 / r_m)
    };

    // Stratified TE G_A_scat applies only to horizontal currents (never vertical vias).
    let scat_kernel = if f1.is_via || f2.is_via {
        C64::ZERO
    } else {
        greens.ga_scat(f1.center_um[2], f2.center_um[2], rho_um, freq_hz)
    };

    C64::from_real(lp0_h) + (ret_kernel + scat_kernel).scale(scale)
}

/// 2D antiderivative `F(x, y, w)` such that `d^2 F / (dx dy) = 1 / sqrt(x^2 + y^2 + w^2)`.
#[inline]
fn wilton_antideriv(x: f64, y: f64, w: f64) -> f64 {
    let ry = y.hypot(w);
    let rx = x.hypot(w);
    let r = (x * x + y * y + w * w).sqrt();

    let t1 = if ry > 1e-18 && y.abs() > 1e-18 {
        y * (x / ry).asinh()
    } else {
        0.0
    };
    let t2 = if rx > 1e-18 && x.abs() > 1e-18 {
        x * (y / rx).asinh()
    } else {
        0.0
    };
    let t3 = if w.abs() > 1e-18 && r > 1e-18 {
        -w * ((x * y) / (w * r)).atan()
    } else {
        0.0
    };
    t1 + t2 + t3
}

/// Exact analytical integral `integral_{panel} (1 / |r_obs - r'|) dS'` [meters].
pub fn wilton_panel_integral_m(obs_m: [f64; 3], panel: &ChargePanel) -> f64 {
    let c = [
        panel.center_um[0] * 1e-6,
        panel.center_um[1] * 1e-6,
        panel.center_um[2] * 1e-6,
    ];
    let d = sub3(obs_m, c);
    let u0 = dot3(d, panel.u_dir);
    let v0 = dot3(d, panel.v_dir);
    let w0 = dot3(d, panel.normal);

    let hu = 0.5 * panel.length_u_um * 1e-6;
    let hv = 0.5 * panel.length_v_um * 1e-6;
    let u_lo = -hu - u0;
    let u_hi = hu - u0;
    let v_lo = -hv - v0;
    let v_hi = hv - v0;

    wilton_antideriv(u_hi, v_hi, w0)
        - wilton_antideriv(u_hi, v_lo, w0)
        - wilton_antideriv(u_lo, v_hi, w0)
        + wilton_antideriv(u_lo, v_lo, w0)
}

/// Normalized homogeneous potential integral `1 / (A_i * A_j) * int_{S_i} int_{S_j} 1/R dS' dS` [m^-1].
pub fn panel_inv_r_avg_m_inv(p_obs: &ChargePanel, p_src: &ChargePanel) -> f64 {
    let c_o = [
        p_obs.center_um[0] * 1e-6,
        p_obs.center_um[1] * 1e-6,
        p_obs.center_um[2] * 1e-6,
    ];
    let c_s = [
        p_src.center_um[0] * 1e-6,
        p_src.center_um[1] * 1e-6,
        p_src.center_um[2] * 1e-6,
    ];
    let r_ctr = dist3(c_o, c_s);
    let max_dim = p_obs
        .length_u_um
        .max(p_obs.length_v_um)
        .max(p_src.length_u_um)
        .max(p_src.length_v_um)
        * 1e-6;

    if p_obs.id != p_src.id && r_ctr > 5.0 * max_dim {
        return 1.0 / r_ctr;
    }

    let lu_o = p_obs.length_u_um * 1e-6;
    let lv_o = p_obs.length_v_um * 1e-6;
    let area_s = (p_src.length_u_um * p_src.length_v_um) * 1e-12;

    // Use 3x3 Gauss-Legendre for self, adjacent, or tightly spaced parallel-plate panels.
    let (gx, gw): (&[f64], &[f64]) = if p_obs.id == p_src.id || r_ctr < 1.5 * max_dim {
        (&GL3_X, &GL3_W)
    } else {
        (&GL2_X, &GL2_W)
    };

    let mut acc = 0.0;
    for (iu, &gu) in gx.iter().enumerate() {
        for (iv, &gv) in gx.iter().enumerate() {
            let obs = [
                c_o[0] + gu * lu_o * p_obs.u_dir[0] + gv * lv_o * p_obs.v_dir[0],
                c_o[1] + gu * lu_o * p_obs.u_dir[1] + gv * lv_o * p_obs.v_dir[1],
                c_o[2] + gu * lu_o * p_obs.u_dir[2] + gv * lv_o * p_obs.v_dir[2],
            ];
            acc += gw[iu] * gw[iv] * (wilton_panel_integral_m(obs, p_src) / area_s);
        }
    }
    acc
}

/// Complex panel-level potential matrix `P_panel(omega)` [F^-1] (`N_p x N_p`, strictly symmetric).
/// Preserves independent surface charge densities on Top, Bottom, and Sidewall faces of each node.
pub fn assemble_panel_potential_matrix(
    panels: &[ChargePanel],
    freq_hz: f64,
    greens: &GreensModel,
) -> Vec<C64> {
    let np = panels.len();
    let inv_4pi_eps0 = 1.0 / (4.0 * PI * EPS0);
    let inv_eps_ref = 1.0 / greens.eps_ref();
    let k_ref = greens.k_ref(freq_hz);
    // Charge-neutral gauge shift (+j*k_ref) cancels the constant ungrounded radiation floor
    // on floating ports (exact zero change whenever sum Q_j = 0: differential or grounded circuits).
    let ret_kernel = |r_m: f64| -> C64 {
        if freq_hz <= 0.0 {
            C64::ZERO
        } else {
            let kr = r_m * k_ref;
            if kr < 1e-4 {
                C64::new(-0.5 * k_ref * k_ref * r_m, (kr * kr * k_ref) / 6.0)
            } else {
                (C64::exp_i(-kr) - C64::ONE).scale(1.0 / r_m) + C64::new(0.0, k_ref)
            }
        }
    };

    let mut p_mat = vec![C64::ZERO; np * np];
    for (i, pi) in panels.iter().enumerate() {
        let inv_r_self = panel_inv_r_avg_m_inv(pi, pi);
        let r_self_m = if inv_r_self > 0.0 { 1.0 / inv_r_self } else { 0.0 };
        let scat_self = greens.gv_scat(pi.center_um[2], pi.center_um[2], 0.0, freq_hz);
        p_mat[i * np + i] =
            ((C64::from_real(inv_r_self) + ret_kernel(r_self_m)).scale(inv_eps_ref) + scat_self)
                .scale(inv_4pi_eps0);

        for (offset, pj) in panels.iter().skip(i + 1).enumerate() {
            let j = i + 1 + offset;
            // Symmetrized average homogeneous 1/R kernel + retarded Formulation-C correction
            let inv_r = 0.5 * (panel_inv_r_avg_m_inv(pi, pj) + panel_inv_r_avg_m_inv(pj, pi));
            let dx_um = pi.center_um[0] - pj.center_um[0];
            let dy_um = pi.center_um[1] - pj.center_um[1];
            let dz_um = pi.center_um[2] - pj.center_um[2];
            let rho_um = dx_um.hypot(dy_um);
            let r_m = (rho_um * rho_um + dz_um * dz_um).sqrt() * 1e-6;
            let scat = greens.gv_scat(pi.center_um[2], pj.center_um[2], rho_um, freq_hz);
            let pij = ((C64::from_real(inv_r) + ret_kernel(r_m)).scale(inv_eps_ref) + scat)
                .scale(inv_4pi_eps0);

            p_mat[i * np + j] = pij;
            p_mat[j * np + i] = pij;
        }
    }

    p_mat
}
