//! Shared multi-port parametric geometry builders and RF figures of merit
//! consumed by both `em-cli` and `em-wasm` (and Step 3's optimizer).

pub mod benchmarks;
pub mod metrics;
pub mod params;

pub use benchmarks::{
    build_balun_gds, build_bar_gds, build_benchmark_gds, build_ind1t_gds, build_ind2t_gds,
    build_ind_ct_gds, build_txline_gds, build_xfmr_planar_gds, build_xfmr_stacked_gds,
    BenchmarkKind, StructureRole,
};
pub use metrics::{
    extract_balun_metrics, extract_balun_metrics_from_s4, extract_ind_ct_metrics,
    extract_transformer_metrics, BalunMetrics, IndCtMetrics, TransformerMetrics,
};
pub use params::{BalunParams, IndCtParams, XfmrPlanarParams, XfmrStackedParams};

#[cfg(test)]
mod tests {
    use super::*;
    use em_solver::{FreqPointResult, C64};
    use gds_io::parse_gds;

    #[test]
    fn all_benchmarks_parse_cleanly() {
        for kind in BenchmarkKind::all() {
            let bytes = build_benchmark_gds(kind);
            let lib = parse_gds(&bytes).unwrap_or_else(|e| panic!("{} failed parse: {e}", kind.name()));
            assert!(!lib.cells.is_empty(), "{} has no cells", kind.name());
        }
    }

    #[test]
    fn param_validation_rejects_drc_violations() {
        let mut ct = IndCtParams::default();
        ct.s_um = 1.0;
        assert!(ct.validate().is_err());

        let mut xf = XfmrPlanarParams::default();
        xf.w_s_um = 2.0; // too narrow for TopVia2 2x2 array
        assert!(xf.validate().is_err());

        let mut st = XfmrStackedParams::default();
        st.radial_offset_um = -1.0;
        assert!(st.validate().is_err());

        let mut b = BalunParams::default();
        b.tap_offset_um = 200.0;
        assert!(b.validate().is_err());
    }

    #[test]
    fn ideal_1to1_transformer_balun_reduction() {
        // Exact 4-port S-matrix of an ideal 1:1 transformer (Z0=50 Ohm on all ports)
        let s4 = vec![
            C64::new(0.5, 0.0), C64::new(0.5, 0.0), C64::new(0.5, 0.0), C64::new(-0.5, 0.0),
            C64::new(0.5, 0.0), C64::new(0.5, 0.0), C64::new(-0.5, 0.0), C64::new(0.5, 0.0),
            C64::new(0.5, 0.0), C64::new(-0.5, 0.0), C64::new(0.5, 0.0), C64::new(0.5, 0.0),
            C64::new(-0.5, 0.0), C64::new(0.5, 0.0), C64::new(0.5, 0.0), C64::new(0.5, 0.0),
        ];
        let m = extract_balun_metrics_from_s4(&s4).expect("balun metrics");
        // S_bal = [[1/3, ...], [2/3, ...], [-2/3, ...]] -> IL_d = -10 log10(8/9) = 0.511525 dB
        assert!((m.s_bal[0].re - 1.0 / 3.0).abs() < 1e-12);
        assert!((m.s_bal[3].re - 2.0 / 3.0).abs() < 1e-12);
        assert!((m.s_bal[6].re + 2.0 / 3.0).abs() < 1e-12);
        assert!((m.il_diff_db - 0.511_525_224_5).abs() < 1e-6);
        assert!(m.amp_imb_db.abs() < 1e-12);
        assert!(m.phase_imb_deg.abs() < 1e-12);
        assert!(m.cmrr_db > 300.0);
    }

    #[test]
    fn transformer_and_ind_ct_metrics_exact() {
        let freq_hz = 10e9;
        let omega = 2.0 * std::f64::consts::PI * freq_hz;
        // Ideal coupled differential Z-matrix: Lp=1 nH, Ls=1 nH, k=0.8, symmetric 0.25 nH per half
        let xp = omega * 0.5e-9; // each single-ended half yields Zdd = 2*xp = omega*1nH
        let xm = omega * 0.4e-9; // Zdd_21 = 2*xm = omega*0.8nH -> k = 0.8
        let r = 0.5;
        let z4 = vec![
            C64::new(r, xp), C64::new(0.0, 0.0), C64::new(0.0, xm), C64::new(0.0, 0.0),
            C64::new(0.0, 0.0), C64::new(r, xp), C64::new(0.0, 0.0), C64::new(0.0, xm),
            C64::new(0.0, xm), C64::new(0.0, 0.0), C64::new(r, xp), C64::new(0.0, 0.0),
            C64::new(0.0, 0.0), C64::new(0.0, xm), C64::new(0.0, 0.0), C64::new(r, xp),
        ];
        // Lossy matched 2-port S_dd = [[0, 0.8], [0.8, 0]] -> IL_min = -10 log10(0.64) = 1.9382 dB
        let s4 = vec![
            C64::ZERO, C64::ZERO, C64::new(0.8, 0.0), C64::ZERO,
            C64::ZERO, C64::ZERO, C64::ZERO, C64::new(0.8, 0.0),
            C64::new(0.8, 0.0), C64::ZERO, C64::ZERO, C64::ZERO,
            C64::ZERO, C64::new(0.8, 0.0), C64::ZERO, C64::ZERO,
        ];
        let pt = FreqPointResult {
            freq_hz,
            n_ports: 4,
            z_matrix: z4,
            y_matrix: vec![C64::ZERO; 16],
            s_matrix: s4,
            z_diff: None,
        };
        let tm = extract_transformer_metrics(&pt).expect("xfmr metrics");
        assert!((tm.lp_nh - 1.0).abs() < 1e-12);
        assert!((tm.ls_nh - 1.0).abs() < 1e-12);
        assert!((tm.k - 0.8).abs() < 1e-12);
        assert!((tm.il_min_db.unwrap() - 1.938_200_26).abs() < 1e-6);

        // Symmetric 3-port inductor
        let z3 = vec![
            C64::new(1.0, 20.0), C64::new(0.0, 5.0), C64::new(0.0, 10.0),
            C64::new(0.0, 5.0), C64::new(1.0, 20.0), C64::new(0.0, 10.0),
            C64::new(0.0, 10.0), C64::new(0.0, 10.0), C64::new(0.5, 15.0),
        ];
        let pt3 = FreqPointResult {
            freq_hz,
            n_ports: 3,
            z_matrix: z3,
            y_matrix: vec![C64::ZERO; 9],
            s_matrix: vec![C64::ZERO; 9],
            z_diff: None,
        };
        let cm = extract_ind_ct_metrics(&pt3).expect("ind_ct metrics");
        assert!((cm.r_diff_ohm - 2.0).abs() < 1e-12);
        assert!(cm.ct_sym_err.unwrap() < 1e-12);
    }
}
