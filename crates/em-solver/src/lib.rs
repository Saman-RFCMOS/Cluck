pub mod complex;
pub mod greens;
pub mod kernels;
pub mod lu;
pub mod solver;

pub use complex::{C64, C0, EPS0, MU0};
pub use greens::{GreensError, GreensLut, GreensModel};
pub use kernels::{
    assemble_panel_potential_matrix, dynamic_partial_inductance_h, panel_inv_r_avg_m_inv,
    parallel_line_mutual_h, rect_self_gmd, static_partial_inductance_h, wilton_panel_integral_m,
};
pub use lu::{invert_small_complex, solve_real_lu, ComplexLu, LinearError};
pub use solver::{solve_group_capacitance, z_to_s, FreqPointResult, PreparedSolver, SolverConfig, SolverError};

#[cfg(test)]
mod tests {
    use super::*;
    use gds_io::{load_and_preprocess, GdsWriter, PreprocessOptions};
    use peec_mesher::{mesh_layout, ChargePanel, MeshOptions, MeshQuality, PanelFace};
    use stackup_ihp::Stackup;

    const SG13G2_LUT_PATH: &str =
        concat!(env!("CARGO_MANIFEST_DIR"), "/../../packages/web/public/data/sg13g2_greens_v1.bin");

    #[test]
    fn test_c64_and_lu_solver_accuracy() {
        // 3x3 complex matrix requiring partial pivoting (zero at (0,0))
        let a = vec![
            C64::new(0.0, 0.0),
            C64::new(2.0, -1.0),
            C64::new(1.0, 3.0),
            C64::new(3.0, 1.0),
            C64::new(-1.0, 2.0),
            C64::new(0.5, -0.5),
            C64::new(1.0, -2.0),
            C64::new(4.0, 0.0),
            C64::new(-2.0, 1.0),
        ];
        let x_true = [C64::new(1.2, -0.7), C64::new(-0.3, 2.1), C64::new(0.8, 0.4)];
        let mut b = vec![C64::ZERO; 3];
        for i in 0..3 {
            for j in 0..3 {
                b[i] += a[i * 3 + j] * x_true[j];
            }
        }
        let lu = ComplexLu::factor(3, a).unwrap();
        let x = lu.solve_vec(&b).unwrap();
        for i in 0..3 {
            assert!((x[i] - x_true[i]).abs() < 1e-13);
        }
    }

    #[test]
    fn test_wilton_panel_exact_square_and_parallel_plate_cap() {
        // 1. Exact self-potential integral of 100 x 100 um square = 4 * ln(1 + sqrt(2)) * L
        let l_um = 100.0;
        let sq = ChargePanel {
            id: 0,
            node_id: 0,
            center_um: [0.0, 0.0, 0.0],
            u_dir: [1.0, 0.0, 0.0],
            v_dir: [0.0, 1.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            length_u_um: l_um,
            length_v_um: l_um,
            layer_name: "Metal1".into(),
            face: PanelFace::Top,
            is_tm2_sidewall: false,
        };
        let got = wilton_panel_integral_m([0.0, 0.0, 0.0], &sq);
        let expected = 4.0 * (1.0 + 2.0_f64.sqrt()).ln() * (l_um * 1e-6);
        assert!((got - expected).abs() / expected < 1e-12);

        // 2. Parallel-plate capacitor on Metal1 (z=1.04..1.46) & Metal3 (z=3.03..3.52) in eps_r=4.1
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let m1 = stackup.layer_by_name("Metal1").unwrap();
        let m3 = stackup.layer_by_name("Metal3").unwrap();
        let d_m = (m3.z_min_um - m1.z_max_um) * 1e-6;
        let area_m2 = 100e-6 * 100e-6;
        let c_pp_ideal = EPS0 * 4.1 * area_m2 / d_m;

        let mut w = GdsWriter::new("PPCAP", 1e-3, 1e-9);
        w.begin_cell("TOP");
        w.add_rect(8, 0, 0, 0, 100_000, 100_000); // Metal1
        w.add_rect(30, 0, 0, 0, 100_000, 100_000); // Metal3
        w.end_cell();
        let layout =
            load_and_preprocess(&w.finish(), None, &stackup, &PreprocessOptions::default())
                .unwrap();
        let opts = MeshOptions {
            quality: MeshQuality::Uniform,
            max_cell_len_um: 25.0,
            plate_min_width_um: 30.0,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);
        let g1: Vec<usize> = mesh
            .nodes
            .iter()
            .filter(|n| n.layer_name == "Metal1")
            .map(|n| n.id)
            .collect();
        let g2: Vec<usize> = mesh
            .nodes
            .iter()
            .filter(|n| n.layer_name == "Metal3")
            .map(|n| n.id)
            .collect();

        let c_mat = solve_group_capacitance(
            &mesh,
            &[g1, g2],
            &GreensModel::Homogeneous { eps_r: 4.1 },
        )
        .unwrap();
        // Mutual capacitance -C_12 equals ideal parallel-plate + fringing
        let c_mutual = -c_mat[1];
        assert!(c_mutual > c_pp_ideal, "c_mutual={c_mutual:.3e} <= ideal={c_pp_ideal:.3e}");
        assert!(
            c_mutual < 1.35 * c_pp_ideal,
            "excessive fringing: c_mutual={c_mutual:.3e}, ideal={c_pp_ideal:.3e}"
        );
    }

    #[test]
    fn test_straight_bar_dc_resistance_and_grover_inductance() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("BAR_IND", 1e-3, 1e-9);
        w.begin_cell("TOP");
        w.add_rect(134, 0, 0, 0, 200_000, 10_000); // 200 x 10 x 3 um TopMetal2
        w.add_rect(201, 0, 0, 0, 2_000, 10_000);
        w.add_rect(202, 0, 198_000, 0, 200_000, 10_000);
        w.end_cell();
        let layout =
            load_and_preprocess(&w.finish(), None, &stackup, &PreprocessOptions::default())
                .unwrap();

        let opts = MeshOptions {
            quality: MeshQuality::Uniform,
            max_cell_len_um: 25.0,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);
        let greens = GreensModel::Homogeneous { eps_r: 4.1 };
        let solver = PreparedSolver::new(&mesh, &greens, SolverConfig::default());

        let r_dc = solver
            .solve_dc_resistance(&mesh.ports[0].pos_nodes, &mesh.ports[1].pos_nodes)
            .unwrap();
        assert!((r_dc - 0.22).abs() < 1e-7, "got r_dc={r_dc}");

        // Analytical Grover / Rosa self-inductance of a 200 x 10 x 3 um bar
        let (l, ww, tt) = (200e-6_f64, 10e-6_f64, 3e-6_f64);
        let l_grover = (MU0 / (2.0 * std::f64::consts::PI))
            * l
            * ((2.0 * l / (ww + tt)).ln() + 0.5 + 0.2235 * (ww + tt) / l);
        let res = solver.solve_freq(1e9).unwrap();
        let l_got = res.l_diff_h().unwrap();
        let rel = (l_got - l_grover).abs() / l_grover;
        assert!(rel < 0.015, "l_got={l_got:.4e}, l_grover={l_grover:.4e}, rel={rel:.4}");
        let r_100m = solver.solve_freq(1e8).unwrap().r_diff_ohm().unwrap();
        assert!((r_100m - r_dc).abs() < 5e-5, "got r_100m={r_100m:.6} Ohm");

        // Uniform-current retarded vector potential adds dR_A = (eta / 4*pi) * (k*L)^2
        let r_got = res.r_diff_ohm().unwrap();
        let eta = (MU0 / EPS0).sqrt() / 4.1_f64.sqrt();
        let k_ref = greens.k_ref(1e9);
        let dr_a_expected = (eta / (4.0 * std::f64::consts::PI)) * (k_ref * l).powi(2);
        let dr_got = r_got - r_dc;
        assert!(
            ((dr_got - dr_a_expected) / dr_a_expected).abs() < 0.02,
            "dr_got={dr_got:.6e} Ohm, dr_a_expected={dr_a_expected:.6e} Ohm"
        );

        // Check Maxwell square GMD constant = 0.44705
        assert!((rect_self_gmd(1.0, 1.0) - 0.447_049).abs() < 1e-5);
    }

    #[test]
    fn test_skin_effect_ac_resistance_increases_with_frequency() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("BAR_SKIN", 1e-3, 1e-9);
        w.begin_cell("TOP");
        w.add_rect(134, 0, 0, 0, 200_000, 10_000);
        w.add_rect(201, 0, 0, 0, 2_000, 10_000);
        w.add_rect(202, 0, 198_000, 0, 200_000, 10_000);
        w.end_cell();
        let layout =
            load_and_preprocess(&w.finish(), None, &stackup, &PreprocessOptions::default())
                .unwrap();

        let opts = MeshOptions {
            quality: MeshQuality::SignOff,
            f_max_hz: 40e9,
            max_cell_len_um: 50.0,
            max_filaments_w: 5,
            max_filaments_t: 3,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);
        let greens = GreensModel::Homogeneous { eps_r: 4.1 };
        let solver = PreparedSolver::new(&mesh, &greens, SolverConfig::default());

        let r_dc = solver
            .solve_dc_resistance(&mesh.ports[0].pos_nodes, &mesh.ports[1].pos_nodes)
            .unwrap();
        assert!((r_dc - 0.22).abs() < 1e-8);

        let r_1g = solver.solve_freq(1e9).unwrap().r_diff_ohm().unwrap();
        let r_10g = solver.solve_freq(10e9).unwrap().r_diff_ohm().unwrap();
        let r_40g = solver.solve_freq(40e9).unwrap().r_diff_ohm().unwrap();
        assert!(r_1g >= r_dc - 1e-6);
        assert!(r_10g > r_1g, "r_10g={r_10g} <= r_1g={r_1g}");
        assert!(r_40g > r_10g, "r_40g={r_40g} <= r_10g={r_10g}");
        assert!(r_40g > 1.3 * r_dc, "expected clear skin effect: r_40g={r_40g}, r_dc={r_dc}");
    }

    #[test]
    fn test_clkg_v1_loader_and_physical_interpolation() {
        let lut = GreensLut::from_file(SG13G2_LUT_PATH).unwrap();
        assert!(lut.bottom_is_pec);
        assert!((lut.eps_ref - 4.1).abs() < 1e-5);
        assert_eq!(lut.z_planes_um.len(), 12);
        assert_eq!(lut.rho_grid_um.len(), 100);
        assert_eq!(lut.freq_grid_hz.len(), 31);
        assert_eq!(lut.conf_s_um.len(), 16);
        assert!((lut.f_max_hz() - 110e9).abs() < 1e4, "f_max={}", lut.f_max_hz());
        assert!(lut.check_freq_range(110e9).is_ok());
        assert!(lut.check_freq_range(115e9).is_err());

        assert!((lut.conformal_alpha(1.5) - 0.9969).abs() < 0.01);
        assert!((lut.conformal_alpha(40.0) - 0.5513).abs() < 0.01);

        // Off-grid symmetry and passivity check at 13.7 GHz (near-field k*rho < pi)
        let g1 = lut.gv_scat(2.1, 12.5, 37.0, 13.7e9);
        let g2 = lut.gv_scat(12.5, 2.1, 37.0, 13.7e9);
        assert!((g1 - g2).abs() < 1e-12);
        assert!(g1.im >= 0.0, "g1={g1:?}");

        let ga1 = lut.ga_scat(2.1, 12.5, 37.0, 13.7e9);
        let ga2 = lut.ga_scat(12.5, 2.1, 37.0, 13.7e9);
        assert!((ga1 - ga2).abs() < 1e-12);
        let r_m = (37.0_f64.hypot(12.5 - 2.1)) * 1e-6;
        let k_ref = (2.0 * std::f64::consts::PI * 13.7e9 / C0) * lut.eps_ref.sqrt();
        let ga_tot = C64::exp_i(-k_ref * r_m).scale(1.0 / r_m) + ga1;
        assert!(ga_tot.im <= 0.0, "ga_tot={ga_tot:?}");

        // Hybrid far-field interpolation + W-band self-term passivity at 110 GHz
        let g_far1 = lut.ga_scat(12.73, 12.73, 1234.5, 110e9);
        let g_far2 = lut.ga_scat(12.73, 12.73, 1234.5, 110e9);
        assert!((g_far1 - g_far2).abs() < 1e-12 && g_far1.re.is_finite());
        let k110 = (2.0 * std::f64::consts::PI * 110e9 / C0) * lut.eps_ref.sqrt();
        let im_self_110 = -k110 + lut.ga_scat(12.73, 12.73, 0.0, 110e9).im;
        assert!(im_self_110 < 0.0, "im_self_110={im_self_110}");
    }

    #[test]
    fn test_sg13g2_octagonal_1t_inductor_sweep_passive_and_reciprocal() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let lut = GreensLut::from_file(SG13G2_LUT_PATH).unwrap();
        let greens = GreensModel::Stratified(Box::new(lut));

        let mut w = GdsWriter::new("L_OCT", 1e-3, 1e-9);
        w.begin_cell("VIA4X4");
        for ix in 0..4 {
            for iy in 0..4 {
                let x0 = -3_390 + ix * 1_960;
                let y0 = -3_390 + iy * 1_960;
                w.add_rect(133, 0, x0, y0, x0 + 900, y0 + 900);
            }
        }
        w.end_cell();
        w.begin_cell("IND_1T");
        w.add_path(
            134,
            0,
            0,
            10_000,
            &[
                (-25_000, -100_000),
                (-80_000, -100_000),
                (-100_000, -80_000),
                (-100_000, 80_000),
                (-80_000, 100_000),
                (80_000, 100_000),
                (100_000, 80_000),
                (100_000, -80_000),
                (80_000, -100_000),
                (25_000, -100_000),
            ],
        );
        w.add_rect(134, 0, -25_000, -105_000, -15_000, -95_000);
        w.add_rect(134, 0, 15_000, -105_000, 25_000, -95_000);
        w.add_rect(126, 0, -25_000, -135_000, -15_000, -95_000);
        w.add_rect(126, 0, 15_000, -135_000, 25_000, -95_000);
        w.add_sref("VIA4X4", false, 1.0, 0.0, -20_000, -100_000);
        w.add_sref("VIA4X4", false, 1.0, 0.0, 20_000, -100_000);
        w.add_rect(201, 0, -25_000, -135_000, -15_000, -130_000);
        w.add_rect(202, 0, 15_000, -135_000, 25_000, -130_000);
        w.end_cell();

        let layout =
            load_and_preprocess(&w.finish(), None, &stackup, &PreprocessOptions::default())
                .unwrap();
        let opts = MeshOptions {
            quality: MeshQuality::Interactive,
            f_max_hz: 40e9,
            max_cell_len_um: 30.0,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);
        let solver = PreparedSolver::new(&mesh, &greens, SolverConfig::default());

        let r_dc = solver
            .solve_dc_resistance(&mesh.ports[0].pos_nodes, &mesh.ports[1].pos_nodes)
            .unwrap();
        assert!(r_dc > 0.5 && r_dc < 1.5, "unexpected r_dc={r_dc}");

        let freqs = [0.1e9, 1.0e9, 5.0e9, 10.0e9, 20.0e9, 40.0e9];
        let sweep = solver.sweep(&freqs).unwrap();
        let mut q_peak = 0.0_f64;
        for pt in &sweep {
            assert!(
                pt.reciprocity_err() < 1e-10,
                "reciprocity err at {} Hz: {}",
                pt.freq_hz,
                pt.reciprocity_err()
            );
            for col in 0..2 {
                let margin = pt.passivity_margin_col(col);
                assert!(
                    margin >= -1e-9,
                    "non-passive at {} Hz col {col}: margin={margin}",
                    pt.freq_hz
                );
            }
            if let Some(q) = pt.q_diff() {
                q_peak = q_peak.max(q);
            }
        }

        let l_10g_nh = sweep[3].l_diff_h().unwrap() * 1e9;
        assert!(
            l_10g_nh > 0.25 && l_10g_nh < 0.75,
            "unexpected L_diff(10 GHz) = {l_10g_nh:.3} nH"
        );
        assert!(q_peak > 8.0, "unexpected peak Q = {q_peak:.2}");
    }
}
