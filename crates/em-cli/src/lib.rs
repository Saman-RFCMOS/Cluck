pub mod args;
pub mod benchmarks;
pub mod export;
pub mod touchstone;

#[cfg(test)]
mod tests {
    use super::benchmarks::{build_benchmark_gds, BenchmarkKind};
    use super::export::{build_freq_grid, format_csv, summarize_sweep};
    use super::touchstone::{format_touchstone, TouchstoneFormat, TouchstoneHeader};
    use em_solver::{C64, FreqPointResult, GreensModel, PreparedSolver, SolverConfig};
    use gds_io::{load_and_preprocess, PreprocessOptions};
    use peec_mesher::{mesh_layout, MeshOptions, MeshQuality};
    use stackup_ihp::Stackup;

    fn dummy_result(freq_hz: f64, n_ports: usize, s_matrix: Vec<C64>, z_diff: Option<C64>) -> FreqPointResult {
        FreqPointResult {
            freq_hz,
            n_ports,
            z_matrix: vec![C64::ZERO; n_ports * n_ports],
            y_matrix: vec![C64::ZERO; n_ports * n_ports],
            s_matrix,
            z_diff,
        }
    }

    #[test]
    fn test_touchstone_v1_two_port_ordering_s11_s21_s12_s22() {
        // Deliberately asymmetric S-matrix so S21 and S12 order mismatch fails immediately.
        let s = vec![
            C64::new(0.11, 0.12), // S11
            C64::new(0.21, 0.22), // S12
            C64::new(0.31, 0.32), // S21
            C64::new(0.41, 0.42), // S22
        ];
        let pt = dummy_result(10e9, 2, s, None);
        let hdr = TouchstoneHeader {
            title: "Test".into(),
            stackup: "SG13G2".into(),
            greens_desc: "Homogeneous".into(),
            z0_ohm: 50.0,
            format: TouchstoneFormat::Ri,
            comments: vec![],
        };
        let txt = format_touchstone(&[pt], &hdr);
        let data_line = txt.lines().find(|l| !l.starts_with('!') && !l.starts_with('#')).unwrap();
        let toks: Vec<f64> = data_line
            .split_whitespace()
            .map(|t| t.parse::<f64>().unwrap())
            .collect();
        assert_eq!(toks.len(), 9);
        assert!((toks[0] - 10.0).abs() < 1e-9);
        // S11, S21, S12, S22
        assert!((toks[1] - 0.11).abs() < 1e-8);
        assert!((toks[3] - 0.31).abs() < 1e-8);
        assert!((toks[5] - 0.21).abs() < 1e-8);
        assert!((toks[7] - 0.41).abs() < 1e-8);
    }

    #[test]
    fn test_touchstone_v1_three_port_row_major_and_srf_interp() {
        let s: Vec<C64> = (1..=9).map(|k| C64::new(k as f64 * 0.01, 0.0)).collect();
        let pt = dummy_result(5e9, 3, s, None);
        let hdr = TouchstoneHeader {
            title: "3P".into(),
            stackup: "SG13G2".into(),
            greens_desc: "Homogeneous".into(),
            z0_ohm: 50.0,
            format: TouchstoneFormat::Ri,
            comments: vec![],
        };
        let txt = format_touchstone(&[pt], &hdr);
        let data_lines: Vec<&str> = txt
            .lines()
            .filter(|l| !l.starts_with('!') && !l.starts_with('#'))
            .collect();
        assert_eq!(data_lines.len(), 3);
        assert!(data_lines[0].contains("2.00000000e-2")); // S12
        assert!(data_lines[1].contains("4.00000000e-2")); // S21

        // SRF zero-crossing interpolation: Im(Z) = +10 at 20 GHz, -10 at 30 GHz -> 25 GHz
        let r0 = dummy_result(20e9, 2, vec![C64::ZERO; 4], Some(C64::new(2.0, 10.0)));
        let r1 = dummy_result(30e9, 2, vec![C64::ZERO; 4], Some(C64::new(2.0, -10.0)));
        let summary = summarize_sweep(&[r0, r1], Some(0.5));
        assert!((summary.srf_ghz.unwrap() - 25.0).abs() < 1e-9);
        assert!((summary.q_peak.unwrap() - 5.0).abs() < 1e-9);
        assert_eq!(build_freq_grid(1e9, 10e9, 4, true).len(), 4);
    }

    #[test]
    fn test_cli_bar_benchmark_end_to_end() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let gds = build_benchmark_gds(BenchmarkKind::Bar);
        let layout =
            load_and_preprocess(&gds, None, &stackup, &PreprocessOptions::default()).unwrap();
        let opts = MeshOptions {
            quality: MeshQuality::Uniform,
            max_cell_len_um: 50.0,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);
        let greens = GreensModel::Homogeneous { eps_r: 4.1 };
        let solver = PreparedSolver::new(&mesh, &greens, SolverConfig::default());
        let r_dc = solver
            .solve_dc_resistance(&mesh.ports[0].pos_nodes, &mesh.ports[1].pos_nodes)
            .unwrap();
        let res = solver.sweep(&[0.1e9, 1.0e9]).unwrap();
        let summary = summarize_sweep(&res, Some(r_dc));
        assert!((summary.r_dc_ohm.unwrap() - 0.22).abs() < 1e-6);
        assert!(summary.max_reciprocity_err < 1e-10);
        assert!(summary.min_passivity_margin >= -1e-9);
        let csv = format_csv(&res);
        assert_eq!(csv.lines().count(), 3);
    }
}
