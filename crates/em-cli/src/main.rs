use em_cli::args::{parse_args, usage, BenchmarkArgs, Command, GenGdsArgs, SolveArgs};
use em_cli::benchmarks::build_benchmark_gds;
use em_cli::export::{
    build_freq_grid, format_console_table, summarize_sweep, write_csv,
};
use em_cli::touchstone::{write_touchstone, TouchstoneFormat, TouchstoneHeader};
use em_solver::{GreensLut, GreensModel, PreparedSolver, SolverConfig};
use gds_io::{load_and_preprocess, PreprocessOptions};
use peec_mesher::{mesh_layout, MeshOptions, MeshQuality};
use stackup_ihp::Stackup;
use std::env;
use std::fs;
use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

struct RunRequest<'a> {
    label: &'a str,
    gds_bytes: &'a [u8],
    top_cell: Option<&'a str>,
    stackup: &'a Stackup,
    substrate_um: f64,
    greens: &'a GreensModel,
    greens_desc: &'a str,
    quality: MeshQuality,
    max_cell_um: f64,
    freqs_hz: &'a [f64],
    z0_ohm: f64,
    out_snp: Option<&'a Path>,
    out_csv: Option<&'a Path>,
    format: TouchstoneFormat,
    check_physics: bool,
}

fn load_greens(lut_path: Option<&Path>, homogeneous_eps_r: Option<f64>) -> Result<(GreensModel, String), String> {
    if let Some(eps_r) = homogeneous_eps_r {
        return Ok((
            GreensModel::Homogeneous { eps_r },
            format!("Homogeneous (eps_r = {eps_r})"),
        ));
    }
    let path = lut_path.ok_or_else(|| "specify either --lut <path> or --homogeneous <eps_r>".to_string())?;
    let lut = GreensLut::from_file(path)
        .map_err(|e| format!("failed to load Green's LUT {}: {e}", path.display()))?;
    let desc = format!(
        "Stratified CLKG v1 ({}, eps_ref={:.2}, {} z-planes, bottom_pec={})",
        path.display(),
        lut.eps_ref,
        lut.z_planes_um.len(),
        lut.bottom_is_pec
    );
    Ok((GreensModel::Stratified(Box::new(lut)), desc))
}

fn run_single(req: &RunRequest<'_>) -> Result<(), String> {
    let t0 = Instant::now();
    let layout = load_and_preprocess(
        req.gds_bytes,
        req.top_cell,
        req.stackup,
        &PreprocessOptions::default(),
    )
    .map_err(|e| format!("GDS preprocess error: {e}"))?;

    let f_max_hz = req.freqs_hz.iter().copied().fold(1e9_f64, f64::max);
    let opts = MeshOptions {
        quality: req.quality,
        f_max_hz,
        max_cell_len_um: req.max_cell_um,
        ..Default::default()
    };
    let mesh = mesh_layout(&layout, &opts);
    let nb = mesh.filaments.len();
    let n_pan = mesh.panels.len();
    let nn = mesh.nodes.len();
    let dim = nb + n_pan + nn;

    println!("\n=== {} ===", req.label);
    println!(
        "Mesh: {} filaments, {} panels, {} nodes (system dim = {}), {} ports",
        nb,
        n_pan,
        nn,
        dim,
        mesh.ports.len()
    );

    let solver = PreparedSolver::new(
        &mesh,
        req.greens,
        SolverConfig {
            z0_ohm: req.z0_ohm,
            direct_diff_2port: true,
        },
    );

    let r_dc = if mesh.ports.len() == 2
        && !mesh.ports[0].pos_nodes.is_empty()
        && !mesh.ports[1].pos_nodes.is_empty()
    {
        solver
            .solve_dc_resistance(&mesh.ports[0].pos_nodes, &mesh.ports[1].pos_nodes)
            .ok()
    } else {
        None
    };

    let t_solve = Instant::now();
    let results = solver
        .sweep(req.freqs_hz)
        .map_err(|e| format!("solver error: {e}"))?;
    let solve_ms = t_solve.elapsed().as_secs_f64() * 1e3;
    let total_ms = t0.elapsed().as_secs_f64() * 1e3;

    let summary = summarize_sweep(&results, r_dc);
    print!("{}", format_console_table(&results));

    let r_dc_str = summary
        .r_dc_ohm
        .map(|v| format!("{v:.4} Ohm"))
        .unwrap_or_else(|| "open/N/A".into());
    let l_str = summary
        .l_low_nh
        .map(|v| format!("{v:.4} nH"))
        .unwrap_or_else(|| "N/A".into());
    let q_str = match (summary.q_peak, summary.f_q_peak_ghz) {
        (Some(q), Some(fq)) => format!("{q:.2} @ {fq:.2} GHz"),
        _ => "N/A".into(),
    };
    let srf_str = summary
        .srf_ghz
        .map(|f| format!("{f:.2} GHz"))
        .unwrap_or_else(|| format!("> {:.2} GHz", f_max_hz * 1e-9));

    println!(
        "Summary: R_dc={r_dc_str} | L_low={l_str} | Q_peak={q_str} | SRF={srf_str}"
    );
    println!(
        "Physics: max|S_ij-S_ji|={:.2e} | min(1-sum|S|^2)={:.2e} | solve={solve_ms:.1} ms ({:.1} ms/pt, total={total_ms:.1} ms)",
        summary.max_reciprocity_err,
        summary.min_passivity_margin,
        solve_ms / req.freqs_hz.len().max(1) as f64
    );

    if let Some(snp_path) = req.out_snp {
        let mut comments = vec![
            format!("Benchmark/Cell: {}", req.label),
            format!("Mesh: {nb} filaments, {n_pan} panels, {nn} nodes (dim={dim})"),
            format!("R_dc: {r_dc_str} | L_low: {l_str} | Q_peak: {q_str} | SRF: {srf_str}"),
        ];
        if req.format == TouchstoneFormat::Ma {
            comments.push("Format: magnitude and angle [deg]".into());
        }
        let header = TouchstoneHeader {
            title: "Cluck 2.5D Stratified PEEC Solver (em-cli v0.1.0)".into(),
            stackup: format!("IHP SG13G2 ({:.0} um bulk)", req.substrate_um),
            greens_desc: req.greens_desc.to_string(),
            z0_ohm: req.z0_ohm,
            format: req.format,
            comments,
        };
        write_touchstone(snp_path, &results, &header)
            .map_err(|e| format!("failed to write {}: {e}", snp_path.display()))?;
        println!("Wrote Touchstone: {}", snp_path.display());
    }

    if let Some(csv_path) = req.out_csv {
        write_csv(csv_path, &results)
            .map_err(|e| format!("failed to write {}: {e}", csv_path.display()))?;
        println!("Wrote CSV:        {}", csv_path.display());
    }

    if req.check_physics {
        if summary.max_reciprocity_err > 1e-8 {
            return Err(format!(
                "reciprocity check failed on {}: {:.2e} > 1e-8",
                req.label, summary.max_reciprocity_err
            ));
        }
        if summary.min_passivity_margin < -1e-7 {
            return Err(format!(
                "passivity check failed on {}: {:.2e} < -1e-7",
                req.label, summary.min_passivity_margin
            ));
        }
    }

    Ok(())
}

fn cmd_solve(args: SolveArgs) -> Result<(), String> {
    let stackup = Stackup::ihp_sg13g2(args.substrate_um)
        .map_err(|e| format!("invalid SG13G2 substrate height {}: {e}", args.substrate_um))?;
    let (greens, greens_desc) = load_greens(args.lut_path.as_deref(), args.homogeneous_eps_r)?;
    let gds_bytes = fs::read(&args.gds_path)
        .map_err(|e| format!("failed to read {}: {e}", args.gds_path.display()))?;
    let freqs = build_freq_grid(args.f_start_hz, args.f_stop_hz, args.points, args.log_spaced);
    let label = args.gds_path.display().to_string();

    run_single(&RunRequest {
        label: &label,
        gds_bytes: &gds_bytes,
        top_cell: args.top_cell.as_deref(),
        stackup: &stackup,
        substrate_um: args.substrate_um,
        greens: &greens,
        greens_desc: &greens_desc,
        quality: args.quality,
        max_cell_um: args.max_cell_um,
        freqs_hz: &freqs,
        z0_ohm: args.z0_ohm,
        out_snp: args.out_snp.as_deref(),
        out_csv: args.out_csv.as_deref(),
        format: args.format,
        check_physics: args.check_physics,
    })
}

fn cmd_benchmark(args: BenchmarkArgs) -> Result<(), String> {
    let stackup = Stackup::ihp_sg13g2(args.substrate_um)
        .map_err(|e| format!("invalid SG13G2 substrate height {}: {e}", args.substrate_um))?;
    let (greens, greens_desc) = load_greens(args.lut_path.as_deref(), args.homogeneous_eps_r)?;
    let freqs = build_freq_grid(args.f_start_hz, args.f_stop_hz, args.points, true);

    if let Some(dir) = &args.out_dir {
        fs::create_dir_all(dir)
            .map_err(|e| format!("failed to create {}: {e}", dir.display()))?;
    }

    for kind in args.kinds {
        let gds = build_benchmark_gds(kind);
        let name = kind.name();
        let (snp_buf, csv_buf) = if let Some(dir) = &args.out_dir {
            let gds_out = dir.join(format!("{name}.gds"));
            fs::write(&gds_out, &gds)
                .map_err(|e| format!("failed to write {}: {e}", gds_out.display()))?;
            (
                Some(dir.join(format!("{name}.s2p"))),
                Some(dir.join(format!("{name}.csv"))),
            )
        } else {
            (None, None)
        };

        run_single(&RunRequest {
            label: name,
            gds_bytes: &gds,
            top_cell: None,
            stackup: &stackup,
            substrate_um: args.substrate_um,
            greens: &greens,
            greens_desc: &greens_desc,
            quality: args.quality,
            max_cell_um: kind.default_max_cell_um(),
            freqs_hz: &freqs,
            z0_ohm: 50.0,
            out_snp: snp_buf.as_deref(),
            out_csv: csv_buf.as_deref(),
            format: TouchstoneFormat::Ri,
            check_physics: args.check_physics,
        })?;
    }
    Ok(())
}

fn cmd_gen_gds(args: GenGdsArgs) -> Result<(), String> {
    if let Some(parent) = args.out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {e}", parent.display()))?;
        }
    }
    let bytes = build_benchmark_gds(args.kind);
    fs::write(&args.out_path, &bytes)
        .map_err(|e| format!("failed to write {}: {e}", args.out_path.display()))?;
    println!("Wrote {} ({} bytes)", args.out_path.display(), bytes.len());
    Ok(())
}

fn main() -> ExitCode {
    let raw: Vec<String> = env::args().skip(1).collect();
    let res = match parse_args(&raw) {
        Ok(Command::Help) => {
            print!("{}", usage());
            Ok(())
        }
        Ok(Command::Solve(a)) => cmd_solve(a),
        Ok(Command::Benchmark(a)) => cmd_benchmark(a),
        Ok(Command::GenGds(a)) => cmd_gen_gds(a),
        Err(e) => Err(e),
    };

    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
