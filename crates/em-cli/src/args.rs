//! Zero-dependency CLI argument parser for `em-cli`.

use crate::benchmarks::BenchmarkKind;
use crate::touchstone::TouchstoneFormat;
use peec_mesher::MeshQuality;
use std::path::PathBuf;

pub const DEFAULT_LUT_PATH: &str = "packages/web/public/data/sg13g2_greens_v1.bin";

#[derive(Debug, Clone)]
pub enum Command {
    Help,
    Solve(SolveArgs),
    Benchmark(BenchmarkArgs),
    GenGds(GenGdsArgs),
}

#[derive(Debug, Clone)]
pub struct SolveArgs {
    pub gds_path: PathBuf,
    pub top_cell: Option<String>,
    pub substrate_um: f64,
    pub lut_path: Option<PathBuf>,
    pub homogeneous_eps_r: Option<f64>,
    pub quality: MeshQuality,
    pub max_cell_um: f64,
    pub f_start_hz: f64,
    pub f_stop_hz: f64,
    pub points: usize,
    pub log_spaced: bool,
    pub z0_ohm: f64,
    pub out_snp: Option<PathBuf>,
    pub out_csv: Option<PathBuf>,
    pub format: TouchstoneFormat,
    pub check_physics: bool,
}

#[derive(Debug, Clone)]
pub struct BenchmarkArgs {
    pub kinds: Vec<BenchmarkKind>,
    pub substrate_um: f64,
    pub lut_path: Option<PathBuf>,
    pub homogeneous_eps_r: Option<f64>,
    pub quality: MeshQuality,
    pub f_start_hz: f64,
    pub f_stop_hz: f64,
    pub points: usize,
    pub out_dir: Option<PathBuf>,
    pub check_physics: bool,
}

#[derive(Debug, Clone)]
pub struct GenGdsArgs {
    pub kind: BenchmarkKind,
    pub out_path: PathBuf,
}

pub fn usage() -> &'static str {
    "\
Cluck 2.5D Stratified PEEC EM Solver CLI (IHP SG13G2)

USAGE:
  em-cli solve --gds <file.gds> [OPTIONS]
  em-cli benchmark --name <bar|ind1t|ind2t|txline|ind_ct|xfmr_planar|xfmr_stacked|balun|all> [OPTIONS]
  em-cli gen-gds --name <bar|ind1t|ind2t|txline|ind_ct|xfmr_planar|xfmr_stacked|balun> --out <file.gds>

COMMON OPTIONS:
  --substrate <300|200>         SG13G2 bulk thickness in um (default: 300)
  --lut <path>                  CLKG v1 Green's LUT path (default: packages/web/public/data/sg13g2_greens_v1.bin)
  --homogeneous <eps_r>         Use unbounded homogeneous dielectric instead of LUT
  --quality <uniform|interactive|signoff>  Mesh refinement preset (default: interactive)
  --f-start <Hz>                Start frequency in Hz (default: 0.1e9)
  --f-stop <Hz>                 Stop frequency in Hz (default: 65e9)
  --points <N>                  Sweep point count (default: 17)
  --check-physics               Exit non-zero if reciprocity or passivity fails

SOLVE OPTIONS:
  --top <cell>                  Top cell override
  --max-cell <um>               Max segment length in um (default: 30)
  --log                         Logarithmically spaced frequency sweep (default: true)
  --lin                         Linearly spaced frequency sweep
  --z0 <Ohm>                    Port reference impedance (default: 50)
  --out-snp <file.sNp>          Write Touchstone v1.0 S-parameter file
  --out-csv <file.csv>          Write CSV L/R/Q and S-parameter sweep table
  --format <ri|ma>              Touchstone data format (default: ri)

BENCHMARK OPTIONS:
  --out-dir <dir>               Write .gds, .sNp, and .csv outputs into <dir>
"
}

fn next_val<'a>(args: &'a [String], idx: &mut usize, flag: &str) -> Result<&'a str, String> {
    *idx += 1;
    args.get(*idx)
        .map(String::as_str)
        .ok_or_else(|| format!("missing value for {flag}"))
}

fn parse_quality(s: &str) -> Result<MeshQuality, String> {
    match s.to_ascii_lowercase().as_str() {
        "uniform" => Ok(MeshQuality::Uniform),
        "interactive" => Ok(MeshQuality::Interactive),
        "signoff" | "sign-off" => Ok(MeshQuality::SignOff),
        other => Err(format!("invalid --quality value: {other}")),
    }
}

fn parse_f64(s: &str, flag: &str) -> Result<f64, String> {
    s.parse::<f64>()
        .map_err(|_| format!("invalid float for {flag}: {s}"))
}

fn parse_usize(s: &str, flag: &str) -> Result<usize, String> {
    s.parse::<usize>()
        .map_err(|_| format!("invalid integer for {flag}: {s}"))
}

pub fn parse_args(raw: &[String]) -> Result<Command, String> {
    if raw.is_empty() || matches!(raw[0].as_str(), "-h" | "--help" | "help") {
        return Ok(Command::Help);
    }

    match raw[0].as_str() {
        "solve" => parse_solve(&raw[1..]),
        "benchmark" => parse_benchmark(&raw[1..]),
        "gen-gds" => parse_gen_gds(&raw[1..]),
        other => Err(format!("unknown subcommand '{other}'. Run with --help for usage.")),
    }
}

fn parse_solve(args: &[String]) -> Result<Command, String> {
    let mut gds_path: Option<PathBuf> = None;
    let mut top_cell = None;
    let mut substrate_um = 300.0;
    let mut lut_path = Some(PathBuf::from(DEFAULT_LUT_PATH));
    let mut homogeneous_eps_r = None;
    let mut quality = MeshQuality::Interactive;
    let mut max_cell_um = 30.0;
    let mut f_start_hz = 0.1e9;
    let mut f_stop_hz = 65.0e9;
    let mut points = 17usize;
    let mut log_spaced = true;
    let mut z0_ohm = 50.0;
    let mut out_snp = None;
    let mut out_csv = None;
    let mut format = TouchstoneFormat::Ri;
    let mut check_physics = false;

    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "--gds" => gds_path = Some(PathBuf::from(next_val(args, &mut i, flag)?)),
            "--top" => top_cell = Some(next_val(args, &mut i, flag)?.to_string()),
            "--substrate" => substrate_um = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--lut" => {
                lut_path = Some(PathBuf::from(next_val(args, &mut i, flag)?));
                homogeneous_eps_r = None;
            }
            "--homogeneous" => {
                homogeneous_eps_r = Some(parse_f64(next_val(args, &mut i, flag)?, flag)?);
                lut_path = None;
            }
            "--quality" => quality = parse_quality(next_val(args, &mut i, flag)?)?,
            "--max-cell" => max_cell_um = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--f-start" => f_start_hz = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--f-stop" => f_stop_hz = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--points" => points = parse_usize(next_val(args, &mut i, flag)?, flag)?,
            "--log" => log_spaced = true,
            "--lin" => log_spaced = false,
            "--z0" => z0_ohm = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--out-snp" => out_snp = Some(PathBuf::from(next_val(args, &mut i, flag)?)),
            "--out-csv" => out_csv = Some(PathBuf::from(next_val(args, &mut i, flag)?)),
            "--format" => {
                let v = next_val(args, &mut i, flag)?;
                format = match v.to_ascii_lowercase().as_str() {
                    "ri" => TouchstoneFormat::Ri,
                    "ma" => TouchstoneFormat::Ma,
                    _ => return Err(format!("invalid --format value: {v} (expected ri or ma)")),
                };
            }
            "--check-physics" => check_physics = true,
            "-h" | "--help" => return Ok(Command::Help),
            other => return Err(format!("unknown option '{other}'")),
        }
        i += 1;
    }

    let gds_path = gds_path.ok_or_else(|| "solve requires --gds <file.gds>".to_string())?;
    Ok(Command::Solve(SolveArgs {
        gds_path,
        top_cell,
        substrate_um,
        lut_path,
        homogeneous_eps_r,
        quality,
        max_cell_um,
        f_start_hz,
        f_stop_hz,
        points,
        log_spaced,
        z0_ohm,
        out_snp,
        out_csv,
        format,
        check_physics,
    }))
}

fn parse_benchmark(args: &[String]) -> Result<Command, String> {
    let mut name = String::from("all");
    let mut substrate_um = 300.0;
    let mut lut_path = Some(PathBuf::from(DEFAULT_LUT_PATH));
    let mut homogeneous_eps_r = None;
    let mut quality = MeshQuality::Interactive;
    let mut f_start_hz = 0.1e9;
    let mut f_stop_hz = 65.0e9;
    let mut points = 17usize;
    let mut out_dir = None;
    let mut check_physics = false;

    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "--name" => name = next_val(args, &mut i, flag)?.to_string(),
            "--substrate" => substrate_um = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--lut" => {
                lut_path = Some(PathBuf::from(next_val(args, &mut i, flag)?));
                homogeneous_eps_r = None;
            }
            "--homogeneous" => {
                homogeneous_eps_r = Some(parse_f64(next_val(args, &mut i, flag)?, flag)?);
                lut_path = None;
            }
            "--quality" => quality = parse_quality(next_val(args, &mut i, flag)?)?,
            "--f-start" => f_start_hz = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--f-stop" => f_stop_hz = parse_f64(next_val(args, &mut i, flag)?, flag)?,
            "--points" => points = parse_usize(next_val(args, &mut i, flag)?, flag)?,
            "--out-dir" => out_dir = Some(PathBuf::from(next_val(args, &mut i, flag)?)),
            "--check-physics" => check_physics = true,
            "-h" | "--help" => return Ok(Command::Help),
            other => return Err(format!("unknown option '{other}'")),
        }
        i += 1;
    }

    let kinds = if name.eq_ignore_ascii_case("all") {
        BenchmarkKind::all().to_vec()
    } else {
        vec![BenchmarkKind::parse(&name)
            .ok_or_else(|| format!("unknown benchmark '{name}' (bar|ind1t|ind2t|txline|ind_ct|xfmr_planar|xfmr_stacked|balun|all)"))?]
    };

    Ok(Command::Benchmark(BenchmarkArgs {
        kinds,
        substrate_um,
        lut_path,
        homogeneous_eps_r,
        quality,
        f_start_hz,
        f_stop_hz,
        points,
        out_dir,
        check_physics,
    }))
}

fn parse_gen_gds(args: &[String]) -> Result<Command, String> {
    let mut name: Option<String> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "--name" => name = Some(next_val(args, &mut i, flag)?.to_string()),
            "--out" => out_path = Some(PathBuf::from(next_val(args, &mut i, flag)?)),
            "-h" | "--help" => return Ok(Command::Help),
            other => return Err(format!("unknown option '{other}'")),
        }
        i += 1;
    }
    let name = name.ok_or_else(|| "gen-gds requires --name <bar|ind1t|ind2t|txline|ind_ct|xfmr_planar|xfmr_stacked|balun>".to_string())?;
    let kind = BenchmarkKind::parse(&name)
        .ok_or_else(|| format!("unknown benchmark '{name}'"))?;
    let out_path = out_path.ok_or_else(|| "gen-gds requires --out <file.gds>".to_string())?;
    Ok(Command::GenGds(GenGdsArgs { kind, out_path }))
}
