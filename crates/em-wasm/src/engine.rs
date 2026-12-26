//! Pure-Rust stateful browser solver engine (unit-testable on native targets).

use crate::benchmarks::{build_benchmark_gds, BenchmarkKind};
use crate::export::{
    build_freq_grid, format_csv, format_touchstone, summarize_sweep, to_point_export, PointExport,
    SweepExport, TouchstoneFormat, TouchstoneMeta,
};
use em_solver::{FreqPointResult, GreensLut, GreensModel, PreparedSolver, SolverConfig};
use gds_io::{load_and_preprocess, PreprocessOptions};
use peec_mesher::{mesh_layout, MeshOptions, MeshQuality, PeecMesh};
use serde::Serialize;
use stackup_ihp::Stackup;

#[derive(Debug, Clone, Serialize)]
pub struct LutInfo {
    pub eps_ref: f64,
    pub bottom_is_pec: bool,
    pub n_z: usize,
    pub n_rho: usize,
    pub n_freq: usize,
    pub n_conf: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct MeshStats {
    pub label: String,
    pub substrate_um: f64,
    pub n_filaments: usize,
    pub n_panels: usize,
    pub n_nodes: usize,
    pub system_dim: usize,
    pub n_ports: usize,
    /// `[xmin, ymin, zmin, xmax, ymax, zmax]` in micrometers.
    pub bbox_um: [f64; 6],
}

pub struct LoadRequest<'a> {
    pub label: &'a str,
    pub bytes: &'a [u8],
    pub top_cell: Option<&'a str>,
    pub substrate_um: f64,
    pub quality: &'a str,
    pub max_cell_um: f64,
    pub f_max_hz: f64,
}

pub struct SweepRequest {
    pub f_start_hz: f64,
    pub f_stop_hz: f64,
    pub points: usize,
    pub log_spaced: bool,
    pub z0_ohm: f64,
    pub format: TouchstoneFormat,
}

pub struct CluckEngine {
    greens: GreensModel,
    greens_desc: String,
    substrate_um: f64,
    layout_label: String,
    mesh: Option<PeecMesh>,
    last_results: Vec<FreqPointResult>,
    last_r_dc: Option<f64>,
    last_z0_ohm: f64,
}

impl Default for CluckEngine {
    fn default() -> Self {
        Self::new()
    }
}

fn parse_quality(s: &str) -> Result<MeshQuality, String> {
    match s.to_ascii_lowercase().as_str() {
        "uniform" => Ok(MeshQuality::Uniform),
        "interactive" => Ok(MeshQuality::Interactive),
        "signoff" | "sign-off" => Ok(MeshQuality::SignOff),
        other => Err(format!(
            "invalid quality '{other}' (expected uniform, interactive, or signoff)"
        )),
    }
}

fn compute_bbox_um(mesh: &PeecMesh) -> [f64; 6] {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];

    for p in &mesh.panels {
        let hu = 0.5 * p.length_u_um;
        let hv = 0.5 * p.length_v_um;
        for su in [-1.0_f64, 1.0] {
            for sv in [-1.0_f64, 1.0] {
                for axis in 0..3 {
                    let v = p.center_um[axis] + su * hu * p.u_dir[axis] + sv * hv * p.v_dir[axis];
                    lo[axis] = lo[axis].min(v);
                    hi[axis] = hi[axis].max(v);
                }
            }
        }
    }

    if !lo[0].is_finite() {
        for f in &mesh.filaments {
            let r = 0.5 * f.width_um.max(f.thick_um).max(f.length_um);
            for axis in 0..3 {
                lo[axis] = lo[axis].min(f.center_um[axis] - r);
                hi[axis] = hi[axis].max(f.center_um[axis] + r);
            }
        }
    }

    if !lo[0].is_finite() {
        [0.0; 6]
    } else {
        [lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]]
    }
}

impl CluckEngine {
    pub fn new() -> Self {
        Self {
            greens: GreensModel::Homogeneous { eps_r: 4.1 },
            greens_desc: "Homogeneous (eps_r = 4.10)".into(),
            substrate_um: 300.0,
            layout_label: String::new(),
            mesh: None,
            last_results: Vec::new(),
            last_r_dc: None,
            last_z0_ohm: 50.0,
        }
    }

    pub fn backend_info(&self) -> &'static str {
        "wasm-cpu-f64 (uninverted equipotential PEEC)"
    }

    pub fn load_greens_lut(&mut self, bytes: &[u8]) -> Result<LutInfo, String> {
        let lut = GreensLut::from_bytes(bytes).map_err(|e| format!("CLKG LUT load error: {e}"))?;
        let info = LutInfo {
            eps_ref: lut.eps_ref,
            bottom_is_pec: lut.bottom_is_pec,
            n_z: lut.z_planes_um.len(),
            n_rho: lut.rho_grid_um.len(),
            n_freq: lut.freq_grid_hz.len(),
            n_conf: lut.conf_s_um.len(),
        };
        self.greens_desc = format!(
            "Stratified CLKG v1 (eps_ref={:.2}, {} z-planes, bottom_pec={})",
            info.eps_ref, info.n_z, info.bottom_is_pec
        );
        self.greens = GreensModel::Stratified(Box::new(lut));
        Ok(info)
    }

    pub fn set_homogeneous(&mut self, eps_r: f64) -> Result<(), String> {
        if !eps_r.is_finite() || eps_r <= 0.0 {
            return Err(format!("eps_r must be finite and positive, got {eps_r}"));
        }
        self.greens_desc = format!("Homogeneous (eps_r = {eps_r:.2})");
        self.greens = GreensModel::Homogeneous { eps_r };
        Ok(())
    }

    pub fn load_gds(&mut self, req: &LoadRequest<'_>) -> Result<MeshStats, String> {
        if !req.max_cell_um.is_finite() || req.max_cell_um <= 0.0 {
            return Err("max_cell_um must be positive".into());
        }
        if !req.f_max_hz.is_finite() || req.f_max_hz <= 0.0 {
            return Err("f_max_hz must be positive".into());
        }
        let quality = parse_quality(req.quality)?;
        if matches!(self.greens, GreensModel::Stratified(_)) && (req.substrate_um - 300.0).abs() > 0.5 {
            return Err(format!(
                "bundled CLKG v1 LUT is baked for 300 um bulk (no substrate height in v1 header); switch to Homogeneous mode for {:.0} um",
                req.substrate_um
            ));
        }
        let stackup = Stackup::ihp_sg13g2(req.substrate_um)
            .map_err(|e| format!("invalid SG13G2 substrate height {}: {e}", req.substrate_um))?;
        let layout = load_and_preprocess(
            req.bytes,
            req.top_cell,
            &stackup,
            &PreprocessOptions::default(),
        )
        .map_err(|e| format!("GDS preprocess error: {e}"))?;

        let opts = MeshOptions {
            quality,
            f_max_hz: req.f_max_hz,
            max_cell_len_um: req.max_cell_um,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);
        let stats = MeshStats {
            label: req.label.to_string(),
            substrate_um: req.substrate_um,
            n_filaments: mesh.filaments.len(),
            n_panels: mesh.panels.len(),
            n_nodes: mesh.nodes.len(),
            system_dim: mesh.filaments.len() + mesh.panels.len() + mesh.nodes.len(),
            n_ports: mesh.ports.len(),
            bbox_um: compute_bbox_um(&mesh),
        };

        self.substrate_um = req.substrate_um;
        self.layout_label = req.label.to_string();
        self.mesh = Some(mesh);
        self.last_results.clear();
        self.last_r_dc = None;
        Ok(stats)
    }

    pub fn load_benchmark(
        &mut self,
        name: &str,
        substrate_um: f64,
        quality: &str,
        f_max_hz: f64,
    ) -> Result<MeshStats, String> {
        let kind = BenchmarkKind::parse(name)
            .ok_or_else(|| format!("unknown benchmark '{name}' (bar|ind1t|ind2t|txline|ind_ct|xfmr_planar|xfmr_stacked|balun)"))?;
        let bytes = build_benchmark_gds(kind);
        self.load_gds(&LoadRequest {
            label: kind.name(),
            bytes: &bytes,
            top_cell: None,
            substrate_um,
            quality,
            max_cell_um: kind.default_max_cell_um(),
            f_max_hz,
        })
    }

    /// Packed filament boxes: 13 `f32` per filament
    /// `[cx, cy, cz, tx, ty, tz, wx, wy, wz, length_um, width_um, thick_um, is_via]`.
    pub fn filament_geometry_f32(&self) -> Vec<f32> {
        let Some(mesh) = &self.mesh else {
            return Vec::new();
        };
        let mut buf = Vec::with_capacity(mesh.filaments.len() * 13);
        for f in &mesh.filaments {
            buf.extend_from_slice(&[
                f.center_um[0] as f32,
                f.center_um[1] as f32,
                f.center_um[2] as f32,
                f.tangent[0] as f32,
                f.tangent[1] as f32,
                f.tangent[2] as f32,
                f.width_dir[0] as f32,
                f.width_dir[1] as f32,
                f.width_dir[2] as f32,
                f.length_um as f32,
                f.width_um as f32,
                f.thick_um as f32,
                if f.is_via { 1.0 } else { 0.0 },
            ]);
        }
        buf
    }

    /// Packed charge panels: 12 `f32` per panel
    /// `[cx, cy, cz, ux, uy, uz, vx, vy, vz, length_u_um, length_v_um, is_tm2_sidewall]`.
    pub fn panel_geometry_f32(&self) -> Vec<f32> {
        let Some(mesh) = &self.mesh else {
            return Vec::new();
        };
        let mut buf = Vec::with_capacity(mesh.panels.len() * 12);
        for p in &mesh.panels {
            buf.extend_from_slice(&[
                p.center_um[0] as f32,
                p.center_um[1] as f32,
                p.center_um[2] as f32,
                p.u_dir[0] as f32,
                p.u_dir[1] as f32,
                p.u_dir[2] as f32,
                p.v_dir[0] as f32,
                p.v_dir[1] as f32,
                p.v_dir[2] as f32,
                p.length_u_um as f32,
                p.length_v_um as f32,
                if p.is_tm2_sidewall { 1.0 } else { 0.0 },
            ]);
        }
        buf
    }

    pub fn run_sweep_with_cb<F>(
        &mut self,
        req: &SweepRequest,
        mut on_point: F,
    ) -> Result<SweepExport, String>
    where
        F: FnMut(usize, usize, &PointExport),
    {
        let mesh = self
            .mesh
            .as_ref()
            .ok_or_else(|| "no layout loaded: call load_gds or load_benchmark first".to_string())?;
        if !req.z0_ohm.is_finite() || req.z0_ohm <= 0.0 {
            return Err("z0_ohm must be positive".into());
        }
        if !req.f_start_hz.is_finite()
            || !req.f_stop_hz.is_finite()
            || req.f_start_hz <= 0.0
            || req.f_stop_hz < req.f_start_hz
        {
            return Err("invalid frequency range (require 0 < f_start_hz <= f_stop_hz)".into());
        }

        let freqs = build_freq_grid(req.f_start_hz, req.f_stop_hz, req.points, req.log_spaced);
        let solver = PreparedSolver::new(
            mesh,
            &self.greens,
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

        let mut results = Vec::with_capacity(freqs.len());
        let mut points_exp = Vec::with_capacity(freqs.len());
        let total = freqs.len();

        for (i, &f_hz) in freqs.iter().enumerate() {
            let res = solver
                .solve_freq(f_hz)
                .map_err(|e| format!("solve failed at {f_hz:.3e} Hz: {e}"))?;
            let pt_exp = to_point_export(&res);
            on_point(i + 1, total, &pt_exp);
            results.push(res);
            points_exp.push(pt_exp);
        }

        let summary = summarize_sweep(&results, r_dc);
        let meta = TouchstoneMeta {
            label: &self.layout_label,
            substrate_um: self.substrate_um,
            greens_desc: &self.greens_desc,
            z0_ohm: req.z0_ohm,
            format: req.format,
            summary: &summary,
        };
        let touchstone_snp = format_touchstone(&results, &meta);
        let csv = format_csv(&results);

        self.last_results = results;
        self.last_r_dc = r_dc;
        self.last_z0_ohm = req.z0_ohm;

        Ok(SweepExport {
            label: self.layout_label.clone(),
            z0_ohm: req.z0_ohm,
            summary,
            points: points_exp,
            touchstone_snp,
            csv,
        })
    }

    pub fn export_touchstone(&self, format: TouchstoneFormat) -> Result<String, String> {
        if self.last_results.is_empty() {
            return Err("no sweep results available yet".into());
        }
        let summary = summarize_sweep(&self.last_results, self.last_r_dc);
        let meta = TouchstoneMeta {
            label: &self.layout_label,
            substrate_um: self.substrate_um,
            greens_desc: &self.greens_desc,
            z0_ohm: self.last_z0_ohm,
            format,
            summary: &summary,
        };
        Ok(format_touchstone(&self.last_results, &meta))
    }

    pub fn export_csv(&self) -> Result<String, String> {
        if self.last_results.is_empty() {
            return Err("no sweep results available yet".into());
        }
        Ok(format_csv(&self.last_results))
    }
}
