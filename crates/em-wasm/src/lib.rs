pub mod benchmarks;
pub mod engine;
pub mod export;

use benchmarks::{build_benchmark_gds, BenchmarkKind};
use engine::{CluckEngine, LoadRequest, SweepRequest};
use export::{PointExport, TouchstoneFormat};
use serde::Serialize;
use wasm_bindgen::prelude::*;

#[derive(Serialize)]
struct ProgressMsg<'a> {
    done: usize,
    total: usize,
    point: &'a PointExport,
}

fn to_js_err(msg: String) -> JsValue {
    JsValue::from_str(&msg)
}

fn to_json<T: Serialize>(val: &T) -> Result<String, JsValue> {
    serde_json::to_string(val).map_err(|e| to_js_err(format!("JSON serialize error: {e}")))
}

#[wasm_bindgen]
pub struct WasmCluckSolver {
    inner: CluckEngine,
}

#[wasm_bindgen]
impl WasmCluckSolver {
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self {
            inner: CluckEngine::new(),
        }
    }

    pub fn backend_info(&self) -> String {
        self.inner.backend_info().to_string()
    }

    pub fn load_greens_lut(&mut self, bytes: &[u8]) -> Result<String, JsValue> {
        let info = self.inner.load_greens_lut(bytes).map_err(to_js_err)?;
        to_json(&info)
    }

    pub fn set_homogeneous(&mut self, eps_r: f64) -> Result<(), JsValue> {
        self.inner.set_homogeneous(eps_r).map_err(to_js_err)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn load_gds(
        &mut self,
        label: &str,
        bytes: &[u8],
        top_cell: Option<String>,
        substrate_um: f64,
        quality: &str,
        max_cell_um: f64,
        f_max_hz: f64,
    ) -> Result<String, JsValue> {
        let stats = self
            .inner
            .load_gds(&LoadRequest {
                label,
                bytes,
                top_cell: top_cell.as_deref(),
                substrate_um,
                quality,
                max_cell_um,
                f_max_hz,
            })
            .map_err(to_js_err)?;
        to_json(&stats)
    }

    pub fn load_benchmark(
        &mut self,
        name: &str,
        substrate_um: f64,
        quality: &str,
        f_max_hz: f64,
    ) -> Result<String, JsValue> {
        let stats = self
            .inner
            .load_benchmark(name, substrate_um, quality, f_max_hz)
            .map_err(to_js_err)?;
        to_json(&stats)
    }

    pub fn benchmark_gds_bytes(name: &str) -> Result<Vec<u8>, JsValue> {
        let kind = BenchmarkKind::parse(name)
            .ok_or_else(|| to_js_err(format!("unknown benchmark '{name}'")))?;
        Ok(build_benchmark_gds(kind))
    }

    pub fn filament_geometry_f32(&self) -> Vec<f32> {
        self.inner.filament_geometry_f32()
    }

    pub fn panel_geometry_f32(&self) -> Vec<f32> {
        self.inner.panel_geometry_f32()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn solve_sweep_json(
        &mut self,
        f_start_hz: f64,
        f_stop_hz: f64,
        points: usize,
        log_spaced: bool,
        z0_ohm: f64,
        touchstone_format: &str,
        on_progress: Option<js_sys::Function>,
    ) -> Result<String, JsValue> {
        let format = TouchstoneFormat::parse(touchstone_format).map_err(to_js_err)?;
        let out = self
            .inner
            .run_sweep_with_cb(
                &SweepRequest {
                    f_start_hz,
                    f_stop_hz,
                    points,
                    log_spaced,
                    z0_ohm,
                    format,
                },
                |done, total, point| {
                    if let Some(cb) = &on_progress {
                        if let Ok(payload) = serde_json::to_string(&ProgressMsg { done, total, point }) {
                            let _ = cb.call1(&JsValue::NULL, &JsValue::from_str(&payload));
                        }
                    }
                },
            )
            .map_err(to_js_err)?;
        to_json(&out)
    }

    pub fn export_touchstone(&self, format: &str) -> Result<String, JsValue> {
        let fmt = TouchstoneFormat::parse(format).map_err(to_js_err)?;
        self.inner.export_touchstone(fmt).map_err(to_js_err)
    }

    pub fn export_csv(&self) -> Result<String, JsValue> {
        self.inner.export_csv().map_err(to_js_err)
    }
}

impl Default for WasmCluckSolver {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::engine::{CluckEngine, SweepRequest};
    use super::export::TouchstoneFormat;
    use std::fs;

    const SG13G2_LUT_PATH: &str =
        concat!(env!("CARGO_MANIFEST_DIR"), "/../../packages/web/public/data/sg13g2_greens_v1.bin");

    #[test]
    fn test_wasm_engine_bar_homogeneous_and_exports() {
        let mut eng = CluckEngine::new();
        eng.set_homogeneous(4.1).unwrap();
        let stats = eng.load_benchmark("bar", 300.0, "uniform", 1e9).unwrap();
        assert_eq!(stats.n_ports, 2);
        assert!(stats.n_filaments > 0 && stats.n_panels > 0);
        assert_eq!(eng.filament_geometry_f32().len(), stats.n_filaments * 13);
        assert_eq!(eng.panel_geometry_f32().len(), stats.n_panels * 12);

        let mut seen = Vec::new();
        let out = eng
            .run_sweep_with_cb(
                &SweepRequest {
                    f_start_hz: 0.1e9,
                    f_stop_hz: 1.0e9,
                    points: 3,
                    log_spaced: true,
                    z0_ohm: 50.0,
                    format: TouchstoneFormat::Ri,
                },
                |done, total, _| seen.push((done, total)),
            )
            .unwrap();

        assert_eq!(seen, vec![(1, 3), (2, 3), (3, 3)]);
        assert!((out.summary.r_dc_ohm.unwrap() - 0.22).abs() < 1e-6);
        assert!(out.touchstone_snp.contains("# GHZ S RI R 50.000"));
        assert_eq!(out.csv.lines().count(), 4);
        assert!(eng.export_touchstone(TouchstoneFormat::Ma).unwrap().contains("# GHZ S MA R 50.000"));
    }

    #[test]
    fn test_wasm_engine_sg13g2_ind2t_lut_sweep_and_geometry() {
        let lut_bytes = fs::read(SG13G2_LUT_PATH).unwrap();
        let mut eng = CluckEngine::new();
        let lut_info = eng.load_greens_lut(&lut_bytes).unwrap();
        assert!(lut_info.bottom_is_pec);
        assert_eq!(lut_info.n_z, 12);

        let stats = eng.load_benchmark("ind2t", 300.0, "interactive", 65e9).unwrap();
        assert_eq!(stats.system_dim, 688);
        let f_geo = eng.filament_geometry_f32();
        let p_geo = eng.panel_geometry_f32();
        assert_eq!(f_geo.len(), stats.n_filaments * 13);
        assert_eq!(p_geo.len(), stats.n_panels * 12);
        assert!(f_geo.iter().all(|x| x.is_finite()));
        assert!(p_geo.iter().all(|x| x.is_finite()));

        let out = eng
            .run_sweep_with_cb(
                &SweepRequest {
                    f_start_hz: 0.1e9,
                    f_stop_hz: 65.0e9,
                    points: 13,
                    log_spaced: true,
                    z0_ohm: 50.0,
                    format: TouchstoneFormat::Ri,
                },
                |_, _, _| {},
            )
            .unwrap();

        assert!((out.summary.r_dc_ohm.unwrap() - 1.8540).abs() < 0.005, "unexpected r_dc={:?}", out.summary.r_dc_ohm);
        let srf = out.summary.srf_ghz.unwrap();
        assert!(srf > 31.0 && srf < 34.0, "unexpected srf={srf}");
        assert!(out.summary.max_reciprocity_err < 1e-10);
        assert!(out.summary.min_passivity_margin >= -1e-9);
    }

    #[test]
    fn test_wasm_engine_invalid_inputs_return_errors() {
        let mut eng = CluckEngine::new();
        assert!(eng.load_greens_lut(b"NOPE").is_err());
        assert!(eng.set_homogeneous(-1.0).is_err());
        assert!(eng.load_benchmark("missing", 300.0, "interactive", 10e9).is_err());
        assert!(eng.load_benchmark("bar", 300.0, "bogus", 10e9).is_err());
        assert!(eng.export_csv().is_err());
        assert!(eng
            .run_sweep_with_cb(
                &SweepRequest {
                    f_start_hz: 1e9,
                    f_stop_hz: 10e9,
                    points: 2,
                    log_spaced: true,
                    z0_ohm: 50.0,
                    format: TouchstoneFormat::Ri,
                },
                |_, _, _| {},
            )
            .is_err());
    }
}
