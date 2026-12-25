pub mod geometry;
pub mod ibm_float;
pub mod parser;
pub mod preprocess;
pub mod writer;

pub use geometry::{
    point_in_or_on_polygon, polygon_overlaps_bbox, polygons_touch_or_overlap, segments_intersect,
    Affine2D, BBoxPm, PointPm, PolygonPm, PM_PER_UM,
};
pub use ibm_float::{decode_ibm_f64, encode_ibm_f64};
pub use parser::{flatten_library, parse_gds, FlattenedCell, GdsCell, GdsElement, GdsLibrary};
pub use preprocess::{
    preprocess_layout, ConductorShape, EmPort, LayoutStats, MergedViaPillar, PortKind,
    PreprocessOptions, ProcessedLayout,
};
pub use writer::GdsWriter;

use stackup_ihp::Stackup;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum GdsError {
    #[error("truncated GDS-II record at byte offset {0}")]
    TruncatedRecord(usize),
    #[error("invalid GDS-II record: {0}")]
    InvalidRecord(String),
    #[error("GDS-II library contains no cells")]
    EmptyLibrary,
    #[error("referenced cell '{0}' not found in GDS-II library")]
    MissingCell(String),
    #[error("hierarchy cycle detected: {0}")]
    HierarchyCycle(String),
}

/// Convenience pipeline: binary `.gds` bytes -> flattened, SG13G2-preprocessed `ProcessedLayout`.
pub fn load_and_preprocess(
    gds_bytes: &[u8],
    top_cell: Option<&str>,
    stackup: &Stackup,
    opts: &PreprocessOptions,
) -> Result<ProcessedLayout, GdsError> {
    let lib = parse_gds(gds_bytes)?;
    let flat = flatten_library(&lib, top_cell)?;
    Ok(preprocess_layout(&flat, stackup, opts))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ibm_float64_codec_exact_and_roundtrip() {
        assert_eq!(decode_ibm_f64(0x0000_0000_0000_0000u64.to_be_bytes()), 0.0);
        assert_eq!(decode_ibm_f64(0x4110_0000_0000_0000u64.to_be_bytes()), 1.0);
        assert_eq!(decode_ibm_f64(0xC110_0000_0000_0000u64.to_be_bytes()), -1.0);
        assert_eq!(encode_ibm_f64(1.0), 0x4110_0000_0000_0000u64.to_be_bytes());
        assert_eq!(encode_ibm_f64(0.0), [0u8; 8]);

        for &v in &[1e-9, 1e-3, 0.5, 45.0, 90.0, 135.0, -270.0, 1234.56789] {
            let rt = decode_ibm_f64(encode_ibm_f64(v));
            let rel_err = (rt - v).abs() / v.abs();
            assert!(rel_err < 1e-15, "v={v}, rt={rt}, rel_err={rel_err}");
        }
    }

    #[test]
    fn test_path_45deg_octagonal_area_exact() {
        // 1 nm DBU -> 1000 DBU = 1 um
        let mut w = GdsWriter::new("OCT_TEST", 1e-3, 1e-9);
        w.begin_cell("TOP");
        // (0,0) -> (100 um, 0) -> (150 um, 50 um), width 10 um, flush end
        w.add_path(
            134,
            0,
            0,
            10_000,
            &[(0, 0), (100_000, 0), (150_000, 50_000)],
        );
        w.end_cell();
        let bytes = w.finish();

        let lib = parse_gds(&bytes).unwrap();
        let flat = flatten_library(&lib, None).unwrap();
        assert_eq!(flat.polygons.len(), 1);
        let poly = &flat.polygons[0].polygon;
        assert!(poly.signed_area_um2() > 0.0, "polygon must be CCW");

        let expected = 10.0 * (100.0 + 50.0 * std::f64::consts::SQRT_2);
        assert!(
            (poly.area_um2() - expected).abs() < 1e-4,
            "got {:.6}, expected {:.6}",
            poly.area_um2(),
            expected
        );
    }

    #[test]
    fn test_aref_hierarchy_rotation_and_mirror() {
        let mut w = GdsWriter::new("HIER_TEST", 1e-3, 1e-9);
        w.begin_cell("UNIT");
        // 1 um x 2 um rectangle in first quadrant
        w.add_rect(134, 0, 0, 0, 1_000, 2_000);
        w.end_cell();

        w.begin_cell("TOP");
        // Rotate 90 deg CCW -> [-2 um, 0] x [0, 1 um], shift origin to (10 um, 0),
        // 3 columns spaced +5 um along +Y, 2 rows spaced -4 um along -X
        w.add_aref(
            "UNIT",
            false,
            1.0,
            90.0,
            3,
            2,
            [(10_000, 0), (10_000, 15_000), (2_000, 0)],
        );
        // Mirror across X axis (y -> -y) and shift to (30 um, 0)
        w.add_sref("UNIT", true, 1.0, 0.0, 30_000, 0);
        w.end_cell();
        let bytes = w.finish();

        let lib = parse_gds(&bytes).unwrap();
        let flat = flatten_library(&lib, None).unwrap();
        assert_eq!(flat.polygons.len(), 7); // 3*2 AREF + 1 SREF

        // Check mirrored SREF lands at [30, 31] x [-2, 0] um
        let mirrored = flat.polygons.last().unwrap().polygon.bbox();
        assert!((mirrored.center_um()[0] - 30.5).abs() < 1e-6);
        assert!((mirrored.center_um()[1] - (-1.0)).abs() < 1e-6);

        // Check extreme AREF instance (col=2, row=1): center (-1+10-4, 0.5+10) = (5.0, 10.5)
        let last_aref = flat.polygons[5].polygon.bbox();
        assert!((last_aref.center_um()[0] - 5.0).abs() < 1e-6);
        assert!((last_aref.center_um()[1] - 10.5).abs() < 1e-6);
    }

    #[test]
    fn test_via_array_merging_conserves_dc_resistance() {
        // 4x4 SG13G2 TopVia2 array: 0.9 um x 0.9 um, 1.06 um spacing (1.96 um pitch)
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("VIA_TEST", 1e-3, 1e-9);
        w.begin_cell("TOP");
        // Bottom TopMetal1 & Top TopMetal2 landing plates covering [-5, 5] um
        w.add_rect(126, 0, -5_000, -5_000, 5_000, 5_000);
        w.add_rect(134, 0, -5_000, -5_000, 5_000, 5_000);

        let pitch = 1_960i32;
        let size = 900i32;
        let origin = -3_390i32; // centers 6.78 um array at (0, 0)
        for ix in 0..4 {
            for iy in 0..4 {
                let x0 = origin + ix * pitch;
                let y0 = origin + iy * pitch;
                w.add_rect(133, 0, x0, y0, x0 + size, y0 + size);
            }
        }
        w.end_cell();
        let bytes = w.finish();

        let layout = load_and_preprocess(&bytes, None, &stackup, &PreprocessOptions::default())
            .expect("should parse and preprocess");

        assert_eq!(layout.stats.raw_vias, 16);
        assert_eq!(layout.merged_vias.len(), 1);
        let v = &layout.merged_vias[0];
        assert_eq!(v.via_count, 16);
        assert!(v.connected_bottom && v.connected_top);
        assert!((v.individual_area_um2 - 12.96).abs() < 1e-9);
        assert!((v.bbox_area_um2 - 45.9684).abs() < 1e-6);

        let h_m = (v.z_max_um - v.z_min_um) * 1e-6;
        let r_actual = h_m / (v.sigma_base_s_per_m * 16.0 * (0.9e-6 * 0.9e-6));
        let r_merged = v.dc_resistance_ohm();
        let rel_err = (r_merged - r_actual).abs() / r_actual;
        assert!(rel_err < 1e-12, "r_actual={r_actual}, r_merged={r_merged}");
    }

    #[test]
    fn test_fill_dedup_and_floating_island_stripping() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("CLEAN_TEST", 1e-3, 1e-9);
        w.begin_cell("TOP");
        // Connected TM2 bar + identical duplicate + dummy fill (22/23) + floating island
        w.add_rect(134, 0, 0, 0, 40_000, 10_000);
        w.add_rect(134, 0, 0, 0, 40_000, 10_000); // exact duplicate
        w.add_rect(134, 0, 10_000, 2_000, 20_000, 8_000); // strictly contained redundant rect
        w.add_rect(134, 22, 60_000, 0, 65_000, 5_000); // dummy filler
        w.add_rect(134, 23, 70_000, 0, 75_000, 5_000); // nofill keepout
        w.add_rect(134, 0, 100_000, 100_000, 105_000, 105_000); // floating metal
        w.add_rect(201, 0, 0, 0, 2_000, 10_000); // Port 1
        w.end_cell();
        let bytes = w.finish();

        // Default: keep floating, emit warning
        let kept = load_and_preprocess(&bytes, None, &stackup, &PreprocessOptions::default())
            .unwrap();
        assert_eq!(kept.stats.stripped_fill_shapes, 2);
        assert_eq!(kept.stats.stripped_duplicate_shapes, 1);
        assert_eq!(kept.stats.stripped_redundant_rects, 1);
        assert_eq!(kept.conductors.len(), 2);
        assert!(kept.warnings.iter().any(|s| s.contains("floating")));

        // Strip floating enabled
        let opts = PreprocessOptions {
            strip_floating_metal: true,
            ..Default::default()
        };
        let stripped = load_and_preprocess(&bytes, None, &stackup, &opts).unwrap();
        assert_eq!(stripped.stats.stripped_floating_shapes, 1);
        assert_eq!(stripped.conductors.len(), 1);
        assert_eq!(stripped.ports.len(), 1);
        if let PortKind::InPlaneEdge {
            attached_conductors,
            ..
        } = &stripped.ports[0].kind
        {
            assert_eq!(attached_conductors, &vec![0usize]);
        } else {
            panic!("expected InPlaneEdge port");
        }
    }

    #[test]
    fn test_sg13g2_octagonal_inductor_gds_roundtrip() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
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
        // 1-turn octagonal TopMetal2 coil (width 10 um)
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
        // Landing pads on TM2 (10x10 um centered at +/-20, -100 um)
        w.add_rect(134, 0, -25_000, -105_000, -15_000, -95_000);
        w.add_rect(134, 0, 15_000, -105_000, 25_000, -95_000);
        // TopMetal1 feed stubs dropping down from landing pads to ports
        w.add_rect(126, 0, -25_000, -135_000, -15_000, -95_000);
        w.add_rect(126, 0, 15_000, -135_000, 25_000, -95_000);
        // Two 4x4 TopVia2 arrays placed via SREF
        w.add_sref("VIA4X4", false, 1.0, 0.0, -20_000, -100_000);
        w.add_sref("VIA4X4", false, 1.0, 0.0, 20_000, -100_000);
        // Dummy fill to strip
        w.add_rect(134, 22, 0, 0, 4_000, 4_000);
        // Ports on TM1 feed stubs
        w.add_rect(201, 0, -25_000, -135_000, -15_000, -130_000);
        w.add_rect(202, 0, 15_000, -135_000, 25_000, -130_000);
        w.end_cell();
        let bytes = w.finish();

        let layout = load_and_preprocess(&bytes, None, &stackup, &PreprocessOptions::default())
            .expect("full SG13G2 inductor should parse cleanly");

        assert_eq!(layout.cell_name, "IND_1T");
        assert_eq!(layout.stats.stripped_fill_shapes, 1);
        assert_eq!(layout.stats.raw_vias, 32);
        assert_eq!(layout.merged_vias.len(), 2);
        assert!(layout
            .merged_vias
            .iter()
            .all(|v| v.via_count == 16 && v.connected_bottom && v.connected_top));
        assert_eq!(layout.ports.len(), 2);
        assert_eq!(layout.ports[0].number, 1);
        assert_eq!(layout.ports[1].number, 2);
        assert!(
            layout.warnings.is_empty(),
            "unexpected warnings: {:?}",
            layout.warnings
        );
    }

    #[test]
    fn test_hierarchy_cycle_returns_error() {
        let mut w = GdsWriter::new("CYCLE", 1e-3, 1e-9);
        w.begin_cell("A");
        w.add_sref("B", false, 1.0, 0.0, 0, 0);
        w.end_cell();
        w.begin_cell("B");
        w.add_sref("A", false, 1.0, 0.0, 0, 0);
        w.end_cell();
        let bytes = w.finish();

        let lib = parse_gds(&bytes).unwrap();
        let err = flatten_library(&lib, Some("A")).unwrap_err();
        assert!(matches!(err, GdsError::HierarchyCycle(_)));
    }
}
