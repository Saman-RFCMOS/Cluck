pub mod builder;
pub mod decompose;
pub mod skin;
pub mod types;

pub use builder::MeshBuilder;
pub use decompose::{extract_uniform_ribbon, polygon_to_horizontal_slabs, RectUm, RibbonCenterline};
pub use skin::{filament_slices_2d, partition_cross_section_1d, skin_depth_um};
pub use types::{
    ChargePanel, Filament, MeshOptions, MeshPort, MeshQuality, MeshStats, PanelFace, PeecMesh,
    PeecNode,
};

use gds_io::ProcessedLayout;

/// Build a dual-grid 2.5D PEEC mesh (inductive filaments + capacitive charge panels)
/// from a preprocessed IHP SG13G2 layout.
pub fn mesh_layout(layout: &ProcessedLayout, opts: &MeshOptions) -> PeecMesh {
    MeshBuilder::new(opts).build(layout)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gds_io::{load_and_preprocess, GdsWriter, PreprocessOptions};
    use stackup_ihp::{Stackup, REF_TEMP_C};
    use std::collections::BTreeMap;

    #[test]
    fn test_logarithmic_skin_partition_conservation() {
        let s = Stackup::ihp_sg13g2(300.0).unwrap();
        let tm2 = s.layer_by_name("TopMetal2").unwrap();
        let m1 = s.layer_by_name("Metal1").unwrap();

        let sigma_tm2 = tm2.conductivity_at_temp(REF_TEMP_C).unwrap();
        let delta_tm2_10g = skin_depth_um(sigma_tm2, 10e9);

        // TM2 width 10 um, 5 slices at 10 GHz
        let ws = partition_cross_section_1d(10.0, delta_tm2_10g, 5);
        assert_eq!(ws.len(), 5);
        let w_sum: f64 = ws.iter().map(|&(_, w)| w).sum();
        assert!((w_sum - 10.0).abs() < 1e-12);
        // Outermost slices must be <= 0.5 * delta and symmetric
        assert!(ws[0].1 <= 0.5 * delta_tm2_10g + 1e-12);
        assert!((ws[0].1 - ws[4].1).abs() < 1e-12);
        assert!((ws[0].0 + ws[4].0).abs() < 1e-12);

        // Metal1 thickness 0.42 um << delta at 10 GHz -> remains 1 slice
        let sigma_m1 = m1.conductivity_at_temp(REF_TEMP_C).unwrap();
        let delta_m1_10g = skin_depth_um(sigma_m1, 10e9);
        let ts_m1 = partition_cross_section_1d(0.42, delta_m1_10g, 3);
        assert_eq!(ts_m1.len(), 1);
    }

    #[test]
    fn test_straight_bar_area_volume_and_dc_resistance_exact() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("BAR", 1e-3, 1e-9);
        w.begin_cell("TOP");
        // 200 um x 10 um TopMetal2 bar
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
            max_cell_len_um: 25.0,
            ..Default::default()
        };
        let mesh = mesh_layout(&layout, &opts);

        // Exact volume = 200 * 10 * 3 = 6000 um^3
        assert!((mesh.stats.total_conductor_volume_um3 - 6000.0).abs() < 1e-9);

        // Exact panel area = top + bottom + 2 sidewalls = 2*(200*10) + 2*(200*3) = 5200 um^2
        assert!((mesh.stats.total_panel_area_um2 - 5200.0).abs() < 1e-9);

        // Series-parallel DC resistance must equal R_sheet * (L / W) = 0.011 * 20 = 0.22 Ohm
        let mut seg_g: BTreeMap<usize, f64> = BTreeMap::new();
        for f in &mesh.filaments {
            *seg_g.entry(f.segment_group).or_insert(0.0) += 1.0 / f.dc_resistance_ohm();
        }
        let r_total: f64 = seg_g.values().map(|&g| 1.0 / g).sum();
        assert!((r_total - 0.22).abs() < 1e-6, "got r_total={r_total}");

        // Incidence matrix KCL sanity: every branch has +1 and -1
        let trips = mesh.incidence_triplets();
        assert_eq!(trips.len(), mesh.filaments.len() * 2);
        let col_sum: f64 = trips.iter().map(|&(_, _, v)| v).sum();
        assert!(col_sum.abs() < 1e-12);
        assert_eq!(mesh.stats.n_connected_components, 1);

        // Conformal TM2 sidewalls tagged
        assert!(mesh.panels.iter().any(|p| p.is_tm2_sidewall));
    }

    #[test]
    fn test_wide_plate_2d_mesh_connectivity_and_no_interior_sidewalls() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("PLATE", 1e-3, 1e-9);
        w.begin_cell("TOP");
        // 100 x 100 um Metal1 plate (thickness 0.42 um)
        w.add_rect(8, 0, 0, 0, 100_000, 100_000);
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

        assert_eq!(mesh.stats.n_nodes, 16); // 4x4 grid
        assert_eq!(mesh.stats.n_filaments, 24); // 3*4 x-edges + 4*3 y-edges
        assert_eq!(mesh.stats.n_connected_components, 1);
        // Exact exterior surface area = 2*(100*100) + 4*(100*0.42) = 20168 um^2
        assert!((mesh.stats.total_panel_area_um2 - 20_168.0).abs() < 1e-9);
        assert!(!mesh.panels.iter().any(|p| p.is_tm2_sidewall));
    }

    #[test]
    fn test_sg13g2_via_pillar_resistance_conserved() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("VIA_MESH", 1e-3, 1e-9);
        w.begin_cell("TOP");
        w.add_rect(126, 0, -5_000, -5_000, 5_000, 5_000); // TM1
        w.add_rect(134, 0, -5_000, -5_000, 5_000, 5_000); // TM2
        for ix in 0..4 {
            for iy in 0..4 {
                let x0 = -3_390 + ix * 1_960;
                let y0 = -3_390 + iy * 1_960;
                w.add_rect(133, 0, x0, y0, x0 + 900, y0 + 900);
            }
        }
        w.end_cell();
        let layout =
            load_and_preprocess(&w.finish(), None, &stackup, &PreprocessOptions::default())
                .unwrap();
        let mesh = mesh_layout(&layout, &MeshOptions::default());

        assert_eq!(mesh.stats.n_connected_components, 1);
        assert_eq!(mesh.stats.n_via_filaments, 1);
        let vf = mesh.filaments.iter().find(|f| f.is_via).unwrap();
        assert!((vf.tangent[2] - 1.0).abs() < 1e-12);

        let expected_r = layout.merged_vias[0].dc_resistance_ohm();
        assert!((vf.dc_resistance_ohm() - expected_r).abs() / expected_r < 1e-12);
    }

    #[test]
    fn test_octagonal_1t_inductor_end_to_end_mesh() {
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
        let mesh = mesh_layout(&layout, &MeshOptions::default());

        assert_eq!(mesh.stats.n_connected_components, 1);
        assert_eq!(mesh.stats.n_via_filaments, 2);
        assert_eq!(mesh.ports.len(), 2);
        assert_eq!(mesh.ports[0].pos_nodes.len(), 1);
        assert_eq!(mesh.ports[1].pos_nodes.len(), 1);
        assert!(mesh.nodes_connected(&[mesh.ports[0].pos_nodes[0], mesh.ports[1].pos_nodes[0]]));
        assert!(mesh.filaments.iter().all(|f| f.node_from != f.node_to && f.length_um > 0.0));
        assert!(mesh.panels.iter().any(|p| p.is_tm2_sidewall));
        assert!(mesh.warnings.is_empty(), "warnings: {:?}", mesh.warnings);
    }

    #[test]
    fn test_general_concave_l_shape_polygon_mesh() {
        let stackup = Stackup::ihp_sg13g2(300.0).unwrap();
        let mut w = GdsWriter::new("LSHAPE", 1e-3, 1e-9);
        w.begin_cell("TOP");
        // Concave L-shape on TopMetal2: [0,40]x[0,10] union [0,10]x[10,40] -> area = 700 um^2
        w.add_boundary(
            134,
            0,
            &[
                (0, 0),
                (40_000, 0),
                (40_000, 10_000),
                (10_000, 10_000),
                (10_000, 40_000),
                (0, 40_000),
            ],
        );
        w.end_cell();
        let layout =
            load_and_preprocess(&w.finish(), None, &stackup, &PreprocessOptions::default())
                .unwrap();
        let mesh = mesh_layout(&layout, &MeshOptions::default());

        assert_eq!(mesh.stats.n_connected_components, 1);
        let top_area: f64 = mesh
            .panels
            .iter()
            .filter(|p| p.face == PanelFace::Top)
            .map(|p| p.area_um2())
            .sum();
        assert!((top_area - 700.0).abs() < 1e-6, "got top_area={top_area}");
    }
}
