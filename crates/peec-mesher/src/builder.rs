use crate::decompose::{extract_uniform_ribbon, polygon_to_horizontal_slabs, RectUm};
use crate::skin::filament_slices_2d;
use crate::types::{
    ChargePanel, Filament, MeshOptions, MeshPort, MeshStats, PanelFace, PeecMesh, PeecNode,
};
use gds_io::{
    point_in_or_on_polygon, polygons_touch_or_overlap, ConductorShape, MergedViaPillar, PointPm,
    PortKind, ProcessedLayout, PM_PER_UM,
};

pub struct MeshBuilder<'a> {
    opts: &'a MeshOptions,
    nodes: Vec<PeecNode>,
    filaments: Vec<Filament>,
    panels: Vec<ChargePanel>,
    warnings: Vec<String>,
    next_segment_group: usize,
}

impl<'a> MeshBuilder<'a> {
    pub fn new(opts: &'a MeshOptions) -> Self {
        Self {
            opts,
            nodes: Vec::new(),
            filaments: Vec::new(),
            panels: Vec::new(),
            warnings: Vec::new(),
            next_segment_group: 0,
        }
    }

    pub fn build(mut self, layout: &ProcessedLayout) -> PeecMesh {
        let max_cell_um = self.opts.effective_max_cell_um();

        // 1. Mesh every planar conductor shape
        for cond in &layout.conductors {
            let cell_um = if cond.is_pec {
                max_cell_um * 2.0
            } else {
                max_cell_um
            };

            if cond.polygon.is_axis_aligned_rect() {
                let rect = RectUm::from_bbox(cond.bbox);
                self.mesh_rect(cond, rect, cell_um);
            } else if let Some(ribbon) = extract_uniform_ribbon(&cond.polygon) {
                self.mesh_ribbon(cond, &ribbon.points_um, ribbon.width_um, cell_um);
            } else {
                let slabs = polygon_to_horizontal_slabs(&cond.polygon);
                self.warnings.push(format!(
                    "conductor {} ({}) meshed via horizontal slab decomposition ({} slab(s))",
                    cond.id,
                    cond.layer_name,
                    slabs.len()
                ));
                self.mesh_slab_set(cond, &slabs, cell_um);
            }
        }

        // 2. Snap/merge touching same-layer nodes across distinct conductor shapes
        self.snap_same_layer_nodes();

        // 3. Stitch overlapping same-layer conductor shapes (e.g. coil end -> landing pad)
        self.stitch_overlapping_conductors(layout);

        // 4. Insert vertical merged via pillars conserving exact DC resistance
        for via in &layout.merged_vias {
            self.add_via_pillar(via, layout);
        }

        // 5. Remove degenerate self-loop filaments if node snapping collapsed one
        self.compact_filaments();

        // 6. Map EM ports onto terminal node lists
        let ports = self.map_ports(layout);

        // 7. Compute diagnostic stats
        let mut mesh = PeecMesh {
            nodes: self.nodes,
            filaments: self.filaments,
            panels: self.panels,
            ports,
            stats: MeshStats::default(),
            warnings: self.warnings,
        };
        let comps = mesh.connected_components();
        let max_len = mesh
            .filaments
            .iter()
            .map(|f| f.length_um)
            .fold(0.0_f64, f64::max);
        let min_len = mesh
            .filaments
            .iter()
            .map(|f| f.length_um)
            .fold(f64::INFINITY, f64::min);
        let total_panel_area: f64 = mesh.panels.iter().map(|p| p.area_um2()).sum();
        let total_volume: f64 = mesh.filaments.iter().map(|f| f.volume_um3()).sum();
        let n_via_fil = mesh.filaments.iter().filter(|f| f.is_via).count();
        let n_stitch_fil = mesh.filaments.iter().filter(|f| f.is_stitch).count();

        mesh.stats = MeshStats {
            n_nodes: mesh.nodes.len(),
            n_filaments: mesh.filaments.len(),
            n_panels: mesh.panels.len(),
            n_via_filaments: n_via_fil,
            n_stitch_filaments: n_stitch_fil,
            n_connected_components: comps.len(),
            max_filament_len_um: max_len,
            min_filament_len_um: if min_len.is_finite() { min_len } else { 0.0 },
            total_panel_area_um2: total_panel_area,
            total_conductor_volume_um3: total_volume,
        };

        mesh
    }

    fn alloc_node(&mut self, cond: &ConductorShape, x_um: f64, y_um: f64) -> usize {
        let z_mid = 0.5 * (cond.z_min_um + cond.z_max_um);
        let id = self.nodes.len();
        self.nodes.push(PeecNode {
            id,
            pos_um: [x_um, y_um, z_mid],
            layer_name: cond.layer_name.clone(),
            gds_layer: cond.gds_layer,
            z_min_um: cond.z_min_um,
            z_max_um: cond.z_max_um,
            is_pec: cond.is_pec,
            conductor_ids: vec![cond.id],
        });
        id
    }

    #[allow(clippy::too_many_arguments)]
    fn alloc_segment_filaments(
        &mut self,
        node_from: usize,
        node_to: usize,
        p0: [f64; 3],
        p1: [f64; 3],
        width_dir: [f64; 3],
        thick_dir: [f64; 3],
        width_um: f64,
        thick_um: f64,
        sigma_s_per_m: f64,
        layer_name: &str,
        is_via: bool,
        is_pec: bool,
        is_stitch: bool,
    ) {
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        let dz = p1[2] - p0[2];
        let len_um = (dx * dx + dy * dy + dz * dz).sqrt();
        if len_um <= 1e-9 || width_um <= 0.0 || thick_um <= 0.0 {
            return;
        }
        let tangent = [dx / len_um, dy / len_um, dz / len_um];
        let mid = [
            0.5 * (p0[0] + p1[0]),
            0.5 * (p0[1] + p1[1]),
            0.5 * (p0[2] + p1[2]),
        ];

        let group = self.next_segment_group;
        self.next_segment_group += 1;

        let (w_slices, t_slices) = if is_via || is_stitch {
            (vec![(0.0, width_um)], vec![(0.0, thick_um)])
        } else {
            filament_slices_2d(width_um, thick_um, sigma_s_per_m, is_pec, self.opts)
        };

        for &(wo, wv) in &w_slices {
            for &(to, tv) in &t_slices {
                let center_um = [
                    mid[0] + wo * width_dir[0] + to * thick_dir[0],
                    mid[1] + wo * width_dir[1] + to * thick_dir[1],
                    mid[2] + wo * width_dir[2] + to * thick_dir[2],
                ];
                let id = self.filaments.len();
                self.filaments.push(Filament {
                    id,
                    node_from,
                    node_to,
                    center_um,
                    tangent,
                    width_dir,
                    thick_dir,
                    length_um: len_um,
                    width_um: wv,
                    thick_um: tv,
                    sigma_s_per_m,
                    layer_name: layer_name.to_string(),
                    is_via,
                    is_pec,
                    is_stitch,
                    segment_group: group,
                });
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn push_panel(
        &mut self,
        node_id: usize,
        center_um: [f64; 3],
        u_dir: [f64; 3],
        v_dir: [f64; 3],
        normal: [f64; 3],
        length_u_um: f64,
        length_v_um: f64,
        layer_name: &str,
        face: PanelFace,
    ) {
        if length_u_um <= 1e-9 || length_v_um <= 1e-9 {
            return;
        }
        let is_tm2_sidewall = face == PanelFace::Sidewall && layer_name == "TopMetal2";
        let id = self.panels.len();
        self.panels.push(ChargePanel {
            id,
            node_id,
            center_um,
            u_dir,
            v_dir,
            normal,
            length_u_um,
            length_v_um,
            layer_name: layer_name.to_string(),
            face,
            is_tm2_sidewall,
        });
    }

    /// Emit half-segment top, bottom, and optional left/right sidewall panels for one node.
    #[allow(clippy::too_many_arguments)]
    fn emit_half_segment_panels(
        &mut self,
        node_id: usize,
        half_center_xy: [f64; 2],
        tangent: [f64; 3],
        width_dir: [f64; 3],
        half_len_um: f64,
        width_um: f64,
        z_min_um: f64,
        z_max_um: f64,
        layer_name: &str,
        emit_left: bool,
        emit_right: bool,
    ) {
        let thick_um = (z_max_um - z_min_um).max(0.0);
        let z_mid = 0.5 * (z_min_um + z_max_um);

        // Top face (+z)
        self.push_panel(
            node_id,
            [half_center_xy[0], half_center_xy[1], z_max_um],
            tangent,
            width_dir,
            [0.0, 0.0, 1.0],
            half_len_um,
            width_um,
            layer_name,
            PanelFace::Top,
        );
        // Bottom face (-z)
        self.push_panel(
            node_id,
            [half_center_xy[0], half_center_xy[1], z_min_um],
            tangent,
            width_dir,
            [0.0, 0.0, -1.0],
            half_len_um,
            width_um,
            layer_name,
            PanelFace::Bottom,
        );

        if thick_um > 0.0 {
            let hw = 0.5 * width_um;
            if emit_left {
                self.push_panel(
                    node_id,
                    [
                        half_center_xy[0] - hw * width_dir[0],
                        half_center_xy[1] - hw * width_dir[1],
                        z_mid,
                    ],
                    tangent,
                    [0.0, 0.0, 1.0],
                    [-width_dir[0], -width_dir[1], 0.0],
                    half_len_um,
                    thick_um,
                    layer_name,
                    PanelFace::Sidewall,
                );
            }
            if emit_right {
                self.push_panel(
                    node_id,
                    [
                        half_center_xy[0] + hw * width_dir[0],
                        half_center_xy[1] + hw * width_dir[1],
                        z_mid,
                    ],
                    tangent,
                    [0.0, 0.0, 1.0],
                    [width_dir[0], width_dir[1], 0.0],
                    half_len_um,
                    thick_um,
                    layer_name,
                    PanelFace::Sidewall,
                );
            }
        }
    }

    fn mesh_rect(&mut self, cond: &ConductorShape, rect: RectUm, max_cell_um: f64) {
        let w = rect.width();
        let h = rect.height();
        let thick = (cond.z_max_um - cond.z_min_um).max(0.0);

        // Wide plate -> 2D orthogonal grid (no interior sidewalls)
        if w.min(h) > self.opts.plate_min_width_um {
            self.mesh_rect_2d_plate(cond, rect, max_cell_um);
            return;
        }

        // Trace bar -> 1D segmented along major axis
        let horizontal = w >= h;
        let (len, trace_w) = if horizontal { (w, h) } else { (h, w) };
        let n_seg = (len / max_cell_um).ceil().max(1.0) as usize;
        let seg_len = len / n_seg as f64;
        let z_mid = 0.5 * (cond.z_min_um + cond.z_max_um);

        let (tx, ty, wx, wy) = if horizontal {
            (1.0, 0.0, 0.0, 1.0)
        } else {
            (0.0, 1.0, -1.0, 0.0)
        };
        let tangent = [tx, ty, 0.0];
        let width_dir = [wx, wy, 0.0];
        let thick_dir = [0.0, 0.0, 1.0];

        let mut nodes = Vec::with_capacity(n_seg + 1);
        for i in 0..=n_seg {
            let s = i as f64 * seg_len;
            let (x, y) = if horizontal {
                (rect.x0 + s, 0.5 * (rect.y0 + rect.y1))
            } else {
                (0.5 * (rect.x0 + rect.x1), rect.y0 + s)
            };
            nodes.push(self.alloc_node(cond, x, y));
        }

        for i in 0..n_seg {
            let u = nodes[i];
            let v = nodes[i + 1];
            let pu = self.nodes[u].pos_um;
            let pv = self.nodes[v].pos_um;
            self.alloc_segment_filaments(
                u,
                v,
                pu,
                pv,
                width_dir,
                thick_dir,
                trace_w,
                thick,
                cond.sigma_s_per_m,
                &cond.layer_name,
                false,
                cond.is_pec,
                false,
            );

            // Staggered half-segment dual charge panels
            let q1 = [
                pu[0] + 0.25 * (pv[0] - pu[0]),
                pu[1] + 0.25 * (pv[1] - pu[1]),
            ];
            let q3 = [
                pu[0] + 0.75 * (pv[0] - pu[0]),
                pu[1] + 0.75 * (pv[1] - pu[1]),
            ];
            self.emit_half_segment_panels(
                u,
                q1,
                tangent,
                width_dir,
                0.5 * seg_len,
                trace_w,
                cond.z_min_um,
                cond.z_max_um,
                &cond.layer_name,
                true,
                true,
            );
            self.emit_half_segment_panels(
                v,
                q3,
                tangent,
                width_dir,
                0.5 * seg_len,
                trace_w,
                cond.z_min_um,
                cond.z_max_um,
                &cond.layer_name,
                true,
                true,
            );
        }
        let _ = z_mid;
    }

    fn mesh_rect_2d_plate(&mut self, cond: &ConductorShape, rect: RectUm, max_cell_um: f64) {
        let nx = (rect.width() / max_cell_um).ceil().max(2.0) as usize;
        let ny = (rect.height() / max_cell_um).ceil().max(2.0) as usize;
        let dx = rect.width() / nx as f64;
        let dy = rect.height() / ny as f64;
        let thick = (cond.z_max_um - cond.z_min_um).max(0.0);
        let z_mid = 0.5 * (cond.z_min_um + cond.z_max_um);

        // Node grid at cell centers (nx * ny nodes -> exact area partition, exterior sidewalls only)
        let mut grid = vec![vec![0usize; ny]; nx];
        for (ix, col) in grid.iter_mut().enumerate() {
            let cx = rect.x0 + (ix as f64 + 0.5) * dx;
            for (iy, slot) in col.iter_mut().enumerate() {
                let cy = rect.y0 + (iy as f64 + 0.5) * dy;
                let nid = self.alloc_node(cond, cx, cy);
                *slot = nid;

                // Top & bottom surface panels (exact total area = 2 * W * H)
                self.push_panel(
                    nid,
                    [cx, cy, cond.z_max_um],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    dx,
                    dy,
                    &cond.layer_name,
                    PanelFace::Top,
                );
                self.push_panel(
                    nid,
                    [cx, cy, cond.z_min_um],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    dx,
                    dy,
                    &cond.layer_name,
                    PanelFace::Bottom,
                );

                // Exterior sidewalls only (no spurious internal sidewalls inside 2D sheet)
                if thick > 0.0 {
                    if ix == 0 {
                        self.push_panel(
                            nid,
                            [rect.x0, cy, z_mid],
                            [0.0, 1.0, 0.0],
                            [0.0, 0.0, 1.0],
                            [-1.0, 0.0, 0.0],
                            dy,
                            thick,
                            &cond.layer_name,
                            PanelFace::Sidewall,
                        );
                    }
                    if ix == nx - 1 {
                        self.push_panel(
                            nid,
                            [rect.x1, cy, z_mid],
                            [0.0, 1.0, 0.0],
                            [0.0, 0.0, 1.0],
                            [1.0, 0.0, 0.0],
                            dy,
                            thick,
                            &cond.layer_name,
                            PanelFace::Sidewall,
                        );
                    }
                    if iy == 0 {
                        self.push_panel(
                            nid,
                            [cx, rect.y0, z_mid],
                            [1.0, 0.0, 0.0],
                            [0.0, 0.0, 1.0],
                            [0.0, -1.0, 0.0],
                            dx,
                            thick,
                            &cond.layer_name,
                            PanelFace::Sidewall,
                        );
                    }
                    if iy == ny - 1 {
                        self.push_panel(
                            nid,
                            [cx, rect.y1, z_mid],
                            [1.0, 0.0, 0.0],
                            [0.0, 0.0, 1.0],
                            [0.0, 1.0, 0.0],
                            dx,
                            thick,
                            &cond.layer_name,
                            PanelFace::Sidewall,
                        );
                    }
                }
            }
        }

        // Orthogonal x- and y-directed filaments between adjacent cell centers
        for ix in 0..nx {
            for iy in 0..ny {
                let u = grid[ix][iy];
                let pu = self.nodes[u].pos_um;
                if ix + 1 < nx {
                    let v = grid[ix + 1][iy];
                    let pv = self.nodes[v].pos_um;
                    self.alloc_segment_filaments(
                        u,
                        v,
                        pu,
                        pv,
                        [0.0, 1.0, 0.0],
                        [0.0, 0.0, 1.0],
                        dy,
                        thick,
                        cond.sigma_s_per_m,
                        &cond.layer_name,
                        false,
                        cond.is_pec,
                        false,
                    );
                }
                if iy + 1 < ny {
                    let v = grid[ix][iy + 1];
                    let pv = self.nodes[v].pos_um;
                    self.alloc_segment_filaments(
                        u,
                        v,
                        pu,
                        pv,
                        [-1.0, 0.0, 0.0],
                        [0.0, 0.0, 1.0],
                        dx,
                        thick,
                        cond.sigma_s_per_m,
                        &cond.layer_name,
                        false,
                        cond.is_pec,
                        false,
                    );
                }
            }
        }
    }

    fn mesh_ribbon(
        &mut self,
        cond: &ConductorShape,
        center_pts: &[[f64; 2]],
        width_um: f64,
        max_cell_um: f64,
    ) {
        let thick = (cond.z_max_um - cond.z_min_um).max(0.0);
        let mut prev_node: Option<usize> = None;

        for win in center_pts.windows(2) {
            let p0 = win[0];
            let p1 = win[1];
            let dx = p1[0] - p0[0];
            let dy = p1[1] - p0[1];
            let seg_total_len = dx.hypot(dy);
            if seg_total_len <= 1e-6 {
                continue;
            }
            let n_sub = (seg_total_len / max_cell_um).ceil().max(1.0) as usize;
            let sub_len = seg_total_len / n_sub as f64;
            let tx = dx / seg_total_len;
            let ty = dy / seg_total_len;
            let tangent = [tx, ty, 0.0];
            let width_dir = [-ty, tx, 0.0];
            let thick_dir = [0.0, 0.0, 1.0];

            let mut chain = Vec::with_capacity(n_sub + 1);
            if let Some(existing) = prev_node {
                chain.push(existing);
            } else {
                chain.push(self.alloc_node(cond, p0[0], p0[1]));
            }
            for s in 1..=n_sub {
                let frac = s as f64 / n_sub as f64;
                chain.push(self.alloc_node(cond, p0[0] + frac * dx, p0[1] + frac * dy));
            }
            prev_node = chain.last().copied();

            for i in 0..n_sub {
                let u = chain[i];
                let v = chain[i + 1];
                let pu = self.nodes[u].pos_um;
                let pv = self.nodes[v].pos_um;
                self.alloc_segment_filaments(
                    u,
                    v,
                    pu,
                    pv,
                    width_dir,
                    thick_dir,
                    width_um,
                    thick,
                    cond.sigma_s_per_m,
                    &cond.layer_name,
                    false,
                    cond.is_pec,
                    false,
                );

                let q1 = [
                    pu[0] + 0.25 * (pv[0] - pu[0]),
                    pu[1] + 0.25 * (pv[1] - pu[1]),
                ];
                let q3 = [
                    pu[0] + 0.75 * (pv[0] - pu[0]),
                    pu[1] + 0.75 * (pv[1] - pu[1]),
                ];
                self.emit_half_segment_panels(
                    u,
                    q1,
                    tangent,
                    width_dir,
                    0.5 * sub_len,
                    width_um,
                    cond.z_min_um,
                    cond.z_max_um,
                    &cond.layer_name,
                    true,
                    true,
                );
                self.emit_half_segment_panels(
                    v,
                    q3,
                    tangent,
                    width_dir,
                    0.5 * sub_len,
                    width_um,
                    cond.z_min_um,
                    cond.z_max_um,
                    &cond.layer_name,
                    true,
                    true,
                );
            }
        }
    }

    fn mesh_slab_set(&mut self, cond: &ConductorShape, slabs: &[RectUm], max_cell_um: f64) {
        let mut slab_nodes: Vec<(RectUm, Vec<usize>)> = Vec::with_capacity(slabs.len());
        let thick = (cond.z_max_um - cond.z_min_um).max(0.0);

        for &slab in slabs {
            let nx = (slab.width() / max_cell_um).ceil().max(1.0) as usize;
            let dx = slab.width() / nx as f64;
            let dy = slab.height();
            let cy = 0.5 * (slab.y0 + slab.y1);
            let z_mid = 0.5 * (cond.z_min_um + cond.z_max_um);
            let mut row_ids = Vec::with_capacity(nx);

            for ix in 0..nx {
                let cx = slab.x0 + (ix as f64 + 0.5) * dx;
                let nid = self.alloc_node(cond, cx, cy);
                row_ids.push(nid);

                self.push_panel(
                    nid,
                    [cx, cy, cond.z_max_um],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    dx,
                    dy,
                    &cond.layer_name,
                    PanelFace::Top,
                );
                self.push_panel(
                    nid,
                    [cx, cy, cond.z_min_um],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    dx,
                    dy,
                    &cond.layer_name,
                    PanelFace::Bottom,
                );

                if thick > 0.0 && ix == 0 {
                    self.push_panel(
                        nid,
                        [slab.x0, cy, z_mid],
                        [0.0, 1.0, 0.0],
                        [0.0, 0.0, 1.0],
                        [-1.0, 0.0, 0.0],
                        dy,
                        thick,
                        &cond.layer_name,
                        PanelFace::Sidewall,
                    );
                }
                if thick > 0.0 && ix == nx - 1 {
                    self.push_panel(
                        nid,
                        [slab.x1, cy, z_mid],
                        [0.0, 1.0, 0.0],
                        [0.0, 0.0, 1.0],
                        [1.0, 0.0, 0.0],
                        dy,
                        thick,
                        &cond.layer_name,
                        PanelFace::Sidewall,
                    );
                }

                if ix > 0 {
                    let prev = row_ids[ix - 1];
                    let pu = self.nodes[prev].pos_um;
                    let pv = self.nodes[nid].pos_um;
                    self.alloc_segment_filaments(
                        prev,
                        nid,
                        pu,
                        pv,
                        [0.0, 1.0, 0.0],
                        [0.0, 0.0, 1.0],
                        dy,
                        thick,
                        cond.sigma_s_per_m,
                        &cond.layer_name,
                        false,
                        cond.is_pec,
                        false,
                    );
                }
            }
            slab_nodes.push((slab, row_ids));
        }

        // Link horizontally overlapping adjacent slabs vertically along y
        for i in 0..slab_nodes.len() {
            for j in (i + 1)..slab_nodes.len() {
                let (sa, ref na) = slab_nodes[i];
                let (sb, ref nb) = slab_nodes[j];
                let y_touch = (sa.y1 - sb.y0).abs() < 1e-4 || (sb.y1 - sa.y0).abs() < 1e-4;
                let x_overlap = sa.x1.min(sb.x1) - sa.x0.max(sb.x0);
                if !y_touch || x_overlap <= 1e-4 {
                    continue;
                }
                let mut best_pair = None;
                for &u in na {
                    for &v in nb {
                        let d = (self.nodes[u].pos_um[0] - self.nodes[v].pos_um[0]).abs();
                        if best_pair.is_none_or(|(bd, _, _)| d < bd) {
                            best_pair = Some((d, u, v));
                        }
                    }
                }
                if let Some((_, u, v)) = best_pair {
                    let pu = self.nodes[u].pos_um;
                    let pv = self.nodes[v].pos_um;
                    self.alloc_segment_filaments(
                        u,
                        v,
                        pu,
                        pv,
                        [-1.0, 0.0, 0.0],
                        [0.0, 0.0, 1.0],
                        x_overlap,
                        thick,
                        cond.sigma_s_per_m,
                        &cond.layer_name,
                        false,
                        cond.is_pec,
                        true,
                    );
                }
            }
        }
    }

    /// Merge same-layer nodes whose (x, y) distance is <= `node_snap_tol_um`.
    fn snap_same_layer_nodes(&mut self) {
        let tol = self.opts.node_snap_tol_um;
        let n = self.nodes.len();
        if n <= 1 {
            return;
        }
        let mut remap: Vec<usize> = (0..n).collect();
        for i in 0..n {
            if remap[i] != i {
                continue;
            }
            for j in (i + 1)..n {
                if remap[j] != j || self.nodes[i].gds_layer != self.nodes[j].gds_layer {
                    continue;
                }
                let dx = self.nodes[i].pos_um[0] - self.nodes[j].pos_um[0];
                let dy = self.nodes[i].pos_um[1] - self.nodes[j].pos_um[1];
                if dx.hypot(dy) <= tol {
                    remap[j] = i;
                    let merged_ids = self.nodes[j].conductor_ids.clone();
                    for cid in merged_ids {
                        if !self.nodes[i].conductor_ids.contains(&cid) {
                            self.nodes[i].conductor_ids.push(cid);
                        }
                    }
                }
            }
        }

        if remap.iter().enumerate().all(|(i, &r)| i == r) {
            return;
        }

        let mut new_id = vec![0usize; n];
        let mut kept_nodes = Vec::new();
        for i in 0..n {
            if remap[i] == i {
                let nid = kept_nodes.len();
                new_id[i] = nid;
                let mut node = self.nodes[i].clone();
                node.id = nid;
                kept_nodes.push(node);
            }
        }
        for i in 0..n {
            new_id[i] = new_id[remap[i]];
        }

        for f in &mut self.filaments {
            f.node_from = new_id[f.node_from];
            f.node_to = new_id[f.node_to];
        }
        for p in &mut self.panels {
            p.node_id = new_id[p.node_id];
        }
        self.nodes = kept_nodes;
    }

    /// Connect overlapping same-layer conductor shapes (if not already merged by node snapping).
    fn stitch_overlapping_conductors(&mut self, layout: &ProcessedLayout) {
        let tol_pm = 0.001 * PM_PER_UM;
        let nc = layout.conductors.len();

        for i in 0..nc {
            for j in (i + 1)..nc {
                let ci = &layout.conductors[i];
                let cj = &layout.conductors[j];
                if ci.gds_layer != cj.gds_layer {
                    continue;
                }
                if !polygons_touch_or_overlap(&ci.polygon, &cj.polygon, tol_pm) {
                    continue;
                }
                // Already share a snapped node?
                let shares_node = self
                    .nodes
                    .iter()
                    .any(|n| n.conductor_ids.contains(&ci.id) && n.conductor_ids.contains(&cj.id));
                if shares_node {
                    continue;
                }

                // Pick closest pair of nodes between shape i and shape j
                let nodes_i: Vec<usize> = self
                    .nodes
                    .iter()
                    .filter(|n| n.conductor_ids.contains(&ci.id))
                    .map(|n| n.id)
                    .collect();
                let nodes_j: Vec<usize> = self
                    .nodes
                    .iter()
                    .filter(|n| n.conductor_ids.contains(&cj.id))
                    .map(|n| n.id)
                    .collect();

                let mut best: Option<(f64, usize, usize)> = None;
                for &u in &nodes_i {
                    for &v in &nodes_j {
                        let d = (self.nodes[u].pos_um[0] - self.nodes[v].pos_um[0])
                            .hypot(self.nodes[u].pos_um[1] - self.nodes[v].pos_um[1]);
                        if best.is_none_or(|(bd, _, _)| d < bd) {
                            best = Some((d, u, v));
                        }
                    }
                }
                if let Some((d, u, v)) = best {
                    let pu = self.nodes[u].pos_um;
                    let pv = self.nodes[v].pos_um;
                    let dx = pv[0] - pu[0];
                    let dy = pv[1] - pu[1];
                    let len = dx.hypot(dy).max(1e-9);
                    let width_dir = [-dy / len, dx / len, 0.0];
                    let thick = (ci.z_max_um - ci.z_min_um).max(0.0);
                    let stitch_w = ci
                        .bbox
                        .width_um()
                        .min(ci.bbox.height_um())
                        .min(cj.bbox.width_um().min(cj.bbox.height_um()))
                        .max(1.0);
                    let _ = d;
                    self.alloc_segment_filaments(
                        u,
                        v,
                        pu,
                        pv,
                        width_dir,
                        [0.0, 0.0, 1.0],
                        stitch_w,
                        thick,
                        ci.sigma_s_per_m,
                        &ci.layer_name,
                        false,
                        ci.is_pec,
                        true,
                    );
                }
            }
        }
    }

    fn add_via_pillar(&mut self, via: &MergedViaPillar, layout: &ProcessedLayout) {
        let ctr = via.bbox.center_um();
        let tol = self.opts.z_match_tol_um;

        let find_anchor = |want_bottom: bool| -> Option<usize> {
            let mut best: Option<(f64, usize)> = None;
            for n in &self.nodes {
                let z_ok = if want_bottom {
                    (n.z_max_um - via.z_min_um).abs() <= tol
                        || (n.is_pec && (n.z_min_um - via.z_min_um).abs() <= tol)
                } else {
                    (n.z_min_um - via.z_max_um).abs() <= tol
                        || (n.is_pec && (n.z_max_um - via.z_max_um).abs() <= tol)
                };
                if !z_ok {
                    continue;
                }
                let d = (n.pos_um[0] - ctr[0]).hypot(n.pos_um[1] - ctr[1]);
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, n.id));
                }
            }
            best.map(|(_, id)| id)
        };

        let (Some(bot), Some(top)) = (find_anchor(true), find_anchor(false)) else {
            self.warnings.push(format!(
                "via pillar {} at ({:.2}, {:.2}) um could not attach to mesh nodes",
                via.layer_name, ctr[0], ctr[1]
            ));
            return;
        };

        let via_h = (via.z_max_um - via.z_min_um).max(0.0);
        let p_bot = [ctr[0], ctr[1], via.z_min_um];
        let p_top = [ctr[0], ctr[1], via.z_max_um];
        let via_w = via.bbox.width_um();
        let via_t = via.bbox.height_um();

        // Check if bottom/top node offset requires a short horizontal stub to reach via center
        let bot_pos = self.nodes[bot].pos_um;
        let top_pos = self.nodes[top].pos_um;
        let _ = layout;

        if (bot_pos[0] - ctr[0]).hypot(bot_pos[1] - ctr[1]) > 0.5 * via_w.max(via_t) {
            let bot_node = self.nodes[bot].clone();
            let d = (bot_pos[0] - ctr[0]).hypot(bot_pos[1] - ctr[1]).max(1e-9);
            let w_dir = [-(ctr[1] - bot_pos[1]) / d, (ctr[0] - bot_pos[0]) / d, 0.0];
            let anchor_b = self.nodes.len();
            self.nodes.push(PeecNode {
                id: anchor_b,
                pos_um: [ctr[0], ctr[1], bot_pos[2]],
                layer_name: bot_node.layer_name.clone(),
                gds_layer: bot_node.gds_layer,
                z_min_um: bot_node.z_min_um,
                z_max_um: bot_node.z_max_um,
                is_pec: bot_node.is_pec,
                conductor_ids: bot_node.conductor_ids.clone(),
            });
            self.alloc_segment_filaments(
                bot,
                anchor_b,
                bot_pos,
                [ctr[0], ctr[1], bot_pos[2]],
                w_dir,
                [0.0, 0.0, 1.0],
                via_w.max(via_t),
                (bot_node.z_max_um - bot_node.z_min_um).max(0.0),
                layout
                    .conductors
                    .iter()
                    .find(|c| bot_node.conductor_ids.contains(&c.id))
                    .map(|c| c.sigma_s_per_m)
                    .unwrap_or(2.5e7),
                &bot_node.layer_name,
                false,
                bot_node.is_pec,
                true,
            );
            let anchor_t = if (top_pos[0] - ctr[0]).hypot(top_pos[1] - ctr[1])
                > 0.5 * via_w.max(via_t)
            {
                let top_node = self.nodes[top].clone();
                let dt = (top_pos[0] - ctr[0]).hypot(top_pos[1] - ctr[1]).max(1e-9);
                let wt_dir = [-(ctr[1] - top_pos[1]) / dt, (ctr[0] - top_pos[0]) / dt, 0.0];
                let id_t = self.nodes.len();
                self.nodes.push(PeecNode {
                    id: id_t,
                    pos_um: [ctr[0], ctr[1], top_pos[2]],
                    layer_name: top_node.layer_name.clone(),
                    gds_layer: top_node.gds_layer,
                    z_min_um: top_node.z_min_um,
                    z_max_um: top_node.z_max_um,
                    is_pec: top_node.is_pec,
                    conductor_ids: top_node.conductor_ids.clone(),
                });
                self.alloc_segment_filaments(
                    id_t,
                    top,
                    [ctr[0], ctr[1], top_pos[2]],
                    top_pos,
                    wt_dir,
                    [0.0, 0.0, 1.0],
                    via_w.max(via_t),
                    (top_node.z_max_um - top_node.z_min_um).max(0.0),
                    layout
                        .conductors
                        .iter()
                        .find(|c| top_node.conductor_ids.contains(&c.id))
                        .map(|c| c.sigma_s_per_m)
                        .unwrap_or(2.5e7),
                    &top_node.layer_name,
                    false,
                    top_node.is_pec,
                    true,
                );
                id_t
            } else {
                top
            };
            self.alloc_segment_filaments(
                anchor_b,
                anchor_t,
                p_bot,
                p_top,
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                via_w,
                via_t,
                via.sigma_eff_s_per_m,
                &via.layer_name,
                true,
                false,
                false,
            );
        } else {
            let _ = via_h;
            self.alloc_segment_filaments(
                bot,
                top,
                p_bot,
                p_top,
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                via_w,
                via_t,
                via.sigma_eff_s_per_m,
                &via.layer_name,
                true,
                false,
                false,
            );
        }
    }

    fn compact_filaments(&mut self) {
        let mut kept = Vec::with_capacity(self.filaments.len());
        for mut f in std::mem::take(&mut self.filaments) {
            if f.node_from == f.node_to {
                continue;
            }
            f.id = kept.len();
            kept.push(f);
        }
        self.filaments = kept;
    }

    fn map_ports(&mut self, layout: &ProcessedLayout) -> Vec<MeshPort> {
        let mut out = Vec::with_capacity(layout.ports.len());
        for port in &layout.ports {
            let ctr = port.bbox.center_um();
            let mut pos_nodes = Vec::new();
            let mut neg_nodes = Vec::new();
            let mut z_sum = 0.0;
            let mut z_cnt = 0usize;

            match &port.kind {
                PortKind::InPlaneEdge {
                    layer_name,
                    attached_conductors,
                } => {
                    // Pick closest node on each attached conductor inside (or nearest to) the port polygon
                    for &cid in attached_conductors {
                        let mut best_inside: Option<(f64, usize)> = None;
                        let mut best_any: Option<(f64, usize)> = None;
                        for n in &self.nodes {
                            if n.layer_name != *layer_name || !n.conductor_ids.contains(&cid) {
                                continue;
                            }
                            let d = (n.pos_um[0] - ctr[0]).hypot(n.pos_um[1] - ctr[1]);
                            if best_any.is_none_or(|(bd, _)| d < bd) {
                                best_any = Some((d, n.id));
                            }
                            let pt_pm = PointPm::from_um(n.pos_um[0], n.pos_um[1]);
                            if point_in_or_on_polygon(pt_pm, &port.polygon)
                                && best_inside.is_none_or(|(bd, _)| d < bd)
                            {
                                best_inside = Some((d, n.id));
                            }
                        }
                        if let Some((_, nid)) = best_inside.or(best_any) {
                            z_sum += self.nodes[nid].pos_um[2];
                            z_cnt += 1;
                            if pos_nodes.is_empty() {
                                pos_nodes.push(nid);
                            } else {
                                neg_nodes.push(nid);
                            }
                        }
                    }
                }
                PortKind::VerticalVia {
                    lower_layer,
                    upper_layer,
                    ..
                } => {
                    let pick = |target: &str| -> Option<usize> {
                        self.nodes
                            .iter()
                            .filter(|n| n.layer_name == target)
                            .min_by(|a, b| {
                                let da = (a.pos_um[0] - ctr[0]).hypot(a.pos_um[1] - ctr[1]);
                                let db = (b.pos_um[0] - ctr[0]).hypot(b.pos_um[1] - ctr[1]);
                                da.total_cmp(&db)
                            })
                            .map(|n| n.id)
                    };
                    if let Some(up) = pick(upper_layer) {
                        z_sum += self.nodes[up].pos_um[2];
                        z_cnt += 1;
                        pos_nodes.push(up);
                    }
                    if let Some(lo) = pick(lower_layer) {
                        z_sum += self.nodes[lo].pos_um[2];
                        z_cnt += 1;
                        neg_nodes.push(lo);
                    }
                }
                PortKind::Unattached => {
                    self.warnings
                        .push(format!("port {} has no attached conductor nodes", port.number));
                }
            }

            let z_avg = if z_cnt > 0 {
                z_sum / z_cnt as f64
            } else {
                0.0
            };
            out.push(MeshPort {
                number: port.number,
                gds_layer: port.gds_layer,
                pos_nodes,
                neg_nodes,
                center_um: [ctr[0], ctr[1], z_avg],
            });
        }
        out
    }
}
