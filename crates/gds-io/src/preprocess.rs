use crate::geometry::{
    polygon_overlaps_bbox, polygons_touch_or_overlap, BBoxPm, PointPm, PolygonPm, PM_PER_UM,
};
use crate::parser::FlattenedCell;
use serde::{Deserialize, Serialize};
use stackup_ihp::{LayerRole, Stackup, REF_TEMP_C};
use std::collections::{BTreeMap, HashSet};

#[derive(Debug, Clone)]
pub struct PreprocessOptions {
    /// Merge vias on the same layer whose bbox gap is <= this distance [um].
    pub merge_via_gap_um: f64,
    /// Strip SG13G2 dummy-fill (datatype 22) and nofill/keepout (datatype 23) shapes.
    pub strip_dummy_fill: bool,
    /// If true (and ports exist), remove non-PEC metal islands disconnected from all ports.
    /// If false, preserve them and emit diagnostic warnings instead.
    pub strip_floating_metal: bool,
    /// Horizontal touching tolerance for connectivity checks [um].
    pub overlap_tol_um: f64,
    /// Vertical elevation adjacency tolerance for via-to-metal contacts [um].
    pub z_touch_tol_um: f64,
    /// Simulation temperature [deg C] for metal/via conductivity evaluation.
    pub temp_c: f64,
}

impl Default for PreprocessOptions {
    fn default() -> Self {
        Self {
            merge_via_gap_um: 2.0,
            strip_dummy_fill: true,
            strip_floating_metal: false,
            overlap_tol_um: 0.001,
            z_touch_tol_um: 0.05,
            temp_c: REF_TEMP_C,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConductorShape {
    pub id: usize,
    pub layer_name: String,
    pub gds_layer: i16,
    pub z_min_um: f64,
    pub z_max_um: f64,
    pub sigma_s_per_m: f64,
    pub is_pec: bool,
    pub polygon: PolygonPm,
    pub bbox: BBoxPm,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MergedViaPillar {
    pub id: usize,
    pub layer_name: String,
    pub gds_layer: i16,
    pub z_min_um: f64,
    pub z_max_um: f64,
    pub bbox: BBoxPm,
    pub via_count: usize,
    pub individual_area_um2: f64,
    pub bbox_area_um2: f64,
    pub fill_factor: f64,
    pub sigma_base_s_per_m: f64,
    pub sigma_eff_s_per_m: f64,
    pub connected_bottom: bool,
    pub connected_top: bool,
}

impl MergedViaPillar {
    /// Exact DC vertical resistance of the merged pillar [Ohm].
    pub fn dc_resistance_ohm(&self) -> f64 {
        let h_m = (self.z_max_um - self.z_min_um) * 1e-6;
        let a_m2 = self.bbox_area_um2 * 1e-12;
        h_m / (self.sigma_eff_s_per_m * a_m2)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum PortKind {
    InPlaneEdge {
        layer_name: String,
        attached_conductors: Vec<usize>,
    },
    VerticalVia {
        lower_layer: String,
        upper_layer: String,
        attached_conductors: Vec<usize>,
    },
    Unattached,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EmPort {
    pub number: u8,
    pub gds_layer: i16,
    pub polygon: PolygonPm,
    pub bbox: BBoxPm,
    pub kind: PortKind,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct LayoutStats {
    pub raw_polygons: usize,
    pub raw_paths: usize,
    pub raw_vias: usize,
    pub merged_via_pillars: usize,
    pub stripped_fill_shapes: usize,
    pub stripped_duplicate_shapes: usize,
    pub stripped_redundant_rects: usize,
    pub stripped_floating_shapes: usize,
    pub ignored_unknown_layer_shapes: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProcessedLayout {
    pub cell_name: String,
    pub stackup_name: String,
    pub conductors: Vec<ConductorShape>,
    pub merged_vias: Vec<MergedViaPillar>,
    pub ports: Vec<EmPort>,
    pub stats: LayoutStats,
    pub warnings: Vec<String>,
}

struct RawVia {
    polygon: PolygonPm,
    bbox: BBoxPm,
    area_um2: f64,
}

struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let p = self.parent[x];
            self.parent[x] = self.parent[p];
            x = p;
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        if self.rank[ra] < self.rank[rb] {
            self.parent[ra] = rb;
        } else if self.rank[ra] > self.rank[rb] {
            self.parent[rb] = ra;
        } else {
            self.parent[rb] = ra;
            self.rank[ra] += 1;
        }
    }
}

/// Apply SG13G2 stackup mapping, fill stripping, deduplication, fill-factor via merging,
/// port recognition, and connectivity validation to a flattened GDS cell.
pub fn preprocess_layout(
    flat: &FlattenedCell,
    stackup: &Stackup,
    opts: &PreprocessOptions,
) -> ProcessedLayout {
    let mut warnings = flat.warnings.clone();
    let mut stats = LayoutStats::default();
    let mut conductors: Vec<ConductorShape> = Vec::new();
    let mut vias_by_layer: BTreeMap<i16, Vec<RawVia>> = BTreeMap::new();
    let mut raw_ports: Vec<(u8, i16, PolygonPm)> = Vec::new();
    let mut seen_conductor_keys: HashSet<(i16, Vec<PointPm>)> = HashSet::new();
    let mut seen_via_keys: HashSet<(i16, Vec<PointPm>)> = HashSet::new();

    // Pass 1: layer classification, dummy-fill removal, exact polygon dedup
    for fp in &flat.polygons {
        if fp.from_path {
            stats.raw_paths += 1;
        } else {
            stats.raw_polygons += 1;
        }

        if opts.strip_dummy_fill && Stackup::is_ignored_fill_datatype(fp.datatype) {
            stats.stripped_fill_shapes += 1;
            continue;
        }

        // EM port layers (201..=249) follow gds2palace/openEMS convention
        if let Some(port_num) = Stackup::port_number_from_gds(fp.layer) {
            raw_ports.push((port_num, fp.layer, fp.polygon.clone()));
            continue;
        }

        let Some(layer_def) = stackup.layer_by_gds(fp.layer, fp.datatype) else {
            stats.ignored_unknown_layer_shapes += 1;
            continue;
        };

        let key = (fp.layer, fp.polygon.canonical_key());
        match &layer_def.role {
            LayerRole::Conductor { .. } | LayerRole::PecSheet => {
                if !seen_conductor_keys.insert(key) {
                    stats.stripped_duplicate_shapes += 1;
                    continue;
                }
                let is_pec = matches!(layer_def.role, LayerRole::PecSheet);
                let sigma = layer_def.conductivity_at_temp(opts.temp_c).unwrap_or(0.0);
                let bbox = fp.polygon.bbox();
                conductors.push(ConductorShape {
                    id: conductors.len(),
                    layer_name: layer_def.name.clone(),
                    gds_layer: fp.layer,
                    z_min_um: layer_def.z_min_um,
                    z_max_um: layer_def.z_max_um,
                    sigma_s_per_m: sigma,
                    is_pec,
                    polygon: fp.polygon.clone(),
                    bbox,
                });
            }
            LayerRole::Via { .. } => {
                if !seen_via_keys.insert(key) {
                    stats.stripped_duplicate_shapes += 1;
                    continue;
                }
                stats.raw_vias += 1;
                let bbox = fp.polygon.bbox();
                let area_um2 = fp.polygon.area_um2();
                vias_by_layer.entry(fp.layer).or_default().push(RawVia {
                    polygon: fp.polygon.clone(),
                    bbox,
                    area_um2,
                });
            }
            LayerRole::Port(p) => {
                raw_ports.push((*p, fp.layer, fp.polygon.clone()));
            }
        }
    }

    // Pass 2: drop axis-aligned rectangles strictly contained inside another rect on the same layer
    let mut keep_cond = vec![true; conductors.len()];
    for i in 0..conductors.len() {
        if !conductors[i].polygon.is_axis_aligned_rect() {
            continue;
        }
        for j in 0..conductors.len() {
            if i == j || !keep_cond[j] {
                continue;
            }
            if conductors[i].gds_layer == conductors[j].gds_layer
                && conductors[j].polygon.is_axis_aligned_rect()
                && conductors[j].bbox.contains(conductors[i].bbox)
            {
                keep_cond[i] = false;
                stats.stripped_redundant_rects += 1;
                break;
            }
        }
    }
    let mut new_conductors = Vec::with_capacity(conductors.len());
    for (idx, mut c) in conductors.into_iter().enumerate() {
        if keep_cond[idx] {
            c.id = new_conductors.len();
            new_conductors.push(c);
        }
    }
    conductors = new_conductors;

    // Pass 3: cluster via arrays per layer with fill-factor conductivity scaling
    let merge_gap_pm = opts.merge_via_gap_um * PM_PER_UM;
    let tol_pm = opts.overlap_tol_um * PM_PER_UM;
    let mut merged_vias: Vec<MergedViaPillar> = Vec::new();

    for (gds_layer, raw_vias) in vias_by_layer {
        let Some(layer_def) = stackup.layer_by_gds(gds_layer, 0) else {
            continue;
        };
        let sigma_base = layer_def.conductivity_at_temp(opts.temp_c).unwrap_or(0.0);

        let n = raw_vias.len();
        let mut uf = UnionFind::new(n);
        for i in 0..n {
            for j in (i + 1)..n {
                if raw_vias[i].bbox.gap_pm(raw_vias[j].bbox) <= merge_gap_pm {
                    uf.union(i, j);
                }
            }
        }

        let mut clusters: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..n {
            clusters.entry(uf.find(i)).or_default().push(i);
        }

        for members in clusters.into_values() {
            let mut bbox = raw_vias[members[0]].bbox;
            let mut ind_area = 0.0;
            for &idx in &members {
                bbox = bbox.union(raw_vias[idx].bbox);
                ind_area += raw_vias[idx].area_um2;
            }
            let bbox_area = bbox.area_um2();
            if bbox_area <= 0.0 {
                continue;
            }
            let fill_factor = if ind_area > bbox_area {
                warnings.push(format!(
                    "overlapping vias on {} caused raw area {:.3} um^2 > bbox {:.3} um^2; clamping fill factor to 1.0",
                    layer_def.name, ind_area, bbox_area
                ));
                1.0
            } else {
                ind_area / bbox_area
            };
            let sigma_eff = sigma_base * fill_factor;

            // Vertical connectivity check against lower and upper conductor layers
            let mut connected_bottom = false;
            let mut connected_top = false;
            for c in &conductors {
                if !polygon_overlaps_bbox(&c.polygon, bbox, tol_pm) {
                    continue;
                }
                if (c.z_max_um - layer_def.z_min_um).abs() <= opts.z_touch_tol_um
                    || (c.is_pec && (c.z_min_um - layer_def.z_min_um).abs() <= opts.z_touch_tol_um)
                {
                    connected_bottom = true;
                }
                if (c.z_min_um - layer_def.z_max_um).abs() <= opts.z_touch_tol_um
                    || (c.is_pec && (c.z_max_um - layer_def.z_max_um).abs() <= opts.z_touch_tol_um)
                {
                    connected_top = true;
                }
            }
            if !connected_bottom || !connected_top {
                let ctr = bbox.center_um();
                warnings.push(format!(
                    "via pillar {} at ({:.2}, {:.2}) um not fully connected (bottom={connected_bottom}, top={connected_top})",
                    layer_def.name, ctr[0], ctr[1]
                ));
            }

            // Ensure raw polygon count warning check doesn't suppress unused field
            let _ = &raw_vias[members[0]].polygon;

            merged_vias.push(MergedViaPillar {
                id: merged_vias.len(),
                layer_name: layer_def.name.clone(),
                gds_layer,
                z_min_um: layer_def.z_min_um,
                z_max_um: layer_def.z_max_um,
                bbox,
                via_count: members.len(),
                individual_area_um2: ind_area,
                bbox_area_um2: bbox_area,
                fill_factor,
                sigma_base_s_per_m: sigma_base,
                sigma_eff_s_per_m: sigma_eff,
                connected_bottom,
                connected_top,
            });
        }
    }
    stats.merged_via_pillars = merged_vias.len();

    // Pass 4: EM port recognition & classification (sorted by port number)
    raw_ports.sort_by_key(|(num, _, _)| *num);
    let mut ports = Vec::with_capacity(raw_ports.len());
    for (num, gds_layer, polygon) in raw_ports {
        let bbox = polygon.bbox();
        let mut attached = Vec::new();
        let mut touched_layers: BTreeMap<String, f64> = BTreeMap::new();
        for c in &conductors {
            if polygons_touch_or_overlap(&polygon, &c.polygon, tol_pm) {
                attached.push(c.id);
                touched_layers
                    .entry(c.layer_name.clone())
                    .or_insert(c.z_min_um);
            }
        }
        let kind = match touched_layers.len() {
            0 => {
                warnings.push(format!(
                    "port {num} (layer {gds_layer}) does not touch any conductor"
                ));
                PortKind::Unattached
            }
            1 => PortKind::InPlaneEdge {
                layer_name: touched_layers.into_keys().next().unwrap(),
                attached_conductors: attached,
            },
            _ => {
                let mut ordered: Vec<(String, f64)> = touched_layers.into_iter().collect();
                ordered.sort_by(|a, b| a.1.total_cmp(&b.1));
                if ordered.len() > 2 {
                    warnings.push(format!(
                        "port {num} overlaps {} layers; using lowest ({}) and highest ({})",
                        ordered.len(),
                        ordered.first().unwrap().0,
                        ordered.last().unwrap().0
                    ));
                }
                PortKind::VerticalVia {
                    lower_layer: ordered.first().unwrap().0.clone(),
                    upper_layer: ordered.last().unwrap().0.clone(),
                    attached_conductors: attached,
                }
            }
        };
        ports.push(EmPort {
            number: num,
            gds_layer,
            polygon,
            bbox,
            kind,
        });
    }

    // Pass 5: connectivity audit & optional floating-island stripping (only when ports exist)
    if !ports.is_empty() {
        let n_cond = conductors.len();
        let n_via = merged_vias.len();
        let mut uf = UnionFind::new(n_cond + n_via);

        for i in 0..n_cond {
            for j in (i + 1)..n_cond {
                if conductors[i].gds_layer == conductors[j].gds_layer
                    && polygons_touch_or_overlap(
                        &conductors[i].polygon,
                        &conductors[j].polygon,
                        tol_pm,
                    )
                {
                    uf.union(i, j);
                }
            }
        }
        for (vi, via) in merged_vias.iter().enumerate() {
            for c in &conductors {
                let touches_z = (c.z_max_um - via.z_min_um).abs() <= opts.z_touch_tol_um
                    || (c.z_min_um - via.z_max_um).abs() <= opts.z_touch_tol_um
                    || (c.is_pec
                        && ((c.z_min_um - via.z_min_um).abs() <= opts.z_touch_tol_um
                            || (c.z_max_um - via.z_max_um).abs() <= opts.z_touch_tol_um));
                if touches_z && polygon_overlaps_bbox(&c.polygon, via.bbox, tol_pm) {
                    uf.union(c.id, n_cond + vi);
                }
            }
        }

        let mut port_roots = HashSet::new();
        for p in &ports {
            let list = match &p.kind {
                PortKind::InPlaneEdge {
                    attached_conductors,
                    ..
                }
                | PortKind::VerticalVia {
                    attached_conductors,
                    ..
                } => attached_conductors,
                PortKind::Unattached => continue,
            };
            for &cid in list {
                port_roots.insert(uf.find(cid));
            }
        }

        let mut floating_ids = Vec::new();
        for c in &conductors {
            if c.is_pec {
                continue;
            }
            if !port_roots.contains(&uf.find(c.id)) {
                floating_ids.push(c.id);
            }
        }

        if !floating_ids.is_empty() {
            if opts.strip_floating_metal {
                let drop_set: HashSet<usize> = floating_ids.into_iter().collect();
                stats.stripped_floating_shapes = drop_set.len();

                let mut id_map: Vec<Option<usize>> = vec![None; conductors.len()];
                let mut kept = Vec::with_capacity(conductors.len() - drop_set.len());
                for mut c in conductors {
                    if !drop_set.contains(&c.id) {
                        let new_id = kept.len();
                        id_map[c.id] = Some(new_id);
                        c.id = new_id;
                        kept.push(c);
                    }
                }
                conductors = kept;

                for p in &mut ports {
                    let remap = |ids: &mut Vec<usize>| {
                        ids.retain_mut(|id| {
                            if let Some(new_id) = id_map[*id] {
                                *id = new_id;
                                true
                            } else {
                                false
                            }
                        });
                    };
                    match &mut p.kind {
                        PortKind::InPlaneEdge {
                            attached_conductors,
                            ..
                        }
                        | PortKind::VerticalVia {
                            attached_conductors,
                            ..
                        } => remap(attached_conductors),
                        PortKind::Unattached => {}
                    }
                }
            } else {
                warnings.push(format!(
                    "detected {} floating conductor shape(s) disconnected from all EM ports",
                    floating_ids.len()
                ));
            }
        }
    }

    ProcessedLayout {
        cell_name: flat.top_cell.clone(),
        stackup_name: stackup.name.clone(),
        conductors,
        merged_vias,
        ports,
        stats,
        warnings,
    }
}
