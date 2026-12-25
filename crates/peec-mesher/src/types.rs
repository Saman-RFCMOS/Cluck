use serde::{Deserialize, Serialize};
use std::collections::{HashSet, VecDeque};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MeshQuality {
    /// 1x1 filament cross-section per segment (for fast checks & Tier 1 DC/uniform tests).
    Uniform,
    /// Compact lateral split for proximity effect (< ~800-1200 unknowns).
    Interactive,
    /// Logarithmic skin-depth grid in both width and thickness (for high-f Q accuracy).
    SignOff,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeshOptions {
    pub quality: MeshQuality,
    /// Highest frequency of interest [Hz] used for electrical cell size and skin depth.
    pub f_max_hz: f64,
    /// Effective dielectric constant used to compute lambda_eff = c / (f_max * sqrt(eps_eff)).
    pub eps_eff_mesh: f64,
    /// Hard cap on segment length along a conductor [um].
    pub max_cell_len_um: f64,
    /// Width threshold above which a rectangle is meshed as a 2D sheet grid [um].
    pub plate_min_width_um: f64,
    /// Node snap tolerance for same-layer touching joints [um].
    pub node_snap_tol_um: f64,
    /// Vertical tolerance matching via ends to conductor layers [um].
    pub z_match_tol_um: f64,
    /// Max parallel filaments across trace width in SignOff mode.
    pub max_filaments_w: usize,
    /// Max parallel filaments across trace thickness in SignOff mode.
    pub max_filaments_t: usize,
}

impl Default for MeshOptions {
    fn default() -> Self {
        Self {
            quality: MeshQuality::Interactive,
            f_max_hz: 40e9,
            eps_eff_mesh: 4.1,
            max_cell_len_um: 25.0,
            plate_min_width_um: 30.0,
            node_snap_tol_um: 0.25,
            z_match_tol_um: 0.05,
            max_filaments_w: 5,
            max_filaments_t: 3,
        }
    }
}

impl MeshOptions {
    /// Target max cell length constrained by lambda_eff / 20 and `max_cell_len_um` [um].
    pub fn effective_max_cell_um(&self) -> f64 {
        let c0 = 2.997_924_58e8;
        let lambda_um = (c0 / (self.f_max_hz.max(1e6) * self.eps_eff_mesh.max(1.0).sqrt())) * 1e6;
        (lambda_um / 20.0).min(self.max_cell_len_um).max(2.0)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PeecNode {
    pub id: usize,
    /// Node coordinate [um] (x, y, z_mid of conductor layer).
    pub pos_um: [f64; 3],
    pub layer_name: String,
    pub gds_layer: i16,
    pub z_min_um: f64,
    pub z_max_um: f64,
    pub is_pec: bool,
    /// Source conductor IDs contributing to this node (after merging).
    pub conductor_ids: Vec<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Filament {
    pub id: usize,
    /// Branch leaves `node_from` (+1 in A) and enters `node_to` (-1 in A).
    pub node_from: usize,
    pub node_to: usize,
    /// Filament centroid [um].
    pub center_um: [f64; 3],
    /// Unit vector along current flow (from `node_from` to `node_to`).
    pub tangent: [f64; 3],
    /// Unit vector along filament width.
    pub width_dir: [f64; 3],
    /// Unit vector along filament thickness.
    pub thick_dir: [f64; 3],
    pub length_um: f64,
    pub width_um: f64,
    pub thick_um: f64,
    pub sigma_s_per_m: f64,
    pub layer_name: String,
    pub is_via: bool,
    pub is_pec: bool,
    pub is_stitch: bool,
    /// Logical segment group ID (parallel cross-section filaments share one group).
    pub segment_group: usize,
}

impl Filament {
    /// Cross-sectional area [um^2].
    pub fn cross_area_um2(&self) -> f64 {
        self.width_um * self.thick_um
    }

    /// Filament volume [um^3].
    pub fn volume_um3(&self) -> f64 {
        self.length_um * self.width_um * self.thick_um
    }

    /// Exact DC resistance of this filament [Ohm].
    pub fn dc_resistance_ohm(&self) -> f64 {
        if self.is_pec {
            return 0.0;
        }
        let l_m = self.length_um * 1e-6;
        let a_m2 = self.cross_area_um2() * 1e-12;
        l_m / (self.sigma_s_per_m * a_m2)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PanelFace {
    Top,
    Bottom,
    Sidewall,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChargePanel {
    pub id: usize,
    pub node_id: usize,
    pub center_um: [f64; 3],
    pub u_dir: [f64; 3],
    pub v_dir: [f64; 3],
    pub normal: [f64; 3],
    pub length_u_um: f64,
    pub length_v_um: f64,
    pub layer_name: String,
    pub face: PanelFace,
    /// Flagged true for TopMetal2 sidewalls so conformal passivation scaling applies.
    pub is_tm2_sidewall: bool,
}

impl ChargePanel {
    pub fn area_um2(&self) -> f64 {
        self.length_u_um * self.length_v_um
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeshPort {
    pub number: u8,
    pub gds_layer: i16,
    /// Positive terminal node ID(s) where +I_port enters.
    pub pos_nodes: Vec<usize>,
    /// Negative terminal node ID(s) where I_port returns (empty for single-ended / global ref).
    pub neg_nodes: Vec<usize>,
    pub center_um: [f64; 3],
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct MeshStats {
    pub n_nodes: usize,
    pub n_filaments: usize,
    pub n_panels: usize,
    pub n_via_filaments: usize,
    pub n_stitch_filaments: usize,
    pub n_connected_components: usize,
    pub max_filament_len_um: f64,
    pub min_filament_len_um: f64,
    pub total_panel_area_um2: f64,
    pub total_conductor_volume_um3: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PeecMesh {
    pub nodes: Vec<PeecNode>,
    pub filaments: Vec<Filament>,
    pub panels: Vec<ChargePanel>,
    pub ports: Vec<MeshPort>,
    pub stats: MeshStats,
    pub warnings: Vec<String>,
}

impl PeecMesh {
    /// Return sparse incidence triplets `(row = node_id, col = filament_id, val = +1.0 / -1.0)`
    /// for matrix A such that KCL is `A * I_b + jw * Q_n = I_port` and KVL is `Z_L * I_b - A^T * V_n = 0`.
    pub fn incidence_triplets(&self) -> Vec<(usize, usize, f64)> {
        let mut out = Vec::with_capacity(self.filaments.len() * 2);
        for f in &self.filaments {
            out.push((f.node_from, f.id, 1.0));
            out.push((f.node_to, f.id, -1.0));
        }
        out
    }

    /// Count connected components across the node/filament graph.
    pub fn connected_components(&self) -> Vec<Vec<usize>> {
        let n = self.nodes.len();
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for f in &self.filaments {
            adj[f.node_from].push(f.node_to);
            adj[f.node_to].push(f.node_from);
        }
        let mut visited = vec![false; n];
        let mut comps = Vec::new();
        for start in 0..n {
            if visited[start] {
                continue;
            }
            let mut q = VecDeque::new();
            let mut comp = Vec::new();
            visited[start] = true;
            q.push_back(start);
            while let Some(u) = q.pop_front() {
                comp.push(u);
                for &v in &adj[u] {
                    if !visited[v] {
                        visited[v] = true;
                        q.push_back(v);
                    }
                }
            }
            comps.push(comp);
        }
        comps
    }

    /// True if all listed node IDs belong to the same electrically connected component.
    pub fn nodes_connected(&self, query_nodes: &[usize]) -> bool {
        if query_nodes.len() <= 1 {
            return true;
        }
        let comps = self.connected_components();
        let first_set: HashSet<usize> = match comps.iter().find(|c| c.contains(&query_nodes[0])) {
            Some(c) => c.iter().copied().collect(),
            None => return false,
        };
        query_nodes.iter().all(|id| first_set.contains(id))
    }

    /// Sum of surface charge panel areas belonging to `node_id` [um^2].
    pub fn node_panel_area_um2(&self, node_id: usize) -> f64 {
        self.panels
            .iter()
            .filter(|p| p.node_id == node_id)
            .map(|p| p.area_um2())
            .sum()
    }
}
