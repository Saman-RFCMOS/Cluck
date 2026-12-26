//! Uninverted reduced 2.5D PEEC solver, DC conductance solver, and Z/Y/S extraction.

use crate::complex::C64;
use crate::greens::GreensModel;
use crate::kernels::{
    assemble_panel_potential_matrix, dynamic_partial_inductance_h, static_partial_inductance_h,
};
use crate::lu::{invert_small_complex, solve_real_lu, ComplexLu, LinearError};
use peec_mesher::{MeshPort, PeecMesh};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet, VecDeque};
use std::f64::consts::PI;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum SolverError {
    #[error("mesh has no ports defined")]
    NoPorts,
    #[error("port {0} has no attached positive nodes")]
    UnattachedPort(u8),
    #[error("linear solver failed at {freq_hz:.3e} Hz: {source}")]
    Linear {
        freq_hz: f64,
        #[source]
        source: LinearError,
    },
    #[error("mesh DC network error: {0}")]
    DcNetwork(String),
    #[error("{0}")]
    FrequencyOutOfRange(String),
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SolverConfig {
    /// Reference port impedance [Ohm] for S-parameter conversion.
    pub z0_ohm: f64,
    /// When true and mesh has 2 ungrounded ports (neg_nodes empty), compute Z_diff
    /// with a direct (+1 A / -1 A) excitation to avoid low-f common-mode cancellation.
    pub direct_diff_2port: bool,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            z0_ohm: 50.0,
            direct_diff_2port: true,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FreqPointResult {
    pub freq_hz: f64,
    pub n_ports: usize,
    /// Row-major `n_ports x n_ports` impedance matrix [Ohm].
    pub z_matrix: Vec<C64>,
    /// Row-major `n_ports x n_ports` admittance matrix [S].
    pub y_matrix: Vec<C64>,
    /// Row-major `n_ports x n_ports` scattering matrix (referenced to `z0_ohm`).
    pub s_matrix: Vec<C64>,
    /// Direct differential impedance `Z_diff` [Ohm] for 2-port inductors (if available).
    pub z_diff: Option<C64>,
}

impl FreqPointResult {
    pub fn z(&self, r: usize, c: usize) -> C64 {
        self.z_matrix[r * self.n_ports + c]
    }

    pub fn s(&self, r: usize, c: usize) -> C64 {
        self.s_matrix[r * self.n_ports + c]
    }

    /// Differential inductance [H] for a 2-port inductor.
    pub fn l_diff_h(&self) -> Option<f64> {
        let zd = self.z_diff?;
        if self.freq_hz <= 0.0 {
            return None;
        }
        Some(zd.im / (2.0 * PI * self.freq_hz))
    }

    /// Differential AC resistance [Ohm] for a 2-port inductor.
    pub fn r_diff_ohm(&self) -> Option<f64> {
        Some(self.z_diff?.re)
    }

    /// Differential quality factor `Im(Z_diff) / Re(Z_diff)`.
    pub fn q_diff(&self) -> Option<f64> {
        let zd = self.z_diff?;
        if zd.re.abs() <= 1e-18 {
            return None;
        }
        Some(zd.im / zd.re)
    }

    /// Maximum reciprocity error `max_{i,j} |S_ij - S_ji|`.
    pub fn reciprocity_err(&self) -> f64 {
        let mut mx = 0.0_f64;
        for i in 0..self.n_ports {
            for j in (i + 1)..self.n_ports {
                mx = mx.max((self.s(i, j) - self.s(j, i)).abs());
            }
        }
        mx
    }

    /// Minimum passivity margin of column `col`: `1 - sum_i |S_{i,col}|^2` (>= 0 means passive).
    /// Note: necessary but NOT sufficient for passivity; prefer [`Self::min_passivity_eig`].
    pub fn passivity_margin_col(&self, col: usize) -> f64 {
        let mut pwr = 0.0;
        for row in 0..self.n_ports {
            pwr += self.s(row, col).norm_sq();
        }
        1.0 - pwr
    }

    /// Exact passivity margin: minimum eigenvalue of the Hermitian matrix `I - S^H S`.
    /// Non-negative iff `||S||_2 <= 1` (computed via complex Hermitian Jacobi rotations).
    pub fn min_passivity_eig(&self) -> f64 {
        let n = self.n_ports;
        if n == 0 {
            return 0.0;
        }
        if n == 1 {
            return 1.0 - self.s(0, 0).norm_sq();
        }

        let mut h = vec![C64::ZERO; n * n];
        for p in 0..n {
            for q in p..n {
                let mut sum = C64::ZERO;
                for k in 0..n {
                    sum += self.s(k, p).conj() * self.s(k, q);
                }
                let val = if p == q {
                    C64::from_real(1.0 - sum.re)
                } else {
                    -sum
                };
                h[p * n + q] = val;
                if p != q {
                    h[q * n + p] = val.conj();
                }
            }
        }

        for _ in 0..(100 * n * n) {
            let (mut p, mut q, mut max_off, mut max_diag) = (0, 1, 0.0_f64, 0.0_f64);
            for i in 0..n {
                max_diag = max_diag.max(h[i * n + i].re.abs());
                for j in (i + 1)..n {
                    let mag = h[i * n + j].abs();
                    if mag > max_off {
                        max_off = mag;
                        p = i;
                        q = j;
                    }
                }
            }
            if max_off <= 1e-15 * max_diag.max(1.0) {
                break;
            }
            let a = h[p * n + p].re;
            let b = h[q * n + q].re;
            let hpq = h[p * n + q];
            let r = hpq.abs();
            let g = hpq.scale(1.0 / r);
            let g_conj = g.conj();
            let tau = (b - a) / (2.0 * r);
            let t = if tau >= 0.0 {
                -1.0 / (tau + (1.0 + tau * tau).sqrt())
            } else {
                1.0 / (-tau + (1.0 + tau * tau).sqrt())
            };
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = t * c;
            for k in 0..n {
                if k == p || k == q {
                    continue;
                }
                let hkp = h[k * n + p];
                let hkq = h[k * n + q];
                let new_kp = hkp.scale(c) + (g_conj * hkq).scale(s);
                let new_kq = -(g * hkp).scale(s) + hkq.scale(c);
                h[k * n + p] = new_kp;
                h[p * n + k] = new_kp.conj();
                h[k * n + q] = new_kq;
                h[q * n + k] = new_kq.conj();
            }
            h[p * n + p] = C64::from_real(a + r * t);
            h[q * n + q] = C64::from_real(b - r * t);
            h[p * n + q] = C64::ZERO;
            h[q * n + p] = C64::ZERO;
        }
        (0..n).map(|i| h[i * n + i].re).fold(f64::INFINITY, f64::min)
    }
}

/// Cached frequency-independent geometry data (`R_dc`, static `L_p0`).
pub struct PreparedSolver<'a> {
    mesh: &'a PeecMesh,
    greens: &'a GreensModel,
    config: SolverConfig,
    r_dc: Vec<f64>,
    lp0: Vec<f64>,
}

impl<'a> PreparedSolver<'a> {
    pub fn new(mesh: &'a PeecMesh, greens: &'a GreensModel, config: SolverConfig) -> Self {
        let nb = mesh.filaments.len();
        let r_dc: Vec<f64> = mesh.filaments.iter().map(|f| f.dc_resistance_ohm()).collect();
        let mut lp0 = vec![0.0_f64; nb * nb];
        for i in 0..nb {
            lp0[i * nb + i] = static_partial_inductance_h(&mesh.filaments[i], &mesh.filaments[i]);
            for j in (i + 1)..nb {
                let m = static_partial_inductance_h(&mesh.filaments[i], &mesh.filaments[j]);
                lp0[i * nb + j] = m;
                lp0[j * nb + i] = m;
            }
        }
        Self {
            mesh,
            greens,
            config,
            r_dc,
            lp0,
        }
    }

    /// Exact DC resistance between `pos_nodes` and `neg_nodes` via nodal conductance `A G A^T`.
    pub fn solve_dc_resistance(&self, pos_nodes: &[usize], neg_nodes: &[usize]) -> Result<f64, SolverError> {
        let nn = self.mesh.nodes.len();
        if pos_nodes.is_empty() || neg_nodes.is_empty() {
            return Err(SolverError::DcNetwork(
                "DC resistance requires non-empty positive and negative node sets".to_string(),
            ));
        }

        // Find connected component containing pos_nodes[0]
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nn];
        for f in &self.mesh.filaments {
            adj[f.node_from].push(f.node_to);
            adj[f.node_to].push(f.node_from);
        }
        let mut comp_set = HashSet::new();
        let mut q = VecDeque::new();
        comp_set.insert(pos_nodes[0]);
        q.push_back(pos_nodes[0]);
        while let Some(u) = q.pop_front() {
            for &v in &adj[u] {
                if comp_set.insert(v) {
                    q.push_back(v);
                }
            }
        }
        if !neg_nodes.iter().all(|n| comp_set.contains(n)) {
            return Err(SolverError::DcNetwork(
                "positive and negative terminals are not DC-connected".to_string(),
            ));
        }

        let ground = neg_nodes[0];
        let mut idx_map: HashMap<usize, usize> = HashMap::new();
        for u in 0..nn {
            if u != ground && comp_set.contains(&u) {
                let id = idx_map.len();
                idx_map.insert(u, id);
            }
        }
        let m = idx_map.len();
        let mut g_mat = vec![0.0_f64; m * m];
        let mut rhs = vec![0.0_f64; m];

        for (k, f) in self.mesh.filaments.iter().enumerate() {
            if !comp_set.contains(&f.node_from) {
                continue;
            }
            let r = self.r_dc[k].max(1e-12);
            let g = 1.0 / r;
            let iu = idx_map.get(&f.node_from).copied();
            let iv = idx_map.get(&f.node_to).copied();
            if let Some(u) = iu {
                g_mat[u * m + u] += g;
            }
            if let Some(v) = iv {
                g_mat[v * m + v] += g;
            }
            if let (Some(u), Some(v)) = (iu, iv) {
                g_mat[u * m + v] -= g;
                g_mat[v * m + u] -= g;
            }
        }

        let ip = 1.0 / pos_nodes.len() as f64;
        for &p in pos_nodes {
            if let Some(&idx) = idx_map.get(&p) {
                rhs[idx] += ip;
            }
        }
        let ineg = 1.0 / neg_nodes.len() as f64;
        for &ng in neg_nodes {
            if let Some(&idx) = idx_map.get(&ng) {
                rhs[idx] -= ineg;
            }
        }

        let v = solve_real_lu(m, g_mat, &rhs).map_err(|source| SolverError::Linear {
            freq_hz: 0.0,
            source,
        })?;
        let vp: f64 = pos_nodes
            .iter()
            .map(|&p| idx_map.get(&p).map(|&idx| v[idx]).unwrap_or(0.0))
            .sum::<f64>()
            / pos_nodes.len() as f64;
        let vn: f64 = neg_nodes
            .iter()
            .map(|&ng| idx_map.get(&ng).map(|&idx| v[idx]).unwrap_or(0.0))
            .sum::<f64>()
            / neg_nodes.len() as f64;
        Ok(vp - vn)
    }

    /// Solve full multi-port uninverted PEEC system at `freq_hz > 0`.
    pub fn solve_freq(&self, freq_hz: f64) -> Result<FreqPointResult, SolverError> {
        let ports = &self.mesh.ports;
        let np = ports.len();
        if np == 0 {
            return Err(SolverError::NoPorts);
        }
        for p in ports {
            if p.pos_nodes.is_empty() {
                return Err(SolverError::UnattachedPort(p.number));
            }
        }

        self.greens
            .check_freq_range(freq_hz)
            .map_err(|e| SolverError::FrequencyOutOfRange(e.to_string()))?;

        let nb = self.mesh.filaments.len();
        let n_pan = self.mesh.panels.len();
        let nn = self.mesh.nodes.len();
        let omega = 2.0 * PI * freq_hz;

        // 1. Assemble exact equipotential panel potential matrix P_panel [F^-1]
        let p_panel = assemble_panel_potential_matrix(&self.mesh.panels, freq_hz, self.greens);

        // Diagonal scale factor alpha = mean |Re(P_ii)| keeps all blocks O(1)
        let alpha = if n_pan > 0 {
            let diag_sum: f64 = (0..n_pan).map(|i| p_panel[i * n_pan + i].re.abs()).sum();
            (diag_sum / n_pan as f64).max(1.0)
        } else {
            1.0
        };
        let inv_alpha = 1.0 / alpha;

        // Uninverted 3-block equipotential PEEC system: [I_b (nb) | Q_tilde_p (n_pan) | V_n (nn)]
        //   KVL:   Z_L * I_b - A^T * V_n = 0
        //   Panel: (1/alpha) * P_panel * Q_tilde_p - W * V_n = 0
        //   KCL:   A * I_b + (j*omega/alpha) * W^T * Q_tilde_p = I_src
        // Preserves independent charge redistribution across Top/Bottom/Sidewall faces with zero P inversion.
        let v_off = nb + n_pan;
        let dim = v_off + nn;
        let mut mat = vec![C64::ZERO; dim * dim];

        // 2. Branch KVL rows [0..nb]: Z_L * I_b - A^T * V_n = 0
        for i in 0..nb {
            let fi = &self.mesh.filaments[i];
            let row = i * dim;
            for j in 0..nb {
                let fj = &self.mesh.filaments[j];
                let lp = dynamic_partial_inductance_h(
                    fi,
                    fj,
                    self.lp0[i * nb + j],
                    freq_hz,
                    self.greens,
                );
                let mut z_ij = C64::new(-omega * lp.im, omega * lp.re);
                if i == j {
                    z_ij.re += self.r_dc[i];
                }
                mat[row + j] = z_ij;
            }
            mat[row + v_off + fi.node_from] -= C64::ONE;
            mat[row + v_off + fi.node_to] += C64::ONE;
        }

        // 3. Equipotential panel rows [nb..v_off]: (1/alpha) * P_panel * Q_tilde_p - W * V_n = 0
        for (pi, panel) in self.mesh.panels.iter().enumerate() {
            let row = (nb + pi) * dim;
            let p_row = pi * n_pan;
            for pj in 0..n_pan {
                mat[row + nb + pj] = p_panel[p_row + pj].scale(inv_alpha);
            }
            mat[row + v_off + panel.node_id] -= C64::ONE;
        }

        // 4. Node KCL rows [v_off..dim]: A * I_b + (j*omega/alpha) * W^T * Q_tilde_p = I_src
        for (k, fi) in self.mesh.filaments.iter().enumerate() {
            mat[(v_off + fi.node_from) * dim + k] += C64::ONE;
            mat[(v_off + fi.node_to) * dim + k] -= C64::ONE;
        }
        let jw_over_alpha = C64::new(0.0, omega * inv_alpha);
        for (pi, panel) in self.mesh.panels.iter().enumerate() {
            mat[(v_off + panel.node_id) * dim + nb + pi] += jw_over_alpha;
        }

        // 5. Factor system ONCE per frequency
        let lu = ComplexLu::factor(dim, mat).map_err(|source| SolverError::Linear {
            freq_hz,
            source,
        })?;

        // Build RHS list: one column per port + optional direct differential excitation for 2-port
        let build_port_rhs = |port: &MeshPort, scale: f64, rhs: &mut [C64]| {
            let ip = scale / port.pos_nodes.len() as f64;
            for &n in &port.pos_nodes {
                rhs[v_off + n] += C64::from_real(ip);
            }
            if !port.neg_nodes.is_empty() {
                let ineg = scale / port.neg_nodes.len() as f64;
                for &n in &port.neg_nodes {
                    rhs[v_off + n] -= C64::from_real(ineg);
                }
            }
        };

        let mut rhs_list: Vec<Vec<C64>> = Vec::with_capacity(np + 1);
        for p in ports {
            let mut rhs = vec![C64::ZERO; dim];
            build_port_rhs(p, 1.0, &mut rhs);
            rhs_list.push(rhs);
        }

        let want_direct_diff = self.config.direct_diff_2port
            && np == 2
            && ports[0].neg_nodes.is_empty()
            && ports[1].neg_nodes.is_empty();
        if want_direct_diff {
            let mut rhs = vec![C64::ZERO; dim];
            build_port_rhs(&ports[0], 1.0, &mut rhs);
            build_port_rhs(&ports[1], -1.0, &mut rhs);
            rhs_list.push(rhs);
        }

        let sols = lu.solve_multi(&rhs_list).map_err(|source| SolverError::Linear {
            freq_hz,
            source,
        })?;

        // Node voltages V_n sit directly at sol[v_off..dim]

        let measure_port_v = |v: &[C64], port: &MeshPort| -> C64 {
            let vp = port
                .pos_nodes
                .iter()
                .fold(C64::ZERO, |acc, &n| acc + v[n])
                .scale(1.0 / port.pos_nodes.len() as f64);
            if port.neg_nodes.is_empty() {
                vp
            } else {
                let vn = port
                    .neg_nodes
                    .iter()
                    .fold(C64::ZERO, |acc, &n| acc + v[n])
                    .scale(1.0 / port.neg_nodes.len() as f64);
                vp - vn
            }
        };

        // 5. Extract Z matrix, Y = Z^-1, and S = (Z - Z0 I)(Z + Z0 I)^-1
        let mut z_matrix = vec![C64::ZERO; np * np];
        for col in 0..np {
            let v = &sols[col][v_off..dim];
            for (row, port_r) in ports.iter().enumerate() {
                z_matrix[row * np + col] = measure_port_v(v, port_r);
            }
        }

        let z_diff = if want_direct_diff {
            let v = &sols[np][v_off..dim];
            Some(measure_port_v(v, &ports[0]) - measure_port_v(v, &ports[1]))
        } else if np == 2 {
            Some(z_matrix[0] + z_matrix[3] - z_matrix[1] - z_matrix[2])
        } else {
            None
        };

        let y_matrix = invert_small_complex(np, &z_matrix).map_err(|source| SolverError::Linear {
            freq_hz,
            source,
        })?;
        let s_matrix = z_to_s(np, &z_matrix, self.config.z0_ohm).map_err(|source| {
            SolverError::Linear { freq_hz, source }
        })?;

        Ok(FreqPointResult {
            freq_hz,
            n_ports: np,
            z_matrix,
            y_matrix,
            s_matrix,
            z_diff,
        })
    }

    pub fn sweep(&self, freqs_hz: &[f64]) -> Result<Vec<FreqPointResult>, SolverError> {
        for &f in freqs_hz {
            self.greens
                .check_freq_range(f)
                .map_err(|e| SolverError::FrequencyOutOfRange(e.to_string()))?;
        }
        freqs_hz.iter().map(|&f| self.solve_freq(f)).collect()
    }
}

/// Convert `n x n` Z-matrix [Ohm] to S-matrix with real reference impedance `z0_ohm`.
pub fn z_to_s(n: usize, z: &[C64], z0_ohm: f64) -> Result<Vec<C64>, LinearError> {
    let z0 = C64::from_real(z0_ohm);
    let mut z_plus = z.to_vec();
    let mut z_minus = z.to_vec();
    for i in 0..n {
        z_plus[i * n + i] += z0;
        z_minus[i * n + i] -= z0;
    }
    let inv_plus = invert_small_complex(n, &z_plus)?;
    let mut s = vec![C64::ZERO; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut sum = C64::ZERO;
            for k in 0..n {
                sum += z_minus[i * n + k] * inv_plus[k * n + j];
            }
            s[i * n + j] = sum;
        }
    }
    Ok(s)
}

/// Compute exact equipotential Maxwell capacitance matrix `C` [F] between conductor node groups
/// using the full panel-level potential matrix `P_panel`.
pub fn solve_group_capacitance(
    mesh: &PeecMesh,
    groups: &[Vec<usize>],
    greens: &GreensModel,
) -> Result<Vec<f64>, LinearError> {
    let panels = &mesh.panels;
    let n_pan = panels.len();
    let p_panel = assemble_panel_potential_matrix(panels, 0.0, greens);
    let p_real: Vec<f64> = p_panel.iter().map(|c| c.re).collect();
    let ng = groups.len();

    let mut node_group: Vec<Option<usize>> = vec![None; mesh.nodes.len()];
    for (gi, g) in groups.iter().enumerate() {
        for &nid in g {
            node_group[nid] = Some(gi);
        }
    }

    let mut c_mat = vec![0.0_f64; ng * ng];
    for col in 0..ng {
        let mut v_rhs = vec![0.0_f64; n_pan];
        for (pi, panel) in panels.iter().enumerate() {
            if node_group[panel.node_id] == Some(col) {
                v_rhs[pi] = 1.0;
            }
        }
        let q = solve_real_lu(n_pan, p_real.clone(), &v_rhs)?;
        for (pi, panel) in panels.iter().enumerate() {
            if let Some(row) = node_group[panel.node_id] {
                c_mat[row * ng + col] += q[pi];
            }
        }
    }
    Ok(c_mat)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_min_passivity_eig_catches_non_passive_matrix() {
        let s_mat = vec![
            C64::new(0.6, 0.0), C64::new(0.0, 0.6),
            C64::new(0.0, -0.6), C64::new(0.6, 0.0),
        ];
        let pt = FreqPointResult { freq_hz: 1e9, n_ports: 2, z_matrix: vec![C64::ZERO; 4], y_matrix: vec![C64::ZERO; 4], s_matrix: s_mat, z_diff: None };
        assert!((pt.passivity_margin_col(0) - 0.28).abs() < 1e-12);
        assert!((pt.min_passivity_eig() - (-0.44)).abs() < 1e-12);
    }
}
