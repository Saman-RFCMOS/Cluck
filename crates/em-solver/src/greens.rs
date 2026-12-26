//! CLKG v1 stratified Green's function LUT loader & interpolator.

use crate::complex::{C64, C0};
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum GreensError {
    #[error("failed to read Green's LUT file: {0}")]
    Io(#[from] std::io::Error),
    #[error("invalid CLKG magic bytes")]
    InvalidMagic,
    #[error("unsupported CLKG version {0} (expected 1)")]
    UnsupportedVersion(u32),
    #[error("truncated CLKG buffer: expected {expected} bytes, got {got}")]
    Truncated { expected: usize, got: usize },
    #[error("non-finite value detected in CLKG table")]
    NonFinite,
    #[error("frequency {freq_hz:.3e} Hz exceeds CLKG LUT ceiling {max_hz:.3e} Hz (supported: 0..{max_ghz:.1} GHz)")]
    FrequencyOutOfRange { freq_hz: f64, max_hz: f64, max_ghz: f64 },
}

#[derive(Debug, Clone)]
pub struct GreensLut {
    pub bottom_is_pec: bool,
    pub eps_ref: f64,
    pub z_planes_um: Vec<f64>,
    pub rho_grid_um: Vec<f64>,
    pub log_rho_grid: Vec<f64>,
    pub freq_grid_hz: Vec<f64>,
    pub log_freq_pos: Vec<f64>,
    pub conf_s_um: Vec<f64>,
    pub conf_alpha: Vec<f64>,
    /// Layout: [pair_idx][freq_idx][rho_idx] -> 4*pi*eps0 * G_V_scat [m^-1]
    gv_scat: Vec<C64>,
    /// Layout: [pair_idx][freq_idx][rho_idx] -> (4*pi/mu0) * G_A_scat [m^-1]
    ga_scat: Vec<C64>,
}

impl GreensLut {
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self, GreensError> {
        let bytes = fs::read(path)?;
        Self::from_bytes(&bytes)
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Self, GreensError> {
        if bytes.len() < 32 {
            return Err(GreensError::Truncated {
                expected: 32,
                got: bytes.len(),
            });
        }
        if &bytes[0..4] != b"CLKG" {
            return Err(GreensError::InvalidMagic);
        }
        let read_u32 = |off: usize| -> u32 {
            u32::from_le_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]])
        };
        let read_f32 = |off: usize| -> f32 {
            f32::from_le_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]])
        };

        let version = read_u32(4);
        if version != 1 {
            return Err(GreensError::UnsupportedVersion(version));
        }
        let flags = read_u32(8);
        let eps_ref = read_f32(12) as f64;
        let n_z = read_u32(16) as usize;
        let n_rho = read_u32(20) as usize;
        let n_freq = read_u32(24) as usize;
        let n_conf = read_u32(28) as usize;

        let n_pairs = n_z * (n_z + 1) / 2;
        let n_grid_f32 = n_z + n_rho + n_freq + 2 * n_conf;
        let n_table_c64 = n_pairs * n_freq * n_rho;
        let expected = 32 + 4 * n_grid_f32 + 2 * n_table_c64 * 8;
        if bytes.len() != expected {
            return Err(GreensError::Truncated {
                expected,
                got: bytes.len(),
            });
        }

        let mut off = 32usize;
        let mut read_vec = |count: usize| -> Result<Vec<f64>, GreensError> {
            let mut v = Vec::with_capacity(count);
            for _ in 0..count {
                let x = read_f32(off) as f64;
                if !x.is_finite() {
                    return Err(GreensError::NonFinite);
                }
                v.push(x);
                off += 4;
            }
            Ok(v)
        };

        let z_planes_um = read_vec(n_z)?;
        let rho_grid_um = read_vec(n_rho)?;
        let freq_grid_hz = read_vec(n_freq)?;
        let conf_s_um = read_vec(n_conf)?;
        let conf_alpha = read_vec(n_conf)?;

        let mut read_table = |count: usize| -> Result<Vec<C64>, GreensError> {
            let mut v = Vec::with_capacity(count);
            for _ in 0..count {
                let re = read_f32(off) as f64;
                let im = read_f32(off + 4) as f64;
                if !re.is_finite() || !im.is_finite() {
                    return Err(GreensError::NonFinite);
                }
                v.push(C64::new(re, im));
                off += 8;
            }
            Ok(v)
        };

        let gv_scat = read_table(n_table_c64)?;
        let ga_scat = read_table(n_table_c64)?;

        let log_rho_grid: Vec<f64> = rho_grid_um.iter().map(|&r| r.max(1e-12).ln()).collect();
        let log_freq_pos: Vec<f64> = freq_grid_hz
            .iter()
            .skip(1)
            .map(|&f| f.max(1e-6).ln())
            .collect();

        Ok(Self {
            bottom_is_pec: (flags & 1) != 0,
            eps_ref,
            z_planes_um,
            rho_grid_um,
            log_rho_grid,
            freq_grid_hz,
            log_freq_pos,
            conf_s_um,
            conf_alpha,
            gv_scat,
            ga_scat,
        })
    }

    #[inline]
    fn pair_idx(&self, i: usize, j: usize) -> usize {
        let n_z = self.z_planes_um.len();
        let (lo, hi) = if i <= j { (i, j) } else { (j, i) };
        lo * (2 * n_z - lo + 1) / 2 + (hi - lo)
    }

    #[inline]
    fn bracket(grid: &[f64], val: f64) -> (usize, usize, f64) {
        let n = grid.len();
        if n <= 1 || val <= grid[0] {
            return (0, 0, 0.0);
        }
        if val >= grid[n - 1] {
            return (n - 1, n - 1, 0.0);
        }
        let hi = grid.partition_point(|&g| g < val);
        let lo = hi - 1;
        let t = (val - grid[lo]) / (grid[hi] - grid[lo]);
        (lo, hi, t)
    }

    #[inline]
    fn freq_bracket(&self, freq_hz: f64) -> (usize, usize, f64) {
        let n = self.freq_grid_hz.len();
        if n <= 1 || freq_hz <= 0.0 {
            return (0, 0, 0.0);
        }
        if freq_hz >= self.freq_grid_hz[n - 1] {
            return (n - 1, n - 1, 0.0);
        }
        if freq_hz < self.freq_grid_hz[1] {
            let t = freq_hz / self.freq_grid_hz[1];
            return (0, 1, t);
        }
        let (lo_p, hi_p, t) = Self::bracket(&self.log_freq_pos, freq_hz.ln());
        (lo_p + 1, hi_p + 1, t)
    }

    /// Lowest frequency [Hz] stored in this LUT.
    pub fn f_min_hz(&self) -> f64 {
        self.freq_grid_hz.first().copied().unwrap_or(0.0)
    }

    /// Highest frequency [Hz] stored in this LUT (no silent clamping past this ceiling).
    pub fn f_max_hz(&self) -> f64 {
        self.freq_grid_hz.last().copied().unwrap_or(0.0)
    }

    /// Validate `freq_hz` lies within the table's supported band (allows float32 header rounding).
    pub fn check_freq_range(&self, freq_hz: f64) -> Result<(), GreensError> {
        let max_hz = self.f_max_hz();
        if !freq_hz.is_finite() || freq_hz < 0.0 || (max_hz > 0.0 && freq_hz > max_hz * (1.0 + 1e-5)) {
            return Err(GreensError::FrequencyOutOfRange {
                freq_hz,
                max_hz,
                max_ghz: max_hz * 1e-9,
            });
        }
        Ok(())
    }

    #[inline]
    fn rho_bracket(&self, rho_um: f64) -> (usize, usize, f64) {
        let r = rho_um.max(0.0);
        let (lo, hi, t_lin) = Self::bracket(&self.rho_grid_um, r);
        if lo == hi {
            return (lo, hi, 0.0);
        }
        let r0 = self.rho_grid_um[lo];
        let r1 = self.rho_grid_um[hi];
        // Hybrid grid: use linear rho in the uniform far-field tail (avoids curved phase interp)
        // and log rho in the near field where 1/rho varies rapidly across decades.
        if r0 > 0.0 && r1 <= 1.15 * r0 {
            (lo, hi, t_lin)
        } else {
            let t_log = (r.max(1e-12).ln() - self.log_rho_grid[lo])
                / (self.log_rho_grid[hi] - self.log_rho_grid[lo]);
            (lo, hi, t_log.clamp(0.0, 1.0))
        }
    }

    fn interp_table(&self, table: &[C64], z_a_um: f64, z_b_um: f64, rho_um: f64, freq_hz: f64) -> C64 {
        let (ia0, ia1, ta) = Self::bracket(&self.z_planes_um, z_a_um);
        let (ib0, ib1, tb) = Self::bracket(&self.z_planes_um, z_b_um);
        let (if0, if1, tf) = self.freq_bracket(freq_hz);
        let (ir0, ir1, tr) = self.rho_bracket(rho_um);
        let n_f = self.freq_grid_hz.len();
        let n_r = self.rho_grid_um.len();

        let sample_pair = |ia: usize, ib: usize| -> C64 {
            let p = self.pair_idx(ia, ib);
            let base = p * n_f * n_r;
            let row0 = base + if0 * n_r;
            let row1 = base + if1 * n_r;

            let v00 = table[row0 + ir0];
            let v01 = table[row0 + ir1];
            let v10 = table[row1 + ir0];
            let v11 = table[row1 + ir1];

            let c0 = v00 + (v01 - v00).scale(tr);
            let c1 = v10 + (v11 - v10).scale(tr);
            c0 + (c1 - c0).scale(tf)
        };

        let s00 = sample_pair(ia0, ib0);
        let s01 = sample_pair(ia0, ib1);
        let s10 = sample_pair(ia1, ib0);
        let s11 = sample_pair(ia1, ib1);

        let a0 = s00 + (s01 - s00).scale(tb);
        let a1 = s10 + (s11 - s10).scale(tb);
        a0 + (a1 - a0).scale(ta)
    }

    /// Interpolated normalized scattered scalar potential `4*pi*eps0 * G_V_scat` [m^-1].
    pub fn gv_scat(&self, z_a_um: f64, z_b_um: f64, rho_um: f64, freq_hz: f64) -> C64 {
        self.interp_table(&self.gv_scat, z_a_um, z_b_um, rho_um, freq_hz)
    }

    /// Interpolated normalized scattered TE vector potential `(4*pi/mu0) * G_A_scat` [m^-1].
    pub fn ga_scat(&self, z_a_um: f64, z_b_um: f64, rho_um: f64, freq_hz: f64) -> C64 {
        self.interp_table(&self.ga_scat, z_a_um, z_b_um, rho_um, freq_hz)
    }

    /// Conformal passivation scaling factor `alpha_conf = C_m_conf / C_m_planar` for TM2 gaps.
    pub fn conformal_alpha(&self, gap_um: f64) -> f64 {
        let (lo, hi, t) = Self::bracket(&self.conf_s_um, gap_um);
        self.conf_alpha[lo] + (self.conf_alpha[hi] - self.conf_alpha[lo]) * t
    }
}

#[derive(Debug, Clone)]
pub enum GreensModel {
    /// Homogeneous unbounded medium with constant `eps_r` (used for Tier 1 analytical tests).
    Homogeneous { eps_r: f64 },
    /// Stratified IHP SG13G2 stackup backed by precomputed `CLKG v1` table.
    Stratified(Box<GreensLut>),
}

impl GreensModel {
    pub fn eps_ref(&self) -> f64 {
        match self {
            Self::Homogeneous { eps_r } => *eps_r,
            Self::Stratified(lut) => lut.eps_ref,
        }
    }

    pub fn k_ref(&self, freq_hz: f64) -> f64 {
        (2.0 * PI * freq_hz / C0) * self.eps_ref().sqrt()
    }

    pub fn f_max_hz(&self) -> f64 {
        match self {
            Self::Homogeneous { .. } => f64::INFINITY,
            Self::Stratified(lut) => lut.f_max_hz(),
        }
    }

    pub fn check_freq_range(&self, freq_hz: f64) -> Result<(), GreensError> {
        match self {
            Self::Homogeneous { .. } => {
                if !freq_hz.is_finite() || freq_hz < 0.0 {
                    return Err(GreensError::FrequencyOutOfRange {
                        freq_hz,
                        max_hz: f64::INFINITY,
                        max_ghz: f64::INFINITY,
                    });
                }
                Ok(())
            }
            Self::Stratified(lut) => lut.check_freq_range(freq_hz),
        }
    }

    pub fn gv_scat(&self, z_a_um: f64, z_b_um: f64, rho_um: f64, freq_hz: f64) -> C64 {
        match self {
            Self::Homogeneous { .. } => C64::ZERO,
            Self::Stratified(lut) => lut.gv_scat(z_a_um, z_b_um, rho_um, freq_hz),
        }
    }

    pub fn ga_scat(&self, z_a_um: f64, z_b_um: f64, rho_um: f64, freq_hz: f64) -> C64 {
        match self {
            Self::Homogeneous { .. } => C64::ZERO,
            Self::Stratified(lut) => lut.ga_scat(z_a_um, z_b_um, rho_um, freq_hz),
        }
    }
}
