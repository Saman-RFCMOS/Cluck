//! DRC-bounded parametric geometry descriptors for multi-port SG13G2 passives.
//! These structs define both the Step 2 benchmark builders and the continuous
//! optimization vector theta used by Step 3's adjoint optimization loop.

use serde::{Deserialize, Serialize};

/// SG13G2 minimum conductor width/space limits used for geometry legality checks [um].
pub const SG13G2_TM2_MIN_W_UM: f64 = 2.0;
pub const SG13G2_TM2_MIN_S_UM: f64 = 2.0;
pub const SG13G2_TM1_MIN_W_UM: f64 = 1.64;
pub const SG13G2_TM1_MIN_S_UM: f64 = 1.64;
/// Minimum pad width to house at least a 2x2 TopVia2 array (0.9 um via, 1.06 um space).
pub const SG13G2_VIA2X2_MIN_W_UM: f64 = 4.0;

#[inline]
pub(crate) fn inner_oct_chamfer_um(c_outer_um: f64, pitch_um: f64) -> f64 {
    // Keep 45-degree diagonal spacing equal to orthogonal pitch:
    // c_inner = c_outer - pitch * (2 - sqrt(2)).
    (c_outer_um - pitch_um * (2.0 - std::f64::consts::SQRT_2)).max(0.0)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IndCtParams {
    /// Outer diameter edge-to-edge on TopMetal2 [um].
    pub outer_d_um: f64,
    /// Spiral trace width on TopMetal2 [um].
    pub w_um: f64,
    /// Turn-to-turn edge spacing [um].
    pub s_um: f64,
    /// TopMetal1 underpass & center-tap lead width [um].
    pub underpass_w_um: f64,
    /// Edge-to-edge gap between P+ and P- bottom feed traces [um].
    pub feed_gap_um: f64,
    /// Straight feed extension length beyond outer ring centerline [um].
    pub lead_len_um: f64,
    /// Outer octagon corner chamfer [um].
    pub chamfer_um: f64,
    /// Half-width of the symmetric top crossover between TM1 and TM2 [um].
    pub xover_half_um: f64,
}

impl Default for IndCtParams {
    fn default() -> Self {
        Self {
            outer_d_um: 240.0,
            w_um: 10.0,
            s_um: 6.0,
            underpass_w_um: 10.0,
            feed_gap_um: 26.0,
            lead_len_um: 30.0,
            chamfer_um: 30.0,
            xover_half_um: 32.0,
        }
    }
}

impl IndCtParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.w_um < SG13G2_VIA2X2_MIN_W_UM {
            return Err(format!("ind_ct w_um={} must be >= {} um", self.w_um, SG13G2_VIA2X2_MIN_W_UM));
        }
        if self.underpass_w_um < SG13G2_VIA2X2_MIN_W_UM {
            return Err(format!(
                "ind_ct underpass_w_um={} must be >= {} um",
                self.underpass_w_um, SG13G2_VIA2X2_MIN_W_UM
            ));
        }
        if self.s_um < SG13G2_TM2_MIN_S_UM {
            return Err(format!("ind_ct s_um={} must be >= {} um", self.s_um, SG13G2_TM2_MIN_S_UM));
        }
        if self.lead_len_um < 12.0 {
            return Err("ind_ct lead_len_um must be >= 12 um".to_string());
        }
        if self.feed_gap_um < self.underpass_w_um + 2.0 * SG13G2_TM1_MIN_S_UM {
            return Err("ind_ct feed_gap_um too narrow for center-tap lead clearance".to_string());
        }
        let r1 = 0.5 * (self.outer_d_um - self.w_um);
        let pitch = self.w_um + self.s_um;
        let r2 = r1 - pitch;
        if r2 <= 25.0 {
            return Err("ind_ct outer_d_um too small for 2 turns".to_string());
        }
        let c1 = self.chamfer_um.clamp(0.0, 0.42 * r1);
        let c2 = inner_oct_chamfer_um(c1, pitch);
        let flat_inner = r2 - c2;
        if self.xover_half_um <= 0.5 * self.w_um + SG13G2_TM2_MIN_S_UM {
            return Err("ind_ct xover_half_um too small for top crossover gap".to_string());
        }
        if self.xover_half_um + 0.5 * self.w_um > flat_inner {
            return Err("ind_ct xover_half_um extends beyond flat inner top edge".to_string());
        }
        let xf = 0.5 * (self.feed_gap_um + self.w_um);
        if xf + 0.5 * self.w_um > r1 - c1 {
            return Err("ind_ct feed_gap_um extends beyond flat outer bottom edge".to_string());
        }
        // Check perpendicular clearance between TM2 overpass diagonal and (-xc, r1) landing pad.
        let dx = 2.0 * self.xover_half_um;
        let dy = pitch;
        let perp_cc = (dx * dy) / dx.hypot(dy);
        if perp_cc - self.w_um < SG13G2_TM2_MIN_S_UM {
            return Err("ind_ct TM2 crossover diagonal violates TM2 spacing".to_string());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct XfmrPlanarParams {
    /// Outer diameter of primary ring edge-to-edge on TopMetal2 [um].
    pub outer_d_um: f64,
    /// Primary ring width on TopMetal2 [um].
    pub w_p_um: f64,
    /// Secondary ring width on TopMetal2 [um].
    pub w_s_um: f64,
    /// Primary-to-secondary edge-to-edge spacing [um].
    pub s_um: f64,
    /// Primary feed edge-to-edge gap [um].
    pub feed_gap_p_um: f64,
    /// Secondary feed edge-to-edge gap [um].
    pub feed_gap_s_um: f64,
    /// Straight feed extension length beyond primary centerline [um].
    pub lead_len_um: f64,
    /// Outer octagon corner chamfer [um].
    pub chamfer_um: f64,
}

impl Default for XfmrPlanarParams {
    fn default() -> Self {
        Self {
            outer_d_um: 220.0,
            w_p_um: 10.0,
            w_s_um: 10.0,
            s_um: 4.0,
            feed_gap_p_um: 20.0,
            feed_gap_s_um: 20.0,
            lead_len_um: 30.0,
            chamfer_um: 28.0,
        }
    }
}

impl XfmrPlanarParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.w_p_um < SG13G2_TM2_MIN_W_UM {
            return Err("xfmr_planar w_p_um below TM2 min width".to_string());
        }
        if self.w_s_um < SG13G2_VIA2X2_MIN_W_UM {
            return Err("xfmr_planar w_s_um must be >= 4.0 um for TopVia2 exit".to_string());
        }
        if self.s_um < SG13G2_TM2_MIN_S_UM {
            return Err("xfmr_planar s_um below TM2 min spacing".to_string());
        }
        if self.feed_gap_p_um < SG13G2_TM2_MIN_S_UM || self.feed_gap_s_um < SG13G2_TM1_MIN_S_UM {
            return Err("xfmr_planar feed gap below minimum spacing".to_string());
        }
        if self.lead_len_um < 12.0 {
            return Err("xfmr_planar lead_len_um must be >= 12 um".to_string());
        }
        let r1 = 0.5 * (self.outer_d_um - self.w_p_um);
        let pitch = 0.5 * (self.w_p_um + self.w_s_um) + self.s_um;
        let r2 = r1 - pitch;
        if r2 <= 25.0 {
            return Err("xfmr_planar outer_d_um too small for concentric primary/secondary".to_string());
        }
        let c1 = self.chamfer_um.clamp(0.0, 0.42 * r1);
        let c2 = inner_oct_chamfer_um(c1, pitch);
        let xfp = 0.5 * (self.feed_gap_p_um + self.w_p_um);
        let xfs = 0.5 * (self.feed_gap_s_um + self.w_s_um);
        if xfp + 0.5 * self.w_p_um > r1 - c1 || xfs + 0.5 * self.w_s_um > r2 - c2 {
            return Err("xfmr_planar feed gap exceeds flat octagon edge".to_string());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct XfmrStackedParams {
    /// Outer diameter of TopMetal2 primary ring edge-to-edge [um].
    pub outer_d_um: f64,
    /// Primary trace width on TopMetal2 [um].
    pub w_p_um: f64,
    /// Secondary trace width on TopMetal1 [um].
    pub w_s_um: f64,
    /// Inward radial offset of TM1 secondary centerline relative to TM2 primary [um].
    pub radial_offset_um: f64,
    /// Primary feed edge-to-edge gap [um].
    pub feed_gap_p_um: f64,
    /// Secondary feed edge-to-edge gap [um].
    pub feed_gap_s_um: f64,
    /// Straight feed extension length beyond primary centerline [um].
    pub lead_len_um: f64,
    /// Outer octagon corner chamfer [um].
    pub chamfer_um: f64,
}

impl Default for XfmrStackedParams {
    fn default() -> Self {
        Self {
            outer_d_um: 200.0,
            w_p_um: 10.0,
            w_s_um: 10.0,
            radial_offset_um: 0.0,
            feed_gap_p_um: 20.0,
            feed_gap_s_um: 20.0,
            lead_len_um: 30.0,
            chamfer_um: 25.0,
        }
    }
}

impl XfmrStackedParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.w_p_um < SG13G2_TM2_MIN_W_UM || self.w_s_um < SG13G2_TM1_MIN_W_UM {
            return Err("xfmr_stacked trace width below SG13G2 minimum".to_string());
        }
        if self.radial_offset_um < 0.0 {
            return Err("xfmr_stacked radial_offset_um must be >= 0".to_string());
        }
        if self.feed_gap_p_um < SG13G2_TM2_MIN_S_UM || self.feed_gap_s_um < SG13G2_TM1_MIN_S_UM {
            return Err("xfmr_stacked feed gap below minimum spacing".to_string());
        }
        if self.lead_len_um < 12.0 {
            return Err("xfmr_stacked lead_len_um must be >= 12 um".to_string());
        }
        let rp = 0.5 * (self.outer_d_um - self.w_p_um);
        let rs = rp - self.radial_offset_um;
        if rs <= 25.0 {
            return Err("xfmr_stacked secondary radius too small".to_string());
        }
        let cp = self.chamfer_um.clamp(0.0, 0.42 * rp);
        let cs = inner_oct_chamfer_um(cp, self.radial_offset_um);
        let xfp = 0.5 * (self.feed_gap_p_um + self.w_p_um);
        let xfs = 0.5 * (self.feed_gap_s_um + self.w_s_um);
        if xfp + 0.5 * self.w_p_um > rp - cp || xfs + 0.5 * self.w_s_um > rs - cs {
            return Err("xfmr_stacked feed gap exceeds flat octagon edge".to_string());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BalunParams {
    /// Outer diameter of TopMetal2 primary ring edge-to-edge [um].
    pub outer_d_um: f64,
    /// Primary trace width on TopMetal2 [um].
    pub w_p_um: f64,
    /// Secondary trace width on TopMetal1 [um].
    pub w_s_um: f64,
    /// Inward radial offset of TM1 secondary centerline [um].
    pub radial_offset_um: f64,
    /// Lateral shift of secondary balanced exit opening (+x/-x) for balance tuning [um].
    pub tap_offset_um: f64,
    /// Primary feed edge-to-edge gap [um].
    pub feed_gap_p_um: f64,
    /// Secondary feed edge-to-edge gap [um].
    pub feed_gap_s_um: f64,
    /// Straight feed extension length beyond primary centerline [um].
    pub lead_len_um: f64,
    /// Outer octagon corner chamfer [um].
    pub chamfer_um: f64,
}

impl Default for BalunParams {
    fn default() -> Self {
        Self {
            outer_d_um: 192.0,
            w_p_um: 12.0,
            w_s_um: 10.0,
            radial_offset_um: 2.0,
            tap_offset_um: 0.0,
            feed_gap_p_um: 20.0,
            feed_gap_s_um: 20.0,
            lead_len_um: 30.0,
            chamfer_um: 24.0,
        }
    }
}

impl BalunParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.w_p_um < SG13G2_TM2_MIN_W_UM || self.w_s_um < SG13G2_TM1_MIN_W_UM {
            return Err("balun trace width below SG13G2 minimum".to_string());
        }
        if self.radial_offset_um < 0.0 {
            return Err("balun radial_offset_um must be >= 0".to_string());
        }
        if self.feed_gap_p_um < SG13G2_TM2_MIN_S_UM || self.feed_gap_s_um < SG13G2_TM1_MIN_S_UM {
            return Err("balun feed gap below minimum spacing".to_string());
        }
        if self.lead_len_um < 12.0 {
            return Err("balun lead_len_um must be >= 12 um".to_string());
        }
        let rp = 0.5 * (self.outer_d_um - self.w_p_um);
        let rs = rp - self.radial_offset_um;
        if rs <= 25.0 {
            return Err("balun secondary radius too small".to_string());
        }
        let cp = self.chamfer_um.clamp(0.0, 0.42 * rp);
        let cs = inner_oct_chamfer_um(cp, self.radial_offset_um);
        let xfp = 0.5 * (self.feed_gap_p_um + self.w_p_um);
        let xfs = 0.5 * (self.feed_gap_s_um + self.w_s_um);
        let s_left = self.tap_offset_um - xfs - 0.5 * self.w_s_um;
        let s_right = self.tap_offset_um + xfs + 0.5 * self.w_s_um;
        if xfp + 0.5 * self.w_p_um > rp - cp {
            return Err("balun primary feed gap exceeds flat octagon edge".to_string());
        }
        if s_left < -(rs - cs) || s_right > (rs - cs) {
            return Err("balun secondary opening + tap_offset_um exceeds flat octagon edge".to_string());
        }
        Ok(())
    }
}
