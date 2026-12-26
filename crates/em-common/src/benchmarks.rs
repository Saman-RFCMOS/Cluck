//! Unified IHP SG13G2 GDS-II generators for 2-port and multi-port passives:
//! `bar`, `ind1t`, `ind2t`, `txline`, `ind_ct`, `xfmr_planar`, `xfmr_stacked`, `balun`.

use crate::params::{
    inner_oct_chamfer_um, BalunParams, IndCtParams, XfmrPlanarParams, XfmrStackedParams,
};
use gds_io::GdsWriter;

const TM2: i16 = 134;
const TM1: i16 = 126;
const TOP_VIA2: i16 = 133;
const PORT_BASE: i16 = 200; // Port N -> GDS layer 200 + N (201..=249)
const PORT_STRIP_NM: i32 = 5_000;

#[inline]
fn nm(um: f64) -> i32 {
    (um * 1_000.0).round() as i32
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StructureRole {
    /// 2-port inductor / transmission line / bar.
    TwoPort,
    /// 3-port center-tapped inductor (201=P+, 202=P-, 203=CT).
    CenterTappedInductor,
    /// 4-port differential transformer (201/202=primary, 203/204=secondary).
    Transformer,
    /// 4-port balun operated as 3-port by shorting port 2 (201=SE pri, 202=GND ref, 203/204=diff sec).
    Balun,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BenchmarkKind {
    Bar,
    Ind1t,
    Ind2t,
    Txline,
    IndCt,
    XfmrPlanar,
    XfmrStacked,
    Balun,
}

impl BenchmarkKind {
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "bar" => Some(Self::Bar),
            "ind1t" => Some(Self::Ind1t),
            "ind2t" => Some(Self::Ind2t),
            "txline" => Some(Self::Txline),
            "ind_ct" | "indct" => Some(Self::IndCt),
            "xfmr_planar" | "xfmr-planar" => Some(Self::XfmrPlanar),
            "xfmr_stacked" | "xfmr-stacked" => Some(Self::XfmrStacked),
            "balun" => Some(Self::Balun),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Bar => "bar",
            Self::Ind1t => "ind1t",
            Self::Ind2t => "ind2t",
            Self::Txline => "txline",
            Self::IndCt => "ind_ct",
            Self::XfmrPlanar => "xfmr_planar",
            Self::XfmrStacked => "xfmr_stacked",
            Self::Balun => "balun",
        }
    }

    pub fn role(self) -> StructureRole {
        match self {
            Self::Bar | Self::Ind1t | Self::Ind2t | Self::Txline => StructureRole::TwoPort,
            Self::IndCt => StructureRole::CenterTappedInductor,
            Self::XfmrPlanar | Self::XfmrStacked => StructureRole::Transformer,
            Self::Balun => StructureRole::Balun,
        }
    }

    pub fn n_ports(self) -> usize {
        match self {
            Self::Bar | Self::Ind1t | Self::Ind2t | Self::Txline => 2,
            Self::IndCt => 3,
            Self::XfmrPlanar | Self::XfmrStacked | Self::Balun => 4,
        }
    }

    pub fn default_max_cell_um(self) -> f64 {
        match self {
            Self::Bar => 25.0,
            Self::Ind1t => 30.0,
            Self::Ind2t => 45.0,
            Self::Txline => 30.0,
            Self::IndCt => 55.0,
            Self::XfmrPlanar => 50.0,
            Self::XfmrStacked => 50.0,
            Self::Balun => 50.0,
        }
    }

    pub fn all() -> [Self; 8] {
        [
            Self::Bar,
            Self::Ind1t,
            Self::Ind2t,
            Self::Txline,
            Self::IndCt,
            Self::XfmrPlanar,
            Self::XfmrStacked,
            Self::Balun,
        ]
    }
}

fn via_array_dim(min_pad_um: f64) -> i32 {
    if min_pad_um >= 8.0 {
        4
    } else if min_pad_um >= 6.0 {
        3
    } else {
        2
    }
}

fn emit_topvia2_cell(w: &mut GdsWriter, name: &str, n: i32) {
    let via_sz = 900;
    let pitch = 1_960;
    let total = (n - 1) * pitch + via_sz;
    let start = -total / 2;
    w.begin_cell(name);
    for ix in 0..n {
        for iy in 0..n {
            let x0 = start + ix * pitch;
            let y0 = start + iy * pitch;
            w.add_rect(TOP_VIA2, 0, x0, y0, x0 + via_sz, y0 + via_sz);
        }
    }
    w.end_cell();
}

fn add_square_pad(w: &mut GdsWriter, layer: i16, cx: i32, cy: i32, width: i32) {
    let hw = width / 2;
    w.add_rect(layer, 0, cx - hw, cy - hw, cx + hw, cy + hw);
}

fn add_port_y_end(w: &mut GdsWriter, port_num: i16, cx: i32, y_end: i32, width: i32, at_bottom: bool) {
    let hw = width / 2;
    let layer = PORT_BASE + port_num;
    if at_bottom {
        w.add_rect(layer, 0, cx - hw, y_end, cx + hw, y_end + PORT_STRIP_NM);
    } else {
        w.add_rect(layer, 0, cx - hw, y_end - PORT_STRIP_NM, cx + hw, y_end);
    }
}

/// 200 x 10 x 3 um TopMetal2 straight bar.
pub fn build_bar_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_BAR", 1e-3, 1e-9);
    w.begin_cell("BAR");
    w.add_rect(TM2, 0, 0, 0, 200_000, 10_000);
    w.add_rect(PORT_BASE + 1, 0, 0, 0, 2_000, 10_000);
    w.add_rect(PORT_BASE + 2, 0, 198_000, 0, 200_000, 10_000);
    w.end_cell();
    w.finish()
}

/// 1-turn octagonal TopMetal2 inductor with TM1 leads and 4x4 TopVia2 arrays.
pub fn build_ind1t_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_IND1T", 1e-3, 1e-9);
    emit_topvia2_cell(&mut w, "VIA4X4", 4);
    w.begin_cell("IND_1T");
    w.add_path(
        TM2,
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
    w.add_rect(TM2, 0, -25_000, -105_000, -15_000, -95_000);
    w.add_rect(TM2, 0, 15_000, -105_000, 25_000, -95_000);
    w.add_rect(TM1, 0, -25_000, -135_000, -15_000, -95_000);
    w.add_rect(TM1, 0, 15_000, -135_000, 25_000, -95_000);
    w.add_sref("VIA4X4", false, 1.0, 0.0, -20_000, -100_000);
    w.add_sref("VIA4X4", false, 1.0, 0.0, 20_000, -100_000);
    w.add_rect(PORT_BASE + 1, 0, -25_000, -135_000, -15_000, -130_000);
    w.add_rect(PORT_BASE + 2, 0, 15_000, -135_000, 25_000, -130_000);
    w.end_cell();
    w.finish()
}

/// 2-turn octagonal TopMetal2 spiral inductor (OD = 220 um, W = 10 um, S = 6 um)
/// with TopMetal1 underpass crossing beneath outer turn and 4x4 TopVia2 arrays.
pub fn build_ind2t_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_IND2T", 1e-3, 1e-9);
    emit_topvia2_cell(&mut w, "VIA4X4", 4);
    w.begin_cell("IND_2T");
    w.add_path(
        TM2,
        0,
        0,
        10_000,
        &[
            // Outer turn (R = 105 um, 25 um chamfer)
            (-20_000, -105_000),
            (-80_000, -105_000),
            (-105_000, -80_000),
            (-105_000, 80_000),
            (-80_000, 105_000),
            (80_000, 105_000),
            (105_000, 80_000),
            (105_000, -80_000),
            (80_000, -105_000),
            (18_000, -105_000),
            // Centered 45-deg transition at x = +10 um (midpoint of feed legs at x = -20 and +40)
            // into inner turn (R = 89 um, 19 um chamfer, 6 um gap)
            (2_000, -89_000),
            (-70_000, -89_000),
            (-89_000, -70_000),
            (-89_000, 70_000),
            (-70_000, 89_000),
            (70_000, 89_000),
            (89_000, 70_000),
            (89_000, -70_000),
            (70_000, -89_000),
            (40_000, -89_000),
        ],
    );
    // Landing pads on TopMetal2
    w.add_rect(TM2, 0, -25_000, -110_000, -15_000, -100_000);
    w.add_rect(TM2, 0, 35_000, -94_000, 45_000, -84_000);
    // Port 1 lead & Port 2 underpass on TopMetal1 (passes beneath outer turn at y = -105 um)
    w.add_rect(TM1, 0, -25_000, -135_000, -15_000, -100_000);
    w.add_rect(TM1, 0, 35_000, -135_000, 45_000, -84_000);
    w.add_sref("VIA4X4", false, 1.0, 0.0, -20_000, -105_000);
    w.add_sref("VIA4X4", false, 1.0, 0.0, 40_000, -89_000);
    w.add_rect(PORT_BASE + 1, 0, -25_000, -135_000, -15_000, -130_000);
    w.add_rect(PORT_BASE + 2, 0, 35_000, -135_000, 45_000, -130_000);
    w.end_cell();
    w.finish()
}

/// 200 um differential TopMetal2 shorted U-stub (W = 10 um, edge gap S = 6 um).
pub fn build_txline_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_TXLINE", 1e-3, 1e-9);
    w.begin_cell("TXLINE_DIFF_STUB");
    w.add_path(
        TM2,
        0,
        0,
        10_000,
        &[
            (0, -8_000),
            (200_000, -8_000),
            (200_000, 8_000),
            (0, 8_000),
        ],
    );
    w.add_rect(PORT_BASE + 1, 0, 0, -13_000, 2_000, -3_000);
    w.add_rect(PORT_BASE + 2, 0, 0, 3_000, 2_000, 13_000);
    w.end_cell();
    w.finish()
}

/// Parametric 3-port symmetric center-tapped 2-turn octagonal inductor.
/// Ports: 201 (P+), 202 (P-), 203 (CT on TopMetal1 centered between P+ and P-).
pub fn build_ind_ct_gds(p: &IndCtParams) -> Result<Vec<u8>, String> {
    p.validate()?;
    let r1_um = 0.5 * (p.outer_d_um - p.w_um);
    let pitch_um = p.w_um + p.s_um;
    let r2_um = r1_um - pitch_um;
    let c1_um = p.chamfer_um.clamp(0.0, 0.42 * r1_um);
    let c2_um = inner_oct_chamfer_um(c1_um, pitch_um);
    let xf_um = 0.5 * (p.feed_gap_um + p.w_um);
    let xc_um = p.xover_half_um;

    let r1 = nm(r1_um);
    let r2 = nm(r2_um);
    let c1 = nm(c1_um);
    let c2 = nm(c2_um);
    let xf = nm(xf_um);
    let xc = nm(xc_um);
    let lead = nm(p.lead_len_um);
    let w_nm = nm(p.w_um);
    let wu_nm = nm(p.underpass_w_um);
    let y_bot = -(r1 + lead);

    let via_dim = via_array_dim(p.w_um.min(p.underpass_w_um));
    let mut w = GdsWriter::new("SG13G2_IND_CT", 1e-3, 1e-9);
    emit_topvia2_cell(&mut w, "VIA_CT", via_dim);
    w.begin_cell("IND_CT");

    // Outer left half (P+ to top-left crossover)
    w.add_path(
        TM2,
        0,
        0,
        w_nm,
        &[
            (-xf, y_bot),
            (-xf, -r1),
            (-(r1 - c1), -r1),
            (-r1, -(r1 - c1)),
            (-r1, r1 - c1),
            (-(r1 - c1), r1),
            (-xc, r1),
        ],
    );
    // Outer right half (P- to top-right crossover)
    w.add_path(
        TM2,
        0,
        0,
        w_nm,
        &[
            (xf, y_bot),
            (xf, -r1),
            (r1 - c1, -r1),
            (r1, -(r1 - c1)),
            (r1, r1 - c1),
            (r1 - c1, r1),
            (xc, r1),
        ],
    );
    // Inner left half (top-left inner to bottom midpoint CT)
    w.add_path(
        TM2,
        0,
        0,
        w_nm,
        &[
            (-xc, r2),
            (-(r2 - c2), r2),
            (-r2, r2 - c2),
            (-r2, -(r2 - c2)),
            (-(r2 - c2), -r2),
            (0, -r2),
        ],
    );
    // Inner right half (top-right inner to bottom midpoint CT)
    w.add_path(
        TM2,
        0,
        0,
        w_nm,
        &[
            (xc, r2),
            (r2 - c2, r2),
            (r2, r2 - c2),
            (r2, -(r2 - c2)),
            (r2 - c2, -r2),
            (0, -r2),
        ],
    );

    // Feed corner pads
    add_square_pad(&mut w, TM2, -xf, -r1, w_nm);
    add_square_pad(&mut w, TM2, xf, -r1, w_nm);

    // Top symmetric crossover: TM2 overpass (+xc, r1) -> (-xc, r2); TM1 underpass (-xc, r1) -> (+xc, r2)
    w.add_path(TM2, 0, 0, w_nm, &[(xc, r1), (-xc, r2)]);
    w.add_path(TM1, 0, 0, wu_nm, &[(-xc, r1), (xc, r2)]);
    for &(px, py) in &[(-xc, r1), (xc, r2)] {
        add_square_pad(&mut w, TM2, px, py, w_nm);
        add_square_pad(&mut w, TM1, px, py, wu_nm);
        w.add_sref("VIA_CT", false, 1.0, 0.0, px, py);
    }
    add_square_pad(&mut w, TM2, xc, r1, w_nm);
    add_square_pad(&mut w, TM2, -xc, r2, w_nm);

    // Center-tap via drop at (0, -r2) and TM1 lead exiting between P+ and P-
    add_square_pad(&mut w, TM2, 0, -r2, w_nm);
    add_square_pad(&mut w, TM1, 0, -r2, wu_nm);
    w.add_sref("VIA_CT", false, 1.0, 0.0, 0, -r2);
    w.add_path(TM1, 0, 0, wu_nm, &[(0, -r2), (0, y_bot)]);

    // Ports: 201 (P+), 202 (P-), 203 (CT)
    add_port_y_end(&mut w, 1, -xf, y_bot, w_nm, true);
    add_port_y_end(&mut w, 2, xf, y_bot, w_nm, true);
    add_port_y_end(&mut w, 3, 0, y_bot, wu_nm, true);

    w.end_cell();
    Ok(w.finish())
}

/// Parametric 4-port 1:1 planar concentric octagonal transformer on TopMetal2.
/// Ports: 201 (P+), 202 (P-) at bottom; 203 (S+ top-right), 204 (S- top-left) exiting via TM1 underpass (positive k).
pub fn build_xfmr_planar_gds(p: &XfmrPlanarParams) -> Result<Vec<u8>, String> {
    p.validate()?;
    let r1_um = 0.5 * (p.outer_d_um - p.w_p_um);
    let pitch_um = 0.5 * (p.w_p_um + p.w_s_um) + p.s_um;
    let r2_um = r1_um - pitch_um;
    let c1_um = p.chamfer_um.clamp(0.0, 0.42 * r1_um);
    let c2_um = inner_oct_chamfer_um(c1_um, pitch_um);
    let xfp = nm(0.5 * (p.feed_gap_p_um + p.w_p_um));
    let xfs = nm(0.5 * (p.feed_gap_s_um + p.w_s_um));

    let r1 = nm(r1_um);
    let r2 = nm(r2_um);
    let c1 = nm(c1_um);
    let c2 = nm(c2_um);
    let wp = nm(p.w_p_um);
    let ws = nm(p.w_s_um);
    let y_bot = -(r1 + nm(p.lead_len_um));
    let y_top = r1 + nm(p.lead_len_um);

    let via_dim = via_array_dim(p.w_s_um);
    let mut w = GdsWriter::new("SG13G2_XFMR_PLANAR", 1e-3, 1e-9);
    emit_topvia2_cell(&mut w, "VIA_SEC", via_dim);
    w.begin_cell("XFMR_PLANAR");

    // Primary outer ring (TM2, open at bottom)
    w.add_path(
        TM2,
        0,
        0,
        wp,
        &[
            (-xfp, y_bot),
            (-xfp, -r1),
            (-(r1 - c1), -r1),
            (-r1, -(r1 - c1)),
            (-r1, r1 - c1),
            (-(r1 - c1), r1),
            (r1 - c1, r1),
            (r1, r1 - c1),
            (r1, -(r1 - c1)),
            (r1 - c1, -r1),
            (xfp, -r1),
            (xfp, y_bot),
        ],
    );
    add_square_pad(&mut w, TM2, -xfp, -r1, wp);
    add_square_pad(&mut w, TM2, xfp, -r1, wp);

    // Secondary inner ring (TM2, open at top)
    w.add_path(
        TM2,
        0,
        0,
        ws,
        &[
            (-xfs, r2),
            (-(r2 - c2), r2),
            (-r2, r2 - c2),
            (-r2, -(r2 - c2)),
            (-(r2 - c2), -r2),
            (r2 - c2, -r2),
            (r2, -(r2 - c2)),
            (r2, r2 - c2),
            (r2 - c2, r2),
            (xfs, r2),
        ],
    );
    for &sx in &[-xfs, xfs] {
        add_square_pad(&mut w, TM2, sx, r2, ws);
        add_square_pad(&mut w, TM1, sx, r2, ws);
        w.add_sref("VIA_SEC", false, 1.0, 0.0, sx, r2);
        w.add_path(TM1, 0, 0, ws, &[(sx, r2), (sx, y_top)]);
    }

    add_port_y_end(&mut w, 1, -xfp, y_bot, wp, true);
    add_port_y_end(&mut w, 2, xfp, y_bot, wp, true);
    add_port_y_end(&mut w, 4, -xfs, y_top, ws, false);
    add_port_y_end(&mut w, 3, xfs, y_top, ws, false);

    w.end_cell();
    Ok(w.finish())
}

/// Parametric 4-port 1:1 vertically stacked octagonal transformer (TM2 over TM1).
/// Ports: 201 (P+), 202 (P-) on TM2 at bottom; 203 (S+ top-right), 204 (S- top-left) on TM1 (positive k).
pub fn build_xfmr_stacked_gds(p: &XfmrStackedParams) -> Result<Vec<u8>, String> {
    p.validate()?;
    let rp_um = 0.5 * (p.outer_d_um - p.w_p_um);
    let rs_um = rp_um - p.radial_offset_um;
    let cp_um = p.chamfer_um.clamp(0.0, 0.42 * rp_um);
    let cs_um = inner_oct_chamfer_um(cp_um, p.radial_offset_um);
    let xfp = nm(0.5 * (p.feed_gap_p_um + p.w_p_um));
    let xfs = nm(0.5 * (p.feed_gap_s_um + p.w_s_um));

    let rp = nm(rp_um);
    let rs = nm(rs_um);
    let cp = nm(cp_um);
    let cs = nm(cs_um);
    let wp = nm(p.w_p_um);
    let ws = nm(p.w_s_um);
    let y_bot = -(rp + nm(p.lead_len_um));
    let y_top = rp + nm(p.lead_len_um);

    let mut w = GdsWriter::new("SG13G2_XFMR_STACKED", 1e-3, 1e-9);
    w.begin_cell("XFMR_STACKED");

    // Primary (TM2, open at bottom)
    w.add_path(
        TM2,
        0,
        0,
        wp,
        &[
            (-xfp, y_bot),
            (-xfp, -rp),
            (-(rp - cp), -rp),
            (-rp, -(rp - cp)),
            (-rp, rp - cp),
            (-(rp - cp), rp),
            (rp - cp, rp),
            (rp, rp - cp),
            (rp, -(rp - cp)),
            (rp - cp, -rp),
            (xfp, -rp),
            (xfp, y_bot),
        ],
    );
    add_square_pad(&mut w, TM2, -xfp, -rp, wp);
    add_square_pad(&mut w, TM2, xfp, -rp, wp);

    // Secondary (TM1, open at top)
    w.add_path(
        TM1,
        0,
        0,
        ws,
        &[
            (-xfs, y_top),
            (-xfs, rs),
            (-(rs - cs), rs),
            (-rs, rs - cs),
            (-rs, -(rs - cs)),
            (-(rs - cs), -rs),
            (rs - cs, -rs),
            (rs, -(rs - cs)),
            (rs, rs - cs),
            (rs - cs, rs),
            (xfs, rs),
            (xfs, y_top),
        ],
    );
    add_square_pad(&mut w, TM1, -xfs, rs, ws);
    add_square_pad(&mut w, TM1, xfs, rs, ws);

    add_port_y_end(&mut w, 1, -xfp, y_bot, wp, true);
    add_port_y_end(&mut w, 2, xfp, y_bot, wp, true);
    add_port_y_end(&mut w, 4, -xfs, y_top, ws, false);
    add_port_y_end(&mut w, 3, xfs, y_top, ws, false);

    w.end_cell();
    Ok(w.finish())
}

/// Parametric 4-port stacked coil balun (TM2 primary, TM1 secondary with tunable tap offset).
/// Ports: 201 (SE Pri+), 202 (Pri- ref, shorted in 3-port balun metrics), 203 (Sec+ top-right), 204 (Sec- top-left) (positive k).
pub fn build_balun_gds(p: &BalunParams) -> Result<Vec<u8>, String> {
    p.validate()?;
    let rp_um = 0.5 * (p.outer_d_um - p.w_p_um);
    let rs_um = rp_um - p.radial_offset_um;
    let cp_um = p.chamfer_um.clamp(0.0, 0.42 * rp_um);
    let cs_um = inner_oct_chamfer_um(cp_um, p.radial_offset_um);
    let xfp = nm(0.5 * (p.feed_gap_p_um + p.w_p_um));
    let xfs = nm(0.5 * (p.feed_gap_s_um + p.w_s_um));
    let tap = nm(p.tap_offset_um);

    let rp = nm(rp_um);
    let rs = nm(rs_um);
    let cp = nm(cp_um);
    let cs = nm(cs_um);
    let wp = nm(p.w_p_um);
    let ws = nm(p.w_s_um);
    let y_bot = -(rp + nm(p.lead_len_um));
    let y_top = rp + nm(p.lead_len_um);

    let mut w = GdsWriter::new("SG13G2_BALUN", 1e-3, 1e-9);
    w.begin_cell("BALUN");

    // Primary (TM2, open at bottom)
    w.add_path(
        TM2,
        0,
        0,
        wp,
        &[
            (-xfp, y_bot),
            (-xfp, -rp),
            (-(rp - cp), -rp),
            (-rp, -(rp - cp)),
            (-rp, rp - cp),
            (-(rp - cp), rp),
            (rp - cp, rp),
            (rp, rp - cp),
            (rp, -(rp - cp)),
            (rp - cp, -rp),
            (xfp, -rp),
            (xfp, y_bot),
        ],
    );
    add_square_pad(&mut w, TM2, -xfp, -rp, wp);
    add_square_pad(&mut w, TM2, xfp, -rp, wp);

    // Secondary (TM1, open at top centered at tap_offset_um)
    let sx_l = tap - xfs;
    let sx_r = tap + xfs;
    w.add_path(
        TM1,
        0,
        0,
        ws,
        &[
            (sx_l, y_top),
            (sx_l, rs),
            (-(rs - cs), rs),
            (-rs, rs - cs),
            (-rs, -(rs - cs)),
            (-(rs - cs), -rs),
            (rs - cs, -rs),
            (rs, -(rs - cs)),
            (rs, rs - cs),
            (rs - cs, rs),
            (sx_r, rs),
            (sx_r, y_top),
        ],
    );
    add_square_pad(&mut w, TM1, sx_l, rs, ws);
    add_square_pad(&mut w, TM1, sx_r, rs, ws);

    add_port_y_end(&mut w, 1, -xfp, y_bot, wp, true);
    add_port_y_end(&mut w, 2, xfp, y_bot, wp, true);
    add_port_y_end(&mut w, 4, sx_l, y_top, ws, false);
    add_port_y_end(&mut w, 3, sx_r, y_top, ws, false);

    w.end_cell();
    Ok(w.finish())
}

pub fn build_benchmark_gds(kind: BenchmarkKind) -> Vec<u8> {
    match kind {
        BenchmarkKind::Bar => build_bar_gds(),
        BenchmarkKind::Ind1t => build_ind1t_gds(),
        BenchmarkKind::Ind2t => build_ind2t_gds(),
        BenchmarkKind::Txline => build_txline_gds(),
        BenchmarkKind::IndCt => build_ind_ct_gds(&IndCtParams::default()).expect("default IndCtParams valid"),
        BenchmarkKind::XfmrPlanar => {
            build_xfmr_planar_gds(&XfmrPlanarParams::default()).expect("default XfmrPlanarParams valid")
        }
        BenchmarkKind::XfmrStacked => {
            build_xfmr_stacked_gds(&XfmrStackedParams::default()).expect("default XfmrStackedParams valid")
        }
        BenchmarkKind::Balun => build_balun_gds(&BalunParams::default()).expect("default BalunParams valid"),
    }
}
