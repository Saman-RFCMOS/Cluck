//! Built-in IHP SG13G2 GDS-II benchmark generators (`bar`, `ind1t`, `ind2t`, `txline`).

use gds_io::GdsWriter;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BenchmarkKind {
    Bar,
    Ind1t,
    Ind2t,
    Txline,
}

impl BenchmarkKind {
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "bar" => Some(Self::Bar),
            "ind1t" => Some(Self::Ind1t),
            "ind2t" => Some(Self::Ind2t),
            "txline" => Some(Self::Txline),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Bar => "bar",
            Self::Ind1t => "ind1t",
            Self::Ind2t => "ind2t",
            Self::Txline => "txline",
        }
    }

    pub fn default_max_cell_um(self) -> f64 {
        match self {
            Self::Bar => 25.0,
            Self::Ind1t => 30.0,
            Self::Ind2t => 45.0,
            Self::Txline => 30.0,
        }
    }

    pub fn all() -> [Self; 4] {
        [Self::Bar, Self::Ind1t, Self::Ind2t, Self::Txline]
    }
}

fn emit_topvia2_4x4_cell(w: &mut GdsWriter) {
    w.begin_cell("VIA4X4");
    for ix in 0..4 {
        for iy in 0..4 {
            let x0 = -3_390 + ix * 1_960;
            let y0 = -3_390 + iy * 1_960;
            w.add_rect(133, 0, x0, y0, x0 + 900, y0 + 900); // TopVia2 (133/0)
        }
    }
    w.end_cell();
}

/// 200 x 10 x 3 um TopMetal2 bar (R_dc = 0.22 Ohm, Grover L ~ 0.158 nH).
pub fn build_bar_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_BAR", 1e-3, 1e-9);
    w.begin_cell("BAR");
    w.add_rect(134, 0, 0, 0, 200_000, 10_000);
    w.add_rect(201, 0, 0, 0, 2_000, 10_000);
    w.add_rect(202, 0, 198_000, 0, 200_000, 10_000);
    w.end_cell();
    w.finish()
}

/// 1-turn octagonal TopMetal2 inductor (OD = 210 um, W = 10 um) with TM1 leads & 4x4 TopVia2 arrays.
pub fn build_ind1t_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_IND1T", 1e-3, 1e-9);
    emit_topvia2_4x4_cell(&mut w);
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
    w.finish()
}

/// 2-turn octagonal TopMetal2 spiral inductor (OD = 220 um, W = 10 um, S = 6 um)
/// with TopMetal1 underpass crossing beneath outer turn and 4x4 TopVia2 arrays.
pub fn build_ind2t_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_IND2T", 1e-3, 1e-9);
    emit_topvia2_4x4_cell(&mut w);
    w.begin_cell("IND_2T");
    w.add_path(
        134,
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
            (20_000, -105_000),
            // Step inward cleanly to inner turn (R = 89 um, 19 um chamfer, 6 um gap)
            (20_000, -89_000),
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
    w.add_rect(134, 0, -25_000, -110_000, -15_000, -100_000);
    w.add_rect(134, 0, 35_000, -94_000, 45_000, -84_000);
    // Port 1 lead & Port 2 underpass on TopMetal1 (passes beneath outer turn at y = -105 um)
    w.add_rect(126, 0, -25_000, -135_000, -15_000, -100_000);
    w.add_rect(126, 0, 35_000, -135_000, 45_000, -84_000);
    w.add_sref("VIA4X4", false, 1.0, 0.0, -20_000, -105_000);
    w.add_sref("VIA4X4", false, 1.0, 0.0, 40_000, -89_000);
    w.add_rect(201, 0, -25_000, -135_000, -15_000, -130_000);
    w.add_rect(202, 0, 35_000, -135_000, 45_000, -130_000);
    w.end_cell();
    w.finish()
}

/// 200 um differential TopMetal2 shorted U-stub (W = 10 um, edge gap S = 6 um).
pub fn build_txline_gds() -> Vec<u8> {
    let mut w = GdsWriter::new("SG13G2_TXLINE", 1e-3, 1e-9);
    w.begin_cell("TXLINE_DIFF_STUB");
    w.add_path(
        134,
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
    w.add_rect(201, 0, 0, -13_000, 2_000, -3_000);
    w.add_rect(202, 0, 0, 3_000, 2_000, 13_000);
    w.end_cell();
    w.finish()
}

pub fn build_benchmark_gds(kind: BenchmarkKind) -> Vec<u8> {
    match kind {
        BenchmarkKind::Bar => build_bar_gds(),
        BenchmarkKind::Ind1t => build_ind1t_gds(),
        BenchmarkKind::Ind2t => build_ind2t_gds(),
        BenchmarkKind::Txline => build_txline_gds(),
    }
}
