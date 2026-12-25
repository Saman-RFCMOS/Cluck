//! Built-in IHP SG13G2 GDS-II benchmark generators for one-click browser demos.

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
}

fn emit_topvia2_4x4_cell(w: &mut GdsWriter) {
    w.begin_cell("VIA4X4");
    for ix in 0..4 {
        for iy in 0..4 {
            let x0 = -3_390 + ix * 1_960;
            let y0 = -3_390 + iy * 1_960;
            w.add_rect(133, 0, x0, y0, x0 + 900, y0 + 900);
        }
    }
    w.end_cell();
}

pub fn build_benchmark_gds(kind: BenchmarkKind) -> Vec<u8> {
    let mut w = GdsWriter::new(
        match kind {
            BenchmarkKind::Bar => "SG13G2_BAR",
            BenchmarkKind::Ind1t => "SG13G2_IND1T",
            BenchmarkKind::Ind2t => "SG13G2_IND2T",
            BenchmarkKind::Txline => "SG13G2_TXLINE",
        },
        1e-3,
        1e-9,
    );

    match kind {
        BenchmarkKind::Bar => {
            w.begin_cell("BAR");
            w.add_rect(134, 0, 0, 0, 200_000, 10_000);
            w.add_rect(201, 0, 0, 0, 2_000, 10_000);
            w.add_rect(202, 0, 198_000, 0, 200_000, 10_000);
            w.end_cell();
        }
        BenchmarkKind::Ind1t => {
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
        }
        BenchmarkKind::Ind2t => {
            emit_topvia2_4x4_cell(&mut w);
            w.begin_cell("IND_2T");
            w.add_path(
                134,
                0,
                0,
                10_000,
                &[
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
            w.add_rect(134, 0, -25_000, -110_000, -15_000, -100_000);
            w.add_rect(134, 0, 35_000, -94_000, 45_000, -84_000);
            w.add_rect(126, 0, -25_000, -135_000, -15_000, -100_000);
            w.add_rect(126, 0, 35_000, -135_000, 45_000, -84_000);
            w.add_sref("VIA4X4", false, 1.0, 0.0, -20_000, -105_000);
            w.add_sref("VIA4X4", false, 1.0, 0.0, 40_000, -89_000);
            w.add_rect(201, 0, -25_000, -135_000, -15_000, -130_000);
            w.add_rect(202, 0, 35_000, -135_000, 45_000, -130_000);
            w.end_cell();
        }
        BenchmarkKind::Txline => {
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
        }
    }

    w.finish()
}
