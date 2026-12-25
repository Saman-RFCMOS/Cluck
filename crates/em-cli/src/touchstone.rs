//! Touchstone v1.0 (`.sNp`) formatter with exact 2-port `S11 S21 S12 S22` ordering.

use em_solver::{C64, FreqPointResult};
use std::fmt::Write;
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TouchstoneFormat {
    /// Real / Imaginary pairs (`RI`).
    Ri,
    /// Magnitude / Angle in degrees (`MA`).
    Ma,
}

#[derive(Debug, Clone)]
pub struct TouchstoneHeader {
    pub title: String,
    pub stackup: String,
    pub greens_desc: String,
    pub z0_ohm: f64,
    pub format: TouchstoneFormat,
    pub comments: Vec<String>,
}

fn push_pair(out: &mut String, val: C64, format: TouchstoneFormat) {
    match format {
        TouchstoneFormat::Ri => {
            let _ = write!(out, "  {:+.8e} {:+.8e}", val.re, val.im);
        }
        TouchstoneFormat::Ma => {
            let mag = val.abs();
            let ang_deg = val.im.atan2(val.re).to_degrees();
            let _ = write!(out, "  {:.8e} {:+.6}", mag, ang_deg);
        }
    }
}

/// Format sweep results as a Touchstone v1.0 text document.
pub fn format_touchstone(results: &[FreqPointResult], header: &TouchstoneHeader) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "! {}", header.title);
    let _ = writeln!(out, "! Stackup: {}", header.stackup);
    let _ = writeln!(out, "! Greens: {}", header.greens_desc);
    for c in &header.comments {
        let _ = writeln!(out, "! {c}");
    }

    let fmt_tok = match header.format {
        TouchstoneFormat::Ri => "RI",
        TouchstoneFormat::Ma => "MA",
    };
    let _ = writeln!(out, "# GHZ S {fmt_tok} R {:.3}", header.z0_ohm);

    for pt in results {
        let f_ghz = pt.freq_hz * 1e-9;
        let np = pt.n_ports;
        let _ = write!(out, "{f_ghz:.8}");

        if np == 1 {
            push_pair(&mut out, pt.s(0, 0), header.format);
            out.push('\n');
        } else if np == 2 {
            // Touchstone v1.0 2-port order is strictly: S11, S21, S12, S22
            push_pair(&mut out, pt.s(0, 0), header.format);
            push_pair(&mut out, pt.s(1, 0), header.format);
            push_pair(&mut out, pt.s(0, 1), header.format);
            push_pair(&mut out, pt.s(1, 1), header.format);
            out.push('\n');
        } else {
            // N >= 3: row-major, max 4 complex pairs per line
            for row in 0..np {
                if row > 0 {
                    out.push_str("          ");
                }
                for col in 0..np {
                    if col > 0 && col % 4 == 0 {
                        out.push_str("\n          ");
                    }
                    push_pair(&mut out, pt.s(row, col), header.format);
                }
                out.push('\n');
            }
        }
    }
    out
}

pub fn write_touchstone(
    path: impl AsRef<Path>,
    results: &[FreqPointResult],
    header: &TouchstoneHeader,
) -> std::io::Result<()> {
    let path = path.as_ref();
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    fs::write(path, format_touchstone(results, header))
}
