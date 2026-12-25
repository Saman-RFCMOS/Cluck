//! Symmetric logarithmic cross-section partitioning for skin and proximity effects.

use crate::types::{MeshOptions, MeshQuality};
use stackup_ihp::MU0;
use std::f64::consts::PI;

/// Returns `(center_offset, width)` slices across `[-total/2, +total/2]`.
/// Exact conservation invariant: `sum(width) == total`.
pub fn partition_cross_section_1d(total: f64, delta: f64, max_divs: usize) -> Vec<(f64, f64)> {
    if total <= 0.0 {
        return Vec::new();
    }
    if max_divs <= 1 || !delta.is_finite() || total <= 1.5 * delta {
        return vec![(0.0, total)];
    }

    // Build symmetric edge-to-center widths on one half (total / 2).
    let half = 0.5 * total;
    let h0 = (0.5 * delta).min(half);
    let max_side_layers = (max_divs - 1) / 2;

    let mut side_widths: Vec<f64> = Vec::new();
    let mut remaining = half;
    let mut h = h0;

    while side_widths.len() < max_side_layers && remaining > 1.5 * h {
        side_widths.push(h);
        remaining -= h;
        h *= 2.0;
    }

    // Match requested parity: odd max_divs uses 1 merged core; even uses 2 equal center halves.
    let use_odd_core = max_divs % 2 == 1;
    let mut widths: Vec<f64> = Vec::with_capacity(side_widths.len() * 2 + 2);
    widths.extend_from_slice(&side_widths);
    if use_odd_core {
        widths.push(2.0 * remaining);
    } else {
        widths.push(remaining);
        widths.push(remaining);
    }
    for &w in side_widths.iter().rev() {
        widths.push(w);
    }

    // Convert widths to exact centered offsets starting at -total / 2.
    let sum: f64 = widths.iter().sum();
    let scale = total / sum;
    let mut cursor = -0.5 * total;
    let mut out = Vec::with_capacity(widths.len());
    for raw_w in widths {
        let w = raw_w * scale;
        out.push((cursor + 0.5 * w, w));
        cursor += w;
    }
    out
}

/// Classical skin depth [um] from conductivity [S/m] and frequency [Hz].
pub fn skin_depth_um(sigma_s_per_m: f64, freq_hz: f64) -> f64 {
    if sigma_s_per_m <= 0.0 || freq_hz <= 0.0 {
        return f64::INFINITY;
    }
    let omega = 2.0 * PI * freq_hz;
    (2.0 / (omega * MU0 * sigma_s_per_m)).sqrt() * 1e6
}

/// Select `(width_slices, thick_slices)` for a conductor segment given `MeshOptions`.
#[allow(clippy::type_complexity)]
pub fn filament_slices_2d(
    width_um: f64,
    thick_um: f64,
    sigma_s_per_m: f64,
    is_pec: bool,
    opts: &MeshOptions,
) -> (Vec<(f64, f64)>, Vec<(f64, f64)>) {
    if is_pec || matches!(opts.quality, MeshQuality::Uniform) {
        return (vec![(0.0, width_um)], vec![(0.0, thick_um)]);
    }

    let delta = skin_depth_um(sigma_s_per_m, opts.f_max_hz);
    match opts.quality {
        MeshQuality::Uniform => unreachable!(),
        MeshQuality::Interactive => {
            // Up to 3 lateral filaments for proximity effect; keep thickness single-layer
            // unless significantly thicker than skin depth (TopMetal2 at mmWave).
            let max_w = if width_um > 2.5 * delta { 3 } else { 1 };
            let max_t = if thick_um > 2.5 * delta { 2 } else { 1 };
            (
                partition_cross_section_1d(width_um, delta, max_w),
                partition_cross_section_1d(thick_um, delta, max_t),
            )
        }
        MeshQuality::SignOff => (
            partition_cross_section_1d(width_um, delta, opts.max_filaments_w),
            partition_cross_section_1d(thick_um, delta, opts.max_filaments_t),
        ),
    }
}
