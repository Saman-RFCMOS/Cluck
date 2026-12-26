//! Decomposition of gds-io polygons into straight segments (uniform-width ribbons)
//! or structured 2D rectangular grids (axis-aligned rects and general polygons).

use gds_io::{BBoxPm, PolygonPm, PM_PER_UM};
use std::collections::BTreeSet;

/// A ribbon polyline with constant trace width [um] (e.g. octagonal inductor coils).
#[derive(Debug, Clone)]
pub struct RibbonCenterline {
    pub points_um: Vec<[f64; 2]>,
    pub width_um: f64,
}

/// An axis-aligned rectangular strip [um].
#[derive(Debug, Clone, Copy)]
pub struct RectUm {
    pub x0: f64,
    pub y0: f64,
    pub x1: f64,
    pub y1: f64,
}

impl RectUm {
    pub fn from_bbox(bb: BBoxPm) -> Self {
        Self {
            x0: bb.min_x as f64 / PM_PER_UM,
            y0: bb.min_y as f64 / PM_PER_UM,
            x1: bb.max_x as f64 / PM_PER_UM,
            y1: bb.max_y as f64 / PM_PER_UM,
        }
    }

    pub fn width(&self) -> f64 {
        self.x1 - self.x0
    }

    pub fn height(&self) -> f64 {
        self.y1 - self.y0
    }

    pub fn area(&self) -> f64 {
        self.width() * self.height()
    }
}

/// Detect whether `poly` is a uniform-width mitered ribbon (such as GDS `PATH`
/// inductors with 0°/45°/90°/135° bends) and recover its exact centerline & width.
pub fn extract_uniform_ribbon(poly: &PolygonPm) -> Option<RibbonCenterline> {
    let n = poly.vertices.len();
    if n < 4 || n % 2 != 0 {
        return None;
    }
    let k = n / 2;
    let pts: Vec<[f64; 2]> = poly.vertices.iter().map(|p| p.to_um()).collect();

    let mut best: Option<(f64, RibbonCenterline)> = None;

    for c0 in 0..n {
        // Candidate start cap is edge v[c0] -> v[c0+1]; end cap is v[c0+k] -> v[c0+k+1].
        let mut ok = true;
        let mut widths = Vec::with_capacity(k - 1);
        let mut center_pts = Vec::with_capacity(k);

        let a0 = pts[(c0 + 1) % n];
        let b0 = pts[c0];
        let w_cap0 = dist(a0, b0);
        if w_cap0 <= 1e-6 {
            continue;
        }
        center_pts.push(mid(a0, b0));

        let mut seg_area_sum = 0.0;
        let mut ref_w = 0.0;

        for s in 0..(k - 1) {
            let a_s = pts[(c0 + 1 + s) % n];
            let a_n = pts[(c0 + 2 + s) % n];
            let b_s = pts[(c0 + n - s) % n];
            let b_n = pts[(c0 + n - 1 - s) % n];

            let da = sub(a_n, a_s);
            let db = sub(b_n, b_s);
            let la = norm(da);
            let lb = norm(db);
            if la <= 1e-6 || lb <= 1e-6 {
                ok = false;
                break;
            }
            let ua = [da[0] / la, da[1] / la];
            let ub = [db[0] / lb, db[1] / lb];

            // Opposite edges must run in the same direction (parallel start->end).
            if dot(ua, ub) < 0.999 {
                ok = false;
                break;
            }

            // Perpendicular distance between parallel lines.
            let ab = sub(b_s, a_s);
            let w_perp = cross(ua, ab).abs();
            if w_perp <= 1e-6 {
                ok = false;
                break;
            }

            if s == 0 {
                // Start cap must be perpendicular to first segment (within ~2 degrees).
                let cap_dir = normalize(sub(b0, a0));
                if dot(cap_dir, ua).abs() > 0.035 {
                    ok = false;
                    break;
                }
                ref_w = w_perp;
            } else if (w_perp - ref_w).abs() > 0.02 * ref_w {
                ok = false;
                break;
            }

            widths.push(w_perp);
            let c_prev = center_pts[s];
            let c_next = mid(a_n, b_n);
            let dc = sub(c_next, c_prev);
            let lc = norm(dc);
            if lc <= 1e-6 {
                ok = false;
                break;
            }
            let uc = [dc[0] / lc, dc[1] / lc];
            if dot(uc, ua) < 0.999 {
                ok = false;
                break;
            }
            seg_area_sum += w_perp * lc;
            center_pts.push(c_next);
        }

        if !ok {
            continue;
        }

        // End cap must also be perpendicular to last segment.
        let a_end = pts[(c0 + k) % n];
        let b_end = pts[(c0 + k + 1) % n];
        let a_prev = pts[(c0 + k - 1) % n];
        let last_dir = normalize(sub(a_end, a_prev));
        let end_cap_dir = normalize(sub(b_end, a_end));
        if dot(end_cap_dir, last_dir).abs() > 0.035 {
            continue;
        }

        let avg_w = widths.iter().sum::<f64>() / widths.len() as f64;
        let poly_area = poly.area_um2();
        let area_err = (seg_area_sum - poly_area).abs() / poly_area.max(1e-12);
        if area_err > 0.01 {
            continue;
        }

        // For rotated rectangles (n == 4), both orientations match area to floating-point
        // precision; prefer the narrower width (longer centerline) with a strict total order.
        let is_better = match &best {
            None => true,
            Some((best_err, best_ribbon)) => {
                let exact = area_err <= 1e-6;
                let best_exact = *best_err <= 1e-6;
                if exact != best_exact {
                    exact
                } else if exact {
                    if (avg_w - best_ribbon.width_um).abs() > 1e-6 {
                        avg_w < best_ribbon.width_um
                    } else {
                        area_err < *best_err
                    }
                } else if (area_err - *best_err).abs() > 1e-9 {
                    area_err < *best_err
                } else {
                    avg_w < best_ribbon.width_um
                }
            }
        };
        if is_better {
            best = Some((
                area_err,
                RibbonCenterline {
                    points_um: center_pts,
                    width_um: avg_w,
                },
            ));
        }
    }

    best.map(|(_, ribbon)| ribbon)
}

/// Decompose any general (possibly concave) polygon into non-overlapping horizontal
/// rectangular strips via exact scanline slicing across unique vertex y-coordinates.
/// For 45-degree non-Manhattan polygons, staircasing resolution is refined automatically.
pub fn polygon_to_horizontal_slabs(poly: &PolygonPm) -> Vec<RectUm> {
    let mut ys_set = BTreeSet::new();
    for v in &poly.vertices {
        ys_set.insert(v.y);
    }
    let ys: Vec<i64> = ys_set.into_iter().collect();
    if ys.len() < 2 {
        return Vec::new();
    }

    let n = poly.vertices.len();
    let mut slabs = Vec::new();

    for win in ys.windows(2) {
        let y0_pm = win[0];
        let y1_pm = win[1];
        if y1_pm <= y0_pm {
            continue;
        }
        let y_mid = 0.5 * (y0_pm as f64 + y1_pm as f64);

        let mut x_hits: Vec<f64> = Vec::new();
        for i in 0..n {
            let a = poly.vertices[i];
            let b = poly.vertices[(i + 1) % n];
            let (low, high) = if a.y <= b.y { (a, b) } else { (b, a) };
            if (low.y as f64) <= y_mid && y_mid < (high.y as f64) {
                let t = (y_mid - low.y as f64) / (high.y as f64 - low.y as f64);
                let x = low.x as f64 + t * (high.x as f64 - low.x as f64);
                x_hits.push(x);
            }
        }
        x_hits.sort_by(f64::total_cmp);

        let y0_um = y0_pm as f64 / PM_PER_UM;
        let y1_um = y1_pm as f64 / PM_PER_UM;
        let mut idx = 0;
        while idx + 1 < x_hits.len() {
            let x0_um = x_hits[idx] / PM_PER_UM;
            let x1_um = x_hits[idx + 1] / PM_PER_UM;
            if x1_um - x0_um > 1e-6 {
                slabs.push(RectUm {
                    x0: x0_um,
                    y0: y0_um,
                    x1: x1_um,
                    y1: y1_um,
                });
            }
            idx += 2;
        }
    }

    slabs
}

#[inline]
fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn mid(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
}

#[inline]
fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

#[inline]
fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

#[inline]
fn norm(a: [f64; 2]) -> f64 {
    a[0].hypot(a[1])
}

#[inline]
fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

#[inline]
fn normalize(a: [f64; 2]) -> [f64; 2] {
    let l = norm(a).max(1e-18);
    [a[0] / l, a[1] / l]
}

#[cfg(test)]
mod tests {
    use super::*;
    use gds_io::PointPm;

    #[test]
    fn test_extract_uniform_ribbon_prefers_long_axis_on_angled_rect() {
        // Matches ind_ct TM2 overpass: (32, 115) -> (-32, 99), width = 10 um,
        // emitted by path_to_polygon in [L0, L1, R1, R0] order.
        let dx = -64.0_f64;
        let dy = -16.0_f64;
        let len = dx.hypot(dy);
        let nx = -dy / len;
        let ny = dx / len;
        let h = 5.0_f64;
        let l0 = PointPm::from_um(32.0 + h * nx, 115.0 + h * ny);
        let l1 = PointPm::from_um(-32.0 + h * nx, 99.0 + h * ny);
        let r1 = PointPm::from_um(-32.0 - h * nx, 99.0 - h * ny);
        let r0 = PointPm::from_um(32.0 - h * nx, 115.0 - h * ny);
        let poly = PolygonPm::normalized(vec![l0, l1, r1, r0]).unwrap();
        let rib = extract_uniform_ribbon(&poly).expect("angled rect must extract as ribbon");
        assert!((rib.width_um - 10.0).abs() < 1e-3, "got width {}", rib.width_um);
        assert_eq!(rib.points_um.len(), 2);
        let p0 = rib.points_um[0];
        let p1 = rib.points_um[1];
        let rib_len = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        assert!((rib_len - len).abs() < 1e-3, "got len {}", rib_len);
        let d_a = (p0[0] - 32.0).hypot(p0[1] - 115.0) + (p1[0] + 32.0).hypot(p1[1] - 99.0);
        let d_b = (p0[0] + 32.0).hypot(p0[1] - 99.0) + (p1[0] - 32.0).hypot(p1[1] - 115.0);
        assert!(d_a.min(d_b) < 1e-3, "bad endpoints: {:?} -> {:?}", p0, p1);
    }
}
