use crate::geometry::{Affine2D, PolygonPm};
use crate::ibm_float::decode_ibm_f64;
use crate::GdsError;
use std::collections::{HashMap, HashSet};

const MAX_HIERARCHY_DEPTH: usize = 64;
const MITER_LIMIT_FACTOR: f64 = 4.0;

#[derive(Debug, Clone)]
pub struct GdsBoundary {
    pub layer: i16,
    pub datatype: i16,
    pub xy: Vec<(i32, i32)>,
}

#[derive(Debug, Clone)]
pub struct GdsPath {
    pub layer: i16,
    pub datatype: i16,
    pub pathtype: i16,
    pub width: i32,
    pub bgn_extn: i32,
    pub end_extn: i32,
    pub xy: Vec<(i32, i32)>,
}

#[derive(Debug, Clone)]
pub struct GdsSref {
    pub sname: String,
    pub reflect_x: bool,
    pub mag: f64,
    pub angle_deg: f64,
    pub xy: (i32, i32),
}

#[derive(Debug, Clone)]
pub struct GdsAref {
    pub sname: String,
    pub reflect_x: bool,
    pub mag: f64,
    pub angle_deg: f64,
    pub cols: i16,
    pub rows: i16,
    pub xy: [(i32, i32); 3],
}

#[derive(Debug, Clone)]
pub enum GdsElement {
    Boundary(GdsBoundary),
    Path(GdsPath),
    Sref(GdsSref),
    Aref(GdsAref),
}

#[derive(Debug, Clone)]
pub struct GdsCell {
    pub name: String,
    pub elements: Vec<GdsElement>,
}

#[derive(Debug, Clone)]
pub struct GdsLibrary {
    pub name: String,
    pub user_unit_per_dbu: f64,
    pub meters_per_dbu: f64,
    pub cells: HashMap<String, GdsCell>,
    pub cell_order: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct FlatPolygon {
    pub layer: i16,
    pub datatype: i16,
    pub polygon: PolygonPm,
    pub from_path: bool,
}

#[derive(Debug, Clone)]
pub struct FlattenedCell {
    pub top_cell: String,
    pub polygons: Vec<FlatPolygon>,
    pub warnings: Vec<String>,
}

#[derive(Default)]
enum ElemBuilder {
    #[default]
    None,
    Boundary {
        layer: i16,
        datatype: i16,
        xy: Vec<(i32, i32)>,
    },
    Path {
        layer: i16,
        datatype: i16,
        pathtype: i16,
        width: i32,
        bgn_extn: i32,
        end_extn: i32,
        xy: Vec<(i32, i32)>,
    },
    Sref {
        sname: String,
        reflect_x: bool,
        mag: f64,
        angle_deg: f64,
        xy: Vec<(i32, i32)>,
    },
    Aref {
        sname: String,
        reflect_x: bool,
        mag: f64,
        angle_deg: f64,
        cols: i16,
        rows: i16,
        xy: Vec<(i32, i32)>,
    },
    Ignored,
}

/// Parse a binary GDS-II byte stream into a structured `GdsLibrary`.
pub fn parse_gds(bytes: &[u8]) -> Result<GdsLibrary, GdsError> {
    let mut pos = 0usize;
    let mut lib_name = String::from("UNNAMED");
    let mut user_unit_per_dbu = 1e-3;
    let mut meters_per_dbu = 1e-9;
    let mut cells: HashMap<String, GdsCell> = HashMap::new();
    let mut cell_order: Vec<String> = Vec::new();
    let mut current_cell: Option<GdsCell> = None;
    let mut builder = ElemBuilder::None;

    while pos < bytes.len() {
        if pos + 4 > bytes.len() {
            return Err(GdsError::TruncatedRecord(pos));
        }
        let rec_len = u16::from_be_bytes([bytes[pos], bytes[pos + 1]]) as usize;
        if rec_len < 4 || rec_len % 2 != 0 || pos + rec_len > bytes.len() {
            return Err(GdsError::InvalidRecord(format!(
                "invalid record length {rec_len} at offset {pos}"
            )));
        }
        let rec_type = bytes[pos + 2];
        let data_type = bytes[pos + 3];
        let payload = &bytes[pos + 4..pos + rec_len];
        pos += rec_len;

        match (rec_type, data_type) {
            // HEADER, BGNLIB
            (0x00, 0x02) | (0x01, 0x02) => {}
            // LIBNAME
            (0x02, 0x06) => lib_name = decode_ascii(payload),
            // UNITS: (user_unit_per_dbu, meters_per_dbu)
            (0x03, 0x05) => {
                if payload.len() != 16 {
                    return Err(GdsError::InvalidRecord("UNITS must be 16 bytes".into()));
                }
                user_unit_per_dbu = decode_ibm_f64(payload[0..8].try_into().unwrap());
                meters_per_dbu = decode_ibm_f64(payload[8..16].try_into().unwrap());
                if !meters_per_dbu.is_finite() || meters_per_dbu <= 0.0 {
                    return Err(GdsError::InvalidRecord(format!(
                        "invalid meters_per_dbu: {meters_per_dbu}"
                    )));
                }
            }
            // ENDLIB
            (0x04, 0x00) => break,
            // BGNSTR
            (0x05, 0x02) => {
                current_cell = Some(GdsCell {
                    name: String::new(),
                    elements: Vec::new(),
                });
            }
            // STRNAME
            (0x06, 0x06) => {
                if let Some(cell) = current_cell.as_mut() {
                    cell.name = decode_ascii(payload);
                }
            }
            // ENDSTR
            (0x07, 0x00) => {
                if let Some(cell) = current_cell.take() {
                    let name = cell.name.clone();
                    if !cells.contains_key(&name) {
                        cell_order.push(name.clone());
                    }
                    cells.insert(name, cell);
                } else {
                    return Err(GdsError::InvalidRecord("ENDSTR outside cell".into()));
                }
            }
            // BOUNDARY
            (0x08, 0x00) => {
                builder = ElemBuilder::Boundary {
                    layer: 0,
                    datatype: 0,
                    xy: Vec::new(),
                };
            }
            // PATH
            (0x09, 0x00) => {
                builder = ElemBuilder::Path {
                    layer: 0,
                    datatype: 0,
                    pathtype: 0,
                    width: 0,
                    bgn_extn: 0,
                    end_extn: 0,
                    xy: Vec::new(),
                };
            }
            // SREF
            (0x0A, 0x00) => {
                builder = ElemBuilder::Sref {
                    sname: String::new(),
                    reflect_x: false,
                    mag: 1.0,
                    angle_deg: 0.0,
                    xy: Vec::new(),
                };
            }
            // AREF
            (0x0B, 0x00) => {
                builder = ElemBuilder::Aref {
                    sname: String::new(),
                    reflect_x: false,
                    mag: 1.0,
                    angle_deg: 0.0,
                    cols: 1,
                    rows: 1,
                    xy: Vec::new(),
                };
            }
            // TEXT, NODE, BOX (ignored cleanly)
            (0x0C, 0x00) | (0x15, 0x00) | (0x2D, 0x00) => {
                builder = ElemBuilder::Ignored;
            }
            // LAYER
            (0x0D, 0x02) => {
                let v = read_i16(payload, "LAYER")?;
                match &mut builder {
                    ElemBuilder::Boundary { layer, .. } | ElemBuilder::Path { layer, .. } => {
                        *layer = v
                    }
                    _ => {}
                }
            }
            // DATATYPE
            (0x0E, 0x02) => {
                let v = read_i16(payload, "DATATYPE")?;
                match &mut builder {
                    ElemBuilder::Boundary { datatype, .. }
                    | ElemBuilder::Path { datatype, .. } => *datatype = v,
                    _ => {}
                }
            }
            // WIDTH
            (0x0F, 0x03) => {
                let v = read_i32(payload, "WIDTH")?;
                if let ElemBuilder::Path { width, .. } = &mut builder {
                    *width = v;
                }
            }
            // XY (supports multi-record continuation via extend)
            (0x10, 0x03) => {
                if payload.len() % 8 != 0 {
                    return Err(GdsError::InvalidRecord("XY length not multiple of 8".into()));
                }
                let coords = payload.as_chunks::<8>().0.iter().map(|c| {
                    let x = i32::from_be_bytes(c[0..4].try_into().unwrap());
                    let y = i32::from_be_bytes(c[4..8].try_into().unwrap());
                    (x, y)
                });
                match &mut builder {
                    ElemBuilder::Boundary { xy, .. }
                    | ElemBuilder::Path { xy, .. }
                    | ElemBuilder::Sref { xy, .. }
                    | ElemBuilder::Aref { xy, .. } => xy.extend(coords),
                    _ => {}
                }
            }
            // SNAME
            (0x12, 0x06) => {
                let name = decode_ascii(payload);
                match &mut builder {
                    ElemBuilder::Sref { sname, .. } | ElemBuilder::Aref { sname, .. } => {
                        *sname = name
                    }
                    _ => {}
                }
            }
            // COLROW
            (0x13, 0x02) => {
                if payload.len() != 4 {
                    return Err(GdsError::InvalidRecord("COLROW must be 4 bytes".into()));
                }
                let c = i16::from_be_bytes(payload[0..2].try_into().unwrap());
                let r = i16::from_be_bytes(payload[2..4].try_into().unwrap());
                if let ElemBuilder::Aref { cols, rows, .. } = &mut builder {
                    *cols = c;
                    *rows = r;
                }
            }
            // STRANS
            (0x1A, 0x01) => {
                if payload.len() != 2 {
                    return Err(GdsError::InvalidRecord("STRANS must be 2 bytes".into()));
                }
                let bits = u16::from_be_bytes(payload[0..2].try_into().unwrap());
                let reflect = (bits & 0x8000) != 0;
                match &mut builder {
                    ElemBuilder::Sref { reflect_x, .. } | ElemBuilder::Aref { reflect_x, .. } => {
                        *reflect_x = reflect
                    }
                    _ => {}
                }
            }
            // MAG
            (0x1B, 0x05) => {
                if payload.len() != 8 {
                    return Err(GdsError::InvalidRecord("MAG must be 8 bytes".into()));
                }
                let m = decode_ibm_f64(payload[0..8].try_into().unwrap());
                match &mut builder {
                    ElemBuilder::Sref { mag, .. } | ElemBuilder::Aref { mag, .. } => *mag = m,
                    _ => {}
                }
            }
            // ANGLE
            (0x1C, 0x05) => {
                if payload.len() != 8 {
                    return Err(GdsError::InvalidRecord("ANGLE must be 8 bytes".into()));
                }
                let a = decode_ibm_f64(payload[0..8].try_into().unwrap());
                match &mut builder {
                    ElemBuilder::Sref { angle_deg, .. } | ElemBuilder::Aref { angle_deg, .. } => {
                        *angle_deg = a
                    }
                    _ => {}
                }
            }
            // PATHTYPE
            (0x21, 0x02) => {
                let pt = read_i16(payload, "PATHTYPE")?;
                if let ElemBuilder::Path { pathtype, .. } = &mut builder {
                    *pathtype = pt;
                }
            }
            // BGNEXTN / ENDEXTN
            (0x30, 0x03) => {
                let v = read_i32(payload, "BGNEXTN")?;
                if let ElemBuilder::Path { bgn_extn, .. } = &mut builder {
                    *bgn_extn = v;
                }
            }
            (0x31, 0x03) => {
                let v = read_i32(payload, "ENDEXTN")?;
                if let ElemBuilder::Path { end_extn, .. } = &mut builder {
                    *end_extn = v;
                }
            }
            // ENDEL
            (0x11, 0x00) => {
                let finished = std::mem::take(&mut builder);
                let cell = current_cell
                    .as_mut()
                    .ok_or_else(|| GdsError::InvalidRecord("ENDEL outside cell".into()))?;
                match finished {
                    ElemBuilder::Boundary {
                        layer,
                        datatype,
                        xy,
                    } => {
                        cell.elements.push(GdsElement::Boundary(GdsBoundary {
                            layer,
                            datatype,
                            xy,
                        }));
                    }
                    ElemBuilder::Path {
                        layer,
                        datatype,
                        pathtype,
                        width,
                        bgn_extn,
                        end_extn,
                        xy,
                    } => {
                        cell.elements.push(GdsElement::Path(GdsPath {
                            layer,
                            datatype,
                            pathtype,
                            width,
                            bgn_extn,
                            end_extn,
                            xy,
                        }));
                    }
                    ElemBuilder::Sref {
                        sname,
                        reflect_x,
                        mag,
                        angle_deg,
                        xy,
                    } => {
                        if xy.len() != 1 {
                            return Err(GdsError::InvalidRecord(format!(
                                "SREF '{sname}' must have 1 XY point, got {}",
                                xy.len()
                            )));
                        }
                        cell.elements.push(GdsElement::Sref(GdsSref {
                            sname,
                            reflect_x,
                            mag,
                            angle_deg,
                            xy: xy[0],
                        }));
                    }
                    ElemBuilder::Aref {
                        sname,
                        reflect_x,
                        mag,
                        angle_deg,
                        cols,
                        rows,
                        xy,
                    } => {
                        if cols <= 0 || rows <= 0 || xy.len() != 3 {
                            return Err(GdsError::InvalidRecord(format!(
                                "AREF '{sname}' invalid cols={cols}, rows={rows}, xy_len={}",
                                xy.len()
                            )));
                        }
                        cell.elements.push(GdsElement::Aref(GdsAref {
                            sname,
                            reflect_x,
                            mag,
                            angle_deg,
                            cols,
                            rows,
                            xy: [xy[0], xy[1], xy[2]],
                        }));
                    }
                    ElemBuilder::Ignored | ElemBuilder::None => {}
                }
            }
            // Skip non-geometric metadata (PROPATTR, PROPVALUE, TEXTTYPE, STRING, etc.)
            _ => {}
        }
    }

    if cells.is_empty() {
        return Err(GdsError::EmptyLibrary);
    }

    Ok(GdsLibrary {
        name: lib_name,
        user_unit_per_dbu,
        meters_per_dbu,
        cells,
        cell_order,
    })
}

/// Flatten hierarchy from `requested_top` (or auto-detected root cell) into CCW `PolygonPm`s.
pub fn flatten_library(
    lib: &GdsLibrary,
    requested_top: Option<&str>,
) -> Result<FlattenedCell, GdsError> {
    let mut warnings = Vec::new();
    let top_cell = match requested_top {
        Some(name) => {
            if !lib.cells.contains_key(name) {
                return Err(GdsError::MissingCell(name.to_string()));
            }
            name.to_string()
        }
        None => detect_top_cell(lib, &mut warnings)?,
    };

    let pm_per_dbu = lib.meters_per_dbu * 1e12;
    let mut polygons = Vec::new();
    let mut stack = vec![top_cell.clone()];

    flatten_cell_recursive(
        lib,
        &top_cell,
        Affine2D::IDENTITY,
        pm_per_dbu,
        &mut stack,
        &mut polygons,
        &mut warnings,
    )?;

    Ok(FlattenedCell {
        top_cell,
        polygons,
        warnings,
    })
}

fn detect_top_cell(lib: &GdsLibrary, warnings: &mut Vec<String>) -> Result<String, GdsError> {
    let mut referenced = HashSet::new();
    for cell in lib.cells.values() {
        for elem in &cell.elements {
            match elem {
                GdsElement::Sref(s) => {
                    referenced.insert(s.sname.as_str());
                }
                GdsElement::Aref(a) => {
                    referenced.insert(a.sname.as_str());
                }
                _ => {}
            }
        }
    }

    let roots: Vec<&String> = lib
        .cell_order
        .iter()
        .filter(|name| !referenced.contains(name.as_str()))
        .collect();

    if roots.is_empty() {
        return Err(GdsError::HierarchyCycle(
            "no unreferenced top cell found".into(),
        ));
    }
    if roots.len() > 1 {
        let chosen = roots
            .iter()
            .max_by_key(|name| lib.cells[name.as_str()].elements.len())
            .unwrap();
        warnings.push(format!(
            "multiple root cells found ({}); auto-selected '{}'",
            roots
                .iter()
                .map(|s| s.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            chosen
        ));
        return Ok((*chosen).clone());
    }
    Ok(roots[0].clone())
}

fn flatten_cell_recursive(
    lib: &GdsLibrary,
    cell_name: &str,
    xform: Affine2D,
    pm_per_dbu: f64,
    stack: &mut Vec<String>,
    out: &mut Vec<FlatPolygon>,
    warnings: &mut Vec<String>,
) -> Result<(), GdsError> {
    if stack.len() > MAX_HIERARCHY_DEPTH {
        return Err(GdsError::HierarchyCycle(format!(
            "exceeded max hierarchy depth ({MAX_HIERARCHY_DEPTH}) at '{cell_name}'"
        )));
    }
    let cell = lib
        .cells
        .get(cell_name)
        .ok_or_else(|| GdsError::MissingCell(cell_name.to_string()))?;

    for elem in &cell.elements {
        match elem {
            GdsElement::Boundary(b) => {
                let pts = b
                    .xy
                    .iter()
                    .map(|&(x, y)| xform.apply_pm(x as f64 * pm_per_dbu, y as f64 * pm_per_dbu))
                    .collect();
                if let Some(polygon) = PolygonPm::normalized(pts) {
                    out.push(FlatPolygon {
                        layer: b.layer,
                        datatype: b.datatype,
                        polygon,
                        from_path: false,
                    });
                }
            }
            GdsElement::Path(p) => {
                if let Some(polygon) = path_to_polygon(p, &xform, pm_per_dbu, warnings) {
                    out.push(FlatPolygon {
                        layer: p.layer,
                        datatype: p.datatype,
                        polygon,
                        from_path: true,
                    });
                }
            }
            GdsElement::Sref(s) => {
                if stack.iter().any(|n| n == &s.sname) {
                    return Err(GdsError::HierarchyCycle(format!(
                        "{} -> {}",
                        stack.join(" -> "),
                        s.sname
                    )));
                }
                let local = Affine2D::from_gds_ref(
                    s.reflect_x,
                    s.mag,
                    s.angle_deg,
                    s.xy.0 as f64 * pm_per_dbu,
                    s.xy.1 as f64 * pm_per_dbu,
                );
                let combined = xform.compose(&local);
                stack.push(s.sname.clone());
                flatten_cell_recursive(lib, &s.sname, combined, pm_per_dbu, stack, out, warnings)?;
                stack.pop();
            }
            GdsElement::Aref(a) => {
                if stack.iter().any(|n| n == &a.sname) {
                    return Err(GdsError::HierarchyCycle(format!(
                        "{} -> {}",
                        stack.join(" -> "),
                        a.sname
                    )));
                }
                let p0 = a.xy[0];
                let p1 = a.xy[1];
                let p2 = a.xy[2];
                let dc_x = (p1.0 as f64 - p0.0 as f64) / a.cols as f64;
                let dc_y = (p1.1 as f64 - p0.1 as f64) / a.cols as f64;
                let dr_x = (p2.0 as f64 - p0.0 as f64) / a.rows as f64;
                let dr_y = (p2.1 as f64 - p0.1 as f64) / a.rows as f64;

                stack.push(a.sname.clone());
                for col in 0..a.cols {
                    for row in 0..a.rows {
                        let tx_dbu = p0.0 as f64 + col as f64 * dc_x + row as f64 * dr_x;
                        let ty_dbu = p0.1 as f64 + col as f64 * dc_y + row as f64 * dr_y;
                        let local = Affine2D::from_gds_ref(
                            a.reflect_x,
                            a.mag,
                            a.angle_deg,
                            tx_dbu * pm_per_dbu,
                            ty_dbu * pm_per_dbu,
                        );
                        let combined = xform.compose(&local);
                        flatten_cell_recursive(
                            lib, &a.sname, combined, pm_per_dbu, stack, out, warnings,
                        )?;
                    }
                }
                stack.pop();
            }
        }
    }

    Ok(())
}

/// Convert a GDS-II `PATH` (including 45° octagonal bends) into a mitered CCW `PolygonPm`.
fn path_to_polygon(
    p: &GdsPath,
    xform: &Affine2D,
    pm_per_dbu: f64,
    warnings: &mut Vec<String>,
) -> Option<PolygonPm> {
    let mut pts: Vec<[f64; 2]> = Vec::with_capacity(p.xy.len());
    for &(x, y) in &p.xy {
        let cur = [x as f64 * pm_per_dbu, y as f64 * pm_per_dbu];
        if let Some(last) = pts.last() {
            if (cur[0] - last[0]).hypot(cur[1] - last[1]) < 1.0 {
                continue;
            }
        }
        pts.push(cur);
    }
    if pts.len() < 2 || p.width == 0 {
        return None;
    }

    let scale = xform.scale().max(1e-12);
    let width_pm = if p.width < 0 {
        (p.width.unsigned_abs() as f64 * pm_per_dbu) / scale
    } else {
        p.width as f64 * pm_per_dbu
    };
    let h = 0.5 * width_pm;

    let (ext_s, ext_e) = match p.pathtype {
        0 => (0.0, 0.0),
        1 => {
            warnings.push(format!(
                "round-end PATH (layer {}/{}) approximated with square half-width endcaps",
                p.layer, p.datatype
            ));
            (h, h)
        }
        2 => (h, h),
        4 => (
            p.bgn_extn as f64 * pm_per_dbu,
            p.end_extn as f64 * pm_per_dbu,
        ),
        other => {
            warnings.push(format!(
                "unsupported PATHTYPE {other} on layer {}/{}; treating as flush",
                p.layer, p.datatype
            ));
            (0.0, 0.0)
        }
    };

    let n_seg = pts.len() - 1;
    let mut tangents = Vec::with_capacity(n_seg);
    let mut normals = Vec::with_capacity(n_seg);
    for i in 0..n_seg {
        let dx = pts[i + 1][0] - pts[i][0];
        let dy = pts[i + 1][1] - pts[i][1];
        let len = dx.hypot(dy);
        let t = [dx / len, dy / len];
        tangents.push(t);
        normals.push([-t[1], t[0]]);
    }

    let miter_limit = MITER_LIMIT_FACTOR * h;
    let mut left: Vec<[f64; 2]> = Vec::with_capacity(pts.len() + 1);
    let mut right: Vec<[f64; 2]> = Vec::with_capacity(pts.len() + 1);

    // Start cap
    left.push([
        pts[0][0] - ext_s * tangents[0][0] + h * normals[0][0],
        pts[0][1] - ext_s * tangents[0][1] + h * normals[0][1],
    ]);
    right.push([
        pts[0][0] - ext_s * tangents[0][0] - h * normals[0][0],
        pts[0][1] - ext_s * tangents[0][1] - h * normals[0][1],
    ]);

    // Interior miter joints
    for i in 1..n_seg {
        let n0 = normals[i - 1];
        let n1 = normals[i];
        let denom = n0[0] * n1[1] - n0[1] * n1[0];
        if denom.abs() < 1e-6 {
            let dot = tangents[i - 1][0] * tangents[i][0] + tangents[i - 1][1] * tangents[i][1];
            if dot >= 0.0 {
                left.push([pts[i][0] + h * n1[0], pts[i][1] + h * n1[1]]);
                right.push([pts[i][0] - h * n1[0], pts[i][1] - h * n1[1]]);
            } else {
                // 180-degree reversal: emit flat bevel to avoid division by zero
                left.push([pts[i][0] + h * n0[0], pts[i][1] + h * n0[1]]);
                left.push([pts[i][0] + h * n1[0], pts[i][1] + h * n1[1]]);
                right.push([pts[i][0] - h * n0[0], pts[i][1] - h * n0[1]]);
                right.push([pts[i][0] - h * n1[0], pts[i][1] - h * n1[1]]);
            }
        } else {
            let mut lox = h * (n1[1] - n0[1]) / denom;
            let mut loy = h * (n0[0] - n1[0]) / denom;
            let lmag = lox.hypot(loy);
            if lmag > miter_limit {
                let s = miter_limit / lmag;
                lox *= s;
                loy *= s;
            }
            left.push([pts[i][0] + lox, pts[i][1] + loy]);
            right.push([pts[i][0] - lox, pts[i][1] - loy]);
        }
    }

    // End cap
    let last_pt = pts[pts.len() - 1];
    let lt = tangents[n_seg - 1];
    let ln = normals[n_seg - 1];
    left.push([
        last_pt[0] + ext_e * lt[0] + h * ln[0],
        last_pt[1] + ext_e * lt[1] + h * ln[1],
    ]);
    right.push([
        last_pt[0] + ext_e * lt[0] - h * ln[0],
        last_pt[1] + ext_e * lt[1] - h * ln[1],
    ]);

    let mut ring = Vec::with_capacity(left.len() + right.len());
    for pt in left.into_iter().chain(right.into_iter().rev()) {
        ring.push(xform.apply_pm(pt[0], pt[1]));
    }
    PolygonPm::normalized(ring)
}

fn decode_ascii(bytes: &[u8]) -> String {
    let trimmed = match bytes.iter().position(|&b| b == 0) {
        Some(idx) => &bytes[..idx],
        None => bytes,
    };
    String::from_utf8_lossy(trimmed).trim().to_string()
}

fn read_i16(payload: &[u8], name: &str) -> Result<i16, GdsError> {
    if payload.len() != 2 {
        return Err(GdsError::InvalidRecord(format!("{name} must be 2 bytes")));
    }
    Ok(i16::from_be_bytes([payload[0], payload[1]]))
}

fn read_i32(payload: &[u8], name: &str) -> Result<i32, GdsError> {
    if payload.len() != 4 {
        return Err(GdsError::InvalidRecord(format!("{name} must be 4 bytes")));
    }
    Ok(i32::from_be_bytes(payload[0..4].try_into().unwrap()))
}
