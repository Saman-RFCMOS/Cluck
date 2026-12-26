#!/usr/bin/env python3
"""Standalone SG13G2 GDSII -> openEMS 3D FDTD reference simulation script.

Pure-Python GDSII parser (zero gdstk/klayout dependency) + dynamic stackup XML
reader matching Cluck's <Stackup>/<Dielectrics>/<Layers> schema (gds_layer,
gds_datatype, z_min_um, z_max_um, role, sigma0, tc1, air_thickness_um).

Usage:
  1. Dry-run geometry + stackup + port mapping (no openEMS required):
       python3 scripts/openems_sg13g2_ref.py --self-test-gds --dry-run
       python3 scripts/openems_sg13g2_ref.py --self-test-gds --port-mode diff-gap --dry-run
       python3 scripts/openems_sg13g2_ref.py --gds ind1t.gds --dry-run
  2. Full 3D FDTD run on a host with openEMS + CSXCAD installed:
       python3 scripts/openems_sg13g2_ref.py --gds ind1t.gds --out ind1t_openems.s2p \
           --port-mode single-ended --port-ref backside --f-start 0.1e9 --f-stop 65e9 --points 65
       python3 scripts/openems_sg13g2_ref.py --gds ind1t.gds --out ind1t_diff.s1p \
           --port-mode diff-gap --f-start 0.1e9 --f-stop 65e9 --points 65
"""
from __future__ import annotations

import argparse
import math
import struct
import sys
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import precompute_greens as pg
import validate_external_ref as ver

C0 = 299792458.0
MU0 = 4.0e-7 * math.pi
EPS0 = 1.0 / (MU0 * C0 * C0)


# --- Minimal pure-Python GDSII reader (BOUNDARY, PATH, SREF, AREF) ---
def _ibm_f64(buf: bytes) -> float:
    b0 = buf[0]
    sign = -1.0 if (b0 & 0x80) else 1.0
    exp = (b0 & 0x7F) - 64
    mant = int.from_bytes(buf[1:8], "big") / float(1 << 56)
    return 0.0 if mant == 0.0 else sign * mant * (16.0 ** exp)


@dataclass
class GdsShape:
    layer: int
    datatype: int
    pts_um: np.ndarray  # (N, 2) float64


@dataclass
class GdsRef:
    sname: str
    xy_dbu: list[tuple[int, int]]
    reflect_x: bool = False
    mag: float = 1.0
    angle_deg: float = 0.0
    is_aref: bool = False
    cols: int = 1
    rows: int = 1


@dataclass
class GdsCell:
    name: str
    shapes: list[tuple[int, int, str, int, int, np.ndarray]] = field(default_factory=list)
    refs: list[GdsRef] = field(default_factory=list)


def _path_to_poly(pts: np.ndarray, width: float) -> np.ndarray:
    """Convert centerline polyline to closed offset polygon with miter clamping."""
    if len(pts) < 2 or width <= 0.0:
        return pts
    hw = 0.5 * width
    segs = pts[1:] - pts[:-1]
    lens = np.hypot(segs[:, 0], segs[:, 1])
    keep = lens > 1e-12
    dirs = segs[keep] / lens[keep, None]
    if len(dirs) == 0:
        return pts
    verts = [pts[0]] + [pts[i + 1] for i in range(len(keep)) if keep[i]]
    nrm = np.column_stack([-dirs[:, 1], dirs[:, 0]])
    left = [verts[0] + hw * nrm[0]]
    right = [verts[0] - hw * nrm[0]]
    for i in range(1, len(verts) - 1):
        n0, n1 = nrm[i - 1], nrm[i]
        bis = n0 + n1
        bn = float(np.hypot(bis[0], bis[1]))
        if bn < 1e-9:
            off = hw * n1
        else:
            bhat = bis / bn
            denom = max(float(np.dot(bhat, n1)), 0.4)  # clamp miter <= 2.5x
            off = (hw / denom) * bhat
        left.append(verts[i] + off)
        right.append(verts[i] - off)
    left.append(verts[-1] + hw * nrm[-1])
    right.append(verts[-1] - hw * nrm[-1])
    return np.vstack([left, right[::-1]])


def parse_gds(path: Path) -> tuple[float, dict[str, GdsCell]]:
    raw = path.read_bytes()
    pos = 0
    meters_per_dbu = 1e-9
    cells: dict[str, GdsCell] = {}
    cur_cell: GdsCell | None = None
    el_kind: str | None = None
    layer = dtype = width = pathtype = 0
    xy: list[tuple[int, int]] = []
    sname = ""
    reflect_x = False
    mag = 1.0
    angle = 0.0
    cols = rows = 1

    while pos + 4 <= len(raw):
        reclen, rtype, _dtype_code = struct.unpack_from(">HBB", raw, pos)
        if reclen < 4:
            raise ValueError(f"Invalid GDS record length {reclen} at offset {pos}")
        payload = raw[pos + 4 : pos + reclen]
        pos += reclen

        if rtype == 0x03 and len(payload) >= 16:  # UNITS
            meters_per_dbu = _ibm_f64(payload[8:16])
        elif rtype == 0x05:  # BGNSTR
            cur_cell = GdsCell(name="")
        elif rtype == 0x06 and cur_cell is not None:  # STRNAME
            cur_cell.name = payload.rstrip(b"\x00").decode("ascii", errors="replace")
        elif rtype == 0x07 and cur_cell is not None:  # ENDSTR
            cells[cur_cell.name] = cur_cell
            cur_cell = None
        elif rtype in (0x08, 0x09, 0x0A, 0x0B):
            el_kind = {0x08: "BND", 0x09: "PATH", 0x0A: "SREF", 0x0B: "AREF"}[rtype]
            layer = dtype = width = pathtype = 0
            xy = []
            sname = ""
            reflect_x = False
            mag = 1.0
            angle = 0.0
            cols = rows = 1
        elif rtype == 0x0D and len(payload) >= 2:
            layer = struct.unpack_from(">h", payload, 0)[0]
        elif rtype == 0x0E and len(payload) >= 2:
            dtype = struct.unpack_from(">h", payload, 0)[0]
        elif rtype == 0x0F and len(payload) >= 4:
            width = struct.unpack_from(">i", payload, 0)[0]
        elif rtype == 0x21 and len(payload) >= 2:
            pathtype = struct.unpack_from(">h", payload, 0)[0]
        elif rtype == 0x10:
            coords = struct.unpack(f">{len(payload) // 4}i", payload)
            xy = [(coords[i], coords[i + 1]) for i in range(0, len(coords), 2)]
        elif rtype == 0x12:
            sname = payload.rstrip(b"\x00").decode("ascii", errors="replace")
        elif rtype == 0x13 and len(payload) >= 4:
            cols, rows = struct.unpack_from(">hh", payload, 0)
        elif rtype == 0x1A and len(payload) >= 2:
            reflect_x = bool(struct.unpack_from(">H", payload, 0)[0] & 0x8000)
        elif rtype == 0x1B and len(payload) >= 8:
            mag = _ibm_f64(payload[:8])
        elif rtype == 0x1C and len(payload) >= 8:
            angle = _ibm_f64(payload[:8])
        elif rtype == 0x11 and cur_cell is not None and el_kind is not None:
            if el_kind in ("BND", "PATH") and xy:
                arr = np.asarray(xy, dtype=np.float64)
                if el_kind == "BND" and len(arr) > 2 and np.allclose(arr[0], arr[-1]):
                    arr = arr[:-1]
                cur_cell.shapes.append((layer, dtype, el_kind, width, pathtype, arr))
            elif el_kind in ("SREF", "AREF") and sname and xy:
                cur_cell.refs.append(GdsRef(sname, xy, reflect_x, mag, angle, el_kind == "AREF", max(cols, 1), max(rows, 1)))
            el_kind = None
    return meters_per_dbu * 1e6, cells


def flatten_gds(um_per_dbu: float, cells: dict[str, GdsCell], top_cell: str | None = None) -> list[GdsShape]:
    referenced = {r.sname for c in cells.values() for r in c.refs}
    if top_cell is None:
        tops = [n for n in cells if n not in referenced]
        if not tops:
            raise ValueError("No top cell found in GDS (cycle?)")
        top_cell = tops[0]
    out: list[GdsShape] = []

    def xform(pts: np.ndarray, mag: float, angle_deg: float, rx: bool, tx: float, ty: float) -> np.ndarray:
        p = pts.copy()
        if rx:
            p[:, 1] *= -1.0
        p *= mag
        th = math.radians(angle_deg)
        c, s = math.cos(th), math.sin(th)
        return (p @ np.array([[c, -s], [s, c]]).T) + np.array([tx, ty])

    def walk(name: str, mag: float, ang: float, rx: bool, tx: float, ty: float, depth: int = 0) -> None:
        if depth > 64:
            raise ValueError("GDS hierarchy depth exceeded (possible cycle)")
        cell = cells[name]
        for layer, dtype, kind, width, _pt, arr in cell.shapes:
            poly = _path_to_poly(arr, float(width)) if kind == "PATH" else arr
            pts_um = xform(poly, mag, ang, rx, tx, ty) * um_per_dbu
            out.append(GdsShape(layer=layer, datatype=dtype, pts_um=pts_um))
        for ref in cell.refs:
            if not ref.is_aref:
                ox, oy = ref.xy_dbu[0]
                ntx, nty = xform(np.array([[float(ox), float(oy)]]), mag, ang, rx, tx, ty)[0]
                walk(ref.sname, mag * ref.mag, ang + ref.angle_deg, rx ^ ref.reflect_x, ntx, nty, depth + 1)
            else:
                p0 = np.asarray(ref.xy_dbu[0], dtype=np.float64)
                pc = np.asarray(ref.xy_dbu[1], dtype=np.float64)
                pr = np.asarray(ref.xy_dbu[2], dtype=np.float64)
                dc = (pc - p0) / ref.cols
                dr = (pr - p0) / ref.rows
                for ic in range(ref.cols):
                    for ir in range(ref.rows):
                        base = p0 + ic * dc + ir * dr
                        ntx, nty = xform(base[None, :], mag, ang, rx, tx, ty)[0]
                        walk(ref.sname, mag * ref.mag, ang + ref.angle_deg, rx ^ ref.reflect_x, ntx, nty, depth + 1)

    walk(top_cell, 1.0, 0.0, False, 0.0, 0.0)
    return out


# --- Dynamic XML parser matching Cluck's <Stackup>/<Layers>/<Layer> schema ---
@dataclass
class XmlLayer:
    name: str
    gds_layer: int
    gds_datatype: int
    z_min_um: float
    z_max_um: float
    role: str  # "conductor" | "via" | "pec_sheet"
    sigma0_s_m: float
    tc1: float

    @property
    def thickness_um(self) -> float:
        return self.z_max_um - self.z_min_um

    @property
    def is_via(self) -> bool:
        return self.role == "via"

    @property
    def is_pec_sheet(self) -> bool:
        return self.role == "pec_sheet"


def parse_xml_stackup_meta(xml_path: Path) -> tuple[float, list[XmlLayer]]:
    root = ET.parse(xml_path).getroot()
    air_thickness_um = float(root.attrib.get("air_thickness_um", "300.0"))
    layers: list[XmlLayer] = []
    for el in root.findall("./Layers/Layer"):
        a = el.attrib
        layers.append(
            XmlLayer(
                name=a["name"],
                gds_layer=int(a["gds_layer"]),
                gds_datatype=int(a.get("gds_datatype", "0")),
                z_min_um=float(a["z_min_um"]),
                z_max_um=float(a["z_max_um"]),
                role=a.get("role", "conductor").lower(),
                sigma0_s_m=float(a.get("sigma0", "0.0")),
                tc1=float(a.get("tc1", "0.0")),
            )
        )
    if not layers:
        raise ValueError(f"No <Layers>/<Layer> entries found in {xml_path}")
    return air_thickness_um, layers


def _bbox(pts_um: np.ndarray) -> tuple[float, float, float, float]:
    pmin = pts_um.min(axis=0)
    pmax = pts_um.max(axis=0)
    return float(pmin[0]), float(pmin[1]), float(pmax[0]), float(pmax[1])


def _bboxes_overlap(a: tuple[float, float, float, float], b: tuple[float, float, float, float], tol: float = 1e-6) -> bool:
    return (a[0] <= b[2] + tol and a[2] >= b[0] - tol) and (a[1] <= b[3] + tol and a[3] >= b[1] - tol)


@dataclass
class PortSpec:
    index: int
    gds_layer: int
    start_um: tuple[float, float, float]
    stop_um: tuple[float, float, float]
    direction: str  # "x" | "y" | "z"
    z_ref_ohm: float
    attached_layers: list[str]


def resolve_ports(
    port_shapes: list[GdsShape],
    geom_shapes: list[GdsShape],
    layer_map: dict[tuple[int, int], XmlLayer],
    stackup: pg.StackupData,
    xml_layers: list[XmlLayer],
    port_mode: str,
    port_ref: str,
    z0_ohm: float,
) -> list[PortSpec]:
    if not port_shapes:
        raise ValueError("No port polygons found on layers 201..216")

    def layer_for(s: GdsShape) -> XmlLayer | None:
        return layer_map.get((s.layer, s.datatype)) or layer_map.get((s.layer, 0))

    # Match each port polygon to the conductor layer(s) overlapping its bounding box
    port_attachments: list[tuple[GdsShape, list[XmlLayer]]] = []
    for ps in port_shapes:
        pb = _bbox(ps.pts_um)
        hits: dict[str, XmlLayer] = {}
        for gs in geom_shapes:
            lm = layer_for(gs)
            if lm is None or lm.is_via or lm.is_pec_sheet:
                continue
            if _bboxes_overlap(pb, _bbox(gs.pts_um)):
                hits[lm.name] = lm
        if not hits:
            raise ValueError(f"Port layer {ps.layer} bbox={pb} does not overlap any XML conductor polygon")
        port_attachments.append((ps, sorted(hits.values(), key=lambda l: l.z_min_um)))

    if port_mode == "diff-gap":
        if len(port_attachments) != 2:
            raise ValueError(f"diff-gap mode requires exactly 2 port polygons, got {len(port_attachments)}")
        (p0, l0), (p1, l1) = port_attachments
        common = {l.name: l for l in l0}.keys() & {l.name: l for l in l1}.keys()
        if not common:
            raise ValueError(f"Ports 201/202 do not share a common conductor layer: {[l.name for l in l0]} vs {[l.name for l in l1]}")
        shared_lm = sorted([l for l in l0 if l.name in common], key=lambda l: l.z_min_um)[0]
        b0, b1 = _bbox(p0.pts_um), _bbox(p1.pts_um)
        if b0[2] < b1[0] or b1[2] < b0[0]:
            lo_b, hi_b = (b0, b1) if b0[2] < b1[0] else (b1, b0)
            y0, y1 = max(lo_b[1], hi_b[1]), min(lo_b[3], hi_b[3])
            if y1 <= y0:
                y0, y1 = min(lo_b[1], hi_b[1]), max(lo_b[3], hi_b[3])
            return [
                PortSpec(
                    index=1,
                    gds_layer=p0.layer,
                    start_um=(lo_b[2], y0, shared_lm.z_min_um),
                    stop_um=(hi_b[0], y1, shared_lm.z_max_um),
                    direction="x",
                    z_ref_ohm=2.0 * z0_ohm,
                    attached_layers=[shared_lm.name],
                )
            ]
        lo_b, hi_b = (b0, b1) if b0[3] < b1[1] else (b1, b0)
        x0, x1 = max(lo_b[0], hi_b[0]), min(lo_b[2], hi_b[2])
        if x1 <= x0:
            x0, x1 = min(lo_b[0], hi_b[0]), max(lo_b[2], hi_b[2])
        return [
            PortSpec(
                index=1,
                gds_layer=p0.layer,
                start_um=(x0, lo_b[3], shared_lm.z_min_um),
                stop_um=(x1, hi_b[1], shared_lm.z_max_um),
                direction="y",
                z_ref_ohm=2.0 * z0_ohm,
                attached_layers=[shared_lm.name],
            )
        ]

    # Single-ended vertical lumped ports referenced to BACKSIDEGND or SUBGND
    ref_name = "BACKSIDEGND" if port_ref == "backside" else "SUBGND"
    ref_hits = [l for l in xml_layers if l.name.upper() == ref_name]
    z_ref_um = ref_hits[0].z_min_um if ref_hits else (stackup.slabs[0].z_min_m * 1e6 if port_ref == "backside" else 0.0)
    specs: list[PortSpec] = []
    for idx, (ps, hits) in enumerate(port_attachments, 1):
        p_min = ps.pts_um.min(axis=0)
        p_max = ps.pts_um.max(axis=0)
        target = hits[0]
        specs.append(
            PortSpec(
                index=idx,
                gds_layer=ps.layer,
                start_um=(float(p_min[0]), float(p_min[1]), z_ref_um),
                stop_um=(float(p_max[0]), float(p_max[1]), target.z_min_um),
                direction="z",
                z_ref_ohm=z0_ohm,
                attached_layers=[l.name for l in hits],
            )
        )
    return specs


def _write_self_test_ind1t_gds(path: Path) -> None:
    """Minimal GDS matching crates/em-solver/src/lib.rs:255-292 (IND_1T)."""
    def rec(rtype: int, dtype: int, payload: bytes = b"") -> bytes:
        return struct.pack(">HBB", 4 + len(payload), rtype, dtype) + payload
    def f64_ibm(val: float) -> bytes:
        if val == 0.0:
            return b"\x00" * 8
        sign = 0x80 if val < 0 else 0
        v = abs(val)
        exp = 64
        while v >= 1.0:
            v /= 16.0
            exp += 1
        while v < 1.0 / 16.0:
            v *= 16.0
            exp -= 1
        mant = int(round(v * (1 << 56)))
        if mant == (1 << 56):
            mant >>= 4
            exp += 1
        return bytes([sign | (exp & 0x7F)]) + mant.to_bytes(7, "big")
    def srec(rtype: int, s: str) -> bytes:
        b = s.encode("ascii")
        if len(b) % 2:
            b += b"\x00"
        return rec(rtype, 6, b)
    def xyrec(pts: list[tuple[int, int]]) -> bytes:
        return rec(0x10, 3, b"".join(struct.pack(">ii", x, y) for x, y in pts))
    def rect(layer: int, x0: int, y0: int, x1: int, y1: int) -> bytes:
        return (
            rec(0x08, 0) + rec(0x0D, 2, struct.pack(">h", layer)) + rec(0x0E, 2, struct.pack(">h", 0))
            + xyrec([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]) + rec(0x11, 0)
        )
    date = struct.pack(">12h", 2026, 1, 1, 0, 0, 0, 2026, 1, 1, 0, 0, 0)
    chunks = [
        rec(0x00, 2, struct.pack(">h", 600)), rec(0x01, 2, date), srec(0x02, "IND1T_REF"),
        rec(0x03, 5, f64_ibm(1e-3) + f64_ibm(1e-9)),
        rec(0x05, 2, date), srec(0x06, "VIA4X4"),
    ]
    for ix in range(4):
        for iy in range(4):
            x0, y0 = -3390 + ix * 1960, -3390 + iy * 1960
            chunks.append(rect(133, x0, y0, x0 + 900, y0 + 900))
    chunks += [
        rec(0x07, 0),
        rec(0x05, 2, date), srec(0x06, "IND_1T"),
        rec(0x09, 0) + rec(0x0D, 2, struct.pack(">h", 134)) + rec(0x0E, 2, struct.pack(">h", 0))
        + rec(0x0F, 3, struct.pack(">i", 10_000))
        + xyrec([(-25000, -100000), (-80000, -100000), (-100000, -80000), (-100000, 80000),
                 (-80000, 100000), (80000, 100000), (100000, 80000), (100000, -80000),
                 (80000, -100000), (25000, -100000)])
        + rec(0x11, 0),
        rect(134, -25000, -105000, -15000, -95000), rect(134, 15000, -105000, 25000, -95000),
        rect(126, -25000, -135000, -15000, -95000), rect(126, 15000, -135000, 25000, -95000),
        rec(0x0A, 0) + srec(0x12, "VIA4X4") + xyrec([(-20000, -100000)]) + rec(0x11, 0),
        rec(0x0A, 0) + srec(0x12, "VIA4X4") + xyrec([(20000, -100000)]) + rec(0x11, 0),
        rect(201, -25000, -135000, -15000, -130000), rect(202, 15000, -135000, 25000, -130000),
        rec(0x07, 0), rec(0x04, 0),
    ]
    path.write_bytes(b"".join(chunks))


def _build_fdtd_scene(
    geom_shapes: list[GdsShape],
    layer_map: dict[tuple[int, int], XmlLayer],
    stackup: pg.StackupData,
    air_thickness_um: float,
    port_specs: list[PortSpec],
    port_ref: str,
    excite_idx: int,
    f_start: float,
    f_stop: float,
    end_criteria: float,
    max_ts: int,
):
    import CSXCAD
    from openEMS import openEMS

    all_xy = np.vstack([s.pts_um for s in geom_shapes] + [np.array([p.start_um[:2], p.stop_um[:2]]) for p in port_specs])
    xmin, ymin = all_xy.min(axis=0)
    xmax, ymax = all_xy.max(axis=0)
    pad_xy = 250.0  # um lateral padding
    z_top_diel = stackup.slabs[-1].z_max_m * 1e6
    z_top_air = z_top_diel + air_thickness_um
    f_ref = 0.5 * (f_start + f_stop)

    csx = CSXCAD.ContinuousStructure()
    fdtd = openEMS(NrTS=max_ts, EndCriteria=end_criteria)
    fdtd.SetGaussExcite(0.5 * f_stop, 0.5 * f_stop)
    fdtd.SetBoundaryCond(["PML_8", "PML_8", "PML_8", "PML_8", "PEC", "PML_8"])
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(1e-6)

    for slab in stackup.slabs:
        ec = slab.complex_eps_r(f_ref)
        kappa = max(0.0, -2.0 * math.pi * f_ref * EPS0 * ec.imag)
        mat = csx.AddMaterial(slab.name, epsilon=max(ec.real, 1.0), kappa=kappa)
        mat.AddBox(
            [xmin - pad_xy, ymin - pad_xy, slab.z_min_m * 1e6],
            [xmax + pad_xy, ymax + pad_xy, slab.z_max_m * 1e6],
            priority=1,
        )

    # Optional explicit SUBGND PEC sheet when single-ended ports reference z=0
    if any(p.direction == "z" for p in port_specs) and port_ref == "subgnd":
        sg = csx.AddMetal("SUBGND_REF")
        sg.AddBox([xmin - pad_xy, ymin - pad_xy, 0.0], [xmax + pad_xy, ymax + pad_xy, 0.0], priority=5)

    mat_cache: dict[str, object] = {}
    z_lines = [slab.z_min_m * 1e6 for slab in stackup.slabs] + [z_top_diel, z_top_air]
    for s in geom_shapes:
        lm = layer_map.get((s.layer, s.datatype)) or layer_map.get((s.layer, 0))
        if lm is None:
            continue
        if lm.name not in mat_cache:
            if lm.is_pec_sheet:
                mat_cache[lm.name] = csx.AddMetal(lm.name)
            elif lm.thickness_um < 0.2:
                mat_cache[lm.name] = csx.AddConductingSheet(lm.name, conductivity=lm.sigma0_s_m, thickness=lm.thickness_um * 1e-6)
            else:
                mat_cache[lm.name] = csx.AddMaterial(lm.name, kappa=lm.sigma0_s_m)
        mat_cache[lm.name].AddLinPoly(
            s.pts_um.T.tolist(),
            norm_dir="z",
            elevation=lm.z_min_um,
            length=max(lm.thickness_um, 0.0),
            priority=10,
        )
        z_lines += [lm.z_min_um, lm.z_max_um]

    ports = []
    for ps in port_specs:
        excite = 1 if ps.index == excite_idx else 0
        ports.append(fdtd.AddLumpedPort(ps.index, ps.z_ref_ohm, list(ps.start_um), list(ps.stop_um), ps.direction, excite=excite, priority=20))
        z_lines += [ps.start_um[2], ps.stop_um[2]]

    eps_max = max(s.eps_r for s in stackup.slabs)
    max_res_um = (C0 / (f_stop * math.sqrt(eps_max))) * 1e6 / 20.0
    p_xs = [c for p in port_specs for c in (p.start_um[0], p.stop_um[0])]
    p_ys = [c for p in port_specs for c in (p.start_um[1], p.stop_um[1])]
    x_lines = np.unique(np.concatenate([[xmin - pad_xy, xmax + pad_xy], np.round(all_xy[:, 0], 3), np.round(p_xs, 3)]))
    y_lines = np.unique(np.concatenate([[ymin - pad_xy, ymax + pad_xy], np.round(all_xy[:, 1], 3), np.round(p_ys, 3)]))
    mesh.AddLine("x", x_lines)
    mesh.AddLine("y", y_lines)
    mesh.AddLine("z", np.unique(np.round(z_lines, 3)))
    mesh.SmoothMeshLines("x", min(max_res_um, 20.0), ratio=1.4)
    mesh.SmoothMeshLines("y", min(max_res_um, 20.0), ratio=1.4)
    mesh.SmoothMeshLines("z", min(max_res_um, 15.0), ratio=1.5)
    return fdtd, ports


def run_openems(
    geom_shapes: list[GdsShape],
    layer_map: dict[tuple[int, int], XmlLayer],
    stackup: pg.StackupData,
    air_thickness_um: float,
    port_specs: list[PortSpec],
    port_ref: str,
    out_snp: Path,
    f_start: float,
    f_stop: float,
    n_pts: int,
    sim_dir: Path,
    end_criteria: float,
    max_ts: int,
) -> None:
    try:
        import CSXCAD  # noqa: F401
        from openEMS import openEMS  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            "openEMS / CSXCAD Python bindings are not installed on this host. "
            "Run with --dry-run here, or execute this script on an openEMS workstation."
        ) from exc

    freqs = np.geomspace(f_start, f_stop, n_pts)
    n_p = len(port_specs)
    z_ref_out = port_specs[0].z_ref_ohm
    s_mat = np.zeros((n_pts, n_p, n_p), dtype=np.complex128)
    for tx in range(n_p):
        run_dir = sim_dir / f"exc_p{tx + 1}"
        run_dir.mkdir(parents=True, exist_ok=True)
        # Rebuild scene per excitation so openEMS.xml records excite=1 only on port tx+1
        fdtd, ports = _build_fdtd_scene(
            geom_shapes, layer_map, stackup, air_thickness_um, port_specs, port_ref,
            tx + 1, f_start, f_stop, end_criteria, max_ts,
        )
        fdtd.Run(str(run_dir), cleanup=False)
        for p_idx, p in enumerate(ports):
            p.CalcPort(str(run_dir), freqs, ref_impedance=port_specs[p_idx].z_ref_ohm)
        a_inc = ports[tx].uf_inc
        safe_inc = np.where(np.abs(a_inc) > 1e-30, a_inc, 1e-30 + 0j)
        for rx in range(n_p):
            s_mat[:, rx, tx] = np.where(np.abs(a_inc) > 1e-30, ports[rx].uf_ref / safe_inc, 0.0 + 0.0j)

    ver.write_touchstone_ri(
        out_snp, freqs, s_mat, z0_ohm=z_ref_out,
        comments=[f"openEMS 3D FDTD SG13G2 reference ({n_p}-port, ref={port_ref})"],
    )
    print(f"Wrote {out_snp}")


def main() -> int:
    ap = argparse.ArgumentParser(description="SG13G2 GDSII -> openEMS 3D FDTD reference driver")
    ap.add_argument("--gds", type=Path, help="Input GDSII file")
    ap.add_argument("--xml", type=Path, default=Path("packages/web/public/data/SG13G2_300um.xml"))
    ap.add_argument("--out", type=Path, default=Path("ind1t_openems.s2p"))
    ap.add_argument("--sim-dir", type=Path, default=Path("/tmp/openems_sg13g2"))
    ap.add_argument("--port-mode", choices=["single-ended", "diff-gap"], default="single-ended")
    ap.add_argument("--port-ref", choices=["backside", "subgnd"], default="backside")
    ap.add_argument("--f-start", type=float, default=0.1e9)
    ap.add_argument("--f-stop", type=float, default=65e9)
    ap.add_argument("--points", type=int, default=65)
    ap.add_argument("--z0", type=float, default=50.0)
    ap.add_argument("--end-criteria", type=float, default=1e-4)
    ap.add_argument("--max-ts", type=int, default=300000)
    ap.add_argument("--self-test-gds", action="store_true", help="Synthesize Cluck IND_1T GDS for dry-run verification")
    ap.add_argument("--dry-run", action="store_true", help="Parse GDS + XML and print resolved scene without invoking openEMS")
    args = ap.parse_args()

    stackup = pg.load_stackup_xml(args.xml)
    air_um, xml_layers = parse_xml_stackup_meta(args.xml)
    layer_map = {(l.gds_layer, l.gds_datatype): l for l in xml_layers}

    if args.self_test_gds:
        with tempfile.TemporaryDirectory() as td:
            gp = Path(td) / "ind1t.gds"
            _write_self_test_ind1t_gds(gp)
            um_per_dbu, cells = parse_gds(gp)
            shapes = flatten_gds(um_per_dbu, cells)
    else:
        if not args.gds:
            sys.exit("Provide --gds <file.gds> or --self-test-gds")
        um_per_dbu, cells = parse_gds(args.gds)
        shapes = flatten_gds(um_per_dbu, cells)

    port_shapes = sorted([s for s in shapes if 201 <= s.layer <= 216], key=lambda s: s.layer)
    geom_shapes = [s for s in shapes if s.layer < 200]
    missing = sorted({(s.layer, s.datatype) for s in geom_shapes if (s.layer, s.datatype) not in layer_map and (s.layer, 0) not in layer_map})
    if missing:
        raise ValueError(f"GDS layers missing from XML metadata: {missing}")

    port_specs = resolve_ports(port_shapes, geom_shapes, layer_map, stackup, xml_layers, args.port_mode, args.port_ref, args.z0)

    by_layer: dict[tuple[int, int], int] = {}
    for s in shapes:
        by_layer[(s.layer, s.datatype)] = by_layer.get((s.layer, s.datatype), 0) + 1
    all_xy = np.vstack([s.pts_um for s in shapes])
    z_bot_um = stackup.slabs[0].z_min_m * 1e6
    z_top_diel = stackup.slabs[-1].z_max_m * 1e6
    eps_max = max(s.eps_r for s in stackup.slabs)
    lam20_um = (C0 / (args.f_stop * math.sqrt(eps_max))) * 1e6 / 20.0

    print(f"Stackup XML: {stackup.name} | {len(stackup.slabs)} slabs | {len(xml_layers)} XML layer entries | z=[{z_bot_um:.2f} .. {z_top_diel + air_um:.2f}] um (air={air_um:.1f} um)")
    print(f"GDS flattened: {len(shapes)} polygons | bbox=[{all_xy[:,0].min():.1f}..{all_xy[:,0].max():.1f}] x [{all_xy[:,1].min():.1f}..{all_xy[:,1].max():.1f}] um | lambda_Si/20 @ {args.f_stop*1e-9:.0f} GHz = {lam20_um:.1f} um")
    print("Matched layers:")
    for (gl, gd), cnt in sorted(by_layer.items()):
        if 201 <= gl <= 216:
            print(f"  GDS {gl:3d}:{gd} -> PORT ({cnt} poly)")
            continue
        lm = layer_map.get((gl, gd)) or layer_map[(gl, 0)]
        delta_um = math.sqrt(2.0 / (2.0 * math.pi * args.f_stop * MU0 * lm.sigma0_s_m)) * 1e6 if lm.sigma0_s_m > 0 else 0.0
        print(f"  GDS {gl:3d}:{gd} -> {lm.name:<11} [{lm.role:<9}] z=[{lm.z_min_um:6.2f}..{lm.z_max_um:6.2f}] um | sigma0={lm.sigma0_s_m:.3e} S/m | delta@{args.f_stop*1e-9:.0f}GHz={delta_um:.2f} um ({cnt} poly)")
    ref_label = "floating" if args.port_mode == "diff-gap" else args.port_ref
    print(f"Resolved ports ({args.port_mode}, ref={ref_label}):")
    for p in port_specs:
        print(f"  P{p.index} (R={p.z_ref_ohm:.0f} Ohm, dir={p.direction}, layers={p.attached_layers}): {tuple(round(v, 2) for v in p.start_um)} -> {tuple(round(v, 2) for v in p.stop_um)}")
    if args.port_mode == "single-ended":
        if args.port_ref == "backside":
            print("Note: backside vertical lumped ports traverse 283.87 um lossy Si; de-embed or compare differential Z_diff carefully against floating PEEC ports.")
        else:
            print("Note: SUBGND adds an ideal z=0 PEC ground sheet beneath the inductor, increasing C_ox and lowering L relative to a bare substrate.")
    else:
        print("Note: diff-gap exports a 1-port .s1p measuring floating Z_diff directly across the feedlines (zero return-via parasitics).")
    print("Note: FDTD bulk conductor thickness < 5x skin depth needs graded Z meshing (or surface impedance) for accurate high-f R_ac/Q.")

    if args.dry_run:
        return 0
    run_openems(
        geom_shapes, layer_map, stackup, air_um, port_specs, args.port_ref,
        args.out, args.f_start, args.f_stop, args.points, args.sim_dir,
        args.end_criteria, args.max_ts,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
