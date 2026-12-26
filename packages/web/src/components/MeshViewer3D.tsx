import { useEffect, useMemo, useRef, useState } from "react";
import { IconReset } from "./Icons";
import type { MeshGeometry, MeshStats } from "../types";

interface Props {
  geometry: MeshGeometry | null;
  stats: MeshStats | null;
}

interface Vec3 {
  x: number;
  y: number;
  z: number;
}

interface DrawItem {
  depth: number;
  pts: Array<[number, number]>;
  fill: string;
  stroke: string;
  lineWidth: number;
}

const BOX_FACES: ReadonlyArray<[number, number, number, number]> = [
  [0, 1, 3, 2],
  [4, 6, 7, 5],
  [0, 4, 5, 1],
  [2, 3, 7, 6],
  [0, 2, 6, 4],
  [1, 5, 7, 3],
];

function cross(a: Vec3, b: Vec3): Vec3 {
  return {
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  };
}

function normalize(v: Vec3): Vec3 {
  const n = Math.hypot(v.x, v.y, v.z);
  return n > 1e-12 ? { x: v.x / n, y: v.y / n, z: v.z / n } : { x: 0, y: 0, z: 1 };
}

function dot(a: Vec3, b: Vec3): number {
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

function shadeRgb(rgb: [number, number, number], intensity: number, alpha = 1): string {
  const k = Math.max(0.38, Math.min(1.12, intensity));
  const r = Math.round(Math.min(255, rgb[0] * k));
  const g = Math.round(Math.min(255, rgb[1] * k));
  const b = Math.round(Math.min(255, rgb[2] * k));
  return alpha >= 0.999 ? `rgb(${r},${g},${b})` : `rgba(${r},${g},${b},${alpha.toFixed(3)})`;
}

export function MeshViewer3D({ geometry, stats }: Props) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const hostRef = useRef<HTMLDivElement | null>(null);
  const [size, setSize] = useState({ w: 560, h: 368 });

  const [yaw, setYaw] = useState(-0.62);
  const [pitch, setPitch] = useState(0.58);
  const [zoom, setZoom] = useState(1.0);
  const [panX, setPanX] = useState(0);
  const [panY, setPanY] = useState(0);
  const [zExag, setZExag] = useState(6);

  const [showFilaments, setShowFilaments] = useState(true);
  const [showVias, setShowVias] = useState(true);
  const [showPanels, setShowPanels] = useState(true);
  const [showSidewalls, setShowSidewalls] = useState(true);

  const dragRef = useRef<{
    active: boolean;
    pan: boolean;
    x: number;
    y: number;
  }>({ active: false, pan: false, x: 0, y: 0 });

  useEffect(() => {
    const el = hostRef.current;
    if (!el) return;
    const ro = new ResizeObserver((entries) => {
      const rect = entries[0]?.contentRect;
      if (rect && rect.width > 20 && rect.height > 20) {
        setSize({ w: Math.floor(rect.width), h: Math.floor(rect.height) });
      }
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  // Native non-passive wheel listener so preventDefault() blocks page scroll.
  useEffect(() => {
    const el = hostRef.current;
    if (!el) return;
    const onWheel = (e: WheelEvent) => {
      e.preventDefault();
      e.stopPropagation();
      const scale = e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 120 : 1;
      const dy = Math.max(-180, Math.min(180, e.deltaY * scale));
      const factor = Math.exp(-dy * 0.00105);
      setZoom((v) => Math.max(0.35, Math.min(5.0, v * factor)));
    };
    el.addEventListener("wheel", onWheel, { passive: false });
    return () => el.removeEventListener("wheel", onWheel);
  }, []);

  const sceneMeta = useMemo(() => {
    if (!stats || !geometry) {
      return { cx: 0, cy: 0, cz: 0, span: 100, zMid: 0 };
    }
    const [x0, y0, z0, x1, y1, z1] = stats.bbox_um;
    const cx = 0.5 * (x0 + x1);
    const cy = 0.5 * (y0 + y1);
    const cz = 0.5 * (z0 + z1);
    const span = Math.max(10, x1 - x0, y1 - y0, (z1 - z0) * 2);

    let zMinH = Infinity;
    let zMaxH = -Infinity;
    const f = geometry.filaments;
    for (let i = 0; i < f.length; i += 13) {
      if (f[i + 12] < 0.5) {
        zMinH = Math.min(zMinH, f[i + 2]);
        zMaxH = Math.max(zMaxH, f[i + 2]);
      }
    }
    const hasTwoLayers = Number.isFinite(zMinH) && zMaxH - zMinH > 1.0;
    const zMid = hasTwoLayers ? 0.5 * (zMinH + zMaxH) : -Infinity;
    return { cx, cy, cz, span, zMid };
  }, [stats, geometry]);

  const resetView = () => {
    setYaw(-0.62);
    setPitch(0.58);
    setZoom(1.0);
    setPanX(0);
    setPanY(0);
  };

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    canvas.width = Math.max(1, Math.floor(size.w * dpr));
    canvas.height = Math.max(1, Math.floor(size.h * dpr));
    const ctx = canvas.getContext("2d");
    if (!ctx) return;

    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#0e0f12";
    ctx.fillRect(0, 0, size.w, size.h);

    if (!geometry || !stats) {
      ctx.fillStyle = "#6c727a";
      ctx.font = "12px ui-sans-serif, -apple-system, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("Load a benchmark or GDS-II file to inspect the 3D mesh", size.w / 2, size.h / 2);
      return;
    }

    const { cx, cy, cz, span, zMid } = sceneMeta;
    const cosY = Math.cos(yaw);
    const sinY = Math.sin(yaw);
    const cosP = Math.cos(pitch);
    const sinP = Math.sin(pitch);

    const dist = span * 2.55;
    const scale = (Math.min(size.w, size.h) * 0.78 * zoom) / span;
    const ox = size.w * 0.5 + panX;
    const oy = size.h * 0.5 + panY;

    const project = (wx: number, wy: number, wz: number): [number, number, number] => {
      const x = wx - cx;
      const y = wy - cy;
      const z = (wz - cz) * zExag;
      const rx = x * cosY - y * sinY;
      const ry = x * sinY + y * cosY;
      const ryy = ry * sinP + z * cosP;
      const depth = ry * cosP - z * sinP;
      const persp = dist / Math.max(dist * 0.25, dist + depth);
      return [ox + rx * scale * persp, oy - ryy * scale * persp, depth];
    };

    const lightDir = normalize({ x: -0.45, y: -0.55, z: 0.75 });
    const items: DrawItem[] = [];

    // Reference substrate datum grid
    const [bx0, by0, bz0, bx1, by1] = stats.bbox_um;
    const pad = span * 0.08;
    const gx0 = bx0 - pad;
    const gx1 = bx1 + pad;
    const gy0 = by0 - pad;
    const gy1 = by1 + pad;
    ctx.strokeStyle = "rgba(255, 255, 255, 0.055)";
    ctx.lineWidth = 1;
    const gridN = 6;
    for (let i = 0; i <= gridN; i++) {
      const t = i / gridN;
      const gx = gx0 + t * (gx1 - gx0);
      const gy = gy0 + t * (gy1 - gy0);
      const a = project(gx, gy0, bz0);
      const b = project(gx, gy1, bz0);
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(b[0], b[1]);
      ctx.stroke();
      const c = project(gx0, gy, bz0);
      const d = project(gx1, gy, bz0);
      ctx.beginPath();
      ctx.moveTo(c[0], c[1]);
      ctx.lineTo(d[0], d[1]);
      ctx.stroke();
    }

    // Filaments as oriented 3D prisms
    const f = geometry.filaments;
    if (showFilaments || showVias) {
      for (let i = 0; i < f.length; i += 13) {
        const isVia = f[i + 12] > 0.5;
        if (isVia && !showVias) continue;
        if (!isVia && !showFilaments) continue;

        const center: Vec3 = { x: f[i], y: f[i + 1], z: f[i + 2] };
        const tDir = normalize({ x: f[i + 3], y: f[i + 4], z: f[i + 5] });
        const wDir = normalize({ x: f[i + 6], y: f[i + 7], z: f[i + 8] });
        const hDir = normalize(cross(tDir, wDir));

        const hl = 0.5 * f[i + 9];
        const hw = 0.5 * f[i + 10];
        const hh = 0.5 * f[i + 11];

        const corners: Vec3[] = [];
        for (const st of [-1, 1]) {
          for (const sw of [-1, 1]) {
            for (const sh of [-1, 1]) {
              corners.push({
                x: center.x + st * hl * tDir.x + sw * hw * wDir.x + sh * hh * hDir.x,
                y: center.y + st * hl * tDir.y + sw * hw * wDir.y + sh * hh * hDir.y,
                z: center.z + st * hl * tDir.z + sw * hw * wDir.z + sh * hh * hDir.z,
              });
            }
          }
        }
        const proj = corners.map((c) => project(c.x, c.y, c.z));

        let rgb: [number, number, number];
        let strokeColor: string;
        if (isVia) {
          rgb = [214, 190, 118]; // Brass via
          strokeColor = "rgba(232,216,164,0.42)";
        } else if (center.z >= zMid) {
          rgb = [217, 138, 43]; // Top metal copper
          strokeColor = "rgba(244,194,132,0.22)";
        } else {
          rgb = [94, 163, 184]; // Lower metal slate-cyan
          strokeColor = "rgba(156,204,218,0.28)";
        }

        for (const [a, b, c, d] of BOX_FACES) {
          const e1: Vec3 = {
            x: corners[b].x - corners[a].x,
            y: corners[b].y - corners[a].y,
            z: corners[b].z - corners[a].z,
          };
          const e2: Vec3 = {
            x: corners[d].x - corners[a].x,
            y: corners[d].y - corners[a].y,
            z: corners[d].z - corners[a].z,
          };
          const n = normalize(cross(e1, e2));
          const shade = 0.56 + 0.44 * Math.abs(dot(n, lightDir));
          const depth = 0.25 * (proj[a][2] + proj[b][2] + proj[c][2] + proj[d][2]);
          items.push({
            depth,
            pts: [
              [proj[a][0], proj[a][1]],
              [proj[b][0], proj[b][1]],
              [proj[c][0], proj[c][1]],
              [proj[d][0], proj[d][1]],
            ],
            fill: shadeRgb(rgb, shade, isVia ? 0.94 : 0.9),
            stroke: strokeColor,
            lineWidth: 0.6,
          });
        }
      }
    }

    // Surface charge panels
    const p = geometry.panels;
    if (showPanels || showSidewalls) {
      for (let i = 0; i < p.length; i += 12) {
        const isWall = p[i + 11] > 0.5;
        if (isWall && !showSidewalls) continue;
        if (!isWall && !showPanels) continue;

        const c: Vec3 = { x: p[i], y: p[i + 1], z: p[i + 2] };
        const u = normalize({ x: p[i + 3], y: p[i + 4], z: p[i + 5] });
        const v = normalize({ x: p[i + 6], y: p[i + 7], z: p[i + 8] });
        const hu = 0.5 * p[i + 9];
        const hv = 0.5 * p[i + 10];

        const q = [
          project(c.x - hu * u.x - hv * v.x, c.y - hu * u.y - hv * v.y, c.z - hu * u.z - hv * v.z),
          project(c.x + hu * u.x - hv * v.x, c.y + hu * u.y - hv * v.y, c.z + hu * u.z - hv * v.z),
          project(c.x + hu * u.x + hv * v.x, c.y + hu * u.y + hv * v.y, c.z + hu * u.z + hv * v.z),
          project(c.x - hu * u.x + hv * v.x, c.y - hu * u.y + hv * v.y, c.z - hu * u.z + hv * v.z),
        ];

        const n = normalize(cross(u, v));
        const shade = 0.62 + 0.38 * Math.abs(dot(n, lightDir));
        const depth = 0.25 * (q[0][2] + q[1][2] + q[2][2] + q[3][2]) - 0.05;
        items.push({
          depth,
          pts: [
            [q[0][0], q[0][1]],
            [q[1][0], q[1][1]],
            [q[2][0], q[2][1]],
            [q[3][0], q[3][1]],
          ],
          fill: isWall
            ? shadeRgb([194, 112, 130], shade, 0.26)
            : shadeRgb([107, 168, 152], shade, 0.14),
          stroke: isWall ? "rgba(194,112,130,0.52)" : "rgba(107,168,152,0.38)",
          lineWidth: isWall ? 0.75 : 0.6,
        });
      }
    }

    items.sort((a, b) => b.depth - a.depth);
    for (const item of items) {
      ctx.beginPath();
      ctx.moveTo(item.pts[0][0], item.pts[0][1]);
      ctx.lineTo(item.pts[1][0], item.pts[1][1]);
      ctx.lineTo(item.pts[2][0], item.pts[2][1]);
      ctx.lineTo(item.pts[3][0], item.pts[3][1]);
      ctx.closePath();
      ctx.fillStyle = item.fill;
      ctx.fill();
      ctx.strokeStyle = item.stroke;
      ctx.lineWidth = item.lineWidth;
      ctx.stroke();
    }

    // Orientation triad
    const triX = 36;
    const triY = size.h - 32;
    const triLen = 20;
    const axes: Array<{ label: string; v: Vec3; color: string }> = [
      { label: "X", v: { x: 1, y: 0, z: 0 }, color: "#c97a7a" },
      { label: "Y", v: { x: 0, y: 1, z: 0 }, color: "#79ad8a" },
      { label: "Z", v: { x: 0, y: 0, z: 1 }, color: "#6c9dc2" },
    ];
    ctx.font = "10px ui-monospace, SFMono-Regular, Menlo, monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    for (const ax of axes) {
      const rx = ax.v.x * cosY - ax.v.y * sinY;
      const ry = ax.v.x * sinY + ax.v.y * cosY;
      const ryy = ry * sinP + ax.v.z * cosP;
      const ex = triX + rx * triLen;
      const ey = triY - ryy * triLen;
      ctx.strokeStyle = ax.color;
      ctx.lineWidth = 1.4;
      ctx.beginPath();
      ctx.moveTo(triX, triY);
      ctx.lineTo(ex, ey);
      ctx.stroke();
      ctx.fillStyle = ax.color;
      ctx.fillText(ax.label, triX + rx * (triLen + 9), triY - ryy * (triLen + 9));
    }

    const bx = bx1 - bx0;
    const by = by1 - by0;
    ctx.fillStyle = "#6c727a";
    ctx.textAlign = "right";
    ctx.font = "11px ui-monospace, SFMono-Regular, Menlo, monospace";
    ctx.fillText(`${bx.toFixed(0)} × ${by.toFixed(0)} µm · Z ×${zExag}`, size.w - 12, size.h - 14);
  }, [geometry, stats, sceneMeta, size, yaw, pitch, zoom, panX, panY, zExag, showFilaments, showVias, showPanels, showSidewalls]);

  return (
    <div className="card">
      <div className="card-head">
        <div className="card-heading">
          <span className="card-title">3D PEEC mesh</span>
          {stats && (
            <span className="card-sub">
              {stats.label} · {stats.n_filaments}F / {stats.n_panels}P / {stats.system_dim}D
            </span>
          )}
        </div>
        <div className="viewer-tools">
          <label className="chip-toggle">
            <input type="checkbox" checked={showFilaments} onChange={(e) => setShowFilaments(e.target.checked)} />
            <span>Metal</span>
          </label>
          <label className="chip-toggle">
            <input type="checkbox" checked={showVias} onChange={(e) => setShowVias(e.target.checked)} />
            <span>Vias</span>
          </label>
          <label className="chip-toggle">
            <input type="checkbox" checked={showPanels} onChange={(e) => setShowPanels(e.target.checked)} />
            <span>Panels</span>
          </label>
          <label className="chip-toggle">
            <input type="checkbox" checked={showSidewalls} onChange={(e) => setShowSidewalls(e.target.checked)} />
            <span>Walls</span>
          </label>
          <label className="z-slider" title="Vertical Z exaggeration">
            <span>Z×{zExag}</span>
            <input
              type="range"
              min={1}
              max={12}
              step={1}
              value={zExag}
              onChange={(e) => setZExag(Number(e.target.value))}
            />
          </label>
          <button type="button" className="btn-ghost" onClick={resetView}>
            <IconReset size={12} />
            <span>Reset</span>
          </button>
        </div>
      </div>

      <div
        ref={hostRef}
        className="viewer-stage"
        onContextMenu={(e) => e.preventDefault()}
        onDoubleClick={resetView}
        onPointerDown={(e) => {
          dragRef.current = {
            active: true,
            pan: e.shiftKey || e.button === 2,
            x: e.clientX,
            y: e.clientY,
          };
          e.currentTarget.setPointerCapture(e.pointerId);
        }}
        onPointerMove={(e) => {
          if (!dragRef.current.active) return;
          const dx = e.clientX - dragRef.current.x;
          const dy = e.clientY - dragRef.current.y;
          dragRef.current.x = e.clientX;
          dragRef.current.y = e.clientY;
          if (dragRef.current.pan) {
            setPanX((v) => v + dx);
            setPanY((v) => v + dy);
          } else {
            setYaw((v) => v + dx * 0.0085);
            setPitch((v) => Math.max(-1.48, Math.min(1.48, v + dy * 0.0085)));
          }
        }}
        onPointerUp={() => {
          dragRef.current.active = false;
        }}
      >
        <canvas ref={canvasRef} className="viewer-canvas" />
      </div>

      <div className="viewer-footer">
        <div className="viewer-legend">
          <span><i style={{ background: "#d98a2b" }} />Top metal</span>
          <span><i style={{ background: "#5ea3b8" }} />Lower metal</span>
          <span><i style={{ background: "#d6be76" }} />Via</span>
          <span><i style={{ background: "#6ba898" }} />Panel</span>
          <span><i style={{ background: "#c27082" }} />Sidewall</span>
        </div>
        <span>Drag: orbit · Shift/right: pan · Wheel: zoom</span>
      </div>
    </div>
  );
}
