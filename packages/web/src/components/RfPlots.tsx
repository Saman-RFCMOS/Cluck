import { useMemo, useState } from "react";
import type { MouseEvent } from "react";
import type { ComplexVal, PointExport, SweepSummary } from "../types";

interface PlotsProps {
  points: PointExport[];
  summary: SweepSummary | null;
  isBalun?: boolean;
}

const W = 460;
const H = 224;
const PAD = { l: 48, r: 44, t: 16, b: 32 };

const COLOR_PRIMARY = "#d98a2b";
const COLOR_SECONDARY = "#5ea3b8";
const COLOR_RESIST = "#c96268";
const COLOR_TERTIARY = "#6ab082";
const GRID_MAJOR = "rgba(255,255,255,0.07)";
const GRID_MINOR = "rgba(255,255,255,0.045)";
const FRAME_LINE = "rgba(255,255,255,0.12)";
const TICK_TEXT = "#6c727a";

function niceLogTicks(fMin: number, fMax: number): number[] {
  const candidates = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 30, 50, 65, 100, 110];
  const inside = candidates.filter((c) => c >= fMin * 0.98 && c <= fMax * 1.02);
  if (inside.length >= 2) return inside;
  return [fMin, Math.sqrt(fMin * fMax), fMax];
}

function fmtFreq(f: number): string {
  if (f >= 10) return f.toFixed(0);
  if (f >= 1) return f.toFixed(1).replace(/\.0$/, "");
  return f.toFixed(2).replace(/0$/, "");
}

function fmtTick(v: number, span: number): string {
  if (span < 1.5) return v.toFixed(2);
  if (Math.abs(v) >= 10 || span >= 20) return v.toFixed(0);
  return v.toFixed(1).replace(/\.0$/, "");
}

function clamp(v: number, lo: number, hi: number): number {
  return Math.max(lo, Math.min(hi, v));
}

function toPolyline(coords: Array<[number, number]>): string {
  return coords.map(([x, y]) => `${x.toFixed(2)},${y.toFixed(2)}`).join(" ");
}

function bounds(vals: number[], fallbackLo: number, fallbackHi: number, padFrac = 0.08): [number, number] {
  const finite = vals.filter((v) => Number.isFinite(v));
  if (finite.length === 0) return [fallbackLo, fallbackHi];
  let lo = Math.min(...finite);
  let hi = Math.max(...finite);
  if (Math.abs(hi - lo) < 1e-9) {
    lo -= Math.max(0.5, Math.abs(lo) * 0.2);
    hi += Math.max(0.5, Math.abs(hi) * 0.2);
  }
  const margin = (hi - lo) * padFrac;
  return [lo - margin, hi + margin];
}

function sDb(p: PointExport, row: number, col: number): number | null {
  const idx = row * p.n_ports + col;
  if (idx >= p.s_matrix.length) return null;
  const c = p.s_matrix[idx];
  return 20 * Math.log10(Math.max(Math.hypot(c.re, c.im), 1e-15));
}

export function SmithChart({ points }: { points: PointExport[] }) {
  const [hoverIdx, setHoverIdx] = useState<number | null>(null);
  const S = 320;
  const cx = S / 2;
  const cy = S / 2;
  const R = 130;

  const toXY = (c: ComplexVal): [number, number] => [cx + c.re * R, cy - c.im * R];
  const rCircles = [0.2, 0.5, 1, 2, 5];
  const xArcs = [0.5, 1, 2];

  const s11Pts = useMemo(
    () => points.filter((p) => p.s_matrix.length >= 1).map((p) => ({ f: p.freq_ghz, s: p.s_matrix[0] })),
    [points]
  );
  const s22Pts = useMemo(
    () =>
      points
        .filter((p) => p.n_ports >= 2 && p.s_matrix.length > p.n_ports + 1)
        .map((p) => ({ f: p.freq_ghz, s: p.s_matrix[p.n_ports + 1] })),
    [points]
  );

  const active = hoverIdx !== null && hoverIdx < s11Pts.length ? s11Pts[hoverIdx] : null;
  const active22 = hoverIdx !== null && hoverIdx < s22Pts.length ? s22Pts[hoverIdx] : null;

  return (
    <div className="card">
      <div className="card-head">
        <div className="card-heading">
          <span className="card-title">Smith chart</span>
          <span className="legend-inline">
            <span className="legend-item">
              <i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />
              S11
            </span>
            <span className="legend-item">
              <i className="legend-swatch" style={{ background: COLOR_SECONDARY }} />
              S22
            </span>
          </span>
        </div>
        {active ? (
          <span className="hover-readout">
            {active.f.toFixed(2)} GHz · {active.s.re.toFixed(2)}
            {active.s.im >= 0 ? "+" : ""}
            {active.s.im.toFixed(2)}j
            {active22 ? ` / ${active22.s.re.toFixed(2)}${active22.s.im >= 0 ? "+" : ""}${active22.s.im.toFixed(2)}j` : ""}
          </span>
        ) : (
          <span className="card-sub">Z₀ = 50 Ω</span>
        )}
      </div>

      <div className="smith-wrap">
        <svg viewBox={`0 0 ${S} ${S}`} className="smith-svg">
          <defs>
            <clipPath id="smith-unit-clip">
              <circle cx={cx} cy={cy} r={R} />
            </clipPath>
          </defs>

          <circle cx={cx} cy={cy} r={R} fill="#0e0f12" stroke="rgba(255,255,255,0.18)" strokeWidth="1" />

          <g clipPath="url(#smith-unit-clip)" stroke="rgba(255,255,255,0.09)" strokeWidth="0.85" fill="none">
            <line x1={cx - R} y1={cy} x2={cx + R} y2={cy} />
            {rCircles.map((r) => {
              const cr = R / (1 + r);
              const ccx = cx + (r / (1 + r)) * R;
              return <circle key={r} cx={ccx} cy={cy} r={cr} />;
            })}
            {xArcs.map((x) => {
              const cr = R / x;
              return (
                <g key={x}>
                  <circle cx={cx + R} cy={cy - cr} r={cr} />
                  <circle cx={cx + R} cy={cy + cr} r={cr} />
                </g>
              );
            })}
          </g>

          <g fontSize="9.5" fill={TICK_TEXT} fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace" textAnchor="middle">
            <text x={cx - R - 11} y={cy + 3}>0</text>
            <text x={cx + R + 11} y={cy + 3}>∞</text>
            <text x={cx} y={cy - R - 7}>+j1</text>
            <text x={cx} y={cy + R + 13}>−j1</text>
            <text x={cx} y={cy + 12} fill="#50555d">1.0</text>
          </g>

          {s22Pts.length > 1 && (
            <polyline
              fill="none"
              stroke={COLOR_SECONDARY}
              strokeWidth="1.75"
              strokeDasharray="4 3"
              opacity="0.9"
              points={toPolyline(s22Pts.map((p) => toXY(p.s)))}
            />
          )}
          {s11Pts.length > 1 && (
            <polyline
              fill="none"
              stroke={COLOR_PRIMARY}
              strokeWidth="2"
              points={toPolyline(s11Pts.map((p) => toXY(p.s)))}
            />
          )}

          {s11Pts.map((p, idx) => {
            const [x, y] = toXY(p.s);
            const isEnd = idx === 0 || idx === s11Pts.length - 1;
            const isHot = idx === hoverIdx;
            return (
              <circle
                key={`s11-${idx}`}
                cx={x}
                cy={y}
                r={isHot ? 5 : isEnd ? 3.5 : 2.3}
                fill={idx === 0 ? "#55a571" : isHot ? "#f3c78a" : COLOR_PRIMARY}
                stroke="#0e0f12"
                strokeWidth="1"
                style={{ cursor: "crosshair" }}
                onMouseEnter={() => setHoverIdx(idx)}
                onMouseLeave={() => setHoverIdx(null)}
              />
            );
          })}

          {hoverIdx !== null && active22 && (() => {
            const [x, y] = toXY(active22.s);
            return <circle cx={x} cy={y} r={4} fill={COLOR_SECONDARY} stroke="#0e0f12" strokeWidth="1" />;
          })()}
        </svg>
      </div>
    </div>
  );
}

export function RfPlots({ points, summary, isBalun = false }: PlotsProps) {
  const [hoverIdx, setHoverIdx] = useState<number | null>(null);

  const nPorts = points[0]?.n_ports ?? 2;
  const fMin = points.length > 0 ? points[0].freq_ghz : 0.1;
  const fMax = points.length > 1 ? points[points.length - 1].freq_ghz : Math.max(fMin * 10, 65);
  const logMin = Math.log10(Math.max(fMin, 1e-4));
  const logMax = Math.log10(Math.max(fMax, fMin * 1.01));
  const xMap = (f: number) =>
    PAD.l + ((Math.log10(Math.max(f, 1e-4)) - logMin) / Math.max(1e-9, logMax - logMin)) * (W - PAD.l - PAD.r);
  const ticks = niceLogTicks(fMin, fMax);

  const onHover = (e: MouseEvent<SVGSVGElement>) => {
    if (points.length === 0) return;
    const rect = e.currentTarget.getBoundingClientRect();
    if (rect.width <= 0) return;
    const sx = ((e.clientX - rect.left) / rect.width) * W;
    let best = 0;
    let bestDist = Infinity;
    for (let i = 0; i < points.length; i++) {
      const d = Math.abs(xMap(points[i].freq_ghz) - sx);
      if (d < bestDist) {
        bestDist = d;
        best = i;
      }
    }
    setHoverIdx(best);
  };

  const hot = hoverIdx !== null && hoverIdx < points.length ? points[hoverIdx] : null;
  const hotX = hot ? xMap(hot.freq_ghz) : null;

  const linSteps = (lo: number, hi: number, n = 4) =>
    Array.from({ length: n + 1 }, (_, i) => lo + (i / n) * (hi - lo));

  const srfX =
    nPorts < 4 && summary?.srf_ghz != null && summary.srf_ghz >= fMin && summary.srf_ghz <= fMax
      ? xMap(summary.srf_ghz)
      : null;

  const renderGrid = (
    leftLabels: number[],
    mapLeft: (v: number) => number,
    rightLabels?: number[],
    mapRight?: (v: number) => number,
    rightColor = COLOR_SECONDARY
  ) => {
    const lSpan = leftLabels.length >= 2 ? leftLabels[leftLabels.length - 1] - leftLabels[0] : 1;
    const rSpan = rightLabels && rightLabels.length >= 2 ? rightLabels[rightLabels.length - 1] - rightLabels[0] : 1;
    const clampX = (f: number) => Math.max(PAD.l, Math.min(W - PAD.r, xMap(f)));
    const bands: Array<{ lo: number; hi: number; fill: string; key: string }> = [
      { lo: 65, hi: 80, fill: "rgba(251,191,36,0.06)", key: "band-65-80" },
      { lo: 80, hi: 110, fill: "rgba(249,115,22,0.08)", key: "band-80-110" },
      { lo: 110, hi: fMax, fill: "rgba(248,113,113,0.12)", key: "band-110-plus" },
    ];
    const cutoffs: Array<{ f: number; label: string; color: string }> = [
      { f: 65, label: "65G", color: "rgba(251,191,36,0.55)" },
      { f: 80, label: "80G", color: "rgba(249,115,22,0.60)" },
      { f: 110, label: "110G", color: "rgba(248,113,113,0.70)" },
    ];
    const nonPassivePts = points.filter((pt) => pt.min_passivity_margin < 0);
    return (
      <g>
        {/* cluck-validity-bands */}
        {bands.map((b) => {
          if (b.hi <= b.lo || fMax <= b.lo || fMin >= b.hi) return null;
          const x0 = clampX(b.lo);
          const x1 = clampX(b.hi);
          if (x1 <= x0) return null;
          return (
            <rect
              key={b.key}
              x={x0}
              y={PAD.t}
              width={x1 - x0}
              height={H - PAD.t - PAD.b}
              fill={b.fill}
              pointerEvents="none"
            />
          );
        })}
        {cutoffs.map((c) => {
          if (c.f <= fMin * 1.001 || c.f >= fMax * 0.999) return null;
          const cx = xMap(c.f);
          return (
            <g key={`cut-${c.f}`} pointerEvents="none">
              <line
                x1={cx}
                y1={PAD.t}
                x2={cx}
                y2={H - PAD.b}
                stroke={c.color}
                strokeWidth="0.9"
                strokeDasharray="3,3"
              />
              <text
                x={cx + 2}
                y={PAD.t + 9}
                fontSize="8"
                fill={c.color}
                fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace"
              >
                {c.label}
              </text>
            </g>
          );
        })}
        {nonPassivePts.map((pt) => {
          const px = xMap(pt.freq_ghz);
          return (
            <g key={`np-${pt.freq_ghz}`} pointerEvents="none">
              <line
                x1={px}
                y1={PAD.t}
                x2={px}
                y2={H - PAD.b}
                stroke="rgba(248,113,113,0.45)"
                strokeWidth="1"
                strokeDasharray="2,2"
              />
              <circle cx={px} cy={PAD.t + 4} r="2.2" fill="#f87171">
                <title>{`Non-passive at ${pt.freq_ghz.toFixed(1)} GHz (eig ${pt.min_passivity_margin.toExponential(2)})`}</title>
              </circle>
            </g>
          );
        })}
        {leftLabels.map((v, i) => (
          <g key={`gl-${i}`}>
            <line x1={PAD.l} y1={mapLeft(v)} x2={W - PAD.r} y2={mapLeft(v)} stroke={GRID_MAJOR} strokeWidth="0.8" />
            <text
              x={PAD.l - 6}
              y={mapLeft(v) + 3}
              fontSize="9.5"
              fill={TICK_TEXT}
              textAnchor="end"
              fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace"
            >
              {fmtTick(v, lSpan)}
            </text>
          </g>
        ))}
        {rightLabels && mapRight && rightLabels.map((v, i) => (
          <text
            key={`gr-${i}`}
            x={W - PAD.r + 6}
            y={mapRight(v) + 3}
            fontSize="9.5"
            fill={rightColor}
            textAnchor="start"
            fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace"
          >
            {fmtTick(v, rSpan)}
          </text>
        ))}
        {ticks.map((t) => (
          <g key={`tx-${t}`}>
            <line x1={xMap(t)} y1={PAD.t} x2={xMap(t)} y2={H - PAD.b} stroke={GRID_MINOR} strokeWidth="0.8" />
            <text
              x={xMap(t)}
              y={H - PAD.b + 14}
              fontSize="9.5"
              fill={TICK_TEXT}
              textAnchor="middle"
              fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace"
            >
              {fmtFreq(t)}
            </text>
          </g>
        ))}
        <rect x={PAD.l} y={PAD.t} width={W - PAD.l - PAD.r} height={H - PAD.t - PAD.b} fill="none" stroke={FRAME_LINE} strokeWidth="1" />
        <text
          x={W / 2}
          y={H - 5}
          fontSize="9.5"
          fill={TICK_TEXT}
          textAnchor="middle"
          fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace"
        >
          Frequency [GHz]
        </text>
        {srfX !== null && (
          <g>
            <line x1={srfX} y1={PAD.t} x2={srfX} y2={H - PAD.b} stroke={COLOR_RESIST} strokeWidth="1" strokeDasharray="3 3" />
            <text
              x={srfX + 4}
              y={PAD.t + 10}
              fontSize="8.5"
              fill={COLOR_RESIST}
              fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace"
            >
              SRF
            </text>
          </g>
        )}
        {hotX !== null && (
          <line x1={hotX} y1={PAD.t} x2={hotX} y2={H - PAD.b} stroke="rgba(230,232,235,0.28)" strokeWidth="1" strokeDasharray="2 2" />
        )}
      </g>
    );
  };

  if (nPorts === 4 && isBalun) {
    const sdVals = points.filter((p) => p.balun !== null).map((p) => -(p.balun!.il_diff_db));
    const s11Vals = points.filter((p) => p.balun !== null).map((p) => p.balun!.s11_db);
    const sLo = sdVals.length || s11Vals.length ? Math.floor(Math.min(...sdVals, ...s11Vals, -20) / 5) * 5 : -30;
    const sHi = 2;
    const yS = (v: number) => H - PAD.b - ((clamp(v, sLo, sHi) - sLo) / Math.max(1e-9, sHi - sLo)) * (H - PAD.t - PAD.b);

    const daVals = points.filter((p) => p.balun !== null).map((p) => p.balun!.amp_imb_db);
    const dpVals = points.filter((p) => p.balun !== null).map((p) => p.balun!.phase_imb_deg);
    const [daLo, daHi] = bounds(daVals, -2, 2, 0.14);
    const [dpLo, dpHi] = bounds(dpVals, -30, 30, 0.14);
    const yDa = (v: number) => H - PAD.b - ((v - daLo) / Math.max(1e-9, daHi - daLo)) * (H - PAD.t - PAD.b);
    const yDp = (v: number) => H - PAD.b - ((v - dpLo) / Math.max(1e-9, dpHi - dpLo)) * (H - PAD.t - PAD.b);

    const cmrrVals = points.filter((p) => p.balun !== null).map((p) => p.balun!.cmrr_db);
    const kVals = points.filter((p) => p.xfmr !== null).map((p) => p.xfmr!.k);
    const [cLo, cHi] = bounds(cmrrVals, 0, 35, 0.1);
    const [kLo, kHi] = bounds(kVals, 0, 1, 0.1);
    const yC = (v: number) => H - PAD.b - ((v - cLo) / Math.max(1e-9, cHi - cLo)) * (H - PAD.t - PAD.b);
    const yK = (v: number) => H - PAD.b - ((v - kLo) / Math.max(1e-9, kHi - kLo)) * (H - PAD.t - PAD.b);

    const sdCoords = points.filter((p) => p.balun !== null).map((p): [number, number] => [xMap(p.freq_ghz), yS(-p.balun!.il_diff_db)]);
    const rlCoords = points.filter((p) => p.balun !== null).map((p): [number, number] => [xMap(p.freq_ghz), yS(p.balun!.s11_db)]);
    const daCoords = points.filter((p) => p.balun !== null).map((p): [number, number] => [xMap(p.freq_ghz), yDa(p.balun!.amp_imb_db)]);
    const dpCoords = points.filter((p) => p.balun !== null).map((p): [number, number] => [xMap(p.freq_ghz), yDp(p.balun!.phase_imb_deg)]);
    const cCoords = points.filter((p) => p.balun !== null).map((p): [number, number] => [xMap(p.freq_ghz), yC(p.balun!.cmrr_db)]);
    const kCoords = points.filter((p) => p.xfmr !== null).map((p): [number, number] => [xMap(p.freq_ghz), yK(p.xfmr!.k)]);

    return (
      <div className="plots-grid">
        <div className="card">
          <div className="card-head">
            <div className="card-heading">
              <span className="card-title">Balun |Sd21| &amp; S11 [dB]</span>
              <span className="legend-inline">
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />|Sd21|</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_SECONDARY }} />S11</span>
              </span>
            </div>
            {hot?.balun && (
              <span className="hover-readout">
                {hot.freq_ghz.toFixed(2)} GHz · IL {hot.balun.il_diff_db.toFixed(2)} · S11 {hot.balun.s11_db.toFixed(2)} dB
              </span>
            )}
          </div>
          <div className="plot-body">
            <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
              {renderGrid(linSteps(sLo, sHi, 4), yS)}
              {sdCoords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(sdCoords)} />}
              {rlCoords.length > 1 && <polyline fill="none" stroke={COLOR_SECONDARY} strokeWidth="1.9" points={toPolyline(rlCoords)} />}
              {hot?.balun && (
                <>
                  <circle cx={xMap(hot.freq_ghz)} cy={yS(-hot.balun.il_diff_db)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
                  <circle cx={xMap(hot.freq_ghz)} cy={yS(hot.balun.s11_db)} r={3.2} fill={COLOR_SECONDARY} stroke="#0e0f12" strokeWidth="1" />
                </>
              )}
            </svg>
          </div>
        </div>

        <div className="card">
          <div className="card-head">
            <div className="card-heading">
              <span className="card-title">Amplitude &amp; phase imbalance</span>
              <span className="legend-inline">
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />ΔA [dB]</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_RESIST }} />Δφ [°]</span>
              </span>
            </div>
            {hot?.balun && (
              <span className="hover-readout">
                {hot.freq_ghz.toFixed(2)} GHz · {hot.balun.amp_imb_db.toFixed(2)} dB · {hot.balun.phase_imb_deg.toFixed(1)}°
              </span>
            )}
          </div>
          <div className="plot-body">
            <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
              {renderGrid(linSteps(daLo, daHi), yDa, linSteps(dpLo, dpHi), yDp, COLOR_RESIST)}
              {daCoords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(daCoords)} />}
              {dpCoords.length > 1 && <polyline fill="none" stroke={COLOR_RESIST} strokeWidth="1.9" points={toPolyline(dpCoords)} />}
              {hot?.balun && (
                <>
                  <circle cx={xMap(hot.freq_ghz)} cy={yDa(hot.balun.amp_imb_db)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
                  <circle cx={xMap(hot.freq_ghz)} cy={yDp(hot.balun.phase_imb_deg)} r={3.2} fill={COLOR_RESIST} stroke="#0e0f12" strokeWidth="1" />
                </>
              )}
            </svg>
          </div>
        </div>

        <div className="card">
          <div className="card-head">
            <div className="card-heading">
              <span className="card-title">CMRR &amp; coupling k</span>
              <span className="legend-inline">
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />CMRR [dB]</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_TERTIARY }} />k</span>
              </span>
            </div>
            {hot?.balun && hot?.xfmr && (
              <span className="hover-readout">
                {hot.freq_ghz.toFixed(2)} GHz · {hot.balun.cmrr_db.toFixed(1)} dB · k {hot.xfmr.k.toFixed(3)}
              </span>
            )}
          </div>
          <div className="plot-body">
            <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
              {renderGrid(linSteps(cLo, cHi), yC, linSteps(kLo, kHi), yK, COLOR_TERTIARY)}
              {cCoords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(cCoords)} />}
              {kCoords.length > 1 && <polyline fill="none" stroke={COLOR_TERTIARY} strokeWidth="1.9" points={toPolyline(kCoords)} />}
              {hot?.balun && (
                <circle cx={xMap(hot.freq_ghz)} cy={yC(hot.balun.cmrr_db)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
              )}
              {hot?.xfmr && (
                <circle cx={xMap(hot.freq_ghz)} cy={yK(hot.xfmr.k)} r={3.2} fill={COLOR_TERTIARY} stroke="#0e0f12" strokeWidth="1" />
              )}
            </svg>
          </div>
        </div>
      </div>
    );
  }

  if (nPorts === 4) {
    const lVals = points.flatMap((p) => (p.xfmr ? [p.xfmr.lp_nh, p.xfmr.ls_nh] : []));
    const kVals = points.flatMap((p) => (p.xfmr ? [p.xfmr.k] : []));
    const [lLo, lHi] = bounds(lVals, 0, 1, 0.12);
    const [kLo, kHi] = bounds(kVals, 0, 1, 0.12);
    const yL = (v: number) => H - PAD.b - ((v - lLo) / Math.max(1e-9, lHi - lLo)) * (H - PAD.t - PAD.b);
    const yK = (v: number) => H - PAD.b - ((v - kLo) / Math.max(1e-9, kHi - kLo)) * (H - PAD.t - PAD.b);

    const kqVals = points.flatMap((p) => (p.xfmr ? [p.xfmr.k_sqrt_qp_qs] : []));
    const ilVals = points.flatMap((p) => (p.xfmr?.il_min_db != null ? [p.xfmr.il_min_db] : []));
    const [kqLo, kqHi] = bounds(kqVals, 0, 20, 0.12);
    const [ilLo, ilHi] = bounds(ilVals, 0, 5, 0.15);
    const yKq = (v: number) => H - PAD.b - ((v - kqLo) / Math.max(1e-9, kqHi - kqLo)) * (H - PAD.t - PAD.b);
    const yIl = (v: number) => H - PAD.b - ((v - ilLo) / Math.max(1e-9, ilHi - ilLo)) * (H - PAD.t - PAD.b);

    const sAll = points.flatMap((p) => [sDb(p, 0, 0), sDb(p, 1, 0), sDb(p, 2, 0), sDb(p, 3, 0)].filter((v): v is number => v !== null));
    const sLo = sAll.length ? Math.floor(Math.min(...sAll, -20) / 10) * 10 : -50;
    const sHi = 2;
    const yS = (v: number) => H - PAD.b - ((clamp(v, sLo, sHi) - sLo) / Math.max(1e-9, sHi - sLo)) * (H - PAD.t - PAD.b);

    const lpCoords = points.filter((p) => p.xfmr !== null).map((p): [number, number] => [xMap(p.freq_ghz), yL(p.xfmr!.lp_nh)]);
    const lsCoords = points.filter((p) => p.xfmr !== null).map((p): [number, number] => [xMap(p.freq_ghz), yL(p.xfmr!.ls_nh)]);
    const kCoords = points.filter((p) => p.xfmr !== null).map((p): [number, number] => [xMap(p.freq_ghz), yK(p.xfmr!.k)]);
    const kqCoords = points.filter((p) => p.xfmr !== null).map((p): [number, number] => [xMap(p.freq_ghz), yKq(p.xfmr!.k_sqrt_qp_qs)]);
    const ilCoords = points.filter((p) => p.xfmr?.il_min_db != null).map((p): [number, number] => [xMap(p.freq_ghz), yIl(p.xfmr!.il_min_db!)]);
    const s11Coords = points.map((p): [number, number] => [xMap(p.freq_ghz), yS(sDb(p, 0, 0) ?? sLo)]);
    const s21Coords = points.map((p): [number, number] => [xMap(p.freq_ghz), yS(sDb(p, 1, 0) ?? sLo)]);
    const s31Coords = points.map((p): [number, number] => [xMap(p.freq_ghz), yS(sDb(p, 2, 0) ?? sLo)]);
    const s41Coords = points.map((p): [number, number] => [xMap(p.freq_ghz), yS(sDb(p, 3, 0) ?? sLo)]);

    return (
      <div className="plots-grid">
        <div className="card">
          <div className="card-head">
            <div className="card-heading">
              <span className="card-title">Lp, Ls &amp; k</span>
              <span className="legend-inline">
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />Lp</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_SECONDARY }} />Ls</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_TERTIARY }} />k</span>
              </span>
            </div>
            {hot?.xfmr && (
              <span className="hover-readout">
                {hot.freq_ghz.toFixed(2)} GHz · {hot.xfmr.lp_nh.toFixed(3)}/{hot.xfmr.ls_nh.toFixed(3)} nH · k {hot.xfmr.k.toFixed(3)}
              </span>
            )}
          </div>
          <div className="plot-body">
            <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
              {renderGrid(linSteps(lLo, lHi), yL, linSteps(kLo, kHi), yK, COLOR_TERTIARY)}
              {lpCoords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(lpCoords)} />}
              {lsCoords.length > 1 && <polyline fill="none" stroke={COLOR_SECONDARY} strokeWidth="1.9" strokeDasharray="4 2" points={toPolyline(lsCoords)} />}
              {kCoords.length > 1 && <polyline fill="none" stroke={COLOR_TERTIARY} strokeWidth="1.9" points={toPolyline(kCoords)} />}
              {hot?.xfmr && (
                <>
                  <circle cx={xMap(hot.freq_ghz)} cy={yL(hot.xfmr.lp_nh)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
                  <circle cx={xMap(hot.freq_ghz)} cy={yL(hot.xfmr.ls_nh)} r={3.2} fill={COLOR_SECONDARY} stroke="#0e0f12" strokeWidth="1" />
                  <circle cx={xMap(hot.freq_ghz)} cy={yK(hot.xfmr.k)} r={3.2} fill={COLOR_TERTIARY} stroke="#0e0f12" strokeWidth="1" />
                </>
              )}
            </svg>
          </div>
        </div>

        <div className="card">
          <div className="card-head">
            <div className="card-heading">
              <span className="card-title">|k|√(QpQs) &amp; IL_min</span>
              <span className="legend-inline">
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />FoM</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_RESIST }} />IL [dB]</span>
              </span>
            </div>
            {hot?.xfmr && (
              <span className="hover-readout">
                {hot.freq_ghz.toFixed(2)} GHz · {hot.xfmr.k_sqrt_qp_qs.toFixed(2)} · IL {hot.xfmr.il_min_db?.toFixed(2) ?? "—"} dB
              </span>
            )}
          </div>
          <div className="plot-body">
            <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
              {renderGrid(linSteps(kqLo, kqHi), yKq, linSteps(ilLo, ilHi), yIl, COLOR_RESIST)}
              {kqCoords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(kqCoords)} />}
              {ilCoords.length > 1 && <polyline fill="none" stroke={COLOR_RESIST} strokeWidth="1.9" points={toPolyline(ilCoords)} />}
              {hot?.xfmr && (
                <>
                  <circle cx={xMap(hot.freq_ghz)} cy={yKq(hot.xfmr.k_sqrt_qp_qs)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
                  {hot.xfmr.il_min_db != null && (
                    <circle cx={xMap(hot.freq_ghz)} cy={yIl(hot.xfmr.il_min_db)} r={3.2} fill={COLOR_RESIST} stroke="#0e0f12" strokeWidth="1" />
                  )}
                </>
              )}
            </svg>
          </div>
        </div>

        <div className="card">
          <div className="card-head">
            <div className="card-heading">
              <span className="card-title">S-parameters [dB]</span>
              <span className="legend-inline">
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />S11</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_SECONDARY }} />S21</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_TERTIARY }} />S31</span>
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_RESIST }} />S41</span>
              </span>
            </div>
            {hot && (
              <span className="hover-readout">
                {hot.freq_ghz.toFixed(2)} GHz · {hot.s11_db.toFixed(1)} / {hot.s21_db?.toFixed(1) ?? "—"} dB
              </span>
            )}
          </div>
          <div className="plot-body">
            <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
              {renderGrid(linSteps(sLo, sHi, 4), yS)}
              {s11Coords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(s11Coords)} />}
              {s21Coords.length > 1 && <polyline fill="none" stroke={COLOR_SECONDARY} strokeWidth="1.9" points={toPolyline(s21Coords)} />}
              {s31Coords.length > 1 && <polyline fill="none" stroke={COLOR_TERTIARY} strokeWidth="1.6" points={toPolyline(s31Coords)} />}
              {s41Coords.length > 1 && <polyline fill="none" stroke={COLOR_RESIST} strokeWidth="1.6" strokeDasharray="3 2" points={toPolyline(s41Coords)} />}
              {hot && (
                <>
                  <circle cx={xMap(hot.freq_ghz)} cy={yS(hot.s11_db)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
                  {hot.s21_db !== null && (
                    <circle cx={xMap(hot.freq_ghz)} cy={yS(hot.s21_db)} r={3.2} fill={COLOR_SECONDARY} stroke="#0e0f12" strokeWidth="1" />
                  )}
                </>
              )}
            </svg>
          </div>
        </div>
      </div>
    );
  }

  const lVals = points.map((p) => p.l_diff_nh).filter((v): v is number => v !== null);
  const qVals = points.map((p) => p.q_diff).filter((v): v is number => v !== null);
  const [lLo, lHi] = bounds(lVals, 0, 2, 0.12);
  const [qLo, qHi] = bounds(qVals, 0, 30, 0.12);
  const yL = (v: number) => H - PAD.b - ((v - lLo) / Math.max(1e-9, lHi - lLo)) * (H - PAD.t - PAD.b);
  const yQ = (v: number) => H - PAD.b - ((v - qLo) / Math.max(1e-9, qHi - qLo)) * (H - PAD.t - PAD.b);

  const lCoords = points
    .filter((p) => p.l_diff_nh !== null)
    .map((p): [number, number] => [xMap(p.freq_ghz), yL(p.l_diff_nh as number)]);
  const qCoords = points
    .filter((p) => p.q_diff !== null)
    .map((p): [number, number] => [xMap(p.freq_ghz), yQ(p.q_diff as number)]);

  const rVals = points.map((p) => p.r_diff_ohm).filter((v): v is number => v !== null);
  const [rLo, rHi] = bounds(rVals, 0, 10, 0.1);
  const yR = (v: number) => H - PAD.b - ((v - rLo) / Math.max(1e-9, rHi - rLo)) * (H - PAD.t - PAD.b);
  const rCoords = points
    .filter((p) => p.r_diff_ohm !== null)
    .map((p): [number, number] => [xMap(p.freq_ghz), yR(p.r_diff_ohm as number)]);

  const sVals = points.flatMap((p) => {
    const out = [p.s11_db];
    if (p.s21_db !== null) out.push(p.s21_db);
    if (nPorts === 3) {
      const s31 = sDb(p, 2, 0);
      if (s31 !== null) out.push(s31);
    }
    return out;
  });
  const sLo = sVals.length ? Math.floor(Math.min(...sVals, -20) / 10) * 10 : -50;
  const sHi = 2;
  const yS = (v: number) => H - PAD.b - ((clamp(v, sLo, sHi) - sLo) / Math.max(1e-9, sHi - sLo)) * (H - PAD.t - PAD.b);
  const s11Coords = points.map((p): [number, number] => [xMap(p.freq_ghz), yS(p.s11_db)]);
  const s21Coords = points
    .filter((p) => p.s21_db !== null)
    .map((p): [number, number] => [xMap(p.freq_ghz), yS(p.s21_db as number)]);
  const s31Coords = nPorts === 3
    ? points.filter((p) => sDb(p, 2, 0) !== null).map((p): [number, number] => [xMap(p.freq_ghz), yS(sDb(p, 2, 0)!)])
    : [];

  return (
    <div className="plots-grid">
      <div className="card">
        <div className="card-head">
          <div className="card-heading">
            <span className="card-title">L_diff &amp; Q_diff</span>
            <span className="legend-inline">
              <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />L [nH]</span>
              <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_SECONDARY }} />Q</span>
            </span>
          </div>
          {hot && (
            <span className="hover-readout">
              {hot.freq_ghz.toFixed(2)} GHz · {hot.l_diff_nh?.toFixed(3) ?? "—"} nH · Q {hot.q_diff?.toFixed(2) ?? "—"}
            </span>
          )}
        </div>
        <div className="plot-body">
          <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
            {renderGrid(linSteps(lLo, lHi), yL, linSteps(qLo, qHi), yQ)}
            {lCoords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(lCoords)} />}
            {qCoords.length > 1 && <polyline fill="none" stroke={COLOR_SECONDARY} strokeWidth="1.9" points={toPolyline(qCoords)} />}
            {summary && summary.q_peak != null && summary.f_q_peak_ghz != null && (
              <circle
                cx={xMap(summary.f_q_peak_ghz)}
                cy={yQ(summary.q_peak)}
                r={3.8}
                fill={COLOR_SECONDARY}
                stroke="#0e0f12"
                strokeWidth="1.2"
              />
            )}
            {hot && hot.l_diff_nh !== null && (
              <circle cx={xMap(hot.freq_ghz)} cy={yL(hot.l_diff_nh)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
            )}
            {hot && hot.q_diff !== null && (
              <circle cx={xMap(hot.freq_ghz)} cy={yQ(hot.q_diff)} r={3.2} fill={COLOR_SECONDARY} stroke="#0e0f12" strokeWidth="1" />
            )}
          </svg>
        </div>
      </div>

      <div className="card">
        <div className="card-head">
          <div className="card-heading">
            <span className="card-title">R_diff [Ω]</span>
            <span className="card-sub">Skin + substrate loss</span>
          </div>
          {hot && (
            <span className="hover-readout">
              {hot.freq_ghz.toFixed(2)} GHz · {hot.r_diff_ohm?.toFixed(4) ?? "—"} Ω
            </span>
          )}
        </div>
        <div className="plot-body">
          <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
            {renderGrid(linSteps(rLo, rHi), yR)}
            {rCoords.length > 1 && <polyline fill="none" stroke={COLOR_RESIST} strokeWidth="1.9" points={toPolyline(rCoords)} />}
            {hot && hot.r_diff_ohm !== null && (
              <circle cx={xMap(hot.freq_ghz)} cy={yR(hot.r_diff_ohm)} r={3.2} fill={COLOR_RESIST} stroke="#0e0f12" strokeWidth="1" />
            )}
          </svg>
        </div>
      </div>

      <div className="card">
        <div className="card-head">
          <div className="card-heading">
            <span className="card-title">S-parameters [dB]</span>
            <span className="legend-inline">
              <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_PRIMARY }} />S11</span>
              <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_SECONDARY }} />S21</span>
              {nPorts === 3 && (
                <span className="legend-item"><i className="legend-swatch" style={{ background: COLOR_TERTIARY }} />S31</span>
              )}
            </span>
          </div>
          {hot && (
            <span className="hover-readout">
              {hot.freq_ghz.toFixed(2)} GHz · {hot.s11_db.toFixed(2)} / {hot.s21_db?.toFixed(2) ?? "—"} dB
            </span>
          )}
        </div>
        <div className="plot-body">
          <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
            {renderGrid(linSteps(sLo, sHi, 4), yS)}
            {s11Coords.length > 1 && <polyline fill="none" stroke={COLOR_PRIMARY} strokeWidth="1.9" points={toPolyline(s11Coords)} />}
            {s21Coords.length > 1 && <polyline fill="none" stroke={COLOR_SECONDARY} strokeWidth="1.9" points={toPolyline(s21Coords)} />}
            {s31Coords.length > 1 && <polyline fill="none" stroke={COLOR_TERTIARY} strokeWidth="1.7" strokeDasharray="4 2" points={toPolyline(s31Coords)} />}
            {hot && (
              <circle cx={xMap(hot.freq_ghz)} cy={yS(hot.s11_db)} r={3.2} fill={COLOR_PRIMARY} stroke="#0e0f12" strokeWidth="1" />
            )}
            {hot && hot.s21_db !== null && (
              <circle cx={xMap(hot.freq_ghz)} cy={yS(hot.s21_db)} r={3.2} fill={COLOR_SECONDARY} stroke="#0e0f12" strokeWidth="1" />
            )}
          </svg>
        </div>
      </div>
    </div>
  );
}
