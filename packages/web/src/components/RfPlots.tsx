import { useMemo, useState } from "react";
import type { ComplexVal, PointExport, SweepSummary } from "../types";

interface PlotsProps {
  points: PointExport[];
  summary: SweepSummary | null;
}

const W = 460;
const H = 225;
const PAD = { l: 52, r: 52, t: 18, b: 32 };

function niceLogTicks(fMin: number, fMax: number): number[] {
  const candidates = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 30, 50, 65, 100, 200];
  const inside = candidates.filter((c) => c >= fMin * 0.98 && c <= fMax * 1.02);
  if (inside.length >= 2) return inside;
  return [fMin, Math.sqrt(fMin * fMax), fMax];
}

function fmtFreq(f: number): string {
  if (f >= 10) return f.toFixed(0);
  if (f >= 1) return f.toFixed(1).replace(/\.0$/, "");
  return f.toFixed(2).replace(/0$/, "");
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
    lo -= Math.max(1, Math.abs(lo) * 0.2);
    hi += Math.max(1, Math.abs(hi) * 0.2);
  }
  const margin = (hi - lo) * padFrac;
  return [lo - margin, hi + margin];
}

export function SmithChart({ points }: { points: PointExport[] }) {
  const [hoverIdx, setHoverIdx] = useState<number | null>(null);
  const S = 320;
  const cx = S / 2;
  const cy = S / 2;
  const R = 132;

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
        .filter((p) => p.n_ports >= 2 && p.s_matrix.length >= 4)
        .map((p) => ({ f: p.freq_ghz, s: p.s_matrix[3] })),
    [points]
  );

  const active = hoverIdx !== null ? s11Pts[hoverIdx] : null;
  const active22 = hoverIdx !== null && hoverIdx < s22Pts.length ? s22Pts[hoverIdx] : null;

  return (
    <div className="card plot-card smith-card">
      <div className="card-head">
        <div>
          <span className="card-title">Smith Chart</span>
          <span className="card-sub">S11 (amber) · S22 (cyan)</span>
        </div>
        {active ? (
          <span className="hover-readout">
            {active.f.toFixed(2)} GHz · S11={active.s.re.toFixed(2)}
            {active.s.im >= 0 ? "+" : ""}
            {active.s.im.toFixed(2)}j
            {active22 ? ` · S22=${active22.s.re.toFixed(2)}${active22.s.im >= 0 ? "+" : ""}${active22.s.im.toFixed(2)}j` : ""}
          </span>
        ) : (
          <span className="card-sub">Z₀ = 50 Ω</span>
        )}
      </div>

      <svg viewBox={`0 0 ${S} ${S}`} className="smith-svg">
        <defs>
          <clipPath id="smith-unit-clip">
            <circle cx={cx} cy={cy} r={R} />
          </clipPath>
        </defs>

        <circle cx={cx} cy={cy} r={R} fill="#0a1020" stroke="#334155" strokeWidth="1.2" />

        <g clipPath="url(#smith-unit-clip)" stroke="rgba(100,116,139,0.28)" strokeWidth="0.9" fill="none">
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

        <g fontSize="9" fill="#64748b" fontFamily="ui-monospace,monospace" textAnchor="middle">
          <text x={cx - R - 10} y={cy + 3}>0</text>
          <text x={cx + R + 10} y={cy + 3}>∞</text>
          <text x={cx} y={cy - R - 6}>+j1</text>
          <text x={cx} y={cy + R + 12}>-j1</text>
          <text x={cx} y={cy + 11} fill="#475569">1.0</text>
        </g>

        {s22Pts.length > 1 && (
          <polyline
            fill="none"
            stroke="#22d3ee"
            strokeWidth="2"
            strokeDasharray="4 3"
            opacity="0.9"
            points={toPolyline(s22Pts.map((p) => toXY(p.s)))}
          />
        )}
        {s11Pts.length > 1 && (
          <polyline
            fill="none"
            stroke="#f59e0b"
            strokeWidth="2.2"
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
              r={isHot ? 5.5 : isEnd ? 3.8 : 2.5}
              fill={idx === 0 ? "#4ade80" : isHot ? "#fde68a" : "#f59e0b"}
              stroke="#0a1020"
              strokeWidth="1"
              style={{ cursor: "crosshair" }}
              onMouseEnter={() => setHoverIdx(idx)}
              onMouseLeave={() => setHoverIdx(null)}
            />
          );
        })}

        {hoverIdx !== null && active22 && (() => {
          const [x, y] = toXY(active22.s);
          return <circle cx={x} cy={y} r={4.5} fill="#22d3ee" stroke="#0a1020" strokeWidth="1" />;
        })()}
      </svg>
    </div>
  );
}

export function RfPlots({ points, summary }: PlotsProps) {
  const [hoverIdx, setHoverIdx] = useState<number | null>(null);

  const fMin = points.length > 0 ? points[0].freq_ghz : 0.1;
  const fMax = points.length > 1 ? points[points.length - 1].freq_ghz : Math.max(fMin * 10, 65);
  const logMin = Math.log10(Math.max(fMin, 1e-4));
  const logMax = Math.log10(Math.max(fMax, fMin * 1.01));
  const xMap = (f: number) =>
    PAD.l + ((Math.log10(Math.max(f, 1e-4)) - logMin) / Math.max(1e-9, logMax - logMin)) * (W - PAD.l - PAD.r);
  const ticks = niceLogTicks(fMin, fMax);

  const onHover = (e: React.MouseEvent<SVGSVGElement>) => {
    if (points.length === 0) return;
    const rect = e.currentTarget.getBoundingClientRect();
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

  // --- Plot 1: L_diff & Q_diff ---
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

  // --- Plot 2: R_diff ---
  const rVals = points.map((p) => p.r_diff_ohm).filter((v): v is number => v !== null);
  const [rLo, rHi] = bounds(rVals, 0, 10, 0.1);
  const yR = (v: number) => H - PAD.b - ((v - rLo) / Math.max(1e-9, rHi - rLo)) * (H - PAD.t - PAD.b);
  const rCoords = points
    .filter((p) => p.r_diff_ohm !== null)
    .map((p): [number, number] => [xMap(p.freq_ghz), yR(p.r_diff_ohm as number)]);

  // --- Plot 3: S11 / S21 dB ---
  const sVals = points.flatMap((p) => (p.s21_db !== null ? [p.s11_db, p.s21_db] : [p.s11_db]));
  const sLo = sVals.length ? Math.floor(Math.min(...sVals, -20) / 10) * 10 : -50;
  const sHi = 2;
  const yS = (v: number) => H - PAD.b - ((clamp(v, sLo, sHi) - sLo) / Math.max(1e-9, sHi - sLo)) * (H - PAD.t - PAD.b);
  const s11Coords = points.map((p): [number, number] => [xMap(p.freq_ghz), yS(p.s11_db)]);
  const s21Coords = points
    .filter((p) => p.s21_db !== null)
    .map((p): [number, number] => [xMap(p.freq_ghz), yS(p.s21_db as number)]);

  const srfX =
    summary?.srf_ghz && summary.srf_ghz >= fMin && summary.srf_ghz <= fMax ? xMap(summary.srf_ghz) : null;

  const renderGrid = (leftLabels: number[], mapLeft: (v: number) => number, rightLabels?: number[], mapRight?: (v: number) => number) => (
    <g>
      {leftLabels.map((v, i) => (
        <g key={`gl-${i}`}>
          <line x1={PAD.l} y1={mapLeft(v)} x2={W - PAD.r} y2={mapLeft(v)} stroke="rgba(100,116,139,0.2)" strokeWidth="0.8" />
          <text x={PAD.l - 6} y={mapLeft(v) + 3} fontSize="9.5" fill="#94a3b8" textAnchor="end" fontFamily="ui-monospace,monospace">
            {Math.abs(v) >= 10 ? v.toFixed(0) : v.toFixed(2).replace(/\.00$/, "")}
          </text>
        </g>
      ))}
      {rightLabels && mapRight && rightLabels.map((v, i) => (
        <text key={`gr-${i}`} x={W - PAD.r + 6} y={mapRight(v) + 3} fontSize="9.5" fill="#2dd4bf" textAnchor="start" fontFamily="ui-monospace,monospace">
          {v.toFixed(0)}
        </text>
      ))}
      {ticks.map((t) => (
        <g key={`tx-${t}`}>
          <line x1={xMap(t)} y1={PAD.t} x2={xMap(t)} y2={H - PAD.b} stroke="rgba(100,116,139,0.14)" strokeWidth="0.8" />
          <text x={xMap(t)} y={H - PAD.b + 14} fontSize="9.5" fill="#94a3b8" textAnchor="middle" fontFamily="ui-monospace,monospace">
            {fmtFreq(t)}
          </text>
        </g>
      ))}
      <rect x={PAD.l} y={PAD.t} width={W - PAD.l - PAD.r} height={H - PAD.t - PAD.b} fill="none" stroke="#253252" strokeWidth="1" />
      <text x={W / 2} y={H - 5} fontSize="9.5" fill="#64748b" textAnchor="middle" fontFamily="ui-monospace,monospace">
        Frequency [GHz] (log)
      </text>
      {srfX !== null && (
        <g>
          <line x1={srfX} y1={PAD.t} x2={srfX} y2={H - PAD.b} stroke="#f43f5e" strokeWidth="1" strokeDasharray="3 3" />
          <text x={srfX + 3} y={PAD.t + 10} fontSize="8.5" fill="#fb7185" fontFamily="ui-monospace,monospace">
            SRF
          </text>
        </g>
      )}
      {hotX !== null && (
        <line x1={hotX} y1={PAD.t} x2={hotX} y2={H - PAD.b} stroke="rgba(226,232,240,0.45)" strokeWidth="1" strokeDasharray="2 2" />
      )}
    </g>
  );

  const linSteps = (lo: number, hi: number, n = 4) =>
    Array.from({ length: n + 1 }, (_, i) => lo + (i / n) * (hi - lo));

  return (
    <div className="plots-grid">
      <div className="card plot-card">
        <div className="card-head">
          <div>
            <span className="card-title">L_diff &amp; Q_diff</span>
            <span className="card-sub">L [nH] (amber) · Q (teal)</span>
          </div>
          {hot && (
            <span className="hover-readout">
              {hot.freq_ghz.toFixed(2)} GHz · L={hot.l_diff_nh?.toFixed(4) ?? "—"} nH · Q={hot.q_diff?.toFixed(2) ?? "—"}
            </span>
          )}
        </div>
        <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
          {renderGrid(linSteps(lLo, lHi), yL, linSteps(qLo, qHi), yQ)}
          {lCoords.length > 1 && <polyline fill="none" stroke="#f59e0b" strokeWidth="2.1" points={toPolyline(lCoords)} />}
          {qCoords.length > 1 && <polyline fill="none" stroke="#2dd4bf" strokeWidth="2.1" points={toPolyline(qCoords)} />}
          {summary?.q_peak !== null && summary?.f_q_peak_ghz !== null && summary && (
            <circle
              cx={xMap(summary.f_q_peak_ghz)}
              cy={yQ(summary.q_peak)}
              r={4.2}
              fill="#2dd4bf"
              stroke="#0a1020"
              strokeWidth="1.2"
            />
          )}
        </svg>
      </div>

      <div className="card plot-card">
        <div className="card-head">
          <div>
            <span className="card-title">R_diff [Ω]</span>
            <span className="card-sub">Skin effect &amp; slab loss</span>
          </div>
          {hot && (
            <span className="hover-readout">
              {hot.freq_ghz.toFixed(2)} GHz · R={hot.r_diff_ohm?.toFixed(4) ?? "—"} Ω
            </span>
          )}
        </div>
        <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
          {renderGrid(linSteps(rLo, rHi), yR)}
          {rCoords.length > 1 && <polyline fill="none" stroke="#fb7185" strokeWidth="2.1" points={toPolyline(rCoords)} />}
        </svg>
      </div>

      <div className="card plot-card">
        <div className="card-head">
          <div>
            <span className="card-title">S-Parameters [dB]</span>
            <span className="card-sub">S11 (amber) · S21 (cyan)</span>
          </div>
          {hot && (
            <span className="hover-readout">
              {hot.freq_ghz.toFixed(2)} GHz · S11={hot.s11_db.toFixed(2)} dB · S21={hot.s21_db?.toFixed(2) ?? "—"} dB
            </span>
          )}
        </div>
        <svg viewBox={`0 0 ${W} ${H}`} className="plot-svg" onMouseMove={onHover} onMouseLeave={() => setHoverIdx(null)}>
          {renderGrid(linSteps(sLo, sHi, 4), yS)}
          {s11Coords.length > 1 && <polyline fill="none" stroke="#f59e0b" strokeWidth="2.1" points={toPolyline(s11Coords)} />}
          {s21Coords.length > 1 && <polyline fill="none" stroke="#38bdf8" strokeWidth="2.1" points={toPolyline(s21Coords)} />}
        </svg>
      </div>
    </div>
  );
}
