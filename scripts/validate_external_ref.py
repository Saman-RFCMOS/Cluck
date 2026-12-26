#!/usr/bin/env python3
"""Milestone C external reference validation harness for Cluck Touchstone exports.

Supports Touchstone v1 (RI/MA/DB) and basic v2 headers for 1-, 2-, 3-, and 4-port
networks. Extracts RFIC metrics matching crates/em-common/src/metrics.rs:
  - 2-port (bar, txline, ind1t, ind2t): R_diff, L_diff, Q_peak, SRF, CM/DM passivity
  - 3-port CT (ind_ct): L_diff, L_diff(CT=0), Q_peak, SRF_Y, |Z|/X sym, low-f dR
  - 4-port (xfmr_planar, xfmr_stacked, balun): Lp, Ls, M, k, |k|sqrt(QpQs), IL_min,
    SRF_p, plus 4->3 balun metrics (IL_diff, S11, dA, dPhi, CMRR)
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

FREQ_SCALE = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9}


@dataclass
class TouchstoneData:
    path: Path
    n_ports: int
    z0_ohm: float
    freq_hz: np.ndarray  # (N,)
    s: np.ndarray        # (N, P, P) complex128 (row-major S[rx, tx])


def parse_touchstone(path: Path) -> TouchstoneData:
    m = re.search(r"\.s(\d+)p$", path.name.lower())
    n_ports = int(m.group(1)) if m else 0
    f_unit = 1e9
    fmt = "ma"
    z0 = 50.0
    in_net_data = True
    is_v2 = False
    two_port_order = "21_12"
    nums: list[float] = []
    for raw in path.read_text().splitlines():
        line = raw.split("!", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            is_v2 = True
            low = line.lower()
            if low.startswith("[number of ports]"):
                n_ports = int(line.split("]", 1)[1].strip())
            elif low.startswith("[reference]"):
                vals = [float(x) for x in line.split("]", 1)[1].split()]
                if vals:
                    if max(abs(v - vals[0]) for v in vals) > 1e-6:
                        raise ValueError(f"Unequal port reference impedances unsupported: {vals}")
                    z0 = vals[0]
            elif low.startswith("[network data]"):
                in_net_data = True
            elif low.startswith(("[version]", "[number of frequencies]", "[two-port data order]", "[matrix format]")):
                if low.startswith("[two-port data order]"):
                    two_port_order = "12_21" if "12_21" in low else "21_12"
                continue
            elif low.startswith("[end]"):
                break
            else:
                in_net_data = False
            continue
        if line.startswith("#"):
            toks = line[1:].lower().split()
            i = 0
            while i < len(toks):
                t = toks[i]
                if t in FREQ_SCALE:
                    f_unit = FREQ_SCALE[t]
                elif t in ("ri", "ma", "db"):
                    fmt = t
                elif t == "r" and i + 1 < len(toks):
                    z0 = float(toks[i + 1])
                    i += 1
                i += 1
            if is_v2:
                in_net_data = False
            continue
        if not in_net_data:
            continue
        nums.extend(float(x) for x in line.split())

    if n_ports <= 0:
        raise ValueError(f"Cannot determine port count for {path.name}")
    rec_len = 1 + 2 * n_ports * n_ports
    if len(nums) == 0 or len(nums) % rec_len != 0:
        raise ValueError(f"{path.name}: expected multiple of {rec_len} numbers, got {len(nums)}")
    n_f = len(nums) // rec_len
    arr = np.asarray(nums, dtype=np.float64).reshape(n_f, rec_len)
    freq_hz = arr[:, 0] * f_unit
    pairs = arr[:, 1:].reshape(n_f, n_ports * n_ports, 2)
    a, b = pairs[..., 0], pairs[..., 1]
    if fmt == "ri":
        c = a + 1j * b
    elif fmt == "ma":
        c = a * np.exp(1j * (np.pi * b / 180.0))
    else:
        c = (10.0 ** (a / 20.0)) * np.exp(1j * (np.pi * b / 180.0))
    s = c.reshape(n_f, n_ports, n_ports)
    # Touchstone v1 2-port stores [S11, S21, S12, S22]; convert to row-major [[S11, S12], [S21, S22]]
    if n_ports == 2 and two_port_order == "21_12":
        s = np.swapaxes(s, 1, 2).copy()
    order = np.argsort(freq_hz)
    return TouchstoneData(path=path, n_ports=n_ports, z0_ohm=z0, freq_hz=freq_hz[order], s=s[order])


def write_touchstone_ri(path: Path, freq_hz: np.ndarray, s: np.ndarray, z0_ohm: float = 50.0, comments: list[str] | None = None) -> None:
    n_f, n_p, _ = s.shape
    lines = [f"! {c}" for c in (comments or [])]
    lines.append(f"# GHZ S RI R {z0_ohm:.3f}")
    for fi in range(n_f):
        row = [f"{freq_hz[fi] * 1e-9:.9g}"]
        mat = s[fi].T if n_p == 2 else s[fi]
        for v in mat.reshape(-1):
            row.append(f"{v.real:.12e}")
            row.append(f"{v.imag:.12e}")
        lines.append(" ".join(row))
    path.write_text("\n".join(lines) + "\n")


def interp_complex_matrix(f_src: np.ndarray, s_src: np.ndarray, f_dst: np.ndarray) -> np.ndarray:
    n_p = s_src.shape[1]
    out = np.empty((len(f_dst), n_p, n_p), dtype=np.complex128)
    for i in range(n_p):
        for j in range(n_p):
            yr = np.interp(f_dst, f_src, s_src[:, i, j].real)
            yi = np.interp(f_dst, f_src, s_src[:, i, j].imag)
            out[:, i, j] = yr + 1j * yi
    return out


def _s_to_z(s_mat: np.ndarray, z0: float) -> np.ndarray | None:
    ident = np.eye(s_mat.shape[0], dtype=np.complex128)
    try:
        return z0 * (ident + s_mat) @ np.linalg.inv(ident - s_mat)
    except np.linalg.LinAlgError:
        return None


def _s_to_y(s_mat: np.ndarray, z0: float) -> np.ndarray | None:
    ident = np.eye(s_mat.shape[0], dtype=np.complex128)
    try:
        return (1.0 / z0) * (ident - s_mat) @ np.linalg.inv(ident + s_mat)
    except np.linalg.LinAlgError:
        return None


def _y_to_s(y_mat: np.ndarray, z0: float) -> np.ndarray | None:
    ident = np.eye(y_mat.shape[0], dtype=np.complex128)
    try:
        return (ident - z0 * y_mat) @ np.linalg.inv(ident + z0 * y_mat)
    except np.linalg.LinAlgError:
        return None


def _find_srf_ghz(freq_hz: np.ndarray, suscep_like: np.ndarray) -> float | None:
    """First upward zero crossing of Im(Y) (or downward zero crossing of Im(Z))."""
    for i in range(len(freq_hz) - 1):
        if suscep_like[i] > 0.0 and suscep_like[i + 1] <= 0.0:
            frac = suscep_like[i] / (suscep_like[i] - suscep_like[i + 1])
            return float((freq_hz[i] + frac * (freq_hz[i + 1] - freq_hz[i])) * 1e-9)
    return None


def _wrap180(deg: float) -> float:
    return (deg + 180.0) % 360.0 - 180.0


def _il_min_db_from_sd(s_d: np.ndarray) -> float | None:
    s11, s12, s21, s22 = s_d[0, 0], s_d[0, 1], s_d[1, 0], s_d[1, 1]
    prod = abs(s12 * s21)
    if prod < 1e-18:
        return None
    det = s11 * s22 - s12 * s21
    k_rol = (1.0 - abs(s11) ** 2 - abs(s22) ** 2 + abs(det) ** 2) / (2.0 * prod)
    if k_rol >= 1.0:
        g_max = (abs(s21) / max(abs(s12), 1e-18)) * (k_rol - math.sqrt(max(k_rol * k_rol - 1.0, 0.0)))
    else:
        g_max = abs(s21) / max(abs(s12), 1e-18)
    if g_max <= 1e-18 or not math.isfinite(g_max):
        return None
    return float(-10.0 * math.log10(g_max))


def extract_metrics(ts: TouchstoneData, label: str = "") -> dict:
    n_f, n_p = len(ts.freq_hz), ts.n_ports
    ident = np.eye(n_p, dtype=np.complex128)
    passiv = np.array([float(np.min(np.linalg.eigvalsh(ident - m.conj().T @ m))) for m in ts.s])
    recip = np.array([float(np.max(np.abs(m - m.T))) for m in ts.s])
    worst_pi = int(np.argmin(passiv))
    out: dict = {
        "file": ts.path.name,
        "n_ports": n_p,
        "f_min_ghz": float(ts.freq_hz[0] * 1e-9),
        "f_max_ghz": float(ts.freq_hz[-1] * 1e-9),
        "n_pts": n_f,
        "max_recip_err": float(np.max(recip)),
        "min_passiv_eig": float(passiv[worst_pi]),
        "worst_passiv_ghz": float(ts.freq_hz[worst_pi] * 1e-9),
        "first_nonpassive_ghz": None,
    }
    bad_idx = np.where(passiv < -1e-7)[0]
    if len(bad_idx):
        out["first_nonpassive_ghz"] = float(ts.freq_hz[bad_idx[0]] * 1e-9)

    w = 2.0 * np.pi * ts.freq_hz
    if n_p == 1:
        z_diff = np.full(n_f, np.nan + 1j * np.nan)
        neg_b_diff = np.full(n_f, np.nan)
        for fi, m in enumerate(ts.s):
            z = _s_to_z(m, ts.z0_ohm)
            if z is not None:
                zd = z[0, 0]
                z_diff[fi] = zd
                if abs(zd) > 1e-18:
                    neg_b_diff[fi] = -(1.0 / zd).imag
        r_d = z_diff.real
        x_d = z_diff.imag
        l_nh = (x_d / w) * 1e9
        q_d = np.where(np.abs(r_d) > 1e-12, x_d / r_d, 0.0)
        srf_ghz = _find_srf_ghz(ts.freq_hz, neg_b_diff)
        in_band = ts.freq_hz * 1e-9 < (srf_ghz if srf_ghz is not None else math.inf)
        pk = int(np.argmax(np.where(in_band & np.isfinite(q_d), q_d, -1e9)))
        out.update({
            "r_low_ohm": float(r_d[0]),
            "l_low_nh": float(l_nh[0]),
            "q_peak": float(q_d[pk]),
            "f_qpeak_ghz": float(ts.freq_hz[pk] * 1e-9),
            "srf_ghz": srf_ghz,
        })
    elif n_p == 2:
        s_ee = 0.5 * (ts.s[:, 0, 0] + ts.s[:, 1, 1] + ts.s[:, 0, 1] + ts.s[:, 1, 0])
        s_oo = 0.5 * (ts.s[:, 0, 0] + ts.s[:, 1, 1] - ts.s[:, 0, 1] - ts.s[:, 1, 0])
        out["min_cm_passiv"] = float(np.min(1.0 - np.abs(s_ee) ** 2))
        out["min_dm_passiv"] = float(np.min(1.0 - np.abs(s_oo) ** 2))
        z_diff = np.full(n_f, np.nan + 1j * np.nan)
        neg_b_diff = np.full(n_f, np.nan)
        for fi, m in enumerate(ts.s):
            z = _s_to_z(m, ts.z0_ohm)
            if z is not None:
                zd = z[0, 0] + z[1, 1] - z[0, 1] - z[1, 0]
                z_diff[fi] = zd
                if abs(zd) > 1e-18:
                    neg_b_diff[fi] = -(1.0 / zd).imag
        r_d = z_diff.real
        x_d = z_diff.imag
        l_nh = (x_d / w) * 1e9
        q_d = np.where(np.abs(r_d) > 1e-12, x_d / r_d, 0.0)
        srf_ghz = _find_srf_ghz(ts.freq_hz, neg_b_diff)
        in_band = ts.freq_hz * 1e-9 < (srf_ghz if srf_ghz is not None else math.inf)
        q_masked = np.where(in_band & np.isfinite(q_d), q_d, -1e9)
        pk = int(np.argmax(q_masked))
        out.update({
            "r_low_ohm": float(r_d[0]),
            "l_low_nh": float(l_nh[0]),
            "q_peak": float(q_d[pk]),
            "f_qpeak_ghz": float(ts.freq_hz[pk] * 1e-9),
            "srf_ghz": srf_ghz,
        })
    elif n_p == 3:
        z_diff = np.zeros(n_f, dtype=np.complex128)
        neg_b_diff = np.zeros(n_f, dtype=np.float64)
        l_gnd = np.full(n_f, np.nan)
        sym_all = []
        r_asym0 = None
        x_sym = []
        for fi, m in enumerate(ts.s):
            z = _s_to_z(m, ts.z0_ohm)
            if z is None:
                continue
            zd = z[0, 0] + z[1, 1] - z[0, 1] - z[1, 0]
            z_diff[fi] = zd
            if abs(zd) > 1e-18:
                neg_b_diff[fi] = -(1.0 / zd).imag
            if abs(z[2, 2]) > 1e-18:
                zg = lambda r, c: z[r, c] - z[r, 2] * z[2, c] / z[2, 2]
                z00, z11, z01, z10 = zg(0, 0), zg(1, 1), zg(0, 1), zg(1, 0)
                zdg = z00 + z11 - z01 - z10
                l_gnd[fi] = (zdg.imag / w[fi]) * 1e9
                denom = 0.5 * (abs(z00) + abs(z11))
                if denom > 1e-18:
                    sym_all.append(abs(z00 - z11) / denom)
                if fi == 0:
                    r_asym0 = float(abs(z00.re - z11.re) if hasattr(z00, "re") else abs(z00.real - z11.real))
                xd = 0.5 * (abs(z00.imag) + abs(z11.imag))
                if xd > 1e-18:
                    x_sym.append(abs(z00.imag - z11.imag) / xd)
        srf_ghz = _find_srf_ghz(ts.freq_hz, neg_b_diff)
        q_d = np.where(np.abs(z_diff.real) > 1e-12, z_diff.imag / z_diff.real, 0.0)
        in_band = ts.freq_hz * 1e-9 < (srf_ghz if srf_ghz is not None else math.inf)
        pk = int(np.argmax(np.where(in_band, q_d, -1e9)))
        x_sym_band = [v for fi, v in enumerate(x_sym) if fi < n_f and in_band[fi]]
        out.update({
            "r_diff_low_ohm": float(z_diff[0].real),
            "l_diff_nh": float((z_diff[0].imag / w[0]) * 1e9),
            "l_diff_ct_gnd_nh": float(l_gnd[0]) if np.isfinite(l_gnd[0]) else None,
            "q_peak": float(q_d[pk]),
            "f_qpeak_ghz": float(ts.freq_hz[pk] * 1e-9),
            "srf_ghz": srf_ghz,
            "max_ct_sym_err": float(max(sym_all)) if sym_all else None,
            "low_f_r_asym_ohm": r_asym0,
            "max_ct_x_sym_band": float(max(x_sym_band)) if x_sym_band else None,
        })
    elif n_p == 4:
        lp_nh = np.full(n_f, np.nan)
        ls_nh = np.full(n_f, np.nan)
        m_nh = np.full(n_f, np.nan)
        k_arr = np.full(n_f, np.nan)
        kq_arr = np.zeros(n_f, dtype=np.float64)
        il_arr = np.full(n_f, np.nan)
        neg_bp = np.zeros(n_f, dtype=np.float64)
        bal_rows = []
        for fi, m in enumerate(ts.s):
            z = _s_to_z(m, ts.z0_ohm)
            if z is None:
                continue
            zp = z[0, 0] + z[1, 1] - z[0, 1] - z[1, 0]
            zs = z[2, 2] + z[3, 3] - z[2, 3] - z[3, 2]
            zm = 0.5 * ((z[0, 2] - z[0, 3] - z[1, 2] + z[1, 3]) + (z[2, 0] - z[2, 1] - z[3, 0] + z[3, 1]))
            if abs(zp) > 1e-18:
                neg_bp[fi] = -(1.0 / zp).imag
            lp = (zp.imag / w[fi]) * 1e9
            ls = (zs.imag / w[fi]) * 1e9
            mv = (zm.imag / w[fi]) * 1e9
            lp_nh[fi], ls_nh[fi], m_nh[fi] = lp, ls, mv
            if lp > 0.0 and ls > 0.0:
                kv = mv / math.sqrt(lp * ls)
                k_arr[fi] = kv
                qp = max(zp.imag / zp.real, 0.0) if zp.real > 1e-12 else 0.0
                qs = max(zs.imag / zs.real, 0.0) if zs.real > 1e-12 else 0.0
                kq_arr[fi] = abs(kv) * math.sqrt(qp * qs)
            z_d = np.array([[zp, zm], [zm, zs]], dtype=np.complex128)
            z0_d = 2.0 * ts.z0_ohm
            ident2 = np.eye(2, dtype=np.complex128)
            try:
                s_d = (z_d - z0_d * ident2) @ np.linalg.inv(z_d + z0_d * ident2)
                il = _il_min_db_from_sd(s_d)
                if il is not None:
                    il_arr[fi] = il
            except np.linalg.LinAlgError:
                pass
            # 4->3 balun reduction (ground port 1 = P-)
            y4 = _s_to_y(m, ts.z0_ohm)
            if y4 is not None:
                y3 = y4[np.ix_([0, 2, 3], [0, 2, 3])]
                s3 = _y_to_s(y3, ts.z0_ohm)
                if s3 is not None:
                    sd21 = (s3[1, 0] - s3[2, 0]) / math.sqrt(2.0)
                    sc21 = (s3[1, 0] + s3[2, 0]) / math.sqrt(2.0)
                    if abs(s3[2, 0]) > 1e-18 and abs(sd21) > 1e-18:
                        ratio = s3[1, 0] / s3[2, 0]
                        da = 20.0 * math.log10(max(abs(ratio), 1e-15))
                        dphi = _wrap180(math.degrees(math.atan2(ratio.imag, ratio.real)) - 180.0)
                        cmrr = 20.0 * math.log10(max(abs(sd21) / max(abs(sc21), 1e-15), 1e-15))
                        bal_rows.append((
                            float(ts.freq_hz[fi] * 1e-9),
                            float(-20.0 * math.log10(max(abs(sd21), 1e-15))),
                            float(20.0 * math.log10(max(abs(s3[0, 0]), 1e-15))),
                            float(da),
                            float(dphi),
                            float(cmrr),
                        ))
        srf_ghz = _find_srf_ghz(ts.freq_hz, neg_bp)
        limit = srf_ghz if srf_ghz is not None else math.inf
        in_band = ts.freq_hz * 1e-9 < limit
        kq_band = np.where(in_band, kq_arr, -1.0)
        pk_kq = int(np.argmax(kq_band))
        il_band = np.where(in_band & np.isfinite(il_arr), il_arr, math.inf)
        pk_il = int(np.argmin(il_band))
        out.update({
            "lp_nh": float(lp_nh[0]),
            "ls_nh": float(ls_nh[0]),
            "m_nh": float(m_nh[0]),
            "k": float(k_arr[0]) if np.isfinite(k_arr[0]) else None,
            "max_k_sqrt_qp_qs": float(kq_arr[pk_kq]),
            "f_kq_ghz": float(ts.freq_hz[pk_kq] * 1e-9),
            "il_min_db": float(il_arr[pk_il]) if np.isfinite(il_band[pk_il]) else None,
            "f_il_ghz": float(ts.freq_hz[pk_il] * 1e-9) if np.isfinite(il_band[pk_il]) else None,
            "srf_ghz": srf_ghz,
        })
        if bal_rows and ("balun" in label.lower() or "balun" in ts.path.stem.lower()):
            bal_in = [r for r in bal_rows if r[0] < limit]
            balanced = [r for r in bal_in if abs(r[3]) <= 1.0 and abs(r[4]) <= 15.0]
            best = min(balanced, key=lambda r: r[1]) if balanced else (max(bal_in, key=lambda r: r[5]) if bal_in else None)
            if best is not None:
                out["balun_balanced"] = {
                    "f_ghz": best[0],
                    "il_diff_db": best[1],
                    "s11_db": best[2],
                    "amp_imb_db": best[3],
                    "phase_imb_deg": best[4],
                    "cmrr_db": best[5],
                    "meets_spec": bool(balanced),
                }
    return out


def project_2p_to_diff_1p(ts2: TouchstoneData, z_ref_ohm: float) -> TouchstoneData:
    """Project a floating 2-port Touchstone network to a 1-port differential .s1p at z_ref_ohm."""
    if ts2.n_ports != 2:
        raise ValueError(f"Expected 2-port Touchstone, got {ts2.n_ports}-port")
    n_f = len(ts2.freq_hz)
    s1 = np.empty((n_f, 1, 1), dtype=np.complex128)
    for fi, m in enumerate(ts2.s):
        z = _s_to_z(m, ts2.z0_ohm)
        if z is None:
            s1[fi, 0, 0] = 1.0 + 0.0j
            continue
        zd = z[0, 0] + z[1, 1] - z[0, 1] - z[1, 0]
        denom = zd + z_ref_ohm
        s1[fi, 0, 0] = (zd - z_ref_ohm) / denom if abs(denom) > 1e-30 else (1.0 + 0.0j)
    return TouchstoneData(ts2.path, 1, z_ref_ohm, ts2.freq_hz.copy(), s1)


def compare_touchstone(cluck_ts: TouchstoneData, ref_ts: TouchstoneData, label: str = "") -> dict:
    projected_zref: float | None = None
    if cluck_ts.n_ports == 2 and ref_ts.n_ports == 1:
        projected_zref = ref_ts.z0_ohm
        cluck_ts = project_2p_to_diff_1p(cluck_ts, ref_ts.z0_ohm)
    if cluck_ts.n_ports != ref_ts.n_ports:
        raise ValueError(f"Port mismatch: {cluck_ts.n_ports} vs {ref_ts.n_ports}")
    if abs(cluck_ts.z0_ohm - ref_ts.z0_ohm) > 1e-6:
        raise ValueError(f"Z0 mismatch: {cluck_ts.z0_ohm} vs {ref_ts.z0_ohm}")
    f_lo = max(float(cluck_ts.freq_hz[0]), float(ref_ts.freq_hz[0]))
    f_hi = min(float(cluck_ts.freq_hz[-1]), float(ref_ts.freq_hz[-1]))
    mask = (cluck_ts.freq_hz >= f_lo * (1.0 - 1e-12)) & (cluck_ts.freq_hz <= f_hi * (1.0 + 1e-12))
    f_ov = cluck_ts.freq_hz[mask]
    if len(f_ov) < 2:
        raise ValueError(f"Insufficient frequency overlap: [{f_lo*1e-9:.3g}, {f_hi*1e-9:.3g}] GHz")
    s_c = cluck_ts.s[mask]
    s_r = interp_complex_matrix(ref_ts.freq_hz, ref_ts.s, f_ov)
    diff = s_c - s_r
    per_f_max = np.max(np.abs(diff), axis=(1, 2))
    worst_i = int(np.argmax(per_f_max))
    rms_s = float(np.sqrt(np.mean(np.abs(diff) ** 2)))
    max_s = float(per_f_max[worst_i])
    rms_db = float(20.0 * math.log10(max(rms_s, 1e-15)))

    m_c = extract_metrics(TouchstoneData(cluck_ts.path, cluck_ts.n_ports, cluck_ts.z0_ohm, f_ov, s_c), label=label)
    m_r = extract_metrics(TouchstoneData(ref_ts.path, ref_ts.n_ports, ref_ts.z0_ohm, f_ov, s_r), label=label)
    res: dict = {
        "overlap_ghz": [float(f_ov[0] * 1e-9), float(f_ov[-1] * 1e-9)],
        "n_pts": int(len(f_ov)),
        "rms_s_err": rms_s,
        "rms_s_err_db": rms_db,
        "max_s_err": max_s,
        "worst_err_ghz": float(f_ov[worst_i] * 1e-9),
        "cluck": m_c,
        "ref": m_r,
    }
    if projected_zref is not None:
        res["projected_2p_to_1p_zref_ohm"] = float(projected_zref)

    def pct(a, b):
        return None if (a is None or b is None or abs(b) < 1e-15) else float(100.0 * (a - b) / b)

    if cluck_ts.n_ports in (1, 2):
        res["r_low_err_pct"] = pct(m_c["r_low_ohm"], m_r["r_low_ohm"])
        res["l_low_err_pct"] = pct(m_c["l_low_nh"], m_r["l_low_nh"])
        res["q_peak_err_pct"] = pct(m_c["q_peak"], m_r["q_peak"])
        res["srf_err_pct"] = pct(m_c["srf_ghz"], m_r["srf_ghz"])
    elif cluck_ts.n_ports == 3:
        res["l_low_err_pct"] = pct(m_c["l_diff_nh"], m_r["l_diff_nh"])
        res["q_peak_err_pct"] = pct(m_c["q_peak"], m_r["q_peak"])
        res["srf_err_pct"] = pct(m_c["srf_ghz"], m_r["srf_ghz"])
    elif cluck_ts.n_ports == 4:
        res["lp_err_pct"] = pct(m_c["lp_nh"], m_r["lp_nh"])
        res["ls_err_pct"] = pct(m_c["ls_nh"], m_r["ls_nh"])
        res["k_err_pct"] = pct(m_c["k"], m_r["k"])
        res["il_min_err_db"] = (
            float(m_c["il_min_db"] - m_r["il_min_db"])
            if (m_c["il_min_db"] is not None and m_r["il_min_db"] is not None)
            else None
        )
        res["srf_err_pct"] = pct(m_c["srf_ghz"], m_r["srf_ghz"])
    return res


def run_self_test() -> None:
    f = np.geomspace(0.5e9, 40e9, 25)
    w = 2.0 * np.pi * f
    z0 = 50.0
    ident2 = np.eye(2)

    def synth_2p(l_nh: float, r_dc: float, c_ff: float) -> np.ndarray:
        z_ser = r_dc + 1j * w * (l_nh * 1e-9)
        y_sh = 1j * w * (c_ff * 1e-15)
        out = np.empty((len(f), 2, 2), dtype=np.complex128)
        for i in range(len(f)):
            y = np.array([[0.5 * y_sh[i] + 1.0 / z_ser[i], -1.0 / z_ser[i]],
                          [-1.0 / z_ser[i], 0.5 * y_sh[i] + 1.0 / z_ser[i]]])
            out[i] = (ident2 - z0 * y) @ np.linalg.inv(ident2 + z0 * y)
        return out

    def synth_3p_ct() -> np.ndarray:
        out = np.empty((len(f), 3, 3), dtype=np.complex128)
        ident3 = np.eye(3)
        for i in range(len(f)):
            z = np.array([
                [1.0 + 1j * w[i] * 0.9e-9, 1j * w[i] * 0.2e-9, 1j * w[i] * 0.45e-9],
                [1j * w[i] * 0.2e-9, 1.0 + 1j * w[i] * 0.9e-9, 1j * w[i] * 0.45e-9],
                [1j * w[i] * 0.45e-9, 1j * w[i] * 0.45e-9, 0.5 + 1j * w[i] * 0.45e-9],
            ])
            out[i] = (z - z0 * ident3) @ np.linalg.inv(z + z0 * ident3)
        return out

    def synth_4p_balun(k: float = 0.85) -> np.ndarray:
        out = np.empty((len(f), 4, 4), dtype=np.complex128)
        ident4 = np.eye(4)
        l_h = 0.5e-9
        r_s = 0.5
        for i in range(len(f)):
            # Coupled floating primary (0,1) and secondary (2,3) with tiny parasitic shunt to gnd
            m_h = k * l_h
            z_loop = np.array([[r_s + 1j * w[i] * l_h, 1j * w[i] * m_h],
                               [1j * w[i] * m_h, r_s + 1j * w[i] * l_h]])
            y_loop = np.linalg.inv(z_loop)
            y4 = np.zeros((4, 4), dtype=np.complex128)
            p_vec = np.array([1.0, -1.0, 0.0, 0.0])
            s_vec = np.array([0.0, 0.0, 1.0, -1.0])
            y4 += y_loop[0, 0] * np.outer(p_vec, p_vec)
            y4 += y_loop[0, 1] * np.outer(p_vec, s_vec)
            y4 += y_loop[1, 0] * np.outer(s_vec, p_vec)
            y4 += y_loop[1, 1] * np.outer(s_vec, s_vec)
            y4 += 1e-6 * ident4
            out[i] = (ident4 - z0 * y4) @ np.linalg.inv(ident4 + z0 * y4)
        return out

    with tempfile.TemporaryDirectory() as td:
        p1, p2 = Path(td) / "ref.s2p", Path(td) / "pert.s2p"
        write_touchstone_ri(p1, f, synth_2p(0.53, 1.10, 35.0))
        write_touchstone_ri(p2, f, synth_2p(0.5565, 1.10, 35.0))
        c_id = compare_touchstone(parse_touchstone(p1), parse_touchstone(p1))
        c_pt = compare_touchstone(parse_touchstone(p2), parse_touchstone(p1))
        # Parallel tank on coarse log grid (0.1-65 GHz, 17 pts): L=1.5 nH, C=16 fF -> SRF ~32.49 GHz
        fc = np.geomspace(0.1e9, 65e9, 17)
        wc = 2.0 * np.pi * fc
        zc = 2.0 + 1j * wc * 1.5e-9
        yc = 1j * wc * 32e-15  # two shunt 32 fF caps in series -> C_diff = 16 fF
        sc = np.empty((len(fc), 2, 2), dtype=np.complex128)
        for i in range(len(fc)):
            y2 = np.array([[yc[i] + 1.0 / zc[i], -1.0 / zc[i]], [-1.0 / zc[i], yc[i] + 1.0 / zc[i]]])
            sc[i] = (ident2 - z0 * y2) @ np.linalg.inv(ident2 + z0 * y2)
        ptk = Path(td) / "tank.s2p"
        write_touchstone_ri(ptk, fc, sc)
        mtk = extract_metrics(parse_touchstone(ptk))
        assert mtk["srf_ghz"] is not None and abs(mtk["srf_ghz"] - 32.49) < 0.8, f"coarse SRF={mtk['srf_ghz']}"
        assert c_id["max_s_err"] < 1e-12
        assert abs(c_pt["l_low_err_pct"] - 5.0) < 0.05

        p3 = Path(td) / "ind_ct.s3p"
        write_touchstone_ri(p3, f, synth_3p_ct())
        m3 = extract_metrics(parse_touchstone(p3))
        assert abs(m3["l_diff_nh"] - 1.40) < 1e-3 and m3["max_ct_sym_err"] < 1e-12

        p4 = Path(td) / "balun.s4p"
        write_touchstone_ri(p4, f, synth_4p_balun(0.85))
        m4 = extract_metrics(parse_touchstone(p4), label="balun")
        assert abs(m4["k"] - 0.85) < 1e-3 and m4["balun_balanced"]["cmrr_db"] > 60.0

        # Exact 2-port (50 Ohm) vs analytic diff-gap 1-port (100 Ohm) check
        z_ser_ref = 1.10 + 1j * w * 0.53e-9
        y_sh_ref = 1j * w * 35e-15
        z_diff_ref = 1.0 / (1.0 / z_ser_ref + 0.25 * y_sh_ref)  # two 0.5*C shunt caps in series = 0.25*C
        s1_ref = ((z_diff_ref - 100.0) / (z_diff_ref + 100.0)).reshape(len(f), 1, 1)
        p1d = Path(td) / "ref_diff.s1p"
        write_touchstone_ri(p1d, f, s1_ref, z0_ohm=100.0)
        c_1d_id = compare_touchstone(parse_touchstone(p1), parse_touchstone(p1d))
        c_1d_pt = compare_touchstone(parse_touchstone(p2), parse_touchstone(p1d))
        assert c_1d_id["max_s_err"] < 1e-12, f"2p->1p diff id err={c_1d_id['max_s_err']}"
        assert abs(c_1d_pt["l_low_err_pct"] - 5.0) < 0.05, f"2p->1p +5%L={c_1d_pt['l_low_err_pct']}"
    print(
        f"SELF-TEST PASSED: 2p(+5%L={c_pt['l_low_err_pct']:+.3f}%, rms={c_pt['rms_s_err_db']:.1f} dB), "
        f"3p(L={m3['l_diff_nh']:.3f} nH, sym={m3['max_ct_sym_err']:.1e}), "
        f"4p(k={m4['k']:.3f}, CMRR={m4['balun_balanced']['cmrr_db']:.1f} dB), "
        f"2p->1p(id={c_1d_id['max_s_err']:.1e}, +5%L={c_1d_pt['l_low_err_pct']:+.3f}%)"
    )


def audit_dir(d: Path) -> list[dict]:
    files = sorted(p for p in d.iterdir() if re.search(r"\.s\d+p$", p.name.lower()))
    if not files:
        print(f"No .sNp files in {d}")
        return []
    print(f"=== Audit: {d} ({len(files)} Touchstone files) ===")
    print(f"{'file':<18} {'band[GHz]':<13} {'recip':>9} {'minEig':>10} {'CM_min':>10} {'DM_min':>10} {'1stFail':>8}")
    rows = []
    for f in files:
        m = extract_metrics(parse_touchstone(f), label=f.stem)
        rows.append(m)
        cm = f"{m['min_cm_passiv']:+.2e}" if "min_cm_passiv" in m else "-"
        dm = f"{m['min_dm_passiv']:+.2e}" if "min_dm_passiv" in m else "-"
        ff = f"{m['first_nonpassive_ghz']:.1f}" if m["first_nonpassive_ghz"] is not None else "PASS"
        print(f"{m['file']:<18} {m['f_min_ghz']:.1f}-{m['f_max_ghz']:<7.1f} {m['max_recip_err']:>9.2e} {m['min_passiv_eig']:>+10.2e} {cm:>10} {dm:>10} {ff:>8}")
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description="Milestone C Touchstone reference validator")
    ap.add_argument("--cluck", type=Path, help="Cluck Touchstone file (.sNp)")
    ap.add_argument("--ref", type=Path, help="External reference Touchstone file (.sNp)")
    ap.add_argument("--label", type=str, default="", help="Optional benchmark label (e.g. balun)")
    ap.add_argument("--audit-dir", type=Path, action="append", default=[], help="Audit all .sNp files in directory")
    ap.add_argument("--self-test", action="store_true", help="Run internal 2/3/4-port comparator verification")
    ap.add_argument("--json-out", type=Path, help="Optional JSON report path")
    ap.add_argument("--max-l-err-pct", type=float, default=None)
    ap.add_argument("--max-q-err-pct", type=float, default=None)
    ap.add_argument("--max-k-err-pct", type=float, default=None)
    ap.add_argument("--max-s-err-db", type=float, default=None)
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
    report: dict = {}
    if args.audit_dir:
        report["audits"] = {str(d): audit_dir(d) for d in args.audit_dir if d.exists()}
    if args.cluck and args.ref:
        cmp_res = compare_touchstone(parse_touchstone(args.cluck), parse_touchstone(args.ref), label=args.label or args.cluck.stem)
        report["comparison"] = cmp_res
        print(
            f"=== Comparison: {args.cluck.name} vs {args.ref.name} "
            f"({cmp_res['overlap_ghz'][0]:.2f}-{cmp_res['overlap_ghz'][1]:.2f} GHz, {cmp_res['n_pts']} pts) ==="
        )
        print(
            f"  RMS |dS| = {cmp_res['rms_s_err']:.4f} ({cmp_res['rms_s_err_db']:.1f} dB) | "
            f"max |dS| = {cmp_res['max_s_err']:.4f} @ {cmp_res['worst_err_ghz']:.2f} GHz"
        )
        if "l_low_err_pct" in cmp_res:
            print(f"  dL = {cmp_res['l_low_err_pct']:+.2f}% | dQ_pk = {cmp_res['q_peak_err_pct']:+.2f}% | dSRF = {cmp_res['srf_err_pct']}")
        if "k_err_pct" in cmp_res:
            print(
                f"  dLp = {cmp_res['lp_err_pct']:+.2f}% | dLs = {cmp_res['ls_err_pct']:+.2f}% | "
                f"dk = {cmp_res['k_err_pct']:+.2f}% | dIL_min = {cmp_res['il_min_err_db']}"
            )
        fails = []
        if args.max_l_err_pct is not None and cmp_res.get("l_low_err_pct") is not None and abs(cmp_res["l_low_err_pct"]) > args.max_l_err_pct:
            fails.append(f"|dL|={abs(cmp_res['l_low_err_pct']):.2f}% > {args.max_l_err_pct:.2f}%")
        if args.max_q_err_pct is not None and cmp_res.get("q_peak_err_pct") is not None and abs(cmp_res["q_peak_err_pct"]) > args.max_q_err_pct:
            fails.append(f"|dQ_pk|={abs(cmp_res['q_peak_err_pct']):.2f}% > {args.max_q_err_pct:.2f}%")
        if args.max_k_err_pct is not None and cmp_res.get("k_err_pct") is not None and abs(cmp_res["k_err_pct"]) > args.max_k_err_pct:
            fails.append(f"|dk|={abs(cmp_res['k_err_pct']):.2f}% > {args.max_k_err_pct:.2f}%")
        if args.max_s_err_db is not None and cmp_res["rms_s_err_db"] > args.max_s_err_db:
            fails.append(f"RMS|dS|={cmp_res['rms_s_err_db']:.1f} dB > {args.max_s_err_db:.1f} dB")
        if fails:
            print("GATE FAILED: " + "; ".join(fails))
            if args.json_out:
                args.json_out.parent.mkdir(parents=True, exist_ok=True)
                args.json_out.write_text(json.dumps(report, indent=2) + "\n")
            return 1
    if args.json_out and report:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n")
        print(f"Wrote {args.json_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
