#!/usr/bin/env python3
"""Precompute stratified IHP SG13G2 Green's function lookup table (CLKG v1).

Computes smooth scattered kernels (homogeneous SiO2 reference eps_r = 4.1 subtracted)
for both scalar potential G_V and horizontal TE magnetic vector potential G_A across
all conductor elevation pairs, radial distances rho in [0.1, 2000] um, and frequencies
f in {0} U [0.1, 65] GHz.

Binary layout (little-endian, magic = b"CLKG"):
  Header (32 bytes):
    magic:    4s   = b"CLKG"
    version:  u32  = 1
    flags:    u32  (bit 0: bottom_is_pec)
    eps_ref:  f32  = 4.1
    n_z:      u32
    n_rho:    u32
    n_freq:   u32
    n_conf:   u32
  Grids:
    z_planes_um:  f32[n_z]     (ascending, relative to EPI top z = 0)
    rho_grid_um:  f32[n_rho]   (log-spaced, ascending)
    freq_grid_hz: f32[n_freq]  (freq[0] == 0.0, then log-spaced)
    conf_s_um:    f32[n_conf]  (TM2 edge-to-edge gap spacings)
    conf_alpha:   f32[n_conf]  (C_m_conformal / C_m_planar)
  Tables (upper-triangular pair index: i*n_z - i*(i-1)//2 + (j-i), 0 <= i <= j < n_z):
    gv_scat: f32[n_pairs, n_freq, n_rho, 2]  -> 4*pi*eps0 * G_V_scat  [m^-1] (re, im)
    ga_scat: f32[n_pairs, n_freq, n_rho, 2]  -> (4*pi/mu0) * G_A_scat [m^-1] (re, im)
"""

from __future__ import annotations

import argparse
import math
import struct
import sys
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import j0, jn_zeros, jv

EPS0 = 8.854_187_812_8e-12
MU0 = 4.0 * math.pi * 1e-7
C0 = 2.997_924_58e8
EPS_REF = 4.1  # SiO2_BEOL / Passivation_Oxide reference permittivity

# Precomputed Gauss-Legendre nodes/weights on [-1, 1]
_GL16_X, _GL16_W = leggauss(16)
_GL32_X, _GL32_W = leggauss(32)
_GL48_X, _GL48_W = leggauss(48)
_GL12_X, _GL12_W = leggauss(12)
_J0_ZEROS = jn_zeros(0, 50)


@dataclass
class DielectricSlab:
    name: str
    z_min_m: float
    z_max_m: float
    eps_r: float
    sigma: float

    @property
    def thickness(self) -> float:
        return self.z_max_m - self.z_min_m

    def complex_eps_r(self, freq_hz: float) -> complex:
        if freq_hz <= 0.0 or self.sigma == 0.0:
            return complex(self.eps_r, 0.0)
        omega = 2.0 * math.pi * freq_hz
        return complex(self.eps_r, -self.sigma / (omega * EPS0))


@dataclass
class StackupData:
    name: str
    slabs: List[DielectricSlab]  # ordered bottom-to-top
    z_planes_um: List[float]
    tm2_z_min_um: float
    tm2_z_max_um: float
    passi_ox_thick_um: float
    passi_ni_thick_um: float
    eps_ox: float
    eps_ni: float


def load_stackup_xml(xml_path: Path) -> StackupData:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    name = root.attrib.get("name", "SG13G2")

    slabs: List[DielectricSlab] = []
    for elem in root.findall("./Dielectrics/Dielectric"):
        slabs.append(
            DielectricSlab(
                name=elem.attrib["name"],
                z_min_m=float(elem.attrib["z_min_um"]) * 1e-6,
                z_max_m=float(elem.attrib["z_max_um"]) * 1e-6,
                eps_r=float(elem.attrib["eps_r"]),
                sigma=float(elem.attrib.get("sigma", "0.0")),
            )
        )
    slabs.sort(key=lambda s: s.z_min_m)

    layers = {}
    for elem in root.findall("./Layers/Layer"):
        layers[elem.attrib["name"]] = (
            float(elem.attrib["z_min_um"]),
            float(elem.attrib["z_max_um"]),
            elem.attrib["role"],
        )

    def mid(lname: str) -> float:
        lo, hi, _ = layers[lname]
        return 0.5 * (lo + hi)

    # 12 elevation planes covering thin metals (mid) and thick RF metals (bot/mid/top)
    z_planes_um = sorted(
        [
            mid("Metal1"),
            mid("Metal2"),
            mid("Metal3"),
            mid("Metal4"),
            mid("Metal5"),
            mid("MIM"),
            layers["TopMetal1"][0],
            mid("TopMetal1"),
            layers["TopMetal1"][1],
            layers["TopMetal2"][0],
            mid("TopMetal2"),
            layers["TopMetal2"][1],
        ]
    )

    slab_map = {s.name: s for s in slabs}
    ox = slab_map.get("Passivation_Oxide")
    ni = slab_map.get("Passivation_Nitride")

    return StackupData(
        name=name,
        slabs=slabs,
        z_planes_um=z_planes_um,
        tm2_z_min_um=layers["TopMetal2"][0],
        tm2_z_max_um=layers["TopMetal2"][1],
        passi_ox_thick_um=(ox.thickness * 1e6) if ox else 1.5,
        passi_ni_thick_um=(ni.thickness * 1e6) if ni else 0.4,
        eps_ox=ox.eps_r if ox else 4.1,
        eps_ni=ni.eps_r if ni else 7.0,
    )


def find_layer_idx(slabs: Sequence[DielectricSlab], z_m: float) -> int:
    for i, s in enumerate(slabs):
        if z_m <= s.z_max_m + 1e-12:
            return i
    return len(slabs) - 1


def _choose_gamma(k_rho: np.ndarray, k_sq: complex) -> np.ndarray:
    """Principal attenuation constant gamma = sqrt(k_rho^2 - k^2) with Re>=0, Im>=0."""
    rad = k_rho * k_rho - k_sq
    g = np.sqrt(rad.astype(np.complex128))
    flip = (g.real < 0.0) | ((np.abs(g.real) < 1e-15) & (g.imag < 0.0))
    return np.where(flip, -g, g)


def eval_spectral_tlgf(
    slabs: Sequence[DielectricSlab],
    z_a: float,
    z_b: float,
    k_rho: np.ndarray,
    freq_hz: float,
    mode: str,
    bottom_is_pec: bool,
    top_eps_r: float = 1.0,
    bot_eps_r: float = 1.0,
) -> np.ndarray:
    """Evaluate exact layered spectral kernel using overflow-free reflection recursion.

    mode == "gv": returns 4*pi*eps0 * g_V_tilde(k_rho) = 2*pi * [F(z,z') / (k_rho * eps_r_s)]
                  so that G_V_norm(rho) = integral_0^inf [0.5 * kernel_gv * J0(k*rho) * k] dk.
                  Wait: simplified to return kernel_g such that
                  G_norm(rho) = integral_0^inf kernel_g(k_rho) * J0(k_rho * rho) * k_rho dk.
                  For homogeneous eps_ref: kernel_gv = exp(-k*dz) / (eps_ref * k).
    mode == "ga": returns kernel_g such that
                  G_A_norm(rho) = integral_0^inf kernel_g(k_rho) * J0(k_rho * rho) * k_rho dk.
                  For homogeneous eps_ref: kernel_ga = exp(-gamma_ref*dz) / gamma_ref.
    """
    assert mode in ("gv", "ga")

    # Ensure source <= observer for exact machine-precision reciprocity
    z_src, z_obs = (z_a, z_b) if z_a <= z_b else (z_b, z_a)

    # At DC in mode "gv", any conductive lower slab acts as an ideal equipotential PEC ground
    active_slabs = list(slabs)
    eff_bottom_pec = bottom_is_pec
    if mode == "gv" and freq_hz <= 0.0:
        highest_cond = -1
        for i, s in enumerate(active_slabs):
            if s.sigma > 0.0 and z_src >= s.z_max_m - 1e-12:
                highest_cond = i
        if highest_cond >= 0:
            active_slabs = active_slabs[highest_cond + 1 :]
            eff_bottom_pec = True

    n = len(active_slabs)
    s_idx = find_layer_idx(active_slabs, z_src)
    m_idx = find_layer_idx(active_slabs, z_obs)
    k = np.asarray(k_rho, dtype=np.float64)
    nk = k.shape[0]
    omega = 2.0 * math.pi * freq_hz

    eps_list = [s.complex_eps_r(freq_hz) for s in active_slabs]
    if mode == "gv":
        # Quasi-static complex-permittivity Poisson TLGF: gamma_i = k_rho in every layer
        k_safe = np.maximum(k, 1e-30)
        gammas = [k_safe.astype(np.complex128) for _ in range(n)]
        gamma_top = k_safe.astype(np.complex128)
        gamma_bot = k_safe.astype(np.complex128)
        p_sq = [np.exp(-2.0 * k_safe * s.thickness) for s in active_slabs]
        p_one = [np.exp(-k_safe * s.thickness) for s in active_slabs]

        def r_local(e1: complex, e2: complex, _g1: np.ndarray, _g2: np.ndarray) -> np.ndarray:
            val = (e1 - e2) / (e1 + e2)
            return np.full(nk, val, dtype=np.complex128)

    else:
        # Dynamic TE magnetic vector potential TLGF (pole-free for f <= 65 GHz on SG13G2)
        k0_sq = (omega / C0) ** 2
        gammas = [_choose_gamma(k, k0_sq * e) for e in eps_list]
        gamma_top = _choose_gamma(k, k0_sq * complex(top_eps_r, 0.0))
        gamma_bot = _choose_gamma(k, k0_sq * complex(bot_eps_r, 0.0))
        p_sq = [np.exp(-2.0 * g * s.thickness) for g, s in zip(gammas, active_slabs)]
        p_one = [np.exp(-g * s.thickness) for g, s in zip(gammas, active_slabs)]

        def r_local(_e1: complex, _e2: complex, g1: np.ndarray, g2: np.ndarray) -> np.ndarray:
            denom = g1 + g2
            return (g1 - g2) / np.where(np.abs(denom) < 1e-30, 1e-30, denom)

    # Generalized upward reflection R_plus[i] seen from layer i looking up to i+1..top
    r_plus: List[np.ndarray] = [np.zeros(nk, dtype=np.complex128) for _ in range(n)]
    r_plus[n - 1] = r_local(eps_list[n - 1], complex(top_eps_r, 0.0), gammas[n - 1], gamma_top)
    for i in range(n - 2, -1, -1):
        rl = r_local(eps_list[i], eps_list[i + 1], gammas[i], gammas[i + 1])
        rp_next = r_plus[i + 1] * p_sq[i + 1]
        r_plus[i] = (rl + rp_next) / (1.0 + rl * rp_next)

    # Generalized downward reflection R_minus[i] seen from layer i looking down to i-1..bottom
    r_minus: List[np.ndarray] = [np.zeros(nk, dtype=np.complex128) for _ in range(n)]
    if eff_bottom_pec:
        r_minus[0] = np.full(nk, -1.0 + 0.0j, dtype=np.complex128)
    else:
        r_minus[0] = r_local(eps_list[0], complex(bot_eps_r, 0.0), gammas[0], gamma_bot)
    for i in range(1, n):
        rl = r_local(eps_list[i], eps_list[i - 1], gammas[i], gammas[i - 1])
        rm_prev = r_minus[i - 1] * p_sq[i - 1]
        r_minus[i] = (rl + rm_prev) / (1.0 + rl * rm_prev)

    # Field factor F(z_obs, z_src)
    zs = active_slabs[s_idx]
    gs = gammas[s_idx]
    ds = zs.thickness
    d_res = 1.0 / (1.0 - r_plus[s_idx] * r_minus[s_idx] * p_sq[s_idx])

    if m_idx == s_idx:
        dz = abs(z_obs - z_src)
        f_val = d_res * (
            np.exp(-gs * dz)
            + r_plus[s_idx] * np.exp(-gs * (2.0 * zs.z_max_m - z_obs - z_src))
            + r_minus[s_idx] * np.exp(-gs * (z_obs + z_src - 2.0 * zs.z_min_m))
            + r_plus[s_idx] * r_minus[s_idx] * np.exp(-gs * (2.0 * ds - dz))
        )
    else:
        # Value at top of source layer z_{s+1}
        f_curr = (
            d_res
            * (1.0 + r_plus[s_idx])
            * (
                np.exp(-gs * (zs.z_max_m - z_src))
                + r_minus[s_idx] * np.exp(-gs * (ds + z_src - zs.z_min_m))
            )
        )
        # Propagate upward through intermediate layers s+1 .. m-1
        for i in range(s_idx + 1, m_idx):
            f_curr = f_curr * ((1.0 + r_plus[i]) * p_one[i]) / (1.0 + r_plus[i] * p_sq[i])
        # Evaluate inside observer layer m
        zm = active_slabs[m_idx]
        gm = gammas[m_idx]
        dm = zm.thickness
        a_m = f_curr / (1.0 + r_plus[m_idx] * p_sq[m_idx])
        f_val = a_m * (
            np.exp(-gm * (z_obs - zm.z_min_m))
            + r_plus[m_idx] * np.exp(-gm * (2.0 * dm - (z_obs - zm.z_min_m)))
        )

    if mode == "gv":
        return f_val / (eps_list[s_idx] * gammas[s_idx])
    return f_val / gammas[s_idx]


def _wynn_epsilon(partial_sums: np.ndarray) -> np.ndarray:
    """Vectorized Wynn's epsilon (Shanks) accelerator along axis 0.

    partial_sums has shape (M, n_rho). Returns accelerated estimate of shape (n_rho,).
    """
    m, nr = partial_sums.shape
    if m < 3:
        return partial_sums[-1]
    e_prev = np.zeros((m + 1, nr), dtype=np.complex128)
    e_curr = partial_sums.copy()
    best = partial_sums[-1].copy()
    n_iter = m
    for k in range(1, m):
        n_iter -= 1
        diff = e_curr[1 : n_iter + 1] - e_curr[:n_iter]
        safe = np.abs(diff) > 1e-30
        inv = np.zeros_like(diff)
        inv[safe] = 1.0 / diff[safe]
        e_next = e_prev[1 : n_iter + 1] + inv
        e_prev = e_curr
        e_curr = e_next
        if k % 2 == 0 and n_iter >= 1:
            cand = e_curr[-1]
            finite = np.isfinite(cand.real) & np.isfinite(cand.imag)
            best = np.where(finite, cand, best)
    return best


def _eval_scat_kernel(
    slabs: Sequence[DielectricSlab],
    z_a: float,
    z_b: float,
    k_rho: np.ndarray,
    freq_hz: float,
    mode: str,
    bottom_is_pec: bool,
    eps_ref: float,
    top_eps_r: float = 1.0,
    bot_eps_r: float = 1.0,
) -> np.ndarray:
    g_tot = eval_spectral_tlgf(
        slabs, z_a, z_b, k_rho, freq_hz, mode, bottom_is_pec, top_eps_r, bot_eps_r
    )
    dz = abs(z_a - z_b)
    if mode == "gv":
        k_safe = np.maximum(k_rho, 1e-30)
        g_hom = np.exp(-k_safe * dz) / (eps_ref * k_safe)
    else:
        k_ox_sq = ((2.0 * math.pi * freq_hz) / C0) ** 2 * eps_ref
        g_ox = _choose_gamma(k_rho, k_ox_sq)
        g_hom = np.exp(-g_ox * dz) / g_ox
    return g_tot - g_hom


def sommerfeld_integrate(
    slabs: Sequence[DielectricSlab],
    z_a: float,
    z_b: float,
    rho_arr: np.ndarray,
    freq_hz: float,
    mode: str,
    bottom_is_pec: bool,
    eps_ref: float = EPS_REF,
    top_eps_r: float = 1.0,
    bot_eps_r: float = 1.0,
    n_cycles: int = 32,
) -> np.ndarray:
    """Compute G_scat_norm(rho) = integral_0^inf [g_scat(k)*k] * J0(k*rho) dk for all rho."""
    rho_arr = np.asarray(rho_arr, dtype=np.float64)
    out = np.zeros(rho_arr.shape[0], dtype=np.complex128)
    k_ox = (2.0 * math.pi * freq_hz / C0) * math.sqrt(eps_ref) if (mode == "ga" and freq_hz > 0.0) else 0.0
    k_split = max(3.0 * k_ox, 100.0) if k_ox > 0.0 else 0.0

    # Integrate [0, k_split] once for ALL rho (cancels the 1/gamma_ox branch point analytically)
    base_val = np.zeros(rho_arr.shape[0], dtype=np.complex128)
    if k_ox > 0.0:
        # Sub-interval 1: [0, k_ox] via k = k_ox * sin(theta), theta in [0, pi/2]
        t_nodes = 0.25 * math.pi * (_GL32_X + 1.0)
        t_wts = 0.25 * math.pi * _GL32_W
        k1 = k_ox * np.sin(t_nodes)
        jac1 = k_ox * np.cos(t_nodes) * t_wts
        # Avoid exact singularity in homogeneous g_hom cancellation by using total - analytical
        # Wait: k * g_tot is finite, and k * g_hom * dk = k * [exp(-j*k_ox*cos*dz)/(j*k_ox*cos)] * (k_ox*cos dt)
        g_tot1 = eval_spectral_tlgf(
            slabs, z_a, z_b, k1, freq_hz, mode, bottom_is_pec, top_eps_r, bot_eps_r
        )
        dz = abs(z_a - z_b)
        cos_t = np.cos(t_nodes)
        g_ox1 = 1j * k_ox * cos_t
        kern1 = (g_tot1 * k1 * jac1) - (np.exp(-g_ox1 * dz) / 1j) * k1 * t_wts
        base_val += kern1 @ j0(k1[:, None] * rho_arr[None, :])

        # Sub-interval 2: [k_ox, k_split] via k = k_ox * cosh(u), u in [0, acosh(k_split/k_ox)]
        u_max = math.acosh(k_split / k_ox)
        u_nodes = 0.5 * u_max * (_GL48_X + 1.0)
        u_wts = 0.5 * u_max * _GL48_W
        k2 = k_ox * np.cosh(u_nodes)
        jac2 = k_ox * np.sinh(u_nodes) * u_wts
        g_tot2 = eval_spectral_tlgf(
            slabs, z_a, z_b, k2, freq_hz, mode, bottom_is_pec, top_eps_r, bot_eps_r
        )
        g_ox2 = k_ox * np.sinh(u_nodes)
        kern2 = (g_tot2 * k2 * jac2) - np.exp(-g_ox2 * dz) * k2 * u_wts
        base_val += kern2 @ j0(k2[:, None] * rho_arr[None, :])

    # Tail integral [k_split, inf) per rho using J0 zero partitions + Wynn's epsilon algorithm
    # Precompute a single geometric/zero-partitioned tail per rho
    for ri, rho in enumerate(rho_arr):
        acc = base_val[ri]
        # Scale of rapid exponential decay from closest dielectric interface
        k_breaks = [k_split]
        # Find J0 zeros beyond k_split
        for z0 in _J0_ZEROS:
            kz = z0 / rho
            if kz > k_breaks[-1] * 1.0001:
                k_breaks.append(kz)
            if len(k_breaks) >= n_cycles + 1:
                break

        # Ensure initial low-k segment before first J0 zero is well-resolved
        # and start the alternating J0-zero Wynn series at an exact zero of J0.
        first_break = k_breaks[1] if len(k_breaks) > 1 else (k_split + 2.4048 / rho)
        if k_ox > 0.0:
            u_a = math.acosh(k_split / k_ox)
            u_b = math.acosh(first_break / k_ox)
            if u_b > u_a:
                n_panels = max(2, min(16, int(math.ceil((u_b - u_a) / 0.45))))
                u_edges = np.linspace(u_a, u_b, n_panels + 1)
                sub_acc = 0.0j
                for ea, eb in zip(u_edges[:-1], u_edges[1:]):
                    un = 0.5 * (eb - ea) * _GL16_X + 0.5 * (ea + eb)
                    uw = 0.5 * (eb - ea) * _GL16_W
                    kn = k_ox * np.cosh(un)
                    jac = k_ox * np.sinh(un) * uw
                    fk = _eval_scat_kernel(
                        slabs, z_a, z_b, kn, freq_hz, mode, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r
                    )
                    sub_acc += np.sum(fk * kn * j0(kn * rho) * jac)
                acc += sub_acc
            k_start_idx = 1
        elif first_break > max(k_split, 1.0) * 100.0:
            # Small-rho regime: integrate smooth exponential decay over log-spaced panels
            k_lo = max(k_split, 1.0)
            k_hi = min(first_break, 6.0e7)
            edges = np.geomspace(k_lo, k_hi, 10)
            if k_split == 0.0:
                edges = np.insert(edges, 0, 0.0)
            sub_acc = 0.0j
            for a, b in zip(edges[:-1], edges[1:]):
                kn = 0.5 * (b - a) * _GL16_X + 0.5 * (a + b)
                kw = 0.5 * (b - a) * _GL16_W
                fk = _eval_scat_kernel(
                    slabs, z_a, z_b, kn, freq_hz, mode, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r
                )
                sub_acc += np.sum(fk * kn * j0(kn * rho) * kw)
            acc += sub_acc
            k_start_idx = 1
        else:
            k_start_idx = 0

        # Alternating half-cycle sums over [k_breaks[i], k_breaks[i+1]]
        terms = []
        for idx in range(k_start_idx, len(k_breaks) - 1):
            a = k_breaks[idx]
            b = k_breaks[idx + 1]
            # Extra subdivision on the very first interval if it spans [0, j0_1/rho]
            n_sub = 4 if (idx == 0 and a < 1e-6) else 1
            if n_sub == 1:
                kn = 0.5 * (b - a) * _GL12_X + 0.5 * (a + b)
                kw = 0.5 * (b - a) * _GL12_W
                fk = _eval_scat_kernel(
                    slabs, z_a, z_b, kn, freq_hz, mode, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r
                )
                term = np.sum(fk * kn * j0(kn * rho) * kw)
            else:
                edges = np.array([a, a + 0.02 * (b - a), a + 0.1 * (b - a), a + 0.35 * (b - a), b])
                term = 0.0j
                for ea, eb in zip(edges[:-1], edges[1:]):
                    kn = 0.5 * (eb - ea) * _GL16_X + 0.5 * (ea + eb)
                    kw = 0.5 * (eb - ea) * _GL16_W
                    fk = _eval_scat_kernel(
                        slabs, z_a, z_b, kn, freq_hz, mode, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r
                    )
                    term += np.sum(fk * kn * j0(kn * rho) * kw)
            terms.append(term)

        if terms:
            psums = np.cumsum(np.array(terms, dtype=np.complex128))[:, None]
            # Skip Wynn acceleration if series already decayed strongly in first few terms
            if len(terms) >= 6 and abs(terms[-1]) > 1e-11 * max(abs(psums[-1, 0]), 1e-30):
                acc += _wynn_epsilon(psums)[0]
            else:
                acc += psums[-1, 0]

        out[ri] = acc

    return out


def solve_tm2_mutual_cap_2d(
    s_um: float,
    w_um: float,
    t_um: float,
    z_bot_um: float,
    conformal: bool,
    eps_ox: float,
    eps_ni: float,
    ox_thick_um: float,
    ni_thick_um: float,
    eps_air: float = 1.0,
) -> float:
    """Solve 2D cross-section Laplace PDE for mutual capacitance C_m [F/m] of two TM2 traces.

    Uses symmetry plane x = 0:
      - Odd mode (V_sym = 0, V_trace = 1): Q_odd = C_g + 2*C_m
      - Even mode (dV/dx = 0 at x=0, V_trace = 1): Q_even = C_g
      - Mutual capacitance C_m = 0.5 * (Q_odd - Q_even)
    Using identical mesh grids for conformal and planar cancels discretization bias in alpha_conf.
    """
    # Domain: x in [0, x_max], z in [0, z_max] (z = 0 is EPI ground plane)
    x_max = 0.5 * s_um + w_um + 16.0
    z_max = z_bot_um + t_um + 12.0
    dx = 0.25 if s_um <= 6.0 else 0.4
    dz = 0.25 if s_um <= 6.0 else 0.4

    nx = int(math.ceil(x_max / dx)) + 1
    nz = int(math.ceil(z_max / dz)) + 1
    xs = np.linspace(0.0, (nx - 1) * dx, nx)
    zs = np.linspace(0.0, (nz - 1) * dz, nz)
    X, Z = np.meshgrid(xs, zs, indexing="ij")  # (nx, nz)

    tx0 = 0.5 * s_um
    tx1 = tx0 + w_um
    tz0 = z_bot_um
    tz1 = z_bot_um + t_um

    # Cell-centered permittivity grid (nx-1, nz-1)
    Xc = 0.5 * (X[:-1, :-1] + X[1:, 1:])
    Zc = 0.5 * (Z[:-1, :-1] + Z[1:, 1:])
    if conformal:
        # Euclidean distance to {TM2 trace union mirror trace at -x} U {z <= z_bot}
        dx_r = np.maximum(np.maximum(tx0 - Xc, 0.0), Xc - tx1)
        dz_r = np.maximum(np.maximum(tz0 - Zc, 0.0), Zc - tz1)
        d_trace = np.hypot(dx_r, dz_r)
        # Mirror trace across x = 0 contributes conformal coating from left side
        dx_l = np.maximum(np.maximum(-tx1 - Xc, 0.0), Xc - (-tx0))
        d_mirror = np.hypot(dx_l, dz_r)
        d_beol = np.maximum(Zc - tz0, 0.0)
        d_min = np.minimum(np.minimum(d_trace, d_mirror), d_beol)

        eps = np.full_like(Xc, eps_air)
        eps = np.where(d_min <= ox_thick_um + ni_thick_um, eps_ni, eps)
        eps = np.where(d_min <= ox_thick_um, eps_ox, eps)
        eps = np.where(Zc <= tz0, eps_ox, eps)
    else:
        eps = np.full_like(Xc, eps_air)
        eps = np.where(Zc <= tz1 + ox_thick_um + ni_thick_um, eps_ni, eps)
        eps = np.where(Zc <= tz1 + ox_thick_um, eps_ox, eps)

    # Trace mask on grid nodes
    is_trace = (X >= tx0 - 1e-9) & (X <= tx1 + 1e-9) & (Z >= tz0 - 1e-9) & (Z <= tz1 + 1e-9)

    def solve_mode(odd: bool) -> float:
        n_tot = nx * nz
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []
        rhs = np.zeros(n_tot, dtype=np.float64)

        def idx(i: int, j: int) -> int:
            return i * nz + j

        for i in range(nx):
            for j in range(nz):
                p = idx(i, j)
                if is_trace[i, j]:
                    rows.append(p)
                    cols.append(p)
                    vals.append(1.0)
                    rhs[p] = 1.0
                    continue
                if j == 0 or j == nz - 1 or i == nx - 1 or (odd and i == 0):
                    rows.append(p)
                    cols.append(p)
                    vals.append(1.0)
                    rhs[p] = 0.0
                    continue

                # Finite-volume flux balance around node (i, j)
                diag = 0.0
                if i > 0:
                    e_w = 0.5 * (eps[i - 1, j - 1] + eps[i - 1, j])
                    c_w = e_w * dz / dx
                    rows.append(p)
                    cols.append(idx(i - 1, j))
                    vals.append(-c_w)
                    diag += c_w
                # East face (doubled when i == 0 in even Neumann symmetry mode)
                e_e = 0.5 * (eps[i, j - 1] + eps[i, j])
                c_e = e_e * dz / dx * (2.0 if i == 0 else 1.0)
                rows.append(p)
                cols.append(idx(i + 1, j))
                vals.append(-c_e)
                diag += c_e

                e_s = 0.5 * (eps[max(i - 1, 0), j - 1] + eps[min(i, nx - 2), j - 1])
                c_s = e_s * dx / dz
                rows.append(p)
                cols.append(idx(i, j - 1))
                vals.append(-c_s)
                diag += c_s

                e_n = 0.5 * (eps[max(i - 1, 0), j] + eps[min(i, nx - 2), j])
                c_n = e_n * dx / dz
                rows.append(p)
                cols.append(idx(i, j + 1))
                vals.append(-c_n)
                diag += c_n

                rows.append(p)
                cols.append(p)
                vals.append(diag)

        mat = sparse.csc_matrix((vals, (rows, cols)), shape=(n_tot, n_tot))
        v = spsolve(mat, rhs).reshape((nx, nz))

        # Gauss's law energy: Q = 2 * W_e / V_trace = sum_cells eps0*eps*|grad V|^2 * dx * dz
        vx = (v[1:, :] - v[:-1, :]) / dx
        vz = (v[:, 1:] - v[:, :-1]) / dz
        ex2 = 0.5 * (vx[:, :-1] ** 2 + vx[:, 1:] ** 2)
        ez2 = 0.5 * (vz[:-1, :] ** 2 + vz[1:, :] ** 2)
        return float(np.sum(EPS0 * eps * (ex2 + ez2)) * dx * dz)

    q_odd = solve_mode(odd=True)
    q_even = solve_mode(odd=False)
    return 0.5 * (q_odd - q_even)


def compute_conformal_table(stackup: StackupData, s_grid_um: np.ndarray) -> np.ndarray:
    t_um = stackup.tm2_z_max_um - stackup.tm2_z_min_um
    alphas = np.zeros_like(s_grid_um, dtype=np.float64)
    for idx, s in enumerate(s_grid_um):
        c_conf = solve_tm2_mutual_cap_2d(
            float(s), 10.0, t_um, stackup.tm2_z_min_um, True,
            stackup.eps_ox, stackup.eps_ni, stackup.passi_ox_thick_um, stackup.passi_ni_thick_um,
        )
        c_plan = solve_tm2_mutual_cap_2d(
            float(s), 10.0, t_um, stackup.tm2_z_min_um, False,
            stackup.eps_ox, stackup.eps_ni, stackup.passi_ox_thick_um, stackup.passi_ni_thick_um,
        )
        alphas[idx] = c_conf / max(c_plan, 1e-30)
    return alphas


def run_analytical_verification(stackup: StackupData, bottom_is_pec: bool) -> None:
    print("=== Analytical & Physical Verification Suite ===")
    rho_test = np.array([1.0e-6, 10.0e-6, 50.0e-6, 200.0e-6, 1000.0e-6])

    # 1. Homogeneous medium: scattered term must vanish
    hom = [DielectricSlab("OX", -200e-6, 50e-6, 4.1, 0.0)]
    gv_h = sommerfeld_integrate(hom, 5e-6, 12e-6, rho_test, 10e9, "gv", False, 4.1, 4.1, 4.1)
    ga_h = sommerfeld_integrate(hom, 5e-6, 12e-6, rho_test, 10e9, "ga", False, 4.1, 4.1, 4.1)
    err_gv_h = np.max(np.abs(gv_h))
    err_ga_h = np.max(np.abs(ga_h))
    print(f"  [1] Homogeneous zero-scat: max|GV|={err_gv_h:.2e}, max|GA|={err_ga_h:.2e}")
    assert err_gv_h < 1e-5 and err_ga_h < 1e-5, "homogeneous limit failed"

    # 2. Half-space electrostatic image theorem (oxide 4.1 above lossless Si 11.9)
    hs = [DielectricSlab("OX", 0.0, 200e-6, 4.1, 0.0)]
    za, zb = 2e-6, 8e-6
    gv_hs = sommerfeld_integrate(hs, za, zb, rho_test, 0.0, "gv", False, 4.1, 4.1, 11.9)
    r_img = np.sqrt(rho_test**2 + (za + zb) ** 2)
    expected_hs = ((4.1 - 11.9) / (4.1 + 11.9)) / (4.1 * r_img)
    rel_hs = np.max(np.abs(gv_hs - expected_hs) / np.abs(expected_hs))
    print(f"  [2] Dielectric half-space GV image: max rel err = {rel_hs:.2e}")
    assert rel_hs < 1e-5, f"half-space image failed: {rel_hs}"

    # 3. Dynamic PEC ground plane image theorem at 40 GHz in eps_r = 4.1
    pec_slab = [DielectricSlab("OX", 0.0, 200e-6, 4.1, 0.0)]
    k_ox = (2.0 * math.pi * 40e9 / C0) * math.sqrt(4.1)
    ga_pec = sommerfeld_integrate(pec_slab, za, zb, rho_test, 40e9, "ga", True, 4.1, 4.1, 4.1)
    expected_ga = -np.exp(-1j * k_ox * r_img) / r_img
    rel_ga_arr = np.abs(ga_pec - expected_ga) / np.abs(expected_ga)
    rel_ga = np.max(rel_ga_arr)
    print(f"  [3] Dynamic 40 GHz PEC-ground GA image: max rel err = {rel_ga:.2e} per_rho={np.array2string(rel_ga_arr, formatter={'float_kind': lambda x: f'{x:.2e}'})}")
    assert rel_ga < 1e-5, f"dynamic PEC image failed: {rel_ga}"

    # 4. Conformal 2D Laplace PDE uniform-dielectric sanity test (must yield alpha == 1.0)
    alpha_unif = solve_tm2_mutual_cap_2d(4.0, 10.0, 3.0, 11.23, True, 4.1, 4.1, 1.5, 0.4, 4.1) / \
                 solve_tm2_mutual_cap_2d(4.0, 10.0, 3.0, 11.23, False, 4.1, 4.1, 1.5, 0.4, 4.1)
    print(f"  [4] Conformal 2D Laplace uniform check: alpha = {alpha_unif:.6f}")
    assert abs(alpha_unif - 1.0) < 1e-5, f"uniform conformal check failed: {alpha_unif}"

    # 5. SG13G2 lossy substrate passivity sign check on TOTAL kernels (hom + scat) at 10 & 65 GHz
    za_sg, zb_sg = 1.25e-6, 12.73e-6
    r_dir_sg = np.sqrt(rho_test**2 + (zb_sg - za_sg) ** 2)
    for f_chk in (10e9, 65e9):
        gv_scat = sommerfeld_integrate(stackup.slabs, za_sg, zb_sg, rho_test, f_chk, "gv", bottom_is_pec)
        ga_scat = sommerfeld_integrate(stackup.slabs, za_sg, zb_sg, rho_test, f_chk, "ga", bottom_is_pec)
        k_ox_chk = (2.0 * math.pi * f_chk / C0) * math.sqrt(EPS_REF)
        ga_hom = np.exp(-1j * k_ox_chk * r_dir_sg) / r_dir_sg
        ga_tot = ga_hom + ga_scat
        print(
            f"  [5] SG13G2 {f_chk/1e9:.0f} GHz passivity (total): "
            f"min Im(GV_tot)={np.min(gv_scat.imag):.2e} (>=0), "
            f"max Im(GA_tot)={np.max(ga_tot.imag):.2e} (<=0), "
            f"Im(GA_scat)=[{np.min(ga_scat.imag):.2e}, {np.max(ga_scat.imag):.2e}]"
        )
        assert np.all(gv_scat.imag >= -1e-6), f"non-passive GV_tot at {f_chk} Hz: {gv_scat}"
        assert np.all(ga_tot.imag <= 1e-6), f"non-passive GA_tot at {f_chk} Hz: {ga_tot}"
    print("  ALL ANALYTICAL VERIFICATION GATES PASSED.\n")



# --- Milestone B: Verified Formulation C + Quadrant-I contour + safe Wynn-epsilon ---
_MB_J0_ZEROS = jn_zeros(0, 56)
_MB_GL12_X, _MB_GL12_W = np.polynomial.legendre.leggauss(12)
_MB_GL16_X, _MB_GL16_W = np.polynomial.legendre.leggauss(16)


def _proper_gamma_q1(k_rho: np.ndarray, k_sq: complex) -> np.ndarray:
    g = np.sqrt(k_rho.astype(np.complex128) ** 2 - k_sq)
    flip = (g.real < 0.0) | ((np.abs(g.real) < 1e-14) & (g.imag < 0.0))
    return np.where(flip, -g, g)


def _wynn_safe_vec(s_vals: np.ndarray) -> np.ndarray:
    n_t, n_p = s_vals.shape
    if n_t < 3:
        return s_vals[-1]
    out = s_vals[-1].copy()
    for p in range(n_p):
        col = s_vals[:, p]
        scale = max(float(np.max(np.abs(col))), 1e-30)
        e_prev = np.zeros(n_t, dtype=np.complex128)
        e_curr = col
        best = col[-1]
        k = 1
        while len(e_curr) >= 2:
            diff = e_curr[1:] - e_curr[:-1]
            if np.any(np.abs(diff) <= 1e-13 * scale):
                break
            e_next = e_prev[1:] + 1.0 / diff
            if not np.all(np.isfinite(e_next)):
                break
            if k % 2 == 0:
                cand = e_next[-1]
                if abs(cand) <= 10.0 * scale + 1e-12:
                    best = cand
            e_prev = e_curr[:-1]
            e_curr = e_next
            k += 1
        out[p] = best
    return out


def eval_all_pairs_formc(
    slabs: Sequence[DielectricSlab],
    z_m: Sequence[float],
    pairs: Sequence[tuple[int, int]],
    kc: np.ndarray,
    freq_hz: float,
    bottom_is_pec: bool = True,
    eps_ref: float = EPS_REF,
    top_eps_r: float = 1.0,
    bot_eps_r: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Pair-batched Michalski-Zheng Formulation C spectral scattered (G_V, G_A)."""
    n = len(slabs)
    k = np.asarray(kc, dtype=np.complex128)
    nk = k.shape[0]
    k0_sq = (2.0 * math.pi * freq_hz / C0) ** 2
    eps_list = [s.complex_eps_r(freq_hz) for s in slabs]
    gammas = [_proper_gamma_q1(k, k0_sq * e) for e in eps_list]
    g_top = _proper_gamma_q1(k, k0_sq * complex(top_eps_r, 0.0))
    g_bot = _proper_gamma_q1(k, k0_sq * complex(bot_eps_r, 0.0))
    g_ref = _proper_gamma_q1(k, k0_sq * eps_ref)
    p_sq = [np.exp(-2.0 * g * s.thickness) for g, s in zip(gammas, slabs)]
    p_one = [np.exp(-g * s.thickness) for g, s in zip(gammas, slabs)]

    def build_r(mode: str):
        if mode == "tm":
            def rl(e1, e2, g1, g2):
                den = e1 * g2 + e2 * g1
                return (e1 * g2 - e2 * g1) / np.where(np.abs(den) < 1e-30, 1e-30, den)
        else:
            def rl(_e1, _e2, g1, g2):
                den = g1 + g2
                return (g1 - g2) / np.where(np.abs(den) < 1e-30, 1e-30, den)
        rp = [None] * n
        rp[n - 1] = rl(eps_list[n - 1], complex(top_eps_r, 0.0), gammas[n - 1], g_top)
        for i in range(n - 2, -1, -1):
            r_l = rl(eps_list[i], eps_list[i + 1], gammas[i], gammas[i + 1])
            tmp = rp[i + 1] * p_sq[i + 1]
            rp[i] = (r_l + tmp) / (1.0 + r_l * tmp)
        rm = [None] * n
        rm[0] = np.full(nk, -1.0 + 0.0j) if bottom_is_pec else rl(eps_list[0], complex(bot_eps_r, 0.0), gammas[0], g_bot)
        for i in range(1, n):
            r_l = rl(eps_list[i], eps_list[i - 1], gammas[i], gammas[i - 1])
            tmp = rm[i - 1] * p_sq[i - 1]
            rm[i] = (r_l + tmp) / (1.0 + r_l * tmp)
        return rp, rm

    rp_e, rm_e = build_r("tm")
    rp_h, rm_h = build_r("te")
    dres_e = [1.0 / (1.0 - rp_e[i] * rm_e[i] * p_sq[i]) for i in range(n)]
    dres_h = [1.0 / (1.0 - rp_h[i] * rm_h[i] * p_sq[i]) for i in range(n)]
    z_idx = [find_layer_idx(slabs, z) for z in z_m]

    def f_pair(rp, rm, dres, za, zb, sa, sb):
        if sa == sb:
            zs, gs, ds = slabs[sa], gammas[sa], slabs[sa].thickness
            dz = abs(zb - za)
            return dres[sa] * (
                np.exp(-gs * dz)
                + rp[sa] * np.exp(-gs * (2.0 * zs.z_max_m - zb - za))
                + rm[sa] * np.exp(-gs * (zb + za - 2.0 * zs.z_min_m))
                + rp[sa] * rm[sa] * np.exp(-gs * (2.0 * ds - dz))
            )
        zs, gs, ds = slabs[sa], gammas[sa], slabs[sa].thickness
        fc = dres[sa] * (1.0 + rp[sa]) * (
            np.exp(-gs * (zs.z_max_m - za)) + rm[sa] * np.exp(-gs * (ds + za - zs.z_min_m))
        )
        for i in range(sa + 1, sb):
            fc = fc * ((1.0 + rp[i]) * p_one[i]) / (1.0 + rp[i] * p_sq[i])
        zm, gm, dm = slabs[sb], gammas[sb], slabs[sb].thickness
        return (fc / (1.0 + rp[sb] * p_sq[sb])) * (
            np.exp(-gm * (zb - zm.z_min_m)) + rp[sb] * np.exp(-gm * (2.0 * dm - (zb - zm.z_min_m)))
        )

    gv_out = np.empty((len(pairs), nk), dtype=np.complex128)
    ga_out = np.empty((len(pairs), nk), dtype=np.complex128)
    k_eps = max(1e-3 * math.sqrt(k0_sq), 1e-6)
    small = np.abs(k) < k_eps
    inv_k2 = np.where(small, 0.0, 1.0 / (k * k))
    for pi, (ia, ib) in enumerate(pairs):
        za, zb = z_m[ia], z_m[ib]
        if za <= zb:
            sa, sb = z_idx[ia], z_idx[ib]
        else:
            za, zb = zb, za
            sa, sb = z_idx[ib], z_idx[ia]
        fe = f_pair(rp_e, rm_e, dres_e, za, zb, sa, sb)
        fh = f_pair(rp_h, rm_h, dres_h, za, zb, sa, sb)
        gs, es = gammas[sa], eps_list[sa]
        hom = np.exp(-g_ref * abs(zb - za)) / g_ref
        ga_out[pi] = fh / gs - hom
        ratio = (fh - fe) * inv_k2
        if np.any(small):
            ks = np.array([k_eps * (1.0 + 0.3j)])
            gv0, _ = eval_all_pairs_formc(slabs, [za, zb], [(0, 1)], ks, freq_hz, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r)
            gv_tmp = fe / (es * gs) + (k0_sq / gs) * ratio - hom / eps_ref
            gv_out[pi] = np.where(small, gv0[0, 0], gv_tmp)
        else:
            gv_out[pi] = fe / (es * gs) + (k0_sq / gs) * ratio - hom / eps_ref
    return gv_out, ga_out


def solve_freq_formc_batched(
    slabs: Sequence[DielectricSlab],
    z_m: Sequence[float],
    pairs: Sequence[tuple[int, int]],
    rho_m: np.ndarray,
    freq_hz: float,
    bottom_is_pec: bool = True,
    eps_ref: float = EPS_REF,
    top_eps_r: float = 1.0,
    bot_eps_r: float = 1.0,
    h_frac: float = 0.15,
) -> tuple[np.ndarray, np.ndarray]:
    """Sommerfeld integral over Q1 deformed contour + safe-Wynn real-axis tail."""
    n_p = len(pairs)
    n_r = len(rho_m)
    if freq_hz <= 0.0:
        gv = np.zeros((n_p, n_r), dtype=np.complex128)
        ga = np.zeros((n_p, n_r), dtype=np.complex128)
        for pi, (ia, ib) in enumerate(pairs):
            gv[pi] = sommerfeld_integrate(slabs, z_m[ia], z_m[ib], rho_m, 0.0, "gv", bottom_is_pec, eps_ref, top_eps_r, bot_eps_r)
            ga[pi] = sommerfeld_integrate(slabs, z_m[ia], z_m[ib], rho_m, 0.0, "ga", bottom_is_pec, eps_ref, top_eps_r, bot_eps_r)
        return gv, ga

    eps_max = max([s.eps_r for s in slabs] + [eps_ref, top_eps_r, bot_eps_r])
    k0 = 2.0 * math.pi * freq_hz / C0
    k_c = max(1.30 * k0 * math.sqrt(eps_max), 200.0)
    h = min(h_frac * k0, 1800.0)
    if h < 1.0:
        h = 0.0
    n_panels = max(16, min(32, int(math.ceil(k_c * float(np.max(rho_m)) / 2.5))))
    t_edges = np.linspace(0.0, math.pi, n_panels + 1)
    gv_base = np.zeros((n_p, n_r), dtype=np.complex128)
    ga_base = np.zeros((n_p, n_r), dtype=np.complex128)
    for ea, eb in zip(t_edges[:-1], t_edges[1:]):
        t = 0.5 * (eb - ea) * _MB_GL16_X + 0.5 * (ea + eb)
        wt = 0.5 * (eb - ea) * _MB_GL16_W
        kc = 0.5 * k_c * (1.0 - np.cos(t)) + 1j * h * np.sin(t)
        dk = 0.5 * k_c * np.sin(t) + 1j * h * np.cos(t)
        gvk, gak = eval_all_pairs_formc(slabs, z_m, pairs, kc, freq_hz, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r)
        jmat = jv(0, kc[:, None] * rho_m[None, :])
        fac = (kc * dk * wt)[:, None] * jmat
        gv_base += gvk @ fac
        ga_base += gak @ fac

    gv_out = gv_base.copy()
    ga_out = ga_base.copy()
    for ri, rho in enumerate(rho_m):
        k_breaks = [k_c]
        for z0 in _MB_J0_ZEROS:
            kz = z0 / rho
            if kz > k_breaks[-1] * 1.0001:
                k_breaks.append(kz)
            if len(k_breaks) >= 48:
                break
        first_break = k_breaks[1] if len(k_breaks) > 1 else (k_c + 2.4048 / rho)
        if first_break > k_c * 10.0:
            edges = np.geomspace(k_c, min(first_break, 6.0e7), 10)
            for a, b in zip(edges[:-1], edges[1:]):
                kn = 0.5 * (b - a) * _MB_GL16_X + 0.5 * (a + b)
                kw = 0.5 * (b - a) * _MB_GL16_W
                gvk, gak = eval_all_pairs_formc(slabs, z_m, pairs, kn, freq_hz, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r)
                wvec = kn * j0(kn * rho) * kw
                gv_out[:, ri] += gvk @ wvec
                ga_out[:, ri] += gak @ wvec
            k_start = 1
        else:
            k_start = 0

        gv_terms = []
        ga_terms = []
        for idx in range(k_start, len(k_breaks) - 1):
            a, b = k_breaks[idx], k_breaks[idx + 1]
            kn = 0.5 * (b - a) * _MB_GL12_X + 0.5 * (a + b)
            kw = 0.5 * (b - a) * _MB_GL12_W
            gvk, gak = eval_all_pairs_formc(slabs, z_m, pairs, kn, freq_hz, bottom_is_pec, eps_ref, top_eps_r, bot_eps_r)
            wvec = kn * j0(kn * rho) * kw
            gv_terms.append(gvk @ wvec)
            ga_terms.append(gak @ wvec)
        if gv_terms:
            gv_ps = np.cumsum(np.array(gv_terms, dtype=np.complex128), axis=0)
            ga_ps = np.cumsum(np.array(ga_terms, dtype=np.complex128), axis=0)
            gv_out[:, ri] += _wynn_safe_vec(gv_ps) if len(gv_terms) >= 6 else gv_ps[-1]
            ga_out[:, ri] += _wynn_safe_vec(ga_ps) if len(ga_terms) >= 6 else ga_ps[-1]
    return gv_out, ga_out


def verify_formc_gates(stackup: StackupData) -> None:
    rho_chk = np.array([1e-6, 10e-6, 50e-6, 200e-6, 1000e-6, 2000e-6])
    za, zb = 2e-6, 8e-6
    r_img = np.sqrt(rho_chk**2 + (za + zb) ** 2)
    hom = [DielectricSlab("OX", -200e-6, 50e-6, EPS_REF, 0.0)]
    pec = [DielectricSlab("OX", 0.0, 200e-6, EPS_REF, 0.0)]
    for f in (10e9, 65e9, 110e9):
        gv_h, ga_h = solve_freq_formc_batched(hom, [5e-6, 12e-6], [(0, 1)], rho_chk, f, False, EPS_REF, EPS_REF, EPS_REF)
        assert max(np.max(np.abs(gv_h)), np.max(np.abs(ga_h))) < 1e-6
        gv_p, ga_p = solve_freq_formc_batched(pec, [za, zb], [(0, 1)], rho_chk, f, True, EPS_REF, EPS_REF, EPS_REF)
        k_ox = (2.0 * math.pi * f / C0) * math.sqrt(EPS_REF)
        exp_gv = -np.exp(-1j * k_ox * r_img) / (EPS_REF * r_img)
        exp_ga = -np.exp(-1j * k_ox * r_img) / r_img
        ev = float(np.max(np.abs(gv_p[0] - exp_gv) / np.abs(exp_gv)))
        ea = float(np.max(np.abs(ga_p[0] - exp_ga) / np.abs(exp_ga)))
        print(f"  [PEC {f/1e9:5.0f} GHz] GV_err={ev:.2e}, GA_err={ea:.2e}")
        assert ev < 5e-5 and ea < 5e-5
    ztm2 = 12.73e-6
    for f in (65e9, 110e9):
        gv08, ga08 = solve_freq_formc_batched(stackup.slabs, [ztm2], [(0, 0)], np.array([10e-6, 200e-6, 1500e-6]), f, True, h_frac=0.08)
        gv25, ga25 = solve_freq_formc_batched(stackup.slabs, [ztm2], [(0, 0)], np.array([10e-6, 200e-6, 1500e-6]), f, True, h_frac=0.25)
        dv = float(np.max(np.abs(gv08 - gv25) / np.abs(gv25)))
        da = float(np.max(np.abs(ga08 - ga25) / np.abs(ga25)))
        print(f"  [ContourInv {f/1e9:5.0f} GHz] dGV={dv:.2e}, dGA={da:.2e}")
        assert dv < 1e-3 and da < 1e-3
    print("  FORMULATION C VERIFICATION GATES PASSED.")


def check_lut_ga_psd(z_planes_um: np.ndarray, rho_grid_um: np.ndarray, freq_grid_hz: np.ndarray, ga_scat: np.ndarray) -> None:
    pairs = [(i, j) for i in range(len(z_planes_um)) for j in range(i, len(z_planes_um))]
    tm2_idx = int(np.argmin(np.abs(z_planes_um - 12.73)))
    tm2_pair = pairs.index((tm2_idx, tm2_idx))
    xs_um = np.linspace(0.0, 2000.0, 11)
    for fi in (16, 22, len(freq_grid_hz) - 1):
        if fi >= len(freq_grid_hz):
            continue
        f_hz = float(freq_grid_hz[fi])
        if f_hz <= 0.0:
            continue
        k_ox = (2.0 * math.pi * f_hz / C0) * math.sqrt(EPS_REF)
        mat = np.zeros((len(xs_um), len(xs_um)))
        for i in range(len(xs_um)):
            for j in range(len(xs_um)):
                d_um = abs(xs_um[i] - xs_um[j])
                if d_um < 1e-9:
                    mat[i, j] = -(-k_ox + float(np.interp(0.1, rho_grid_um, ga_scat[tm2_pair, fi].imag)))
                else:
                    d_m = d_um * 1e-6
                    mat[i, j] = -((-math.sin(k_ox * d_m) / d_m) + float(np.interp(d_um, rho_grid_um, ga_scat[tm2_pair, fi].imag)))
        min_eig = float(np.min(np.linalg.eigvalsh(mat)))
        print(f"  [PSD GA @ {f_hz/1e9:5.1f} GHz] self={mat[0,0]:+.2f} m^-1 | minEig(-Im GA)={min_eig:+.2e}")
        assert min_eig > -1e-2 * max(mat[0, 0], 1.0), f"Non-PSD GA Gram matrix at {f_hz} Hz: {min_eig}"


def default_grids_mB() -> tuple[np.ndarray, np.ndarray]:
    rho_grid_um = np.concatenate([np.geomspace(0.1, 200.0, 44), np.linspace(220.0, 2000.0, 56)])
    freq_grid_hz = np.concatenate([[0.0], np.geomspace(0.1e9, 40.0e9, 16), np.linspace(45.0e9, 110.0e9, 14)])
    return rho_grid_um, freq_grid_hz


def write_clkg_bin(
    out_path: Path,
    bottom_is_pec: bool,
    z_planes_um: np.ndarray,
    rho_grid_um: np.ndarray,
    freq_grid_hz: np.ndarray,
    conf_s_um: np.ndarray,
    conf_alpha: np.ndarray,
    gv_scat: np.ndarray,
    ga_scat: np.ndarray,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    flags = 1 if bottom_is_pec else 0
    header = struct.pack(
        "<4sIIfIIII",
        b"CLKG",
        1,
        flags,
        float(EPS_REF),
        len(z_planes_um),
        len(rho_grid_um),
        len(freq_grid_hz),
        len(conf_s_um),
    )

    def pack_c64(arr: np.ndarray) -> bytes:
        interleaved = np.empty(arr.shape + (2,), dtype="<f4")
        interleaved[..., 0] = arr.real.astype("<f4")
        interleaved[..., 1] = arr.imag.astype("<f4")
        return interleaved.tobytes()

    with out_path.open("wb") as f:
        f.write(header)
        f.write(z_planes_um.astype("<f4").tobytes())
        f.write(rho_grid_um.astype("<f4").tobytes())
        f.write(freq_grid_hz.astype("<f4").tobytes())
        f.write(conf_s_um.astype("<f4").tobytes())
        f.write(conf_alpha.astype("<f4").tobytes())
        f.write(pack_c64(gv_scat))
        f.write(pack_c64(ga_scat))


def main() -> int:
    parser = argparse.ArgumentParser(description="Precompute SG13G2 stratified Green's LUT")
    parser.add_argument("--xml", type=Path, default=Path("packages/web/public/data/SG13G2_300um.xml"))
    parser.add_argument("--out", type=Path, default=Path("packages/web/public/data/sg13g2_greens_v1.bin"))
    parser.add_argument("--bottom-bc", choices=["pec", "air"], default="pec")
    parser.add_argument("--f-max-ghz", type=float, default=110.0, help="Upper LUT frequency in GHz (default: 110.0)")
    parser.add_argument("--verify", action="store_true", help="Run analytical verification checks")
    args = parser.parse_args()

    bottom_is_pec = args.bottom_bc == "pec"
    stackup = load_stackup_xml(args.xml)
    print(f"Loaded {stackup.name}: {len(stackup.slabs)} slabs, {len(stackup.z_planes_um)} z-planes, bottom_bc={args.bottom_bc}")

    if args.verify:
        run_analytical_verification(stackup, bottom_is_pec)
        verify_formc_gates(stackup)

    t0 = time.perf_counter()
    z_planes_um = np.array(stackup.z_planes_um, dtype=np.float64)
    if abs(args.f_max_ghz - 110.0) < 1e-9:
        rho_grid_um, freq_grid_hz = default_grids_mB()
    else:
        rho_grid_um, _ = default_grids_mB()
        f_max = args.f_max_ghz * 1e9
        if f_max > 45.0e9:
            freq_grid_hz = np.concatenate([
                [0.0],
                np.geomspace(0.1e9, min(40.0e9, 0.65 * f_max), 16),
                np.linspace(min(45.0e9, 0.70 * f_max), f_max, 14),
            ])
        else:
            freq_grid_hz = np.concatenate([[0.0], np.geomspace(0.1e9, max(f_max, 0.2e9), 24)])
    rho_grid_m = rho_grid_um * 1e-6

    conf_s_um = np.geomspace(1.5, 40.0, 16)
    print("Solving 2D Laplace PDE for conformal TopMetal2 passivation factor...")
    conf_alpha = compute_conformal_table(stackup, conf_s_um)
    print(
        f"  alpha_conf(s): s=1.5 um -> {conf_alpha[0]:.4f}, "
        f"s=6.0 um -> {np.interp(6.0, conf_s_um, conf_alpha):.4f}, "
        f"s=40 um -> {conf_alpha[-1]:.4f}"
    )

    n_z = len(z_planes_um)
    pairs: List[Tuple[int, int]] = [(i, j) for i in range(n_z) for j in range(i, n_z)]
    n_pairs = len(pairs)
    n_f = len(freq_grid_hz)
    n_r = len(rho_grid_um)

    gv_scat = np.zeros((n_pairs, n_f, n_r), dtype=np.complex128)
    ga_scat = np.zeros((n_pairs, n_f, n_r), dtype=np.complex128)

    z_m = z_planes_um * 1e-6
    print(f"Computing Formulation-C Sommerfeld LUT: {n_pairs} pairs x {n_f} freqs x {n_r} rho pts (0..{args.f_max_ghz:.1f} GHz)...")
    for fi, f_hz in enumerate(freq_grid_hz):
        gvf, gaf = solve_freq_formc_batched(
            stackup.slabs, z_m, pairs, rho_grid_m, float(f_hz), bottom_is_pec
        )
        gv_scat[:, fi, :] = gvf
        ga_scat[:, fi, :] = gaf
        print(f"  freq {fi + 1:2d}/{n_f}: {float(f_hz) * 1e-9:6.2f} GHz ({time.perf_counter() - t0:.1f}s)", flush=True)

    assert np.all(np.isfinite(gv_scat)) and np.all(np.isfinite(ga_scat)), "NaN/Inf in LUT!"
    if bottom_is_pec:
        check_lut_ga_psd(z_planes_um, rho_grid_um, freq_grid_hz, ga_scat)
    write_clkg_bin(
        args.out,
        bottom_is_pec,
        z_planes_um,
        rho_grid_um,
        freq_grid_hz,
        conf_s_um,
        conf_alpha,
        gv_scat,
        ga_scat,
    )

    size_bytes = args.out.stat().st_size
    print(f"Wrote {args.out} ({size_bytes:,} bytes, {size_bytes / 1024:.1f} KiB) in {time.perf_counter() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
