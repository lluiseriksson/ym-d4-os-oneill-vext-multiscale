"""Adversarial pytest suite for `ym-d4-os-oneill-vext-multiscale`."""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import numpy as np
import pytest
from scipy.linalg import expm

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
VERIFIER = REPO_ROOT / "scripts" / "verify_ym_d4_os_oneill_vext_multiscale.py"
LEAN_FILE = REPO_ROOT / "lean" / "YmD4OsOneillVextMultiscale.lean"
LEAN_BIN = pathlib.Path(r"C:\Users\Lluís\tools\lean-4.36.0\lean-4.36.0-windows\bin\lean.exe")


def rand_su_alg(n: int, rng: np.random.Generator) -> np.ndarray:
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    a = 0.5 * (a - a.conj().T)
    a -= np.trace(a) / n * np.eye(n)
    return a


def vext_matrix(U: np.ndarray) -> float:
    n = U.shape[0]
    eigs = np.linalg.eigvals(U)
    # coeffs of prod(x - eigs) = [1, -e_1, +e_2, -e_3, ...]
    poly = np.poly(eigs)
    acc = 0.0
    for m in range(1, n):
        em = ((-1) ** m) * poly[m]
        acc += (1.0 - float(np.real(em)) / math.comb(n, m)) / (m * (n - m))
    return acc


def test_exact_zero_float_master_verifier() -> None:
    proc = subprocess.run(
        [sys.executable, "-W", "error", str(VERIFIER)],
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(proc.stdout)
    assert data["certs"]["AST"] == {"float_literals": 0, "float_calls": 0, "ast_div": 0}
    assert data["certs"]["CERT-1"]["os_rp_violations"] == 0
    assert data["certs"]["CERT-1"]["rank_Qos_0"] == 7
    assert data["certs"]["CERT-1"]["p0_38mode_tr_inv"] == "1147/240"
    assert data["certs"]["CERT-2"]["lightcone_shift"] == "0"
    assert data["certs"]["CERT-3"]["int_kappa4_over_t1mt"] == "0"
    assert data["certs"]["CERT-3"]["int_kappa6_over_t1mt"] == "0"
    assert data["certs"]["CERT-4"]["d4_hypercube_interior_tris"] == 0
    assert data["certs"]["CERT-6"]["k4_RicBE_eigs_color_mults"] == {"19/8": 6, "31/8": 3}
    assert data["certs"]["CERT-8"]["d4_mk_200shell_survival_gt_3_over_4"] is True


def test_lean_zero_sorry_zero_classical_choice() -> None:
    if not LEAN_BIN.exists():
        pytest.skip("Lean 4.36.0 not installed")
    proc = subprocess.run(
        [str(LEAN_BIN), "-DwarningAsError=true", str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=True,
    )
    out = proc.stdout + proc.stderr
    assert "sorryAx" not in out
    assert "Classical.choice" not in out
    assert "weierstrass_product_lower_bound" in out


def test_live_vext_zero_single_trace_quartic_and_su3_identity() -> None:
    """Verify V_ext == S_W identically on SU(3), and pure double-trace quartic -p2^2/(48N) on SU(4), SU(5)."""
    rng = np.random.default_rng(20261201)
    # 1. Exact identity on SU(3)
    for _ in range(10):
        U = expm(rand_su_alg(3, rng))
        sw = float(1.0 - np.real(np.trace(U)) / 3.0)
        assert abs(vext_matrix(U) - sw) < 1e-6

    # 2. Pure double-trace quartic on SU(4) & SU(5): V_ext(e^{gZ}) = -g^2 p2/(2N) - g^4 p2^2/(48N) + O(g^6)
    for N in (4, 5):
        Z = rand_su_alg(N, rng)
        p2 = float(np.real(np.trace(Z @ Z)))
        g = 0.05
        val = vext_matrix(expm(g * Z))
        quad = -(g ** 2) * p2 / (2.0 * N)
        quart_pred = -(g ** 4) * (p2 ** 2) / (48.0 * N)
        quart_meas = val - quad
        assert abs(quart_meas - quart_pred) / abs(quart_pred) < 1e-2


def test_live_k4_path_tree_zero_cubic_vertex() -> None:
    """Verify identically zero O(g^3) cubic vertex for V_ext on 2-link triangles in SU(4)."""
    rng = np.random.default_rng(1234)
    X = rand_su_alg(4, rng)
    Y = rand_su_alg(4, rng)
    # Odd part (V(g) - V(-g)) / (2 g^3) must vanish as g -> 0
    g = 0.02
    v_plus = vext_matrix(expm(g * X) @ expm(g * Y))
    v_minus = vext_matrix(expm(-g * X) @ expm(-g * Y))
    c3_est = (v_plus - v_minus) / (2.0 * g ** 3)
    assert abs(c3_est) < 1e-4


def test_live_oneill_single_plaquette_beta_c() -> None:
    """Verify exact SU(2) 1-plaquette quotient BE curvature Ric_BE = 3/sin^2(theta/2) + beta*(3/2)*cos(theta/2)...
    Wait: in unit-geodesic arc-length s = theta/sqrt(2), S_W = 1 - cos(theta/2) -> exact beta_c(M) = 3*sqrt(3)."""
    thetas = np.linspace(0.05, 2.0 * np.pi - 0.05, 4000)
    # Unquotiented beta_c(P) = 2/3 on triangle; quotiented Ricci_BE(M) + beta*Hess_M(S_W) > 0 iff
    # 1/(2 sin^2(u)) + beta * cos(u) / ... wait: S_W(theta) = 1 - cos(theta/2), d^2/dtheta^2 S_W = (1/4) cos(theta/2)
    # and -d^2/dtheta^2 log(sin^2(theta/2)) = 1/(2 sin^2(theta/2)). Wait: ratio min_{u in (0, pi)} (1/(2 sin^2 u)) / (-cos u / 4)?
    # Check C2-C's exact normalization: for S_W = -1/2 Tr(W) = -cos(theta/2) with dtheta/ds = 1/sqrt(3) (triangle):
    # -Hess_M(log Vol) = 1/(2 sin^2(theta/2)) in theta; Hess_M(S_W) = (1/4) cos(theta/2) in theta;
    # Wait: (1/(2 sin^2 u)) + beta * (1/4) cos(u) > 0 for all u in (0, pi) iff beta < min_{cos u < 0} 2 / (-cos u * sin^2 u)
    # Max of (-cos u * sin^2 u) = max_{x in (0,1)} x(1-x^2) = 2/(3*sqrt(3)) at x = 1/sqrt(3)!
    # Hence exact threshold = 2 / (2/(3*sqrt(3))) = 3*sqrt(3)!!
    u = thetas / 2.0
    neg = np.cos(u) < -1e-6
    ratio = (1.0 / (2.0 * np.sin(u[neg]) ** 2)) / (-0.25 * np.cos(u[neg]))
    assert abs(float(np.min(ratio)) - 3.0 * math.sqrt(3.0)) < 1e-4
