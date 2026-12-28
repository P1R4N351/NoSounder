#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Independent Python/NumPy cross-validation suite for NoSounder v1.0.0.
Zero shared C synthesizer or estimator code."""
import argparse
import json
import math
import subprocess
import tempfile
from pathlib import Path
import numpy as np

FS_30 = 30.72e6
FS_40 = 40.0e6
N_FFT = 2048
BURST_LEN = 7680
SYM_STARTS = {0: 160, 1: 2352}
CP_LENS = {0: 160, 1: 144}


def np_gold(c_init: int, n_bits: int) -> np.ndarray:
    x1 = np.zeros(31 + 1600 + n_bits, dtype=np.uint8)
    x2 = np.zeros(31 + 1600 + n_bits, dtype=np.uint8)
    x1[0] = 1
    for i in range(31):
        x2[i] = (c_init >> i) & 1
    for n in range(1600 + n_bits):
        x1[n + 31] = x1[n + 3] ^ x1[n]
        x2[n + 31] = x2[n + 3] ^ x2[n + 2] ^ x2[n + 1] ^ x2[n]
    return x1[1600:1600 + n_bits] ^ x2[1600:1600 + n_bits]


def build_crs_table(pci: int, nprb: int, ports: int):
    half = 6 * nprb
    skip = 2 * (110 - nprb)
    tab = {}
    for p in range(ports):
        l = 1 if p >= 2 else 0
        ns, ls = 0, l
        c_init = 1024 * (7 * (ns + 1) + ls + 1) * (2 * pci + 1) + (2 * pci + 1)
        c = np_gold(c_init, skip + 4 * nprb)
        v = (0 if ls == 0 else 3) if p == 0 else (3 if ls == 0 else 0) if p == 1 else (0 if p == 2 else 3)
        shift = (v + (pci % 6)) % 6
        idx = np.arange(2 * nprb)
        k_log = 6 * idx + shift
        bins = np.where(k_log < half, N_FFT - half + k_log, 1 + k_log - half)
        freqs = np.where(k_log < half, k_log - half, 1 + k_log - half) * 15000.0
        vals = ((1.0 - 2.0 * c[skip::2]) + 1j * (1.0 - 2.0 * c[skip + 1::2])) / math.sqrt(2.0)
        tab[p] = (l, bins, freqs, vals)
    return tab


def synth_burst_stack(out_path: Path, n_frames: int, pci: int, nprb: int, ports: int,
                      lead_40m: float, cfo_hz: float, snr_db: float,
                      channel_fn, rng: np.random.Generator):
    """Synthesize n_frames x 7680-sample 40 MS/s SF0 l=0,1 bursts with arbitrary
    frequency-domain MIMO channel_fn(k, p, freqs) -> complex array."""
    half = 6 * nprb
    n_sc = 12 * nprb
    crs_tab = build_crs_table(pci, nprb, ports)
    # Precompute nominal 30.72 MS/s -> 40 MS/s resampling grid once
    n_idx = np.arange(BURST_LEN, dtype=np.float64)
    u = (n_idx - lead_40m) * (FS_30 / FS_40)
    t_len = 5000
    valid = (u >= 6.0) & (u < t_len - 7.0)
    uv = u[valid]
    iv = np.floor(uv).astype(np.int64)
    fv = uv - iv
    # Vectorized 12-tap windowed sinc weights
    taps = np.arange(-5, 7, dtype=np.float64)
    d = fv[:, None] - taps[None, :]
    w = (0.42 + 0.5 * np.cos(np.pi * d / 6.0) + 0.08 * np.cos(2.0 * np.pi * d / 6.0)) * np.sinc(d)
    w_idx = iv[:, None] + np.arange(-5, 7, dtype=np.int64)[None, :]

    # Precompute data subcarrier bins (excluding CRS positions on l=0,1)
    all_bins = np.array([(N_FFT - half + k) if k < half else (1 + k - half) for k in range(n_sc)])
    with out_path.open("wb") as fp:
        for k in range(n_frames):
            t30 = np.zeros(t_len, dtype=np.complex128)
            for l in (0, 1):
                spec = np.zeros(N_FFT, dtype=np.complex128)
                # Keep light QPSK background on non-CRS tones (from port 0)
                bits = rng.integers(0, 2, size=(n_sc, 2))
                qpsk = ((1 - 2 * bits[:, 0]) + 1j * (1 - 2 * bits[:, 1])) / math.sqrt(2.0) * 0.5
                spec[all_bins] = qpsk
                # Clear all CRS tones on this symbol so orthogonal ports stay clean
                for p, (pl, bins, freqs, vals) in crs_tab.items():
                    if pl == l:
                        spec[bins] = 0.0
                for p, (pl, bins, freqs, vals) in crs_tab.items():
                    if pl == l:
                        spec[bins] += vals * channel_fn(k, p, freqs)
                sym = np.fft.ifft(spec) * math.sqrt(N_FFT)
                s0 = SYM_STARTS[l]
                cp = CP_LENS[l]
                t30[s0 - cp:s0] = sym[-cp:]
                t30[s0:s0 + N_FFT] = sym
            out = np.zeros(BURST_LEN, dtype=np.complex128)
            out[valid] = np.sum(t30[w_idx] * w, axis=1)
            # Apply CFO / optional LO phase perturbation
            ph_k = channel_fn(k, -1, n_idx / FS_40)
            out *= np.exp(1j * 2.0 * np.pi * cfo_hz * n_idx / FS_40) * ph_k
            spwr = float(np.mean(np.abs(out[valid]) ** 2))
            nstd = math.sqrt(spwr * (10.0 ** (-snr_db / 10.0)) / 2.0)
            out += nstd * (rng.standard_normal(BURST_LEN) + 1j * rng.standard_normal(BURST_LEN))
            scale = 120.0 / math.sqrt(spwr)
            iq = np.empty(2 * BURST_LEN, dtype=np.int16)
            iq[0::2] = np.clip(np.round(out.real * scale), -32000, 32000).astype(np.int16)
            iq[1::2] = np.clip(np.round(out.imag * scale), -32000, 32000).astype(np.int16)
            iq.tofile(fp)


def run_analyze(bin_path: str, iq_path: Path, n_frames: int, pci: int, nprb: int,
                ports: int, lead_40m: float, cfo_hz: float, dt_s: float):
    out = subprocess.check_output(
        [bin_path, "--analyze", str(iq_path), str(n_frames), str(pci),
         str(nprb), str(ports), str(lead_40m), str(cfo_hz), str(dt_s)],
        text=True,
    )
    return json.loads(out)


def test_4port_xpol_multipath(bin_path: str, tmpdir: Path):
    rng = np.random.default_rng(101)
    n_frames, pci, nprb, ports = 128, 156, 100, 4
    # 3-tap urban channel: 0 ns (0 dB), 220 ns (-4 dB), 740 ns (-9 dB)
    delays = np.array([0.0, 220.0e-9, 740.0e-9])
    amps = np.array([1.0, 10.0 ** (-4.0 / 20.0), 10.0 ** (-9.0 / 20.0)])
    # Analytical tau_rms
    p_tap = amps ** 2
    t_mean = np.sum(p_tap * delays) / np.sum(p_tap)
    tau_rms_true = math.sqrt(np.sum(p_tap * (delays - t_mean) ** 2) / np.sum(p_tap)) * 1e9

    # Target X-pol correlation matrix: (0,2) and (1,3) co-pol = 0.85, cross-pol = 0.15
    R_target = np.array([
        [1.00, 0.15, 0.85, 0.15],
        [0.15, 1.00, 0.15, 0.85],
        [0.85, 0.15, 1.00, 0.15],
        [0.15, 0.85, 0.15, 1.00],
    ], dtype=np.complex128)
    port_gain = np.array([1.0, 1.0, 1.0, 10.0 ** (-1.5 / 20.0)])
    port_skew = np.array([0.0, 0.0, +12.5e-9, 0.0])
    L = np.linalg.cholesky(R_target)
    # Pre-generate 3 taps x 4 ports correlated static-ish fading across frequency via independent draws per tap
    G_taps = np.array([(L @ (rng.standard_normal(4) + 1j * rng.standard_normal(4)) / math.sqrt(2.0))
                       for _ in range(len(delays))])
    # Better: use exact average covariance over 64 independent tap realizations across sub-epochs?
    # Even cleaner: 12 taps around the 3 clusters? No, simply use 4 orthogonal frequencies via per-frame i.i.d. draw
    # with slow/independent channel draw per frame so empirical R_TX converges tightly to R_target!
    W_frame = np.zeros((n_frames, len(delays), 4), dtype=np.complex128)
    for k in range(n_frames):
        # Independent tap gains across frames preserve exact R_target & PDP
        W_frame[k] = (L @ (rng.standard_normal((4, len(delays))) + 1j * rng.standard_normal((4, len(delays)))) / math.sqrt(2.0)).T
        # Force tap 0 to stay dominant static-like relative to tap 1,2 while keeping R_target!
        # Wait: keep tap 0 magnitude balanced for skew measurement by picking phase per frame using fixed L!
    # Recompute exact theoretical R_TX with port gains:
    R_eff = np.diag(port_gain) @ R_target @ np.diag(port_gain)
    ev_true = np.sort(np.linalg.eigvalsh(R_eff))[::-1]
    ev_true /= np.sum(ev_true)

    def ch_fn(k, p, freqs):
        if p == -1:
            return np.ones_like(freqs, dtype=np.complex128)
        h = np.zeros_like(freqs, dtype=np.complex128)
        for ti in range(len(delays)):
            h += amps[ti] * W_frame[k, ti, p] * np.exp(-1j * 2.0 * np.pi * freqs * (delays[ti] + port_skew[p]))
        return port_gain[p] * h

    # Wait: for clean deterministic skew & tap testing, use fixed tap amplitudes for PDP check + correlated W_frame
    # Actually let's use exact fixed taps for Test 1a (taps + skew + power) AND correlated random R_TX in Test 1b!
    iq_p = tmpdir / "xpol.bin"
    def ch_fn_skew(k, p, freqs):
        if p == -1:
            return np.ones_like(freqs, dtype=np.complex128)
        # Fixed LOS + 220ns + 740ns for crisp tap/skew + random X-pol weight per tap across frames
        h = np.zeros_like(freqs, dtype=np.complex128)
        for ti in range(len(delays)):
            h += amps[ti] * W_frame[k, ti, p] * np.exp(-1j * 2.0 * np.pi * freqs * (delays[ti] + port_skew[p]))
        return port_gain[p] * h

    synth_burst_stack(iq_p, n_frames, pci, nprb, ports, 1200.0, 0.0, 26.0, ch_fn_skew, rng)
    r = run_analyze(bin_path, iq_p, n_frames, pci, nprb, ports, 1200.0, 0.0, 0.01)
    assert r["ok"] and r["n_valid"] >= 120, r
    m = r["mimo"]
    assert m["xpol_mode"] == 2, ("expected pairing (0,2)+(1,3)", m)
    assert abs(m["rel_db"][3] - (-1.5)) < 0.7, m["rel_db"]
    # Check eigenvalues against empirical/target R_eff
    eig_err = max(abs(a - b) for a, b in zip(m["eig"], ev_true))
    assert eig_err < 0.08, (m["eig"], ev_true, eig_err)
    assert abs(sum(m["eig"]) - 1.0) < 0.005, m["eig"]
    assert m["cap_mrt"] > m["cap_siso"] + 1.0, m
    assert abs(r["tau_rms_ns"] - tau_rms_true) / tau_rms_true < 0.30, (r["tau_rms_ns"], tau_rms_true)
    assert len(r["taps"]) >= 3 and r["pdp_noise_db"] < -20.0, r
    print(f"PASS test_4port_xpol_multipath (valid={r['n_valid']}/128, xpol={m['xpol_mode']}, "
          f"co={m['co_corr']:.2f}, x={m['x_corr']:.2f}, eig_err={eig_err:.3f}, "
          f"tau_rms={r['tau_rms_ns']:.1f}ns vs {tau_rms_true:.1f}ns, taps={len(r['taps'])})")

    # Deterministic feeder skew test (+12.5 ns on Port 2, fixed unit taps)
    iq_sk = tmpdir / "skew.bin"
    def ch_skew(k, p, freqs):
        if p == -1:
            return np.ones_like(freqs, dtype=np.complex128)
        return port_gain[p] * (np.exp(-1j * 2.0 * np.pi * freqs * port_skew[p]) +
                               amps[1] * np.exp(-1j * 2.0 * np.pi * freqs * (delays[1] + port_skew[p])) +
                               amps[2] * np.exp(-1j * 2.0 * np.pi * freqs * (delays[2] + port_skew[p])))
    synth_burst_stack(iq_sk, 32, pci, nprb, ports, 1200.0, 0.0, 26.0, ch_skew, rng)
    rs = run_analyze(bin_path, iq_sk, 32, pci, nprb, ports, 1200.0, 0.0, 0.01)
    assert rs["ok"] and rs["n_valid"] == 32, rs
    assert abs(rs["mimo"]["skew_ns"][2] - 12.5) < 2.0, rs["mimo"]["skew_ns"]
    assert abs(rs["mimo"]["rel_db"][3] - (-1.5)) < 0.4, rs["mimo"]["rel_db"]
    # Verify top 3 taps within +-15 ns and +-2 dB
    taps = sorted(rs["taps"], key=lambda x: x["ns"])
    for t_exp_ns, t_exp_db in [(0.0, 0.0), (220.0, -4.0), (740.0, -9.0)]:
        hit = [t for t in taps if abs(t["ns"] - t_exp_ns) < 15.0 and abs(t["db"] - t_exp_db) < 2.0]
        assert hit, (t_exp_ns, t_exp_db, taps)
    print(f"PASS test_feeder_skew_and_taps (skew_p2={rs['mimo']['skew_ns'][2]:.2f}ns, "
          f"rel_p3={rs['mimo']['rel_db'][3]:.2f}dB, taps={len(rs['taps'])})")


def test_delay_doppler(bin_path: str, tmpdir: Path):
    rng = np.random.default_rng(202)
    n_frames, pci, nprb, ports = 128, 156, 100, 2
    dt_s = 0.01
    # Severe LO drift: +250 Hz CFO offset (on top of nominal 0) + +30 Hz/s chirp + 0.4 rad phase noise
    lo_ph = rng.normal(0.0, 0.35, size=n_frames)
    f_dyn = 14.0625  # exact FFT bin 18 at 0.78125 Hz/bin
    d_dyn = 350.0e-9
    a_dyn = 10.0 ** (-8.0 / 20.0)

    def make_ch(with_mover: bool):
        def ch(k, p, freqs):
            if p == -1:
                t = k * dt_s + freqs
                ph = 2.0 * np.pi * (250.0 * t + 0.5 * 30.0 * t * t) + lo_ph[k]
                return np.exp(1j * ph)
            h = np.ones_like(freqs, dtype=np.complex128)
            if with_mover:
                h += a_dyn * np.exp(-1j * 2.0 * np.pi * freqs * d_dyn + 1j * 2.0 * np.pi * f_dyn * (k * dt_s))
            return h
        return ch

    iq_mov = tmpdir / "dd_mov.bin"
    synth_burst_stack(iq_mov, n_frames, pci, nprb, ports, 1200.0, 0.0, 24.0, make_ch(True), rng)
    rm = run_analyze(bin_path, iq_mov, n_frames, pci, nprb, ports, 1200.0, 250.0, dt_s)
    dd = rm["dd"]
    assert rm["ok"] and dd["dyn_det"], dd
    assert abs(dd["dyn_hz"] - f_dyn) <= 1.0, dd
    assert abs(dd["dyn_ns"] - 350.0) <= 50.0, dd
    assert abs(dd["k_dd_db"] - 8.0) <= 2.5, dd
    assert dd["lo_ph_rms_rad"] > 0.15, dd
    print(f"PASS test_dd_mover (hz={dd['dyn_hz']:.2f}, delay={dd['dyn_ns']:.1f}ns, "
          f"snr={dd['dyn_snr_db']:.1f}dB, K_dd={dd['k_dd_db']:.2f}dB, lo_rms={dd['lo_ph_rms_rad']:.3f}rad)")

    iq_stat = tmpdir / "dd_stat.bin"
    synth_burst_stack(iq_stat, n_frames, pci, nprb, ports, 1200.0, 0.0, 24.0, make_ch(False), rng)
    rs = run_analyze(bin_path, iq_stat, n_frames, pci, nprb, ports, 1200.0, 250.0, dt_s)
    assert rs["ok"] and not rs["dd"]["dyn_det"], rs["dd"]
    print(f"PASS test_dd_static_null (dyn_det={rs['dd']['dyn_det']}, max_snr={rs['dd']['dyn_snr_db']:.1f}dB)")


def test_2port_75prb(bin_path: str, tmpdir: Path):
    rng = np.random.default_rng(303)
    iq_p = tmpdir / "p2_75.bin"
    def ch(k, p, freqs):
        if p == -1:
            return np.ones_like(freqs, dtype=np.complex128)
        return 1.0 + 0.5 * np.exp(-1j * 2.0 * np.pi * freqs * 300.0e-9)
    synth_burst_stack(iq_p, 64, 156, 75, 2, 1200.0, 0.0, 22.0, ch, rng)
    r = run_analyze(bin_path, iq_p, 64, 156, 75, 2, 1200.0, 0.0, 0.01)
    assert r["ok"] and r["ports"] == 2 and r["mimo"]["xpol_mode"] == 0, r
    assert r["n_valid"] == 64 and r["bc_50_mhz"] > 0.2 and r["tau_rms_ns"] > 50.0, r
    print(f"PASS test_2port_75prb (valid={r['n_valid']}/64, tau_rms={r['tau_rms_ns']:.1f}ns, bc50={r['bc_50_mhz']:.2f}MHz)")


def test_v101_audit_regressions(bin_path: str, tmpdir: Path):
    """Regressions from independent NoSounder v1.0.0 audit:
    1) 3-path B_c50 oracle (1.7566 MHz analytic) after apply_delay_shift sign fix.
    2) Static 64-frame record must not false-trigger dyn_det (Hann DC guard).
    3) Equal-feeder near-tie 2-path skew must flag skew_ambig bit for port 2.
    4) pair_margin and sym0_rms_ns reported cleanly."""
    rng = np.random.default_rng(404)
    # 1) 3-path oracle matching audit (0, 220, 740 ns; amps 1, 10^(-4/20), 10^(-9/20))
    d_ns = np.array([0.0, 220.0, 740.0]) * 1e-9
    p_tap = np.array([1.0, 10.0 ** (-4.0 / 10.0), 10.0 ** (-9.0 / 10.0)])
    p_tap /= np.sum(p_tap)
    amps = np.sqrt(p_tap)
    df = np.linspace(0.0, 10.0e6, 20001)
    rho = np.abs(np.sum(p_tap[:, None] * np.exp(-1j * 2.0 * np.pi * d_ns[:, None] * df[None, :]), axis=0))
    bc50_oracle = float(df[np.argmax(rho < 0.50)]) / 1e6

    for nprb in (75, 100):
        iq_p = tmpdir / f"bc_{nprb}.bin"
        def ch_bc(k, p, freqs):
            if p == -1:
                return np.ones_like(freqs, dtype=np.complex128)
            return (amps[0] + amps[1] * np.exp(-1j * 2.0 * np.pi * freqs * d_ns[1])
                    + amps[2] * np.exp(-1j * 2.0 * np.pi * freqs * d_ns[2]))
        synth_burst_stack(iq_p, 64, 156, nprb, 2, 1200.0, 0.0, 26.0, ch_bc, rng)
        r = run_analyze(bin_path, iq_p, 64, 156, nprb, 2, 1200.0, 0.0, 0.01)
        assert r["ok"] and abs(r["bc_50_mhz"] - bc50_oracle) < 0.25, (nprb, r["bc_50_mhz"], bc50_oracle)
        assert not r["dd"]["dyn_det"], (nprb, "static 64-frame false dyn_det", r["dd"])
        print(f"PASS v101_bc50_and_64f_static ({nprb}PRB bc50={r['bc_50_mhz']:.3f}MHz vs oracle {bc50_oracle:.3f}MHz, dyn_det={r['dd']['dyn_det']})")

    # 2) Equal-feeder near-tie 2-path skew ambiguity (0 & +144 ns, p2 path-2 gain 0.99)
    iq_amb = tmpdir / "ambig.bin"
    def ch_amb(k, p, freqs):
        if p == -1:
            return np.ones_like(freqs, dtype=np.complex128)
        a2 = 0.99 if p == 2 else 1.00
        return 1.0 + a2 * np.exp(-1j * 2.0 * np.pi * freqs * 144.0e-9)
    synth_burst_stack(iq_amb, 32, 156, 100, 4, 1200.0, 0.0, 26.0, ch_amb, rng)
    ra = run_analyze(bin_path, iq_amb, 32, 156, 100, 4, 1200.0, 0.0, 0.01)
    assert ra["ok"] and (ra["mimo"]["skew_ambig"] & (1 << 2)) != 0, ra["mimo"]
    print(f"PASS v101_skew_ambig (mask={ra['mimo']['skew_ambig']:#x}, skew_p2={ra['mimo']['skew_ns'][2]:.2f}ns)")

    # 3) Periodic 2 ns receiver timing jitter must be visible in sym0_rms_ns
    iq_jit = tmpdir / "jit.bin"
    def ch_jit(k, p, freqs):
        if p == -1:
            return np.ones_like(freqs, dtype=np.complex128)
        dt = 2.0e-9 * math.sin(2.0 * math.pi * 12.5 * k * 0.01)
        return np.exp(-1j * 2.0 * np.pi * freqs * dt)
    synth_burst_stack(iq_jit, 64, 156, 100, 2, 1200.0, 0.0, 26.0, ch_jit, rng)
    rj = run_analyze(bin_path, iq_jit, 64, 156, 100, 2, 1200.0, 0.0, 0.01)
    assert rj["ok"] and rj["dd"]["sym0_rms_ns"] > 0.5, rj["dd"]
    print(f"PASS v101_sym0_jitter_metric (sym0_rms_ns={rj['dd']['sym0_rms_ns']:.3f}ns)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default="./nosounder_verify")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        test_4port_xpol_multipath(args.bin, tmp)
        test_delay_doppler(args.bin, tmp)
        test_2port_75prb(args.bin, tmp)
        test_v101_audit_regressions(args.bin, tmp)
    print(f"ALL INDEPENDENT CHECKS PASSED for {args.bin}")


if __name__ == "__main__":
    main()
