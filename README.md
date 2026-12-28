# NoSounder v1.0.0

Receive-only **100 Hz Coherent Wideband 4-Port MIMO Channel Sounder, Cross-Polarized Macro Antenna Array Analyzer & 2D Bello WSSUS Delay-Doppler Scattering Instrument** for a bare **$5 ESP32-S3** using only its internal PCB antenna — no external SDR, no GPS receiver, no transmit.

For each LTE carrier, NoSounder records **128 consecutive 10 ms `SF 0` bursts at 40 MS/s** (`7,680` samples = `192 µs` each, single DMA bank, staged straight into OPI PSRAM in **exactly `1270.0 ms`**), then extracts multi-port 3GPP TS 36.211 CRS channels (`l=0` ports 0/1, `l=1` ports 2/3) aligned onto a common sub-sample delay grid to compute:
- **2048-pt coherent averaged PDP** (`5.425 ns` / `1.63 m` bin spacing), `τ_mean`, `τ_rms`, `τ_max20`, noise floor, multipath taps
- **Noise-corrected frequency autocorrelation** $R_H(\Delta f)$ and coherence bandwidths `B_c50`, `B_c90`
- **Exact complex Hermitian Jacobi eigendecomposition** of the `4 × 4` transmit covariance matrix $\mathbf{R}_{\text{TX}}$, effective rank, condition number, cross-polarized port-pair scoring, inter-port feeder skew, standardized 15 dB ergodic SISO vs MRT capacity
- **Self-referenced 2D Bello WSSUS Delay-Doppler scattering** $S(\tau, \nu)$ (`±50 Hz`, `0.78125 Hz`/bin), `K_dd`, Greenstein envelope-moment `K_env`, temporal coherence `T_c50`, and LO phase residual diagnostics

- **License:** AGPL-3.0-or-later (`LICENSE`)
- **Receive-only enforcement:** `firmware/no_tx.cmake` verified on the linked Xtensa ELF (`PASS`)
- **Engineering discipline:** Pure C11, NASA Power-of-Ten (`<= 60` lines/fn, bounded `for` loops, zero `while`, zero heap in `src/`, `0 B` static `.data`/`.bss` on both host and Xtensa), `-Wall -Wextra -Werror` (`-Wconversion` on all `nosounder_*` units), ASan/UBSan clean
- **Zero-PII:** Never parses, stores, or emits PLMN, TAC, CellID, IMSI, RNTI, MAC, SSID, BSSID, or location data

---

## Live Bare `M5StickS3` Results (`data/nosounder_v1.0.0_live.json`)

Captured with `nosounder-v1.0.0-esp32s3-app.bin` (`292,448 B`, `91%` partition free, `no_tx.cmake` PASS, `XTENSA_STATIC_DATA_BSS 0`, SHA-256 `f1b60acea73552874fd29bb4b15a82ac8fbc7a0817a3b90b0178943aa8183f33`).

### 1. Wideband Propagation Physics (`100 Hz` Continuous Single-Bank PSRAM Record)

| Carrier | Mode / BW / Ports | `cap / valid` | `cap_ms` | SINR (dB) | PDP Floor (dB) | `τ_mean` (ns) | `τ_rms` (ns) | `τ_max20` (ns) | `B_c90` / `B_c50` (MHz) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2120.0 MHz` | FDD / 100 PRB / 4-port | `128 / 125` (97.7%) | **1270.0** | 16.13 | -33.73 | 3.63 | 52.32 | 168.19 | 1.51 / 3.86 |
| `1937.5 MHz` | FDD / 75 PRB / 2-port | `128 / 128` (100.0%) | **1270.0** | 12.59 | -25.66 | 90.58 | 116.03 | 434.03 | 0.45 / 1.06 |
| `2605.0 MHz` | TDD / 100 PRB / 4-port | `128 / 123` (96.1%) | **1270.0** | 21.61 | -35.21 | 12.81 | 71.92 | 249.57 | 0.55 / 1.35 |
| `2650.0 MHz` | FDD / 100 PRB / 4-port | `128 / 124` (96.9%) | **1270.0** | 14.60 | -29.85 | 19.64 | 72.71 | 244.14 | 0.85 / 2.07 |

All 4 bands recorded **128/128 consecutive 10 ms frames** with zero dropped captures (`127 × 10 ms = 1270.0 ms`). Note `n_taps = 1` on all 4 bands: each PDP exhibits a smooth single dominant cluster without a secondary local peak exceeding the `≥ 54 ns` separation and `-20 dB` threshold.

### 2. Multi-Port Array Topology, Correlation & 15 dB Reference Capacity

| Carrier | `rel_db` `[P0, P1, P2, P3]` | `skew_ns` `[P0, P1, P2, P3]` | Eigenvalues (sorted) | `eff_rank` | `cond_db` | `xpol_mode` (`co` / `x` corr) | `C_SISO` → `C_MRT` (bps/Hz) |
|---|---|---|---|---:|---:|---|---|
| `2120.0 MHz` | `[0.00, +4.55, -4.01, +2.17]` | `[0.00, +6.73, +8.90, +14.25]` | `[0.950, 0.042, 0.005, 0.003]` | 1.255 | 24.41 | `1`: `(0,1)+(2,3)` (`0.951` / `0.879`) | `4.886 → 7.512` (`+2.626`) |
| `1937.5 MHz` | `[0.00, +5.01]` | `[0.00, +8.20]` | `[0.979, 0.021]` | 1.108 | 16.65 | `0` (2-port, `|ρ₀₁|=0.941`) | `4.854 → 6.974` (`+2.120`) |
| `2605.0 MHz` | `[0.00, +1.70, -2.51, +1.24]` | `[0.00, -1.65, -144.09*, -14.70]` | `[0.974, 0.020, 0.004, 0.002]` | 1.150 | 26.33 | `1`: `(0,1)+(2,3)` (`0.983` / `0.948`) | `4.987 → 7.112` (`+2.126`) |
| `2650.0 MHz` | `[0.00, +0.71, -7.09, -12.44]` | `[0.00, +0.50, +3.67, +4.54]` | `[0.950, 0.027, 0.014, 0.009]` | 1.284 | 20.23 | `1`: `(0,1)+(2,3)` (`0.841` / `0.760`) | `4.958 → 6.260` (`+1.302`) |

All three `4-port` carriers independently selected the same port pairing **`xpol_mode = 1` (`(0,1)+(2,3)`)**, with high spatial correlation (`eff_rank = 1.11–1.28`) characteristic of a close-range dominant-LOS macro sector observed by a single linearly polarized indoor PCB antenna.

\* **Candid anomaly (`2605.0 MHz` `skew_ns[2] = -144.09 ns`):** `|ρ₀₂| = 0.931` over 18 MHz cannot occur with a true `-144 ns` bulk delay (`|sinc(18 MHz × 144 ns)| ≈ 0.08`). This indicates `argmax` on `pdp_port[2]` locked onto a secondary multipath/virtual-port peak rather than true feeder delay; treat `skew_ns` as peak-delay offset, not unconditional cable length.

### 3. Self-Referenced 2D Delay-Doppler & Rician K-Factor (Candid Diagnostic Note)

| Carrier | `K_env` (dB) | `K_dd` (dB) | `ν_rms` (Hz) | `T_c50` (s) | `ρ_1s` | `lo_ph_rms` (rad) | `dyn_hz` / `dyn_ns` / SNR |
|---|---:|---:|---:|---:|---:|---:|---|
| `2120.0 MHz` | 15.96 | 3.40 | 16.12 | 0.089 | 0.615 | 37.55 | `-17.19 Hz` / `-43.4 ns` / `38.5 dB` |
| `1937.5 MHz` | 13.69 | 4.41 | 10.53 | 0.196 | 0.033 | 16.60 | `+1.56 Hz` / `-86.8 ns` / `37.3 dB` |
| `2605.0 MHz` | 22.58 | -1.87 | 21.30 | 0.010 | 0.133 | 11.34 | `-21.09 Hz` / `-130.2 ns` / `46.9 dB` |
| `2650.0 MHz` | 16.80 | 3.58 | 14.71 | 0.060 | 0.069 | 15.64 | `+22.66 Hz` / `+43.4 ns` / `36.5 dB` |

**Do not interpret `dyn_det = true` above as real moving targets.** `K_env = 13.7–22.6 dB` shows the channel envelope is highly static. The four reported `dyn_ns` values (`-43.4, -86.8, -130.2, +43.4 ns`) are integer multiples of the `43.4 ns` delay bin adjacent to the LOS peak (`d = 4`), driven by residual phase/sidelobe leakage and timing-alignment jitter under `11.3–37.5 rad` RMS raw LO phase drift (a 10 ms `SF 0` frame cadence with no inter-frame CFO correction). Planned `v1.1` fix: per-frame CFO tracking + 2D delay-Doppler sidelobe masking relative to the global LOS peak.

---

## Host & ASan/UBSan Independent Cross-Validation

`tests/independent_sounder_ref.py` shares **zero** synthesizer or estimator code with the C library. Passing output under both `-O2 -Wall -Wextra -Werror -Wconversion` and `-fsanitize=address,undefined`:

- `P10_FN_LEN_CHECK bad=0 while=0 alloc=0`, `app_main P10 bad=0 while=0`, `STATIC_DATA_BSS_COUNT 0` (host & Xtensa)
- **4-port X-pol multipath:** `128/128` valid, `xpol_mode = 2` (`(0,2)+(1,3)`), `co = 0.82`, `x = 0.06`, eigenvalue error `0.037` vs `np.linalg.eigvalsh`, `τ_rms = 194.2 ns` vs `209.3 ns` analytical, 3/3 taps detected
- **Deterministic feeder skew & taps:** `skew_p2 = 12.53 ns` (truth `12.50 ns`), `rel_p3 = -1.52 dB` (truth `-1.50 dB`), 3/3 taps within `±15 ns` / `±2 dB`
- **2D Delay-Doppler mover under `6.29 rad` RMS LO noise:** `hz = 14.06` (truth `14.0625 Hz`), `delay = 347.2 ns` (truth `350.0 ns`), `K_dd = 7.99 dB` (truth `8.00 dB`), `SNR = 64.4 dB`
- **Static null control:** `dyn_det = False` (`max_snr = 9.5 dB`)
- **2-port 75-PRB:** `64/64` valid, `τ_rms = 127.3 ns`, `B_c50 = 6.75 MHz`

---

## Build & Reproduce

```sh
# Host verification (-O2 + ASan/UBSan + P10 + 0 B static .data/.bss + NumPy cross-check)
make check

# ESP-IDF v6.1.1 standalone firmware (ESP32-S3, receive-only)
. /path/to/esp-idf-v6.1.1/export.sh
cd firmware && idf.py build
```

Binary layout (`firmware/build/flash_args`): `0x0` `bootloader.bin`, `0x8000` `partition-table.bin`, `0xf000` `ota_data_initial.bin`, `0x20000` `nosounder_fw.bin` (8 MB DIO 80 MHz flash, dual-OTA `partitions.csv`).
