# NoSounder v1.0.1

Receive-only **100 Hz Coherent Wideband 4-Port MIMO Channel Sounder, Correlation-Pairing Array Analyzer & 2D Bello WSSUS Delay-Doppler Scattering Instrument** for a bare **$5 ESP32-S3** using only its internal PCB antenna — no external SDR, no GPS receiver, no transmit.

For each LTE carrier, NoSounder records **128 consecutive 10 ms `SF 0` bursts at 40 MS/s** (`7,680` samples = `192 µs` each, single DMA bank, staged straight into OPI PSRAM in **exactly `1270.0 ms`**), then extracts multi-port 3GPP TS 36.211 CRS channels (`l=0` ports 0/1, `l=1` ports 2/3) aligned onto a common sub-sample delay grid to compute:
- **2048-pt coherent averaged PDP** (`5.425 ns` / `1.63 m` bin spacing), `τ_mean`, `τ_rms`, `τ_max20`, noise floor, multipath taps
- **Noise-corrected frequency autocorrelation** $R_H(\Delta f)$ and coherence bandwidths `B_c50`, `B_c90`
- **Exact complex Hermitian Jacobi eigendecomposition** of the `4 × 4` transmit covariance matrix $\mathbf{R}_{\text{TX}}$, effective rank, condition number, correlation-based port-pair scoring (`pair_margin`), inter-port peak-delay skew with near-tie ambiguity mask (`skew_ambig`), standardized 15 dB ergodic SISO vs MRT capacity
- **Self-referenced 2D Bello WSSUS Delay-Doppler scattering** $S(\tau, \nu)$ (`±50 Hz`, `0.78125 Hz`/bin), `K_dd`, Greenstein envelope-moment `K_env`, support-checked temporal coherence `T_c50`, LO phase residual, and `sym0_rms_ns` timing-jitter diagnostics

- **License:** AGPL-3.0-or-later (`LICENSE`)
- **Receive-only enforcement:** `firmware/no_tx.cmake` verified on the linked Xtensa ELF (`PASS`)
- **Engineering discipline:** Pure C11, NASA Power-of-Ten (`<= 60` lines/fn, bounded `for` loops, zero `while`, zero heap in `src/`, `0 B` static `.data`/`.bss` on both host and Xtensa), `-Wall -Wextra -Werror` (`-Wconversion` on all `nosounder_*` units), ASan/UBSan clean
- **Zero-PII:** Never parses, stores, or emits PLMN, TAC, CellID, IMSI, RNTI, MAC, SSID, BSSID, or location data

---

## Changes in v1.0.1 (Audit Remediation)

Following the independent `v1.0.0` audit:
1. **Timing-alignment phase sign fix (`src/nosounder_phy.c`):** Corrected `apply_delay_shift()` to `-2π f Δt`. On the 3-path analytical fixture (`B_c50 = 1.756 MHz`), `75 PRB` / `100 PRB` recovery jumped from `~1.20–1.22 MHz` to `1.840 / 1.690 MHz`.
2. **Feeder peak ambiguity mask (`skew_ambig`) & pairing margin (`pair_margin`):** Added `pdp_has_near_tie()` to flag ports whose secondary PDP peak rivals the global peak (`skew_ambig` bitmask) and `pair_margin` to report separation between the top two correlation-pairing hypotheses (correlation pairing does not by itself prove physical antenna polarization).
3. **Residual `sym0` timing jitter diagnostic (`sym0_rms_ns`):** Measures RMS raw `sym0` peak-position jitter across valid frames so downstream consumers can tell when near-LOS Delay-Doppler peaks are dominated by timing jitter rather than moving scatterers.
4. **Support-checked temporal coherence (`compute_temporal_corr`):** Tracks valid frame-pair counts per lag, emits `null` when unsupported, and interpolates only across supported lags (fixes alternating-gap `5 ms` artifact).
5. **`N`-scaled Hann DC guard (`score_dd_map`):** Scales the Delay-Doppler main-lobe exclusion by FFT length `N` (fixes the `64`-frame static-channel false dynamic peak).
6. **Bounds-checked strict RFC-8259 JSON formatter:** Checks remaining buffer length on every append, returns `-1` on truncation, and serializes nonfinite floats as JSON `null`.

---

## Live Bare `M5StickS3` Results (`data/nosounder_v1.0.1_live.json`)

Captured standalone on an unmodified `ESP32-S3-PICO-1` (`M5StickS3`, PCB antenna, ESP-IDF `v6.1.1`) running `nosounder-v1.0.1-esp32s3-app.bin` (`293,600 B`, `no_tx.cmake` PASS, `XTENSA_STATIC_DATA_BSS 0`, SHA-256 `cf78aea86d6a786aa61be511334b11962cba873591e701b7cb9732741171822b`). Prior `v1.0.0` data remains preserved in [`data/nosounder_v1.0.0_live.json`](data/nosounder_v1.0.0_live.json).

`2120.0 MHz` locked (`pci=156`, `nprb=100`, `ports=4`, `tdd=0`) and then failed prelock (`PRELOCK_FAIL f=2120000`, recorded candidly in `prelock_fail_f_khz`); the remaining 3 bands completed `128`-frame `100 Hz` captures cleanly.

### 1. Wideband Propagation Physics (`100 Hz` Continuous Single-Bank PSRAM Record)

| Carrier | Mode / BW / Ports | `cap / valid` | `cap_ms` | SINR (dB) | PDP Floor (dB) | `τ_mean` (ns) | `τ_rms` (ns) | `τ_max20` (ns) | `B_c90` / `B_c50` (MHz) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1937.5 MHz` | FDD / 75 PRB / 2-port | `128 / 128` (100.0%) | **1270.0** | 15.04 | -32.69 | 7.27 | 58.57 | 189.89 | 1.455 / **3.609** |
| `2605.0 MHz` | TDD / 100 PRB / 4-port | `128 / 124` (96.88%) | **1270.0** | 20.02 | -34.60 | 29.29 | 79.53 | 276.69 | 0.708 / **1.818** |
| `2650.0 MHz` | FDD / 100 PRB / 4-port | `128 / 94` (73.44%) | **1270.0** | 10.76 | -20.16 | 202.49 | 187.58 | 710.72 | 0.332 / **0.891** |

Note: `2650.0 MHz` resolved `4` multipath taps (`0.00, 157.03, 259.01, 373.95 ns` at `0.00, -0.94, -1.41, -1.09 dB`).

### 2. Multi-Port Array Topology, Ambiguity Masks & 15 dB Reference Capacity

| Carrier | `rel_db` `[P0..P3]` | `skew_ns` `[P0..P3]` | `skew_ambig` | Eigenvalues (sorted) | `eff_rank` | `xpol_mode` / `pair_margin` (`co` / `x`) | `C_SISO` → `C_MRT` (bps/Hz) |
|---|---|---|---:|---|---:|---|---|
| `1937.5 MHz` | `[0.00, -2.96]` | `[0.00, -3.59]` | `0` | `[0.9818, 0.0182]` | 1.095 | `0` / `0.000` (2-port, `|ρ₀₁|=0.959`) | `4.976 → 5.573` (`+0.597`) |
| `2605.0 MHz` | `[0.00, +1.16, -1.67, +1.87]` | `[0.00, -2.02, -2.90, -2.41]` | `0` | `[0.9818, 0.0088, 0.0061, 0.0033]` | 1.116 | `2` / **`0.000`** (`0.976` / `0.974`) | `4.992 → 7.164` (`+2.172`) |
| `2650.0 MHz` | `[0.00, -0.27, +0.17, +0.52]` | `[0.00, -0.95, +118.51, +174.46]` | **`13` (`0b1101`)** | `[0.7518, 0.1987, 0.0306, 0.0189]` | 2.049 | `1` / **`0.334`** (`0.890` / `0.555`) | `4.232 → 6.766` (`+2.534`) |

The new `v1.0.1` diagnostics catch both failure modes directly on live air:
- On `2605.0 MHz`, `pair_margin = 0.000` (`co = 0.976` vs `x = 0.974`) flags that the correlation-pairing label (`xpol_mode = 2`) is a near-tie under dominant LOS, not conclusive polarization separation.
- On `2650.0 MHz`, `skew_ambig = 13` (`0b1101`) correctly marks ports `0, 2, 3` as near-tie multipath peaks explaining the `+118.51 / +174.46 ns` offsets, while `pair_margin = 0.334` shows genuine spatial separation (`eff_rank = 2.049`).

### 3. Self-Referenced 2D Delay-Doppler & Residual Timing Jitter (Candid Diagnostic)

| Carrier | `K_env` (dB) | `K_dd` (dB) | `ν_rms` (Hz) | `T_c50` (s) | `ρ_1s` | `lo_ph_rms` (rad) | **`sym0_rms_ns` (ns)** | `dyn_hz` / `dyn_ns` / SNR |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `1937.5 MHz` | 16.81 | 6.32 | 12.934 | 1.000 | 0.674 | 11.851 | **41.768** | `-10.156 Hz` / `-86.81 ns` / `35.70 dB` |
| `2605.0 MHz` | 20.44 | 1.07 | 18.562 | 0.009 | 0.027 | 13.413 | **42.058** | `-7.812 Hz` / `+43.40 ns` / `44.56 dB` |
| `2650.0 MHz` | 11.24 | -4.22 | 18.707 | 0.007 | 0.032 | 4.342 | **41.598** | `+1.562 Hz` / `+130.21 ns` / `33.71 dB` |

**Do not interpret `dyn_det = true` above as real moving targets.** `sym0_rms_ns = 41.6–42.1 ns` across all three live bands (~1 delay bin at `43.4 ns`), roughly `40×` above the `1.0 ns` timing-jitter threshold measured in host fault injection. Treat Delay-Doppler dynamic detections as unvalidated until sub-sample timing tracking is added. Raw per-frame IQ is not stored in the JSON summary, so independent replay of live Doppler or individual frame cadence requires a raw capture build.

---

## Host & ASan/UBSan Independent Cross-Validation

`tests/independent_sounder_ref.py` shares **zero** synthesizer or estimator code with the C library. Passing output under both `-O2 -Wall -Wextra -Werror -Wconversion` and `-fsanitize=address,undefined`:

- `P10_FN_LEN_CHECK bad=0 while=0 alloc=0`, `STATIC_DATA_BSS_COUNT 0` (host & Xtensa)
- **4-port X-pol multipath:** `128/128` valid, `xpol=2`, `co=0.82`, `x=0.06`, eigenvalue error `0.039` vs `np.linalg.eigvalsh`, `tau_rms=208.6 ns` vs `209.3 ns` analytical, `3` taps detected
- **Deterministic feeder skew & taps:** `skew_p2=12.53 ns`, `rel_p3=-1.52 dB`, `3` taps
- **2D Delay-Doppler mover (`6.287 rad` RMS LO noise):** `hz=14.06`, `delay=347.2 ns`, `snr=64.4 dB`, `K_dd=7.99 dB`
- **Static null control:** `dyn_det=False`, `max_snr=9.5 dB`
- **2-port 75-PRB:** `64/64` valid, `tau_rms=127.3 ns`, `bc50=6.75 MHz`
- **`v1.0.1` coherence bandwidth & 64-frame static control:** `75PRB bc50=1.840 MHz` / `100PRB bc50=1.690 MHz` vs oracle `1.756 MHz`; `64`-frame static `dyn_det=False`
- **`v1.0.1` `skew_ambig`:** `mask=0xf`, `skew_p2=0.00 ns`
- **`v1.0.1` `sym0_rms_ns`:** `1.411 ns`
- **Additional host ASan unit checks (not included in `make check`):** alternating-gap support check (`tc50=1.000 s`, `rho1s=1.000`) and truncated JSON return `-1`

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

Note: An optional `-DSDR_BOARD=sensecap-watcher` `ota_2` V2 trial-slot build target is present in `firmware/main/watcher_trial.*` and is **host/ELF-verified only** (`test_watcher_trial.c` 7/7 + ASan/UBSan + `no_tx.cmake`). It is not yet live-tested on physical SenseCAP Watcher hardware and is excluded from public release binaries.

---

## Receive-Only (Default) vs Opt-In SoftSIM-Gated `RX/TX` Variant (`v1.1.0`)

- **Default build (`-DSDR_ENABLE_TX=OFF`):** 100% receive-only, enforced post-link by `no_tx.cmake` (`0` `esp_sdr_tx_*` / `esp_sdr_dac_*` symbols).
- **Opt-in `RX/TX` build (`-DSDR_ENABLE_TX=ON`):** Links `nosounder_bidir.{h,c}` and `softsim_gate.{h,c}` (`0 B` static `.data/.bss`, zero compiled-in credentials). All TX operations **fail closed with `-EACCES`** until a valid 130-hex Onomondo/NoModem SoftSIM TLV is loaded into volatile RAM at runtime (e.g., via [`sim2softsim`](https://github.com/P1R4N351/sim2softsim) `uart_load.py`).
- **Capability:** Anchors the 100 Hz 4-port MIMO Bello WSSUS Delay-Doppler PDP to physical one-way delay `tau0` (`260.42 ns/TA`) and FDD UL/DL Doppler ratio (`1857.5 / 1937.5 MHz`).
- **Measured indoor bench benchmarks (SenseCAP Watcher, ESP32-S3, 8 MB Octal PSRAM, Band 2 / n25 `PCI 156`, `PLMN 302-720`):**
  - 4G LTE B2 (`1937.5 / 1857.5 MHz`): `rar_ta=23–24` (`1,795.6–1,873.7 m`), `0 -> -3646 -> -2460 ppb` (`49–53 °C`), `cal=-4..+9` (`lr=0`), `rar_us=14.30–14.98 ms`, `enc_us=3.07–3.22 ms`, `4/5` `ph=1, ul=1` (`snr=8.7–13.9 dB`). Honest null: `got_ip=false` (`rar_us` alone exceeds `k=1` `13.0 ms` and `k=0` `5.0 ms` budgets).
  - 5G NR n25 (`1975.450 / 1890.320 MHz`): `3/3` SIB1 (`101 B`, CRC `62c6008e`), `3/3` Octal-PSRAM PRACH TX (`gain=12, 15, 17`, `err=0`). Honest null: `rc=-116` (no NR RAR in `ra_win=10`).

```sh
# Host tests (ASan/UBSan + zero .data/.bss)
make tx_test

# Default receive-only firmware (no_tx.cmake enforced)
idf.py -C firmware -B build-rx -DIDF_TARGET=esp32s3 build

# Opt-in SoftSIM-gated RX/TX firmware
idf.py -C firmware -B build-tx -DIDF_TARGET=esp32s3 -DSDR_ENABLE_TX=ON build
```
