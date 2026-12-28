/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.0.0: Receive-only 100 Hz Coherent Wideband 4-Port MIMO Channel
 * Sounder, Cross-Polarized Macro Antenna Array Reverse-Engineer & 2D Bello
 * WSSUS Delay-Doppler Scattering Analyzer for bare ESP32-S3.
 * Zero heap in src/, 0 B static .data/.bss, zero PII. */
#ifndef NOSOUNDER_H
#define NOSOUNDER_H

#include "novsa.h"

#ifdef __cplusplus
extern "C" {
#endif

#define NOSOUNDER_RX_ONLY   1
#define NOSOUNDER_VERSION   "1.0.1"
#define NOSOUNDER_N_FRAMES  128
#define NOSOUNDER_BURST_LEN 7680
#define NOSOUNDER_CIR_NFFT  2048
#define NOSOUNDER_DD_NFFT   256
#define NOSOUNDER_DD_BINS   64
#define NOSOUNDER_MAX_TAPS  4
#define NOSOUNDER_MAX_PORTS 4
#define NOSOUNDER_MAX_CRS   (2 * NOVSA_MAX_PRB)
#define NOSOUNDER_MAX_BANDS 4

typedef struct {
	float excess_ns;
	float excess_m;
	float rel_db;
} nosounder_tap_t;

typedef struct {
	int     ports;
	float   port_rel_db[NOSOUNDER_MAX_PORTS];
	float   port_skew_ns[NOSOUNDER_MAX_PORTS];
	float   corr_mag[6]; /* (0,1),(0,2),(0,3),(1,2),(1,3),(2,3) */
	float   eig_frac[NOSOUNDER_MAX_PORTS];
	float   cond_db;
	float   eff_rank;
	float   cap_siso_bps_hz;
	float   cap_mrt_bps_hz;
	float   mrt_gain_bps_hz;
	float   array_gain_db;
	uint8_t xpol_pair_mode; /* 0=N/A, 1=(0,1)+(2,3), 2=(0,2)+(1,3), 3=(0,3)+(1,2) */
	uint8_t skew_ambig_mask;/* bit p=1 if port p PDP has a secondary peak within 1.5 dB */
	float   pair_margin;    /* winning minus runner-up pairing correlation */
	float   co_pol_corr;
	float   x_pol_corr;
} nosounder_mimo_t;

typedef struct {
	float k_dd_db;
	float k_env_db;
	float doppler_rms_hz;
	float tc_50_s;
	float rho_t_1s;
	float top_dyn_hz;
	float top_dyn_delay_ns;
	float top_dyn_snr_db;
	bool  dyn_detected;
	float lo_phase_rms_rad;
	float sym0_rms_ns;
} nosounder_dd_t;

typedef struct {
	bool             ok;
	uint32_t         carrier_khz;
	int              pci;
	int              nprb;
	int              ports;
	bool             tdd;
	int              gain;
	int32_t          corr_ppb;
	int              n_frames;
	int              n_valid;
	float            valid_pct;
	float            mean_sinr_db;
	float            capture_ms;
	float            pdp_noise_db;
	float            tau_mean_ns;
	float            tau_rms_ns;
	float            tau_max20_ns;
	int              n_taps;
	nosounder_tap_t  taps[NOSOUNDER_MAX_TAPS];
	float            bc_50_mhz;
	float            bc_90_mhz;
	nosounder_mimo_t mimo;
	nosounder_dd_t   dd;
} nosounder_band_res_t;

typedef struct {
	bool       ready;
	novsa_ws_t lte_ws;
	int16_t    iq_tmp[NOSOUNDER_BURST_LEN * 2];
	float      h_re[NOSOUNDER_MAX_PORTS][NOSOUNDER_N_FRAMES][NOSOUNDER_MAX_CRS];
	float      h_im[NOSOUNDER_MAX_PORTS][NOSOUNDER_N_FRAMES][NOSOUNDER_MAX_CRS];
	uint8_t    frame_ok[NOSOUNDER_N_FRAMES];
	float      frame_sinr_db[NOSOUNDER_N_FRAMES];
	double     frame_sym0[NOSOUNDER_N_FRAMES];
	double     sym0_ref;
	bool       has_sym0_ref;
	float      pdp_port[NOSOUNDER_MAX_PORTS][NOSOUNDER_CIR_NFFT];
	float      cir_self_re[NOSOUNDER_DD_BINS][NOSOUNDER_N_FRAMES];
	float      cir_self_im[NOSOUNDER_DD_BINS][NOSOUNDER_N_FRAMES];
	float      raw_c0_re[NOSOUNDER_N_FRAMES];
	float      raw_c0_im[NOSOUNDER_N_FRAMES];
} nosounder_ws_t;

void nosounder_ws_init(nosounder_ws_t *ws);
void nosounder_band_reset(nosounder_ws_t *ws);
int  nosounder_prelock_40m(nosounder_ws_t *ws, const int16_t *iq40, int n_samp,
			   const novsa_cell_t *cell, double lead_40m,
			   double *sym0_out, float *cfo_out, float *sinr_out);
int  nosounder_ingest_burst(nosounder_ws_t *ws, int frame_idx,
			    const int16_t *iq40, int n_samp,
			    const novsa_cell_t *cell, double lead_40m,
			    float cfo_hz, bool wide_search);
int  nosounder_analyze_band(nosounder_ws_t *ws, const novsa_cell_t *cell,
			    uint32_t carrier_khz, int n_frames,
			    double frame_dt_s, nosounder_band_res_t *out);
int  nosounder_format_band_json(const nosounder_band_res_t *r,
				char *buf, int max_len);

#ifdef __cplusplus
}
#endif

#endif /* NOSOUNDER_H */
