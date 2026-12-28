/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.0.0: 40 MS/s SF 0 pre-lock & multi-port (1/2/4) CRS burst
 * extraction onto a common sub-sample delay grid. Zero heap, 0 B .data/.bss. */
#include "nosounder.h"

#include <math.h>
#include <string.h>

#define NS_TWO_PI  6.28318530717958647692
#define NS_SQRT1_2 0.70710678118654752440f

static double sym_start_30m(int l)
{
	if (l == 1) return 2352.0;
	if (l == 7) return 15520.0;
	return 160.0;
}

static int crs_fft_bin(int k_log, int nprb)
{
	const int half = 6 * nprb;
	return (k_log < half) ? (NOVSA_NFFT - half + k_log) : (1 + k_log - half);
}

static double crs_sc_hz(int k_log, int nprb)
{
	const int half = 6 * nprb;
	const int sc = (k_log < half) ? (k_log - half) : (1 + k_log - half);
	return (double)sc * 15000.0;
}

static void crs_gen_sf0(int l, int port, int pci, int nprb,
			float rr[NOSOUNDER_MAX_CRS], float ri[NOSOUNDER_MAX_CRS],
			int *v_out)
{
	const int ns = l / 7;
	const int ls = l % 7;
	const uint32_t c_init = 1024U * (uint32_t)(7 * (ns + 1) + ls + 1) *
				(uint32_t)(2 * pci + 1) + (uint32_t)(2 * pci + 1);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	const int skip = 2 * (110 - nprb);
	for (int i = 0; i < skip; i++) (void)novsa_gold_bit(&x1, &x2);
	for (int m = 0; m < 2 * nprb; m++) {
		rr[m] = novsa_gold_bit(&x1, &x2) ? -NS_SQRT1_2 : NS_SQRT1_2;
		ri[m] = novsa_gold_bit(&x1, &x2) ? -NS_SQRT1_2 : NS_SQRT1_2;
	}
	int v = 0;
	if (port == 0) v = (ls == 0) ? 0 : 3;
	else if (port == 1) v = (ls == 0) ? 3 : 0;
	else if (port == 2) v = (ns & 1) ? 3 : 0;
	else v = (ns & 1) ? 0 : 3;
	*v_out = (v + (pci % 6)) % 6;
}

static float cp_corr_sym0(const int16_t *iq40, int n_samp, int base)
{
	const int lag = 2667;
	const int p = base + 208;
	if (p - 208 < 0 || p - 1 + lag >= n_samp) return 0.0f;
	float sr = 0.0f, si = 0.0f, ex = 0.0f, ey = 0.0f;
	for (int i = 1; i <= 208; i++) {
		const int a = p - i, b = a + lag;
		const float ar = (float)iq40[2 * a], ai = (float)iq40[2 * a + 1];
		const float br = (float)iq40[2 * b], bi = (float)iq40[2 * b + 1];
		sr += ar * br + ai * bi;
		si += ai * br - ar * bi;
		ex += ar * ar + ai * ai;
		ey += br * br + bi * bi;
	}
	const float den = sqrtf(ex * ey) + 1e-6f;
	return sqrtf(sr * sr + si * si) / den;
}

static double coarse_sym0(const int16_t *iq40, int n_samp, double lead_40m,
			  int span, int step)
{
	double best_pos = lead_40m;
	float best_m = -1.0f;
	const int lo = (int)floor(lead_40m) - span;
	const int hi = (int)ceil(lead_40m) + span;
	for (int p = lo; p <= hi; p += step) {
		if (p < 4 || p + 2900 >= n_samp) continue;
		const float m = cp_corr_sym0(iq40, n_samp, p);
		if (m > best_m) { best_m = m; best_pos = (double)p; }
	}
	const int rlo = (int)llround(best_pos) - step;
	const int rhi = (int)llround(best_pos) + step;
	for (int p = rlo; p <= rhi; p += 4) {
		if (p < 4 || p + 2900 >= n_samp) continue;
		const float m = cp_corr_sym0(iq40, n_samp, p);
		if (m > best_m) { best_m = m; best_pos = (double)p; }
	}
	return best_pos;
}

static void extract_port_from_fft(const float *fft_buf, int l, int port,
				  const novsa_cell_t *cell, float *hr, float *hi)
{
	float rr[NOSOUNDER_MAX_CRS], ri[NOSOUNDER_MAX_CRS];
	int shift = 0;
	crs_gen_sf0(l, port, cell->pci, cell->nprb, rr, ri, &shift);
	const int n_crs = 2 * cell->nprb;
	for (int m = 0; m < n_crs; m++) {
		const int b = crs_fft_bin(6 * m + shift, cell->nprb);
		const float yr = fft_buf[2 * b], yi = fft_buf[2 * b + 1];
		hr[m] = yr * rr[m] + yi * ri[m];
		hi[m] = yi * rr[m] - yr * ri[m];
	}
}

static void resample_fft_sym(novsa_ws_t *lw, const int16_t *iq40, int n_samp,
			     double sym0_40m, int l, float cfo_hz)
{
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	novsa_resample_sym_40m(iq40, n_samp, sym0_40m + sym_start_30m(l) * step,
			       cfo_hz, lw, lw->fft_buf);
	novsa_fft_radix2(lw->fft_buf, NOVSA_NFFT, -1);
}

static float parabolic_signed_peak(const float *e, int n)
{
	int pk = 0;
	float pk_e = -1.0f;
	for (int i = 0; i < n; i++) {
		if (e[i] > pk_e) { pk_e = e[i]; pk = i; }
	}
	const int mask = n - 1;
	const float e0 = e[(pk + mask) & mask];
	const float e2 = e[(pk + 1) & mask];
	const float den = e0 - 2.0f * pk_e + e2;
	float sub = (fabsf(den) > 1e-12f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	if (sub < -0.6f) sub = -0.6f;
	if (sub > 0.6f) sub = 0.6f;
	return ((pk > n / 2) ? (float)(pk - n) : (float)pk) + sub;
}

static float cir_peak_dt_s(novsa_ws_t *lw, const float *hr, const float *hi,
			   int nprb, int nfft, float *pdp_accum)
{
	const int n_crs = 2 * nprb;
	memset(lw->scratch, 0, (size_t)(2 * nfft) * sizeof(float));
	for (int m = 0; m < n_crs; m++) {
		const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < nprb) ? (nfft - nprb + m) : (m - nprb);
		lw->scratch[2 * db] = w * hr[m];
		lw->scratch[2 * db + 1] = w * hi[m];
	}
	novsa_fft_radix2(lw->scratch, nfft, 1);
	int pk = 0;
	float pk_e = -1.0f;
	for (int i = 0; i < nfft; i++) {
		const float re = lw->scratch[2 * i], im = lw->scratch[2 * i + 1];
		const float e = re * re + im * im;
		if (pdp_accum) pdp_accum[i] += e;
		if (e > pk_e) { pk_e = e; pk = i; }
	}
	const int mask = nfft - 1;
	const float e0 = lw->scratch[2 * ((pk + mask) & mask)] * lw->scratch[2 * ((pk + mask) & mask)] +
			 lw->scratch[2 * ((pk + mask) & mask) + 1] * lw->scratch[2 * ((pk + mask) & mask) + 1];
	const float e2 = lw->scratch[2 * ((pk + 1) & mask)] * lw->scratch[2 * ((pk + 1) & mask)] +
			 lw->scratch[2 * ((pk + 1) & mask) + 1] * lw->scratch[2 * ((pk + 1) & mask) + 1];
	const float den = e0 - 2.0f * pk_e + e2;
	float sub = (fabsf(den) > 1e-12f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	if (sub < -0.6f) sub = -0.6f;
	if (sub > 0.6f) sub = 0.6f;
	const float spk = ((pk > nfft / 2) ? (float)(pk - nfft) : (float)pk) + sub;
	return spk / ((float)nfft * 90000.0f);
}

static float crs_sinr_db(const float *hr, const float *hi, int n_crs)
{
	double psum = 0.0, d2 = 0.0;
	for (int m = 0; m < n_crs; m++) {
		psum += (double)hr[m] * (double)hr[m] + (double)hi[m] * (double)hi[m];
	}
	for (int m = 1; m + 1 < n_crs; m++) {
		const double dr = (double)hr[m + 1] - 2.0 * (double)hr[m] + (double)hr[m - 1];
		const double di = (double)hi[m + 1] - 2.0 * (double)hi[m] + (double)hi[m - 1];
		d2 += dr * dr + di * di;
	}
	const double pwr = psum / (double)n_crs;
	const double sig2 = fmax(d2 / (double)(6 * (n_crs - 2)), 1e-12);
	return (float)(10.0 * log10(fmax(pwr, 1e-12) / sig2));
}

static void apply_delay_shift(float *hr, float *hi, int nprb, int pci,
			      int l, int port, double dt_s)
{
	const int ns = l / 7, ls = l % 7;
	int v = 0;
	if (port == 0) v = (ls == 0) ? 0 : 3;
	else if (port == 1) v = (ls == 0) ? 3 : 0;
	else if (port == 2) v = (ns & 1) ? 3 : 0;
	else v = (ns & 1) ? 0 : 3;
	const int shift = (v + (pci % 6)) % 6;
	const int n_crs = 2 * nprb;
	for (int m = 0; m < n_crs; m++) {
		const double phi = -NS_TWO_PI * crs_sc_hz(6 * m + shift, nprb) * dt_s;
		const float cp = (float)cos(phi), sp = (float)sin(phi);
		const float r = hr[m], i = hi[m];
		hr[m] = r * cp - i * sp;
		hi[m] = r * sp + i * cp;
	}
}

void nosounder_ws_init(nosounder_ws_t *ws)
{
	if (!ws) return;
	memset(ws, 0, sizeof(*ws));
	novsa_ws_init(&ws->lte_ws);
	ws->ready = true;
}

void nosounder_band_reset(nosounder_ws_t *ws)
{
	if (!ws) return;
	memset(ws->frame_ok, 0, sizeof(ws->frame_ok));
	memset(ws->frame_sinr_db, 0, sizeof(ws->frame_sinr_db));
	memset(ws->frame_sym0, 0, sizeof(ws->frame_sym0));
	memset(ws->pdp_port, 0, sizeof(ws->pdp_port));
	memset(ws->cir_self_re, 0, sizeof(ws->cir_self_re));
	memset(ws->cir_self_im, 0, sizeof(ws->cir_self_im));
	memset(ws->raw_c0_re, 0, sizeof(ws->raw_c0_re));
	memset(ws->raw_c0_im, 0, sizeof(ws->raw_c0_im));
	ws->sym0_ref = 0.0;
	ws->has_sym0_ref = false;
}

int nosounder_prelock_40m(nosounder_ws_t *ws, const int16_t *iq40, int n_samp,
			  const novsa_cell_t *cell, double lead_40m,
			  double *sym0_out, float *cfo_out, float *sinr_out)
{
	if (!ws || !iq40 || !cell || !novsa_valid_nprb(cell->nprb) || n_samp < 42000) return -1;
	if (!ws->ready) nosounder_ws_init(ws);
	novsa_ws_t *lw = &ws->lte_ws;
	const double c = coarse_sym0(iq40, n_samp, lead_40m, 800, 40);
	resample_fft_sym(lw, iq40, n_samp, c, 0, cell->cfo_hz);
	extract_port_from_fft(lw->fft_buf, 0, 0, cell, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0]);
	const double sym0_p1 = c + (double)cir_peak_dt_s(lw, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0],
							 cell->nprb, 256, NULL) * NOVSA_FS_40M;
	float cfo = cell->cfo_hz;
	const int n_crs = 2 * cell->nprb;
	for (int it = 0; it < 2; it++) {
		resample_fft_sym(lw, iq40, n_samp, sym0_p1, 0, cfo);
		extract_port_from_fft(lw->fft_buf, 0, 0, cell, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0]);
		resample_fft_sym(lw, iq40, n_samp, sym0_p1, 7, cfo);
		extract_port_from_fft(lw->fft_buf, 7, 0, cell, lw->crs_p01_re[0][1], lw->crs_p01_im[0][1]);
		double cr = 0.0, ci = 0.0, ea = 0.0, eb = 0.0;
		for (int m = 0; m < n_crs; m++) {
			const double ar = lw->crs_p01_re[0][0][m], ai = lw->crs_p01_im[0][0][m];
			const double br = lw->crs_p01_re[0][1][m], bi = lw->crs_p01_im[0][1][m];
			cr += br * ar + bi * ai; ci += bi * ar - br * ai;
			ea += ar * ar + ai * ai; eb += br * br + bi * bi;
		}
		const double pn = sqrt(ea * eb);
		if (pn <= 1e-12 || sqrt(cr * cr + ci * ci) / pn < 0.40) return -2;
		const float df = (float)(atan2(ci, cr) / (NS_TWO_PI * 0.0005));
		if (fabsf(df) < 900.0f) cfo += df;
	}
	const float dt = cir_peak_dt_s(lw, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0],
				       cell->nprb, NOSOUNDER_CIR_NFFT, NULL);
	const float sinr = crs_sinr_db(lw->crs_p01_re[0][0], lw->crs_p01_im[0][0], n_crs);
	if (sym0_out) *sym0_out = sym0_p1 + (double)dt * NOVSA_FS_40M;
	if (cfo_out) *cfo_out = cfo;
	if (sinr_out) *sinr_out = sinr;
	return (sinr >= 10.0f) ? 0 : -2;
}

int nosounder_ingest_burst(nosounder_ws_t *ws, int frame_idx,
			   const int16_t *iq40, int n_samp,
			   const novsa_cell_t *cell, double lead_40m,
			   float cfo_hz, bool wide_search)
{
	if (!ws || !iq40 || !cell || frame_idx < 0 || frame_idx >= NOSOUNDER_N_FRAMES) return -1;
	if (!novsa_valid_nprb(cell->nprb) || cell->ports < 1 || n_samp < 6400) return -1;
	if (!ws->ready) nosounder_ws_init(ws);
	novsa_ws_t *lw = &ws->lte_ws;
	const int n_crs = 2 * cell->nprb;
	const int ports = (cell->ports >= 4) ? 4 : ((cell->ports >= 2) ? 2 : 1);
	const double c = coarse_sym0(iq40, n_samp, lead_40m, wide_search ? 400 : 80, wide_search ? 16 : 8);
	resample_fft_sym(lw, iq40, n_samp, c, 0, cfo_hz);
	extract_port_from_fft(lw->fft_buf, 0, 0, cell, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0]);
	const double sym0_p1 = c + (double)cir_peak_dt_s(lw, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0],
							 cell->nprb, 256, NULL) * NOVSA_FS_40M;
	if (!isfinite(sym0_p1) || fabs(sym0_p1 - lead_40m) > 600.0) return -2;
	resample_fft_sym(lw, iq40, n_samp, sym0_p1, 0, cfo_hz);
	extract_port_from_fft(lw->fft_buf, 0, 0, cell, ws->h_re[0][frame_idx], ws->h_im[0][frame_idx]);
	if (ports >= 2) {
		extract_port_from_fft(lw->fft_buf, 0, 1, cell, ws->h_re[1][frame_idx], ws->h_im[1][frame_idx]);
	}
	const float sinr = crs_sinr_db(ws->h_re[0][frame_idx], ws->h_im[0][frame_idx], n_crs);
	if (sinr < 8.0f || !isfinite(sinr)) return -2;
	if (ports >= 4) {
		resample_fft_sym(lw, iq40, n_samp, sym0_p1, 1, cfo_hz);
		extract_port_from_fft(lw->fft_buf, 1, 2, cell, ws->h_re[2][frame_idx], ws->h_im[2][frame_idx]);
		extract_port_from_fft(lw->fft_buf, 1, 3, cell, ws->h_re[3][frame_idx], ws->h_im[3][frame_idx]);
	}
	const float dt0 = cir_peak_dt_s(lw, ws->h_re[0][frame_idx], ws->h_im[0][frame_idx],
					cell->nprb, NOSOUNDER_CIR_NFFT, NULL);
	const double sym0_fine = sym0_p1 + (double)dt0 * NOVSA_FS_40M;
	if (!ws->has_sym0_ref) { ws->sym0_ref = sym0_fine; ws->has_sym0_ref = true; }
	const double align_s = (sym0_fine - ws->sym0_ref) / NOVSA_FS_40M;
	for (int p = 0; p < ports; p++) {
		apply_delay_shift(ws->h_re[p][frame_idx], ws->h_im[p][frame_idx],
				  cell->nprb, cell->pci, (p >= 2) ? 1 : 0, p, align_s);
		(void)cir_peak_dt_s(lw, ws->h_re[p][frame_idx], ws->h_im[p][frame_idx],
				    cell->nprb, NOSOUNDER_CIR_NFFT, ws->pdp_port[p]);
	}
	(void)parabolic_signed_peak;
	ws->frame_ok[frame_idx] = 1U;
	ws->frame_sinr_db[frame_idx] = sinr;
	ws->frame_sym0[frame_idx] = sym0_fine;
	return 0;
}
