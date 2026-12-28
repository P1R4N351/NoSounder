/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.0.0: PDP/taps/skew, noise-corrected B_c, exact complex Hermitian
 * Jacobi 4x4 MIMO eigensolver & X-pol pairing, self-referenced 2D Bello WSSUS
 * Delay-Doppler scattering & Rician K-factor, strict zero-PII NaN-safe JSON. */
#include "nosounder.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NS_TWO_PI 6.28318530717958647692
#define NS_C_M_S  299792458.0f
#define NS_SNR_15 31.6227766016837933

static int fmt_opt_f(char *buf, int max_len, int pos, float v, int dec)
{
	if (pos < 0 || pos >= max_len) return -1;
	const size_t rem = (size_t)(max_len - pos);
	const int w = isfinite(v) ? snprintf(buf + pos, rem, "%.*f", dec, (double)v)
				  : snprintf(buf + pos, rem, "null");
	if (w < 0 || (size_t)w >= rem) return -1;
	return pos + w;
}

static bool pdp_has_near_tie(const float *p, int n, int pk, float pv)
{
	const float tie_thr = pv * 0.70794578f; /* -1.5 dB relative to primary peak */
	for (int off = 10; off < n - 10; off++) {
		const int idx = (pk + off) & (n - 1);
		const int im = (idx + n - 1) & (n - 1);
		const int ip = (idx + 1) & (n - 1);
		if (p[idx] >= tie_thr && p[idx] >= p[im] && p[idx] >= p[ip]) {
			return true;
		}
	}
	return false;
}

static float pdp_peak_sub(const float *p, int n, int *pk_out, float *val_out)
{
	int pk = 0;
	float pv = -1.0f;
	for (int i = 0; i < n; i++) {
		if (p[i] > pv) { pv = p[i]; pk = i; }
	}
	const int m = n - 1;
	const float e0 = p[(pk + m) & m], e2 = p[(pk + 1) & m];
	const float den = e0 - 2.0f * pv + e2;
	float sub = (fabsf(den) > 1e-12f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	if (sub < -0.6f) sub = -0.6f;
	if (sub > 0.6f) sub = 0.6f;
	if (pk_out) *pk_out = pk;
	if (val_out) *val_out = pv;
	return (float)pk + sub;
}

static void find_top_taps(const float *pdp, int pk0, float pk0_sub, float pv,
			  float thr, float bin_ns, nosounder_band_res_t *out)
{
	int used[NOSOUNDER_MAX_TAPS] = { 0 };
	int nt = 0;
	for (int t = 0; t < NOSOUNDER_MAX_TAPS; t++) {
		int bi = -1;
		float bv = thr;
		for (int off = -18; off <= 645; off++) {
			const int idx = (pk0 + off + NOSOUNDER_CIR_NFFT) & (NOSOUNDER_CIR_NFFT - 1);
			const int im = (idx + NOSOUNDER_CIR_NFFT - 1) & (NOSOUNDER_CIR_NFFT - 1);
			const int ip = (idx + 1) & (NOSOUNDER_CIR_NFFT - 1);
			if (pdp[idx] <= bv || pdp[idx] < pdp[im] || pdp[idx] < pdp[ip]) continue;
			bool clash = false;
			for (int u = 0; u < nt; u++) {
				int d = idx - used[u];
				if (d > NOSOUNDER_CIR_NFFT / 2) d -= NOSOUNDER_CIR_NFFT;
				if (d < -NOSOUNDER_CIR_NFFT / 2) d += NOSOUNDER_CIR_NFFT;
				if (abs(d) < 10) { clash = true; break; }
			}
			if (!clash) { bv = pdp[idx]; bi = idx; }
		}
		if (bi < 0) break;
		used[nt] = bi;
		const int im = (bi + NOSOUNDER_CIR_NFFT - 1) & (NOSOUNDER_CIR_NFFT - 1);
		const int ip = (bi + 1) & (NOSOUNDER_CIR_NFFT - 1);
		const float den = pdp[im] - 2.0f * pdp[bi] + pdp[ip];
		float sub = (fabsf(den) > 1e-12f) ? (0.5f * (pdp[im] - pdp[ip]) / den) : 0.0f;
		if (sub < -0.6f) sub = -0.6f;
		if (sub > 0.6f) sub = 0.6f;
		float df = ((float)bi + sub) - pk0_sub;
		if (df > (float)(NOSOUNDER_CIR_NFFT / 2)) df -= (float)NOSOUNDER_CIR_NFFT;
		if (df < -(float)(NOSOUNDER_CIR_NFFT / 2)) df += (float)NOSOUNDER_CIR_NFFT;
		out->taps[nt].excess_ns = df * bin_ns;
		out->taps[nt].excess_m = out->taps[nt].excess_ns * 1.0e-9f * NS_C_M_S;
		out->taps[nt].rel_db = 10.0f * log10f(fmaxf(bv / fmaxf(pv, 1e-12f), 1e-6f));
		nt++;
	}
	out->n_taps = nt;
}

static void compute_pdp_metrics(const nosounder_ws_t *ws, int ports,
				nosounder_band_res_t *out)
{
	const float bin_ns = (float)(1.0e9 / ((double)NOSOUNDER_CIR_NFFT * 90000.0));
	int pk0 = 0;
	float pv0 = 0.0f;
	const float pk0_sub = pdp_peak_sub(ws->pdp_port[0], NOSOUNDER_CIR_NFFT, &pk0, &pv0);
	out->mimo.port_skew_ns[0] = 0.0f;
	out->mimo.skew_ambig_mask = 0U;
	for (int p = 1; p < ports; p++) {
		int pkp_i = 0;
		float pvp = 0.0f;
		const float pkp = pdp_peak_sub(ws->pdp_port[p], NOSOUNDER_CIR_NFFT, &pkp_i, &pvp);
		if (pdp_has_near_tie(ws->pdp_port[p], NOSOUNDER_CIR_NFFT, pkp_i, pvp)) {
			out->mimo.skew_ambig_mask |= (uint8_t)(1U << p);
		}
		float d = pkp - pk0_sub;
		if (d > (float)(NOSOUNDER_CIR_NFFT / 2)) d -= (float)NOSOUNDER_CIR_NFFT;
		if (d < -(float)(NOSOUNDER_CIR_NFFT / 2)) d += (float)NOSOUNDER_CIR_NFFT;
		out->mimo.port_skew_ns[p] = d * bin_ns;
	}
	if (pdp_has_near_tie(ws->pdp_port[0], NOSOUNDER_CIR_NFFT, pk0, pv0)) {
		out->mimo.skew_ambig_mask |= 1U;
	}
	double nsum = 0.0;
	int ncnt = 0;
	for (int off = 600; off < 1448; off++) {
		nsum += (double)ws->pdp_port[0][(pk0 + off) & (NOSOUNDER_CIR_NFFT - 1)];
		ncnt++;
	}
	const float p_noise = (ncnt > 0) ? (float)(nsum / (double)ncnt) : 1e-12f;
	out->pdp_noise_db = 10.0f * log10f(fmaxf(p_noise, 1e-12f) / fmaxf(pv0, 1e-12f));
	const float thr = fmaxf(pv0 * 0.01f, p_noise * 4.0f);
	double ws_p = 0.0, t1 = 0.0, t2 = 0.0;
	float max_d = 0.0f;
	for (int off = -18; off <= 645; off++) {
		const float e = ws->pdp_port[0][(pk0 + off + NOSOUNDER_CIR_NFFT) & (NOSOUNDER_CIR_NFFT - 1)];
		if (e < thr) continue;
		const float ex = (float)off * bin_ns;
		ws_p += (double)e; t1 += (double)e * (double)ex;
		t2 += (double)e * (double)ex * (double)ex;
		if (ex > max_d) max_d = ex;
	}
	const double mu = (ws_p > 0.0) ? (t1 / ws_p) : 0.0;
	const double vr = (ws_p > 0.0) ? fmax((t2 / ws_p) - mu * mu, 0.0) : 0.0;
	out->tau_mean_ns = (float)mu;
	out->tau_rms_ns = (float)sqrt(vr);
	out->tau_max20_ns = max_d;
	find_top_taps(ws->pdp_port[0], pk0, pk0_sub, pv0, thr, bin_ns, out);
}

static void compute_coherence_bw(const nosounder_ws_t *ws, int nprb, int n_frames,
				 nosounder_band_res_t *out)
{
	const int n_crs = 2 * nprb;
	double ptot = 0.0, d2 = 0.0;
	int pc = 0, dc = 0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		const float *hr = ws->h_re[0][k], *hi = ws->h_im[0][k];
		for (int m = 0; m < n_crs; m++) {
			ptot += (double)hr[m] * hr[m] + (double)hi[m] * hi[m]; pc++;
		}
		for (int m = 1; m + 1 < n_crs; m++) {
			const double dr = (double)hr[m + 1] - 2.0 * hr[m] + hr[m - 1];
			const double di = (double)hi[m + 1] - 2.0 * hi[m] + hi[m - 1];
			d2 += dr * dr + di * di; dc++;
		}
	}
	const double sig2 = (dc > 0) ? (d2 / (6.0 * (double)dc)) : 0.0;
	const double psig = fmax((pc > 0 ? (ptot / (double)pc) : 0.0) - sig2, 1e-12);
	float bc90 = (float)nprb * 0.09f, bc50 = (float)nprb * 0.09f;
	bool got90 = false, got50 = false;
	float prev = 1.0f;
	for (int dm = 1; dm < nprb && (!got90 || !got50); dm++) {
		double sr = 0.0, si = 0.0;
		int cnt = 0;
		for (int k = 0; k < n_frames; k++) {
			if (!ws->frame_ok[k]) continue;
			const float *hr = ws->h_re[0][k], *hi = ws->h_im[0][k];
			for (int m = 0; m + dm < n_crs; m++) {
				sr += (double)hr[m + dm] * hr[m] + (double)hi[m + dm] * hi[m];
				si += (double)hi[m + dm] * hr[m] - (double)hr[m + dm] * hi[m];
				cnt++;
			}
		}
		float rho = (cnt > 0) ? (float)(sqrt(sr * sr + si * si) / ((double)cnt * psig)) : 0.0f;
		if (rho > 1.0f) rho = 1.0f;
		const float f_prev = (float)(dm - 1) * 0.09f;
		const float den = (prev > rho) ? (prev - rho) : 1e-6f;
		if (!got90 && rho < 0.90f) { bc90 = f_prev + 0.09f * (prev - 0.90f) / den; got90 = true; }
		if (!got50 && rho < 0.50f) { bc50 = f_prev + 0.09f * (prev - 0.50f) / den; got50 = true; }
		prev = rho;
	}
	out->bc_90_mhz = bc90;
	out->bc_50_mhz = bc50;
}

static void jacobi_hermitian(int n, double re[4][4], double im[4][4], double eig[4])
{
	for (int sw = 0; sw < 30; sw++) {
		for (int p = 0; p < n; p++) {
			for (int q = p + 1; q < n; q++) {
				const double r = hypot(re[p][q], im[p][q]);
				if (r < 1e-14) continue;
				const double pr = re[p][q] / r, pi = im[p][q] / r;
				const double app = re[p][p], aqq = re[q][q];
				const double tau = (aqq - app) / (2.0 * r);
				const double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
							      : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
				const double c = 1.0 / sqrt(1.0 + t * t), s = t * c;
				for (int i = 0; i < n; i++) {
					if (i == p || i == q) continue;
					const double arp = re[i][p], aip = im[i][p];
					const double arq = re[i][q], aiq = im[i][q];
					const double qr = arq * pr + aiq * pi;
					const double qi = aiq * pr - arq * pi;
					re[i][p] = c * arp - s * qr; im[i][p] = c * aip - s * qi;
					const double nqr = s * arp + c * qr, nqi = s * aip + c * qi;
					re[i][q] = nqr * pr - nqi * pi; im[i][q] = nqr * pi + nqi * pr;
					re[p][i] = re[i][p]; im[p][i] = -im[i][p];
					re[q][i] = re[i][q]; im[q][i] = -im[i][q];
				}
				re[p][p] = app - t * r; im[p][p] = 0.0;
				re[q][q] = aqq + t * r; im[q][q] = 0.0;
				re[p][q] = 0.0; im[p][q] = 0.0; re[q][p] = 0.0; im[q][p] = 0.0;
			}
		}
	}
	for (int i = 0; i < n; i++) eig[i] = (re[i][i] > 0.0) ? re[i][i] : 0.0;
	for (int i = 0; i < n; i++) {
		for (int j = i + 1; j < n; j++) {
			if (eig[j] > eig[i]) { const double tmp = eig[i]; eig[i] = eig[j]; eig[j] = tmp; }
		}
	}
}

static void fill_mimo_pairing(nosounder_mimo_t *m)
{
	if (m->ports < 4) { m->xpol_pair_mode = 0U; m->pair_margin = 0.0f; return; }
	const float *c = m->corr_mag;
	const float s1 = 0.5f * (c[0] + c[5]); /* (0,1)+(2,3) */
	const float s2 = 0.5f * (c[1] + c[4]); /* (0,2)+(1,3) */
	const float s3 = 0.5f * (c[2] + c[3]); /* (0,3)+(1,2) */
	if (s1 >= s2 && s1 >= s3) {
		m->xpol_pair_mode = 1U; m->co_pol_corr = s1;
		m->pair_margin = s1 - ((s2 >= s3) ? s2 : s3);
		m->x_pol_corr = 0.25f * (c[1] + c[2] + c[3] + c[4]);
	} else if (s2 >= s1 && s2 >= s3) {
		m->xpol_pair_mode = 2U; m->co_pol_corr = s2;
		m->pair_margin = s2 - ((s1 >= s3) ? s1 : s3);
		m->x_pol_corr = 0.25f * (c[0] + c[2] + c[3] + c[5]);
	} else {
		m->xpol_pair_mode = 3U; m->co_pol_corr = s3;
		m->pair_margin = s3 - ((s1 >= s2) ? s1 : s2);
		m->x_pol_corr = 0.25f * (c[0] + c[1] + c[4] + c[5]);
	}
}

static void compute_mimo_capacity(const nosounder_ws_t *ws, int ports, int n_crs,
				  int n_frames, bool odd_left, double r00,
				  int cnt, nosounder_mimo_t *m_out)
{
	double s_siso = 0.0, s_mrt = 0.0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		for (int m = 1; m + 1 < n_crs; m++) {
			const double p0 = ((double)ws->h_re[0][k][m] * ws->h_re[0][k][m] +
					   (double)ws->h_im[0][k][m] * ws->h_im[0][k][m]) / r00;
			double pt = p0;
			for (int p = 1; p < ports; p++) {
				const int nb = odd_left ? (m + 1) : (m - 1);
				const double hrp = (p & 1) ? 0.5 * ((double)ws->h_re[p][k][m] + ws->h_re[p][k][nb]) : ws->h_re[p][k][m];
				const double hip = (p & 1) ? 0.5 * ((double)ws->h_im[p][k][m] + ws->h_im[p][k][nb]) : ws->h_im[p][k][m];
				pt += (hrp * hrp + hip * hip) / r00;
			}
			s_siso += log2(1.0 + NS_SNR_15 * p0);
			s_mrt += log2(1.0 + NS_SNR_15 * pt);
		}
	}
	m_out->cap_siso_bps_hz = (float)(s_siso / (double)cnt);
	m_out->cap_mrt_bps_hz = (float)(s_mrt / (double)cnt);
	m_out->mrt_gain_bps_hz = m_out->cap_mrt_bps_hz - m_out->cap_siso_bps_hz;
}

static void compute_mimo_metrics(const nosounder_ws_t *ws, const novsa_cell_t *cell,
				 int n_frames, nosounder_mimo_t *m_out)
{
	const int ports = (cell->ports >= 4) ? 4 : ((cell->ports >= 2) ? 2 : 1);
	const int n_crs = 2 * cell->nprb;
	const bool odd_left = ((cell->pci % 6) < 3);
	m_out->ports = ports;
	double r_re[4][4] = { { 0.0 } }, r_im[4][4] = { { 0.0 } };
	int cnt = 0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		for (int m = 1; m + 1 < n_crs; m++) {
			float hr[4], hi[4];
			for (int p = 0; p < ports; p++) {
				const int nb = odd_left ? (m + 1) : (m - 1);
				hr[p] = (p & 1) ? 0.5f * (ws->h_re[p][k][m] + ws->h_re[p][k][nb]) : ws->h_re[p][k][m];
				hi[p] = (p & 1) ? 0.5f * (ws->h_im[p][k][m] + ws->h_im[p][k][nb]) : ws->h_im[p][k][m];
			}
			for (int p = 0; p < ports; p++) {
				for (int q = 0; q < ports; q++) {
					r_re[p][q] += (double)hr[p] * hr[q] + (double)hi[p] * hi[q];
					r_im[p][q] += (double)hi[p] * hr[q] - (double)hr[p] * hi[q];
				}
			}
			cnt++;
		}
	}
	if (cnt < 10 || r_re[0][0] <= 1e-12) return;
	const double r00 = r_re[0][0] / (double)cnt;
	double tr = 0.0;
	for (int p = 0; p < ports; p++) {
		for (int q = 0; q < ports; q++) { r_re[p][q] /= (double)cnt; r_im[p][q] /= (double)cnt; }
		tr += r_re[p][p];
		m_out->port_rel_db[p] = 10.0f * log10f((float)fmax(r_re[p][p] / r00, 1e-6));
	}
	int ci = 0;
	for (int p = 0; p < 4; p++) {
		for (int q = p + 1; q < 4; q++, ci++) {
			if (p < ports && q < ports) {
				const double den = sqrt(r_re[p][p] * r_re[q][q]);
				m_out->corr_mag[ci] = (den > 1e-12) ? (float)(hypot(r_re[p][q], r_im[p][q]) / den) : 0.0f;
			}
		}
	}
	compute_mimo_capacity(ws, ports, n_crs, n_frames, odd_left, r00, cnt, m_out);
	m_out->array_gain_db = 10.0f * log10f((float)fmax(tr / r00, 1e-6));
	double eig[4] = { 0.0 }, esum = 0.0, ent = 0.0;
	jacobi_hermitian(ports, r_re, r_im, eig);
	for (int i = 0; i < ports; i++) esum += eig[i];
	for (int i = 0; i < ports; i++) {
		const double pf = (esum > 1e-12) ? (eig[i] / esum) : 0.0;
		m_out->eig_frac[i] = (float)pf;
		if (pf > 1e-12) ent -= pf * log(pf);
	}
	m_out->eff_rank = (float)exp(ent);
	m_out->cond_db = 10.0f * log10f((float)(eig[0] / fmax(eig[ports - 1], eig[0] * 1e-6)));
	fill_mimo_pairing(m_out);
}

static void interp_missing_cir(nosounder_ws_t *ws, int n_frames)
{
	int first = -1, last = -1;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) { if (first < 0) first = k; last = k; }
	}
	if (first < 0) return;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) continue;
		int lo = -1, hi = -1;
		for (int i = k - 1; i >= 0; i--) { if (ws->frame_ok[i]) { lo = i; break; } }
		for (int i = k + 1; i < n_frames; i++) { if (ws->frame_ok[i]) { hi = i; break; } }
		for (int d = 0; d < NOSOUNDER_DD_BINS; d++) {
			if (lo >= 0 && hi >= 0) {
				const float a = (float)(k - lo) / (float)(hi - lo);
				ws->cir_self_re[d][k] = ws->cir_self_re[d][lo] + a * (ws->cir_self_re[d][hi] - ws->cir_self_re[d][lo]);
				ws->cir_self_im[d][k] = ws->cir_self_im[d][lo] + a * (ws->cir_self_im[d][hi] - ws->cir_self_im[d][lo]);
			} else {
				const int src = (lo >= 0) ? last : first;
				ws->cir_self_re[d][k] = ws->cir_self_re[d][src];
				ws->cir_self_im[d][k] = ws->cir_self_im[d][src];
			}
		}
	}
}

static float compute_lo_phase_rms(const nosounder_ws_t *ws, int n_frames)
{
	double t[NOSOUNDER_N_FRAMES], ph[NOSOUNDER_N_FRAMES];
	int cnt = 0;
	double prev = 0.0, acc = 0.0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		const double a = atan2((double)ws->raw_c0_im[k], (double)ws->raw_c0_re[k]);
		if (cnt == 0) acc = a;
		else {
			double d = a - prev;
			for (int g = 0; g < 4 && d > 3.14159265358979; g++) d -= NS_TWO_PI;
			for (int g = 0; g < 4 && d < -3.14159265358979; g++) d += NS_TWO_PI;
			acc += d;
		}
		prev = a; t[cnt] = (double)k; ph[cnt] = acc; cnt++;
	}
	if (cnt < 4) return 0.0f;
	double st = 0.0, sp = 0.0, stt = 0.0, stp = 0.0;
	for (int i = 0; i < cnt; i++) {
		st += t[i]; sp += ph[i]; stt += t[i] * t[i]; stp += t[i] * ph[i];
	}
	const double den = (double)cnt * stt - st * st;
	const double b = (fabs(den) > 1e-12) ? (((double)cnt * stp - st * sp) / den) : 0.0;
	const double a0 = (sp - b * st) / (double)cnt;
	double r2 = 0.0;
	for (int i = 0; i < cnt; i++) {
		const double e = ph[i] - (a0 + b * t[i]);
		r2 += e * e;
	}
	return (float)sqrt(r2 / (double)cnt);
}

static float greenstein_k_db(const nosounder_ws_t *ws, int nprb, int n_frames)
{
	const int n_crs = 2 * nprb;
	double k_sum = 0.0;
	int k_cnt = 0;
	for (int m = 0; m < n_crs; m++) {
		double s1 = 0.0, s2 = 0.0;
		int c = 0;
		for (int k = 0; k < n_frames; k++) {
			if (!ws->frame_ok[k]) continue;
			const double p = (double)ws->h_re[0][k][m] * ws->h_re[0][k][m] +
					 (double)ws->h_im[0][k][m] * ws->h_im[0][k][m];
			s1 += p; s2 += p * p; c++;
		}
		if (c < 8 || s1 <= 1e-12) continue;
		const double mu = s1 / (double)c;
		const double gam = fmax((s2 / (double)c) - mu * mu, 0.0) / (mu * mu);
		if (gam < 0.999) {
			const double g = sqrt(1.0 - gam);
			k_sum += g / fmax(1.0 - g, 1e-6);
			k_cnt++;
		} else { k_cnt++; }
	}
	if (k_cnt == 0) return 0.0f;
	const double km = k_sum / (double)k_cnt;
	float db = 10.0f * log10f((float)fmax(km, 0.1));
	if (db > 40.0f) db = 40.0f;
	return db;
}

static float compute_sym0_rms_ns(const nosounder_ws_t *ws, int n_frames)
{
	double st = 0.0, sx = 0.0, stt = 0.0, stx = 0.0;
	int cnt = 0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		const double x = ws->frame_sym0[k] - ws->sym0_ref;
		st += (double)k; sx += x; stt += (double)k * (double)k; stx += (double)k * x;
		cnt++;
	}
	if (cnt < 4) return NAN;
	const double den = (double)cnt * stt - st * st;
	const double b = (fabs(den) > 1e-12) ? (((double)cnt * stx - st * sx) / den) : 0.0;
	const double a0 = (sx - b * st) / (double)cnt;
	double r2 = 0.0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		const double e = (ws->frame_sym0[k] - ws->sym0_ref) - (a0 + b * (double)k);
		r2 += e * e;
	}
	return (float)(sqrt(r2 / (double)cnt) * (1.0e9 / NOVSA_FS_40M));
}

static void compute_temporal_corr(const nosounder_ws_t *ws, int n_frames,
				  double frame_dt_s, nosounder_dd_t *dd)
{
	float tc = NAN, rho_1s = NAN;
	float prev_rho = 1.0f;
	int prev_lag = 0;
	bool got_tc = false;
	const int max_lag = (n_frames > 100) ? 100 : (n_frames / 2);
	for (int lag = 1; lag <= max_lag; lag++) {
		double sr = 0.0, si = 0.0, ea = 0.0, eb = 0.0;
		int pairs = 0;
		for (int k = 0; k + lag < n_frames; k++) {
			if (!ws->frame_ok[k] || !ws->frame_ok[k + lag]) continue;
			pairs++;
			for (int d = 0; d < 16; d++) {
				const double ar = ws->cir_self_re[d][k], ai = ws->cir_self_im[d][k];
				const double br = ws->cir_self_re[d][k + lag], bi = ws->cir_self_im[d][k + lag];
				sr += br * ar + bi * ai; si += bi * ar - br * ai;
				ea += ar * ar + ai * ai; eb += br * br + bi * bi;
			}
		}
		const double den = sqrt(ea * eb);
		if (pairs == 0 || den <= 1e-12) continue;
		const float rho = (float)(hypot(sr, si) / den);
		if (!got_tc && rho < 0.50f) {
			const float dp = (prev_rho > rho) ? (prev_rho - rho) : 1e-6f;
			tc = ((float)prev_lag + (float)(lag - prev_lag) * (prev_rho - 0.50f) / dp) * (float)frame_dt_s;
			got_tc = true;
		}
		rho_1s = rho;
		prev_rho = rho;
		prev_lag = lag;
	}
	if (!got_tc && prev_lag > 0) tc = (float)prev_lag * (float)frame_dt_s;
	dd->tc_50_s = tc;
	dd->rho_t_1s = rho_1s;
}

static float dd_doppler_noise(nosounder_ws_t *ws, int n_frames)
{
	float *buf = ws->lte_ws.fft_buf;
	double nsum = 0.0;
	int ncnt = 0;
	for (int d = 36; d < 60; d++) {
		memset(buf, 0, 2U * NOSOUNDER_N_FRAMES * sizeof(float));
		for (int k = 0; k < n_frames; k++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)k / (double)(n_frames - 1))));
			buf[2 * k] = w * ws->cir_self_re[d][k]; buf[2 * k + 1] = w * ws->cir_self_im[d][k];
		}
		novsa_fft_radix2(buf, NOSOUNDER_N_FRAMES, -1);
		for (int v = 16; v <= 56; v++) {
			const int ip = v, in = NOSOUNDER_N_FRAMES - v;
			nsum += (double)buf[2 * ip] * buf[2 * ip] + (double)buf[2 * ip + 1] * buf[2 * ip + 1];
			nsum += (double)buf[2 * in] * buf[2 * in] + (double)buf[2 * in + 1] * buf[2 * in + 1];
			ncnt += 2;
		}
	}
	return (ncnt > 0) ? (float)fmax(nsum / (double)ncnt, 1e-12) : 1e-12f;
}

static void score_dd_map(nosounder_ws_t *ws, int n_frames, double frame_dt_s,
			 nosounder_dd_t *dd)
{
	const float df_hz = (float)(1.0 / ((double)NOSOUNDER_N_FRAMES * frame_dt_s));
	const float dbin_ns = (float)(1.0e9 / ((double)NOSOUNDER_DD_NFFT * 90000.0));
	/* Scale near-DC Hann mainlobe guard for zero-padded n_frames < N_FRAMES. */
	const int dc_guard = ((2 * NOSOUNDER_N_FRAMES + n_frames - 1) / n_frames) - 1;
	float *buf = ws->lte_ws.fft_buf;
	const float dd_noise = dd_doppler_noise(ws, n_frames);
	double p_coh = 0.0, p_diff = 0.0, nu_num = 0.0, nu_den = 0.0;
	float best_snr = -100.0f, best_hz = 0.0f, best_d_ns = 0.0f;
	for (int d = 0; d < 36; d++) {
		memset(buf, 0, 2U * NOSOUNDER_N_FRAMES * sizeof(float));
		for (int k = 0; k < n_frames; k++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)k / (double)(n_frames - 1))));
			buf[2 * k] = w * ws->cir_self_re[d][k]; buf[2 * k + 1] = w * ws->cir_self_im[d][k];
		}
		novsa_fft_radix2(buf, NOSOUNDER_N_FRAMES, -1);
		float s0 = 0.0f;
		for (int v = 0; v < NOSOUNDER_N_FRAMES; v++) {
			const int sv = (v > NOSOUNDER_N_FRAMES / 2) ? (v - NOSOUNDER_N_FRAMES) : v;
			if (abs(sv) <= dc_guard) s0 += buf[2 * v] * buf[2 * v] + buf[2 * v + 1] * buf[2 * v + 1];
		}
		const float clutter_thr = s0 * 0.001f;
		for (int v = 0; v < NOSOUNDER_N_FRAMES; v++) {
			const float e = buf[2 * v] * buf[2 * v] + buf[2 * v + 1] * buf[2 * v + 1];
			const int sv = (v > NOSOUNDER_N_FRAMES / 2) ? (v - NOSOUNDER_N_FRAMES) : v;
			if (d < 32 && e > dd_noise * 8.0f && (abs(sv) <= dc_guard || e > clutter_thr)) {
				const double hz = (double)sv * (double)df_hz;
				nu_num += (double)e * hz * hz; nu_den += (double)e;
			}
			if (abs(sv) > dc_guard && e > clutter_thr) {
				const float snr = 10.0f * log10f(fmaxf(e, 1e-12f) / dd_noise);
				if (snr > best_snr) {
					best_snr = snr; best_hz = (float)sv * df_hz;
					best_d_ns = (float)(d - 4) * dbin_ns;
				}
			}
		}
		if (d < 24 && s0 > dd_noise * 10.0f) {
			for (int v = 0; v < NOSOUNDER_N_FRAMES; v++) {
				const int sv = (v > NOSOUNDER_N_FRAMES / 2) ? (v - NOSOUNDER_N_FRAMES) : v;
				const float e = fmaxf((buf[2 * v] * buf[2 * v] + buf[2 * v + 1] * buf[2 * v + 1]) - dd_noise, 0.0f);
				if (abs(sv) <= dc_guard) p_coh += (double)e;
				else p_diff += (double)e;
			}
		}
	}
	float kdd = 10.0f * log10f((float)(fmax(p_coh, 1e-12) / fmax(p_diff, 1e-12)));
	if (kdd > 40.0f) kdd = 40.0f;
	if (kdd < -10.0f) kdd = -10.0f;
	dd->k_dd_db = kdd; dd->doppler_rms_hz = (nu_den > 0.0) ? (float)sqrt(nu_num / nu_den) : 0.0f;
	dd->top_dyn_hz = best_hz; dd->top_dyn_delay_ns = best_d_ns;
	dd->top_dyn_snr_db = best_snr; dd->dyn_detected = (best_snr >= 14.0f);
}

static void compute_dd_analysis(nosounder_ws_t *ws, int nprb, int n_frames,
				double frame_dt_s, nosounder_dd_t *dd)
{
	novsa_ws_t *lw = &ws->lte_ws;
	const int n_crs = 2 * nprb;
	float avg256[NOSOUNDER_DD_NFFT] = { 0.0f };
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		memset(lw->scratch, 0, 2U * NOSOUNDER_DD_NFFT * sizeof(float));
		for (int m = 0; m < n_crs; m++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
			const int db = (m < nprb) ? (NOSOUNDER_DD_NFFT - nprb + m) : (m - nprb);
			lw->scratch[2 * db] = w * ws->h_re[0][k][m]; lw->scratch[2 * db + 1] = w * ws->h_im[0][k][m];
		}
		novsa_fft_radix2(lw->scratch, NOSOUNDER_DD_NFFT, 1);
		for (int i = 0; i < NOSOUNDER_DD_NFFT; i++) {
			avg256[i] += lw->scratch[2 * i] * lw->scratch[2 * i] + lw->scratch[2 * i + 1] * lw->scratch[2 * i + 1];
		}
	}
	int pk256 = 0;
	(void)pdp_peak_sub(avg256, NOSOUNDER_DD_NFFT, &pk256, NULL);
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		memset(lw->scratch, 0, 2U * NOSOUNDER_DD_NFFT * sizeof(float));
		for (int m = 0; m < n_crs; m++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
			const int db = (m < nprb) ? (NOSOUNDER_DD_NFFT - nprb + m) : (m - nprb);
			lw->scratch[2 * db] = w * ws->h_re[0][k][m]; lw->scratch[2 * db + 1] = w * ws->h_im[0][k][m];
		}
		novsa_fft_radix2(lw->scratch, NOSOUNDER_DD_NFFT, 1);
		const float cr = lw->scratch[2 * pk256], ci = lw->scratch[2 * pk256 + 1];
		const float mag = hypotf(cr, ci);
		ws->raw_c0_re[k] = cr; ws->raw_c0_im[k] = ci;
		const float inv = (mag > 1e-12f) ? (1.0f / mag) : 0.0f;
		const float ur = cr * inv, ui = -ci * inv;
		for (int d = 0; d < NOSOUNDER_DD_BINS; d++) {
			const int idx = (pk256 - 4 + d + NOSOUNDER_DD_NFFT) & (NOSOUNDER_DD_NFFT - 1);
			const float xr = lw->scratch[2 * idx], xi = lw->scratch[2 * idx + 1];
			ws->cir_self_re[d][k] = xr * ur - xi * ui;
			ws->cir_self_im[d][k] = xr * ui + xi * ur;
		}
	}
	interp_missing_cir(ws, n_frames);
	dd->lo_phase_rms_rad = compute_lo_phase_rms(ws, n_frames);
	dd->sym0_rms_ns = compute_sym0_rms_ns(ws, n_frames);
	dd->k_env_db = greenstein_k_db(ws, nprb, n_frames);
	compute_temporal_corr(ws, n_frames, frame_dt_s, dd);
	score_dd_map(ws, n_frames, frame_dt_s, dd);
}

int nosounder_analyze_band(nosounder_ws_t *ws, const novsa_cell_t *cell,
			   uint32_t carrier_khz, int n_frames,
			   double frame_dt_s, nosounder_band_res_t *out)
{
	if (!ws || !cell || !out || !novsa_valid_nprb(cell->nprb)) return -1;
	if (n_frames < 16 || n_frames > NOSOUNDER_N_FRAMES || frame_dt_s <= 0.0) return -1;
	memset(out, 0, sizeof(*out));
	const int ports = (cell->ports >= 4) ? 4 : ((cell->ports >= 2) ? 2 : 1);
	out->carrier_khz = carrier_khz; out->pci = cell->pci; out->nprb = cell->nprb;
	out->ports = ports; out->tdd = cell->tdd; out->n_frames = n_frames;
	int nv = 0;
	double sinr_s = 0.0;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) { nv++; sinr_s += (double)ws->frame_sinr_db[k]; }
	}
	out->n_valid = nv;
	out->valid_pct = 100.0f * (float)nv / (float)n_frames;
	out->mean_sinr_db = (nv > 0) ? (float)(sinr_s / (double)nv) : 0.0f;
	if (nv < 16) return -2;
	compute_pdp_metrics(ws, ports, out);
	compute_coherence_bw(ws, cell->nprb, n_frames, out);
	compute_mimo_metrics(ws, cell, n_frames, &out->mimo);
	compute_dd_analysis(ws, cell->nprb, n_frames, frame_dt_s, &out->dd);
	out->ok = true;
	return 0;
}

static int fmt_s(char *buf, int max_len, int pos, const char *s)
{
	if (pos < 0 || pos >= max_len || !s) return -1;
	const size_t rem = (size_t)(max_len - pos);
	const int w = snprintf(buf + pos, rem, "%s", s);
	if (w < 0 || (size_t)w >= rem) return -1;
	return pos + w;
}

static int fmt_farr(char *buf, int max_len, int pos, const float *a, int n, int dec)
{
	pos = fmt_s(buf, max_len, pos, "[");
	for (int i = 0; i < n && pos >= 0; i++) {
		if (i > 0) pos = fmt_s(buf, max_len, pos, ",");
		pos = fmt_opt_f(buf, max_len, pos, a[i], dec);
	}
	return fmt_s(buf, max_len, pos, "]");
}

static int fmt_mimo_dd_json(const nosounder_band_res_t *r, char *buf, int max_len, int p)
{
	const nosounder_mimo_t *m = &r->mimo;
	const nosounder_dd_t *d = &r->dd;
	p = fmt_s(buf, max_len, p, "],\"mimo\":{\"ports\":");
	if (p < 0 || p >= max_len) return -1;
	const int w0 = snprintf(buf + p, (size_t)(max_len - p), "%d,\"rel_db\":", m->ports);
	if (w0 < 0 || w0 >= max_len - p) return -1;
	p = fmt_farr(buf, max_len, p + w0, m->port_rel_db, 4, 2);
	p = fmt_s(buf, max_len, p, ",\"skew_ns\":"); p = fmt_farr(buf, max_len, p, m->port_skew_ns, 4, 2);
	p = fmt_s(buf, max_len, p, ",\"skew_ambig\":");
	if (p < 0 || p >= max_len) return -1;
	const int wa = snprintf(buf + p, (size_t)(max_len - p), "%u,\"corr\":", (unsigned)m->skew_ambig_mask);
	if (wa < 0 || wa >= max_len - p) return -1;
	p = fmt_farr(buf, max_len, p + wa, m->corr_mag, 6, 3);
	p = fmt_s(buf, max_len, p, ",\"eig\":"); p = fmt_farr(buf, max_len, p, m->eig_frac, 4, 4);
	p = fmt_s(buf, max_len, p, ",\"cond_db\":"); p = fmt_opt_f(buf, max_len, p, m->cond_db, 2);
	p = fmt_s(buf, max_len, p, ",\"eff_rank\":"); p = fmt_opt_f(buf, max_len, p, m->eff_rank, 3);
	p = fmt_s(buf, max_len, p, ",\"cap_siso\":"); p = fmt_opt_f(buf, max_len, p, m->cap_siso_bps_hz, 3);
	p = fmt_s(buf, max_len, p, ",\"cap_mrt\":"); p = fmt_opt_f(buf, max_len, p, m->cap_mrt_bps_hz, 3);
	p = fmt_s(buf, max_len, p, ",\"mrt_gain\":"); p = fmt_opt_f(buf, max_len, p, m->mrt_gain_bps_hz, 3);
	p = fmt_s(buf, max_len, p, ",\"arr_db\":"); p = fmt_opt_f(buf, max_len, p, m->array_gain_db, 2);
	p = fmt_s(buf, max_len, p, ",\"xpol_mode\":");
	if (p < 0 || p >= max_len) return -1;
	const int w1 = snprintf(buf + p, (size_t)(max_len - p), "%u,\"pair_margin\":", (unsigned)m->xpol_pair_mode);
	if (w1 < 0 || w1 >= max_len - p) return -1;
	p = fmt_opt_f(buf, max_len, p + w1, m->pair_margin, 3);
	p = fmt_s(buf, max_len, p, ",\"co_corr\":"); p = fmt_opt_f(buf, max_len, p, m->co_pol_corr, 3);
	p = fmt_s(buf, max_len, p, ",\"x_corr\":"); p = fmt_opt_f(buf, max_len, p, m->x_pol_corr, 3);
	p = fmt_s(buf, max_len, p, "},\"dd\":{\"k_dd_db\":"); p = fmt_opt_f(buf, max_len, p, d->k_dd_db, 2);
	p = fmt_s(buf, max_len, p, ",\"k_env_db\":"); p = fmt_opt_f(buf, max_len, p, d->k_env_db, 2);
	p = fmt_s(buf, max_len, p, ",\"nu_rms_hz\":"); p = fmt_opt_f(buf, max_len, p, d->doppler_rms_hz, 3);
	p = fmt_s(buf, max_len, p, ",\"tc_50_s\":"); p = fmt_opt_f(buf, max_len, p, d->tc_50_s, 3);
	p = fmt_s(buf, max_len, p, ",\"rho_1s\":"); p = fmt_opt_f(buf, max_len, p, d->rho_t_1s, 3);
	p = fmt_s(buf, max_len, p, d->dyn_detected ? ",\"dyn_det\":true,\"dyn_hz\":" : ",\"dyn_det\":false,\"dyn_hz\":");
	p = fmt_opt_f(buf, max_len, p, d->top_dyn_hz, 3);
	p = fmt_s(buf, max_len, p, ",\"dyn_ns\":"); p = fmt_opt_f(buf, max_len, p, d->top_dyn_delay_ns, 2);
	p = fmt_s(buf, max_len, p, ",\"dyn_snr_db\":"); p = fmt_opt_f(buf, max_len, p, d->top_dyn_snr_db, 2);
	p = fmt_s(buf, max_len, p, ",\"lo_ph_rms_rad\":"); p = fmt_opt_f(buf, max_len, p, d->lo_phase_rms_rad, 3);
	p = fmt_s(buf, max_len, p, ",\"sym0_rms_ns\":"); p = fmt_opt_f(buf, max_len, p, d->sym0_rms_ns, 3);
	return fmt_s(buf, max_len, p, "}}");
}

int nosounder_format_band_json(const nosounder_band_res_t *r, char *buf, int max_len)
{
	if (!r || !buf || max_len < 64) return -1;
	int p = snprintf(buf, (size_t)max_len,
		"{\"ok\":%s,\"ver\":\"" NOSOUNDER_VERSION "\",\"f_khz\":%lu,\"pci\":%d,\"nprb\":%d,"
		"\"ports\":%d,\"tdd\":%s,\"gain\":%d,\"corr_ppb\":%ld,"
		"\"n_frames\":%d,\"n_valid\":%d,\"valid_pct\":",
		r->ok ? "true" : "false", (unsigned long)r->carrier_khz, r->pci, r->nprb,
		r->ports, r->tdd ? "true" : "false", r->gain, (long)r->corr_ppb,
		r->n_frames, r->n_valid);
	if (p < 0 || p >= max_len) return -1;
	p = fmt_opt_f(buf, max_len, p, r->valid_pct, 2);
	p = fmt_s(buf, max_len, p, ",\"sinr_db\":"); p = fmt_opt_f(buf, max_len, p, r->mean_sinr_db, 2);
	p = fmt_s(buf, max_len, p, ",\"cap_ms\":"); p = fmt_opt_f(buf, max_len, p, r->capture_ms, 1);
	p = fmt_s(buf, max_len, p, ",\"pdp_noise_db\":"); p = fmt_opt_f(buf, max_len, p, r->pdp_noise_db, 2);
	p = fmt_s(buf, max_len, p, ",\"tau_mean_ns\":"); p = fmt_opt_f(buf, max_len, p, r->tau_mean_ns, 2);
	p = fmt_s(buf, max_len, p, ",\"tau_rms_ns\":"); p = fmt_opt_f(buf, max_len, p, r->tau_rms_ns, 2);
	p = fmt_s(buf, max_len, p, ",\"tau_max20_ns\":"); p = fmt_opt_f(buf, max_len, p, r->tau_max20_ns, 2);
	p = fmt_s(buf, max_len, p, ",\"bc_50_mhz\":"); p = fmt_opt_f(buf, max_len, p, r->bc_50_mhz, 3);
	p = fmt_s(buf, max_len, p, ",\"bc_90_mhz\":"); p = fmt_opt_f(buf, max_len, p, r->bc_90_mhz, 3);
	p = fmt_s(buf, max_len, p, ",\"taps\":[");
	for (int i = 0; i < r->n_taps && p >= 0; i++) {
		if (i > 0) p = fmt_s(buf, max_len, p, ",");
		p = fmt_s(buf, max_len, p, "{\"ns\":"); p = fmt_opt_f(buf, max_len, p, r->taps[i].excess_ns, 2);
		p = fmt_s(buf, max_len, p, ",\"m\":"); p = fmt_opt_f(buf, max_len, p, r->taps[i].excess_m, 2);
		p = fmt_s(buf, max_len, p, ",\"db\":"); p = fmt_opt_f(buf, max_len, p, r->taps[i].rel_db, 2);
		p = fmt_s(buf, max_len, p, "}");
	}
	return fmt_mimo_dd_json(r, buf, max_len, p);
}
