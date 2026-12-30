/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.0.0: Standalone bare ESP32-S3 receive-only 100 Hz Coherent
 * Wideband 4-Port MIMO Channel Sounder & 2D Delay-Doppler Analyzer. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "esp_heap_caps.h"
#include "esp_sdr/esp_sdr.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "nosounder.h"
#include "nvs_flash.h"
#include "sdr_os.h"
#include "watcher_trial.h"

#define APP_FRAME_CYC     2400000ULL
#define APP_SPAN_LEAD_US  50U
#define APP_BURST_LEAD_US 30U
#define APP_WAIT_US       6000U
#define APP_FULL_JSON_SZ  32768

static const uint32_t g_bands[4] = { 2120000U, 1937500U, 2605000U, 2650000U };

typedef struct {
	nosounder_ws_t *ws;
	uint32_t       *raw_bursts;
	uint32_t       *span_words;
	int16_t        *span_iq40;
	double         *leads;
	uint8_t        *burst_ok;
	char           *full_json;
	size_t          full_pos;
} app_ctx_t;

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
static void jcat(app_ctx_t *ctx, const char *s)
{
	if (!ctx || !ctx->full_json || !s || ctx->full_pos + 1U >= APP_FULL_JSON_SZ) return;
	const size_t rem = APP_FULL_JSON_SZ - ctx->full_pos;
	const int w = snprintf(ctx->full_json + ctx->full_pos, rem, "%s", s);
	if (w > 0) ctx->full_pos += ((size_t)w < rem) ? (size_t)w : (rem - 1U);
}
#endif

static void *psram_calloc(size_t n, size_t sz)
{
	void *p = heap_caps_calloc(n, sz, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT);
	if (!p) p = heap_caps_calloc(n, sz, MALLOC_CAP_8BIT);
	return p;
}

static bool burst_stats(enum esp_sdr_rate rate, int *max_abs_out, float *rms_out)
{
	struct esp_sdr_rx_burst b = { 0 };
	if (esp_sdr_rx_capture_at(rate, 2048U, &b, 0U, 0U, NULL) != 0 ||
	    !b.words || b.count < 256U) return false;
	float si = 0.0f, sq = 0.0f, s2 = 0.0f;
	int max_abs = 0;
	for (size_t k = 0U; k < b.count; k++) {
		const int ii = (int)esp_sdr_rx_i(b.words[k]);
		const int qq = (int)esp_sdr_rx_q(b.words[k]);
		const int ai = (ii < 0) ? -ii : ii, aq = (qq < 0) ? -qq : qq;
		if (ai > max_abs) max_abs = ai;
		if (aq > max_abs) max_abs = aq;
		si += (float)ii; sq += (float)qq; s2 += (float)(ii * ii + qq * qq);
	}
	const float cnt = (float)b.count;
	const float var = (s2 / cnt) - ((si / cnt) * (si / cnt) + (sq / cnt) * (sq / cnt));
	*max_abs_out = max_abs;
	*rms_out = (var > 0.0f) ? sqrtf(var) : 0.0f;
	return true;
}

static int lock_gain(uint32_t f_khz, int lpf, enum esp_sdr_rate rate)
{
	static const int gains[7] = { 52, 48, 44, 40, 36, 32, 28 };
	if (esp_sdr_rx_set_lpf(lpf) != 0) sdr_console_printf("[NOSOUNDER] lpf=%d err\n", lpf);
	(void)esp_sdr_set_freq_khz(f_khz);
	for (int i = 0; i < 7; i++) {
		if (esp_sdr_rx_set_gain(gains[i]) != 0) continue;
		int ok_b = 0, good_b = 0;
		for (int n = 0; n < 3; n++) {
			int max_abs = 0;
			float rms = 0.0f;
			if (!burst_stats(rate, &max_abs, &rms)) continue;
			ok_b++;
			if (max_abs < 200 && rms <= 32.0f) good_b++;
		}
		if (ok_b >= 2 && good_b >= 2) return gains[i];
	}
	(void)esp_sdr_rx_set_gain(28);
	return 28;
}

static int capture_span(enum esp_sdr_rate rate, uint64_t at_cyc, uint32_t max_wait_us,
			uint32_t *words_out, uint64_t *t0_out)
{
	struct esp_sdr_rx_span sp = { 0 };
	if (esp_sdr_rx_capture_span_at(rate, ESP_SDR_RX_SPAN_MAX, at_cyc,
				       max_wait_us, NULL, NULL, &sp) != 0) return -1;
	if (sp.count < ESP_SDR_RX_SPAN_MAX) return -1;
	esp_sdr_rx_span_copy(&sp, 0U, ESP_SDR_RX_SPAN_MAX, words_out);
	if (t0_out) *t0_out = sp.t0;
	return 0;
}

static uint64_t advance_cyc(uint64_t base, uint64_t period, uint64_t lead_cyc)
{
	const uint64_t now = sdr_cycles64() + lead_cyc;
	if (base >= now || period == 0ULL) return base;
	return base + ((now - base + period - 1ULL) / period) * period;
}

static void wait_until_near(uint64_t cap_at)
{
	for (int w = 0; w < 30; w++) {
		const int64_t rem = (int64_t)(cap_at - sdr_cycles64());
		if (rem <= 720000LL) return;
		int64_t ms = (rem - 480000LL) / 240000LL;
		if (ms < 1LL) ms = 1LL;
		if (ms > 10LL) ms = 10LL;
		vTaskDelay(pdMS_TO_TICKS((uint32_t)ms));
	}
}

static bool try_mib_confirm(app_ctx_t *ctx, int32_t ppb, novsa_cell_t *cell, uint64_t *sf0_io)
{
	const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
	for (int m = 0; m < 4 && !cell->mib_ok; m++) {
		const uint64_t target = advance_cyc(*sf0_io, fcyc, 480000ULL);
		wait_until_near(target - 12000ULL);
		uint64_t mt0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, target - 12000ULL, APP_WAIT_US, ctx->span_words, &mt0) == 0) {
			const double sf0_pos = (double)((int64_t)target - (int64_t)mt0) / 15.0;
			if (novsa_decode_mib_16m(ctx->span_words, (int)ESP_SDR_RX_SPAN_MAX,
						 &ctx->ws->lte_ws, cell, sf0_pos) == 0) {
				*sf0_io = target;
				return true;
			}
		}
	}
	return cell->mib_ok;
}

static bool lock_lte(app_ctx_t *ctx, uint32_t f_khz, novsa_cell_t *cell_out,
		     uint64_t *sf0_cyc_out, int32_t *ppb_out)
{
	(void)esp_sdr_set_freq_corr_ppb(0);
	const int gain = lock_gain(f_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
	float max_pss = 0.0f;
	for (int t = 0; t < 16; t++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx->span_words, &t0) != 0) continue;
		if (novsa_sync_16m(ctx->span_words, (int)ESP_SDR_RX_SPAN_MAX,
				   &ctx->ws->lte_ws, cell_out) != 0) {
			if (cell_out->pss_metric > max_pss) max_pss = cell_out->pss_metric;
			vTaskDelay(pdMS_TO_TICKS(2));
			continue;
		}
		int64_t sf_off = llround(cell_out->sf_start_16m * 15.0);
		if (cell_out->sf_idx == 5) sf_off += 1200000LL;
		uint64_t sf0_cyc = (uint64_t)((int64_t)t0 + sf_off);
		const int32_t ppb = -(int32_t)lroundf(cell_out->cfo_hz * 1e6f / (float)f_khz);
		(void)esp_sdr_set_freq_corr_ppb(ppb);
		(void)esp_sdr_set_freq_khz(f_khz);
		vTaskDelay(pdMS_TO_TICKS(2));
		cell_out->cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
		if (try_mib_confirm(ctx, ppb, cell_out, &sf0_cyc)) {
			sdr_console_printf("[NOSOUNDER] LOCK f=%lu g=%d pci=%d nprb=%d ports=%d tdd=%d ppb=%ld\n",
					   (unsigned long)f_khz, gain, cell_out->pci, cell_out->nprb,
					   cell_out->ports, cell_out->tdd ? 1 : 0, (long)ppb);
			*sf0_cyc_out = sf0_cyc; *ppb_out = ppb;
			return true;
		}
		(void)esp_sdr_set_freq_corr_ppb(0);
		(void)esp_sdr_set_freq_khz(f_khz);
	}
	sdr_console_printf("[NOSOUNDER] NO_LOCK f=%lu g=%d max_pss=%.3f\n",
			   (unsigned long)f_khz, gain, (double)max_pss);
	return false;
}

static bool prelock_band(app_ctx_t *ctx, uint32_t f_khz, const novsa_cell_t *cell,
			 uint64_t *sf0_io, uint64_t fcyc, float *cfo_out, int *gain_out)
{
	int gain = lock_gain(f_khz, 12, ESP_SDR_RATE_40MSPS);
	vTaskDelay(pdMS_TO_TICKS(8));
	const uint64_t lead_cyc = (uint64_t)APP_SPAN_LEAD_US * 240ULL;
	for (int try_i = 0; try_i < 4; try_i++) {
		const uint64_t target = advance_cyc(*sf0_io, fcyc, 720000ULL);
		wait_until_near(target - lead_cyc);
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_40MSPS, target - lead_cyc, APP_WAIT_US, ctx->span_words, &t0) != 0) continue;
		const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0;
		novsa_unpack_words(ctx->span_words, (int)ESP_SDR_RX_SPAN_MAX, ctx->span_iq40);
		novsa_cell_t adj = *cell; adj.cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
		double sym0 = 0.0; float cfo = 0.0f, sinr = 0.0f;
		if (nosounder_prelock_40m(ctx->ws, ctx->span_iq40, (int)ESP_SDR_RX_SPAN_MAX,
					  &adj, lead_40m, &sym0, &cfo, &sinr) == 0) {
			*sf0_io = (uint64_t)((int64_t)t0 + llround(sym0 * 6.0));
			*cfo_out = cfo; *gain_out = gain;
			sdr_console_printf("[NOSOUNDER] PRELOCK f=%lu g=%d sinr=%.2f cfo=%.1f\n",
					   (unsigned long)f_khz, gain, (double)sinr, (double)cfo);
			return true;
		}
		if (try_i == 1) { gain = lock_gain(f_khz, 12, ESP_SDR_RATE_40MSPS); vTaskDelay(pdMS_TO_TICKS(8)); }
	}
	*gain_out = gain;
	return false;
}

static float record_bursts_100hz(app_ctx_t *ctx, uint64_t sf0_cyc, uint64_t fcyc, int *n_cap_out)
{
	const uint64_t lead_cyc = (uint64_t)APP_BURST_LEAD_US * 240ULL;
	const uint64_t start_sf0 = advance_cyc(sf0_cyc, fcyc, 960000ULL);
	memset(ctx->burst_ok, 0, NOSOUNDER_N_FRAMES);
	uint64_t t_rec0 = 0ULL, t_rec1 = 0ULL;
	int n_cap = 0;
	for (int k = 0; k < NOSOUNDER_N_FRAMES; k++) {
		const uint64_t target = start_sf0 + (uint64_t)k * fcyc;
		const uint64_t cap_at = target - lead_cyc;
		if (cap_at <= sdr_cycles64() + 18000ULL) { vTaskDelay(pdMS_TO_TICKS(1)); continue; }
		wait_until_near(cap_at);
		struct esp_sdr_rx_burst b = { 0 };
		uint64_t t0 = 0ULL;
		if (esp_sdr_rx_capture_at(ESP_SDR_RATE_40MSPS, NOSOUNDER_BURST_LEN, &b,
					  cap_at, APP_WAIT_US, &t0) == 0 &&
		    b.words && b.count == NOSOUNDER_BURST_LEN) {
			if (n_cap == 0) t_rec0 = t0;
			t_rec1 = t0;
			memcpy(ctx->raw_bursts + (size_t)k * NOSOUNDER_BURST_LEN,
			       b.words, (size_t)NOSOUNDER_BURST_LEN * sizeof(uint32_t));
			ctx->leads[k] = (double)((int64_t)target - (int64_t)t0) / 6.0;
			ctx->burst_ok[k] = 1U;
			n_cap++;
		}
	}
	*n_cap_out = n_cap;
	return (n_cap > 1) ? (float)((double)(t_rec1 - t_rec0) / 240000.0) : 0.0f;
}

static bool run_band(app_ctx_t *ctx, uint32_t f_khz, int out_cnt)
{
	novsa_cell_t cell; uint64_t sf0_cyc = 0ULL; int32_t ppb = 0;
	if (!lock_lte(ctx, f_khz, &cell, &sf0_cyc, &ppb)) return false;
	const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
	float cfo = 0.0f; int gain = 0;
	if (!prelock_band(ctx, f_khz, &cell, &sf0_cyc, fcyc, &cfo, &gain)) {
		sdr_console_printf("[NOSOUNDER] PRELOCK_FAIL f=%lu\n", (unsigned long)f_khz);
		return false;
	}
	int n_cap = 0;
	const float cap_ms = record_bursts_100hz(ctx, sf0_cyc, fcyc, &n_cap);
	nosounder_band_reset(ctx->ws);
	for (int k = 0; k < NOSOUNDER_N_FRAMES; k++) {
		if (!ctx->burst_ok[k]) continue;
		novsa_unpack_words(ctx->raw_bursts + (size_t)k * NOSOUNDER_BURST_LEN,
				   NOSOUNDER_BURST_LEN, ctx->ws->iq_tmp);
		(void)nosounder_ingest_burst(ctx->ws, k, ctx->ws->iq_tmp, NOSOUNDER_BURST_LEN,
					     &cell, ctx->leads[k], cfo, k == 0);
		if ((k & 7) == 7) vTaskDelay(pdMS_TO_TICKS(1));
	}
	nosounder_band_res_t res;
	(void)nosounder_analyze_band(ctx->ws, &cell, f_khz, NOSOUNDER_N_FRAMES, 0.01, &res);
	res.gain = gain; res.corr_ppb = ppb; res.capture_ms = cap_ms;
	char json[4096];
	(void)nosounder_format_band_json(&res, json, (int)sizeof(json));
	sdr_console_printf("[NOSOUNDER] BAND f=%lu cap=%d valid=%d/128 ms=%.1f tau_rms=%.1f bc50=%.2f xpol=%u\n",
			   (unsigned long)f_khz, n_cap, res.n_valid, (double)cap_ms,
			   (double)res.tau_rms_ns, (double)res.bc_50_mhz, (unsigned)res.mimo.xpol_pair_mode);
	sdr_console_printf("NOSOUNDER_BAND_JSON=%s\n", json);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	if (out_cnt > 0) jcat(ctx, ",");
	jcat(ctx, json);
#else
	(void)out_cnt;
#endif
	return true;
}

static bool alloc_ctx(app_ctx_t *ctx)
{
	memset(ctx, 0, sizeof(*ctx));
	ctx->ws = (nosounder_ws_t *)psram_calloc(1U, sizeof(*ctx->ws));
	ctx->raw_bursts = (uint32_t *)psram_calloc((size_t)NOSOUNDER_N_FRAMES * NOSOUNDER_BURST_LEN, sizeof(uint32_t));
	ctx->span_words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t));
	ctx->span_iq40 = (int16_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX * 2U, sizeof(int16_t));
	ctx->leads = (double *)psram_calloc(NOSOUNDER_N_FRAMES, sizeof(double));
	ctx->burst_ok = (uint8_t *)psram_calloc(NOSOUNDER_N_FRAMES, sizeof(uint8_t));
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	ctx->full_json = (char *)psram_calloc(APP_FULL_JSON_SZ, sizeof(char));
	if (!ctx->full_json) return false;
#endif
	return ctx->ws && ctx->raw_bursts && ctx->span_words &&
	       ctx->span_iq40 && ctx->leads && ctx->burst_ok;
}

#if defined(SDR_ENABLE_TX) && SDR_ENABLE_TX
#include <errno.h>
#include <esp_sdr/esp_sdr_tx.h>
#include "softsim_gate.h"
#include "nosounder_bidir.h"

static int sdr_tx_set_gain_gated(const softsim_gate_t *gate, int gain) __attribute__((used));
static int sdr_tx_set_gain_gated(const softsim_gate_t *gate, int gain)
{
    const int rc = softsim_gate_require_tx(gate);
    if (rc != 0) return rc;
    return esp_sdr_tx_set_gain(gain);
}

static void sdr_tx_banner(void)
{
    softsim_gate_t gate = {0};
    const int rc = sdr_tx_set_gain_gated(&gate, 0);
    printf("[SDR-TX] SoftSIM-gated RX/TX variant enabled (unarmed rc=%d; load 130-hex TLV to arm)\n", rc);
}
#endif

void app_main(void)
{
#if defined(SDR_ENABLE_TX) && SDR_ENABLE_TX
    sdr_tx_banner();
#endif

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	wt_ctx_t trial;
	if (!watcher_trial_preflight(&trial)) return;
#else
	esp_err_t err = nvs_flash_init();
	if (err == ESP_ERR_NVS_NO_FREE_PAGES || err == ESP_ERR_NVS_NEW_VERSION_FOUND) {
		(void)nvs_flash_erase();
		(void)nvs_flash_init();
	}
#endif
	sdr_os_init();
	if (esp_sdr_init() != 0) {
		sdr_console_printf("[NOSOUNDER] esp_sdr_init failed\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		watcher_trial_finish(&trial, "nosounder_fw", "nosounder", NULL,
				     "{\"app\":\"nosounder_fw\",\"ok\":false,\"reason\":\"sdr_init\"}");
#endif
		return;
	}
	app_ctx_t ctx;
	if (!alloc_ctx(&ctx)) {
		sdr_console_printf("[NOSOUNDER] OOM\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		watcher_trial_finish(&trial, "nosounder_fw", "nosounder", NULL,
				     "{\"app\":\"nosounder_fw\",\"ok\":false,\"reason\":\"oom\"}");
#endif
		return;
	}
	nosounder_ws_init(ctx.ws);
	vTaskDelay(pdMS_TO_TICKS(1000));
	sdr_console_printf("[NOSOUNDER] v" NOSOUNDER_VERSION " receive-only 100 Hz 4-port MIMO sounder ready\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	jcat(&ctx, "{\"v\":\"" NOSOUNDER_VERSION "\",\"app\":\"nosounder_fw\",\"bands\":[");
#endif
	int bands_ok = 0;
	for (int i = 0; i < 4; i++) {
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		if (watcher_trial_deadline_reached(&trial)) break;
#endif
		if (run_band(&ctx, g_bands[i], bands_ok)) bands_ok++;
	}
	sdr_console_printf("[NOSOUNDER] DONE\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	jcat(&ctx, "]}\n");
	char sum[256];
	(void)snprintf(sum, sizeof(sum),
		       "{\"app\":\"nosounder_fw\",\"v\":\"" NOSOUNDER_VERSION "\",\"seq\":%lu,\"ok\":true,\"bands_ok\":%d,\"reason\":\"done\"}",
		       (unsigned long)trial.seq, bands_ok);
	watcher_trial_finish(&trial, "nosounder_fw", "nosounder", ctx.full_json, sum);
#endif
}
