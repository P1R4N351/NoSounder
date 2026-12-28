/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.0.0: Host verification CLI for independent NumPy cross-check. */
#include "nosounder.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int cmd_analyze(int argc, char **argv)
{
	if (argc < 10) return 2;
	const char *path = argv[2];
	const int n_frames = atoi(argv[3]);
	novsa_cell_t cell;
	memset(&cell, 0, sizeof(cell));
	cell.ok = true;
	cell.pci = atoi(argv[4]);
	cell.nprb = atoi(argv[5]);
	cell.ports = atoi(argv[6]);
	const double lead_40m = atof(argv[7]);
	const float cfo_hz = (float)atof(argv[8]);
	const double frame_dt_s = atof(argv[9]);
	if (n_frames < 16 || n_frames > NOSOUNDER_N_FRAMES) return 2;
	FILE *fp = fopen(path, "rb");
	if (!fp) return 3;
	nosounder_ws_t *ws = (nosounder_ws_t *)calloc(1U, sizeof(*ws));
	if (!ws) { (void)fclose(fp); return 3; }
	nosounder_ws_init(ws);
	const size_t n_iq = (size_t)NOSOUNDER_BURST_LEN * 2U;
	for (int k = 0; k < n_frames; k++) {
		const size_t got = fread(ws->iq_tmp, sizeof(int16_t), n_iq, fp);
		if (got < n_iq) break;
		(void)nosounder_ingest_burst(ws, k, ws->iq_tmp, NOSOUNDER_BURST_LEN,
					     &cell, lead_40m, cfo_hz, k == 0);
	}
	(void)fclose(fp);
	nosounder_band_res_t res;
	(void)nosounder_analyze_band(ws, &cell, 2120000U, n_frames, frame_dt_s, &res);
	char json[4096];
	(void)nosounder_format_band_json(&res, json, (int)sizeof(json));
	printf("%s\n", json);
	free(ws);
	return 0;
}

int main(int argc, char **argv)
{
	if (argc >= 2 && strcmp(argv[1], "--analyze") == 0) return cmd_analyze(argc, argv);
	return 2;
}
