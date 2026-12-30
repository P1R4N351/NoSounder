/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.1.0: anchor Bello WSSUS Delay-Doppler PDP to physical tau0 (0 B .data/.bss). */
#include "nosounder_bidir.h"

#include <errno.h>
#include <math.h>

int nosounder_bidir_anchor(const softsim_gate_t *g, uint16_t rar_ta,
			   float dl_mhz, float ul_mhz,
			   nosounder_bidir_t *out)
{
	const int rc = softsim_gate_require_tx(g);
	if (rc != 0) return rc;
	if (!out || rar_ta > 1282U || !isfinite(dl_mhz) || !isfinite(ul_mhz) ||
	    dl_mhz <= 0.0f || ul_mhz <= 0.0f) {
		return -EINVAL;
	}
	out->tau0_ns = (float)rar_ta * 260.416667f;
	out->baseline_m = softsim_ta_to_range_m(rar_ta);
	out->dl_mhz = dl_mhz;
	out->ul_mhz = ul_mhz;
	out->doppler_scale_ul_over_dl = ul_mhz / dl_mhz;
	return 0;
}
