/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoSounder v1.1.0: opt-in SoftSIM-gated absolute delay & FDD UL/DL reciprocity anchor. */
#ifndef NOSOUNDER_BIDIR_H_
#define NOSOUNDER_BIDIR_H_

#include <stdint.h>
#include "softsim_gate.h"

typedef struct {
	float tau0_ns;
	float baseline_m;
	float dl_mhz;
	float ul_mhz;
	float doppler_scale_ul_over_dl;
} nosounder_bidir_t;

int nosounder_bidir_anchor(const softsim_gate_t *g, uint16_t rar_ta,
			   float dl_mhz, float ul_mhz,
			   nosounder_bidir_t *out);

#endif /* NOSOUNDER_BIDIR_H_ */
