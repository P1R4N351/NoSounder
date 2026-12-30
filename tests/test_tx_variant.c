/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Host verification for SoftSIM-gated RX/TX variant (synthetic dummy TLV only). */
#include <errno.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "softsim_gate.h"
#include "nosounder_bidir.h"

static const char DUMMY_TLV[] =
    "0112080910101000000010"
    "021498000000000000000001"
    "032011111111111111111111111111111111"
    "042022222222222222222222222222222222"
    "050400000000";

static int g_fails;
static void chk(bool ok, const char *msg)
{
    printf("  %-56s %s\n", msg, ok ? "ok" : "FAIL");
    if (!ok) g_fails++;
}
static bool nearf(float a, float b, float tol) { return fabsf(a - b) <= tol; }

int main(void)
{

    softsim_gate_t g = {0};
    nosounder_bidir_t bd = {0};
    chk(nosounder_bidir_anchor(&g, 24, 1937.5f, 1857.5f, &bd) == -EACCES, "unarmed gate rejects anchor");
    chk(softsim_gate_load_hex(&g, DUMMY_TLV, sizeof(DUMMY_TLV) - 1U) == 0, "valid dummy TLV arms gate");
    chk(nosounder_bidir_anchor(&g, 24, 1937.5f, 1857.5f, &bd) == 0, "Band 2 FDD anchor accepted");
    chk(nearf(bd.tau0_ns, 6250.0f, 1.0f), "TA=24 -> 6250 ns one-way delay");
    chk(nearf(bd.doppler_scale_ul_over_dl, 1857.5f / 1937.5f, 1e-4f), "UL/DL Doppler ratio exact");
    softsim_gate_clear(&g);
    chk(nosounder_bidir_anchor(&g, 24, 1937.5f, 1857.5f, &bd) == -EACCES, "clear disarms gate");
    printf("NoSounder_TX_VARIANT_TEST fails=%d\n", g_fails);
    return g_fails ? 1 : 0;
}
