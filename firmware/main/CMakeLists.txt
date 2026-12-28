idf_component_register(
    SRCS "app_main.c"
         "../../src/novsa_dsp.c"
         "../../src/novsa_sync.c"
         "../../src/nosounder_phy.c"
         "../../src/nosounder_chan.c"
    INCLUDE_DIRS "." "../../include"
    REQUIRES esp_sdr nvs_flash
)
target_compile_options(${COMPONENT_LIB} PRIVATE -Wall -Wextra -Werror)
