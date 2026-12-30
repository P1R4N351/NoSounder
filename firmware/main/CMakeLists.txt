idf_component_register(
    SRCS "app_main.c"
         "../../src/nosounder_bidir.c"
         "../../src/softsim_gate.c"
         "watcher_trial.c"
         "../../src/novsa_dsp.c"
         "../../src/novsa_sync.c"
         "../../src/nosounder_phy.c"
         "../../src/nosounder_chan.c"
    INCLUDE_DIRS "." "../../include"
    REQUIRES esp_sdr nvs_flash app_update esp_partition esp_timer
             esp_driver_gpio esp_driver_spi esp_driver_i2c
             esp_driver_sdspi sdmmc fatfs esp_app_format
)
target_compile_options(${COMPONENT_LIB} PRIVATE -Wall -Wextra -Werror)
