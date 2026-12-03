#include "../inc/online_launcher.hpp"

// .x old/online_legacy.C(79, false, 5955)
// Set build_events to true to build coincidence events.
void online_legacy(int run_number = 20, bool build_events = false, int port = 5955,
            const char* output_path = "", const char* bind_address = "", int verbose_level = 0)
{
    ana_online::run(run_number, build_events, port, output_path, bind_address, verbose_level, false);
}

// .x old/online_legacy.C("follow", true, 5955)
void online_legacy(const char* mode, bool build_events = false, int port = 5955,
            const char* wave_directory = "../rawdata/wave", const char* bind_address = "")
{
    ana_online::follow(mode, build_events, port, wave_directory, bind_address);
}
