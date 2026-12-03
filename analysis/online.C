#include "inc/online_launcher.hpp"

// .x online.C(79, false, 5955)
// Set build_events to true to build coincidence events.
void online(int run_number = 20, bool build_events = false, int port = 5955,
            const char* output_path = "", const char* bind_address = "", int verbose_level = 0, bool save_waveforms = false)
{
    ana_online::run(run_number, build_events, port, output_path, bind_address, verbose_level, true, save_waveforms);
}

// .x online.C("follow", true, 5955)
void online(const char* mode, bool build_events = false, int port = 5955,
            const char* wave_directory = "", const char* bind_address = "")
{
    ana_online::follow(mode, build_events, port, wave_directory, bind_address);
}
