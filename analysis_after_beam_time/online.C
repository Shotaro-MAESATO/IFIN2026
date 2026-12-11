#include "inc/online_launcher.hpp"

// Numbered runs display live histograms without creating an output ROOT file.
// Argument 2 selects singles (false) or built events (true).
// .x online.C(178, true, 2929)
// Legacy output and waveform-storage arguments are accepted for compatibility.
void online(int run_number = 20, bool build_events = false, int port = 5955,
            const char* output_path = "", const char* bind_address = "", int verbose_level = 0, bool save_waveforms = false)
{
    ana_online::run(run_number, build_events, port, output_path, bind_address, verbose_level, true, save_waveforms);
}

// Follow updates live histograms without writing a ROOT file.
// A higher run number preempts the active file; histograms and run buffers reset.
// An unfinished new split is selected immediately and read once completed.
// .x online.C("follow", true, 5955)
void online(const char* mode, bool build_events = false, int port = 5955,
            const char* wave_directory = "", const char* bind_address = "")
{
    ana_online::follow(mode, build_events, port, wave_directory, bind_address);
}
