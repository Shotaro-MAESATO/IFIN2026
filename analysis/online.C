#include "inc/online_launcher.hpp"

// Alpha identification uses per-channel cuts from argument 8:
// .x online.C(184,true,5955,"","",0,false,"cutg/amax_cuts_run0184.root")
// .x online.C("follow",true,5955,"","","cutg/amax_cuts_run0184.root")
// Missing cuts reject the particle; empty cut filename gives no alpha acceptance.
// Numbered runs write a ROOT file. Argument 2 selects singles (false) or built events (true).
// .x online.C(66, true, 5955)                   // Omit waveform branches (default).
// .x online.C(66, true, 5955, "", "", 0, true)  // Save original Si and ref waveforms.
// .x online.C(66, true, 5955, "", "", 1, true)  // Also save processed waveforms.
// Empty arguments 4 and 5 use the default output path and server address.
// Argument 7 controls waveform storage. CFD and other waveform analyses run either way.
void online(int run_number = 20, bool build_events = false, int port = 5955,
            const char* output_path = "", const char* bind_address = "", int verbose_level = 0, bool save_waveforms = false, const char* alpha_cuts = "")
{
    ana_online::run(run_number, build_events, port, output_path, bind_address, verbose_level, true, save_waveforms, alpha_cuts);
}

// Follow updates live histograms without writing a ROOT file.
// .x online.C("follow", true, 5955)
void online(const char* mode, bool build_events = false, int port = 5955,
            const char* wave_directory = "", const char* bind_address = "", const char* alpha_cuts = "")
{
    ana_online::follow(mode, build_events, port, wave_directory, bind_address, alpha_cuts);
}
