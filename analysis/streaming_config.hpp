#pragma once

#include <cstddef>

namespace ana::streaming_config {

// Use the output disk by default. Override with IFIN_WAVEFORM_TMPDIR if needed.
// Empty uses the runtime output_path from analysis.toml.
inline constexpr const char* waveform_temp_directory = "";

// Payloads in the reorder buffer live in temporary files, released after consumption.
inline constexpr std::size_t waveform_block_bytes = 64 * 1024 * 1024;

// Fail with a diagnostic before an unexpectedly high rate exhausts RAM.
// This counts both queued and pending signals. Increase only with sufficient RAM.
inline constexpr std::size_t max_buffered_signals = 10000000;
inline constexpr std::size_t alignment_samples_per_module = 20000;
inline constexpr std::size_t max_alignment_pairs = 1000000;
inline constexpr std::size_t max_event_signals = 10000;
inline constexpr std::size_t max_event_waveform_bytes = 64 * 1024 * 1024;

// Output basket limits are independent of total run size.
inline constexpr long long output_flush_entries = 1000;
inline constexpr long long output_flush_bytes = 16 * 1024 * 1024;
inline constexpr long long output_virtual_bytes = 64 * 1024 * 1024;

static_assert(waveform_block_bytes > 0 && max_buffered_signals > 0);
static_assert(alignment_samples_per_module >= 4 && max_alignment_pairs > 0);
static_assert(output_flush_entries > 0 && output_flush_bytes > 0);

} // namespace ana::streaming_config
