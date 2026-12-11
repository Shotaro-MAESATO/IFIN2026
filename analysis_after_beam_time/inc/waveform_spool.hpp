#pragma once

#include "../streaming_config.hpp"
#include "../analysis_config.hpp"

#include <RtypesCore.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace ana {

// Shared block ownership keeps queued waveforms readable after their input file closes.
class WaveformBlock {
public:
    explicit WaveformBlock(const std::filesystem::path& path)
        : path(path), stream(path, std::ios::in | std::ios::out | std::ios::binary | std::ios::trunc)
    {
        if (!stream) throw std::runtime_error("Cannot create waveform spool: " + path.string());
    }

    ~WaveformBlock()
    {
        stream.close();
        std::error_code error;
        std::filesystem::remove(path, error);
    }

    std::size_t append(const std::vector<Short_t>& waveform)
    {
        const auto offset = bytes;
        stream.clear();
        stream.seekp(0, std::ios::end);
        stream.write(reinterpret_cast<const char*>(waveform.data()), waveform.size() * sizeof(Short_t));
        if (!stream) throw std::runtime_error("Waveform spool write failed; check temporary disk space");
        bytes += waveform.size() * sizeof(Short_t);
        return offset;
    }

    std::vector<Short_t> read(std::size_t offset, std::size_t count)
    {
        std::vector<Short_t> waveform(count);
        stream.flush();
        if (!stream) throw std::runtime_error("Waveform spool flush failed; check temporary disk space");
        stream.clear();
        stream.seekg(offset);
        stream.read(reinterpret_cast<char*>(waveform.data()), count * sizeof(Short_t));
        if (!stream) throw std::runtime_error("Cannot read buffered waveform");
        return waveform;
    }

    std::size_t size_bytes() const { return bytes; }

private:
    std::filesystem::path path;
    std::fstream stream;
    std::size_t bytes = 0;
};

struct BufferedWaveform {
    std::shared_ptr<WaveformBlock> block;
    std::size_t offset = 0;
    std::size_t count = 0;

    std::vector<Short_t> read() const
    {
        return block ? block->read(offset, count) : std::vector<Short_t>{};
    }
};

class WaveformSpool {
public:
    WaveformSpool() = default;
    WaveformSpool(const WaveformSpool&) = delete;
    WaveformSpool& operator=(const WaveformSpool&) = delete;

    ~WaveformSpool()
    {
        current.reset();
        std::error_code error;
        if (!directory.empty()) std::filesystem::remove_all(directory, error);
    }

    BufferedWaveform store(const std::vector<Short_t>& waveform)
    {
        if (waveform.empty()) return {};
        if (directory.empty()) {
            const auto* override_path = std::getenv("IFIN_WAVEFORM_TMPDIR");
            std::filesystem::path base = analysis_config::output_path;
            if (*streaming_config::waveform_temp_directory) base = streaming_config::waveform_temp_directory;
            if (override_path && *override_path) base = override_path;
            base = std::filesystem::absolute(base);
            std::filesystem::create_directories(base);
            auto pattern = (base / ".ifin-waveforms.XXXXXX").string();
            const auto* path = mkdtemp(pattern.data());
            if (!path) throw std::runtime_error("Cannot create temporary waveform directory");
            directory = path;
        }
        const auto bytes = waveform.size() * sizeof(Short_t);
        if (!current || current->size_bytes() + bytes > streaming_config::waveform_block_bytes) {
            current = std::make_shared<WaveformBlock>(directory / (std::to_string(next_block++) + ".bin"));
        }
        return {current, current->append(waveform), waveform.size()};
    }

    void finish()
    {
        current.reset();
        std::error_code error;
        if (!directory.empty() && std::filesystem::remove(directory, error)) directory.clear();
    }

private:
    std::filesystem::path directory;
    std::shared_ptr<WaveformBlock> current;
    std::size_t next_block = 0;
};

} // namespace ana
