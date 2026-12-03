#pragma once

#include <TFile.h>

#include <filesystem>
#include <map>
#include <memory>
#include <regex>
#include <string>
#include <utility>

namespace ana {

using Split = std::pair<int, int>;
using Catalog = std::map<Split, std::filesystem::path>;

inline std::filesystem::path default_wave_directory()
{
    // Gant keeps wave splits beside the checkout and merged runs in analysis/data.
    const std::filesystem::path gant_directory = "../rawdata/wave";
    if (std::filesystem::is_directory(gant_directory)) return gant_directory;
    return "data";
}

inline Catalog find_splits(const std::filesystem::path& directory)
{
    static const std::regex pattern(R"(^run([0-9]{4})_([0-9]{4,})_IFIN2026_wave\.root$)");
    Catalog files;
    for (const auto& file : std::filesystem::directory_iterator(directory)) {
        const auto name = file.path().filename().string();
        std::smatch match;
        if (std::regex_match(name, match, pattern) && file.is_regular_file()) {
            files.emplace(Split{std::stoi(match[1]), std::stoi(match[2])}, file.path());
        }
    }
    return files;
}

// Require the final ROOT free-list record and the matching on-disk file length.
// Never recover an unfinished file by scanning baskets on the DAQ machine.
inline std::unique_ptr<TFile> open_completed(const std::filesystem::path& path)
{
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
    if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered)
        || file->GetSeekFree() <= 0 || file->GetEND() != file->GetSize()) {
        return nullptr;
    }
    return file;
}

} // namespace ana
