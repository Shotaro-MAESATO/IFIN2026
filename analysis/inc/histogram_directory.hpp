#pragma once

#include <TDirectory.h>

#include <sstream>
#include <stdexcept>
#include <string>

namespace ana {

inline TDirectory& histogram_directory(TDirectory& root, const std::string& path)
{
    auto* directory = &root;
    std::istringstream components(path);
    std::string name;
    while (std::getline(components, name, '/')) {
        auto* child = directory->GetDirectory(name.c_str());
        if (!child) child = directory->mkdir(name.c_str());
        if (!child) throw std::runtime_error("Cannot create histogram directory: " + path);
        directory = child;
    }
    return *directory;
}

}
