#pragma once

#include <TDirectory.h>
#include <iostream>

// Paths are relative to the current ROOT directory. Use "/" for the file root.
inline void cd(const char* path = "/")
{
    if (!gDirectory || !gDirectory->cd(path)) {
        std::cerr << "Cannot enter ROOT directory: " << path << '\n';
    }
}

inline void ls()
{
    if (gDirectory) gDirectory->ls();
}
