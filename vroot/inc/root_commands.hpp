#pragma once

#include <TDirectory.h>
#include <TKey.h>
#include <iostream>
#include <set>
#include <string>

// Paths are relative to the current ROOT directory. Use "/" for the file root.
inline void cd(const char* path = "/")
{
    if (!gDirectory || !gDirectory->cd(path)) {
        std::cerr << "Cannot enter ROOT directory: " << path << '\n';
    }
}

inline void ls()
{
    if (!gDirectory) return;
    gDirectory->pwd();

    // List immediate entries. Calling ls() on a loaded directory expands it.
    std::set<std::string> saved_names;
    TIter keys(gDirectory->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(keys())) {
        saved_names.insert(key->GetName());
        key->ls();
    }

    TIter objects(gDirectory->GetList());
    while (auto* object = objects()) {
        if (saved_names.count(object->GetName())) continue;
        std::cout << " OBJ: " << object->ClassName() << '\t'
                  << object->GetName() << '\t' << object->GetTitle() << '\n';
    }
}
