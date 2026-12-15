#include "inc/root_canvas.hpp"
#include "inc/root_commands.hpp"
#include "inc/root_count.hpp"

#include <TBranch.h>
#include <TClass.h>
#include <TFile.h>
#include <TGlobal.h>
#include <TH1.h>
#include <TKey.h>
#include <TRint.h>
#include <TTree.h>

#include <algorithm>
#include <cstring>
#include <iomanip>
#include <iterator>
#include <map>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <string>

namespace {

// Keep class names for type-specific methods and inspect keys without loading objects.
using DirectoryEntries = std::map<std::string, std::string>;

DirectoryEntries directory_entries(TDirectory* directory, TClass* base)
{
    DirectoryEntries entries;
    if (!directory) return entries;

    TIter objects(directory->GetList());
    while (auto* object = objects()) {
        if (object->InheritsFrom(base))
            entries.emplace(object->GetName(), object->ClassName());
    }

    TIter keys(directory->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(keys())) {
        auto* type = TClass::GetClass(key->GetClassName());
        if (type && type->InheritsFrom(base))
            entries.emplace(key->GetName(), type->GetName());
    }
    return entries;
}

using Names = std::set<std::string>;

Names count_targets(const std::string& prefix)
{
    Names targets;
    const auto leaf = prefix.find_last_of('/') + 1;
    const auto path = prefix.substr(0, leaf);
    TDirectory* directory = gDirectory;
    if (directory && !path.empty()) directory = directory->GetDirectory(path.c_str());
    for (const auto& entry : directory_entries(directory, TH1::Class()))
        targets.insert(path + entry.first);
    for (const auto& entry : directory_entries(directory, TDirectory::Class()))
        targets.insert(path + entry.first + "/");

    if (path.empty()) {
        TIter next(gROOT->GetListOfCanvases());
        while (auto* canvas = static_cast<TCanvas*>(next())) {
            targets.insert(canvas->GetName());
            std::vector<TH1*> drawn;
            vroot::collect_drawn_histograms(*canvas, drawn);
            for (auto* histogram : drawn) targets.insert(histogram->GetName());
        }
    }
    return targets;
}

void collect_branches(TObjArray* branches, Names& names)
{
    TIter next(branches);
    while (auto* branch = static_cast<TBranch*>(next())) {
        names.insert(branch->GetName());
        collect_branches(branch->GetListOfBranches(), names);
    }
}

// Argument positions are zero-based. Options and histogram names use ROOT's
// standard completion; only branch names, formulas and cuts are handled here.
std::optional<std::string> branch_prefix(const std::string& input)
{
    static const std::map<std::string, std::set<int>> branch_arguments{
        {"Draw", {0, 1}}, {"Scan", {0, 1}}, {"Project", {1, 2}},
        {"GetEntries", {0}}, {"CopyTree", {0}}, {"SetAlias", {1}},
        {"GetBranch", {0}}, {"GetLeaf", {0}}, {"SetBranchAddress", {0}},
        {"GetBranchStatus", {0}}, {"SetBranchStatus", {0}},
    };
    static const std::regex tree_call(R"(\btree\s*->\s*(\w+)\s*\()");
    std::smatch call;
    if (!std::regex_search(input, call, tree_call)) return std::nullopt;
    const auto method = branch_arguments.find(call[1].str());
    if (method == branch_arguments.end()) return std::nullopt;

    int argument = 0;
    int depth = 0;
    char quote = 0;
    size_t string_start = 0;
    size_t argument_start = call.position() + call.length();
    for (size_t i = argument_start; i < input.size(); ++i) {
        const char c = input[i];
        if (quote) {
            if (c == '\\') ++i;
            else if (c == quote) quote = 0;
        } else if (c == '"' || c == '\'') {
            quote = c;
            string_start = i;
        } else if (c == '(' || c == '[' || c == '{') {
            ++depth;
        } else if (c == ')' || c == ']' || c == '}') {
            if (depth == 0) return std::nullopt;
            --depth;
        } else if (c == ',' && depth == 0) {
            ++argument;
            argument_start = i + 1;
        }
    }

    if (quote != '"' || !method->second.count(argument) ||
        input.find_first_not_of(" \t", argument_start) != string_start)
        return std::nullopt;

    const auto token = input.find_last_not_of(
        "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.");
    return input.substr(token + 1);
}

// Insert only the missing characters, preserving text to the right of the cursor.
std::optional<int> complete_name(char* buffer, int* cursor, std::ostream& out,
                  const std::string& prefix, const Names& candidates)
{
    const auto first = candidates.lower_bound(prefix);
    auto end = first;
    while (end != candidates.end() && end->compare(0, prefix.size(), prefix) == 0) ++end;
    if (first == end) return std::nullopt;

    const auto& last = *std::prev(end);
    const auto mismatch = std::mismatch(first->begin(), first->end(), last.begin(), last.end());
    const std::string extra(first->begin() + prefix.size(), mismatch.first);
    const auto length = std::strlen(buffer);
    // ROOT's TTabCom uses a 1024-byte line buffer for completion.
    if (!extra.empty() && length + extra.size() < 1024) {
        const int start = *cursor;
        std::memmove(buffer + start + extra.size(), buffer + start, length - start + 1);
        extra.copy(buffer + start, extra.size());
        *cursor += static_cast<int>(extra.size());
        return start;
    }
    if (std::next(first) != end) {
        for (auto it = first; it != end; ++it) out << *it << '\n';
        return -2;
    }
    return -1;
}

std::string histogram_alias(const std::string& name)
{
    if (!name.empty() && name.front() >= '0' && name.front() <= '9')
        return "h_" + name;
    return name;
}

// ROOT prepends source locations to commands passed by its interactive prompt.
std::string command_text(const char* line)
{
    std::string text(line ? line : "");
    if (text.compare(0, 6, "#line ") == 0) {
        const auto newline = text.find('\n');
        if (newline != std::string::npos) text.erase(0, newline + 1);
    }
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

class VRoot : public TRint {
    vroot::CanvasCommands canvas_commands;

public:
    using TRint::TRint;

    Longptr_t ProcessLine(const char* line, Bool_t sync, Int_t* error) override
    {
        const auto text = command_text(line);
        std::istringstream args(text);
        std::string command;
        args >> command;
        if (command == "canvas") {
            canvas_commands.create(args);
            return 0;
        }
        if (command == "delcanvas") {
            canvas_commands.close(args);
            return 0;
        }
        if (command == "count") {
            vroot::count_command(text);
            return 0;
        }
        if (text == "ls") {
            ::ls();
            return 0;
        }
        if (command == "cd") {
            const auto start = text.find_first_not_of(" \t", 2);
            ::cd(start == std::string::npos ? "/" : text.c_str() + start);
            return 0;
        }

        // A bare object name draws it. Explicit member calls keep their original arguments.
        const auto arrow = text.find("->");
        auto identifier = arrow == std::string::npos ? text : text.substr(0, arrow);
        if (arrow == std::string::npos && !identifier.empty() && identifier.back() == ';') {
            identifier.pop_back();
        }
        const auto last = identifier.find_last_not_of(" \t");
        identifier.erase(last == std::string::npos ? 0 : last + 1);
        // Resolve paths relative to the current ROOT directory without changing it.
        TDirectory* directory = gDirectory;
        std::string path;
        const auto slash = identifier.rfind('/');
        if (slash != std::string::npos && identifier.find_first_of(" ()=;\"") == std::string::npos) {
            path = identifier.substr(0, slash + 1);
            directory = directory ? directory->GetDirectory(path.c_str()) : nullptr;
            identifier.erase(0, slash + 1);
        }
        auto objects = directory_entries(directory, TH1::Class());
        for (const auto& entry : directory_entries(directory, TCanvas::Class())) {
            objects.emplace(entry);
        }
        auto hit = objects.find(identifier);
        if (hit == objects.end() && identifier.compare(0, 2, "h_") == 0) {
            hit = objects.find(identifier.substr(2));
            if (hit != objects.end() && histogram_alias(hit->first) != identifier) {
                hit = objects.end();
            }
        }
        const auto operation = arrow == std::string::npos ? "->Draw()" : text.substr(arrow);
        if (hit != objects.end()) {
            if (arrow == std::string::npos) {
                auto* object = directory->Get(hit->first.c_str());
                if (auto* hist = dynamic_cast<TH1*>(object)) {
                    canvas_commands.draw(*hist);
                    return 0;
                }
                if (object) {
                    object->Draw();
                    if (gPad) {
                        gPad->Modified();
                        gPad->Update();
                    }
                    return 0;
                }
                std::cerr << "Cannot load " << identifier << '\n';
                return 0;
            }
            std::ostringstream expression;
            expression << "gDirectory->Get<" << hit->second << ">("
                       << std::quoted(path + hit->first) << ")" << operation;
            return TRint::ProcessLine(expression.str().c_str(), sync, error);
        }
        if (!path.empty()) return TRint::ProcessLine(line, sync, error);
        if (auto* canvas = gROOT->GetListOfCanvases()->FindObject(identifier.c_str())) {
            std::ostringstream expression;
            expression << "static_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("
                       << std::quoted(canvas->GetName()) << "))" << operation;
            return TRint::ProcessLine(expression.str().c_str(), sync, error);
        }
        // Interpreter variable names may differ from the histogram's ROOT object name.
        if (arrow == std::string::npos
            && std::regex_match(identifier, std::regex("[A-Za-z_][A-Za-z_0-9]*"))) {
            if (auto* variable = gROOT->GetGlobal(identifier.c_str(), true)) {
                std::string type_name = variable->GetFullTypeName();
                const bool pointer = type_name.find('*') != std::string::npos;
                type_name.erase(std::remove(type_name.begin(), type_name.end(), '*'), type_name.end());
                type_name.erase(std::remove(type_name.begin(), type_name.end(), ' '), type_name.end());
                auto* type = TClass::GetClass(type_name.c_str());
                if (type && type->InheritsFrom(TH1::Class())) {
                    // Let Cling resolve the variable, even when its name differs from GetName().
                    const auto address = pointer ? identifier : "&" + identifier;
                    const auto expression = "reinterpret_cast<Longptr_t>(static_cast<TH1*>(" + address + "));";
                    auto* hist = reinterpret_cast<TH1*>(TRint::ProcessLine(expression.c_str(), true, error));
                    if (hist) canvas_commands.draw(*hist);
                    return 0;
                }
                if (type && type->InheritsFrom(TCanvas::Class())) {
                    const auto expression = pointer
                        ? "if (" + identifier + ") " + identifier + "->Draw();"
                        : identifier + ".Draw();";
                    return TRint::ProcessLine(expression.c_str(), sync, error);
                }
            }
        }
        return TRint::ProcessLine(line, sync, error);
    }

    Int_t TabCompletionHook(char* buffer, int* cursor, std::ostream& out) override
    {
        if (*cursor < 0 || static_cast<size_t>(*cursor) > std::strlen(buffer)) return -1;
        const std::string input(buffer, *cursor);
        std::smatch match;
        Names names;

        static const std::regex canvas_target(R"re(^\s*delcanvas\s+(?:"([^"]*)|([^"\s]*))$)re");
        if (std::regex_match(input, match, canvas_target)) {
            const auto prefix = match[1].matched ? match[1].str() : match[2].str();
            TIter next(gROOT->GetListOfCanvases());
            while (auto* canvas = next()) names.insert(canvas->GetName());
            return complete_name(buffer, cursor, out, prefix, names).value_or(-1);
        }

        // A quoted target can contain spaces. Stop completing once the axis starts.
        static const std::regex count_target(R"re(^\s*count\s+(?:"([^"]*)|([^"\s]*))$)re");
        if (std::regex_match(input, match, count_target)) {
            const auto prefix = match[1].matched ? match[1].str() : match[2].str();
            return complete_name(buffer, cursor, out, prefix, count_targets(prefix)).value_or(-1);
        }

        static const std::regex cd_command(R"(^\s*cd\s+(.*)$)");
        if (std::regex_match(input, match, cd_command)) {
            const std::string path = match[1];
            const auto leaf = path.find_last_of('/') + 1;
            TDirectory* directory = gDirectory;
            if (directory && leaf > 0) {
                directory = directory->GetDirectory(path.substr(0, leaf).c_str());
            }
            for (const auto& entry : directory_entries(directory, TDirectory::Class()))
                names.insert(entry.first);
            return complete_name(buffer, cursor, out, path.substr(leaf), names).value_or(-1);
        }

        if (const auto prefix = branch_prefix(input)) {
            TDirectory* directory = gDirectory;
            TTree* tree = directory ? directory->Get<TTree>("tree") : nullptr;
            if (!tree && directory && directory->GetFile())
                tree = directory->GetFile()->Get<TTree>("tree");
            if (tree) collect_branches(tree->GetListOfBranches(), names);
            return complete_name(buffer, cursor, out, *prefix, names).value_or(-1);
        }

        // Complete methods for directory objects, including unloaded file keys.
        static const std::regex member_call(R"(^\s*([^\s()<>;"]+)\s*->\s*([A-Za-z_][A-Za-z_0-9]*)?$)");
        if (std::regex_match(input, match, member_call)) {
            const std::string identifier = match[1];
            const std::string prefix = match[2];
            TClass* type = nullptr;
            for (auto* base : {TH1::Class(), TTree::Class(), TCanvas::Class()}) {
                const auto objects = directory_entries(gDirectory, base);
                for (const auto& entry : objects) {
                    if (entry.first == identifier
                        || (base == TH1::Class() && histogram_alias(entry.first) == identifier)) {
                        type = TClass::GetClass(entry.second.c_str());
                        break;
                    }
                }
                if (type) break;
            }
            if (!type) {
                if (auto* canvas = gROOT->GetListOfCanvases()->FindObject(identifier.c_str())) {
                    type = canvas->IsA();
                }
            }
            if (type) {
                TIter methods(type->GetListOfAllPublicMethods());
                while (auto* method = methods()) {
                    const std::string name = method->GetName();
                    if (name.find_first_not_of(
                            "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_")
                        == std::string::npos) {
                        names.insert(name + "(");
                    }
                }
                if (const auto result = complete_name(buffer, cursor, out, prefix, names)) {
                    return *result;
                }
            }
        }

        static const std::regex first_word(R"(^\s*([^\s()<>;"]+)$)");
        if (input.size() == std::strlen(buffer) && std::regex_match(input, match, first_word)) {
            const std::string prefix = match[1];

            for (const auto& entry : directory_entries(gDirectory, TH1::Class()))
                names.insert(histogram_alias(entry.first));
            for (const auto& entry : directory_entries(gDirectory, TTree::Class()))
                names.insert(entry.first);

            for (const auto& entry : directory_entries(gDirectory, TCanvas::Class()))
                names.insert(entry.first);
            TIter canvases(gROOT->GetListOfCanvases());
            while (auto* canvas = canvases()) names.insert(canvas->GetName());

            // A second Tab after completing an object name inserts its member-access arrow.
            Names member_targets;
            for (const auto& name : names) {
                if (prefix == name || prefix == name + "-") {
                    member_targets.insert(name + "->");
                }
            }
            if (!member_targets.empty()) {
                return complete_name(buffer, cursor, out, prefix, member_targets).value_or(-1);
            }

            names.insert({"canvas ", "cd ", "count ", "delcanvas ", "ls"});
            // An exact local match is handled even when it needs no more characters.
            if (const auto result = complete_name(buffer, cursor, out, prefix, names))
                return *result;
        }
        return TRint::TabCompletionHook(buffer, cursor, out);
    }
};

} // namespace

int main(int argc, char** argv)
{
    VRoot application("Rint", &argc, argv);
    application.Run();
    return 0;
}
