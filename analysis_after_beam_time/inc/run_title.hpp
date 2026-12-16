#pragma once

#include <TH1.h>
#include <iomanip>
#include <sstream>
#include <string>
#include <string_view>

namespace ana {

// Only the display title changes. ROOT keys and axis titles stay unchanged.
class RunTitle {
public:
    RunTitle() = default;

    explicit RunTitle(int run)
    {
        if (run < 0) return;
        std::ostringstream text;
        text << "RUN" << std::setfill('0') << std::setw(4) << run << ": ";
        prefix = text.str();
    }

    void set(TH1& histogram, const char* text) const
    {
        histogram.SetTitle((prefix + text).c_str());
    }

    void operator()(TH1& histogram) const
    {
        const std::string_view title = histogram.GetTitle();
        if (!prefix.empty() && title.substr(0, prefix.size()) != prefix)
            set(histogram, histogram.GetTitle());
    }

    void operator()(std::string_view, TH1& histogram) const
    {
        (*this)(histogram);
    }

private:
    std::string prefix;
};

} // namespace ana
