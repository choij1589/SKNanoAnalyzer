#include <HcToWA/GetSignalSumW.h>

#include <iostream>
#include <string>

namespace {
const char *kArrName[GetSignalSumW::kNArrays] = {"LHEScaleWeight", "LHEPdfWeight", "PSWeight"};
}

GetSignalSumW::GetSignalSumW() {}
GetSignalSumW::~GetSignalSumW() {}

void GetSignalSumW::initializeAnalyzer() {
    if (IsDATA) throw SKNano::ConfigError("[GetSignalSumW] simulation only");
    const auto g = Hists();
    hSumW_ = g.Book1D("sumW", 1, 0., 1.);
    hNEvents_ = g.Book1D("nEvents", 1, 0., 1.);
    cout << "[GetSignalSumW] sample " << MCSample << endl;
}

void GetSignalSumW::executeEvent() {
    const double gw = genWeight;
    const std::array<std::size_t, kNArrays> n = {LHEScaleWeight.size(), LHEPdfWeight.size(), PSWeight.size()};
    if (!booked_) {
        const auto g = Hists();
        for (int a = 0; a < kNArrays; ++a) {
            n_[a] = n[a];
            if (n[a] > 0)
                hArr_[a] = g.Book1D(std::string("sumW_") + kArrName[a], static_cast<int>(n[a]), 0.,
                                    static_cast<double>(n[a]));
            cout << "[GetSignalSumW] " << kArrName[a] << ": " << n[a] << " entries" << endl;
        }
        booked_ = true;
    }
    hSumW_.Fill(0.5, gw);
    hNEvents_.Fill(0.5, 1.);
    for (int a = 0; a < kNArrays; ++a) {
        if (n[a] != n_[a])
            throw SKNano::LogicError("[GetSignalSumW] " + std::string(kArrName[a]) + " length changed from " +
                                     std::to_string(n_[a]) + " to " + std::to_string(n[a]));
        for (std::size_t i = 0; i < n[a]; ++i) {
            const double f = a == kScale ? LHEScaleWeight[i] : (a == kPdf ? LHEPdfWeight[i] : PSWeight[i]);
            hArr_[a].Fill(static_cast<double>(i) + 0.5, gw * f);
        }
    }
}
