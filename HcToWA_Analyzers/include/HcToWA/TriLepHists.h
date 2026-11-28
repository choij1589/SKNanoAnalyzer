#ifndef HcToWA_TriLepHists_h
#define HcToWA_TriLepHists_h

// Trilepton histogram set shared by TriLepton and ClosFakeRate (B2G-25-013 PromptAnalyzer /
// ClosFakeRate names and binnings): one definition per variable; each analyzer books the variables it
// fills (TriLepton: all but electrons_2_* in e mu mu / mu mu mu, a subset in e e mu; ClosFakeRate: a
// subset). Vals carries the values of one event; a variable with has[k] = false is not filled.
// electrons_2_{pt,scEta} (2026-11-28): second electron of the e e mu ttZ CR (TriLepton 2E1MU).

#include <AnalyzerFramework/AnalyzerCore.h>

#include <algorithm>
#include <array>
#include <initializer_list>
#include <iterator>
#include <string>
#include <vector>

namespace HcToWATriLep {

enum Var : int {
    kM3l = 0, kPairMass, kPairLowM, kPairHighM, kMu1Pt, kMu2Pt, kMu3Pt, kMu1Eta, kMu2Eta,
    kMu3Eta, kElPt, kElScEta, kNJets, kNBJets, kMET, kZMass, kNonZPt, kNonZEta, kJet1Pt, kJet1Eta,
    kEl2Pt, kEl2ScEta, kNVar
};

struct Def {
    const char *name;
    int bins;
    double lo, hi;
};

inline const Def &Definition(int k) {
    static const Def kDefs[kNVar] = {
        {"trilep_mass", 300, 0., 300.},       {"pair_mass", 200, 0., 200.},
        {"pair_lowM_mass", 200, 0., 200.},    {"pair_highM_mass", 300, 0., 300.},
        {"muons_1_pt", 60, 0., 300.},         {"muons_2_pt", 60, 0., 300.},
        {"muons_3_pt", 60, 0., 300.},         {"muons_1_eta", 48, -2.4, 2.4},
        {"muons_2_eta", 48, -2.4, 2.4},       {"muons_3_eta", 48, -2.4, 2.4},
        {"electrons_1_pt", 60, 0., 300.},     {"electrons_1_scEta", 50, -2.5, 2.5},
        {"jets_size", 15, 0., 15.},           {"bjets_size", 10, 0., 10.},
        {"METv_pt", 60, 0., 300.},            {"ZCand_mass", 200, 0., 200.},
        {"nonZLep_pt", 60, 0., 300.},         {"nonZLep_eta", 50, -2.5, 2.5},
        {"jets_1_pt", 60, 0., 300.},          {"jets_1_eta", 50, -2.5, 2.5},
        {"electrons_2_pt", 60, 0., 300.},     {"electrons_2_scEta", 50, -2.5, 2.5}};
    return kDefs[k];
}

struct Vals {
    float v[kNVar];
    bool has[kNVar];
    void Clear() {
        std::fill(std::begin(v), std::end(v), 0.f);
        std::fill(std::begin(has), std::end(has), false);
    }
    void Set(int k, float x) {
        v[k] = x;
        has[k] = true;
    }
};

struct VarHists {
    std::array<Hist1DHandle, kNVar> h;
    void Book(const AnalyzerCore::HistogramGroup &g, std::initializer_list<int> vars) {
        for (const int k : vars) {
            const Def &d = Definition(k);
            h[k] = g.Book1D(d.name, d.bins, d.lo, d.hi);
        }
    }
    void Book(const AnalyzerCore::HistogramGroup &g, const std::vector<int> &vars) {
        for (const int k : vars) {
            const Def &d = Definition(k);
            h[k] = g.Book1D(d.name, d.bins, d.lo, d.hi);
        }
    }
    void BookAll(const AnalyzerCore::HistogramGroup &g) {
        for (int k = 0; k < kNVar; ++k) {
            const Def &d = Definition(k);
            h[k] = g.Book1D(d.name, d.bins, d.lo, d.hi);
        }
    }
    void Fill(const Vals &x, float w) const {
        for (int k = 0; k < kNVar; ++k)
            if (x.has[k]) h[k].Fill(x.v[k], w);
    }
};

} // namespace HcToWATriLep

#endif
