#ifndef HcToWA_TnPCommon_h
#define HcToWA_TnPCommon_h

// Pieces shared by MuonTnPProducer and ElectronTnPProducer (ChargedHiggsAnalysisV4 PLAN_LeptonID;
// consolidated 2026-11-28, PLAN_Optimization): the event and MC-weight fields, the generator matching
// and its fields, the TnP/* counting histograms, and the dR / dphi of the framework (SKNano::Geometry:
// the same values as the earlier local single-fold copies for phi in (-pi, pi]).

#include <AnalyzerFramework/AnalyzerCore.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace HcToWATnP {

using SKNano::Geometry::DeltaPhi;
using SKNano::Geometry::DeltaR;

// Event-level fields (RNTuple names: run, lumi, event, nPV, nPVsGood, rho, PuppiMET_pt, PuppiMET_phi;
// MC: nTrueInt, genWeight, PUweight, PUweight_up, PUweight_down, weight).
struct EventFields {
    unsigned int run = 0, lumi = 0;
    ULong64_t event = 0;
    int nPV = 0, nPVsGood = 0;
    float rho = 0.f, puppiMET_pt = 0.f, puppiMET_phi = 0.f;
    float nTrueInt = 0.f, genWeight = 1.f, PUweight = 1.f, PUweight_up = 1.f, PUweight_down = 1.f, weight = 1.f;
};

// Generator-matching fields (MC).
struct GenFields {
    bool tag_gen_matched = false, probe_gen_matched = false, pair_gen_matched = false;
    float pair_gen_mass = -999.f;
    float tag_gen_pt = -999.f, tag_gen_eta = -999.f, tag_gen_phi = -999.f, tag_gen_dR = -999.f,
          tag_gen_reldpt = -999.f;
    float probe_gen_pt = -999.f, probe_gen_eta = -999.f, probe_gen_phi = -999.f, probe_gen_dR = -999.f,
          probe_gen_reldpt = -999.f;
};

inline void BindEventFields(AnalyzerCore::RNTupleHandle &out, EventFields &r, bool mc) {
    out.Field("run", r.run).Field("lumi", r.lumi).Field("event", r.event)
        .Field("nPV", r.nPV).Field("nPVsGood", r.nPVsGood).Field("rho", r.rho)
        .Field("PuppiMET_pt", r.puppiMET_pt).Field("PuppiMET_phi", r.puppiMET_phi);
    if (mc) {
        out.Field("nTrueInt", r.nTrueInt).Field("genWeight", r.genWeight)
            .Field("PUweight", r.PUweight).Field("PUweight_up", r.PUweight_up)
            .Field("PUweight_down", r.PUweight_down).Field("weight", r.weight);
    }
}

inline void BindGenFields(AnalyzerCore::RNTupleHandle &out, GenFields &r) {
    out.Field("tag_gen_matched", r.tag_gen_matched).Field("probe_gen_matched", r.probe_gen_matched)
        .Field("pair_gen_matched", r.pair_gen_matched).Field("pair_gen_mass", r.pair_gen_mass)
        .Field("tag_gen_pt", r.tag_gen_pt).Field("tag_gen_eta", r.tag_gen_eta)
        .Field("tag_gen_phi", r.tag_gen_phi).Field("tag_gen_dR", r.tag_gen_dR)
        .Field("tag_gen_reldpt", r.tag_gen_reldpt)
        .Field("probe_gen_pt", r.probe_gen_pt).Field("probe_gen_eta", r.probe_gen_eta)
        .Field("probe_gen_phi", r.probe_gen_phi).Field("probe_gen_dR", r.probe_gen_dR)
        .Field("probe_gen_reldpt", r.probe_gen_reldpt);
}

// MC weights; weight = genWeight x PUweight x sumSign / sumW (normalised to <|w|> ~ 1)
inline void SetMCWeights(EventFields &r, float nTrueInt, float genWeight, float pu, float puUp, float puDown,
                         float wNorm) {
    r.nTrueInt = nTrueInt;
    r.genWeight = genWeight;
    r.PUweight = pu;
    r.PUweight_up = puUp;
    r.PUweight_down = puDown;
    r.weight = r.genWeight * r.PUweight * wNorm;
}

// TnP/cutflow (0 all, 1 event filters, 2 HLT, 3 >= 1 tag, 4 >= 1 pair), nTags, nProbeCandidates, nPairs
struct CountHists {
    Hist1DHandle cutflow, nTags, nProbes, nPairs;
    void Book(const AnalyzerCore::HistogramGroup &g) {
        cutflow = g.Book1D("cutflow", 5, 0., 5.);
        nTags = g.Book1D("nTags", 10, 0., 10.);
        nProbes = g.Book1D("nProbeCandidates", 10, 0., 10.);
        nPairs = g.Book1D("nPairs", 10, 0., 10.);
    }
};

// Prompt status-1 generator leptons of |pdgId| absPdg, leading first, each matched to the unmatched
// reconstructed lepton within dR < maxDR with the smallest relative raw-pT difference. Returns the
// generator index per reconstructed lepton (-1: none).
template <typename Reco>
std::vector<int> MatchGen(const GenViewCollection &gens, int absPdg, const Reco &reco,
                          const std::vector<float> &ptRaw, float maxDR) {
    const std::size_t n = reco.size();
    std::vector<int> genOf(n, -1);
    std::vector<std::size_t> gl;
    for (std::size_t k = 0; k < gens.size(); ++k) {
        const auto g = gens[k];
        if (std::abs(g.PdgId()) != absPdg || g.Status() != 1 || !g.isPrompt()) continue;
        gl.push_back(k);
    }
    std::sort(gl.begin(), gl.end(), [&](std::size_t a, std::size_t b) { return gens[a].Pt() > gens[b].Pt(); });
    for (const auto k : gl) {
        const auto g = gens[k];
        float best = 1e9f;
        int bi = -1;
        for (std::size_t i = 0; i < n; ++i) {
            if (genOf[i] >= 0) continue;
            if (!(DeltaR(g.Eta(), g.Phi(), reco[i].Eta(), reco[i].Phi()) < maxDR)) continue;
            const float d = std::fabs((ptRaw[i] - g.Pt()) / g.Pt());
            if (d < best) { best = d; bi = static_cast<int>(i); }
        }
        if (bi >= 0) genOf[bi] = static_cast<int>(k);
    }
    return genOf;
}

// Generator fields of the pair (tag it, probe ip).
template <typename Reco>
void FillGen(const GenViewCollection &gens, const std::vector<int> &genOf, const Reco &reco,
             const std::vector<float> &ptRaw, std::size_t it, std::size_t ip, GenFields &r) {
    auto one = [&](int k, std::size_t i, bool &matched, float &pt, float &eta, float &phi, float &dR,
                   float &reldpt) {
        matched = k >= 0;
        if (!matched) { pt = eta = phi = dR = reldpt = -999.f; return; }
        const auto g = gens[k];
        pt = g.Pt(); eta = g.Eta(); phi = g.Phi();
        dR = DeltaR(g.Eta(), g.Phi(), reco[i].Eta(), reco[i].Phi());
        reldpt = (ptRaw[i] - g.Pt()) / g.Pt();
    };
    one(genOf[it], it, r.tag_gen_matched, r.tag_gen_pt, r.tag_gen_eta, r.tag_gen_phi, r.tag_gen_dR,
        r.tag_gen_reldpt);
    one(genOf[ip], ip, r.probe_gen_matched, r.probe_gen_pt, r.probe_gen_eta, r.probe_gen_phi, r.probe_gen_dR,
        r.probe_gen_reldpt);
    r.pair_gen_matched = r.tag_gen_matched && r.probe_gen_matched;
    if (r.pair_gen_matched) {
        const auto g1 = gens[genOf[it]], g2 = gens[genOf[ip]];
        TLorentzVector a, b;
        a.SetPtEtaPhiM(g1.Pt(), g1.Eta(), g1.Phi(), g1.Mass());
        b.SetPtEtaPhiM(g2.Pt(), g2.Eta(), g2.Phi(), g2.Mass());
        r.pair_gen_mass = (a + b).M();
    } else {
        r.pair_gen_mass = -999.f;
    }
}

} // namespace HcToWATnP

#endif
