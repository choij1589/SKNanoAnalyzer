#include <HcToWA/MeasTrigEff.h>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace {

using V = MyCorrection::variation;

constexpr ULong64_t Bit(int n) { return 1ULL << n; }
// NanoAODv15 TrigObj filter bits (PhysicsTools/NanoAOD/python/triggerObjects_cff.py)
constexpr ULong64_t kMu1mu = Bit(3);
constexpr ULong64_t kMu2mu = Bit(4);
constexpr ULong64_t kMu1mu1e = Bit(5);
constexpr ULong64_t kElCaloIdLTrackIdLIsoVL = Bit(0);
constexpr ULong64_t kEl1e1mu = Bit(6);
constexpr ULong64_t kElEle30 = Bit(18);

const char *kIsoMu24 = "HLT_IsoMu24";
const char *kEle30 = "HLT_Ele30_WPTight_Gsf";
const char *kDblMu = "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL";
const char *kDblMuDZ = "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ";
const char *kDblMuDZM = "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass3p8";
const char *kMu23Ele12 = "HLT_Mu23_TrkIsoVVL_Ele12_CaloIdL_TrackIdL_IsoVL";
const char *kMu23Ele12DZ = "HLT_Mu23_TrkIsoVVL_Ele12_CaloIdL_TrackIdL_IsoVL_DZ";
const char *kMu8Ele23 = "HLT_Mu8_TrkIsoVVL_Ele23_CaloIdL_TrackIdL_IsoVL";
const char *kMu8Ele23DZ = "HLT_Mu8_TrkIsoVVL_Ele23_CaloIdL_TrackIdL_IsoVL_DZ";

// |eta| edges containing every planned coarse binning: muon e-mu legs [0, 0.8, 1.6,
// 2.4], dimuon [0, 0.9, 1.2, 2.1, 2.4], electrons [0, 0.8, 1.479, 2.5] and EGM-like
// [0, 0.8, 1.4442, 1.566, 2.0, 2.5].
const std::vector<float> kEtaEdges = {0.f, 0.8f, 0.9f, 1.2f, 1.4442f, 1.479f, 1.566f, 1.6f, 2.0f, 2.1f, 2.4f, 2.5f};
std::vector<float> PtEdges() {
    std::vector<float> e;
    for (int i = 10; i <= 60; ++i) e.push_back(static_cast<float>(i));
    for (float x : {65.f, 70.f, 80.f, 90.f, 100.f, 120.f, 150.f, 200.f, 300.f, 500.f}) e.push_back(x);
    return e;
}
const std::vector<float> kPtEdges = PtEdges();
const std::vector<float> kPairEtaEdges = {0.f, 0.9f, 1.2f, 2.1f, 2.4f, 2.5f};

inline float DeltaR(float eta1, float phi1, float eta2, float phi2) {
    const float deta = eta1 - eta2;
    float dphi = std::fabs(phi1 - phi2);
    if (dphi > static_cast<float>(M_PI)) dphi = 2.f * static_cast<float>(M_PI) - dphi;
    return std::sqrt(deta * deta + dphi * dphi);
}

// A trigger object of type `id` within kTrigDR of (eta, phi) carrying all `bits`
// and with pT > minPt.
bool Matched(const TrigObjViewCollection &tos, int id, float eta, float phi, ULong64_t bits, float minPt) {
    for (std::size_t k = 0; k < tos.size(); ++k) {
        const auto t = tos[k];
        if (t.Id() != id) continue;
        if (!(DeltaR(eta, phi, t.Eta(), t.Phi()) < MeasTrigEff::kTrigDR)) continue;
        if ((static_cast<ULong64_t>(t.FilterBits()) & bits) == bits && t.Pt() > minPt) return true;
    }
    return false;
}

} // namespace

MeasTrigEff::MeasTrigEff() {}
MeasTrigEff::~MeasTrigEff() {}

void MeasTrigEff::initializeAnalyzer() {
    HcToWABase::initializeAnalyzer();
    measElLegs_ = HasFlag("MeasElLegs");
    measMuLegs_ = HasFlag("MeasMuLegs");
    measDblMuPair_ = HasFlag("MeasDblMuPair");
    measEMuPair_ = HasFlag("MeasEMuPair");
    if (!measElLegs_ && !measMuLegs_ && !measDblMuPair_ && !measEMuPair_)
        throw SKNano::ConfigError("[MeasTrigEff] no mode flag (MeasElLegs, MeasMuLegs, MeasDblMuPair, MeasEMuPair)");

    cutflow_ = Hists("MeasTrigEff").Book1D("cutflow", 8, 0., 8.);
    const int nEta = static_cast<int>(kEtaEdges.size()) - 1, nPt = static_cast<int>(kPtEdges.size()) - 1;
    std::vector<std::string> refs = {"ref"};
    if (!IsDATA) refs.push_back("noref");
    auto book2 = [&](const std::string &dir, const std::vector<std::string> &names) {
        for (const auto &n : names)
            h2_[dir + "/" + n] = Hists(dir).Book2D(n, nEta, kEtaEdges.data(), nPt, kPtEdges.data());
    };
    for (const std::string sign : {"os", "ss"})
        for (const auto &ref : refs)
            for (const std::string pt : {"cor", "raw"}) {
                if (measElLegs_)
                    book2("ElLeg/" + sign + "/" + ref + "/" + pt,
                          {"den_uncond", "den_Ele12", "den_Ele23", "num_Ele12", "num_Ele23",
                           "num_Ele12_uncond", "num_Ele23_uncond", "num_Ele12_bit6", "num_Ele23_bit6"});
                if (measMuLegs_)
                    book2("MuLeg/" + sign + "/" + ref + "/" + pt, {"den", "num_Mu23", "num_Mu8"});
            }
    const int nPairEta = static_cast<int>(kPairEtaEdges.size()) - 1;
    auto book1 = [&](const std::string &dir, const std::vector<std::string> &names) {
        for (const auto &n : names) {
            h1_[dir + "/" + n + "_maxeta"] = Hists(dir).Book1D(n + "_maxeta", nPairEta, kPairEtaEdges.data());
            h1_[dir + "/" + n + "_pt"] = Hists(dir).Book1D(n + "_pt", nPt, kPtEdges.data());
        }
    };
    if (measDblMuPair_) book1("DblMuPair", {"den", "num_DZ", "num_DZM"});
    if (measEMuPair_) {
        book1("EMuPair/Mu23Ele12", {"den", "num_DZ"});
        book1("EMuPair/Mu8Ele23", {"den", "num_DZ"});
    }
    cout << "[MeasTrigEff] modes: ElLegs " << measElLegs_ << ", MuLegs " << measMuLegs_
         << ", DblMuPair " << measDblMuPair_ << ", EMuPair " << measEMuPair_ << endl;
}

void MeasTrigEff::Fill2(const std::string &key, float x, float y, float w) {
    auto it = h2_.find(key);
    if (it == h2_.end()) throw SKNano::LogicError("[MeasTrigEff] histogram not booked: " + key);
    it->second.Fill(x, y, w);
}

void MeasTrigEff::Fill1(const std::string &key, float x, float w) {
    auto it = h1_.find(key);
    if (it == h1_.end()) throw SKNano::LogicError("[MeasTrigEff] histogram not booked: " + key);
    it->second.Fill(x, w);
}

// As DiLepton::BuildLeptons (central): loose/tight from our IDs, muons |eta| < 2.4,
// electrons |eta| < 2.5, corrected pT > 10 GeV, tight electrons pT > 15 GeV.
void MeasTrigEff::BuildLeptons(Leptons &out) const {
    std::vector<std::pair<float, std::size_t>> tmp;
    for (std::size_t i = 0; i < muBits_.size(); ++i) {
        if (!(muBits_[i] & kLoose)) continue;
        const auto m = muons_[i];
        if (!(std::fabs(m.Eta()) < 2.4f) || !(m.Pt() > 10.f)) continue;
        tmp.emplace_back(m.Pt(), i);
    }
    std::sort(tmp.begin(), tmp.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
    for (const auto &p : tmp) {
        out.muLoose.push_back(p.second);
        if (muBits_[p.second] & kTight) out.muTight.push_back(p.second);
    }
    tmp.clear();
    for (std::size_t i = 0; i < elBits_.size(); ++i) {
        if (!(elBits_[i] & kLoose)) continue;
        const auto e = electrons_[i];
        if (!(std::fabs(e.Eta()) < 2.5f) || !(e.Pt() > 10.f)) continue;
        tmp.emplace_back(e.Pt(), i);
    }
    std::sort(tmp.begin(), tmp.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
    for (const auto &p : tmp) {
        out.elLoose.push_back(p.second);
        if ((elBits_[p.second] & kTight) && p.first > 15.f) out.elTight.push_back(p.second);
    }
}

void MeasTrigEff::executeEvent() {
    Event ev = GetEvent();
    if (lumi_ < 0.f) lumi_ = IsDATA ? 1.f : ev.GetTriggerLumi("Full");
    const float w = IsDATA ? 1.f : MCweight() * lumi_ * myCorr->GetPUWeight(ev.nTrueInt(), V::nom);
    cutflow_.Fill(0., w);
    jets_ = GetAllJetViews();
    if (!PassEventFilters(jets_, ev)) return;
    if (!PassJetVetoMap(jets_, "jetvetomap")) return;
    cutflow_.Fill(1., w);
    muons_ = GetAllMuonViews();
    electrons_ = GetAllElectronViews();
    EvaluateMuonIDs(muons_, muBits_);
    EvaluateElectronIDs(electrons_, Rho_fixedGridRhoFastjetAll, elBits_);
    Leptons lep;
    BuildLeptons(lep);
    const auto tos = GetAllTrigObjViews();
    if ((measElLegs_ || measMuLegs_ || measEMuPair_) && lep.muTight.size() == 1 && lep.muLoose.size() == 1 &&
        lep.elTight.size() == 1 && lep.elLoose.size() == 1)
        EMuEvent(ev, tos, lep, w);
    if (measDblMuPair_ && lep.muTight.size() == 2 && lep.muLoose.size() == 2 && lep.elLoose.empty())
        DblMuEvent(ev, tos, lep, w);
}

void MeasTrigEff::EMuEvent(const Event &ev, const TrigObjViewCollection &tos, const Leptons &lep, float w) {
    const auto m = muons_[lep.muTight[0]];
    const auto e = electrons_[lep.elTight[0]];
    if (!(DeltaR(m.Eta(), m.Phi(), e.Eta(), e.Phi()) > 0.4f)) return;
    cutflow_.Fill(2., w);
    const bool os = m.Charge() * e.Charge() < 0;
    const std::string sign = os ? "os" : "ss";
    const float muEta = std::fabs(m.Eta()), elEta = std::fabs(e.ScEta());
    const float muPt[2] = {m.Pt(), m.MiniAODPt()}, elPt[2] = {e.Pt(), e.MiniAODPt()};
    const char *ptName[2] = {"cor", "raw"};

    if (measElLegs_ && m.Pt() > 26.f) {
        const bool ref = ev.PassTrigger(TString(kIsoMu24)) && Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu, 24.f);
        const bool cond12 = Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu1e, 23.f);
        const bool cond23 = Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu1e, 8.f);
        const ULong64_t full = kEl1e1mu | kElCaloIdLTrackIdLIsoVL;
        const bool p12 = Matched(tos, 11, e.Eta(), e.Phi(), full, 12.f);
        const bool p23 = Matched(tos, 11, e.Eta(), e.Phi(), full, 23.f);
        const bool p12b6 = Matched(tos, 11, e.Eta(), e.Phi(), kEl1e1mu, 12.f);
        const bool p23b6 = Matched(tos, 11, e.Eta(), e.Phi(), kEl1e1mu, 23.f);
        for (const std::string r : {"ref", "noref"}) {
            if (r == "ref" && !ref) continue;
            if (r == "noref" && IsDATA) continue;
            for (int k = 0; k < 2; ++k) {
                const std::string d = "ElLeg/" + sign + "/" + r + "/" + ptName[k] + "/";
                const float y = elPt[k];
                Fill2(d + "den_uncond", elEta, y, w);
                if (p12) Fill2(d + "num_Ele12_uncond", elEta, y, w);
                if (p23) Fill2(d + "num_Ele23_uncond", elEta, y, w);
                if (cond12) {
                    Fill2(d + "den_Ele12", elEta, y, w);
                    if (p12) Fill2(d + "num_Ele12", elEta, y, w);
                    if (p12b6) Fill2(d + "num_Ele12_bit6", elEta, y, w);
                }
                if (cond23) {
                    Fill2(d + "den_Ele23", elEta, y, w);
                    if (p23) Fill2(d + "num_Ele23", elEta, y, w);
                    if (p23b6) Fill2(d + "num_Ele23_bit6", elEta, y, w);
                }
            }
        }
        if (ref) cutflow_.Fill(3., w);
    }

    if (measMuLegs_ && e.Pt() > 32.f) {
        const bool ref = ev.PassTrigger(TString(kEle30)) && Matched(tos, 11, e.Eta(), e.Phi(), kElEle30, 30.f);
        const bool p23 = Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu1e, 23.f);
        const bool p8 = Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu1e, 8.f);
        for (const std::string r : {"ref", "noref"}) {
            if (r == "ref" && !ref) continue;
            if (r == "noref" && IsDATA) continue;
            for (int k = 0; k < 2; ++k) {
                const std::string d = "MuLeg/" + sign + "/" + r + "/" + ptName[k] + "/";
                const float y = muPt[k];
                Fill2(d + "den", muEta, y, w);
                if (p23) Fill2(d + "num_Mu23", muEta, y, w);
                if (p8) Fill2(d + "num_Mu8", muEta, y, w);
            }
        }
        if (ref) cutflow_.Fill(4., w);
    }

    if (measEMuPair_ && os) {
        const float maxEta = std::max(std::fabs(m.Eta()), std::fabs(e.Eta()));
        const float leadPt = std::max(m.Pt(), e.Pt());
        const ULong64_t full = kEl1e1mu | kElCaloIdLTrackIdLIsoVL;
        if (m.Pt() > 25.f && e.Pt() > 15.f && ev.PassTrigger(TString(kMu23Ele12)) &&
            Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu1e, 23.f) && Matched(tos, 11, e.Eta(), e.Phi(), full, 12.f)) {
            const bool dz = ev.PassTrigger(TString(kMu23Ele12DZ));
            Fill1("EMuPair/Mu23Ele12/den_maxeta", maxEta, w);
            Fill1("EMuPair/Mu23Ele12/den_pt", leadPt, w);
            if (dz) {
                Fill1("EMuPair/Mu23Ele12/num_DZ_maxeta", maxEta, w);
                Fill1("EMuPair/Mu23Ele12/num_DZ_pt", leadPt, w);
            }
        }
        if (m.Pt() > 10.f && e.Pt() > 25.f && ev.PassTrigger(TString(kMu8Ele23)) &&
            Matched(tos, 13, m.Eta(), m.Phi(), kMu1mu1e, 8.f) && Matched(tos, 11, e.Eta(), e.Phi(), full, 23.f)) {
            const bool dz = ev.PassTrigger(TString(kMu8Ele23DZ));
            Fill1("EMuPair/Mu8Ele23/den_maxeta", maxEta, w);
            Fill1("EMuPair/Mu8Ele23/den_pt", leadPt, w);
            if (dz) {
                Fill1("EMuPair/Mu8Ele23/num_DZ_maxeta", maxEta, w);
                Fill1("EMuPair/Mu8Ele23/num_DZ_pt", leadPt, w);
            }
        }
    }
}

void MeasTrigEff::DblMuEvent(const Event &ev, const TrigObjViewCollection &tos, const Leptons &lep, float w) {
    const auto m1 = muons_[lep.muTight[0]];
    const auto m2 = muons_[lep.muTight[1]];
    if (!(m1.Charge() * m2.Charge() < 0)) return;
    if (!(m1.Pt() > 20.f && m2.Pt() > 10.f)) return;
    if (!((m1.P4() + m2.P4()).M() > 50.f)) return;
    if (!(DeltaR(m1.Eta(), m1.Phi(), m2.Eta(), m2.Phi()) > 0.3f)) return;
    cutflow_.Fill(5., w);
    if (!ev.PassTrigger(TString(kDblMu))) return;
    const bool a17 = Matched(tos, 13, m1.Eta(), m1.Phi(), kMu2mu, 17.f);
    const bool a8 = Matched(tos, 13, m1.Eta(), m1.Phi(), kMu2mu, 8.f);
    const bool b17 = Matched(tos, 13, m2.Eta(), m2.Phi(), kMu2mu, 17.f);
    const bool b8 = Matched(tos, 13, m2.Eta(), m2.Phi(), kMu2mu, 8.f);
    if (!((a17 && b8) || (b17 && a8))) return;
    cutflow_.Fill(6., w);
    const float maxEta = std::max(std::fabs(m1.Eta()), std::fabs(m2.Eta()));
    const float leadPt = m1.Pt();
    const bool dz = ev.PassTrigger(TString(kDblMuDZ));
    const bool dzm = ev.PassTrigger(TString(kDblMuDZM));
    Fill1("DblMuPair/den_maxeta", maxEta, w);
    Fill1("DblMuPair/den_pt", leadPt, w);
    if (dz) {
        Fill1("DblMuPair/num_DZ_maxeta", maxEta, w);
        Fill1("DblMuPair/num_DZ_pt", leadPt, w);
    }
    if (dzm) {
        Fill1("DblMuPair/num_DZM_maxeta", maxEta, w);
        Fill1("DblMuPair/num_DZM_pt", leadPt, w);
    }
}
