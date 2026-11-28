#include <HcToWA/ClosFakeRate.h>

#include <TLorentzVector.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>

namespace {

using V = MyCorrection::variation;

const char *kChName[ClosFakeRate::kNCh] = {"1E2MU", "3MU", "3MU_onZ", "3MU_offZ"};
// rate sets of fakerate_HcToWA.json (MeasFakeRate/python/makeFakeRateJson.py)
const std::vector<std::string> kKeys = {"MC_QCD", "MC_TT", "Central", "Stat_Up", "Stat_Down",
                                        "PromptNorm_Up", "PromptNorm_Down", "AwayJet_Up", "AwayJet_Down",
                                        "BTag", "Total_Up", "Total_Down"};

TLorentzVector P4(float pt, float eta, float phi, float m) {
    TLorentzVector v;
    v.SetPtEtaPhiM(pt, eta, phi, m);
    return v;
}

} // namespace

using namespace HcToWATriLep;

ClosFakeRate::ClosFakeRate() {}
ClosFakeRate::~ClosFakeRate() {}

// the variables of the trilepton set filled here (TriLepHists.h)
void ClosFakeRate::Book(VarHists &vh, const std::string &dir) {
    vh.Book(Hists(dir), {kPairMass, kPairLowM, kPairHighM, kMu1Pt, kMu2Pt, kMu3Pt, kElPt, kElScEta, kNJets,
                         kNBJets, kMET});
}

void ClosFakeRate::initializeAnalyzer() {
    HcToWABase::initializeAnalyzer();
    run1E2Mu_ = HasFlag("Run1E2Mu");
    run3Mu_ = HasFlag("Run3Mu");
    if (!run1E2Mu_ && !run3Mu_) throw SKNano::ConfigError("[ClosFakeRate] no channel flag (Run1E2Mu, Run3Mu)");
    if (IsDATA) throw SKNano::ConfigError("[ClosFakeRate] MC closure only");

    LoadFakeRates();
    keys_ = kKeys;
    cout << "[ClosFakeRate] 1E2Mu " << run1E2Mu_ << ", 3Mu " << run3Mu_ << endl;

    for (int ch = 0; ch < kNCh; ++ch) {
        if ((ch == k1E2Mu && !run1E2Mu_) || (ch != k1E2Mu && !run3Mu_)) continue;
        const std::string c = kChName[ch];
        cutflow_[ch] = Hists(c).Book1D("cutflow", 10, 0., 10.);
        Book(hSR_[ch], c + "/SR/Observed");
        Book(hSRAllPrompt_[ch], c + "/SR_genAllPrompt/Observed");
        Book(hSBPromptLNT_[ch], c + "/SB_genPromptLNT/MC_QCD");
        Book(hSBNonpromptLNT_[ch], c + "/SB_genNonpromptLNT/MC_QCD");
        hSB_[ch].resize(keys_.size());
        for (std::size_t k = 0; k < keys_.size(); ++k) Book(hSB_[ch][k], c + "/SB/" + keys_[k]);
    }
}

void ClosFakeRate::executeEvent() {
    Event ev = GetEvent();
    ResetEventCaches();
    const float w0 = NormWeight(ev);
    auto cut = [&](int ch, int bin, float w) { cutflow_[ch].Fill(bin, w); };
    const bool any3 = run3Mu_;

    if (!PassFiltersAndVetoMap(ev)) return;
    LoadLeptons();

    // loose muons, veto electrons (= loose) and loose electrons with pT > 15 GeV (corrected pT)
    LeptonSel lep;
    BuildLeptonSel(EvtVar::Central, lep);
    const auto &mu = lep.muLoose, &elVeto = lep.elLoose, &el = lep.elLoosePt15;

    const bool is1E2Mu = run1E2Mu_ && mu.size() == 2 && elVeto.size() == 1 && el.size() == 1;
    const bool is3Mu = any3 && mu.size() == 3 && elVeto.empty();
    if (is1E2Mu) cut(k1E2Mu, 0, w0);
    if (is3Mu) cut(k3Mu, 0, w0);
    if (!is1E2Mu && !is3Mu) return;

    int ch = -1;
    if (is1E2Mu) {
        if (!ev.PassTrigger(EMuPaths())) return;
        cut(k1E2Mu, 1, w0);
        if (!PassEMuPlateau(muons_[mu[0]].Pt(), electrons_[el[0]].Pt())) return;
        cut(k1E2Mu, 2, w0);
        ch = k1E2Mu;
    } else {
        if (!ev.PassTrigger(DblMuPath())) return;
        cut(k3Mu, 1, w0);
        if (!(PassDblMuPlateau(muons_[mu[0]].Pt(), muons_[mu[1]].Pt()) && muons_[mu[2]].Pt() > 10.f)) return;
        cut(k3Mu, 2, w0);
        ch = k3Mu;
    }

    // pT_corr-scaled four-vectors (after the trigger-safe cuts, as B2G-25-013)
    std::vector<TLorentzVector> pm, pe;
    for (auto i : mu) {
        const auto m = muons_[i];
        pm.push_back(P4(PtCorr(m.Pt(), m.MiniPFRelIso()), m.Eta(), m.Phi(), m.M()));
    }
    for (auto i : el) {
        const auto e = electrons_[i];
        pe.push_back(P4(PtCorr(e.Pt(), e.MiniPFRelIso()), e.Eta(), e.Phi(), 0.f));
    }

    Vals x;
    x.Clear();
    bool onZ = false;
    if (ch == k1E2Mu) {
        if (muons_[mu[0]].Charge() + muons_[mu[1]].Charge() != 0) return;
        const float mll = (pm[0] + pm[1]).M();
        if (!(mll > 12.f)) return;
        cut(ch, 3, w0);
        x.v[kPairMass] = mll; x.has[kPairMass] = true;
        x.v[kElPt] = pe[0].Pt(); x.has[kElPt] = true;
        x.v[kElScEta] = electrons_[el[0]].ScEta(); x.has[kElScEta] = true;
    } else {
        const int q = muons_[mu[0]].Charge() + muons_[mu[1]].Charge() + muons_[mu[2]].Charge();
        if (std::abs(q) != 1) return;
        // the odd-charge muon and the two same-sign ones
        const int os = OddChargeMuon(mu);
        const int ss1 = (os + 1) % 3, ss2 = (os + 2) % 3;
        const float m1 = (pm[ss1] + pm[os]).M(), m2 = (pm[ss2] + pm[os]).M();
        if (!(m1 > 12.f && m2 > 12.f)) return;
        cut(ch, 3, w0);
        x.v[kPairLowM] = std::min(m1, m2); x.has[kPairLowM] = true;
        x.v[kPairHighM] = std::max(m1, m2); x.has[kPairHighM] = true;
        onZ = std::fabs(m1 - 91.2f) < 10.f || std::fabs(m2 - 91.2f) < 10.f;
        x.v[kMu3Pt] = pm[2].Pt(); x.has[kMu3Pt] = true;
    }
    x.v[kMu1Pt] = pm[0].Pt(); x.has[kMu1Pt] = true;
    x.v[kMu2Pt] = pm[1].Pt(); x.has[kMu2Pt] = true;

    // jets cleaned from the veto leptons
    const auto sj = AnalysisJets(EvtVar::Central, elVeto, mu);
    int nB = 0;
    for (std::size_t k = 0; k < sj.size(); ++k)
        if (sj[k].GetTaggerResult(JetTagging::JetFlavTagger::ParT, JetTagging::JetFlavTaggerScoreType::B) > bTagWP) ++nB;
    if (!(sj.size() >= 2)) return;
    cut(ch, 4, w0);
    if (!(nB >= 1)) return;
    cut(ch, 5, w0);
    x.v[kNJets] = static_cast<float>(sj.size()); x.has[kNJets] = true;
    x.v[kNBJets] = static_cast<float>(nB); x.has[kNBJets] = true;
    {
        double px = 0., py = 0.;
        LaneMETxy(EvtVar::Central, ev, px, py);
        x.v[kMET] = static_cast<float>(std::hypot(px, py));
        x.has[kMET] = true;
    }

    const float w = w0 * myCorr->GetPUWeight(ev.nTrueInt(), V::nom);
    // loose-not-tight leptons: (muon?, raw index, pT_corr)
    struct LNT { bool muon; std::size_t i; float ptcorr; };
    std::vector<LNT> lnt;
    bool allPrompt = true;
    for (std::size_t a = 0; a < mu.size(); ++a) {
        const auto m = muons_[mu[a]];
        const int f = m.GenPartFlav();
        if (!(f == 1 || f == 15)) allPrompt = false;
        if (!(muBits_[mu[a]] & kTight)) lnt.push_back({true, mu[a], static_cast<float>(pm[a].Pt())});
    }
    for (std::size_t a = 0; a < el.size(); ++a) {
        const auto e = electrons_[el[a]];
        const int f = e.GenPartFlav();
        if (!(f == 1 || f == 15)) allPrompt = false;
        if (!(elBits_[el[a]] & kTight)) lnt.push_back({false, el[a], static_cast<float>(pe[a].Pt())});
    }
    std::vector<int> chs = {ch};
    if (ch == k3Mu) chs.push_back(onZ ? k3MuOnZ : k3MuOffZ);

    if (lnt.empty()) {
        for (int c : chs) {
            cut(c, 6, w);
            Fill(hSR_[c], x, w);
            if (allPrompt) Fill(hSRAllPrompt_[c], x, w);
        }
        return;
    }
    bool promptLNT = false;
    for (const auto &l : lnt) {
        const int f = l.muon ? muons_[l.i].GenPartFlav() : electrons_[l.i].GenPartFlav();
        if (f == 1 || f == 15) promptLNT = true;
    }
    for (std::size_t k = 0; k < keys_.size(); ++k) {
        const float fw = FakeWeight(lnt.size(), [&](std::size_t p) {
            const auto &l = lnt[p];
            const float aeta = l.muon ? std::fabs(muons_[l.i].Eta()) : std::fabs(electrons_[l.i].ScEta());
            return FakeRate(l.muon, aeta, l.ptcorr, keys_[k]);
        });
        for (int c : chs) {
            Fill(hSB_[c][k], x, w * fw);
            if (k == 0) {
                cut(c, 7, w * fw);
                Fill(promptLNT ? hSBPromptLNT_[c] : hSBNonpromptLNT_[c], x, w * fw);
            }
        }
    }
}
