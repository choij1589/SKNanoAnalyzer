#include <HcToWA/TriLepton.h>

#include <TLorentzVector.h>
#include <TVector2.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>

namespace {

using V = MyCorrection::variation;

const char *kChName[TriLepton::kNCh] = {"1E2MU", "3MU"};
const char *kRegName[TriLepton::kNReg] = {"SR", "ZFake", "ZG", "WZ"};
const char *kLaneName[TriLepton::kNLane] = {"Central", "DYGVeto", "Nonprompt", "Nonprompt_Up",
                                            "Nonprompt_Down", "Nonprompt_Mu_Up", "Nonprompt_Mu_Down",
                                            "Nonprompt_El_Up", "Nonprompt_El_Down"};
// fakerate_HcToWA.json sets of the nonprompt lanes: muon rates, electron rates (index into kRateKey)
const char *kRateKey[3] = {"Central", "Total_Up", "Total_Down"};
constexpr int kNNonpromptLanes = 7; // kNonprompt ... kNonpromptElDown
const int kLaneRateMu[kNNonpromptLanes] = {0, 1, 2, 1, 2, 0, 0};
const int kLaneRateEl[kNNonpromptLanes] = {0, 1, 2, 0, 0, 1, 2};
// SR RNTuple weight fields of the nonprompt lanes (data), lanes kNonpromptUp ... kNonpromptElDown
const char *kNonpromptField[kNNonpromptLanes - 1] = {
    "weight_Nonprompt_Up", "weight_Nonprompt_Down", "weight_NonpromptMu_Up",
    "weight_NonpromptMu_Down", "weight_NonpromptEl_Up", "weight_NonpromptEl_Down"};
// SR RNTuple MC weight-only systematics (data/TriLeptonSystematics.yaml) and the trigger SF per channel
const char *kTrigSyst[TriLepton::kNCh] = {"EMuTrigSF", "DblMuTrigSF"};
// generator matching of the signal A -> mu mu daughters
constexpr float kAMatchDR = 0.1f;
constexpr int kPdgA = 36;

using EvtVar = TriLepton::EvtVar;
bool IsJetVar(EvtVar v) {
    return v == EvtVar::JetResUp || v == EvtVar::JetResDown || v == EvtVar::JetEnUp || v == EvtVar::JetEnDown;
}
bool IsMuonVar(EvtVar v) {
    return v == EvtVar::MuonEnUp || v == EvtVar::MuonEnDown || v == EvtVar::MuonResUp || v == EvtVar::MuonResDown;
}
bool IsElectronVar(EvtVar v) {
    return v == EvtVar::ElectronEnUp || v == EvtVar::ElectronEnDown || v == EvtVar::ElectronResUp ||
           v == EvtVar::ElectronResDown;
}
V JesVar(EvtVar v) { return v == EvtVar::JetEnUp ? V::up : (v == EvtVar::JetEnDown ? V::down : V::nom); }
V JerVar(EvtVar v) { return v == EvtVar::JetResUp ? V::up : (v == EvtVar::JetResDown ? V::down : V::nom); }
EvtVar EvtVarFromName(const std::string &syst, V var) {
    const bool up = var == V::up;
    if (syst == "JetRes") return up ? EvtVar::JetResUp : EvtVar::JetResDown;
    if (syst == "JetEn") return up ? EvtVar::JetEnUp : EvtVar::JetEnDown;
    if (syst == "ElectronRes") return up ? EvtVar::ElectronResUp : EvtVar::ElectronResDown;
    if (syst == "ElectronEn") return up ? EvtVar::ElectronEnUp : EvtVar::ElectronEnDown;
    if (syst == "MuonEn") return up ? EvtVar::MuonEnUp : EvtVar::MuonEnDown;
    if (syst == "MuonRes") return up ? EvtVar::MuonResUp : EvtVar::MuonResDown;
    if (syst == "UnclusteredEn") return up ? EvtVar::UnclusteredEnUp : EvtVar::UnclusteredEnDown;
    throw SKNano::ConfigError("[TriLepton] unknown event-loop systematic '" + syst + "'");
}
// lane pT (as DiLepton::MuPt / ElPt)
float MuPtVar(const MuonView &m, EvtVar v) {
    switch (v) {
    case EvtVar::MuonEnUp: return m.MomentumScaleUp();
    case EvtVar::MuonEnDown: return m.MomentumScaleDown();
    case EvtVar::MuonResUp: return m.MomentumResUp();
    case EvtVar::MuonResDown: return m.MomentumResDown();
    default: return m.Pt();
    }
}
float ElPtVar(const ElectronView &e, EvtVar v) {
    switch (v) {
    case EvtVar::ElectronEnUp: return e.ScaleUpPt();
    case EvtVar::ElectronEnDown: return e.ScaleDownPt();
    case EvtVar::ElectronResUp: return e.SmearUpPt();
    case EvtVar::ElectronResDown: return e.SmearDownPt();
    default: return e.Pt();
    }
}
// DYGto2LG generator phase space for the DY overlap removal (C1 (b)): leading prompt status-1
// photon above this pT and this far from the prompt leptons. From the DYG LHE spectra of the step-1
// test (2026-11-27, diag/lhe_photon_pt, diag/lhe_photon_dRl): pT(gamma) > 10 GeV, dR(gamma, l) > 0.1,
// no |eta| cut.
constexpr float kDYGPhoPtMin = 10.f;
constexpr float kDYGPhoDRMin = 0.1f;
constexpr float kMZ = 91.2f;

TLorentzVector P4(float pt, float eta, float phi, float m) {
    TLorentzVector v;
    v.SetPtEtaPhiM(pt, eta, phi, m);
    return v;
}
float PtCorr(float pt, float miniIso) { return pt * (1.f + std::max(0.f, miniIso - 0.1f)); }
float DR(float eta1, float phi1, float eta2, float phi2) {
    const float de = eta1 - eta2;
    const float dp = static_cast<float>(TVector2::Phi_mpi_pi(phi1 - phi2));
    return std::sqrt(de * de + dp * dp);
}

} // namespace

TriLepton::TriLepton() {}
TriLepton::~TriLepton() {}

void TriLepton::Book(VarHists &vh, const std::string &dir) {
    auto g = Hists(dir);
    vh.h[kM3l] = g.Book1D("trilep_mass", 300, 0., 300.);
    vh.h[kPairMass] = g.Book1D("pair_mass", 200, 0., 200.);
    vh.h[kPairLowM] = g.Book1D("pair_lowM_mass", 200, 0., 200.);
    vh.h[kPairHighM] = g.Book1D("pair_highM_mass", 300, 0., 300.);
    vh.h[kMu1Pt] = g.Book1D("muons_1_pt", 60, 0., 300.);
    vh.h[kMu2Pt] = g.Book1D("muons_2_pt", 60, 0., 300.);
    vh.h[kMu3Pt] = g.Book1D("muons_3_pt", 60, 0., 300.);
    vh.h[kMu1Eta] = g.Book1D("muons_1_eta", 48, -2.4, 2.4);
    vh.h[kMu2Eta] = g.Book1D("muons_2_eta", 48, -2.4, 2.4);
    vh.h[kMu3Eta] = g.Book1D("muons_3_eta", 48, -2.4, 2.4);
    vh.h[kElPt] = g.Book1D("electrons_1_pt", 60, 0., 300.);
    vh.h[kElScEta] = g.Book1D("electrons_1_scEta", 50, -2.5, 2.5);
    vh.h[kNJets] = g.Book1D("jets_size", 15, 0., 15.);
    vh.h[kNBJets] = g.Book1D("bjets_size", 10, 0., 10.);
    vh.h[kMET] = g.Book1D("METv_pt", 60, 0., 300.);
    vh.h[kZMass] = g.Book1D("ZCand_mass", 200, 0., 200.);
    vh.h[kNonZPt] = g.Book1D("nonZLep_pt", 60, 0., 300.);
    vh.h[kNonZEta] = g.Book1D("nonZLep_eta", 50, -2.5, 2.5);
    vh.h[kJet1Pt] = g.Book1D("jets_1_pt", 60, 0., 300.);
    vh.h[kJet1Eta] = g.Book1D("jets_1_eta", 50, -2.5, 2.5);
}

void TriLepton::Fill(VarHists &vh, const Vals &x, float w) {
    for (int k = 0; k < kNVar; ++k)
        if (x.has[k]) vh.h[k].Fill(x.v[k], w);
}

void TriLepton::initializeAnalyzer() {
    HcToWABase::initializeAnalyzer();
    run1E2Mu_ = HasFlag("Run1E2Mu");
    run3Mu_ = HasFlag("Run3Mu");
    if (!run1E2Mu_ && !run3Mu_) throw SKNano::ConfigError("[TriLepton] no channel flag (Run1E2Mu, Run3Mu)");
    if (IsDATA) {
        // one primary dataset per channel: MuonEG -> e mu mu, Muon -> mu mu mu
        const bool muonEG = DataStream.Contains("MuonEG");
        if (muonEG) run3Mu_ = false;
        else run1E2Mu_ = false;
        if (!run1E2Mu_ && !run3Mu_)
            throw SKNano::ConfigError("[TriLepton] data stream " + std::string(DataStream.Data()) +
                                      " feeds no requested channel");
    }
    srTree_ = HasFlag("SRTree");
    runSyst_ = HasFlag("RunSyst") && !IsDATA;
    btagEffHists_ = HasFlag("BTagEffHists") && !IsDATA;
    isSignal_ = !IsDATA && MCSample.Contains("TTToHcToWAToMuMu");
    trainTree_ = HasFlag("TrainTree");
    if (trainTree_ && IsDATA)
        throw SKNano::ConfigError("[TriLepton] TrainTree is MC only (the SR data stay blinded)");
    if (runSyst_ && !srTree_)
        throw SKNano::ConfigError("[TriLepton] RunSyst only acts on the SR RNTuples: add SRTree");

    if (!IsDATA) {
        LoadIDScaleFactors();
        LoadTriggerEfficiencies();
        LoadBTagCorrections();
        isDY2J_ = MCSample.Contains("DYto2") && MCSample.Contains("_2J_");
        const bool isDYG = MCSample.Contains("DYGto2LG");
        const bool isTTG = MCSample.Contains("TTG_1J");
        isConvSample_ = isDY2J_ || isDYG || isTTG;
        hasLHEPhoton_ = isDYG || isTTG;
        // exclusive photon-pT bins
        if (MCSample.Contains("PTG600toInf")) stitchMax_ = -1.f;
        else if (MCSample.Contains("PTG400toInf")) stitchMax_ = 600.f;
        else if (MCSample.Contains("PTG200toInf")) stitchMax_ = isDYG ? 400.f : -1.f;
        else if (MCSample.Contains("PTG100toInf")) stitchMax_ = 200.f;
        else if (isTTG || MCSample.Contains("DYGto2LG_1J_MLL50toInf")) stitchMax_ = 100.f;
        auto d = Hists("diag");
        hStitch_ = d.Book1D("stitch", 2, 0., 2.);
        if (hasLHEPhoton_) {
            hLHEPhoPt_ = d.Book1D("lhe_photon_pt", 400, 0., 1000.);
            hLHEPhoDRl_ = d.Book1D("lhe_photon_dRl", 100, 0., 5.);
            hLHEPhoEta_ = d.Book1D("lhe_photon_eta", 100, -10., 10.);
        }
        if (isDY2J_ || isDYG) {
            hGenPhoPt_ = d.Book1D("gen_photon_pt", 400, 0., 1000.);
            hGenPhoDRl_ = d.Book1D("gen_photon_dRl", 100, 0., 5.);
        }
    }

    // fake rates (nonprompt lanes, data; weight_fake of TrainTree, MC)
    if (IsDATA || trainTree_) {
        const char *home = std::getenv("SKNANO_HOME");
        if (!home) throw SKNano::ConfigError("[TriLepton] SKNANO_HOME not set");
        std::string path;
        for (const char *sub : {"/analysis_modules/HcToWA_Analyzers", "/HcToWA_Analyzers"}) {
            const std::string candidate = std::string(home) + sub + "/data/2024/FakeRate/fakerate_HcToWA.json";
            if (FILE *fp = std::fopen(candidate.c_str(), "r")) {
                std::fclose(fp);
                path = candidate;
                break;
            }
        }
        if (path.empty()) throw SKNano::ConfigError("[TriLepton] data/2024/FakeRate/fakerate_HcToWA.json not found");
        frSet_ = correction::CorrectionSet::from_file(path);
        frMu_ = frSet_->at("FakeRate_Muon");
        frEl_ = frSet_->at("FakeRate_Electron");
        cout << "[TriLepton] fake rates from " << path << endl;
    }

    // lanes per region
    for (int r = 0; r < kNReg; ++r) {
        if (IsDATA) {
            booked_[r][kCentral] = (r != kSR); // blinded SR
            for (int l = kNonprompt; l <= kNonpromptElDown; ++l) booked_[r][l] = true;
        } else {
            booked_[r][kCentral] = true;
            booked_[r][kDYGVeto] = isDY2J_;
        }
    }
    for (int ch = 0; ch < kNCh; ++ch) {
        if ((ch == k1E2Mu && !run1E2Mu_) || (ch == k3Mu && !run3Mu_)) continue;
        const std::string c = kChName[ch];
        cutflow_[ch] = Hists(c).Book1D("cutflow", 10, 0., 10.);
        if (IsDATA) cutflowLNT_[ch] = Hists(c).Book1D("cutflow_nonprompt", 10, 0., 10.);
        else truthPre_[ch] = Hists(c).Book1D("event_category_prefilter", 6, 0., 6.);
        for (int r = 0; r < kNReg; ++r) {
            for (int l = 0; l < kNLane; ++l)
                if (booked_[r][l]) Book(h_[ch][r][l], c + "/" + kRegName[r] + "/" + kLaneName[l]);
            if (!IsDATA) {
                auto t = Hists(c + "/" + kRegName[r] + "/truth");
                truth_[ch][r].category = t.Book1D("event_category", 6, 0., 6.);
                truth_[ch][r].lepType = t.Book1D("lepton_type", 13, -6.5, 6.5);
                truth_[ch][r].elTypeVsFlav = t.Book2D("electron_type_vs_genPartFlav", 13, -6.5, 6.5, 23, 0., 23.);
            }
        }
    }
    if (btagEffHists_) BookBTagEffHists();
    if (srTree_) BookTrees();
    if (trainTree_) BookTrainTrees();
    // lepton-count pre-check (C1): the lepton variations of the event-loop lanes that are evaluated
    if (srTree_ && runSyst_ && !IsDATA)
        for (std::size_t li = 1; li < activeEvtVars_.size(); ++li) {
            if (IsMuonVar(activeEvtVars_[li])) preMuVars_.push_back(activeEvtVars_[li]);
            if (IsElectronVar(activeEvtVars_[li])) preElVars_.push_back(activeEvtVars_[li]);
        }
    cout << "[TriLepton] 1E2Mu " << run1E2Mu_ << ", 3Mu " << run3Mu_ << ", conversion sample " << isConvSample_
         << ", DY 2J " << isDY2J_ << ", stitch max " << stitchMax_ << (IsDATA ? ", data: SR blinded" : "")
         << ", SRTree " << srTree_ << ", TrainTree " << trainTree_ << ", RunSyst " << runSyst_
         << ", BTagEffHists " << btagEffHists_
         << ", signal " << isSignal_ << endl;
}

// ---------------------------------------------------------------------------
// SR RNTuples (PLAN_Signal S3, S4, S5). One RNTuple per channel and lane; every field is bound to tv_.
void TriLepton::BookTrees() {
    activeEvtVars_.assign(1, EvtVar::Central);
    std::vector<std::pair<EvtVar, std::string>> evtLanes;
    std::vector<std::string> weightSysts;
    if (runSyst_) {
        const char *home = std::getenv("SKNANO_HOME");
        if (!home) throw SKNano::ConfigError("[TriLepton] SKNANO_HOME not set");
        std::string yaml;
        for (const char *sub : {"/analysis_modules/HcToWA_Analyzers", "/HcToWA_Analyzers"}) {
            const std::string candidate = std::string(home) + sub + "/data/TriLeptonSystematics.yaml";
            if (FILE *fp = std::fopen(candidate.c_str(), "r")) {
                std::fclose(fp);
                yaml = candidate;
                break;
            }
        }
        if (yaml.empty())
            throw SKNano::ConfigError("[TriLepton] TriLeptonSystematics.yaml not found under " + std::string(home));
        cout << "[TriLepton] systematics: " << yaml << endl;
        systHelper_ = std::make_unique<SystematicHelper>(yaml, MCSample, DataEra);
        for (const auto &it : *systHelper_) {
            if (it.iter_name == "Central") continue;
            const EvtVar v = EvtVarFromName(it.syst_name, it.variation);
            evtLanes.emplace_back(v, it.iter_name);
            activeEvtVars_.push_back(v);
        }
        weightSysts = systHelper_->getWeightOnlySystematics();
    }

    auto bindBase = [&](AnalyzerCore::RNTupleHandle &h) {
        h.Field("mass1", tv_.mass1).Field("mass2", tv_.mass2).Field("pT1", tv_.pT1).Field("pT2", tv_.pT2)
            .Field("weight", tv_.weight).Field("nJets", tv_.nJets).Field("nBJets", tv_.nBJets)
            .Field("run", tv_.run).Field("lumi", tv_.lumi).Field("event", tv_.event);
        BindObjectFields(h); // PLAN_ParticleNet P1: every lane
    };
    for (int ch = 0; ch < kNCh; ++ch) {
        if ((ch == k1E2Mu && !run1E2Mu_) || (ch == k3Mu && !run3Mu_)) continue;
        const std::string prefix = std::string("SR_") + kChName[ch] + "_";
        auto &lanes = treeLanes_[ch];
        if (IsDATA) {
            // nonprompt sideband only: the tight SR data stay blinded
            TreeLane l;
            l.name = "Nonprompt";
            l.handle = BookAnalysisRNTuple(prefix + l.name, RNTupleOutputProfile::Sparse);
            bindBase(l.handle);
            for (int k = 0; k < kNNonpromptLanes - 1; ++k) l.handle.Field(kNonpromptField[k], tv_.wVar[k]);
            lanes.push_back(std::move(l));
            continue;
        }
        // MC Central: weight-only variations as fields
        auto &wf = wFields_[ch];
        for (const auto &name : weightSysts) {
            int factor = -1, up = 1, down = 2;
            if (name == "PileupReweight") factor = kWPU;
            else if (name == "MuonIDSF") factor = kWMuID;
            else if (name == "ElectronIDSF") factor = kWElID;
            else if (name == "ElectronRecoSF") factor = kWElReco;
            else if (name == "EMuTrigSF" || name == "DblMuTrigSF") {
                if (name != kTrigSyst[ch]) continue; // the trigger SF of the other channel
                factor = kWTrig;
            } else if (name.rfind("BtagSF_", 0) == 0) {
                factor = kWBTag;
                if (name == "BtagSF_HFcorr") { up = kBTagHFcorrUp; down = kBTagHFcorrDown; }
                else if (name == "BtagSF_HFuncorr") { up = kBTagHFuncorrUp; down = kBTagHFuncorrDown; }
                else if (name == "BtagSF_LFcorr") { up = kBTagLFcorrUp; down = kBTagLFcorrDown; }
                else if (name == "BtagSF_LFuncorr") { up = kBTagLFuncorrUp; down = kBTagLFuncorrDown; }
                else throw SKNano::ConfigError("[TriLepton] unknown b-tag systematic " + name);
            } else {
                throw SKNano::ConfigError("[TriLepton] unknown weight systematic '" + name + "'");
            }
            wf.push_back({"weight_" + name + "_Up", factor, up});
            wf.push_back({"weight_" + name + "_Down", factor, down});
        }
        if (static_cast<int>(wf.size()) > kMaxWFields)
            throw SKNano::LogicError("[TriLepton] too many weight fields");
        TreeLane central;
        central.name = "Central";
        central.handle = BookAnalysisRNTuple(prefix + central.name, RNTupleOutputProfile::Sparse);
        bindBase(central.handle);
        for (std::size_t k = 0; k < wf.size(); ++k) central.handle.Field(wf[k].name, tv_.wVar[k]);
        if (isSignal_) {
            central.handle.Field("matchedPair", tv_.matchedPair).Field("w_scale", tv_.wScale)
                .Field("w_pdf", tv_.wPdf).Field("w_ps", tv_.wPs);
        }
        lanes.push_back(std::move(central));
        for (const auto &el : evtLanes) {
            TreeLane l;
            l.var = el.first;
            l.name = el.second;
            l.handle = BookAnalysisRNTuple(prefix + l.name, RNTupleOutputProfile::Sparse);
            bindBase(l.handle);
            if (isSignal_) l.handle.Field("matchedPair", tv_.matchedPair);
            lanes.push_back(std::move(l));
        }
        cout << "[TriLepton] SR RNTuples " << kChName[ch] << ":";
        for (const auto &l : lanes) cout << " " << prefix << l.name;
        cout << "; Central weight fields:";
        for (const auto &f : wf) cout << " " << f.name;
        cout << endl;
    }
}

// Object fields of the SR and training RNTuples (PLAN_ParticleNet P1), filled by SetTreeBase.
void TriLepton::BindObjectFields(AnalyzerCore::RNTupleHandle &h) {
    h.Field("lep_pt", tv_.lepPt).Field("lep_eta", tv_.lepEta).Field("lep_phi", tv_.lepPhi)
        .Field("lep_mass", tv_.lepMass).Field("lep_charge", tv_.lepCharge).Field("lep_isMuon", tv_.lepIsMuon)
        .Field("lep_isTight", tv_.lepIsTight).Field("jet_pt", tv_.jetPt).Field("jet_eta", tv_.jetEta)
        .Field("jet_phi", tv_.jetPhi).Field("jet_mass", tv_.jetMass).Field("jet_isBtagged", tv_.jetIsB)
        .Field("MET_pt", tv_.metPt).Field("MET_phi", tv_.metPhi);
}

// Training RNTuples Train_<CH> (TrainTree, MC, Central lane; PLAN_ParticleNet P1).
void TriLepton::BookTrainTrees() {
    for (int ch = 0; ch < kNCh; ++ch) {
        if ((ch == k1E2Mu && !run1E2Mu_) || (ch == k3Mu && !run3Mu_)) continue;
        const std::string name = std::string("Train_") + kChName[ch];
        auto &h = trainTrees_[ch];
        h = BookAnalysisRNTuple(name, RNTupleOutputProfile::Sparse);
        h.Field("mass1", tv_.mass1).Field("mass2", tv_.mass2).Field("pT1", tv_.pT1).Field("pT2", tv_.pT2)
            .Field("nJets", tv_.nJets).Field("nBJets", tv_.nBJets).Field("run", tv_.run).Field("lumi", tv_.lumi)
            .Field("event", tv_.event);
        BindObjectFields(h);
        h.Field("nTight", tv_.nTight).Field("allTight", tv_.allTight).Field("passSR", tv_.passSR)
            .Field("weight_genpu", tv_.wGenPU).Field("weight_fake", tv_.wFake).Field("category", tv_.category)
            .Field("lep_genType", tv_.lepGenType);
        if (isSignal_) h.Field("matchedPair", tv_.matchedPair);
        cout << "[TriLepton] training RNTuple " << name << endl;
    }
}

float TriLepton::Rate(bool muon, float absEta, float ptcorr, const std::string &key) const {
    const auto &c = muon ? frMu_ : frEl_;
    return static_cast<float>(c->evaluate({static_cast<double>(absEta), static_cast<double>(ptcorr), key}));
}

float TriLepton::LeadingLHEPhotonPt() {
    const auto lhe = GetAllLHEViews();
    float best = -1.f, bestEta = 0.f, bestPhi = 0.f;
    for (std::size_t i = 0; i < lhe.size(); ++i) {
        const auto p = lhe[i];
        if (p.PdgId() != 22 || p.Status() != 1) continue;
        if (p.Pt() > best) {
            best = p.Pt();
            bestEta = p.Eta();
            bestPhi = p.Phi();
        }
    }
    if (best > 0.f) {
        float dmin = 99.f;
        for (std::size_t i = 0; i < lhe.size(); ++i) {
            const auto p = lhe[i];
            const int a = std::abs(p.PdgId());
            if (p.Status() != 1 || !(a == 11 || a == 13 || a == 15)) continue;
            dmin = std::min(dmin, DR(bestEta, bestPhi, p.Eta(), p.Phi()));
        }
        hLHEPhoPt_.Fill(best, 1.);
        hLHEPhoDRl_.Fill(dmin, 1.);
        hLHEPhoEta_.Fill(bestEta, 1.);
    }
    return best;
}

bool TriLepton::GenPhotonInDYGPhaseSpace() {
    // leading prompt status-1 photon and its distance to the prompt status-1 leptons
    float best = -1.f, bestEta = 0.f, bestPhi = 0.f;
    for (std::size_t i = 0; i < gens_.size(); ++i) {
        const auto p = gens_[i];
        if (p.PdgId() != 22 || p.Status() != 1 || !p.isPrompt()) continue;
        if (p.Pt() > best) {
            best = p.Pt();
            bestEta = p.Eta();
            bestPhi = p.Phi();
        }
    }
    if (best < 0.f) return false;
    float dmin = 99.f;
    for (std::size_t i = 0; i < gens_.size(); ++i) {
        const auto p = gens_[i];
        const int a = std::abs(p.PdgId());
        if (p.Status() != 1 || !p.isPrompt() || !(a == 11 || a == 13)) continue;
        dmin = std::min(dmin, DR(bestEta, bestPhi, p.Eta(), p.Phi()));
    }
    hGenPhoPt_.Fill(best, 1.);
    hGenPhoDRl_.Fill(dmin, 1.);
    return best > kDYGPhoPtMin && dmin > kDYGPhoDRMin;
}

// ---------------------------------------------------------------------------
// Signal generator truth: status-1 muons whose first ancestor that is not a muon copy is the A.
void TriLepton::FindGenAMuons() {
    genAMu_.clear();
    const int n = static_cast<int>(gens_.size());
    for (int i = 0; i < n; ++i) {
        const auto g = gens_[i];
        if (g.Status() != 1 || std::abs(g.PdgId()) != 13) continue;
        int mom = g.MotherIndex();
        for (int step = 0; step < n && mom >= 0 && mom < n && std::abs(gens_[mom].PdgId()) == 13; ++step)
            mom = gens_[mom].MotherIndex();
        if (mom >= 0 && mom < n && std::abs(gens_[mom].PdgId()) == kPdgA) genAMu_.push_back(i);
    }
}

// 3MU: 1 = the lower-mass pair is the generator A pair, 2 = the higher-mass pair, 0 = neither;
// 1E2MU: 1 = the muon pair is the A pair. A reconstructed muon matches the closest A daughter within
// dR < 0.1; a pair matches when its two muons match the two different A daughters.
int TriLepton::MatchedPair(const Cand &c) const {
    auto match = [&](int raw) {
        if (raw < 0) return -1;
        const auto m = muons_[raw];
        float best = kAMatchDR;
        int out = -1;
        for (int g : genAMu_) {
            const float d = DR(m.Eta(), m.Phi(), gens_[g].Eta(), gens_[g].Phi());
            if (d < best) {
                best = d;
                out = g;
            }
        }
        return out;
    };
    for (int p = 0; p < 2; ++p) {
        const int a = match(c.pairMu[p][0]), b = match(c.pairMu[p][1]);
        if (a >= 0 && b >= 0 && a != b) return p + 1;
    }
    return 0;
}

// MET of a lane: PUPPI (UE variation for UnclusteredEn) with the jet, muon and electron propagation
// of that lane (Central: all nominal, as the histograms).
// The nominal raw MET and the nominal jet / muon / electron pieces are computed once per event; a lane
// recomputes only the piece it varies (the other pieces are the nominal ones in every lane), and the
// sum keeps the order raw + jets + muons + electrons, so the values are those of a full recomputation.
void TriLepton::LaneMET(EvtVar v, const Event &ev, float &pt, float &phi) {
    if (!metNomReady_) {
        metRawNom_ = ev.GetMETVector(Event::MET_Type::PUPPI);
        Particle z1, z2, z3;
        PropagateJetSystToMET(jets_, z1);
        PropagateMuonCorrToMET(muons_, z2);
        PropagateElectronCorrToMET(electrons_, z3);
        metNom_ = {z1.Px(), z1.Py(), z2.Px(), z2.Py(), z3.Px(), z3.Py()};
        metNomReady_ = true;
    }
    Particle raw;
    if (v == EvtVar::UnclusteredEnUp)
        raw = ev.GetMETVector(Event::MET_Type::PUPPI, SKNano::Variation::up, Event::MET_Syst::UE);
    else if (v == EvtVar::UnclusteredEnDown)
        raw = ev.GetMETVector(Event::MET_Type::PUPPI, SKNano::Variation::down, Event::MET_Syst::UE);
    else
        raw = metRawNom_;
    double jx = metNom_[0], jy = metNom_[1], mx = metNom_[2], my = metNom_[3], ex = metNom_[4], ey = metNom_[5];
    if (IsJetVar(v)) {
        Particle z;
        PropagateJetSystToMET(jets_, z, JesVar(v), JerVar(v));
        jx = z.Px(); jy = z.Py();
    } else if (IsMuonVar(v)) {
        const V ms = v == EvtVar::MuonEnUp ? V::up : (v == EvtVar::MuonEnDown ? V::down : V::nom);
        const V mr = v == EvtVar::MuonResUp ? V::up : (v == EvtVar::MuonResDown ? V::down : V::nom);
        Particle z;
        PropagateMuonCorrToMET(muons_, z, ms, mr);
        mx = z.Px(); my = z.Py();
    } else if (IsElectronVar(v)) {
        const V es = v == EvtVar::ElectronEnUp ? V::up : (v == EvtVar::ElectronEnDown ? V::down : V::nom);
        const V er = v == EvtVar::ElectronResUp ? V::up : (v == EvtVar::ElectronResDown ? V::down : V::nom);
        Particle z;
        PropagateElectronCorrToMET(electrons_, z, es, er);
        ex = z.Px(); ey = z.Py();
    }
    const double px = raw.Px() + jx + mx + ex;
    const double py = raw.Py() + jy + my + ey;
    pt = static_cast<float>(std::hypot(px, py));
    phi = static_cast<float>(std::atan2(py, px));
}

// Channel trigger decision, once per event (the paths do not depend on the lane).
bool TriLepton::PassChannelTrigger(int ch, const Event &ev) {
    static const RVec<TString> kEMuPaths = {"HLT_Mu23_TrkIsoVVL_Ele12_CaloIdL_TrackIdL_IsoVL_DZ",
                                            "HLT_Mu8_TrkIsoVVL_Ele23_CaloIdL_TrackIdL_IsoVL_DZ"};
    static const TString kDblMuPath = "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass3p8";
    std::int8_t &t = ch == k1E2Mu ? trigEMu_ : trigDblMu_;
    if (t < 0) t = (ch == k1E2Mu ? ev.PassTrigger(kEMuPaths) : ev.PassTrigger(kDblMuPath)) ? 1 : 0;
    return t == 1;
}

// GenLeptonType per raw lepton index (nominal kinematics, so lane independent), once per event.
int TriLepton::LeptonType(bool electron, std::size_t i) {
    if (!truthReady_) {
        truthTool_.SetEvent(&gens_);
        muType_.assign(muons_.size(), kTypeUnset);
        elType_.assign(electrons_.size(), kTypeUnset);
        truthReady_ = true;
    }
    int &t = electron ? elType_[i] : muType_[i];
    if (t == kTypeUnset) {
        if (electron) {
            const auto e = electrons_[i];
            t = truthTool_.Type(true, e.Pt(), e.Eta(), e.Phi());
        } else {
            const auto m = muons_[i];
            t = truthTool_.Type(false, m.Pt(), m.Eta(), m.Phi());
        }
    }
    return t;
}

// ---------------------------------------------------------------------------
// Lepton-count pre-check (PLAN_Optimization C1): a necessary condition for SelectLane to find a channel
// in any lane this job evaluates (Central and the event-loop lanes of RunSyst). The loose ID bits and
// |eta| are lane independent; the pT is the largest lane pT of the lepton (muons > 10 GeV; the e mu mu
// electron needs > 15 GeV in its lane). An event failing it has no channel in any lane, so it fills
// nothing anywhere and skips the event filters, the jet veto map (JEC/JER and JetID of all jets) and
// the lanes. The corrections are deterministic per event (counter-based / per-event seeds), so the
// other events are unchanged.
bool TriLepton::PassLeptonPreCheck() const {
    int nMu = 0;
    for (std::size_t i = 0; i < muBits_.size(); ++i) {
        if (!(muBits_[i] & kLoose)) continue;
        const auto m = muons_[i];
        if (!(std::fabs(m.Eta()) < 2.4f)) continue;
        bool above = m.Pt() > 10.f;
        for (std::size_t k = 0; k < preMuVars_.size() && !above; ++k) above = MuPtVar(m, preMuVars_[k]) > 10.f;
        if (above) ++nMu;
    }
    if (run3Mu_ && nMu >= 3) return true;
    if (!run1E2Mu_ || nMu < 2) return false;
    for (std::size_t i = 0; i < elBits_.size(); ++i) {
        if (!(elBits_[i] & kLoose)) continue;
        const auto e = electrons_[i];
        if (!(std::fabs(e.Eta()) < 2.5f)) continue;
        if (e.Pt() > 15.f) return true;
        for (const EvtVar v : preElVars_)
            if (ElPtVar(e, v) > 15.f) return true;
    }
    return false;
}

// ---------------------------------------------------------------------------
// Selection of one lane, up to the region flags. The Central lane fills the cutflow and the truth
// prefilter histogram and is the selection of the histograms; the other lanes use the lane pT of the
// leptons (selection, ordering, kinematics), the lane jets and the lane MET. The truth classification
// uses the nominal lepton kinematics in every lane.
// TrainTree (MC, Central lane): loose-not-tight events and events failing the conversion sample
// filter continue to the jets for c.passTrain (>= 2 jets, any N_b) but enter no histogram, cutflow
// or region (c.inReg all false), so the histogram output is unchanged.
bool TriLepton::SelectLane(EvtVar v, const Event &ev, float w0, Cand &c) {
    const bool central = v == EvtVar::Central;
    const bool trainLane = trainTree_ && central && !IsDATA;
    const EvtVar mv = IsMuonVar(v) ? v : EvtVar::Central;
    const EvtVar evv = IsElectronVar(v) ? v : EvtVar::Central;
    lanePtMu_.resize(muBits_.size());
    lanePtEl_.resize(elBits_.size());
    for (std::size_t i = 0; i < muBits_.size(); ++i)
        lanePtMu_[i] = (muBits_[i] & kLoose) ? MuPtVar(muons_[i], mv) : 0.f;
    for (std::size_t i = 0; i < elBits_.size(); ++i)
        lanePtEl_[i] = (elBits_[i] & kLoose) ? ElPtVar(electrons_[i], evv) : 0.f;

    c.mu.clear();
    c.elVeto.clear();
    c.el.clear();
    for (std::size_t i = 0; i < muBits_.size(); ++i)
        if ((muBits_[i] & kLoose) && std::fabs(muons_[i].Eta()) < 2.4f && lanePtMu_[i] > 10.f) c.mu.push_back(i);
    for (std::size_t i = 0; i < elBits_.size(); ++i)
        if ((elBits_[i] & kLoose) && std::fabs(electrons_[i].Eta()) < 2.5f && lanePtEl_[i] > 10.f) {
            c.elVeto.push_back(i);
            if (lanePtEl_[i] > 15.f) c.el.push_back(i);
        }
    std::sort(c.mu.begin(), c.mu.end(), [&](std::size_t a, std::size_t b) { return lanePtMu_[a] > lanePtMu_[b]; });
    std::sort(c.el.begin(), c.el.end(), [&](std::size_t a, std::size_t b) { return lanePtEl_[a] > lanePtEl_[b]; });
    const auto &mu = c.mu;
    const auto &el = c.el;

    const bool is1E2Mu = run1E2Mu_ && mu.size() == 2 && c.elVeto.size() == 1 && el.size() == 1;
    const bool is3Mu = run3Mu_ && mu.size() == 3 && c.elVeto.empty();
    if (!is1E2Mu && !is3Mu) return false;
    const int ch = is1E2Mu ? k1E2Mu : k3Mu;
    c.ch = ch;

    bool allTight = true;
    for (auto i : mu) if (!(muBits_[i] & kTight)) allTight = false;
    for (auto i : el) if (!(elBits_[i] & kTight)) allTight = false;
    c.allTight = allTight;
    if (!IsDATA && !allTight && !trainLane) return false; // MC: prompt mode only (TrainTree: loose)
    // data, tight: no preselection cutflow (blinded SR events would enter it); region bins only;
    // MC loose-not-tight (TrainTree): no cutflow
    auto &cf = allTight ? cutflow_[ch] : cutflowLNT_[ch];
    const bool fillPre = central && !(IsDATA && allTight) && (IsDATA || allTight);
    auto cut = [&](int bin) { if (fillPre) cf.Fill(bin, allTight ? w0 : 1.f); };
    cut(0);

    if (ch == k1E2Mu) {
        if (!PassChannelTrigger(ch, ev)) return false;
        cut(1);
        const float pm1 = lanePtMu_[mu[0]], pe = lanePtEl_[el[0]];
        if (!((pm1 > 25.f && pe > 15.f) || (pm1 > 10.f && pe > 25.f))) return false;
    } else {
        if (!PassChannelTrigger(ch, ev)) return false;
        cut(1);
        if (!(lanePtMu_[mu[0]] > 20.f && lanePtMu_[mu[1]] > 10.f && lanePtMu_[mu[2]] > 10.f)) return false;
    }
    cut(2);

    // pT_corr-scaled four-vectors (identity for tight leptons)
    auto &pm = c.pm;
    auto &pe = c.pe;
    pm.clear();
    pe.clear();
    for (auto i : mu) {
        const auto m = muons_[i];
        pm.push_back(P4(PtCorr(lanePtMu_[i], m.MiniPFRelIso()), m.Eta(), m.Phi(), m.M()));
    }
    for (auto i : el) {
        const auto e = electrons_[i];
        pe.push_back(P4(PtCorr(lanePtEl_[i], e.MiniPFRelIso()), e.Eta(), e.Phi(), 0.f));
    }

    Vals &x = c.x;
    x = Vals{};
    std::fill(std::begin(x.has), std::end(x.has), false);
    bool onZ = false, allOffZ = false;
    if (ch == k1E2Mu) {
        if (muons_[mu[0]].Charge() + muons_[mu[1]].Charge() != 0) return false;
        const float mll = (pm[0] + pm[1]).M();
        if (!(mll > 12.f)) return false;
        onZ = std::fabs(mll - kMZ) < 10.f;
        allOffZ = !onZ;
        x.v[kPairMass] = mll; x.has[kPairMass] = true;
        x.v[kElPt] = pe[0].Pt(); x.has[kElPt] = true;
        x.v[kElScEta] = electrons_[el[0]].ScEta(); x.has[kElScEta] = true;
        x.v[kM3l] = (pm[0] + pm[1] + pe[0]).M(); x.has[kM3l] = true;
        x.v[kZMass] = mll; x.has[kZMass] = true;
        x.v[kNonZPt] = pe[0].Pt(); x.has[kNonZPt] = true;
        x.v[kNonZEta] = pe[0].Eta(); x.has[kNonZEta] = true;
        c.mass1 = mll;
        c.pT1 = static_cast<float>((pm[0] + pm[1]).Pt());
        c.mass2 = c.pT2 = -1.f;
        c.pairMu = {{{{static_cast<int>(mu[0]), static_cast<int>(mu[1])}}, {{-1, -1}}}};
    } else {
        const int q = muons_[mu[0]].Charge() + muons_[mu[1]].Charge() + muons_[mu[2]].Charge();
        if (std::abs(q) != 1) return false;
        int os = -1;
        for (int a = 0; a < 3; ++a)
            if (muons_[mu[a]].Charge() != muons_[mu[(a + 1) % 3]].Charge() &&
                muons_[mu[a]].Charge() != muons_[mu[(a + 2) % 3]].Charge()) os = a;
        const int ss1 = (os + 1) % 3, ss2 = (os + 2) % 3;
        const float m1 = (pm[ss1] + pm[os]).M(), m2 = (pm[ss2] + pm[os]).M();
        if (!(m1 > 12.f && m2 > 12.f)) return false;
        onZ = std::fabs(m1 - kMZ) < 10.f || std::fabs(m2 - kMZ) < 10.f;
        allOffZ = std::fabs(m1 - kMZ) > 10.f && std::fabs(m2 - kMZ) > 10.f;
        x.v[kPairLowM] = std::min(m1, m2); x.has[kPairLowM] = true;
        x.v[kPairHighM] = std::max(m1, m2); x.has[kPairHighM] = true;
        x.v[kMu3Pt] = pm[2].Pt(); x.has[kMu3Pt] = true;
        x.v[kMu3Eta] = pm[2].Eta(); x.has[kMu3Eta] = true;
        x.v[kM3l] = (pm[0] + pm[1] + pm[2]).M(); x.has[kM3l] = true;
        // Z candidate: the OS pair closer to the Z mass; the other same-sign muon is outside it
        const bool z1 = std::fabs(m1 - kMZ) < std::fabs(m2 - kMZ);
        const int nonZ = z1 ? ss2 : ss1;
        x.v[kZMass] = z1 ? m1 : m2; x.has[kZMass] = true;
        x.v[kNonZPt] = pm[nonZ].Pt(); x.has[kNonZPt] = true;
        x.v[kNonZEta] = pm[nonZ].Eta(); x.has[kNonZEta] = true;
        // SR RNTuple: pair 1 = lower mass, pair 2 = higher mass
        const int lo = m1 <= m2 ? ss1 : ss2, hi = m1 <= m2 ? ss2 : ss1;
        c.mass1 = std::min(m1, m2);
        c.mass2 = std::max(m1, m2);
        c.pT1 = static_cast<float>((pm[lo] + pm[os]).Pt());
        c.pT2 = static_cast<float>((pm[hi] + pm[os]).Pt());
        c.pairMu = {{{{static_cast<int>(mu[lo]), static_cast<int>(mu[os])}},
                     {{static_cast<int>(mu[hi]), static_cast<int>(mu[os])}}}};
    }
    x.v[kMu1Pt] = pm[0].Pt(); x.has[kMu1Pt] = true;
    x.v[kMu2Pt] = pm[1].Pt(); x.has[kMu2Pt] = true;
    x.v[kMu1Eta] = pm[0].Eta(); x.has[kMu1Eta] = true;
    x.v[kMu2Eta] = pm[1].Eta(); x.has[kMu2Eta] = true;
    c.onZ = onZ;
    c.allOffZ = allOffZ;
    cut(3);

    // truth (MC): lepton types, conversion filter with the veto (C2). In the event-loop lanes the truth
    // only enters the conversion filter, so it is skipped there for the other samples (passConv = true).
    int category = 0; // 0 prompt, 1 conversion, 2 conversion + fake (vetoed), 3 fake, 4 type 0 present
    auto &types = c.types;
    auto &elTypeFlav = c.elTypeFlav;
    types.clear();
    elTypeFlav.clear();
    if (!IsDATA && (central || isConvSample_)) {
        bool conv = false, fake = false, err = false;
        for (auto i : mu) types.push_back(LeptonType(false, i));
        for (auto i : el) {
            const int t = LeptonType(true, i);
            types.push_back(t);
            elTypeFlav.emplace_back(t, static_cast<int>(electrons_[i].GenPartFlav()));
        }
        for (int t : types) {
            if (GenLeptonType::IsConversion(t)) conv = true;
            else if (GenLeptonType::IsHadronicOrUnmatched(t)) fake = true;
            else if (t == 0) err = true;
        }
        category = conv ? (fake ? 2 : 1) : (fake ? 3 : (err ? 4 : 0));
        if (central && allTight) truthPre_[ch].Fill(static_cast<double>(category), static_cast<double>(w0));
        c.passConv = !(isConvSample_ && category != 1);
        if (!c.passConv && !trainLane) return false;
    } else {
        c.passConv = true;
    }
    c.category = category;
    if (c.passConv) cut(4);
    const bool histEvt = IsDATA || (allTight && c.passConv); // MC: as before TrainTree

    // jets cleaned from the veto leptons
    const V jes = JesVar(v), jer = JerVar(v);
    auto idx = SelectJetIndices(jets_, TightJetSeed(jets_), JetView::JetID::NOCUT, 20.f, 2.5f, jes, jer);
    idx = RemoveOverlapIndices(jets_, idx, electrons_, c.elVeto, 0.4f);
    idx = RemoveOverlapIndices(jets_, idx, muons_, mu, 0.4f);
    c.sj = SelectJetViews(jets_, std::move(idx), jes, jer);
    const auto &sj = c.sj;
    c.tagged.assign(sj.size(), false);
    int nB = 0;
    for (std::size_t k = 0; k < sj.size(); ++k)
        if (sj[k].GetTaggerResult(JetTagging::JetFlavTagger::ParT, JetTagging::JetFlavTaggerScoreType::B) > bTagWP) {
            c.tagged[k] = true;
            ++nB;
        }
    const int nJ = static_cast<int>(sj.size());
    c.nJ = nJ;
    c.nB = nB;
    auto &inReg = c.inReg;
    if (!central) {
        // event-loop lane (MC, tight, conversion filter passed): only the SR decision is used
        // (executeEvent), which needs no MET; the lane MET is computed for the SR RNTuple entry only
        inReg.fill(false);
        inReg[kSR] = nJ >= 2 && nB >= 1;
        c.anyReg = inReg[kSR];
        c.passTrain = false;
        if (!inReg[kSR]) return false;
        LaneMET(v, ev, c.metPt, c.metPhi);
        return true;
    }
    if (nJ > 0) { // leading jet: sj is sorted by descending lane pT (SelectJetViews)
        x.v[kJet1Pt] = sj[0].Pt(); x.has[kJet1Pt] = true;
        x.v[kJet1Eta] = sj[0].Eta(); x.has[kJet1Eta] = true;
    }
    x.v[kNJets] = static_cast<float>(nJ); x.has[kNJets] = true;
    x.v[kNBJets] = static_cast<float>(nB); x.has[kNBJets] = true;
    // b-tag efficiency cross-check (S1 (b)): jets of the preselected tight MC events, gen x norm x PU
    if (central && btagEffHists_ && !IsDATA && histEvt)
        FillBTagEffHists(sj, w0 * PUWeightCached(ev, 0));
    LaneMET(v, ev, c.metPt, c.metPhi);
    const float met = c.metPt;
    x.v[kMET] = met; x.has[kMET] = true;

    inReg[kSR] = nJ >= 2 && nB >= 1;
    inReg[kZFake] = nJ >= 2 && nB == 0 && onZ;
    inReg[kZG] = met < 40.f && nB == 0 && allOffZ && std::fabs(x.v[kM3l] - kMZ) < 10.f;
    inReg[kWZ] = met > 40.f && nB == 0 && onZ;
    if (IsDATA && allTight) inReg[kSR] = false; // blinded
    if (!histEvt) inReg.fill(false);             // TrainTree-only MC events
    bool any = false;
    for (int r = 0; r < kNReg; ++r) any = any || inReg[r];
    c.anyReg = any;
    c.passTrain = trainLane && nJ >= 2;
    return any || c.passTrain;
}

// ---------------------------------------------------------------------------
// MC weight of a tight event (C5), in the factor order of the histograms. With allVar the per-factor
// values (index 0 nominal, 1 up, 2 down; b tag: BTagLane) for the SR RNTuple weight fields.
float TriLepton::MCWeight(const Event &ev, float w0, const Cand &c, bool allVar,
                          std::array<std::array<float, kNBTagLanes>, kNWFactors> &fv) const {
    // The factors come from the per-event caches of HcToWABase (same values as the direct calls: the
    // lepton SFs and the trigger SF use the nominal pT, the PU weight is lane independent, the b-tag
    // weight depends only on the jets); the multiplication order of w is unchanged.
    for (auto &a : fv) a.fill(1.f);
    float w = w0;
    const float pu = PUWeightCached(ev, 0);
    w *= pu;
    fv[kWPU][0] = pu;
    if (allVar) {
        fv[kWPU][1] = PUWeightCached(ev, 1);
        fv[kWPU][2] = PUWeightCached(ev, 2);
    }
    for (auto i : c.mu) {
        const auto m = muons_[i];
        const float sf = MuonIDSFCached(i, m, 0);
        w *= sf;
        fv[kWMuID][0] *= sf;
        if (allVar) {
            fv[kWMuID][1] *= MuonIDSFCached(i, m, 1);
            fv[kWMuID][2] *= MuonIDSFCached(i, m, 2);
        }
    }
    for (auto i : c.el) {
        const auto e = electrons_[i];
        const float reco = ElectronRecoSFCached(i, e, 0);
        const float id = ElectronIDSFCached(i, e, 0);
        w *= reco * id;
        fv[kWElReco][0] *= reco;
        fv[kWElID][0] *= id;
        if (allVar) {
            fv[kWElReco][1] *= ElectronRecoSFCached(i, e, 1);
            fv[kWElReco][2] *= ElectronRecoSFCached(i, e, 2);
            fv[kWElID][1] *= ElectronIDSFCached(i, e, 1);
            fv[kWElID][2] *= ElectronIDSFCached(i, e, 2);
        }
    }
    const int set = c.ch == k1E2Mu ? kTrigEMu : kTrigDblMu;
    std::array<float, 3> trig;
    TrigSFCached(set, muons_, c.mu, electrons_, c.el, allVar, trig);
    w *= trig[0];
    fv[kWTrig][0] = trig[0];
    if (allVar) {
        fv[kWTrig][1] = trig[1];
        fv[kWTrig][2] = trig[2];
    }
    BTagWeightsCached(c.sj, [&](std::size_t k) { return static_cast<bool>(c.tagged[k]); }, allVar, fv[kWBTag]);
    w *= fv[kWBTag][kBTagNom];
    if (!allVar)
        for (int f = 0; f < kNWFactors; ++f)
            for (int k = 1; k < kNBTagLanes; ++k) fv[f][k] = fv[f][0];
    return w;
}

void TriLepton::SetTreeBase(const Cand &c) {
    tv_.mass1 = c.mass1;
    tv_.mass2 = c.mass2;
    tv_.pT1 = c.pT1;
    tv_.pT2 = c.pT2;
    tv_.nJets = c.nJ;
    tv_.nBJets = c.nB;
    tv_.run = static_cast<int>(RunNumber.get());
    tv_.lumi = static_cast<int>(luminosityBlock.get());
    tv_.event = static_cast<std::uint64_t>(event.get());
    if (isSignal_) tv_.matchedPair = MatchedPair(c);
    // object fields (PLAN_ParticleNet P1): every vector is rewritten for every entry
    tv_.lepPt.clear(); tv_.lepEta.clear(); tv_.lepPhi.clear(); tv_.lepMass.clear();
    tv_.lepCharge.clear(); tv_.lepIsMuon.clear(); tv_.lepIsTight.clear();
    for (std::size_t a = 0; a < c.mu.size(); ++a) {
        const auto m = muons_[c.mu[a]];
        tv_.lepPt.push_back(static_cast<float>(c.pm[a].Pt()));
        tv_.lepEta.push_back(m.Eta());
        tv_.lepPhi.push_back(m.Phi());
        tv_.lepMass.push_back(m.M());
        tv_.lepCharge.push_back(m.Charge());
        tv_.lepIsMuon.push_back(true);
        tv_.lepIsTight.push_back((muBits_[c.mu[a]] & kTight) != 0);
    }
    for (std::size_t a = 0; a < c.el.size(); ++a) {
        const auto e = electrons_[c.el[a]];
        tv_.lepPt.push_back(static_cast<float>(c.pe[a].Pt()));
        tv_.lepEta.push_back(e.Eta());
        tv_.lepPhi.push_back(e.Phi());
        tv_.lepMass.push_back(0.f); // as the analysis four-vector
        tv_.lepCharge.push_back(e.Charge());
        tv_.lepIsMuon.push_back(false);
        tv_.lepIsTight.push_back((elBits_[c.el[a]] & kTight) != 0);
    }
    if (tv_.lepPt.size() != 3) throw SKNano::LogicError("[TriLepton] SR RNTuple entry without 3 leptons");
    // c.sj is already sorted by descending lane pT (SelectJetViews; a stable re-sort is the identity)
    tv_.jetPt.clear(); tv_.jetEta.clear(); tv_.jetPhi.clear(); tv_.jetMass.clear(); tv_.jetIsB.clear();
    for (std::size_t k = 0; k < c.sj.size(); ++k) {
        const auto j = c.sj[k];
        tv_.jetPt.push_back(j.Pt());
        tv_.jetEta.push_back(j.Eta());
        tv_.jetPhi.push_back(j.Phi());
        tv_.jetMass.push_back(j.M());
        tv_.jetIsB.push_back(c.tagged[k]);
    }
    tv_.metPt = c.metPt;
    tv_.metPhi = c.metPhi;
}

// Loose-not-tight leptons of the fake weight: |eta| (electrons |eta_SC|) and pT_corr.
void TriLepton::LooseNotTight(const Cand &c, std::vector<LNT> &lnt) const {
    lnt.clear();
    for (std::size_t a = 0; a < c.mu.size(); ++a)
        if (!(muBits_[c.mu[a]] & kTight)) lnt.push_back({true, std::fabs(muons_[c.mu[a]].Eta()), static_cast<float>(c.pm[a].Pt())});
    for (std::size_t a = 0; a < c.el.size(); ++a)
        if (!(elBits_[c.el[a]] & kTight)) lnt.push_back({false, std::fabs(electrons_[c.el[a]].ScEta()), static_cast<float>(c.pe[a].Pt())});
}

// ---------------------------------------------------------------------------
// Training RNTuple entry (TrainTree, MC Central lane; PLAN_ParticleNet P1).
void TriLepton::FillTrain(const Event &ev, float w0, const Cand &c) {
    SetTreeBase(c);
    int nTight = 0;
    for (bool t : tv_.lepIsTight) nTight += t ? 1 : 0;
    tv_.nTight = nTight;
    tv_.allTight = c.allTight;
    tv_.passSR = c.inReg[kSR];
    // generator x xsec x lumi x PU only (no SFs: the classifier must not depend on them)
    tv_.wGenPU = w0 * PUWeightCached(ev, 0);
    // fake weight with the Central 2024 rates (as the data Nonprompt lane); 1 for all-tight events
    float fw = 1.f;
    if (!c.allTight) {
        std::vector<LNT> lnt;
        LooseNotTight(c, lnt);
        fw = -1.f;
        for (const auto &l : lnt) {
            const float f = Rate(l.muon, l.absEta, l.ptcorr, kRateKey[0]);
            fw *= -f / (1.f - f);
        }
    }
    tv_.wFake = fw;
    tv_.category = c.category;
    tv_.lepGenType = c.types; // muons, then the electron: the lepton order
    trainTrees_[c.ch].Fill();
}

// ---------------------------------------------------------------------------
// Histograms and the Central / Nonprompt SR RNTuples of the Central lane.
void TriLepton::ProcessCentral(const Event &ev, float w0, const Cand &c) {
    const int ch = c.ch;
    const auto &x = c.x;
    const auto &inReg = c.inReg;
    if (c.allTight) {
        std::array<std::array<float, kNBTagLanes>, kNWFactors> fv{};
        const bool allVar = srTree_ && runSyst_ && inReg[kSR];
        const float w = IsDATA ? w0 : MCWeight(ev, w0, c, allVar, fv);
        for (int r = 0; r < kNReg; ++r) {
            if (!inReg[r]) continue;
            cutflow_[ch].Fill(5 + r, w);
            Fill(h_[ch][r][kCentral], x, w);
            if (isDY2J_ && !dygPhase_) Fill(h_[ch][r][kDYGVeto], x, w);
            if (!IsDATA) {
                truth_[ch][r].category.Fill(static_cast<double>(c.category), static_cast<double>(w));
                for (int t : c.types) truth_[ch][r].lepType.Fill(static_cast<double>(t), static_cast<double>(w));
                for (const auto &tf : c.elTypeFlav) truth_[ch][r].elTypeVsFlav.Fill(static_cast<double>(tf.first), static_cast<double>(tf.second), static_cast<double>(w));
            }
        }
        if (srTree_ && inReg[kSR]) {
            if (IsDATA) throw SKNano::LogicError("[TriLepton] tight data event in the SR (blinded)");
            SetTreeBase(c);
            tv_.weight = w;
            const auto &wf = wFields_[ch];
            for (std::size_t k = 0; k < wf.size(); ++k) {
                // full weight with one factor varied
                float wv = w0;
                for (int f = 0; f < kNWFactors; ++f) wv *= fv[f][f == wf[k].factor ? wf[k].index : 0];
                tv_.wVar[k] = wv;
            }
            if (isSignal_) {
                tv_.wScale.assign(LHEScaleWeight.size(), 0.f);
                for (std::size_t i = 0; i < tv_.wScale.size(); ++i) tv_.wScale[i] = LHEScaleWeight[i];
                tv_.wPdf.assign(LHEPdfWeight.size(), 0.f);
                for (std::size_t i = 0; i < tv_.wPdf.size(); ++i) tv_.wPdf[i] = LHEPdfWeight[i];
                tv_.wPs.assign(PSWeight.size(), 0.f);
                for (std::size_t i = 0; i < tv_.wPs.size(); ++i) tv_.wPs[i] = PSWeight[i];
            }
            treeLanes_[ch][0].handle.Fill();
        }
        return;
    }

    // data, loose-not-tight: fake weight per rate set (Central, Total_Up, Total_Down) and lane
    std::vector<LNT> lnt;
    LooseNotTight(c, lnt);
    std::vector<std::array<float, 3>> fr(lnt.size());
    for (std::size_t p = 0; p < lnt.size(); ++p)
        for (int k = 0; k < 3; ++k) fr[p][k] = Rate(lnt[p].muon, lnt[p].absEta, lnt[p].ptcorr, kRateKey[k]);
    std::array<float, kNNonpromptLanes> fws;
    for (int j = 0; j < kNNonpromptLanes; ++j) {
        const int l = kNonprompt + j;
        float fw = -1.f;
        for (std::size_t p = 0; p < lnt.size(); ++p) {
            const float f = fr[p][lnt[p].muon ? kLaneRateMu[j] : kLaneRateEl[j]];
            fw *= -f / (1.f - f);
        }
        fws[j] = fw;
        for (int r = 0; r < kNReg; ++r) {
            if (!inReg[r]) continue;
            if (l == kNonprompt) cutflowLNT_[ch].Fill(5 + r, fw);
            Fill(h_[ch][r][l], x, fw);
        }
    }
    if (srTree_ && inReg[kSR]) {
        SetTreeBase(c);
        tv_.weight = fws[0];
        for (int j = 1; j < kNNonpromptLanes; ++j) tv_.wVar[j - 1] = fws[j];
        treeLanes_[ch][0].handle.Fill();
    }
}

void TriLepton::executeEvent() {
    Event ev = GetEvent();
    ResetEventCaches();
    trigEMu_ = trigDblMu_ = -1;
    truthReady_ = false;
    metNomReady_ = false;
    if (lumi_ < 0.f) lumi_ = IsDATA ? 1.f : ev.GetTriggerLumi("Full");
    const float w0 = IsDATA ? 1.f : MCweight() * lumi_;

    // photon-pT stitching of TTG / DYG (before anything else, also for the diagnostics)
    if (hasLHEPhoton_) {
        const float ptg = LeadingLHEPhotonPt();
        const bool keep = stitchMax_ < 0.f || ptg < stitchMax_;
        hStitch_.Fill(keep ? 1. : 0., w0);
        if (!keep) return;
    }
    dygPhase_ = false;
    if (!IsDATA && (isDY2J_ || hGenPhoPt_)) {
        gens_ = GetAllGenViews();
        dygPhase_ = GenPhotonInDYGPhaseSpace();
    }

    // leptons and the lepton-count pre-check (C1) before the event filters and the jet veto map; the
    // stitching and the generator-photon diagnostics above stay before it (no other fill happens before
    // SelectLane, which fills nothing for an event without a channel)
    muons_ = GetAllMuonViews();
    electrons_ = GetAllElectronViews();
    EvaluateMuonIDs(muons_, muBits_);
    EvaluateElectronIDs(electrons_, Rho_fixedGridRhoFastjetAll, elBits_);
    if (!PassLeptonPreCheck()) return;

    jets_ = GetAllJetViews();
    if (!PassEventFilters(jets_, ev)) return;
    if (!PassJetVetoMap(jets_, "jetvetomap")) return;
    if (!IsDATA) gens_ = GetAllGenViews(); // truth and signal matching (cached per entry by the framework)

    Cand &c = cand_;
    if (SelectLane(EvtVar::Central, ev, w0, c)) {
        if (isSignal_ && ((srTree_ && c.inReg[kSR]) || c.passTrain)) FindGenAMuons();
        if (c.anyReg) ProcessCentral(ev, w0, c);
        if (c.passTrain) FillTrain(ev, w0, c);
    }

    // event-loop variations: SR RNTuples only (MC, SRTree + RunSyst)
    if (!srTree_ || !runSyst_ || IsDATA) return;
    // treeLanes_[ch][li] is the lane of activeEvtVars_[li] in both channels (BookTrees)
    bool genReady = false;
    for (std::size_t li = 1; li < activeEvtVars_.size(); ++li) {
        const EvtVar v = activeEvtVars_[li];
        if (!SelectLane(v, ev, w0, c) || !c.inReg[kSR]) continue;
        std::array<std::array<float, kNBTagLanes>, kNWFactors> fv{};
        const float w = MCWeight(ev, w0, c, false, fv);
        if (isSignal_ && !genReady) {
            FindGenAMuons();
            genReady = true;
        }
        SetTreeBase(c);
        tv_.weight = w;
        treeLanes_[c.ch][li].handle.Fill();
    }
}
