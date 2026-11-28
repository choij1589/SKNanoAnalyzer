#include <HcToWA/HcToWABase.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

#include <yaml-cpp/yaml.h>

HcToWABase::HcToWABase() {}
HcToWABase::~HcToWABase() {}

void HcToWABase::initializeAnalyzer() {
    if (Run != 3)
        throw SKNano::ConfigError("[HcToWABase] only Run 3 (2024) is supported");
    is2024 = (DataEra == "2024");

    if (!myCorr)
        myCorr = new MyCorrection(DataEra, DataPeriod,
                                  IsDATA ? DataStream : MCSample, IsDATA);

    // Required: a file without the private electron branches fails here.
    elCols.reset(new ElectronCustomColumns{
        GetColumnHandle<float>("Electron_DeltaEtaInSC", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_DeltaPhiInSC", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_DeltaPhiInSeed", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_ecalPFClusIso", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_hcalPFClusIso", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_dr03HcalTowerSumEt", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_superclusterPhi", ColumnRequirement::Required),
        GetColumnHandle<float>("Electron_superclusterEnergy", ColumnRequirement::Required)});

    bTagWP = myCorr->GetBTaggingWP(JetTagging::JetFlavTagger::ParT,
                                   JetTagging::JetFlavTaggerWP::Medium);
    isTTPowheg = !IsDATA && MCSample.Contains("TT") && MCSample.Contains("powheg");
    // The lepton ID SF and trigger-efficiency maps are opt-in (LoadIDScaleFactors,
    // LoadTriggerEfficiencies): only the analyzers that apply them (DiLepton, TriLepton) load them,
    // not the producers of those maps (TnP, MeasTrigEff) or the analyzers that never use them.
    cout << "[HcToWABase] UParT Medium WP = " << bTagWP
         << ", TT powheg = " << isTTPowheg << endl;
}

// ---------------------------------------------------------------------------
// Muon IDs (old DataFormats/src/Muon.cc:179-204). Loose = Run 3 loose with
// SIP3D < 5 (decided 2026-11-24). TkRelIso is relative (trigger emulation).
void HcToWABase::EvaluateMuonIDs(const MuonViewCollection &muons,
                                 std::vector<std::uint8_t> &bits) const {
    const std::size_t n = muons.size();
    bits.assign(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const auto mu = muons[i];
        if (!mu.isPOGMediumId()) continue;
        if (!(std::fabs(mu.dZ()) < 0.1f)) continue;
        if (!(mu.TkRelIso() < 0.4f)) continue;
        const float sip = mu.SIP3D();
        const float iso = mu.MiniPFRelIso();
        std::uint8_t b = 0;
        if (sip < 5.f && iso < 0.4f) b |= kLoose;
        if (sip < 3.f && iso < 0.1f) b |= kTight;
        bits[i] = b;
    }
}

// ---------------------------------------------------------------------------
// HLT CaloIdL_TrackIdL_IsoVL emulation (old Electron.cc:120-147), on the
// private v15 branches. pT in the relative cuts is the uncorrected NanoAOD
// (MiniAOD) pT, as in the old code (Run 3 NanoAOD electrons are uncalibrated),
// so the ID does not move with the energy-scale variations. The effective
// areas are those of B2G-25-013 (AN-25-154: "maintained up to Run3 2023").
bool HcToWABase::PassElectronTriggerEmulation(const ElectronView &e,
                                              std::size_t i, float rho) const {
    const float absScEta = std::fabs(e.ScEta());
    if (absScEta >= 1.444f && absScEta < 1.566f) return false; // ECAL gap
    const bool barrel = absScEta < 1.444f;
    const float pt = e.MiniAODPt();
    const float dEtaInSC = (*elCols).deltaEtaInSC[i];
    const float dPhiInSeed = (*elCols).deltaPhiInSeed[i];
    const float ecalIso = (*elCols).ecalPFClusIso[i];
    const float hcalIso = (*elCols).hcalPFClusIso[i];
    if (barrel) {
        if (!(e.sieie() < 0.013f)) return false;
        if (!(std::fabs(dEtaInSC) < 0.01f)) return false;
        if (!(std::fabs(dPhiInSeed) < 0.07f)) return false;
        if (!(e.hoe() < 0.13f)) return false;
        if (!(std::max(0.f, ecalIso - rho * 0.16544f) < 0.5f * pt)) return false;
        if (!(std::max(0.f, hcalIso - rho * 0.05956f) < 0.3f * pt)) return false;
    } else {
        if (!(e.sieie() < 0.035f)) return false;
        if (!(std::fabs(dEtaInSC) < 0.015f)) return false;
        if (!(std::fabs(dPhiInSeed) < 0.1f)) return false;
        if (!(e.hoe() < 0.13f)) return false;
        if (!(std::max(0.f, ecalIso - rho * 0.13212f) < 0.5f * pt)) return false;
        if (!(std::max(0.f, hcalIso - rho * 0.13052f) < 0.3f * pt)) return false;
    }
    if (!(e.dr03TkSumPt() < 0.2f * pt)) return false;
    return true;
}

// Old Electron.cc:149-204 (tight; loose = Run 3 loose).
void HcToWABase::EvaluateElectronIDs(const ElectronViewCollection &electrons,
                                     float rho,
                                     std::vector<std::uint8_t> &bits) const {
    const std::size_t n = electrons.size();
    bits.assign(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const auto e = electrons[i];
        // Baseline
        if (!PassElectronTriggerEmulation(e, i, rho)) continue;
        if (!e.ConvVeto()) continue;
        if (!(e.LostHits() < 2)) continue;
        if (!(std::fabs(e.dZ()) < 0.1f)) continue;
        const float sip = e.SIP3D();
        const float iso = e.MiniPFRelIso();
        const bool wp90 = e.isMVANoIsoWP90();
        std::uint8_t b = 0;
        if (wp90 && sip < 4.f && iso < 0.1f) b |= kTight;
        if (sip < 6.f && iso < 0.4f) {
            const float absScEta = std::fabs(e.ScEta());
            const float cut = absScEta < 0.8f ? 0.8f : (absScEta < 1.444f ? 0.5f : -0.8f);
            if (wp90 || e.MvaNoIso() > cut) b |= kLoose;
        }
        bits[i] = b;
    }
}

// ---------------------------------------------------------------------------
AnalyzerCore::RNTupleHandle HcToWABase::BookAnalysisRNTuple(const std::string &name,
                                                            RNTupleOutputProfile profile) {
    auto h = BookRNTuple(name, profile);
    h.SetCompression(ROOT::RCompressionSetting::EAlgorithm::kZSTD, 5);
    return h;
}

// ---------------------------------------------------------------------------
bool HcToWABase::PassEventFilters(const JetViewCollection &jets, const Event &ev) {
    if (!PassNoiseFilter(jets, ev)) return false;
    // JME Run 3 list, 2024: "use the stored flag" (data and simulation).
    if (is2024 && !static_cast<bool>(Flag_ecalBadCalibFilter)) return false;
    return true;
}

// ---------------------------------------------------------------------------
// Old MyCorrection.cc:1366-1394 (first hard-process top and antitop).
float HcToWABase::TopPtWeight() {
    if (!isTTPowheg) return 1.f;
    const auto gens = GetAllGenViews();
    float topPt = -1.f, antitopPt = -1.f;
    for (std::size_t i = 0; i < gens.size(); ++i) {
        const auto g = gens[i];
        if (!g.isHardProcess()) continue;
        const int pid = g.PdgId();
        if (pid == 6 && topPt < 0.f) topPt = g.Pt();
        else if (pid == -6 && antitopPt < 0.f) antitopPt = g.Pt();
        if (topPt >= 0.f && antitopPt >= 0.f) break;
    }
    if (topPt < 0.f || antitopPt < 0.f) return 1.f;
    if (topPt > 2000.f || antitopPt > 2000.f) return 1.f;
    constexpr float a = 0.103f, b = -0.0118f, c = 0.000134f, d = 0.973f;
    const float sfT = a * std::exp(b * topPt) - c * topPt + d;
    const float sfA = a * std::exp(b * antitopPt) - c * antitopPt + d;
    return std::sqrt(sfT * sfA);
}

// ---------------------------------------------------------------------------
// b-tag corrections are loaded here rather than through MyCorrection because
// MyCorrection::GetBTaggingSF only offers up/down (not the correlated /
// uncorrelated split) and looks the correction up by name on every call.
// The file paths follow MyCorrection::GetEraConfig exactly.
void HcToWABase::LoadBTagCorrections() {
    const char *pogPath = std::getenv("JSONPOG_REPO_PATH");
    const char *dataPath = std::getenv("SKNANO_DATA");
    if (!pogPath || !dataPath)
        throw SKNano::ConfigError("[HcToWABase] JSONPOG_REPO_PATH or SKNANO_DATA not set");
    const std::string eraDir = std::string(dataPath) + "/" + DataEra.Data();
    const std::string cfgPath = eraDir + "/Correction/era_config.yml";
    YAML::Node yaml = YAML::LoadFile(cfgPath);
    const std::string campaign = yaml["campaign"].as<std::string>();
    const YAML::Node spec = yaml["pog_files"]["btagging"];
    const YAML::Node effNode = yaml["data_files"]["btagging_eff"];
    if (!spec || !effNode) {
        cout << "\033[1;31m[HcToWABase] era config has no btagging or btagging_eff entry: "
                "b-tag weight stays 1 and the BtagSF lanes are omitted\033[0m" << endl;
        btagReady = false;
        return;
    }
    std::string snapshot;
    const YAML::Node snapshots = yaml["snapshots"];
    if (const char *tag = std::getenv("SKNANO_CORRECTION_TAG")) snapshot = tag;
    else if (spec["snapshot"]) snapshot = spec["snapshot"].as<std::string>();
    else if (snapshots && snapshots["BTV"]) snapshot = snapshots["BTV"].as<std::string>();
    else snapshot = snapshots ? snapshots["default"].as<std::string>("latest") : "latest";
    const std::string sfPath = std::string(pogPath) + "/BTV/" + campaign + "/" +
                               snapshot + "/" + spec["name"].as<std::string>();
    // Efficiency map (method 1a): our 2024 map measured on TTLL (DiLepton MeasBTagEff,
    // ChargedHiggsAnalysisV4 BTagEff/, user approval 2026-11-28) from data/2024/BTagEff/;
    // flag PreBTagEff keeps the era-config map (BTV/btaggingEff.json) of the earlier productions.
    std::string effPath = eraDir + "/" + effNode.as<std::string>();
    if (!HasFlag("PreBTagEff")) {
        if (!is2024)
            throw SKNano::ConfigError("[HcToWABase] the HcToWA b-tag efficiency map exists only for 2024 "
                                      "(flag PreBTagEff for the era-config map)");
        effPath = ModuleDataPath("2024/BTagEff/btaggingEff_HcToWA.json");
    }

    const std::string tagger =
        JetTagging::GetTaggerCorrectionLibStr(JetTagging::JetFlavTagger::ParT).Data();
    btagWPStr = JetTagging::GetTaggerCorrectionWPStr(JetTagging::JetFlavTaggerWP::Medium).Data();
    auto csetSF = correction::CorrectionSet::from_file(sfPath);
    auto csetEff = correction::CorrectionSet::from_file(effPath);
    btagRefHF = csetSF->at(tagger + "_mujets");
    btagRefLF = csetSF->at(tagger + "_light");
    btagRefEff = csetEff->at(tagger);
    // Check the efficiency map covers the WP (throws otherwise).
    for (int flav : {0, 4, 5})
        static_cast<void>(btagRefEff->evaluate({std::string("central"), btagWPStr, flav, 1.0, 50.0}));
    btagReady = true;
    cout << "[HcToWABase] b-tag SF: " << sfPath << " (" << tagger << "_mujets, "
         << tagger << "_light, WP " << btagWPStr << ")" << endl;
    cout << "[HcToWABase] b-tag efficiency: " << effPath << " (" << tagger << ")" << endl;
}

void HcToWABase::BTagWeights(const std::vector<BTagJet> &jets, bool allVariations,
                             std::array<float, kNBTagLanes> &out) const {
    out.fill(1.f);
    if (!btagReady) return;
    static const std::string kCentral = "central";
    static const std::string kSyst[4] = {"up_correlated", "down_correlated",
                                         "up_uncorrelated", "down_uncorrelated"};
    const int nLanes = allVariations ? kNBTagLanes : 1;
    // correctionlib arguments (category, WP, flavour, |eta|, pT), reused across calls
    static thread_local std::vector<correction::Variable::Type> args(5);
    double pMC = 1.;
    std::array<double, kNBTagLanes> pData;
    pData.fill(1.);
    for (const auto &j : jets) {
        const int flav = (j.flav == 5 || j.flav == 4) ? j.flav : 0;
        const bool heavy = flav != 0;
        // BTV maps end at |eta| = 2.5 with flow 'error'; jets are |eta| <= 2.5.
        const double absEta = std::min(std::fabs(static_cast<double>(j.eta)), 2.4999);
        const double pt = j.pt;
        const auto &ref = heavy ? btagRefHF : btagRefLF;
        args[0] = kCentral;
        args[1] = btagWPStr;
        args[2] = flav;
        args[3] = absEta;
        args[4] = pt;
        float eff = btagRefEff->evaluate(args);
        eff = std::clamp(eff, 1e-6f, 1.f - 1e-6f);
        std::array<float, kNBTagLanes> sf;
        sf[kBTagNom] = ref->evaluate(args);
        for (int k = 1; k < nLanes; ++k) sf[k] = sf[kBTagNom];
        if (allVariations) {
            const int first = heavy ? kBTagHFcorrUp : kBTagLFcorrUp;
            for (int s = 0; s < 4; ++s) {
                args[0] = kSyst[s];
                sf[first + s] = ref->evaluate(args);
            }
        }
        if (j.tagged) {
            pMC *= eff;
            for (int k = 0; k < nLanes; ++k) pData[k] *= sf[k] * eff;
        } else {
            pMC *= (1. - eff);
            for (int k = 0; k < nLanes; ++k)
                pData[k] *= std::max(0., 1. - static_cast<double>(sf[k]) * eff);
        }
    }
    for (int k = 0; k < nLanes; ++k)
        out[k] = pMC > 0. ? static_cast<float>(pData[k] / pMC) : 1.f;
}

// ---------------------------------------------------------------------------
// b-tag efficiency histograms (PLAN_Signal S1). Bins of the old MeasJetTagEff.cc (BTV POG SF bins).
namespace {
const float kBTagEffEta[5] = {0.f, 0.8f, 1.6f, 2.1f, 2.5f};
const float kBTagEffPt[10] = {20.f, 30.f, 50.f, 70.f, 100.f, 140.f, 200.f, 300.f, 600.f, 1000.f};
constexpr float kBTagEffPtMax = 1000.f;
} // namespace

void HcToWABase::BookBTagEffHists() {
    const std::string era = DataEra.Data();
    const std::string tagger =
        JetTagging::GetTaggerCorrectionLibStr(JetTagging::JetFlavTagger::ParT).Data();
    const std::string wp =
        JetTagging::GetTaggerCorrectionWPStr(JetTagging::JetFlavTaggerWP::Medium).Data();
    const auto g = Hists();
    const int flav[3] = {0, 4, 5};
    for (int k = 0; k < 3; ++k) {
        const std::string f = std::to_string(flav[k]);
        btagEffDen_[k] = g.Book2D("tagging#b##era#" + era + "##flavor#" + f + "##systematic#central##den",
                                  4, kBTagEffEta, 9, kBTagEffPt);
        btagEffNum_[k] = g.Book2D("tagging#b##era#" + era + "##tagger#" + tagger + "##working_point#" + wp +
                                      "##flavor#" + f + "##systematic#central##num",
                                  4, kBTagEffEta, 9, kBTagEffPt);
    }
    cout << "[HcToWABase] b-tag efficiency histograms: era " << era << ", tagger " << tagger
         << ", WP " << wp << " (" << bTagWP << ")" << endl;
}

void HcToWABase::FillBTagEffHists(const SelectedJetViewCollection &jets, float w) const {
    for (std::size_t k = 0; k < jets.size(); ++k) {
        const auto j = jets[k];
        const int hf = static_cast<int>(j.HadronFlavour());
        const int f = hf == 5 ? 2 : (hf == 4 ? 1 : 0);
        const float absEta = std::fabs(j.Eta());
        const float pt = j.Pt() < kBTagEffPtMax ? j.Pt() : kBTagEffPtMax - 1.f; // overflow in the last bin
        btagEffDen_[f].Fill(absEta, pt, w);
        if (j.GetTaggerResult(JetTagging::JetFlavTagger::ParT, JetTagging::JetFlavTaggerScoreType::B) > bTagWP)
            btagEffNum_[f].Fill(absEta, pt, w);
    }
}

// ---------------------------------------------------------------------------
// Lepton ID scale factors (ChargedHiggsAnalysisV4 PLAN_LeptonID.md step 6).
void HcToWABase::LoadIDScaleFactors() {
    if (!is2024)
        throw SKNano::ConfigError("[HcToWABase] lepton ID SFs exist only for 2024");
    const std::string muPath = ModuleDataPath("2024/LeptonID/muon_ID_HcToWA.json");
    const std::string dir = muPath.substr(0, muPath.size() - std::string("muon_ID_HcToWA.json").size());
    idSFMuonSet = correction::CorrectionSet::from_file(dir + "muon_ID_HcToWA.json");
    idSFElectronSet = correction::CorrectionSet::from_file(dir + "electron_ID_HcToWA.json");
    idSFMuon = idSFMuonSet->at("HcToWATight_Muon_ID");
    idSFElectron = idSFElectronSet->at("HcToWATight_Electron_ID");
    cout << "[HcToWABase] lepton ID SFs from " << dir << endl;
}

namespace {
const std::string &IDSFValType(int var) {
    static const std::string kSF = "sf", kUp = "sfup", kDown = "sfdown";
    return var == 1 ? kUp : (var == 2 ? kDown : kSF);
}
// correctionlib arguments (eta, pT, value type), reused across calls
std::vector<correction::Variable::Type> &IDSFArgs(float eta, float pt, int var) {
    static thread_local std::vector<correction::Variable::Type> args(3);
    args[0] = static_cast<double>(eta);
    args[1] = static_cast<double>(pt);
    args[2] = IDSFValType(var);
    return args;
}
} // namespace

float HcToWABase::MuonIDSF(float eta, float pt, int var) const {
    if (IsDATA) return 1.f;
    if (!idSFMuon) throw SKNano::LogicError("[HcToWABase] lepton ID SFs not loaded (LoadIDScaleFactors)");
    return static_cast<float>(idSFMuon->evaluate(IDSFArgs(eta, pt, var)));
}

float HcToWABase::ElectronIDSF(float scEta, float pt, int var) const {
    if (IsDATA) return 1.f;
    if (!idSFElectron) throw SKNano::LogicError("[HcToWABase] lepton ID SFs not loaded (LoadIDScaleFactors)");
    return static_cast<float>(idSFElectron->evaluate(IDSFArgs(scEta, pt, var)));
}

// ---------------------------------------------------------------------------
// Trigger efficiencies (ChargedHiggsAnalysisV4 PLAN_Trigger T1, step 3).
void HcToWABase::LoadTriggerEfficiencies() {
    if (!is2024)
        throw SKNano::ConfigError("[HcToWABase] trigger efficiencies exist only for 2024");
    const std::string path = ModuleDataPath("2024/Trigger/trigger_HcToWA.json");
    trigSet = correction::CorrectionSet::from_file(path);
    trigLegMu_ = {trigSet->at("DblMu_Mu17Leg"), trigSet->at("DblMu_Mu8Leg"),
                  trigSet->at("EMu_Mu23Leg"), trigSet->at("EMu_Mu8Leg")};
    trigLegEl_ = {trigSet->at("EMu_Ele23Leg"), trigSet->at("EMu_Ele12Leg")};
    trigPair_ = trigSet->at("PairFilter");
    cout << "[HcToWABase] trigger efficiencies from " << path << endl;
}

namespace {
// var 0 nominal; 1: data up and MC down; 2: data down and MC up
const std::string &TrigValType(bool data, int var) {
    static const std::string kD = "effData", kDU = "effDataUp", kDD = "effDataDown", kM = "effMC",
                             kMU = "effMCUp", kMD = "effMCDown";
    if (data) return var == 1 ? kDU : (var == 2 ? kDD : kD);
    return var == 1 ? kMD : (var == 2 ? kMU : kM);
}
double Clamp01(double x) { return std::min(std::max(x, 0.), 1.); }
} // namespace

double HcToWABase::TrigEff(int set, const std::vector<TrigLep> &leps, bool data, int var) const {
    if (!trigSet) throw SKNano::LogicError("[HcToWABase] trigger efficiencies not loaded (LoadTriggerEfficiencies)");
    const std::string &vt = TrigValType(data, var);
    // correctionlib arguments (|eta|, pT, value type) and (filter, value type), reused across calls
    static thread_local std::vector<correction::Variable::Type> args(3), pairArgs(2);
    static const std::string kPairDblMu = "DblMu_DZ", kPairEMu = "EMu_DZ";
    // per relevant lepton: probability of the high (tight) and low (loose) leg, pLo >= pHi
    std::vector<double> pHi, pLo;
    std::vector<bool> isMu;
    for (const auto &l : leps) {
        correction::Correction::Ref hi, lo;
        if (set == kTrigDblMu) {
            if (!l.muon) continue;
            hi = trigLegMu_[0]; lo = trigLegMu_[1];
        } else if (l.muon) {
            hi = trigLegMu_[2]; lo = trigLegMu_[3];
        } else {
            hi = trigLegEl_[0]; lo = trigLegEl_[1];
        }
        args[0] = static_cast<double>(l.absEta);
        args[1] = static_cast<double>(l.pt);
        args[2] = vt;
        const double h = Clamp01(hi->evaluate(args));
        const double o = Clamp01(lo->evaluate(args));
        pHi.push_back(h);
        pLo.push_back(std::max(o, h));
        isMu.push_back(l.muon);
    }
    const std::size_t n = pHi.size();
    int nStates = 1;
    for (std::size_t i = 0; i < n; ++i) nStates *= 3;
    double p = 0.;
    for (int s = 0; s < nStates; ++s) {
        double prob = 1.;
        int t = s, nHi = 0, nLoOnly = 0;
        bool muHi = false, muLo = false, elHi = false, elLo = false;
        for (std::size_t i = 0; i < n && prob > 0.; ++i) {
            const int st = t % 3;
            t /= 3;
            prob *= st == 0 ? pHi[i] : (st == 1 ? pLo[i] - pHi[i] : 1. - pLo[i]);
            if (st == 0) { ++nHi; (isMu[i] ? muHi : elHi) = true; (isMu[i] ? muLo : elLo) = true; }
            else if (st == 1) { ++nLoOnly; (isMu[i] ? muLo : elLo) = true; }
        }
        if (prob <= 0.) continue;
        const bool fires = set == kTrigDblMu ? (nHi >= 2 || (nHi >= 1 && nLoOnly >= 1))
                                             : ((muHi && elLo) || (muLo && elHi));
        if (fires) p += prob;
    }
    pairArgs[0] = set == kTrigDblMu ? kPairDblMu : kPairEMu;
    pairArgs[1] = vt;
    const double pair = Clamp01(trigPair_->evaluate(pairArgs));
    return p * pair;
}

float HcToWABase::TrigSF(int set, const std::vector<TrigLep> &leps, int var) const {
    if (IsDATA) return 1.f;
    const double d0 = TrigEff(set, leps, true, 0), m0 = TrigEff(set, leps, false, 0);
    if (m0 <= 0.) return 1.f;
    const double sf0 = d0 / m0;
    if (var == 0) return static_cast<float>(sf0);
    const double m = TrigEff(set, leps, false, var);
    const double sf = m > 0. ? TrigEff(set, leps, true, var) / m : sf0;
    // symmetric: the relative shift of the varied SF, applied up (var 1) or down (var 2)
    const double rel = std::fabs(sf / sf0 - 1.);
    return static_cast<float>(sf0 * (var == 1 ? 1. + rel : 1. - rel));
}

// TrigSF(set, leps, var) for var 0, 1, 2 with the nominal data and MC efficiencies evaluated once:
// the same expressions as TrigSF, so the same values.
void HcToWABase::TrigSFAll(int set, const std::vector<TrigLep> &leps, std::array<float, 3> &out) const {
    out.fill(1.f);
    if (IsDATA) return;
    const double d0 = TrigEff(set, leps, true, 0), m0 = TrigEff(set, leps, false, 0);
    if (m0 <= 0.) return;
    const double sf0 = d0 / m0;
    out[0] = static_cast<float>(sf0);
    for (int var = 1; var <= 2; ++var) {
        const double m = TrigEff(set, leps, false, var);
        const double sf = m > 0. ? TrigEff(set, leps, true, var) / m : sf0;
        const double rel = std::fabs(sf / sf0 - 1.);
        out[var] = static_cast<float>(sf0 * (var == 1 ? 1. + rel : 1. - rel));
    }
}

// ---------------------------------------------------------------------------
// Per-event caches (PLAN_Optimization Tier 1).
void HcToWABase::ResetEventCaches() {
    cacheEntry_ = CurrentEntry();
    puHas_ = 0;
    sfMuID_.clear();
    sfElID_.clear();
    sfElReco_.clear();
    trigHas_.fill(false);
    trigHasVar_.fill(false);
    btagHas_ = btagHasVar_ = false;
    jetSeedHas_ = false;
    metNomHas_ = false;
}

void HcToWABase::RequireCacheEvent() const {
    if (cacheEntry_ != CurrentEntry())
        throw SKNano::LogicError("[HcToWABase] per-event cache used without ResetEventCaches() in this event");
}

namespace {
using VarT = MyCorrection::variation;
VarT VarOf(int var) { return var == 1 ? VarT::up : (var == 2 ? VarT::down : VarT::nom); }
// value of slot i, var (0, 1, 2) of a per-index cache, evaluated once
template <typename Slot, typename Eval>
float CachedSlot(std::vector<Slot> &cache, std::size_t i, int var, Eval eval) {
    if (i >= cache.size()) cache.resize(i + 1);
    auto &slot = cache[i];
    const std::uint8_t bit = static_cast<std::uint8_t>(1u << var);
    if (!(slot.has & bit)) {
        slot.v[var] = eval();
        slot.has = static_cast<std::uint8_t>(slot.has | bit);
    }
    return slot.v[var];
}
} // namespace

float HcToWABase::PUWeightCached(const Event &ev, int var) const {
    RequireCacheEvent();
    const std::uint8_t bit = static_cast<std::uint8_t>(1u << var);
    if (!(puHas_ & bit)) {
        puCache_[var] = myCorr->GetPUWeight(ev.nTrueInt(), VarOf(var));
        puHas_ = static_cast<std::uint8_t>(puHas_ | bit);
    }
    return puCache_[var];
}

float HcToWABase::MuonIDSFCached(std::size_t i, const MuonView &m, int var) const {
    RequireCacheEvent();
    return CachedSlot(sfMuID_, i, var, [&] { return MuonIDSF(m.Eta(), m.Pt(), var); });
}

float HcToWABase::ElectronIDSFCached(std::size_t i, const ElectronView &e, int var) const {
    RequireCacheEvent();
    return CachedSlot(sfElID_, i, var, [&] { return ElectronIDSF(e.ScEta(), e.Pt(), var); });
}

float HcToWABase::ElectronRecoSFCached(std::size_t i, const ElectronView &e, int var) const {
    RequireCacheEvent();
    return CachedSlot(sfElReco_, i, var, [&] { return myCorr->GetElectronRECOSF(e, VarOf(var)); });
}

void HcToWABase::TrigSFCached(int set, const MuonViewCollection &muons, const std::vector<std::size_t> &mu,
                              const ElectronViewCollection &electrons, const std::vector<std::size_t> &el,
                              bool allVar, std::array<float, 3> &out) const {
    RequireCacheEvent();
    const bool hit = trigHas_[set] && (!allVar || trigHasVar_[set]) && trigKeyMu_[set] == mu && trigKeyEl_[set] == el;
    if (!hit) {
        std::vector<TrigLep> tl;
        tl.reserve(mu.size() + el.size());
        for (const auto i : mu) tl.push_back({true, std::fabs(muons[i].Eta()), muons[i].Pt()});
        for (const auto i : el) tl.push_back({false, std::fabs(electrons[i].ScEta()), electrons[i].Pt()});
        auto &v = trigVals_[set];
        if (allVar) {
            TrigSFAll(set, tl, v);
        } else {
            v[0] = TrigSF(set, tl, 0);
            v[1] = v[2] = v[0];
        }
        trigHas_[set] = true;
        trigHasVar_[set] = allVar;
        trigKeyMu_[set] = mu;
        trigKeyEl_[set] = el;
    }
    out = trigVals_[set];
    if (!allVar) out[1] = out[2] = out[0];
}

const std::vector<std::size_t> &HcToWABase::TightJetSeed(const JetViewCollection &jets) const {
    RequireCacheEvent();
    if (!jetSeedHas_) {
        jetSeed_.clear();
        // same |eta| test as SelectJetIndices (eta^2 > fetamax^2 fails), then the tight JetID
        constexpr float kEtaMax2 = 2.5f * 2.5f;
        for (std::size_t i = 0; i < jets.size(); ++i) {
            const auto &j = jets[i];
            if (!j.valid()) continue;
            const float eta = j.Eta();
            if (eta * eta > kEtaMax2) continue;
            if (!myCorr->PassJetID(j, JetView::JetID::TIGHT)) continue;
            jetSeed_.push_back(i);
        }
        jetSeedHas_ = true;
    }
    return jetSeed_;
}

// ---------------------------------------------------------------------------
// Shared analysis pieces (PLAN_Optimization consolidation).
std::string HcToWABase::ModuleDataPath(const std::string &rel) const {
    const char *home = std::getenv("SKNANO_HOME");
    if (!home) throw SKNano::ConfigError("[HcToWABase] SKNANO_HOME not set");
    // Batch jobs run from the run's source snapshot, which keeps modules under analysis_modules/; an
    // interactive checkout has them at the top.
    for (const char *sub : {"/analysis_modules/HcToWA_Analyzers", "/HcToWA_Analyzers"}) {
        const std::string candidate = std::string(home) + sub + "/data/" + rel;
        if (FILE *fp = std::fopen(candidate.c_str(), "r")) {
            std::fclose(fp);
            return candidate;
        }
    }
    throw SKNano::ConfigError("[HcToWABase] data/" + rel + " not found under " + std::string(home));
}

bool HcToWABase::IsJetVar(EvtVar v) {
    return v == EvtVar::JetResUp || v == EvtVar::JetResDown || v == EvtVar::JetEnUp || v == EvtVar::JetEnDown;
}
bool HcToWABase::IsMuonVar(EvtVar v) {
    return v == EvtVar::MuonEnUp || v == EvtVar::MuonEnDown || v == EvtVar::MuonResUp || v == EvtVar::MuonResDown;
}
bool HcToWABase::IsElectronVar(EvtVar v) {
    return v == EvtVar::ElectronEnUp || v == EvtVar::ElectronEnDown || v == EvtVar::ElectronResUp ||
           v == EvtVar::ElectronResDown;
}
MyCorrection::variation HcToWABase::JesVar(EvtVar v) {
    using V = MyCorrection::variation;
    return v == EvtVar::JetEnUp ? V::up : (v == EvtVar::JetEnDown ? V::down : V::nom);
}
MyCorrection::variation HcToWABase::JerVar(EvtVar v) {
    using V = MyCorrection::variation;
    return v == EvtVar::JetResUp ? V::up : (v == EvtVar::JetResDown ? V::down : V::nom);
}

HcToWABase::EvtVar HcToWABase::EvtVarFromName(const std::string &syst, MyCorrection::variation var) {
    const bool up = var == MyCorrection::variation::up;
    if (syst == "JetRes") return up ? EvtVar::JetResUp : EvtVar::JetResDown;
    if (syst == "JetEn") return up ? EvtVar::JetEnUp : EvtVar::JetEnDown;
    if (syst == "ElectronRes") return up ? EvtVar::ElectronResUp : EvtVar::ElectronResDown;
    if (syst == "ElectronEn") return up ? EvtVar::ElectronEnUp : EvtVar::ElectronEnDown;
    if (syst == "MuonEn") return up ? EvtVar::MuonEnUp : EvtVar::MuonEnDown;
    if (syst == "MuonRes") return up ? EvtVar::MuonResUp : EvtVar::MuonResDown;
    if (syst == "UnclusteredEn") return up ? EvtVar::UnclusteredEnUp : EvtVar::UnclusteredEnDown;
    throw SKNano::ConfigError("[HcToWABase] unknown event-loop systematic '" + syst + "'");
}

float HcToWABase::MuPtVar(const MuonView &m, EvtVar v) {
    switch (v) {
    case EvtVar::MuonEnUp: return m.MomentumScaleUp();
    case EvtVar::MuonEnDown: return m.MomentumScaleDown();
    case EvtVar::MuonResUp: return m.MomentumResUp();
    case EvtVar::MuonResDown: return m.MomentumResDown();
    default: return m.Pt();
    }
}

float HcToWABase::ElPtVar(const ElectronView &e, EvtVar v) {
    switch (v) {
    case EvtVar::ElectronEnUp: return e.ScaleUpPt();
    case EvtVar::ElectronEnDown: return e.ScaleDownPt();
    case EvtVar::ElectronResUp: return e.SmearUpPt();
    case EvtVar::ElectronResDown: return e.SmearDownPt();
    default: return e.Pt();
    }
}

bool HcToWABase::BTagSystLanes(const std::string &name, int &up, int &down) {
    if (name.rfind("BtagSF_", 0) != 0) return false;
    if (name == "BtagSF_HFcorr") { up = kBTagHFcorrUp; down = kBTagHFcorrDown; }
    else if (name == "BtagSF_HFuncorr") { up = kBTagHFuncorrUp; down = kBTagHFuncorrDown; }
    else if (name == "BtagSF_LFcorr") { up = kBTagLFcorrUp; down = kBTagLFcorrDown; }
    else if (name == "BtagSF_LFuncorr") { up = kBTagLFuncorrUp; down = kBTagLFuncorrDown; }
    else throw SKNano::ConfigError("[HcToWABase] unknown b-tag systematic " + name);
    return true;
}

const RVec<TString> &HcToWABase::EMuPaths() {
    static const RVec<TString> kPaths = {"HLT_Mu23_TrkIsoVVL_Ele12_CaloIdL_TrackIdL_IsoVL_DZ",
                                         "HLT_Mu8_TrkIsoVVL_Ele23_CaloIdL_TrackIdL_IsoVL_DZ"};
    return kPaths;
}

const TString &HcToWABase::DblMuPath() {
    static const TString kPath = "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass3p8";
    return kPath;
}

// The sorts compare the lane pT of raw indices (as every analyzer did before; std::sort's result
// depends only on the comparison outcomes). elLoose and elLoosePt15 are both sorted from the raw order;
// elTightPt15 is taken from the sorted elLoose (as DiLepton / MeasTrigEff).
void HcToWABase::BuildLeptonSel(EvtVar v, LeptonSel &s) const {
    const EvtVar mv = IsMuonVar(v) ? v : EvtVar::Central;
    const EvtVar ev = IsElectronVar(v) ? v : EvtVar::Central;
    s.ptMu.assign(muBits_.size(), 0.f);
    s.ptEl.assign(elBits_.size(), 0.f);
    s.muLoose.clear();
    s.muTight.clear();
    s.elLoose.clear();
    s.elLoosePt15.clear();
    s.elTightPt15.clear();
    for (std::size_t i = 0; i < muBits_.size(); ++i) {
        if (!(muBits_[i] & kLoose)) continue;
        const auto m = muons_[i];
        s.ptMu[i] = MuPtVar(m, mv);
        if (std::fabs(m.Eta()) < 2.4f && s.ptMu[i] > 10.f) s.muLoose.push_back(i);
    }
    for (std::size_t i = 0; i < elBits_.size(); ++i) {
        if (!(elBits_[i] & kLoose)) continue;
        const auto e = electrons_[i];
        s.ptEl[i] = ElPtVar(e, ev);
        if (std::fabs(e.Eta()) < 2.5f && s.ptEl[i] > 10.f) {
            s.elLoose.push_back(i);
            if (s.ptEl[i] > 15.f) s.elLoosePt15.push_back(i);
        }
    }
    const auto &pm = s.ptMu;
    const auto &pe = s.ptEl;
    std::sort(s.muLoose.begin(), s.muLoose.end(), [&](std::size_t a, std::size_t b) { return pm[a] > pm[b]; });
    std::sort(s.elLoose.begin(), s.elLoose.end(), [&](std::size_t a, std::size_t b) { return pe[a] > pe[b]; });
    std::sort(s.elLoosePt15.begin(), s.elLoosePt15.end(), [&](std::size_t a, std::size_t b) { return pe[a] > pe[b]; });
    for (const auto i : s.muLoose)
        if (muBits_[i] & kTight) s.muTight.push_back(i);
    for (const auto i : s.elLoose)
        if ((elBits_[i] & kTight) && pe[i] > 15.f) s.elTightPt15.push_back(i);
}

float HcToWABase::NormWeight(const Event &ev) {
    if (lumi_ < 0.f) lumi_ = IsDATA ? 1.f : ev.GetTriggerLumi("Full");
    return IsDATA ? 1.f : MCweight() * lumi_;
}

void HcToWABase::LoadLeptons() {
    muons_ = GetAllMuonViews();
    electrons_ = GetAllElectronViews();
    EvaluateMuonIDs(muons_, muBits_);
    EvaluateElectronIDs(electrons_, Rho_fixedGridRhoFastjetAll, elBits_);
}

bool HcToWABase::PassFiltersAndVetoMap(const Event &ev) {
    jets_ = GetAllJetViews();
    if (!PassEventFilters(jets_, ev)) return false;
    return PassJetVetoMap(jets_, "jetvetomap");
}

SelectedJetViewCollection HcToWABase::AnalysisJets(EvtVar v, const std::vector<std::size_t> &elVeto,
                                                   const std::vector<std::size_t> &muVeto) const {
    const auto jes = JesVar(v), jer = JerVar(v);
    const auto idx = SelectJetIndices(jets_, TightJetSeed(jets_), JetView::JetID::NOCUT, 20.f, 2.5f, jes, jer);
    return SelectJetViews(jets_, JetsVetoLeptonInside(jets_, idx, electrons_, elVeto, muons_, muVeto, 0.4f), jes,
                          jer);
}

void HcToWABase::LaneMETxy(EvtVar v, const Event &ev, double &px, double &py) const {
    using V = MyCorrection::variation;
    RequireCacheEvent();
    if (!metNomHas_) {
        metRawNom_ = ev.GetMETVector(Event::MET_Type::PUPPI);
        Particle z1, z2, z3;
        PropagateJetSystToMET(jets_, z1);
        PropagateMuonCorrToMET(muons_, z2);
        PropagateElectronCorrToMET(electrons_, z3);
        metNom_ = {z1.Px(), z1.Py(), z2.Px(), z2.Py(), z3.Px(), z3.Py()};
        metNomHas_ = true;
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
        const V sc = v == EvtVar::MuonEnUp ? V::up : (v == EvtVar::MuonEnDown ? V::down : V::nom);
        const V rs = v == EvtVar::MuonResUp ? V::up : (v == EvtVar::MuonResDown ? V::down : V::nom);
        Particle z;
        PropagateMuonCorrToMET(muons_, z, sc, rs);
        mx = z.Px(); my = z.Py();
    } else if (IsElectronVar(v)) {
        const V sc = v == EvtVar::ElectronEnUp ? V::up : (v == EvtVar::ElectronEnDown ? V::down : V::nom);
        const V rs = v == EvtVar::ElectronResUp ? V::up : (v == EvtVar::ElectronResDown ? V::down : V::nom);
        Particle z;
        PropagateElectronCorrToMET(electrons_, z, sc, rs);
        ex = z.Px(); ey = z.Py();
    }
    px = raw.Px() + jx + mx + ex;
    py = raw.Py() + jy + my + ey;
}

int HcToWABase::OddChargeMuon(const std::vector<std::size_t> &mu) const {
    int os = -1;
    for (int a = 0; a < 3; ++a)
        if (muons_[mu[a]].Charge() != muons_[mu[(a + 1) % 3]].Charge() &&
            muons_[mu[a]].Charge() != muons_[mu[(a + 2) % 3]].Charge()) os = a;
    return os;
}

void HcToWABase::MuonIDSFProduct(const std::vector<std::size_t> &mu, bool allVar, std::array<float, 3> &out) const {
    float n = 1.f, u = 1.f, d = 1.f;
    for (const auto i : mu) {
        const auto m = muons_[i];
        n *= MuonIDSFCached(i, m, 0);
        if (allVar) {
            u *= MuonIDSFCached(i, m, 1);
            d *= MuonIDSFCached(i, m, 2);
        }
    }
    out = {n, allVar ? u : n, allVar ? d : n};
}

void HcToWABase::ElectronIDSFProduct(const std::vector<std::size_t> &el, bool allVar, std::array<float, 3> &out) const {
    float n = 1.f, u = 1.f, d = 1.f;
    for (const auto i : el) {
        const auto e = electrons_[i];
        n *= ElectronIDSFCached(i, e, 0);
        if (allVar) {
            u *= ElectronIDSFCached(i, e, 1);
            d *= ElectronIDSFCached(i, e, 2);
        }
    }
    out = {n, allVar ? u : n, allVar ? d : n};
}

void HcToWABase::ElectronRecoSFProduct(const std::vector<std::size_t> &el, bool allVar, std::array<float, 3> &out) const {
    float n = 1.f, u = 1.f, d = 1.f;
    for (const auto i : el) {
        const auto e = electrons_[i];
        n *= ElectronRecoSFCached(i, e, 0);
        if (allVar) {
            u *= ElectronRecoSFCached(i, e, 1);
            d *= ElectronRecoSFCached(i, e, 2);
        }
    }
    out = {n, allVar ? u : n, allVar ? d : n};
}

void HcToWABase::LoadFakeRates() {
    const std::string path = ModuleDataPath("2024/FakeRate/fakerate_HcToWA.json");
    frSet_ = correction::CorrectionSet::from_file(path);
    frMu_ = frSet_->at("FakeRate_Muon");
    frEl_ = frSet_->at("FakeRate_Electron");
    cout << "[HcToWABase] fake rates from " << path << endl;
}

float HcToWABase::FakeRate(bool muon, float absEta, float ptcorr, const std::string &key) const {
    const auto &c = muon ? frMu_ : frEl_;
    if (!c) throw SKNano::LogicError("[HcToWABase] fake rates not loaded (LoadFakeRates)");
    static thread_local std::vector<correction::Variable::Type> args(3);
    args[0] = static_cast<double>(absEta);
    args[1] = static_cast<double>(ptcorr);
    args[2] = key;
    return static_cast<float>(c->evaluate(args));
}
