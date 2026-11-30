#ifndef HcToWA_TriLepton_h
#define HcToWA_TriLepton_h

// Trilepton analyzer for 2024 (ChargedHiggsAnalysisV4 docs/PLAN_ConvSF.md, decisions C1-C6 of
// 2026-11-27): signal region and the Z+fake, Z gamma and WZ control regions of B2G-25-013
// (old SKNano PyAnalyzers/PromptAnalyzer.py _selectSREvent / _selectCREvent and MatrixAnalyzer),
// on the HcToWABase objects with the ClosFakeRate selection code. Histograms: Central lane only (systematic
// lanes only in the SR / SB RNTuples, see SRTree).
//
// Channels (user flags, any combination in one job): Run1E2Mu (e mu mu), Run3Mu (mu mu mu), Run2E1Mu
// (e e mu: the sideband SB_eemu and its Z gamma region; see below). Data: MuonEG feeds e mu mu and e e mu, Muon0/1
// mu mu mu only.
// Objects: loose (= veto) muons pT > 10 GeV, |eta| < 2.4; veto electrons loose pT > 10 GeV, loose
//   electrons pT > 15 GeV, |eta| < 2.5; jets tight ID, pT > 20 GeV, |eta| < 2.5, dR > 0.4 from the
//   veto leptons; b jets UParT Medium; MET = PUPPI with the jet, muon and electron propagation.
// Leptons: e mu mu = exactly 2 loose muons and 1 veto electron that is loose with pT > 15 GeV;
//   mu mu mu = exactly 3 loose muons and no veto electron. "Tight" event: all leptons tight;
//   otherwise >= 1 loose-not-tight lepton (nonprompt sideband).
// Common cuts: e mu mu: EMu paths, (mu1 > 25 and e > 15) or (mu1 > 10 and e > 25) GeV (raw pT),
//   OS muons, m(mumu) > 12 GeV; mu mu mu: DblMu path, 20/10/10 GeV, |sum q| = 1, both OS pairs
//   > 12 GeV. Kinematics after the cuts use pT_corr = pT (1 + max(0, miniIso - 0.1)) (= pT for tight).
// Regions (B2G-25-013):
//   SR    >= 2 jets, >= 1 b jet
//   ZFake >= 2 jets, 0 b jets, an OS pair on-Z (|m - 91.2| < 10 GeV)
//   ZG    MET < 40 GeV, 0 b jets, all OS pairs off-Z, |m(3l) - 91.2| < 10 GeV
//   WZ    MET > 40 GeV, 0 b jets, an OS pair on-Z
//   (channels 1E2MU and 3MU)
// e e mu sideband SB_eemu (channel 2E1MU, region SB; the ttZ region of AN-25-154 tab:RegionComparison_ttZ,
//   old SKNano PromptAnalyzer.py Run2E1Mu / TTZ2E1Mu; renamed 2026-11-30: nonprompt-dominated): the
//   blinded-GoF measurement region of the background model, orthogonal to the SR (e e mu). Exactly 1 loose muon and 2 veto electrons that are both loose
//   with pT > 15 GeV (same objects as e mu mu); the EMu paths with (mu > 25 and e1 > 15 and e2 > 15) or
//   ((e1 > 25 or e2 > 25) and mu > 10) GeV (raw pT, HcToWABase::PassEEMuPlateau); OS electrons with
//   m(ee) > 12 GeV (pT_corr four-vectors, as m(mumu) of e mu mu); SB = 60 < m(ee) < 120 GeV, >= 2 jets,
//   >= 1 b jet, no MET requirement.
// e e mu conversion region (channel 2E1MU, region ZG; user, 2026-11-29): the ZG definition of e mu mu
//   and mu mu mu (MET < 40 GeV, 0 b jets, m(ee) off-Z, |m(e e mu) - mZ| < 10 GeV): Z -> e e gamma*,
//   gamma* -> mu mu with one muon lost, i.e. the muon conversion of the mu mu mu ConvSF in Z -> e e
//   events (cross-check of that SF, size of the conversion background in e e mu). Not blinded (data Central
//   filled, data tight events also fill the preselection cutflow bins). Histograms: Central lane (+ DYGVeto
//   for DY 2J), the data nonprompt lanes (the electron and the muon rates both apply), truth/; no Train
//   RNTuple, no BTagEffHists entry. MC weight as e mu mu (EMu trigger SF over the muon and both electrons).
//   With SRTree (+ RunSyst): SB RNTuples SB_2E1MU_<lane> with the fields and lanes of the SR RNTuples
//   (2026-11-30: full shape systematics in the SB fits); data: SB_2E1MU_Central (not blinded) and
//   SB_2E1MU_Nonprompt. Histograms (2E1MU/{SB,ZG}/<lane>): trilep_mass, pair_mass = ZCand_mass = m(e+e-),
//   muons_1_{pt,eta} and nonZLep_{pt,eta} = the muon, electrons_1/2_{pt,scEta} (by descending pT),
//   jets_size, bjets_size, METv_pt, jets_1_{pt,eta}. Cutflow 2E1MU/cutflow: bins 0-4 as e mu mu
//   (bin 3: OS electrons, m(ee) > 12 GeV), region bins 5 + kZG = 7, 5 + kSB = 9.
// Lanes (directory <channel>/<region>/<lane>):
//   MC, tight events: Central; DY 2J samples also DYGVeto (events with a generator photon in the
//     DYGto2LG phase space removed: cross-check C1 (b)).
//   Data, tight events: Central, control regions only. **The SR data are blinded** (user,
//     2026-11-27): tight data events in the SR are not written anywhere; for tight data events
//     only the control-region bins of the cutflow are filled (no preselection bins).
//   Data, loose-not-tight events: Nonprompt, Nonprompt_Up, Nonprompt_Down with
//     w = -prod(-f / (1 - f)) over the loose-not-tight leptons, f from
//     data/2024/FakeRate/fakerate_HcToWA.json (Central, Total_Up, Total_Down; F1).
// MC weight (C5): MCweight x lumi x PU x electron reco SF (POG) x muon and electron ID SFs (ours)
//   x trigger SF (DblMu / EMu, T1) x b-tag weight (method 1a); no top pT, no muon reco SF.
// Conversion samples (DYto2*_2J, DYGto2LG, TTG_1J; C2): an event is kept only if >= 1 lepton is of
//   a conversion type (4, 5, -5, -6) and no lepton is of type -1 to -4 (GenLeptonType).
// Stitching (C1): TTG_1J and DYGto2LG_1J_MLL50 photon-pT bins are made exclusive with the leading
//   LHE photon pT (inclusive < 100, PTG100 < 200, PTG200 < 400 (DYG) / open (TTG), PTG400 < 600).
// Object histograms (B2G-25-013 PromptAnalyzer fillObjects / _fillCRObjects): ZCand_mass = the Z
//   candidate (e mu mu: the muon pair; mu mu mu: the OS pair closer to 91.2 GeV); nonZLep_{pt,eta} = the
//   lepton outside the Z candidate (e mu mu: the electron; mu mu mu: the same-sign muon not in the Z
//   candidate) = B2G's "nonprompt" lepton, and in the ZG CR its "conversion" lepton; jets_1_{pt,eta} =
//   leading jet. trilep_mass is the Z candidate of the ZG CR.
// Truth diagnostics (MC): event category (0 prompt, 1 conversion, 2 conversion + hadronic/unmatched
//   lepton (vetoed), 3 hadronic/unmatched, 4 a type-0 lepton) before the conversion filter
//   (<channel>/event_category_prefilter, after the pair cuts) and per region with the lepton types
//   (truth/); LHE and generator photon spectra (diag/).
//
// Per-flavour nonprompt lanes (PLAN_Signal S5 / PLAN_BkgEst F1): Nonprompt_Mu_{Up,Down} = muon rates at
//   Total_{Up,Down}, electron rates Central; Nonprompt_El_{Up,Down} the opposite (data, all regions).
//
// Options (user flags, MC unless noted):
//   SRTree (data and MC; PLAN_Signal S3): RNTuples of the SR events, one per channel and lane,
//     SR_<CH>_<lane> (CH = 1E2MU, 3MU). MC: lane Central (+ the event-loop lanes of
//     data/TriLeptonSystematics.yaml with RunSyst: JetEn, JetRes, ElectronEn, ElectronRes, MuonEn,
//     MuonRes, UnclusteredEn, _Up/_Down). Data: SR_<CH>_Nonprompt only (loose-not-tight events with the
//     fake weight); tight data events in the SR are never written (blinding).
//     Fields: mass1, mass2 (3MU: lower- / higher-mass OS pair; 1E2MU: the muon pair, mass2 = -1), pT1,
//     pT2 (pT of those pairs; 1E2MU pT2 = -1), weight (= the Central histogram weight, no ConvSF),
//     nJets, nBJets, run, lumi (int), event (std::uint64_t).
//     MC Central with RunSyst: weight_<Syst>_{Up,Down} for PileupReweight, MuonIDSF, ElectronIDSF,
//     ElectronRecoSF, the channel trigger SF (EMuTrigSF / DblMuTrigSF), BtagSF_{HF,LF}{corr,uncorr}
//     (full weight with that one factor varied; electron fields = weight in 3MU).
//     Data Nonprompt: weight_Nonprompt_{Up,Down}, weight_NonpromptMu_{Up,Down}, weight_NonpromptEl_{Up,Down}.
//     Signal (TTToHcToWAToMuMu): matchedPair (int, every lane; 3MU: 1 lower-mass pair = generator
//     A -> mu mu pair, 2 higher-mass pair, 0 neither; 1E2MU: 1 matched, 0 not; dR < 0.1 to the A
//     daughters); Central only: w_scale, w_pdf, w_ps (std::vector<float>: LHEScaleWeight,
//     LHEPdfWeight, PSWeight as stored).
//     Object fields (2026-11-28, ChargedHiggsAnalysisV4 docs/PLAN_ParticleNet.md P1; every SR lane
//     incl. the object variations and data Nonprompt, and Train_<CH>), all of the lane:
//       leptons, always 3 entries, muons first in the selection order (descending lane pT before the
//       pT_corr scaling), then the electron (1E2MU: [mu, mu, e]; 3MU: [mu, mu, mu]):
//         lep_pt, lep_eta, lep_phi, lep_mass (std::vector<float>; pt = the analysis pT_corr of the
//         lane, = lane pT for tight leptons, the four-vectors of mass1/mass2; electron mass 0 as in
//         the analysis), lep_charge (std::vector<int>), lep_isMuon, lep_isTight (std::vector<bool>);
//       jets, all jets of the analysis selection with the lane JES/JER, sorted by descending lane pT
//         (nJets entries): jet_pt, jet_eta, jet_phi, jet_mass (std::vector<float>), jet_isBtagged
//         (std::vector<bool>, UParT Medium as nBJets; no score);
//       MET_pt, MET_phi (float): PUPPI with the lane propagation (MET_pt = the histogram METv_pt).
//     A candidate: mass1/mass2 are already both OS mu mu pair masses (3MU lower / higher); the
//     template pairing is applied offline per hypothesis (mass2 iff mH+ >= 100 and mA >= 60 GeV,
//     else mass1; 1E2MU mass1).
//   TrainTree (MC only, ConfigError on data; PLAN_ParticleNet P1, 2026-11-28): RNTuple Train_<CH>,
//     Central lane, for the ParticleNet training. Selection = the SR selection (filters, exact loose
//     lepton counts, trigger and plateau, OS / |sum q| = 1, m(OS) > 12 GeV, >= 2 jets) except: the
//     leptons only need the loose ID (any number tight), no N_b requirement, and the conversion
//     sample filter (C2) is not applied (category stored; passSR includes it). Photon-pT stitching
//     is applied. No Z window, both charge signs. Fields: mass1, mass2, pT1, pT2, nJets, nBJets, run,
//     lumi, event, the object fields above, and
//       nTight (int), allTight (bool), passSR (bool: the event is in SR_<CH>_Central, i.e. all
//         tight, conversion filter passed, N_b >= 1),
//       weight_genpu (float) = MCweight (sign x xsec / sum of signs) x lumi x PU (nominal) x prescale
//         only: no lepton, trigger or b-tag SFs (user decision); it includes the prescale factor N,
//       prescale (int) = N: per-sample training prescale (data/TrainTreePrescale.yaml, key MCSample or
//         MCSample without "Skim_TriLep_", default 1): an event is kept iff N == 1 or
//         splitmix64(event) % N == 0 (decorrelated from the k-fold event % 5); Train_<CH> only,
//       weight_fake (float) = -prod(-f / (1 - f)) over the loose-not-tight leptons with the Central
//         2024 rates of the data Nonprompt lane (fakerate_HcToWA.json, f at |eta| (electron |eta_SC|)
//         and pT_corr); 1 for all-tight events (not the -1 of the empty product),
//       category (int, truth event category as truth/event_category), lep_genType
//         (std::vector<int>, GenLeptonType per lepton, lepton order), signal: matchedPair.
//   QuantObj (with SRTree and / or TrainTree; ChargedHiggsAnalysisV4 PLAN_Optimization O1, an option to
//     compare): lep_eta, lep_phi, lep_mass, jet_eta, jet_phi, jet_mass and MET_phi stored in half
//     precision (RNTuple kReal16, float16 with a 10-bit mantissa: <= 2^-11 relative, ~1e-3 absolute
//     for |phi| ~ 3; readers get float). lep_pt, jet_pt, MET_pt, mass1/2, pT1/2 and the weights stay
//     float32. No 16-bit quantized columns: hadd (ROOT 6.40.02) cannot merge them. Without the flag
//     the RNTuples are unchanged.
//   RunSyst: the event-loop lanes and the weight fields of SRTree (no extra histogram lanes).
//   BTagEffHists: b-tag efficiency num/den histograms (HcToWABase::FillBTagEffHists, top level) for the
//     jets of the tight MC events after the lepton selection and the conversion filter, weight
//     gen x norm x PU (PLAN_Signal S1 (b), cross-check of DiLepton MeasBTagEff).
// With the flags off the histogram output is unchanged; SRTree object fields and TrainTree
// (2026-11-28) leave the histograms unchanged.
// Efficiency (ChargedHiggsAnalysisV4 docs/PLAN_Optimization.md, 2026-11-28): the SR_* / Train_* RNTuples
// use the Sparse output profile (4 MB clusters instead of 64 MB: memory); a lepton-count pre-check
// (loose ID, |eta|, largest lane pT) runs before the event filters and the lanes (PassLeptonPreCheck).
// Per event (values unchanged): trigger decisions, truth types per lepton (the event-loop lanes use
// the truth only for the conversion filter: skipped there for other samples), JetID seed, lepton /
// trigger / PU / b-tag weight factors (HcToWABase caches), nominal MET pieces; the event-loop lanes
// compute their MET only for SR events.

#include <HcToWA/GenLeptonType.h>
#include <HcToWA/HcToWABase.h>
#include <HcToWA/TriLepHists.h>
#include "SystematicHelper.h"

#include <TLorentzVector.h>

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

class TriLepton : public HcToWABase {
public:
    TriLepton();
    ~TriLepton();

    void initializeAnalyzer() override;
    void executeEvent() override;

    enum Ch : int { k1E2Mu = 0, k3Mu, k2E1Mu, kNCh };
    enum Region : int { kSR = 0, kZFake, kZG, kWZ, kSB, kNReg };
    enum Lane : int {
        kCentral = 0, kDYGVeto, kNonprompt, kNonpromptUp, kNonpromptDown,
        kNonpromptMuUp, kNonpromptMuDown, kNonpromptElUp, kNonpromptElDown, kNLane
    };
    // Event-loop variations of the SR RNTuples: HcToWABase::EvtVar.
    // MC weight factors of the SR RNTuple weight fields.
    enum WFactor : int { kWPU = 0, kWMuID, kWElID, kWElReco, kWTrig, kWBTag, kNWFactors };

private:
    using VarHists = HcToWATriLep::VarHists; // histogram set (TriLepHists.h)
    using Vals = HcToWATriLep::Vals;
    struct TruthHists {
        Hist1DHandle category;
        Hist1DHandle lepType;
        Hist2DHandle elTypeVsFlav;
    };
    // Selected objects and derived quantities of one lane.
    struct Cand {
        int ch = -1;
        bool allTight = true;
        std::vector<std::size_t> mu, elVeto, el; // raw indices; mu, el sorted by the lane pT
        std::vector<TLorentzVector> pm, pe;      // pT_corr four-vectors (lane pT)
        Vals x;
        bool onZ = false, allOffZ = false;
        float mass1 = -1.f, mass2 = -1.f, pT1 = -1.f, pT2 = -1.f; // SR RNTuple pairs
        std::array<std::array<int, 2>, 2> pairMu{{{{-1, -1}}, {{-1, -1}}}}; // raw muon indices of pair 1, 2
        int category = 0;
        std::vector<int> types;
        std::vector<std::pair<int, int>> elTypeFlav;
        SelectedJetViewCollection sj;
        std::vector<bool> tagged;
        int nJ = 0, nB = 0;
        float metPt = 0.f, metPhi = 0.f;   // lane MET
        bool passConv = true;              // conversion sample filter (C2)
        bool passTrain = false;            // TrainTree selection (Central lane)
        bool anyReg = false;               // in a histogram region
        std::array<bool, kNReg> inReg{};
    };
    struct LNT { bool muon; float absEta; float ptcorr; }; // loose-not-tight lepton of the fake weight
    // SR RNTuple row (fields bound to these members).
    static constexpr int kMaxWFields = 32;
    struct TreeVals {
        float mass1 = 0.f, mass2 = 0.f, pT1 = 0.f, pT2 = 0.f, weight = 0.f;
        int nJets = 0, nBJets = 0, run = 0, lumi = 0, matchedPair = 0;
        std::uint64_t event = 0;
        std::array<float, kMaxWFields> wVar{};
        std::vector<float> wScale, wPdf, wPs;
        // object fields (lepton order: muons, then the electron; jets by descending lane pT)
        std::vector<float> lepPt, lepEta, lepPhi, lepMass;
        std::vector<int> lepCharge;
        std::vector<bool> lepIsMuon, lepIsTight;
        std::vector<float> jetPt, jetEta, jetPhi, jetMass;
        std::vector<bool> jetIsB;
        float metPt = 0.f, metPhi = 0.f;
        // Train_<CH> only
        int nTight = 0, category = 0;
        bool allTight = false, passSR = false;
        float wGenPU = 0.f, wFake = 0.f;
        std::vector<int> lepGenType;
    };
    struct WField {
        std::string name; // weight_<Syst>_{Up,Down}
        int factor = -1;  // WFactor
        int index = 0;    // 1 up, 2 down; b tag: BTagLane
    };
    struct TreeLane {
        EvtVar var = EvtVar::Central;
        std::string name;
        AnalyzerCore::RNTupleHandle handle;
    };

    bool RunCh(int ch) const { return ch == k1E2Mu ? run1E2Mu_ : (ch == k3Mu ? run3Mu_ : run2E1Mu_); }
    // region r exists in channel ch: 1E2MU and 3MU all but SB; 2E1MU SB and ZG (e e mu conversion CR)
    static bool InChannel(int ch, int r) { return ch == k2E1Mu ? (r == kSB || r == kZG) : r != kSB; }
    // region of the RNTuples of channel ch: SR (e mu mu, mu mu mu), SB (e e mu)
    static int TreeRegion(int ch) { return ch == k2E1Mu ? kSB : kSR; }
    bool PassLeptonPreCheck() const;
    bool SelectLane(EvtVar v, const Event &ev, float w0, Cand &c);
    void ProcessCentral(const Event &ev, float w0, const Cand &c);
    float MCWeight(const Event &ev, float w0, const Cand &c, bool allVar,
                   std::array<std::array<float, kNBTagLanes>, kNWFactors> &fv) const;
    void LaneMET(EvtVar v, const Event &ev, float &pt, float &phi) const;
    bool PassChannelTrigger(int ch, const Event &ev);
    int LeptonType(bool electron, std::size_t rawIdx);
    void BookTrees();
    void BookTrainTrees();
    void BindObjectFields(AnalyzerCore::RNTupleHandle &h);
    void SetTreeBase(const Cand &c);
    void FillTrain(const Event &ev, float w0, const Cand &c);
    void LooseNotTight(const Cand &c, std::vector<LNT> &lnt) const;
    void FindGenAMuons();
    int MatchedPair(const Cand &c) const;
    float LeadingLHEPhotonPt();
    bool GenPhotonInDYGPhaseSpace();

    bool run1E2Mu_ = false, run3Mu_ = false, run2E1Mu_ = false; //!
    bool srTree_ = false, runSyst_ = false, btagEffHists_ = false, isSignal_ = false; //!
    bool trainTree_ = false; //!
    bool quantObj_ = false;  //!
    int trainPrescale_ = 1;  //! Train_<CH> prescale N (data/TrainTreePrescale.yaml), RNTuple field prescale
    bool dygPhase_ = false; //! current event in the DYG generator phase space
    std::unique_ptr<SystematicHelper> systHelper_; //!
    std::vector<EvtVar> activeEvtVars_;            //! Central first
    std::vector<EvtVar> preMuVars_, preElVars_;    //! lepton variations of the evaluated lanes (pre-check)
    std::array<std::vector<TreeLane>, kNCh> treeLanes_; //! [0] = Central (MC) / Nonprompt (data)
    std::array<std::vector<WField>, kNCh> wFields_;     //! MC Central weight fields
    std::array<AnalyzerCore::RNTupleHandle, kNCh> trainTrees_; //! Train_<CH> (TrainTree)
    TreeVals tv_;                                       //!
    Cand cand_;                                         //!
    std::vector<int> genAMu_;                           //! generator muons from A (signal)
    LeptonSel lepSel_;                                  //! leptons of the current lane
    // per-event caches (PLAN_Optimization Tier 1): trigger decisions, truth types, nominal MET pieces
    static constexpr int kTypeUnset = -1000;
    std::int8_t trigEMu_ = -1, trigDblMu_ = -1;         //! -1 not evaluated
    bool truthReady_ = false;                           //!
    std::vector<int> muType_, elType_;                  //! GenLeptonType per raw index
    bool isConvSample_ = false, isDY2J_ = false, hasLHEPhoton_ = false; //!
    float stitchMax_ = -1.f; //! upper LHE photon pT (< 0: none)
    std::array<Hist1DHandle, kNCh> cutflow_, cutflowLNT_, truthPre_; //! truthPre_: category before the conversion filter (MC)
    std::array<std::array<std::array<VarHists, kNLane>, kNReg>, kNCh> h_; //!
    std::array<std::array<bool, kNLane>, kNReg> booked_{}; //!
    std::array<std::array<TruthHists, kNReg>, kNCh> truth_; //!
    Hist1DHandle hLHEPhoPt_, hLHEPhoDRl_, hLHEPhoEta_, hGenPhoPt_, hGenPhoDRl_, hStitch_; //!
    GenLeptonType truthTool_; //!
    GenViewCollection gens_;  //!
};

#endif
