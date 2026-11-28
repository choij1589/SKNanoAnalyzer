#ifndef HcToWA_HcToWABase_h
#define HcToWA_HcToWABase_h

// Shared base of the H+ -> W A (A -> mu mu) analyzers for 2024 (NanoAODv15,
// RNTuple), ported from the B2G-25-013 production code (old SKNano
// Analyzers/src/DiLeptonBase.cc, DataFormats/src/{Muon,Electron}.cc).
//
// - Our lepton IDs, evaluated once per object per event into a bitmask. The
//   SKNano 2.0 built-in HcToWA* IDs are NOT used (electron trigger-emulation
//   variables are stubs there; the muon tight ID compares TkRelIso with
//   0.4*Pt()).
// - Electron trigger emulation reads the private v15 custom branches through
//   required column handles (a missing branch fails the job at init).
// - Event filters: JME Run 3 noise filters (PassNoiseFilter) AND
//   Flag_ecalBadCalibFilter for 2024 (missing from the SKNano 2.0 Run 3 list).
// - b tagging: UParT Medium, fixed-WP method-1a event weight (no SKNano helper
//   exists), BTV "mujets" SFs for b/c jets and "light" for light jets, with the
//   correlated/uncorrelated variations; efficiencies from the era btagging_eff.
// - Top pT: the analytic function of the old MyCorrection (data/NNLO fit),
//   since SKNano 2.0 only offers a 13 TeV ONNX model.

#include <AnalyzerFramework/AnalyzerCore.h>

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

class HcToWABase : public AnalyzerCore {
public:
    HcToWABase();
    ~HcToWABase();

    void initializeAnalyzer() override;
    void executeEvent() override {}

    enum IDBit : std::uint8_t { kLoose = 1u << 0, kTight = 1u << 1 };

    // b-tag event weight lanes (method 1a)
    enum BTagLane : int {
        kBTagNom = 0,
        kBTagHFcorrUp, kBTagHFcorrDown, kBTagHFuncorrUp, kBTagHFuncorrDown,
        kBTagLFcorrUp, kBTagLFcorrDown, kBTagLFuncorrUp, kBTagLFuncorrDown,
        kNBTagLanes
    };
    struct BTagJet {
        float pt;
        float eta;
        int flav;
        bool tagged;
    };

protected:
    // Private v15 electron branches (RNTuplizer branch table names).
    struct ElectronCustomColumns {
        ColumnHandle<float> deltaEtaInSC;      // Electron_DeltaEtaInSC
        ColumnHandle<float> deltaPhiInSC;      // Electron_DeltaPhiInSC
        ColumnHandle<float> deltaPhiInSeed;    // Electron_DeltaPhiInSeed
        ColumnHandle<float> ecalPFClusIso;     // Electron_ecalPFClusIso
        ColumnHandle<float> hcalPFClusIso;     // Electron_hcalPFClusIso
        ColumnHandle<float> dr03HcalTowerSumEt;// Electron_dr03HcalTowerSumEt
        ColumnHandle<float> superclusterPhi;   // Electron_superclusterPhi
        ColumnHandle<float> superclusterEnergy;// Electron_superclusterEnergy
    };

    // Lepton IDs (bitmask per raw object index).
    void EvaluateMuonIDs(const MuonViewCollection &muons,
                         std::vector<std::uint8_t> &bits) const;
    void EvaluateElectronIDs(const ElectronViewCollection &electrons, float rho,
                             std::vector<std::uint8_t> &bits) const;
    bool PassElectronTriggerEmulation(const ElectronView &electron,
                                      std::size_t rawIdx, float rho) const;

    // Analysis RNTuples (TriLepton SR / Train, TnP producers): ZSTD level 5 instead of the framework
    // default LZ4 level 1 (ChargedHiggsAnalysisV4 PLAN_Optimization O2; content identical). The skims
    // (SnapshotSelectedInput) do not go through this path.
    RNTupleHandle BookAnalysisRNTuple(const std::string &name,
                                      RNTupleOutputProfile profile = RNTupleOutputProfile::Fast);

    // Event filters (noise filters + ecalBadCalibFilter for 2024).
    bool PassEventFilters(const JetViewCollection &jets, const Event &ev);

    // Top pT reweighting (analytic, TT powheg only; 1 otherwise).
    float TopPtWeight();

    // Method-1a b-tag weight. With allVariations=false only kBTagNom is set.
    void BTagWeights(const std::vector<BTagJet> &jets, bool allVariations,
                     std::array<float, kNBTagLanes> &out) const;
    bool BTagWeightAvailable() const { return btagReady; }
    void LoadBTagCorrections();

    // b-tag efficiency histograms (ChargedHiggsAnalysisV4 PLAN_Signal S1, method of the old
    // MeasJetTagEff.cc): den / num (UParT Medium) per hadron flavour (0, 4, 5) in |eta|
    // {0, 0.8, 1.6, 2.1, 2.5} x pT {20, 30, 50, 70, 100, 140, 200, 300, 600, 1000} GeV (overflow in
    // the last pT bin), at the top level of the output with the keys of scripts/makeTaggingEffJson.py:
    //   tagging#b##era#<era>##flavor#<F>##systematic#central##den
    //   tagging#b##era#<era>##tagger#<tagger>##working_point#M##flavor#<F>##systematic#central##num
    void BookBTagEffHists();
    void FillBTagEffHists(const SelectedJetViewCollection &jets, float w) const;

    // Our lepton ID scale factors (tag and probe, 2024; ChargedHiggsAnalysisV4
    // LeptonID/python/makeSFJson.py): data/2024/LeptonID/{muon,electron}_ID_HcToWA.json,
    // looked up at the corrected pT (muons: signed eta; electrons: supercluster eta).
    // var: 0 nominal, 1 up, 2 down (total uncertainty). MC only; 1 for data. Opt-in: an analyzer
    // that applies them calls LoadIDScaleFactors() in its initializeAnalyzer (MC).
    void LoadIDScaleFactors();
    float MuonIDSF(float eta, float pt, int var) const;
    float ElectronIDSF(float scEta, float pt, int var) const;

    // Trigger efficiencies and SFs (ChargedHiggsAnalysisV4 PLAN_Trigger T1, step 3):
    // data/2024/Trigger/trigger_HcToWA.json (Trigger/python/makeTrigJson.py): leg efficiencies
    // in data and MC vs (|eta| (electrons |eta_SC|), corrected pT) and the inclusive pairwise
    // filters. Per-event efficiency = true OR of the paths from per-lepton leg probabilities
    // (nesting within a lepton: Mu17 => Mu8, Mu23 => Mu8, Ele23 => Ele12; independence between
    // leptons), enumerating the 3^N leg states, times the pairwise filter:
    //   DblMu: one muon passes Mu17 and a different one Mu8; x DZ (= DZ_Mass3p8)
    //   EMu:   (muon Mu23 and electron Ele12) or (muon Mu8 and electron Ele23); x DZ
    // SF = eff_data / eff_MC. var 1 (up): all data efficiencies up and MC down, var 2 the
    // opposite (one nuisance per path set, T3); the relative shift |SF_var / SF - 1| is applied
    // symmetrically (SF (1 +- shift)). No MC closure term (LOG_Trigger). Opt-in:
    // LoadTriggerEfficiencies() in the analyzer's initializeAnalyzer (MC).
    struct TrigLep { bool muon; float absEta; float pt; };
    enum TrigSet : int { kTrigDblMu = 0, kTrigEMu, kNTrigSets };
    void LoadTriggerEfficiencies();
    double TrigEff(int set, const std::vector<TrigLep> &leps, bool data, int var) const;
    float TrigSF(int set, const std::vector<TrigLep> &leps, int var) const;
    // TrigSF for var 0, 1, 2 at once (the nominal efficiencies evaluated once); same values.
    void TrigSFAll(int set, const std::vector<TrigLep> &leps, std::array<float, 3> &out) const;

    // Per-event caches (ChargedHiggsAnalysisV4 PLAN_Optimization Tier 1): values identical to the
    // uncached calls, computed once per event (lane-independent inputs). ResetEventCaches() must be
    // called once per event before any of them (they throw a LogicError otherwise).
    void ResetEventCaches();
    float PUWeightCached(const Event &ev, int var) const; // GetPUWeight(nTrueInt), var 0 nom, 1 up, 2 down
    // per raw lepton index, at the nominal pT (as MuonIDSF / ElectronIDSF / GetElectronRECOSF)
    float MuonIDSFCached(std::size_t i, const MuonView &m, int var) const;
    float ElectronIDSFCached(std::size_t i, const ElectronView &e, int var) const;
    float ElectronRecoSFCached(std::size_t i, const ElectronView &e, int var) const;
    // trigger SF of the leptons (muons, then electrons; nominal |eta| (electrons |eta_SC|) and pT, in the
    // given order), cached by (set, raw index lists); out[var] (allVar: 0, 1, 2; else 0 only, 1 and 2 = 0)
    void TrigSFCached(int set, const MuonViewCollection &muons, const std::vector<std::size_t> &mu,
                      const ElectronViewCollection &electrons, const std::vector<std::size_t> &el,
                      bool allVar, std::array<float, 3> &out) const;
    // method-1a b-tag weight of selected jets, cached by (jet indices, kinematic projection); out as
    // BTagWeights (without allVar: out[kBTagNom], the other lanes 1). taggedAt(k): jet k is b tagged.
    template <typename TaggedAt>
    void BTagWeightsCached(const SelectedJetViewCollection &jets, TaggedAt taggedAt, bool allVar,
                           std::array<float, kNBTagLanes> &out) const;
    // jets passing the tight JetID with |eta| <= 2.5 (raw indices, ascending): the JetID is lane
    // independent, so SelectJetIndices(jets, TightJetSeed(jets), NOCUT, pt, 2.5, jes, jer) equals
    // SelectJetIndices(jets, TIGHT, pt, 2.5, jes, jer) for every lane with one JetID pass per event.
    const std::vector<std::size_t> &TightJetSeed(const JetViewCollection &jets) const;

    std::unique_ptr<ElectronCustomColumns> elCols; //!
    correction::Correction::Ref btagRefHF;  //!
    correction::Correction::Ref btagRefLF;  //!
    correction::Correction::Ref btagRefEff; //!
    std::string btagWPStr;     //!
    bool btagReady = false; //!
    float bTagWP = 0.f; //!
    bool isTTPowheg = false; //!
    bool is2024 = false; //!
    std::unique_ptr<correction::CorrectionSet> idSFMuonSet; //!
    std::unique_ptr<correction::CorrectionSet> idSFElectronSet; //!
    correction::Correction::Ref idSFMuon;     //!
    correction::Correction::Ref idSFElectron; //!
    std::unique_ptr<correction::CorrectionSet> trigSet; //!
    std::array<correction::Correction::Ref, 4> trigLegMu_;  //! DblMu17, DblMu8, EMu23, EMu8
    std::array<correction::Correction::Ref, 2> trigLegEl_;  //! EMu Ele23, Ele12
    correction::Correction::Ref trigPair_;                  //!
    std::array<Hist2DHandle, 3> btagEffDen_, btagEffNum_;   //! flavour 0, 4, 5

private:
    struct SFSlot { std::array<float, 3> v{}; std::uint8_t has = 0; };
    void RequireCacheEvent() const;
    Long64_t cacheEntry_ = -2;                                    //!
    mutable std::array<float, 3> puCache_{};                     //!
    mutable std::uint8_t puHas_ = 0;                             //!
    mutable std::vector<SFSlot> sfMuID_, sfElID_, sfElReco_;     //!
    mutable std::array<bool, kNTrigSets> trigHas_{}, trigHasVar_{}; //!
    mutable std::array<std::vector<std::size_t>, kNTrigSets> trigKeyMu_, trigKeyEl_; //!
    mutable std::array<std::array<float, 3>, kNTrigSets> trigVals_{}; //!
    mutable bool btagHas_ = false, btagHasVar_ = false;          //!
    mutable std::vector<std::size_t> btagKey_;                   //!
    mutable JetKinematicProjection btagKeyProj_{};               //!
    mutable std::array<float, kNBTagLanes> btagVals_{};          //!
    mutable bool jetSeedHas_ = false;                            //!
    mutable std::vector<std::size_t> jetSeed_;                   //!
};

template <typename TaggedAt>
void HcToWABase::BTagWeightsCached(const SelectedJetViewCollection &jets, TaggedAt taggedAt, bool allVar,
                                   std::array<float, kNBTagLanes> &out) const {
    RequireCacheEvent();
    const bool hit = btagHas_ && (!allVar || btagHasVar_) && btagKeyProj_ == jets.projection() &&
                     btagKey_ == jets.indices();
    if (!hit) {
        std::vector<BTagJet> bj;
        bj.reserve(jets.size());
        for (std::size_t k = 0; k < jets.size(); ++k) {
            const auto j = jets[k];
            bj.push_back({j.Pt(), j.Eta(), static_cast<int>(j.HadronFlavour()), static_cast<bool>(taggedAt(k))});
        }
        BTagWeights(bj, allVar, btagVals_);
        btagHas_ = true;
        btagHasVar_ = allVar;
        btagKey_ = jets.indices();
        btagKeyProj_ = jets.projection();
    }
    if (allVar) {
        out = btagVals_;
    } else {
        out.fill(1.f);
        out[kBTagNom] = btagVals_[kBTagNom];
    }
}

#endif
