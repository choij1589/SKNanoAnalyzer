#ifndef HcToWA_Skim_FakeRate_h
#define HcToWA_Skim_FakeRate_h

// Skim for the 2024 fake-rate measurement (ChargedHiggsAnalysisV4
// docs/PLAN_BkgEst.md, decision F6). Keeps the full input schema for events with
//   one of the prescaled fake-rate paths fired: HLT_Mu8_TrkIsoVVL, HLT_Mu17_TrkIsoVVL,
//   HLT_Ele8/12/23_CaloIdL_TrackIdL_IsoVL_PFJet30, and
//   >= 1 lepton candidate (muon |eta| < 2.4 or electron |eta| < 2.5, NanoAOD pT > 8 GeV).
// No lepton ID is applied, so the loose and tight definitions can still change
// on the skim. No corrections are loaded (NanoAOD pT, margin below the 10 GeV
// analysis threshold). Run with SKNano.py --skimming_mode; output:
// Skim_FakeRate_<sample>.

#include <AnalyzerFramework/AnalyzerCore.h>

#include <vector>

class Skim_FakeRate : public AnalyzerCore {
public:
    Skim_FakeRate();
    ~Skim_FakeRate();

    void initializeAnalyzer() override;
    void executeEvent() override;
    void WriteHist() override;

    static constexpr float kMinPt = 8.f;
    static constexpr float kMuonEta = 2.4f;
    static constexpr float kElectronEta = 2.5f;

private:
    std::vector<Long64_t> selected_; //!
    Long64_t nSeen_ = 0;             //!
    Long64_t nTrig_ = 0;             //!
};

#endif
