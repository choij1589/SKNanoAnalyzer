#ifndef HcToWA_MeasTrigEff_h
#define HcToWA_MeasTrigEff_h

// Trigger-leg and pairwise-filter efficiencies for 2024 (ChargedHiggsAnalysisV4
// docs/PLAN_Trigger.md step 2; decisions T1-T7 in docs/LOG_Trigger.md).
// Reference-trigger method, cut and count; numerator/denominator histograms only,
// efficiencies are formed by the measurement script. Modes (user flags):
//   MeasElLegs    e-mu electron legs (Ele12, Ele23): exactly one tight muon and one
//                 tight electron (our IDs), dR > 0.4; tag muon fires HLT_IsoMu24,
//                 matched to a bit-3 ("1mu") object with pT > 24, offline pT > 26 GeV.
//                 Denominators conditioned on the tag muon passing the muon leg of the
//                 same path (bit 5 "1mu-1e" with pT > 23 for Ele12, > 8 for Ele23) (T5);
//                 pass = electron object with bit 6 ("1e-1mu") AND bit 0
//                 ("CaloIdL_TrackIdL_IsoVL") and pT > 12 / 23. Also stored: the
//                 unconditioned denominator and bit 6 alone.        Data: Muon0/1.
//   MeasMuLegs    e-mu muon legs (Mu23, Mu8): same e-mu selection; tag electron fires
//                 HLT_Ele30_WPTight_Gsf, matched to a bit-18 object with pT > 30,
//                 offline pT > 32 GeV (T7); pass = muon object with bit 5 and
//                 pT > 23 / 8.                                      Data: EGamma0/1.
//   MeasDblMuPair dimuon DZ and DZ_Mass3p8: exactly two tight muons, no loose
//                 electron, opposite sign, pT > 20 / 10, m > 50 GeV, dR > 0.3; reference
//                 HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL fired with the legs matched (bit 4,
//                 pT > 17 and > 8 on different muons); pass = the _DZ / _DZ_Mass3p8
//                 path fired (T6).                                  Data: Muon0/1.
//   MeasEMuPair   e-mu DZ per path: the non-DZ path fired with its legs matched in its
//                 offline region; pass = the DZ version fired (T6). Data: MuonEG.
// Leg histograms: (|eta| (electrons: |eta_SC|), pT) with fine pT bins (1 GeV up to
// 60 GeV) and eta edges containing all planned coarse binnings; for opposite and same
// sign (T2 contamination check), corrected and uncorrected pT (T4), and in MC also
// without the reference trigger ("noref", T2 bias check). MC weight: MCweight x lumi
// x PU. Event filters and jet veto map as DiLepton. Trigger objects matched within
// dR < 0.1.

#include <HcToWA/HcToWABase.h>

#include <cstdint>
#include <map>
#include <string>
#include <vector>

class MeasTrigEff : public HcToWABase {
public:
    MeasTrigEff();
    ~MeasTrigEff();

    void initializeAnalyzer() override;
    void executeEvent() override;

    static constexpr float kTrigDR = 0.1f;

private:
    struct Leptons {
        std::vector<std::size_t> muLoose, muTight, elLoose, elTight; // pT-sorted
    };
    void BuildLeptons(Leptons &out) const;
    void EMuEvent(const Event &ev, const TrigObjViewCollection &tos, const Leptons &lep, float w);
    void DblMuEvent(const Event &ev, const TrigObjViewCollection &tos, const Leptons &lep, float w);
    void Fill2(const std::string &key, float x, float y, float w);
    void Fill1(const std::string &key, float x, float w);

    bool measElLegs_ = false;    //!
    bool measMuLegs_ = false;    //!
    bool measDblMuPair_ = false; //!
    bool measEMuPair_ = false;   //!
    float lumi_ = -1.f;          //!
    MuonViewCollection muons_;         //!
    ElectronViewCollection electrons_; //!
    JetViewCollection jets_;           //!
    std::vector<std::uint8_t> muBits_; //!
    std::vector<std::uint8_t> elBits_; //!
    std::map<std::string, Hist2DHandle> h2_; //!
    std::map<std::string, Hist1DHandle> h1_; //!
    Hist1DHandle cutflow_; //!
};

#endif
