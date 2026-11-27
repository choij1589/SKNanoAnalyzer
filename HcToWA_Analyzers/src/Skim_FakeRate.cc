#include <HcToWA/Skim_FakeRate.h>

#include <cmath>
#include <iostream>

namespace {
const RVec<TString> kPaths = {"HLT_Mu8_TrkIsoVVL", "HLT_Mu17_TrkIsoVVL",
                              "HLT_Ele8_CaloIdL_TrackIdL_IsoVL_PFJet30",
                              "HLT_Ele12_CaloIdL_TrackIdL_IsoVL_PFJet30",
                              "HLT_Ele23_CaloIdL_TrackIdL_IsoVL_PFJet30"};
}

Skim_FakeRate::Skim_FakeRate() {}
Skim_FakeRate::~Skim_FakeRate() {}

void Skim_FakeRate::initializeAnalyzer() {
    selected_.clear();
    nSeen_ = 0;
    nTrig_ = 0;
}

void Skim_FakeRate::executeEvent() {
    ++nSeen_;
    Event ev = GetEvent();
    if (!ev.PassTrigger(kPaths)) return; // OR of the paths
    ++nTrig_;
    bool lep = false;
    for (const auto m : GetAllMuonViews())
        if (m.MiniAODPt() > kMinPt && std::fabs(m.Eta()) < kMuonEta) { lep = true; break; }
    if (!lep)
        for (const auto e : GetAllElectronViews())
            if (e.MiniAODPt() > kMinPt && std::fabs(e.Eta()) < kElectronEta) { lep = true; break; }
    if (lep) selected_.push_back(CurrentEntry());
}

void Skim_FakeRate::WriteHist() {
    Hists().Fill("skim/nEvents", 0, static_cast<double>(nSeen_), 3, 0., 3.);
    Hists().Fill("skim/nEvents", 1, static_cast<double>(nTrig_), 3, 0., 3.);
    Hists().Fill("skim/nEvents", 2, static_cast<double>(selected_.size()), 3, 0., 3.);
    std::cout << "[Skim_FakeRate] trigger " << nTrig_ << ", selected " << selected_.size()
              << " / " << nSeen_ << " events" << std::endl;
    SnapshotSelectedInput(std::move(selected_), "Events");
    AnalyzerCore::WriteHist();
}
