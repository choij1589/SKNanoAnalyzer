#include <HcToWA/ElectronTnPProducer.h>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace {

using V = MyCorrection::variation;
constexpr float kElectronMass = 0.000511f;

// NanoAOD v15 (CMSSW_15_0_X PhysicsTools/NanoAOD/python/triggerObjects_cff.py)
// TrigObj id 11 qualityBits: 1 "hltEle*WPTight*TrackIsoFilter*",
// 6 "hltMu*TrkIsoVVL*Ele*CaloIdLTrackIdLIsoVL*Filter*" (1e-1mu),
// 12 "hltEle*CaloIdVTGsfTrkIdTGsfDphiFilter" (CaloIdVT_GsfTrkIdT),
// 14 "hltEG175HEFilter OR hltEG200HEFilter"; id 22 bit 7 "hltEG200HEFilter".
constexpr ULong64_t kEleWPTight = 1ull << 1;
constexpr ULong64_t kEle1e1mu = 1ull << 6;
constexpr ULong64_t kEleCaloIdVT = 1ull << 12;
constexpr ULong64_t kElePhoton175or200 = 1ull << 14;
constexpr ULong64_t kPhoEG200 = 1ull << 7;

using HcToWATnP::DeltaPhi;
using HcToWATnP::DeltaR;

struct TrigMatch {
    std::vector<std::size_t> idx; // e/gamma TrigObj (id 11 or 22) within dR
    std::size_t best = static_cast<std::size_t>(-1); // closest id 11 object
};
TrigMatch MatchTrigObjs(const TrigObjViewCollection &tos, float eta, float phi) {
    TrigMatch m;
    float bestDR = ElectronTnPProducer::kTrigDR;
    for (std::size_t k = 0; k < tos.size(); ++k) {
        const auto t = tos[k];
        const int id = t.Id();
        if (id != 11 && id != 22) continue;
        const float dr = DeltaR(eta, phi, t.Eta(), t.Phi());
        if (!(dr < ElectronTnPProducer::kTrigDR)) continue;
        m.idx.push_back(k);
        if (id == 11 && dr < bestDR) { bestDR = dr; m.best = k; }
    }
    return m;
}
bool HasBit(const TrigObjViewCollection &tos, const TrigMatch &m, int id, ULong64_t bit,
            float minPt) {
    for (const auto k : m.idx) {
        const auto t = tos[k];
        if (t.Id() == id && (t.FilterBits() & bit) && t.Pt() > minPt) return true;
    }
    return false;
}

} // namespace

ElectronTnPProducer::ElectronTnPProducer() {}
ElectronTnPProducer::~ElectronTnPProducer() {}

void ElectronTnPProducer::initializeAnalyzer() {
    HcToWABase::initializeAnalyzer();
    if (!IsDATA) wNorm_ = (sumW != 0.f) ? sumSign / sumW : 1.f;
    cout << "[ElectronTnPProducer] weight normalisation sumSign/sumW = " << wNorm_ << endl;

    out_ = BookAnalysisRNTuple("electron/Events"); // ZSTD-5 (PLAN_Optimization O2)
    auto &r = r_;
    HcToWATnP::BindEventFields(out_, r, !IsDATA);
    out_.Field("tag_passEle32", r.tag_passEle32).Field("tag_passEle115", r.tag_passEle115)
        .Field("tag_passPhoton200", r.tag_passPhoton200).Field("tag_trig", r.tag_trig)
        .Field("tag_isMVANoIsoWP90", r.tag_isMVANoIsoWP90).Field("tag_cutBased", r.tag_cutBased)
        .Field("tag_q", r.tag_q).Field("tag_pt", r.tag_pt).Field("tag_pt_cor", r.tag_pt_cor)
        .Field("tag_eta", r.tag_eta).Field("tag_phi", r.tag_phi).Field("tag_sc_eta", r.tag_sc_eta)
        .Field("tag_miniPFRelIso", r.tag_miniPFRelIso).Field("tag_pfRelIso03", r.tag_pfRelIso03);
    out_.Field("probe_q", r.probe_q).Field("probe_cutBased", r.probe_cutBased)
        .Field("probe_lostHits", r.probe_lostHits).Field("probe_convVeto", r.probe_convVeto)
        .Field("probe_isMVANoIsoWP90", r.probe_isMVANoIsoWP90)
        .Field("probe_isMVANoIsoWP80", r.probe_isMVANoIsoWP80)
        .Field("probe_isMVAIsoWP90", r.probe_isMVAIsoWP90)
        .Field("probe_isMVAIsoWP80", r.probe_isMVAIsoWP80)
        .Field("probe_passTrigEmu", r.probe_passTrigEmu)
        .Field("probe_isHcToWALoose", r.probe_isHcToWALoose)
        .Field("probe_isHcToWATight", r.probe_isHcToWATight)
        .Field("probe_Ele23EMuLeg", r.probe_Ele23EMuLeg).Field("probe_Ele12EMuLeg", r.probe_Ele12EMuLeg)
        .Field("probe_Ele32", r.probe_Ele32)
        .Field("probe_trigBits", r.probe_trigBits).Field("probe_trigPt", r.probe_trigPt)
        .Field("probe_pt", r.probe_pt).Field("probe_pt_cor", r.probe_pt_cor)
        .Field("probe_eta", r.probe_eta).Field("probe_phi", r.probe_phi)
        .Field("probe_sc_eta", r.probe_sc_eta).Field("probe_sc_abseta", r.probe_sc_abseta)
        .Field("probe_mvaNoIso", r.probe_mvaNoIso).Field("probe_mvaIso", r.probe_mvaIso)
        .Field("probe_miniPFRelIso", r.probe_miniPFRelIso).Field("probe_pfRelIso03", r.probe_pfRelIso03)
        .Field("probe_sip3d", r.probe_sip3d).Field("probe_dz", r.probe_dz).Field("probe_dxy", r.probe_dxy)
        .Field("probe_sieie", r.probe_sieie).Field("probe_hoe", r.probe_hoe)
        .Field("probe_dEtaInSC", r.probe_dEtaInSC).Field("probe_dPhiInSeed", r.probe_dPhiInSeed)
        .Field("probe_ecalPFClusIso", r.probe_ecalPFClusIso)
        .Field("probe_hcalPFClusIso", r.probe_hcalPFClusIso)
        .Field("probe_dr03TkSumPt", r.probe_dr03TkSumPt);
    out_.Field("pair_probeMultiplicity", r.pair_probeMultiplicity)
        .Field("pair_mass", r.pair_mass).Field("pair_mass_cor", r.pair_mass_cor)
        .Field("pair_pt", r.pair_pt).Field("pair_dr", r.pair_dr);
    if (!IsDATA) HcToWATnP::BindGenFields(out_, r);

    hists_.Book(Hists("TnP")); // cutflow bin 2: HLT OR
}

void ElectronTnPProducer::executeEvent() {
    hists_.cutflow.Fill(0.);
    Event ev = GetEvent();
    const auto jets = GetAllJetViews();
    if (!PassEventFilters(jets, ev)) return;
    hists_.cutflow.Fill(1.);
    const bool hEle32 = static_cast<bool>(HLT_Ele32_WPTight_Gsf);
    const bool hEle115 = static_cast<bool>(HLT_Ele115_CaloIdVT_GsfTrkIdT);
    const bool hPho200 = static_cast<bool>(HLT_Photon200);
    if (!(hEle32 || hEle115 || hPho200)) return;
    hists_.cutflow.Fill(2.);

    const auto electrons = GetAllElectronViews();
    const std::size_t n = electrons.size();
    if (n < 2) return;
    const auto tos = GetAllTrigObjViews();

    std::vector<char> isTag(n, 0), isProbe(n, 0);
    std::vector<TrigMatch> tm(n);
    // Preselection passes if the raw (MiniAOD) or the scale/smear-corrected pT passes,
    // so the measurement can bin and cut on either (both are stored).
    std::vector<float> ptRaw(n), ptPre(n), scEta(n);
    std::vector<char> pEle32(n, 0), pEle115(n, 0), pPho200(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const auto e = electrons[i];
        ptRaw[i] = e.MiniAODPt();
        ptPre[i] = std::max(ptRaw[i], static_cast<float>(e.Pt()));
        scEta[i] = e.ScEta();
        if (!(std::fabs(scEta[i]) < kEta)) continue;
        if (ptPre[i] > kProbePt) isProbe[i] = 1;
        if (ptPre[i] > kTagPt && e.CutBased() == LeptonID::ElectronCutBasedWP::TIGHT) {
            tm[i] = MatchTrigObjs(tos, e.Eta(), e.Phi());
            pEle32[i] = hEle32 && HasBit(tos, tm[i], 11, kEleWPTight, 32.f);
            pEle115[i] = hEle115 && HasBit(tos, tm[i], 11, kEleCaloIdVT, 115.f);
            pPho200[i] = hPho200 && (HasBit(tos, tm[i], 11, kElePhoton175or200, 200.f) ||
                                     HasBit(tos, tm[i], 22, kPhoEG200, 200.f));
            if (pEle32[i] || pEle115[i] || pPho200[i]) isTag[i] = 1;
        }
    }
    int nTag = 0, nProbe = 0;
    for (std::size_t i = 0; i < n; ++i) { nTag += isTag[i]; nProbe += isProbe[i]; }
    hists_.nTags.Fill(nTag);
    hists_.nProbes.Fill(nProbe);
    if (nTag == 0) return;
    hists_.cutflow.Fill(3.);

    auto p4raw = [&](std::size_t i) {
        TLorentzVector v;
        v.SetPtEtaPhiM(ptRaw[i], electrons[i].Eta(), electrons[i].Phi(), kElectronMass);
        return v;
    };
    auto p4cor = [&](std::size_t i) {
        TLorentzVector v;
        v.SetPtEtaPhiM(electrons[i].Pt(), electrons[i].Eta(), electrons[i].Phi(), kElectronMass);
        return v;
    };
    auto inWindow = [](float m) { return m > kMassLow && m < kMassHigh; };
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    for (std::size_t i = 0; i < n; ++i) {
        if (!isTag[i]) continue;
        for (std::size_t j = 0; j < n; ++j) {
            if (j == i || !isProbe[j]) continue;
            if (electrons[i].Charge() + electrons[j].Charge() != 0) continue;
            if (!(DeltaR(electrons[i].Eta(), electrons[i].Phi(), electrons[j].Eta(),
                         electrons[j].Phi()) > kMinDR)) continue;
            if (!inWindow((p4raw(i) + p4raw(j)).M()) && !inWindow((p4cor(i) + p4cor(j)).M())) continue;
            pairs.emplace_back(i, j);
        }
    }
    hists_.nPairs.Fill(pairs.size());
    if (pairs.empty()) return;
    hists_.cutflow.Fill(4.);
    std::vector<unsigned int> mult(n, 0);
    for (const auto &p : pairs) ++mult[p.first];

    auto &r = r_;
    r.rho = Rho_fixedGridRhoFastjetAll;
    EvaluateElectronIDs(electrons, r.rho, elBits_);

    r.run = RunNumber;
    r.lumi = luminosityBlock;
    r.event = event;
    r.nPV = PV_npvs;
    r.nPVsGood = PV_npvsGood;
    r.puppiMET_pt = PuppiMET_pt;
    r.puppiMET_phi = PuppiMET_phi;

    std::vector<int> genOf(n, -1);
    GenViewCollection gens;
    if (!IsDATA) {
        HcToWATnP::SetMCWeights(r, ev.nTrueInt(), genWeight, myCorr->GetPUWeight(ev.nTrueInt(), V::nom),
                                myCorr->GetPUWeight(ev.nTrueInt(), V::up),
                                myCorr->GetPUWeight(ev.nTrueInt(), V::down), wNorm_);
        gens = GetAllGenViews();
        genOf = HcToWATnP::MatchGen(gens, 11, electrons, ptRaw, kGenDR);
    }

    for (const auto &p : pairs) {
        const std::size_t it = p.first, ip = p.second;
        const auto tag = electrons[it];
        const auto probe = electrons[ip];

        r.tag_passEle32 = pEle32[it];
        r.tag_passEle115 = pEle115[it];
        r.tag_passPhoton200 = pPho200[it];
        r.tag_trig = true;
        r.tag_isMVANoIsoWP90 = tag.isMVANoIsoWP90();
        r.tag_cutBased = static_cast<int>(tag.CutBased());
        r.tag_q = tag.Charge();
        r.tag_pt = ptRaw[it];
        r.tag_pt_cor = tag.Pt();
        r.tag_eta = tag.Eta();
        r.tag_phi = tag.Phi();
        r.tag_sc_eta = scEta[it];
        r.tag_miniPFRelIso = tag.MiniPFRelIso();
        r.tag_pfRelIso03 = tag.PfRelIso03();

        r.probe_q = probe.Charge();
        r.probe_cutBased = static_cast<int>(probe.CutBased());
        r.probe_lostHits = probe.LostHits();
        r.probe_convVeto = probe.ConvVeto();
        r.probe_isMVANoIsoWP90 = probe.isMVANoIsoWP90();
        r.probe_isMVANoIsoWP80 = probe.isMVANoIsoWP80();
        r.probe_isMVAIsoWP90 = probe.isMVAIsoWP90();
        r.probe_isMVAIsoWP80 = probe.isMVAIsoWP80();
        r.probe_passTrigEmu = PassElectronTriggerEmulation(probe, ip, r.rho);
        r.probe_isHcToWALoose = elBits_[ip] & kLoose;
        r.probe_isHcToWATight = elBits_[ip] & kTight;
        const TrigMatch ptm = MatchTrigObjs(tos, probe.Eta(), probe.Phi());
        r.probe_Ele23EMuLeg = HasBit(tos, ptm, 11, kEle1e1mu, 23.f);
        r.probe_Ele12EMuLeg = HasBit(tos, ptm, 11, kEle1e1mu, 12.f);
        r.probe_Ele32 = HasBit(tos, ptm, 11, kEleWPTight, 32.f);
        if (ptm.best != static_cast<std::size_t>(-1)) {
            r.probe_trigBits = tos[ptm.best].FilterBits();
            r.probe_trigPt = tos[ptm.best].Pt();
        } else {
            r.probe_trigBits = 0;
            r.probe_trigPt = -1.f;
        }
        r.probe_pt = ptRaw[ip];
        r.probe_pt_cor = probe.Pt();
        r.probe_eta = probe.Eta();
        r.probe_phi = probe.Phi();
        r.probe_sc_eta = scEta[ip];
        r.probe_sc_abseta = std::fabs(scEta[ip]);
        r.probe_mvaNoIso = probe.MvaNoIso();
        r.probe_mvaIso = probe.MvaIso();
        r.probe_miniPFRelIso = probe.MiniPFRelIso();
        r.probe_pfRelIso03 = probe.PfRelIso03();
        r.probe_sip3d = probe.SIP3D();
        r.probe_dz = probe.dZ();
        r.probe_dxy = probe.dXY();
        r.probe_sieie = probe.sieie();
        r.probe_hoe = probe.hoe();
        r.probe_dEtaInSC = (*elCols).deltaEtaInSC[ip];
        r.probe_dPhiInSeed = (*elCols).deltaPhiInSeed[ip];
        r.probe_ecalPFClusIso = (*elCols).ecalPFClusIso[ip];
        r.probe_hcalPFClusIso = (*elCols).hcalPFClusIso[ip];
        r.probe_dr03TkSumPt = probe.dr03TkSumPt();

        const TLorentzVector pr = p4raw(it) + p4raw(ip);
        TLorentzVector tc, pc;
        tc.SetPtEtaPhiM(tag.Pt(), tag.Eta(), tag.Phi(), kElectronMass);
        pc.SetPtEtaPhiM(probe.Pt(), probe.Eta(), probe.Phi(), kElectronMass);
        r.pair_probeMultiplicity = mult[it];
        r.pair_mass = pr.M();
        r.pair_mass_cor = (tc + pc).M();
        r.pair_pt = pr.Pt();
        r.pair_dr = DeltaR(tag.Eta(), tag.Phi(), probe.Eta(), probe.Phi());

        if (!IsDATA) HcToWATnP::FillGen(gens, genOf, electrons, ptRaw, it, ip, r);
        out_.Fill();
    }
}
