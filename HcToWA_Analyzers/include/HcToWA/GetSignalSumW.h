#ifndef HcToWA_GetSignalSumW_h
#define HcToWA_GetSignalSumW_h

// Generator-level sums of weights of the full (unskimmed) signal samples, for the normalization of the
// signal theory variations (ChargedHiggsAnalysisV4 PLAN_Signal, "Signal normalization and theory":
// each variation is scaled by sum(w_nom) / sum(w_var) over all generated events, so that only the
// acceptance effect remains). No selection, no filter, every event of the sample. Histograms
// (top level, TH1D; bin i + 1 = array index i, sum of weights per bin):
//   sumW                  1 bin : sum genWeight
//   nEvents               1 bin : number of events (unweighted)
//   sumW_LHEScaleWeight   n bins: sum genWeight x LHEScaleWeight[i]
//   sumW_LHEPdfWeight     n bins: sum genWeight x LHEPdfWeight[i]
//   sumW_PSWeight         n bins: sum genWeight x PSWeight[i]
// n is the array length of the first event (an array missing there is not booked); a later event
// with another length fails the job. The arrays are the raw factors relative to the nominal, as
// stored in NanoAOD and in the TriLepton SR RNTuples (w_scale, w_pdf, w_ps).

#include <AnalyzerFramework/AnalyzerCore.h>

#include <array>
#include <cstddef>

class GetSignalSumW : public AnalyzerCore {
public:
    GetSignalSumW();
    ~GetSignalSumW();

    void initializeAnalyzer() override;
    void executeEvent() override;

    enum Array : int { kScale = 0, kPdf, kPS, kNArrays };

private:
    Hist1DHandle hSumW_, hNEvents_;           //!
    std::array<Hist1DHandle, kNArrays> hArr_; //!
    std::array<std::size_t, kNArrays> n_{};   //! booked lengths
    bool booked_ = false;                     //!
};

#endif
