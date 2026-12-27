#include "../../commonUtilities.h"
// ===========================================================================
// (1) The shared index scheme. kNPar is the TF1 parameter count.
// ===========================================================================
// The shared index scheme. kNPar is the TF1 parameter count.
namespace ParameterSlot {
    enum {
        // --- signal (DSCB): yield/m0/sigma free, tails fixed from MC
        kYield = 0, kM0, kSigma, kAlphaL, kNL, kAlphaR, kNR,
        // --- binning information for yield-amplitude normalization
        kNBins, kBinWidth, kFitLow,
        // --- ratios to the signal yield, all fixed from MC templates
        kKRefl, kKPiKPi0, kKPiPi, kKPiPiPi0, kKKK,
        // --- combinatorial background, free
        kBkg0, kBkg1, kBkg2,
        // --- reflections optional fit: double gaussian
        kFracRefl12, kM0Refl1, kSigmaRefl1, kM0Refl2, kSigmaRefl2,
        // --- reflections optional fit: double crystal ball
        kAlphaLRefl, kNLRefl, kAlphaRRefl, kNRRefl,
        // --- total number of parameters
        kNPar
    };
}
// -- unit-height shape: no yield inside ---
Double_t DSCB_PDF(Double_t* x, Double_t* par){
    // variable: invariant mass
    const Double_t m = x[0];

    // Parameters: yield, m0, sigma, alphaL, nL, alphaR, nR
    const Double_t yield = par[ParameterSlot::kYield];              // Free parameter
    const Double_t m0 = par[ParameterSlot::kM0];                    // Free parameter
    const Double_t sigma = par[ParameterSlot::kSigma];              // Free parameter
    const Double_t alphaL = TMath::Abs(par[ParameterSlot::kAlphaL]);// Fixed from MC
    const Double_t nL = par[ParameterSlot::kNL];                    // Fixed from MC
    const Double_t alphaR = TMath::Abs(par[ParameterSlot::kAlphaR]);// Fixed from MC
    const Double_t nR = par[ParameterSlot::kNR];                    // Fixed from MC

    // Constants of the tails (computed once per call)
    Double_t AL = TMath::Power(nL / TMath::Abs(alphaL), nL) * TMath::Exp(-0.5 * alphaL * alphaL);
    Double_t BL = (nL / TMath::Abs(alphaL)) - TMath::Abs(alphaL);
    Double_t AR = TMath::Power(nR / TMath::Abs(alphaR), nR) * TMath::Exp(-0.5 * alphaR * alphaR);
    Double_t BR = (nR / TMath::Abs(alphaR)) - TMath::Abs(alphaR);
    // Local shape: height 1 at the peak. [&] = it can use the variables above.
    auto DCSB_shape = [&](double mass) -> double {
        const Double_t t = (mass - m0) / sigma;
        if (t < -alphaL) {                              // Left power law tail
            return AL * TMath::Power(BL - (t), -nL);
        } else if ((t >= -alphaL) && (t <= alphaR)) {   // Gaussian core
            return TMath::Exp(-0.5 * TMath::Power(t, 2));
        } else {                        // Right power law tail
            return AR * TMath::Power(BR + (t), -nR);
        }
    };

    // Normalize by its area in order to get a PDF (1 / GeV)
    const double fitLow = par[ParameterSlot::kFitLow];
    const double binWidth = par[ParameterSlot::kBinWidth];
    const int nBins = static_cast<int>(par[ParameterSlot::kNBins]);
    double area = 0.;
    for (int iBin = 0; iBin < nBins; iBin++) {
        area = area + DCSB_shape(fitLow + (iBin + 0.5) * binWidth) * binWidth;
    }
    // PDF = shape / area (1 / GeV, unit area over the mass window)
    Double_t result = (area > 0.) ? DCSB_shape(x[0]) / area : 0.;

    return result;
}
Double_t DSCBFunction(Double_t* x, Double_t* par) {

    const Double_t yield = par[ParameterSlot::kYield];              // Free parameter
    const double binWidth = par[ParameterSlot::kBinWidth];

    // Conversion to function formula: counts in this bin = Ncounts * PDF(bin center) * bin width / area
    Double_t result = yield * DSCB_PDF(x, par) * binWidth;

    return result;
}
// Double-sided Crystal Ball Function (DSCB) for signal modeling
Double_t DSCBFunctionOld(Double_t* x, Double_t* par) {
    // variable: invariant mass
    const Double_t m = x[0];

    // Parameters: yield, m0, sigma, alphaL, nL, alphaR, nR
    const Double_t yield = par[ParameterSlot::kYield];              // Free parameter
    const Double_t m0 = par[ParameterSlot::kM0];                    // Free parameter
    const Double_t sigma = par[ParameterSlot::kSigma];              // Free parameter
    const Double_t alphaL = TMath::Abs(par[ParameterSlot::kAlphaL]);// Fixed from MC
    const Double_t nL = par[ParameterSlot::kNL];                    // Fixed from MC
    const Double_t alphaR = TMath::Abs(par[ParameterSlot::kAlphaR]);// Fixed from MC
    const Double_t nR = par[ParameterSlot::kNR];                    // Fixed from MC

    // Calculate the normalized DSCB function value
    Double_t result = 0.0;
    const Double_t t = (m - m0) / sigma;
    if (t < -alphaL) {                              // Left exponential tail
        Double_t AL = TMath::Power(nL / TMath::Abs(alphaL), nL) * TMath::Exp(-0.5 * alphaL * alphaL);
        Double_t BL = (nL / TMath::Abs(alphaL)) - TMath::Abs(alphaL);
        result += AL * TMath::Power(BL - ((m - m0) / sigma), -nL);
    } else if ((t >= -alphaL) && (t <= alphaR)) {   // Gaussian core
        result += TMath::Exp(-0.5 * TMath::Power((m - m0) / sigma, 2));
    } else if (t > alphaR) {                        // Right exponential tail
        Double_t AR = TMath::Power(nR / TMath::Abs(alphaR), nR) * TMath::Exp(-0.5 * alphaR * alphaR);
        Double_t BR = (nR / TMath::Abs(alphaR)) - TMath::Abs(alphaR);
        result += AR * TMath::Power(BR + ((m - m0) / sigma), -nR);
    }

    // Adapt to the data number of counts
    result *= yield;

    return result;
}
// Double Gaussian Function for reflections modeling
Double_t Gaussian_PDF(double mass, double mu, double sigma, const Double_t* par) {
    // Evaluate the gaussian value shape at mass m
    auto shape = [&](double m) -> double {
        return TMath::Exp(-0.5 * TMath::Power((m - mu) / sigma,2));
    };

    // Normalize by its area in order to get a PDF (1 / GeV)
    const double lowMassLimit = par[ParameterSlot::kFitLow];
    const double binWidth = par[ParameterSlot::kBinWidth];
    const int nBins = static_cast<int>(par[ParameterSlot::kNBins]);
    double area = 0;
    for (int iBin = 0; iBin < nBins; iBin++) {
        area += shape(lowMassLimit + (iBin + 0.5) * binWidth) * binWidth;
    }
    // PDF = shape / area
    return (area > 0.) ? shape(mass) / area : 0.;
}
Double_t PrimaryGaussianFunction(Double_t* x, Double_t* par) {
    Double_t result = par[ParameterSlot::kYield] * par[ParameterSlot::kKRefl] * par[ParameterSlot::kFracRefl12] * Gaussian_PDF(x[0], par[ParameterSlot::kM0Refl1], par[ParameterSlot::kSigmaRefl1], par) * par[ParameterSlot::kBinWidth];
    return result;
}
Double_t SecondaryGaussianFunction(Double_t* x, Double_t* par) {
    Double_t result = par[ParameterSlot::kYield] * par[ParameterSlot::kKRefl] * (1. - par[ParameterSlot::kFracRefl12]) * Gaussian_PDF(x[0], par[ParameterSlot::kM0Refl2], par[ParameterSlot::kSigmaRefl2], par) * par[ParameterSlot::kBinWidth];
    return result;
}
// Reflections  = N_sig · r_refl                · [f·PDF_G1(m) + (1−f)·PDF_G2(m)]  · w
Double_t DoubleGaussianFunction(Double_t* x, Double_t* par) {
    return PrimaryGaussianFunction(x, par) + SecondaryGaussianFunction(x, par);
}
// ===========================================================================
// (2) Decay channels and branching ratios.
// ===========================================================================
struct BranchingRatios {
    static constexpr double D0ToPiK = 3.936e-2;        // D0 -> K- pi+
    static constexpr double D0ToPiKPi0 = 14.4e-2;      // D0 -> K- pi+ pi0
    // const double D0ToPiKPi0 = 1.15e-2;    // D0 -> K- pi+ pi0, nonresonant
    static constexpr double D0ToPiPi = 1.451e-3;       // D0 -> pi+ pi-
    static constexpr double D0ToPiPiPi0 = 1.49e-2;     // D0 -> pi+ pi- pi0
    static constexpr double D0ToKK = 4.07e-3;          // D0 -> K+ K-
};
struct ChannelAbundances {
    static constexpr double D0ToPiK = 0.2;       // D0 -> K- pi+
    static constexpr double D0ToPiKPi0 = 0.2;    // D0 -> K- pi+ pi0
    static constexpr double D0ToPiPi = 0.2;      // D0 -> pi+ pi-
    static constexpr double D0ToPiPiPi0 = 0.2;   // D0 -> pi+ pi- pi0
    static constexpr double D0ToKK = 0.2;        // D0 -> K+ K-
};
// ===========================================================================
// (3) Data storage.
// ===========================================================================
namespace DecayChannelLabel {
    enum {
        kSignal = 0,
        kD0ToPiKPi0,
        kD0ToPiPi,
        kD0ToPiPiPi0,
        kD0ToKK,
        kReflections,
        kAllCorrBack,
        kTotalData,
        kCombBack,
        kNChannelLabels
    };
}
static const char* ChannelName(int channel) {
    switch (channel) {
        case DecayChannelLabel::kSignal : return "Signal";
        case DecayChannelLabel::kD0ToPiKPi0 : return "D0ToPiKPi0";
        case DecayChannelLabel::kD0ToPiPi : return "D0ToPiPi";
        case DecayChannelLabel::kD0ToPiPiPi0 : return "D0ToPiPiPi0";
        case DecayChannelLabel::kD0ToKK : return "D0ToKK";
        case DecayChannelLabel::kReflections : return "Reflections";
        case DecayChannelLabel::kAllCorrBack : return "AllCorrBack";
        case DecayChannelLabel::kTotalData : return "TotalData";
        default: return "Unkown";
    }
}
static const char* ChannelLegend(int channel) {
    switch (channel) {
        case DecayChannelLabel::kSignal : return "Signal";
        case DecayChannelLabel::kD0ToPiKPi0 : return "D^{0}#rightarrow#pi^{+}K^{-}#pi^{0}";
        case DecayChannelLabel::kD0ToPiPi : return "D^{0}#rightarrow#pi^{+}#pi^{-}";
        case DecayChannelLabel::kD0ToPiPiPi0 : return "D^{0}#rightarrow#pi^{+}#pi^{-}#pi^{0}";
        case DecayChannelLabel::kD0ToKK : return "D^{0}#rightarrow K^{+}K^{-}";
        case DecayChannelLabel::kReflections : return "Reflections";
        case DecayChannelLabel::kAllCorrBack : return "Summed corr. back.";
        case DecayChannelLabel::kTotalData : return "Total DATA";
        default: return "Unkown";
    }
}
// One DeltaR slice = one invariant-mass histogram
// outer vector of structs indexed by HF pT bin
struct DeltaRSlice {
    // inner vector indexed by ΔR bin
    std::vector<TH1D*> h_invariant_mass_1d;

    // inner vector indexed by ΔR bin
    std::vector<TF1*> f_invariant_mass_1d;

    // List of working fits
    std::vector<bool> workingFits;

    // Optimal BDT evaluation cut for each HF pT interval
    std::vector<double> significance;       // S/sqrt(S+B) per pT,HF bin
    std::vector<double> signalYield;        // S per pT,HF bin
    std::vector<double> backgroundYield;    // B per pT,HF bin
};
// One channel = its 2D histograms + its 1D slices
struct ChannelHistograms {
    std::vector<TH2D*> h_invariant_mass_2d;
    std::vector<DeltaRSlice> deltarSlices;
};
struct HistogramsGroup {
    // Each channel's branching ratio
    BranchingRatios branchingRatios;

    // Relative fraction of each channel in the total D0 sample
    ChannelAbundances channelAbundances;

    // All channel-indexed histograms in one place
    std::array<ChannelHistograms, DecayChannelLabel::kNChannelLabels> channelHistograms;

    // 1D extracted DeltaR
    std::vector<TH1D*> h_delta_r;

    // Used for drawing shaded ares of the regions
    std::vector<TH1D*> sidebandRegionHistDrawing;    // sidebands shaded area in red
    std::vector<TH1D*> signalRegionHistDrawing;     // signal shaded area in blue

};
// ===========================================================================
// (4) Perform MC fits.
// ===========================================================================
struct ChannelFits {
    std::vector<DeltaRSlice> deltarSlices;
};
struct FitsGroup {
    static constexpr double m0 = 1.86484; // PDG value for D0 mass in GeV/c^2
    static constexpr double sigma0 = 0.012;

    // All channel-indexed fits in one place
    std::array<ChannelFits, DecayChannelLabel::kNChannelLabels> channelFits;
};

struct SignalExtractionData {
    // Histograms
    HistogramsGroup histogramsGroup;

    // Fits
    FitsGroup fitsGroup;
};

HistogramsGroup createHistograms(const BinningStruct& binning, const double& jetptMin, const double& jetptMax, TString typeOfData = "MC", TString bdtScanHistName = "") {
    //
    HistogramsGroup histogramsGroup;

    // Helper to format a bin edge as integer or 1-decimal depending on value
    auto formatEdge = [](double val) -> std::string {
        return (std::fmod(val, 1.0) == 0.0) ? Form("%.0f", val) : Form("%.1f", val);
    };

    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
        double massMin = binning.minMass[iHFPt];
        double massMax = binning.maxMass[iHFPt];
        int nMassBins = std::max(1, static_cast<int>(std::round(binning.massBinDensity * (massMax - massMin))));

        // Build title once -- works for any combination of integer/fractional edges
        TString title = Form("%s < p_{T,D^{0}} < %s GeV/c;#it{M}(K#pi) GeV/c^{2};#DeltaR", formatEdge(binning.ptHFBinEdges_detector[iHFPt]).c_str(), formatEdge(binning.ptHFBinEdges_detector[iHFPt+1]).c_str());

        // Helper to create all three histogram types with the same title and axes
        auto makeHisto = [&](const char* prefix) -> TH2D* {
            TH2D* histo = new TH2D(Form("%s_hfpt%zu_jetpt_%.0f_%.0f", prefix, iHFPt, jetptMin, jetptMax), title, nMassBins, massMin, massMax, binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data());
            histo->Sumw2();
            return histo;
        };

        // MC template histograms
        if ((typeOfData == "MC") || (typeOfData == "BOTH")) {
            for (size_t iChannel = 0; iChannel < DecayChannelLabel::kTotalData; iChannel++) { // don't create the total data histogram for the MC container
                
                histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d.emplace_back(makeHisto(Form("h_invariant_mass_2d_%s_%s", ChannelName(iChannel), bdtScanHistName.Data())));
                
                // Set histogram colors and marker style to be propagated to the 1D histograms
                histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d.back()->SetLineColor(TColor::GetColorDark(iChannel+2));
                histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d.back()->SetMarkerColor(TColor::GetColorDark(iChannel+2));

                // Reserve space for the 1D invariant mass histograms for each DeltaR slice
                histogramsGroup.channelHistograms[iChannel].deltarSlices.emplace_back().h_invariant_mass_1d.resize(binning.deltaRBinEdges_detector.size() - 1);
            }
        }
        // DATA histograms
        if ((typeOfData == "DATA") || (typeOfData == "BOTH")) {
            // 2D histograms
            histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d.emplace_back(makeHisto(Form("h_invariant_mass_2d_%s_%s", ChannelName(DecayChannelLabel::kTotalData), bdtScanHistName.Data())));
            
            // Set histogram colors and marker style to be propagated to the 1D histograms
            histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d.back()->SetLineColor(DecayChannelLabel::kTotalData+1);
            histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d.back()->SetLineColor(DecayChannelLabel::kTotalData+1);

            // Reserve space for the 1D invariant mass histograms for each DeltaR slice
            histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices.emplace_back().h_invariant_mass_1d.resize(binning.deltaRBinEdges_detector.size() - 1);
        }
        
    }
    std::cout << typeOfData << " histograms created." << std::endl;
    return histogramsGroup;
}

void fillInvMassHistograms(TFile* fInputFile, HistogramsGroup& histogramsGroup,
                      const double& jetptMin, const double& jetptMax, const BinningStruct& binning,
                      const TString& typeOfData = "MC", const std::vector<std::pair<double,double>>* customBdtCuts = nullptr) {
    std::cout << "Filling " << typeOfData << " histograms..." << std::endl;
    // Defining cuts
    const double jetRadius = 0.4;
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCDyCut = 0.8; // on detector level HF
    const double MCDDeltaRCut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level jet
    double hfptMin = binning.ptHFBinEdges_detector[0];
    double hfptMax = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1];
    const double hfPtMincut = hfptMin;
    const double hfPtMaxcut = hfptMax;

    // defining variables for accessing detector level data on TTree
    float MCDDeltaR, MCDjetPt, MCDjetEta, MCDjetPhi;
    float MCDhfPt, MCDhfEta, MCDhfPhi, MCDhfMass, MCDhfY;
    bool MCDhfprompt;
    int MCDhfMatchedFrom, MCDhfSelectedAs, MCDjetNConst;
    float MCDhfMlScore0, MCDhfMlScore1, MCDhfMlScore2; // ML score variables for accessing the TTree: [0] = background, [1] = prompt, [2] = non-prompt
    bool MCDrecoCollZCut, MCDrecoCollSel8;
    bool MCPmcCollZCut, MCPmcCollSel8;
    int MCPmcCollNumCollisions, MCPmcCollNumSelectedCollisions;
    // Accessing detector level data TTree
    TTree* tree;
    if (typeOfData == "MC") { // MC (matched)
        tree = (TTree*)fInputFile->Get("DF_merged/O2matchtable");
        if (!tree) {
            std::cout << "Error opening MC-matched tree.\n";
        }
        tree->SetBranchAddress("fHfPrompt",&MCDhfprompt);
        tree->SetBranchAddress("fHfMatchedFrom",&MCDhfMatchedFrom);
        tree->SetBranchAddress("fHfSelectedAs",&MCDhfSelectedAs);

        // Event selection branches
        tree->SetBranchAddress("fMcCollZCut",&MCPmcCollZCut);
        tree->SetBranchAddress("fMcCollSel8",&MCPmcCollSel8);
        tree->SetBranchAddress("fMcCollNumCollisions",&MCPmcCollNumCollisions);
        tree->SetBranchAddress("fMcCollNumSelectedCollisions",&MCPmcCollNumSelectedCollisions);
        tree->SetBranchAddress("fRecoCollZCut",&MCDrecoCollZCut);
        tree->SetBranchAddress("fRecoCollSel8",&MCDrecoCollSel8);
    } else if (typeOfData == "DATA") { // DATA
        tree = (TTree*)fInputFile->Get("DF_merged/O2jetdisttable");
        if (!tree) {
            std::cout << "Error opening DATA tree.\n";
        }
    }
    tree->SetBranchAddress("fJetHfDist",&MCDDeltaR);
    tree->SetBranchAddress("fJetPt",&MCDjetPt);
    tree->SetBranchAddress("fJetEta",&MCDjetEta);
    tree->SetBranchAddress("fJetPhi",&MCDjetPhi);
    tree->SetBranchAddress("fJetNConst",&MCDjetNConst); // int
    tree->SetBranchAddress("fHfPt",&MCDhfPt);
    tree->SetBranchAddress("fHfEta",&MCDhfEta);
    tree->SetBranchAddress("fHfPhi",&MCDhfPhi);
    tree->SetBranchAddress("fHfMass",&MCDhfMass);
    tree->SetBranchAddress("fHfY",&MCDhfY);
    tree->SetBranchAddress("fHfMlScore0",&MCDhfMlScore0); // background
    tree->SetBranchAddress("fHfMlScore1",&MCDhfMlScore1); // prompt
    tree->SetBranchAddress("fHfMlScore2",&MCDhfMlScore2); // non-prompt
    
    int nEntries = tree->GetEntries();
    for (int iEntry = 0; iEntry < nEntries; iEntry++) {
        tree->GetEntry(iEntry);
        
        // Calculating HF-jets selections
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb);
        bool recoAngularRange = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoJetPtRange = ((MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax));
        bool recoHfPtRange = ((MCDhfPt >= binning.ptHFBinEdges_detector[0]) && (MCDhfPt < binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]));
        bool recoDeltaRRange = ((MCDDeltaR >= binning.deltaRBinEdges_detector[0]) && (MCDDeltaR < MCDDeltaRCut));
        bool recoLevelRange = passBDTcut && recoAngularRange && recoJetPtRange && recoHfPtRange && recoDeltaRRange;

        if (typeOfData == "MC") { // MC (matched)
            // Calculating MC event selections
            bool recoCollisionSelection = MCDrecoCollZCut && MCDrecoCollSel8;
            bool mcCollisionSelection = (MCPmcCollNumSelectedCollisions > 0); // mccollisions must have at least one associated selected reconstructed collision
            bool eventSelection = mcCollisionSelection;

            // Only look for entries with existing reconstructed candidate (some MCP entries may not be reconstructed)
            bool MCDhfmatch = (MCDjetNConst != -2) ? true : false; // is this necessary?

            if (eventSelection && MCDhfmatch && recoLevelRange) {
                // Find the correct bin
                bool filled = false;
                // Loop through pT,HF bin edges to find the appropriate histogram and fill it
                for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1 && !filled; iHFPt++) {
                    if ((MCDhfPt >= binning.ptHFBinEdges_detector[iHFPt]) && (MCDhfPt < binning.ptHFBinEdges_detector[iHFPt + 1])) {
                        // Fill the correct channel histogram
                        if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToPiKPi0)) {
                            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiKPi0].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        } else if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToPiPi)) {
                            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiPi].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        } else if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToPiPiPi0)) {
                            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        } else if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToKK)) {
                            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToKK].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        
                        // True signal filled separately
                        if (isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs)) { // not reflection, correlated or combinatorial background decays
                            histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        // Reflections filled separately
                        if (isReflection(MCDhfMatchedFrom, MCDhfSelectedAs)) {
                            histogramsGroup.channelHistograms[DecayChannelLabel::kReflections].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        // Fill all channels histogram
                        if (MCDhfMatchedFrom != 0) {
                            // histogramsGroup.channelHistograms[DecayChannelLabel::kAllCorrBack].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        filled = true; // Exit the loop once the correct histogram is found
                    }
                    
                }// edge selected (iHFPt bin selected)
            }
        } else if (typeOfData == "DATA") { // DATA
            if (recoLevelRange) {
                // Find the correct bin
                bool filled = false;
                // Loop through pT,HF bin edges to find the appropriate histogram and fill it
                for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1 && !filled; iHFPt++) {
                    if ((MCDhfPt >= binning.ptHFBinEdges_detector[iHFPt]) && (MCDhfPt < binning.ptHFBinEdges_detector[iHFPt + 1])) {
                        // Fill the total data histogram
                        histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d[iHFPt]->Fill(MCDhfMass, MCDDeltaR);
                        // Exit the loop once the correct histogram
                        filled = true;
                    }
                }
            }
        }
    } // end of TTree entries loop
    
    // Scale each channel by the appropriate branching ratio and channel abundance
    if (typeOfData == "MC") {
        // For all pT,HF bins
        for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
            // All decay channels are scaled by (BR / BR(D0ToPiK)) * (Abundance(D0ToPiK) / Abundance(channel))
            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiKPi0].h_invariant_mass_2d[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToPiKPi0 / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToPiKPi0));
            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiPi].h_invariant_mass_2d[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToPiPi / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToPiPi));
            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].h_invariant_mass_2d[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToPiPiPi0 / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToPiPiPi0));
            histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToKK].h_invariant_mass_2d[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToKK / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToKK));
            
            // // Create a combined histogram of all correlated background channels for each pT,HF bin
            histogramsGroup.channelHistograms[DecayChannelLabel::kAllCorrBack].h_invariant_mass_2d[iHFPt]->Add(histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiKPi0].h_invariant_mass_2d[iHFPt]);
            histogramsGroup.channelHistograms[DecayChannelLabel::kAllCorrBack].h_invariant_mass_2d[iHFPt]->Add(histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiPi].h_invariant_mass_2d[iHFPt]);
            histogramsGroup.channelHistograms[DecayChannelLabel::kAllCorrBack].h_invariant_mass_2d[iHFPt]->Add(histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].h_invariant_mass_2d[iHFPt]);
            histogramsGroup.channelHistograms[DecayChannelLabel::kAllCorrBack].h_invariant_mass_2d[iHFPt]->Add(histogramsGroup.channelHistograms[DecayChannelLabel::kD0ToKK].h_invariant_mass_2d[iHFPt]);
        }
    }
    
    // Create the 1D invariant mass histograms by projecting the 2D histograms along the DeltaR axis
    // (Has to be done after filling the 2D histograms)
    // Helper function to project and clone the 2D histograms into 1D histograms for each DeltaR bin/slice
    auto projectSliceAndClone = [](TH2D* h2, const char* histogram_name, size_t iHFPt, int firstBinY = 1, int lastBinY = -1) -> TH1D* {
        if (!h2) {
            return nullptr;
        }
        TH1D* proj = h2->ProjectionX(Form("%s_HF_pt%d_deltarSlice_%d_projection", histogram_name, (int)iHFPt, firstBinY), firstBinY, lastBinY);
        if (!proj) {
            return nullptr;
        }
        TH1D* clone = (TH1D*) proj->Clone();
        delete proj;  // Delete the projection, keep the clone
        return clone;
    };
    if (typeOfData == "MC") {
        // For each HF pT interval
        for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
            for (size_t iDeltarSlice = 0; iDeltarSlice < histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[0].h_invariant_mass_1d.size(); iDeltarSlice++) {
                for (size_t iChannel = 0; iChannel < DecayChannelLabel::kTotalData; iChannel++) {
                    // Project 2D histograms onto the mass axis (X axis) for each decay channel
                    histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice] = 
                    projectSliceAndClone(histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d[iHFPt],
                                         Form("h_invariant_mass_1dprojection_%s", ChannelName(iChannel)),
                                         iHFPt, iDeltarSlice+1, iDeltarSlice+1);
                    // Fix title
                    TString hfRangeTitle = histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetTitle();
                    TString xyAxesTitle = Form(";#it{M}(K#pi) GeV/c^{2};Entries / %.3f GeV/c^{2}", histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetXaxis()->GetBinWidth(1));
                    histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->SetTitle(hfRangeTitle + xyAxesTitle);

                    // Also smooth all histograms but the signal
                    if (iChannel != DecayChannelLabel::kSignal) {
                        // reflections x1000 and corr. back. x100
                        histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Smooth(100 * (iChannel == DecayChannelLabel::kReflections ? 10 : 1));
                    }
                    
                }
            }
        }// end of projections loop
    } else if (typeOfData == "DATA") {
        // For each HF pT interval
        for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
            for (size_t iDeltarSlice = 0; iDeltarSlice < histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[0].h_invariant_mass_1d.size(); iDeltarSlice++) {
                // Project 2D histograms onto the mass axis (X axis) for total DATA
                histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice] = 
                projectSliceAndClone(histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d[iHFPt],
                                     Form("h_invariant_mass_1dprojection_%s", ChannelName(DecayChannelLabel::kTotalData)),
                                     iHFPt, iDeltarSlice+1, iDeltarSlice+1);
                // Fix title
                TString hfRangeTitle = histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetTitle();
                TString xyAxesTitle = Form(";#it{M}(K#pi) GeV/c^{2};Entries / %.3f GeV/c^{2}", histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetXaxis()->GetBinWidth(1));
                histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->SetTitle(hfRangeTitle + xyAxesTitle);
            }
        }
    }

    std::cout << typeOfData << " histograms filled." << std::endl;
}

FitsGroup performMCFits(const HistogramsGroup& histogramsGroup, const double& jetptMin, const double& jetptMax, const BinningStruct& binning, const FitModelType modelToUse, TString bdtScanHistName = "") {
    std::cout << "Performing fits..." << std::endl;
    FitsGroup fitsGroup;

    //
    // Fit a DSCB function to the signal (tail parameters will be reused on DATA)
    //
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
        const double lowMassLimit = binning.minMass[iHFPt];
        const double highMassLimit = binning.maxMass[iHFPt];

        // Allocate space for the deltarSlices vector
        fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices.emplace_back();
        fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices.emplace_back();
        int nDeltarSlices = histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[0].h_invariant_mass_1d.size();
        for (size_t iDeltarSlice = 0; iDeltarSlice < nDeltarSlices; iDeltarSlice++) {

            // Signal: double-sided Crystal Ball function
            if (modelToUse == FitModelType::DoubleCrystalBallOnly) {
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(new TF1(Form("f_signal_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), DSCBFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kYield, "Yield");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kM0, "m0");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kSigma, "sigma");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kAlphaL, "alphaL");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kNL, "nL");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kAlphaR, "alphaR");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kNR, "nR");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kNBins, "nBins");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kBinWidth, "binWidth");
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kFitLow, "fitLowBound");
                
                // Freeze ALL 26 slots (in ROOT, FixParameter(i, 0) really fixes)
                for (int iPar = 0; iPar < ParameterSlot::kNPar; iPar++) {
                    if (iPar == ParameterSlot::kNBins) {
                        fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(iPar, histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetXaxis()->GetNbins());
                    } else if (iPar == ParameterSlot::kBinWidth) {
                        fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(iPar, histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetBinWidth(1));
                    } else if (iPar == ParameterSlot::kFitLow) {
                        fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(iPar, lowMassLimit);
                    } else {
                        fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(iPar, 0.);
                    }
                }
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kYield);
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kM0);
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kSigma);
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kAlphaL);
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kNL);
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kAlphaR);
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kNR);
                
                double initialYield = histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral(); // excludes under/overflow
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kYield, initialYield); // Initial guess for the yield
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kM0, FitsGroup::m0); // Initial guess for the mean (PDG value)
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kSigma, FitsGroup::sigma0); // Initial guess for the width (PDG value)
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kAlphaL, 1.8); // Initial guess for the left tail parameter
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kNL, 3.0); // Initial guess for the left tail exponent
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kAlphaR, 1.5); // Initial guess for the right tail parameter
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kNR, 3.0); // Initial guess for the
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kYield, 0.0, 1e3 * initialYield); // Limit yield to be positive and not exceed 1000 times the initial guess
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kM0, FitsGroup::m0 - FitsGroup::sigma0, FitsGroup::m0 + FitsGroup::sigma0); // Limit m0 to be within ±sigma of the PDG value
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kSigma, 0.5 * FitsGroup::sigma0, 3 * FitsGroup::sigma0); // Limit sigma to be within a reasonable range
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kAlphaL, 0.5, 5.0); // Limit alphaL to be within a reasonable range
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kNL, 1.0, 10.0); // Limit nL must stay above 1
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kAlphaR, 0.5, 5.0); // Limit alphaR to be within a reasonable range
                fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kNR, 1.0, 10.0); // Limit nR must stay above 1
            } else {
                std::cout << "Warning: no such fit model found." << std::endl;
            }
            fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetLineColor(kBlue);
            fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetLineWidth(1);
            // Fit the signal histogram with the DSCB function
            histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Fit(fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back(), "RQNSL"); // RQNSL
            // Obs.: R = only in fit range, Q=no printout, N=no drawing,S=returns the full fit function, L=binned Poisson likelihood instead of Chi2

            // Reflections: double gaussian function
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(new TF1(Form("f_reflections_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), DoubleGaussianFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kYield, "SignalYield");
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kKRefl, "r_refl");
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kFracRefl12, "Yield1OverYield2");
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kM0Refl1, "m0_1");
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kSigmaRefl1, "sigma_1");
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kM0Refl2, "m0_2");
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParName(ParameterSlot::kSigmaRefl2, "sigma_2");

            // Freeze ALL 26 slots (in ROOT, FixParameter(i, 0) really fixes)
            for (int iPar = 0; iPar < ParameterSlot::kNPar; iPar++) {
                fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(iPar, 0.);
            }
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(ParameterSlot::kYield, fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->GetParameter(ParameterSlot::kYield));
            // fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(ParameterSlot::kNBins, histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->GetNbinsX());
            // fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(ParameterSlot::kBinWidth, histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->GetBinWidth(1));
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->FixParameter(ParameterSlot::kFitLow, lowMassLimit);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kKRefl);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kFracRefl12);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kM0Refl1);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kSigmaRefl1);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kM0Refl2);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->ReleaseParameter(ParameterSlot::kSigmaRefl2);

            const double r_refl = histogramsGroup.channelHistograms[DecayChannelLabel::kReflections].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral() / fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.back()->GetParameter(ParameterSlot::kYield);;
            // Set initial guesses
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kKRefl, r_refl); // r_refl = Ncounts_refl / Ncounts_signal
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kFracRefl12, 0.6); // ratio of Ncounts between 1st and 2nd Gaussians
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kM0Refl1, FitsGroup::m0);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kSigmaRefl1, 5 * FitsGroup::sigma0);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kM0Refl2, FitsGroup::m0);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParameter(ParameterSlot::kSigmaRefl2, 5 * FitsGroup::sigma0);
            // Set parameter limtis
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kKRefl, 0., 5 * r_refl); // Limit yield to be positive and not exceed 1000 times the initial guess
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kFracRefl12, 0., 1.); // f = Nrefl1 / Nrefl2 is between 0 and 1
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kM0Refl1, lowMassLimit + 0 * FitsGroup::sigma0, highMassLimit - 0 * FitsGroup::sigma0); // Limit m0 to be within ±sigma of the PDG value
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kSigmaRefl1, 4 * FitsGroup::sigma0, 20 * FitsGroup::sigma0); // Limit sigma to be within a reasonable range
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kM0Refl2, lowMassLimit + 0 * FitsGroup::sigma0, highMassLimit - 0 * FitsGroup::sigma0); // Limit m0 to be within ±sigma of the PDG value
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetParLimits(ParameterSlot::kSigmaRefl2, 4 * FitsGroup::sigma0, 20 * FitsGroup::sigma0); // Limit sigma to be within a reasonable range
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetLineColor(kRed);
            fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back()->SetLineWidth(1);
            // Fit the reflections histogram with the double gaussian function
            histogramsGroup.channelHistograms[DecayChannelLabel::kReflections].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Fit(fitsGroup.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.back(), "RQNSL"); // Binned Poisson likelihood is better for low statistics
            // Obs.: R = only in fit range, Q=no printout, N=no drawing,S=returns the full fit function, L=binned Poisson likelihood instead of Chi2
            
            // Create single Gaussian contributions for reflections
        } // end of slice
    } // end of HF bin

    std::cout << "Fits performed." << std::endl;
    return fitsGroup;
}

Double_t PowerLaw(double* x, double* par) {
    Double_t m = x[0];
    Double_t a = par[ParameterSlot::kBkg0];
    Double_t b = par[ParameterSlot::kBkg1];

    // Defining the custom function
    Double_t result = a * TMath::Power(m, b);
    return result;
}

TF1* MakeChannelTF1(const TString& name,TH1* hTemplate, int kRatioSlot, double lowMassLimit, double highMassLimit) {
    const double norm = hTemplate ? hTemplate->Integral() : 0.;
    
    // Lambda function for the actual function pointer (can use external parameters)
    auto channel = [hTemplate, norm, kRatioSlot](double* x, double* p) -> double {
        if (!hTemplate || (norm <= 0.)) {
            return 0.;
        }
        // Linear interpolation between bin centres. At a bin centre it returns exactlu the bin content.
        // The fit evaluates the TF1 at the bin centres, so the fit is identical to using GetBinContent,
        // but the drawn component is a smooth line instead of a staircase
        const double probability = hTemplate->Interpolate(x[0]) / norm;
        return p[ParameterSlot::kYield] * p[kRatioSlot] * probability;
    };
    return new TF1(name, channel, lowMassLimit, highMassLimit, ParameterSlot::kNPar);
}

FitsGroup performDATAFits(const HistogramsGroup& histogramsGroupMC, const FitsGroup& fitsGroupMC, const HistogramsGroup& histogramsGroupDATA,
                          const double& jetptMin, const double& jetptMax, const BinningStruct& binning,
                          const FitModelType modelToUse,
                          TString bdtScanHistName = "") {
    
    FitsGroup fitsGroupDATA;
    
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
        const double lowMassLimit = binning.minMass[iHFPt];
        const double highMassLimit = binning.maxMass[iHFPt];
        // Allocate space for the deltarSlices vector for all channels
        for (size_t iChannel = 0; iChannel < DecayChannelLabel::kNChannelLabels; iChannel++) {
            fitsGroupDATA.channelFits[iChannel].deltarSlices.emplace_back();
        }
        int nDeltarSlices = histogramsGroupMC.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[0].h_invariant_mass_1d.size();
        for (size_t iDeltarSlice = 0; iDeltarSlice < nDeltarSlices; iDeltarSlice++) {

            if (modelToUse == FitModelType::FullPowerLaw) {
                // Set address for easier access to the total DATA histogram
                TH1D* h_invariant_mass_1d_total_data = histogramsGroupDATA.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice];
                
                // --- Create the TF1 model for each correlated background channel by using its TH1 shape and N_channel/N_signal as a parameter
                TF1* f_signal_data = fitsGroupDATA.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(new TF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kSignal), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), DSCBFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
                TF1* f_combinatorial_background = fitsGroupDATA.channelFits[DecayChannelLabel::kCombBack].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(new TF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kCombBack), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), PowerLaw, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
                //TF1* f_signal_data = fitsGroupDATA.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(new TF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kReflections), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), DoubleGaussianFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
                TF1* f_reflections_data = fitsGroupDATA.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(MakeChannelTF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kReflections), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), histogramsGroupMC.channelHistograms[DecayChannelLabel::kReflections].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice], ParameterSlot::kKRefl, lowMassLimit, highMassLimit));
                TF1* f_D0ToPiKPi0_data = fitsGroupDATA.channelFits[DecayChannelLabel::kD0ToPiKPi0].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(MakeChannelTF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kD0ToPiKPi0), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiKPi0].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice], ParameterSlot::kKPiKPi0, lowMassLimit, highMassLimit));
                TF1* f_D0ToPiPi_data = fitsGroupDATA.channelFits[DecayChannelLabel::kD0ToPiPi].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(MakeChannelTF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kD0ToPiPi), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPi].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice], ParameterSlot::kKPiPi, lowMassLimit, highMassLimit));
                TF1* f_D0ToPiPiPi0_data = fitsGroupDATA.channelFits[DecayChannelLabel::kD0ToPiPiPi0].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(MakeChannelTF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kD0ToPiPiPi0), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice], ParameterSlot::kKPiPiPi0, lowMassLimit, highMassLimit));
                TF1* f_D0ToKK_data = fitsGroupDATA.channelFits[DecayChannelLabel::kD0ToKK].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(MakeChannelTF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kD0ToKK), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToKK].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice], ParameterSlot::kKKK, lowMassLimit, highMassLimit));
                
                // --- Create the total TF1 model including all contributions
                std::vector<TF1*> components = {f_signal_data, f_combinatorial_background, f_reflections_data, f_D0ToPiKPi0_data, f_D0ToPiPi_data, f_D0ToPiPiPi0_data, f_D0ToKK_data};
                auto TotalFitFunction = [components](double* x, double* p) -> double {
                    double sum = 0.;
                    // Evaluate each piece with the TOTAL's parameters
                    for (TF1* component : components) {
                        sum += component->EvalPar(x, p);
                    }
                    return sum;
                };
                
                TF1* f_total_data = fitsGroupDATA.channelFits[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].f_invariant_mass_1d.emplace_back(new TF1(Form("f_%s_DATA_hfpt%zu_jetpt_%.0f_%.0f_%zu_%s", ChannelName(DecayChannelLabel::kTotalData), iHFPt, jetptMin, jetptMax, iDeltarSlice, bdtScanHistName.Data()), TotalFitFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
                // Set parameters' names
                f_total_data->SetParName(ParameterSlot::kYield, "Yield");      // free parameter
                f_total_data->SetParName(ParameterSlot::kM0, "m0");            // free parameter
                f_total_data->SetParName(ParameterSlot::kSigma, "sigma");      // free parameter
                f_total_data->SetParName(ParameterSlot::kAlphaL, "alphaL");
                f_total_data->SetParName(ParameterSlot::kNL, "nL");
                f_total_data->SetParName(ParameterSlot::kAlphaR, "alphaR");
                f_total_data->SetParName(ParameterSlot::kNR, "nR");
                f_total_data->SetParName(ParameterSlot::kNBins, "nBins");
                f_total_data->SetParName(ParameterSlot::kBinWidth, "binWidth");
                f_total_data->SetParName(ParameterSlot::kFitLow, "fitLowBound");
                f_total_data->SetParName(ParameterSlot::kKRefl, "ratioRefl");
                f_total_data->SetParName(ParameterSlot::kKPiKPi0, "ratioPiKPi0");
                f_total_data->SetParName(ParameterSlot::kKPiPi, "ratioPiPi");
                f_total_data->SetParName(ParameterSlot::kKPiPiPi0, "ratioPiPiPi0");
                f_total_data->SetParName(ParameterSlot::kKKK, "ratioKK");
                f_total_data->SetParName(ParameterSlot::kBkg0, "back0");       // free parameter
                f_total_data->SetParName(ParameterSlot::kBkg1, "back1");       // free parameter
                f_total_data->SetParName(ParameterSlot::kBkg2, "back2");       // free parameter
                f_total_data->SetParName(ParameterSlot::kFracRefl12, "Nrefl1OverNrefl2"); // reflection fit: double gaussian; free parameter
                f_total_data->SetParName(ParameterSlot::kM0Refl1, "m0Refl1");
                f_total_data->SetParName(ParameterSlot::kSigmaRefl1, "sigmaRefl1");
                f_total_data->SetParName(ParameterSlot::kM0Refl2, "m0Refl2");
                f_total_data->SetParName(ParameterSlot::kSigmaRefl2, "sigmaRefl2");
                f_total_data->SetParName(ParameterSlot::kAlphaLRefl, "alphaLRefl"); // reflection fit: double sided crystal ball
                f_total_data->SetParName(ParameterSlot::kNLRefl, "nLRefl");
                f_total_data->SetParName(ParameterSlot::kAlphaRRefl, "alphaRRefl");
                f_total_data->SetParName(ParameterSlot::kNRRefl, "nRRefl");
                // Fix parameters
                double mcSignalIntegral = histogramsGroupMC.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral();
                double r_reflections = histogramsGroupMC.channelHistograms[DecayChannelLabel::kReflections].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral() / mcSignalIntegral;
                double r_D0ToPiKPi0 = histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiKPi0].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral() / mcSignalIntegral;
                double r_D0ToPiPi = histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPi].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral() / mcSignalIntegral;
                double r_D0ToPiPiPi0 = histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral() / mcSignalIntegral;
                double r_D0ToKK = histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToKK].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Integral() / mcSignalIntegral;
                // f_total_data->FixParameter(ParameterSlot::kYield, "Yield"); // free parameter
                // f_total_data->FixParameter(ParameterSlot::kM0, "m0"); // free parameter
                // f_total_data->FixParameter(ParameterSlot::kSigma, "sigma"); // free parameter
                f_total_data->FixParameter(ParameterSlot::kAlphaL, fitsGroupMC.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kAlphaL));
                f_total_data->FixParameter(ParameterSlot::kNL, fitsGroupMC.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kNL));
                f_total_data->FixParameter(ParameterSlot::kAlphaR, fitsGroupMC.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kAlphaR));
                f_total_data->FixParameter(ParameterSlot::kNR, fitsGroupMC.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kNR));
                f_total_data->FixParameter(ParameterSlot::kNBins, h_invariant_mass_1d_total_data->GetNbinsX());
                f_total_data->FixParameter(ParameterSlot::kBinWidth, h_invariant_mass_1d_total_data->GetBinWidth(1));
                f_total_data->FixParameter(ParameterSlot::kFitLow, lowMassLimit);
                f_total_data->FixParameter(ParameterSlot::kKRefl, r_reflections);
                f_total_data->FixParameter(ParameterSlot::kKPiKPi0, r_D0ToPiKPi0);
                f_total_data->FixParameter(ParameterSlot::kKPiPi, r_D0ToPiPi);
                f_total_data->FixParameter(ParameterSlot::kKPiPiPi0, r_D0ToPiPiPi0);
                f_total_data->FixParameter(ParameterSlot::kKKK, r_D0ToKK);
                // f_total_data->FixParameter(ParameterSlot::kBkg0, "back0"); // free parameter
                // f_total_data->FixParameter(ParameterSlot::kBkg1, "back1"); // free parameter
                f_total_data->FixParameter(ParameterSlot::kBkg2, 0.); // free parameter if power law function was chosen
                f_total_data->FixParameter(ParameterSlot::kFracRefl12, fitsGroupMC.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kFracRefl12)); // reflection fit: double gaussian;
                f_total_data->FixParameter(ParameterSlot::kM0Refl1, fitsGroupMC.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kM0Refl1));
                f_total_data->FixParameter(ParameterSlot::kSigmaRefl1, fitsGroupMC.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kSigmaRefl1));
                f_total_data->FixParameter(ParameterSlot::kM0Refl2, fitsGroupMC.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kM0Refl2));
                f_total_data->FixParameter(ParameterSlot::kSigmaRefl2, fitsGroupMC.channelFits[DecayChannelLabel::kReflections].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetParameter(ParameterSlot::kSigmaRefl2));
                f_total_data->FixParameter(ParameterSlot::kAlphaLRefl, 0.); // reflection fit: double sided crystal ball
                f_total_data->FixParameter(ParameterSlot::kNLRefl, 0.);
                f_total_data->FixParameter(ParameterSlot::kAlphaRRefl, 0.);
                f_total_data->FixParameter(ParameterSlot::kNRRefl, 0.);
                // Set parameter limits
                f_total_data->SetParLimits(ParameterSlot::kYield, 0., 1.5 * h_invariant_mass_1d_total_data->Integral());
                f_total_data->SetParLimits(ParameterSlot::kM0, FitsGroup::m0 - FitsGroup::sigma0, FitsGroup::m0 + FitsGroup::sigma0);
                f_total_data->SetParLimits(ParameterSlot::kSigma, 0.1 * FitsGroup::sigma0, 3 * FitsGroup::sigma0);
                f_total_data->SetParLimits(ParameterSlot::kBkg0, 0.,TMath::Infinity()); // Power law background: [0] * x ^[1]
                f_total_data->SetParLimits(ParameterSlot::kBkg1, -TMath::Infinity(), 0.);
                // Set parameter initial values
                f_total_data->SetParameter(ParameterSlot::kYield, 0.2 * h_invariant_mass_1d_total_data->Integral());
                f_total_data->SetParameter(ParameterSlot::kM0, FitsGroup::m0);
                f_total_data->SetParameter(ParameterSlot::kSigma, FitsGroup::sigma0);
                f_total_data->SetParameter(ParameterSlot::kBkg0, 0.5 * h_invariant_mass_1d_total_data->Integral());
                f_total_data->SetParameter(ParameterSlot::kBkg1, -10.);
                // Perform actual fit
                h_invariant_mass_1d_total_data->Fit(f_total_data, "RQNSL");
                f_total_data->SetLineWidth(1);
                f_total_data->SetLineColor(h_invariant_mass_1d_total_data->GetLineColor()); // inherit color from the histogram
                
                // Correct channel parameters by the one obtained through the TOTAL
                f_reflections_data->FixParameter(ParameterSlot::kYield, f_total_data->GetParameter(ParameterSlot::kYield));
                f_reflections_data->FixParameter(ParameterSlot::kKRefl, f_total_data->GetParameter(ParameterSlot::kKRefl));
                f_reflections_data->FixParameter(ParameterSlot::kBinWidth, f_total_data->GetParameter(ParameterSlot::kBinWidth));
                f_reflections_data->FixParameter(ParameterSlot::kNBins, f_total_data->GetParameter(ParameterSlot::kNBins));
                f_reflections_data->FixParameter(ParameterSlot::kFitLow, f_total_data->GetParameter(ParameterSlot::kFitLow));
                f_reflections_data->FixParameter(ParameterSlot::kFracRefl12, f_total_data->GetParameter(ParameterSlot::kFracRefl12));
                f_reflections_data->FixParameter(ParameterSlot::kM0Refl1, f_total_data->GetParameter(ParameterSlot::kM0Refl1));
                f_reflections_data->FixParameter(ParameterSlot::kSigmaRefl1, f_total_data->GetParameter(ParameterSlot::kSigmaRefl1));
                f_reflections_data->FixParameter(ParameterSlot::kM0Refl2, f_total_data->GetParameter(ParameterSlot::kM0Refl2));
                f_reflections_data->FixParameter(ParameterSlot::kSigmaRefl2, f_total_data->GetParameter(ParameterSlot::kSigmaRefl2));
                f_reflections_data->SetLineWidth(1);
                f_reflections_data->SetLineColor(histogramsGroupMC.channelHistograms[DecayChannelLabel::kReflections].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetLineColor()); // inherit its color from the MC histogram
                f_combinatorial_background->FixParameter(ParameterSlot::kBkg0, f_total_data->GetParameter(ParameterSlot::kBkg0));
                f_combinatorial_background->FixParameter(ParameterSlot::kBkg1, f_total_data->GetParameter(ParameterSlot::kBkg1));
                f_combinatorial_background->SetLineWidth(1);
                f_combinatorial_background->SetLineColor(TColor::GetColorDark(DecayChannelLabel::kCombBack+2));
                f_signal_data->FixParameter(ParameterSlot::kYield, f_total_data->GetParameter(ParameterSlot::kYield));
                f_signal_data->FixParameter(ParameterSlot::kM0, f_total_data->GetParameter(ParameterSlot::kM0));
                f_signal_data->FixParameter(ParameterSlot::kSigma, f_total_data->GetParameter(ParameterSlot::kSigma));
                f_signal_data->FixParameter(ParameterSlot::kAlphaL, f_total_data->GetParameter(ParameterSlot::kAlphaL));
                f_signal_data->FixParameter(ParameterSlot::kNL, f_total_data->GetParameter(ParameterSlot::kNL));
                f_signal_data->FixParameter(ParameterSlot::kAlphaR, f_total_data->GetParameter(ParameterSlot::kAlphaR));
                f_signal_data->FixParameter(ParameterSlot::kNR, f_total_data->GetParameter(ParameterSlot::kNR));
                f_signal_data->FixParameter(ParameterSlot::kNBins, f_total_data->GetParameter(ParameterSlot::kNBins));
                f_signal_data->FixParameter(ParameterSlot::kBinWidth, f_total_data->GetParameter(ParameterSlot::kBinWidth));
                f_signal_data->FixParameter(ParameterSlot::kFitLow, f_total_data->GetParameter(ParameterSlot::kFitLow));
                f_signal_data->SetLineWidth(1);
                f_signal_data->SetLineColor(histogramsGroupMC.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetLineColor()); // inherit its color from the MC histogram
                f_D0ToPiKPi0_data->SetParameter(ParameterSlot::kYield, f_total_data->GetParameter(ParameterSlot::kYield));
                f_D0ToPiKPi0_data->FixParameter(ParameterSlot::kKPiKPi0, f_total_data->GetParameter(ParameterSlot::kKPiKPi0));
                f_D0ToPiKPi0_data->SetLineWidth(1);
                f_D0ToPiKPi0_data->SetLineColor(histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetLineColor()); // inherit its color from the MC histogram
                f_D0ToPiPi_data->SetParameter(ParameterSlot::kYield, f_total_data->GetParameter(ParameterSlot::kYield));
                f_D0ToPiPi_data->FixParameter(ParameterSlot::kKPiPi, f_total_data->GetParameter(ParameterSlot::kKPiPi));
                f_D0ToPiPi_data->SetLineWidth(1);
                f_D0ToPiPi_data->SetLineColor(histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPi].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetLineColor()); // inherit its color from the MC histogram
                f_D0ToPiPiPi0_data->SetParameter(ParameterSlot::kYield, f_total_data->GetParameter(ParameterSlot::kYield));
                f_D0ToPiPiPi0_data->FixParameter(ParameterSlot::kKPiPiPi0, f_total_data->GetParameter(ParameterSlot::kKPiPiPi0));
                f_D0ToPiPiPi0_data->SetLineWidth(1);
                f_D0ToPiPiPi0_data->SetLineColor(histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToPiPiPi0].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetLineColor()); // inherit its color from the MC histogram
                f_D0ToKK_data->SetParameter(ParameterSlot::kYield, f_total_data->GetParameter(ParameterSlot::kYield));
                f_D0ToKK_data->FixParameter(ParameterSlot::kKKK, f_total_data->GetParameter(ParameterSlot::kKKK));
                f_D0ToKK_data->SetLineWidth(1);
                f_D0ToKK_data->SetLineColor(histogramsGroupMC.channelHistograms[DecayChannelLabel::kD0ToKK].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->GetLineColor()); // inherit its color from the MC histogram
            }
        } // end of DeltaR slices
    } // end of HF pT bins
    
    std::cout << "Fits performed." << std::endl;
    return fitsGroupDATA;
}

void ExtractSignal(HistogramsGroup& histogramsGroupDATA, const FitsGroup& fitsGroupDATA, const double& jetptMin, const double& jetptMax, const BinningStruct& binning, const FitModelType modelToUse) {
    std::cout << "Extracting signal..." << std::endl;
    // Loop over all HF pT intervals
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
        const double lowMassLimit = binning.minMass[iHFPt];
        const double highMassLimit = binning.maxMass[iHFPt];
        histogramsGroupDATA.h_delta_r.emplace_back((TH1D*) histogramsGroupDATA.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d[iHFPt]->ProjectionY()->Clone(Form("h_delta_r_ptHF_%zu_pTjet_%.0f_%.0f", iHFPt, jetptMin, jetptMax)));
        histogramsGroupDATA.h_delta_r.back()->Reset();
        histogramsGroupDATA.h_delta_r.back()->Sumw2();
        // Loop over each DeltaR slice of the total invariant mass range
        int nDeltarSlices = histogramsGroupDATA.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[0].h_invariant_mass_1d.size();
        for (size_t iDeltarSlice = 0; iDeltarSlice < nDeltarSlices; iDeltarSlice++) {

            if (modelToUse == FitModelType::FullPowerLaw) {
                // Fetch histograms and signal fit to DATA
                TH1D* h_invariant_mass_1d_total_data = histogramsGroupDATA.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice];
                TF1* f_total_data = fitsGroupDATA.channelFits[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice];
                TF1* f_signal_data = fitsGroupDATA.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice];

                // Calculate counts integral
                double binWidth = h_invariant_mass_1d_total_data->GetBinWidth(1);// of invariant mass range
                // double counts = f_signal_data->Integral(lowMassLimit, highMassLimit) / binWidth;
                double counts = f_total_data->GetParameter(ParameterSlot::kYield);
                // Set bin content of DeltaR distribution
                int binIndex = iDeltarSlice + 1;
                // Set bin error of DeltaR distribution
                // double error = sqrt(counts); // assume Poisson distribution
                double error = f_total_data->GetParError(ParameterSlot::kYield);
                if (!std::isfinite(counts)) {   // fit did not work in this slice
                    counts = 0.;
                    error = 0.;
                }
                if ((int (counts) == 0)) {
                    counts = 0.;
                    error = 0.;
                } else if (counts < 0) {
                    counts = 0.;
                    error = 0.;
                }
                histogramsGroupDATA.h_delta_r.back()->SetBinContent(binIndex, counts);
                histogramsGroupDATA.h_delta_r.back()->SetBinError(binIndex, error);
            }
        }
    }
    std::cout << "Signal extracted." << std::endl;
}

void PlotHistograms(std::pair<SignalExtractionData*, SignalExtractionData*> jetPtIteration, const BinningStruct& binning, const double jetptMin, const double jetptMax) {
    std::cout << "Plotting histograms..." << std::endl;

    SignalExtractionData* mcIteration = jetPtIteration.first;
    SignalExtractionData* dataIteration = jetPtIteration.second;
    // Defining canvases dimensions before plotting
    int nHistos = mcIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].h_invariant_mass_2d.size();
    int nDeltarSlices = mcIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kSignal].deltarSlices[0].h_invariant_mass_1d.size();
    // Start with a square layout (or close to it)
    int nCols = static_cast<int>(std::ceil(std::sqrt(nHistos)));
    int nRows = static_cast<int>(std::ceil(nHistos / static_cast<double>(nCols)));
    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.04);

    TCanvas* cMc2DDensity = new TCanvas(Form("cMc2DDensity_%.0f_to_%.0fGeV", jetptMin, jetptMax),"MC 2D density histograms");
    cMc2DDensity->Divide(nCols,nRows);
    TCanvas* cData2DDensity = new TCanvas(Form("cData2DDensity_%.0f_to_%.0fGeV", jetptMin, jetptMax),"DATA 2D density histograms");
    cData2DDensity->Divide(nCols,nRows);
    TCanvas* cExtractedSignal = new TCanvas(Form("cExtractedSignal_%.0f_to_%.0fGeV", jetptMin, jetptMax),"MC 2D density histograms");
    cExtractedSignal->Divide(nCols,nRows);
    for (size_t iHFPt = 0; iHFPt < nHistos; iHFPt++) {
        // MC 2D density histograms for each HF pT interval
        cMc2DDensity->cd(iHFPt + 1);
        TLegend* legMc2DDensity = new TLegend(0.6, 0.6, 0.9, 0.9);
        for (size_t iChannel = 0; iChannel < DecayChannelLabel::kAllCorrBack; iChannel++) { // do not plot kTotalData
            mcIteration->histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d[iHFPt]->SetStats(0);
            mcIteration->histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d[iHFPt]->Draw((iChannel == 0) ? "scat" : "scat same");

            // Add legend entry
            legMc2DDensity->AddEntry(mcIteration->histogramsGroup.channelHistograms[iChannel].h_invariant_mass_2d[iHFPt], ChannelLegend(iChannel), "f");
        }
        legMc2DDensity->Draw();
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));

        // DATA 2D density histograms for each HF pT interval
        cData2DDensity->cd(iHFPt + 1);
        dataIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].h_invariant_mass_2d[iHFPt]->Draw("colz");
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));

        // Extracted DeltaR distributions
        cExtractedSignal->cd(iHFPt+1);
        dataIteration->histogramsGroup.h_delta_r[iHFPt]->Draw();
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
    }
    
    // A canvas for each DeltaR slice, following the same layout of pT,HF of the final distributions
    std::vector<TCanvas*> cMcDeltarSlices(nDeltarSlices, nullptr);
    std::vector<TCanvas*> cDataDeltarSlices(nDeltarSlices, nullptr);
    for (size_t iDeltarSlice = 0; iDeltarSlice < nDeltarSlices; iDeltarSlice++) {
        cMcDeltarSlices[iDeltarSlice] = new TCanvas(Form("cMcDeltarSlices_%zu_jetpt_%.0f_%.0f", iDeltarSlice, jetptMin, jetptMax), Form("MC DeltaR slice %zu, %.0f<pT,jet<%.0f", iDeltarSlice, jetptMin, jetptMax));
        cMcDeltarSlices[iDeltarSlice]->Divide(nCols,nRows);
        cDataDeltarSlices[iDeltarSlice] = new TCanvas(Form("cDataDeltarSlices_%zu_jetpt_%.0f_%.0f", iDeltarSlice, jetptMin, jetptMax), Form("DATA DeltaR slice %zu, %.0f<pT,jet<%.0f", iDeltarSlice, jetptMin, jetptMax));
        cDataDeltarSlices[iDeltarSlice]->Divide(nCols,nRows);
        for (size_t iHFPt = 0; iHFPt < nHistos; iHFPt++) {
            cMcDeltarSlices[iDeltarSlice]->cd(iHFPt+1);
            for (size_t iChannel = 0; iChannel < DecayChannelLabel::kTotalData; iChannel++) { // do not plot kTotalData
                mcIteration->histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->SetStats(0);
                mcIteration->histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->SetMinimum(0);
                mcIteration->histogramsGroup.channelHistograms[iChannel].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Draw((iChannel != 0) ? "same" : "");
            }
            mcIteration->fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->Draw("same");
            // Display additional information
            latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
            latex->DrawLatex(0.15, 0.75, Form("%.2f < #DeltaR < %.2f GeV/c",binning.deltaRBinEdges_detector[iDeltarSlice],binning.deltaRBinEdges_detector[iDeltarSlice+1]));
            double chi2 = mcIteration->fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetChisquare();
            double ndf = mcIteration->fitsGroup.channelFits[DecayChannelLabel::kSignal].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetNDF();
            latex->DrawLatex(0.15, 0.65, Form("#Chi^{2}/NDF=%.2f/%.0f", chi2, ndf));

            cDataDeltarSlices[iDeltarSlice]->cd(iHFPt+1);
            dataIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->SetStats(0);
            dataIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->SetMinimum(0);
            dataIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].h_invariant_mass_1d[iDeltarSlice]->Draw();
            for (size_t iChannel = 0; iChannel < DecayChannelLabel::kNChannelLabels; iChannel++) {
                if (iChannel != DecayChannelLabel::kAllCorrBack) {
                    dataIteration->fitsGroup.channelFits[iChannel].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->Draw("same");
                }
            }
            
            // Display additional information
            latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
            latex->DrawLatex(0.15, 0.75, Form("%.2f < #DeltaR < %.2f GeV/c",binning.deltaRBinEdges_detector[iDeltarSlice],binning.deltaRBinEdges_detector[iDeltarSlice+1]));
            chi2 = dataIteration->fitsGroup.channelFits[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetChisquare();
            ndf = dataIteration->fitsGroup.channelFits[DecayChannelLabel::kTotalData].deltarSlices[iHFPt].f_invariant_mass_1d[iDeltarSlice]->GetNDF();
            latex->DrawLatex(0.15, 0.65, Form("#Chi^{2}/NDF=%.2f/%.0f", chi2, ndf));
        }
    }
    
    

    //
    // Storing images on PDF files
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../../Images/1-SignalTreatment/SignalExtraction/" + sEmmaBins + "/" + binning.dataPeriod + "/";
    TString jetPtRange = Form("%.0f_to_%.0fGeV", jetptMin, jetptMax);
    //
    // Storing in a single pdf file
    //
    cMc2DDensity->Print(Form(imagePath + "signal_extraction_module_" + sEmmaBins + "_%s.pdf(",jetPtRange.Data()));
    for (size_t iDeltarSlice = 0; iDeltarSlice < nDeltarSlices; iDeltarSlice++) {
        cMcDeltarSlices[iDeltarSlice]->Print(Form(imagePath + "signal_extraction_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    }
    cData2DDensity->Print(Form(imagePath + "signal_extraction_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    for (size_t iDeltarSlice = 0; iDeltarSlice < nDeltarSlices; iDeltarSlice++) {
        cDataDeltarSlices[iDeltarSlice]->Print(Form(imagePath + "signal_extraction_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    }
    cExtractedSignal->Print(Form(imagePath + "signal_extraction_module_" + sEmmaBins + "_%s.pdf)",jetPtRange.Data()));

    std::cout << "Histograms plotted." << std::endl;
}

TH3D* create3Distribution(std::vector<std::pair<SignalExtractionData*, SignalExtractionData*>>& jetPtContainer, const double jetptMin, const double jetptMax, const BinningStruct& binning) {

    // Create the TH3 object
    TH3D* h_extracted_signal_3d = new TH3D(Form("h_extracted_signal_3d_jetpt_%.0f_%.0f", jetptMin, jetptMax),Form("Extracted signal;#DeltaR;p_{T,jet} GeV/c;p_{T,HF} GeV/c"),
                                           binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),
                                           binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                           binning.ptHFBinEdges_detector.size() - 1, binning.ptHFBinEdges_detector.data());

    // Loop through jet pT
    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1;iJetPt++) {
        std::pair<SignalExtractionData*, SignalExtractionData*> jetPtIteration = jetPtContainer[iJetPt];

        // Get DATA container
        SignalExtractionData* dataIteration = jetPtIteration.second;

        // Loop through HF pT
        for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
            int nDeltarSlices = dataIteration->histogramsGroup.channelHistograms[DecayChannelLabel::kTotalData].deltarSlices[0].h_invariant_mass_1d.size();
            int nDeltarBins = jetPtContainer[iJetPt].second->histogramsGroup.h_delta_r[iHFPt]->GetNbinsX();
            // Loop through DeltaR slices
            for (size_t iDeltarBin = 1; iDeltarBin <= nDeltarBins; iDeltarBin++) {
                // Fetch the current bin information
                double content = jetPtContainer[iJetPt].second->histogramsGroup.h_delta_r[iHFPt]->GetBinContent(iDeltarBin);
                double error = jetPtContainer[iJetPt].second->histogramsGroup.h_delta_r[iHFPt]->GetBinError(iDeltarBin);

                // Store the current bin information to the TH3
                int iJetPtBin = h_extracted_signal_3d->GetYaxis()->FindBin((binning.ptjetBinEdges_detector[iJetPt] + binning.ptjetBinEdges_detector[iJetPt+1]) / 2);
                int iHFPtBin = h_extracted_signal_3d->GetZaxis()->FindBin((binning.ptHFBinEdges_detector[iHFPt] + binning.ptHFBinEdges_detector[iHFPt+1]) / 2);
                h_extracted_signal_3d->SetBinContent(iDeltarBin, iJetPtBin, iHFPtBin, content);
                h_extracted_signal_3d->SetBinError(iDeltarBin, iJetPtBin, iHFPtBin, error);
            }
        }
    }
    
    return h_extracted_signal_3d;
}

void SaveData(TH3D* h_extracted_signal_3d, std::vector<std::pair<SignalExtractionData*, SignalExtractionData*>>& jetPtContainer, const double jetptMin, const double jetptMax, const BinningStruct& binning) {

    // Open output file
    TFile* fOutput = new TFile(Form("Outputs/signal_extracted_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"recreate");
    if (!fOutput || fOutput->IsZombie()) {
        std::cerr << "Error: Unable to open the output ROOT file." << std::endl;
    }

    // Store the TH1 signal extracted real signal distributions of DeltaR
    TDirectory* dirHistograms = fOutput->mkdir("SignalExtracted");
    dirHistograms->mkdir("PerHFBin");
    dirHistograms->mkdir("3_d");

    SignalExtractionData* dataIteration = jetPtContainer.back().second;

    dirHistograms->cd("PerHFBin");
    for (size_t iHFPt = 0; iHFPt < dataIteration->histogramsGroup.h_delta_r.size(); iHFPt++) {
        dataIteration->histogramsGroup.h_delta_r[iHFPt]->Write();
    }
    
    // Store data
    dirHistograms->cd("3_d");
    h_extracted_signal_3d->Write();

    // Store binning information in the output file for later use
    storeBinningInFile(fOutput, binning);

    // Close the file after storing the relevant data
    fOutput->Close();
}