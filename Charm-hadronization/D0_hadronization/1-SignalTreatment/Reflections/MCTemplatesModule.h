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
struct MCTemplateHistograms {
    // Each channel's branching ratio
    BranchingRatios branchingRatios;

    // Relative fraction of each channel in the total D0 sample
    ChannelAbundances channelAbundances;

    // 2D histograms
    std::vector<TH2D*> h_invariant_mass_2d_signal; // D0ToPiK
    std::vector<TH2D*> h_invariant_mass_2d_reflections;
    std::vector<TH2D*> h_invariant_mass_2d_D0ToPiKPi0;
    std::vector<TH2D*> h_invariant_mass_2d_D0ToPiPi;
    std::vector<TH2D*> h_invariant_mass_2d_D0ToPiPiPi0;
    std::vector<TH2D*> h_invariant_mass_2d_D0ToKK;
    std::vector<TH2D*> h_invariant_mass_2d_AllChannels;
    std::vector<TH2D*> h_invariant_mass_2d_AllCorrBack;
    std::vector<TH2D*> h_invariant_mass_2d_total_data;
    
    // 1D version
    std::vector<TH1D*> h_invariant_mass_1d_signal;
    std::vector<TH1D*> h_invariant_mass_1d_reflections;
    std::vector<TH1D*> h_invariant_mass_1d_D0ToPiKPi0;
    std::vector<TH1D*> h_invariant_mass_1d_D0ToPiPi;
    std::vector<TH1D*> h_invariant_mass_1d_D0ToPiPiPi0;
    std::vector<TH1D*> h_invariant_mass_1d_D0ToKK;
    std::vector<TH1D*> h_invariant_mass_1d_AllChannels;
    std::vector<TH1D*> h_invariant_mass_1d_AllCorrBack;
    std::vector<TH1D*> h_invariant_mass_1d_total_data;

    // 1D extracted DeltaR
    std::vector<TH1D*> h_delta_r;

    // Used for drawing shaded ares of the regions
    std::vector<TH1D*> sidebandRegionHistDrawing;    // sidebands shaded area in red
    std::vector<TH1D*> signalRegionHistDrawing;     // signal shaded area in blue

};
// ===========================================================================
// (4) Perform MC fits.
// ===========================================================================
struct FitsGroup {
    static constexpr double m0 = 1.86484; // PDG value for D0 mass in GeV/c^2
    static constexpr double sigma0 = 0.012;
    std::vector<TF1*> f_signal; // D0ToPiK
    std::vector<TF1*> f_reflections;
    std::vector<TF1*> f_D0ToPiKPi0;
    std::vector<TF1*> f_D0ToPiPi;
    std::vector<TF1*> f_D0ToPiPiPi0;
    std::vector<TF1*> f_D0ToKK;
    std::vector<TF1*> f_combinatorial_background;
    std::vector<TF1*> f_total_data;

    // Each single Gaussian contribution fits for reflections
    std::vector<std::pair<TF1*, TF1*>> f_reflections_single_contrib;

    // List of working fits
    std::vector<bool> workingFits;

    // Optimal BDT evaluation cut for each HF pT interval
    std::vector<double> significance;       // S/sqrt(S+B) per pT,HF bin
    std::vector<double> signalYield;        // S per pT,HF bin
    std::vector<double> backgroundYield;    // B per pT,HF bin
};

struct MCTemplatesData {
    // Histograms
    MCTemplateHistograms histograms;

    // Fits
    FitsGroup fits;
};

MCTemplateHistograms createHistograms(const BinningStruct& binning, const double& jetptMin, const double& jetptMax, TString typeOfData = "MC", TString bdtScanHistName = "") {
    //
    MCTemplateHistograms histogramsGroup;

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
            histogramsGroup.h_invariant_mass_2d_signal.emplace_back(makeHisto(Form("h_invariant_mass_2d_signal_%s", bdtScanHistName.Data()))); // D0ToPiK
            histogramsGroup.h_invariant_mass_2d_reflections.emplace_back(makeHisto(Form("h_invariant_mass_2d_reflections_%s", bdtScanHistName.Data())));
            histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0.emplace_back(makeHisto(Form("h_invariant_mass_2d_D0ToPiKPi0_%s", bdtScanHistName.Data())));
            histogramsGroup.h_invariant_mass_2d_D0ToPiPi.emplace_back(makeHisto(Form("h_invariant_mass_2d_D0ToPiPi_%s", bdtScanHistName.Data())));
            histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0.emplace_back(makeHisto(Form("h_invariant_mass_2d_D0ToPiPiPi0_%s", bdtScanHistName.Data())));
            histogramsGroup.h_invariant_mass_2d_D0ToKK.emplace_back(makeHisto(Form("h_invariant_mass_2d_D0ToKK_%s", bdtScanHistName.Data())));
            histogramsGroup.h_invariant_mass_2d_AllChannels.emplace_back(makeHisto(Form("h_invariant_mass_2d_AllChannels_%s", bdtScanHistName.Data())));
            histogramsGroup.h_invariant_mass_2d_AllCorrBack.emplace_back(makeHisto(Form("h_invariant_mass_2d_AllCorrBack_%s", bdtScanHistName.Data())));

            // Set histogram colors and marker style to be propagated to the 1D histograms
            histogramsGroup.h_invariant_mass_2d_signal.back()->SetLineColor(kBlue);
            histogramsGroup.h_invariant_mass_2d_signal.back()->SetMarkerColor(kBlue);
            // histogramsGroup.h_invariant_mass_2d_signal.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_reflections.back()->SetLineColor(kRed);
            histogramsGroup.h_invariant_mass_2d_reflections.back()->SetMarkerColor(kRed);
            // histogramsGroup.h_invariant_mass_2d_reflections.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0.back()->SetLineColor(kGreen+2);
            histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0.back()->SetMarkerColor(kGreen+2);
            // histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_D0ToPiPi.back()->SetLineColor(kOrange);
            histogramsGroup.h_invariant_mass_2d_D0ToPiPi.back()->SetMarkerColor(kOrange);
            // histogramsGroup.h_invariant_mass_2d_D0ToPiPi.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0.back()->SetLineColor(kViolet);
            histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0.back()->SetMarkerColor(kViolet);
            // histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_D0ToKK.back()->SetLineColor(kCyan+1);
            histogramsGroup.h_invariant_mass_2d_D0ToKK.back()->SetMarkerColor(kCyan+1);
            // histogramsGroup.h_invariant_mass_2d_D0ToKK.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_AllChannels.back()->SetLineColor(kBlack);
            histogramsGroup.h_invariant_mass_2d_AllChannels.back()->SetMarkerColor(kBlack);
            // histogramsGroup.h_invariant_mass_2d_AllChannels.back()->SetMarkerStyle(kOpenCircle);
            histogramsGroup.h_invariant_mass_2d_AllCorrBack.back()->SetLineColor(kBlack);
            histogramsGroup.h_invariant_mass_2d_AllCorrBack.back()->SetMarkerColor(kBlack);
            // histogramsGroup.h_invariant_mass_2d_AllCorrBack.back()->SetMarkerStyle(kOpenCircle);

            // Reserve space for 1D histogram projections
            // 1D mass histogram for each DeltaR bin/slice
            histogramsGroup.h_invariant_mass_1d_signal.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_reflections.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_D0ToPiKPi0.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_D0ToPiPi.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_D0ToPiPiPi0.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_D0ToKK.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_AllChannels.resize(binning.ptHFBinEdges_detector.size() - 1);
            histogramsGroup.h_invariant_mass_1d_AllCorrBack.resize(binning.ptHFBinEdges_detector.size() - 1);

        }
        if ((typeOfData == "DATA") || (typeOfData == "BOTH")) {
            // DATA histograms
            // Create 2d histogram
            histogramsGroup.h_invariant_mass_2d_total_data.emplace_back(makeHisto(Form("h_invariant_mass_2d_total_data_%s", bdtScanHistName.Data())));

            // Set histogram colors and marker style to be propagated to the 1D histograms
            histogramsGroup.h_invariant_mass_2d_total_data.back()->SetLineColor(kBlack);
            histogramsGroup.h_invariant_mass_2d_total_data.back()->SetMarkerColor(kBlack);
            // histogramsGroup.h_invariant_mass_2d_total_data.back()->SetMarkerStyle(kOpenCircle);

            // Reserve space for 1D histogram projections
            histogramsGroup.h_invariant_mass_1d_total_data.resize(binning.ptHFBinEdges_detector.size() - 1);

        }
        
    }
    

    std::cout << "Histograms created." << std::endl;
    return histogramsGroup;
}

void fillInvMassHistograms(TFile* fInputFile, MCTemplateHistograms& histogramsGroup,
                      const double& jetptMin, const double& jetptMax, const BinningStruct& binning,
                      const TString& typeOfData = "MC", const std::vector<std::pair<double,double>>* customBdtCuts = nullptr) {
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
                for (size_t iEdge = 0; iEdge < binning.ptHFBinEdges_detector.size() - 1 && !filled; iEdge++) {
                    if ((MCDhfPt >= binning.ptHFBinEdges_detector[iEdge]) && (MCDhfPt < binning.ptHFBinEdges_detector[iEdge + 1])) {
                        // Fill the correct channel histogram
                        if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToPiKPi0)) {
                            histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        } else if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToPiPi)) {
                            histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        } else if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToPiPiPi0)) {
                            histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        } else if (std::abs(MCDhfMatchedFrom) == static_cast<int>(DecayChannelMain::D0ToKK)) {
                            histogramsGroup.h_invariant_mass_2d_D0ToKK[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        
                        // True signal filled separately
                        if (isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs)) { // not reflection, correlated or combinatorial background decays
                            histogramsGroup.h_invariant_mass_2d_signal[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        // Reflections filled separately
                        if (isReflection(MCDhfMatchedFrom, MCDhfSelectedAs)) {
                            histogramsGroup.h_invariant_mass_2d_reflections[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        // Fill all channels histogram
                        if (MCDhfMatchedFrom != 0) {
                            histogramsGroup.h_invariant_mass_2d_AllChannels[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        }
                        filled = true; // Exit the loop once the correct histogram is found
                    }
                    
                }// edge selected
            }
        } else if (typeOfData == "DATA") { // DATA
            if (recoLevelRange) {
                // Find the correct bin
                bool filled = false;
                // Loop through pT,HF bin edges to find the appropriate histogram and fill it
                for (size_t iEdge = 0; iEdge < binning.ptHFBinEdges_detector.size() - 1 && !filled; iEdge++) {
                    if ((MCDhfPt >= binning.ptHFBinEdges_detector[iEdge]) && (MCDhfPt < binning.ptHFBinEdges_detector[iEdge + 1])) {
                        // Fill the total data histogram
                        histogramsGroup.h_invariant_mass_2d_total_data[iEdge]->Fill(MCDhfMass, MCDDeltaR);
                        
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
            histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToPiKPi0 / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToPiKPi0));
            histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToPiPi / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToPiPi));
            histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToPiPiPi0 / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToPiPiPi0));
            histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->Scale((histogramsGroup.branchingRatios.D0ToKK / histogramsGroup.branchingRatios.D0ToPiK) * (histogramsGroup.channelAbundances.D0ToPiK / histogramsGroup.channelAbundances.D0ToKK));
            
            // Create a combined histogram of all correlated background channels for each pT,HF bin
            histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt]->Add(histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]);
            histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt]->Add(histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]);
            histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt]->Add(histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]);
            histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt]->Add(histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]);
        }
    }
    
    // Create the 1D invariant mass histograms by projecting the 2D histograms along the DeltaR axis
    // (Has to be done after filling the 2D histograms)
    // Helper function to project and clone the 2D histograms into 1D histograms for each DeltaR bin/slice
    auto projectAndClone = [](TH2D* h2, const char* histogram_name, size_t iHFPt) -> TH1D* {
        if (!h2) {
            return nullptr;
        }
        TH1D* proj = h2->ProjectionX(Form("%s_HF_pt%d_projection", histogram_name, (int)iHFPt));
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
                
            // Project 2D histograms onto the mass axis (X axis) for each decay channel
            histogramsGroup.h_invariant_mass_1d_signal[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_signal[iHFPt], "h_invariant_mass_1dprojection_signal", iHFPt);
            histogramsGroup.h_invariant_mass_1d_reflections[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_reflections[iHFPt], "h_invariant_mass_1dprojection_reflections", iHFPt);
            histogramsGroup.h_invariant_mass_1d_D0ToPiKPi0[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt], "h_invariant_mass_1dprojection_D0ToPiKPi0", iHFPt);
            histogramsGroup.h_invariant_mass_1d_D0ToPiPi[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt], "h_invariant_mass_1dprojection_D0ToPiPi", iHFPt);
            histogramsGroup.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt], "h_invariant_mass_1dprojection_D0ToPiPiPi0", iHFPt);
            histogramsGroup.h_invariant_mass_1d_D0ToKK[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt], "h_invariant_mass_1dprojection_D0ToKK", iHFPt);
            histogramsGroup.h_invariant_mass_1d_AllChannels[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_AllChannels[iHFPt], "h_invariant_mass_1dprojection_AllChannels", iHFPt);
            histogramsGroup.h_invariant_mass_1d_AllCorrBack[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt], "h_invariant_mass_1dprojection_AllCorrBack", iHFPt);

            TString hfRangeTitle = histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->GetTitle();
            TString xyAxesTitle = Form(";#it{M}(K#pi) GeV/c^{2};Entries / %.3f GeV/c^{2}", histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->GetXaxis()->GetBinWidth(1));
            histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->SetTitle(hfRangeTitle + xyAxesTitle);

            // Also smooth all histograms but the signal
            histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->Smooth(1000); // a thousand only for the reflections, as done by D2H
            histogramsGroup.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->Smooth(100);
            histogramsGroup.h_invariant_mass_1d_D0ToPiPi[iHFPt]->Smooth(100);
            histogramsGroup.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->Smooth(100);
            histogramsGroup.h_invariant_mass_1d_D0ToKK[iHFPt]->Smooth(100);
            // histogramsGroup.h_invariant_mass_1d_AllChannels[iHFPt]->Smooth(100);
            histogramsGroup.h_invariant_mass_1d_AllCorrBack[iHFPt]->Smooth(100);
        }// end of projections loop
    } else if (typeOfData == "DATA") {
        // For each HF pT interval
        for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
            // Project 2D histograms onto the mass axis (X axis) for the total DATA
            histogramsGroup.h_invariant_mass_1d_total_data[iHFPt] = projectAndClone(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], "h_invariant_mass_1dprojection_total_data", iHFPt);
            // Fix title
            TString hfRangeTitle = histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetTitle();
            TString xyAxesTitle = Form(";#it{M}(K#pi) GeV/c^{2};Entries / %.3f GeV/c^{2}", histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetXaxis()->GetBinWidth(1));
            histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->SetTitle(hfRangeTitle + xyAxesTitle);
        }
    }

    std::cout << "Histograms filled." << std::endl;
}

FitsGroup performMCFits(const MCTemplateHistograms& histogramsGroup, const double& jetptMin, const double& jetptMax, const BinningStruct& binning, const FitModelType modelToUse, TString bdtScanHistName = "") {
    //
    FitsGroup fitsGroup;

    //
    // Fit a DSCB function to the signal (tail parameters will be reused on DATA)
    //
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
        const double lowMassLimit = binning.minMass[iHFPt];
        const double highMassLimit = binning.maxMass[iHFPt];

        // Signal: double-sided Crystal Ball function
        if (modelToUse == FitModelType::DoubleCrystalBallOnly) {
            fitsGroup.f_signal.emplace_back(new TF1(Form("f_signal_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), DSCBFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kYield, "Yield");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kM0, "m0");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kSigma, "sigma");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kAlphaL, "alphaL");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kNL, "nL");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kAlphaR, "alphaR");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kNR, "nR");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kNBins, "nBins");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kBinWidth, "binWidth");
            fitsGroup.f_signal.back()->SetParName(ParameterSlot::kFitLow, "fitLowBound");

            // Freeze ALL 26 slots (in ROOT, FixParameter(i, 0) really fixes)
            for (int iPar = 0; iPar < ParameterSlot::kNPar; iPar++) {
                if (iPar == ParameterSlot::kNBins) {
                    fitsGroup.f_signal.back()->FixParameter(iPar, histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->GetXaxis()->GetNbins());
                } else if (iPar == ParameterSlot::kBinWidth) {
                    fitsGroup.f_signal.back()->FixParameter(iPar, histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->GetBinWidth(1));
                } else if (iPar == ParameterSlot::kFitLow) {
                    fitsGroup.f_signal.back()->FixParameter(iPar, lowMassLimit);
                } else {
                    fitsGroup.f_signal.back()->FixParameter(iPar, 0.);
                }
            }
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kYield);
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kM0);
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kSigma);
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kAlphaL);
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kNL);
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kAlphaR);
            fitsGroup.f_signal.back()->ReleaseParameter(ParameterSlot::kNR);

            double initialYield = histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->Integral(); // excludes under/overflow
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kYield, initialYield); // Initial guess for the yield
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kM0, FitsGroup::m0); // Initial guess for the mean (PDG value)
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kSigma, FitsGroup::sigma0); // Initial guess for the width (PDG value)
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kAlphaL, 1.8); // Initial guess for the left tail parameter
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kNL, 3.0); // Initial guess for the left tail exponent
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kAlphaR, 1.5); // Initial guess for the right tail parameter
            fitsGroup.f_signal.back()->SetParameter(ParameterSlot::kNR, 3.0); // Initial guess for the
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kYield, 0.0, 1e3 * initialYield); // Limit yield to be positive and not exceed 1000 times the initial guess
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kM0, FitsGroup::m0 - FitsGroup::sigma0, FitsGroup::m0 + FitsGroup::sigma0); // Limit m0 to be within ±sigma of the PDG value
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kSigma, 0.5 * FitsGroup::sigma0, 3 * FitsGroup::sigma0); // Limit sigma to be within a reasonable range
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kAlphaL, 0.5, 5.0); // Limit alphaL to be within a reasonable range
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kNL, 1.0, 10.0); // Limit nL must stay above 1
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kAlphaR, 0.5, 5.0); // Limit alphaR to be within a reasonable range
            fitsGroup.f_signal.back()->SetParLimits(ParameterSlot::kNR, 1.0, 10.0); // Limit nR must stay above 1
        } else {
            std::cout << "Warning: no such fit model found." << std::endl;
        }
        fitsGroup.f_signal.back()->SetLineColor(kBlue);
        fitsGroup.f_signal.back()->SetLineWidth(1);
        // Fit the signal histogram with the DSCB function
        histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->Fit(fitsGroup.f_signal.back(), "RQNSL"); // RQNSL
        // Obs.: R = only in fit range, Q=no printout, N=no drawing,S=returns the full fit function, L=binned Poisson likelihood instead of Chi2

        // Reflections: double gaussian function
        fitsGroup.f_reflections.emplace_back(new TF1(Form("f_reflections_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), DoubleGaussianFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kYield, "SignalYield");
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kKRefl, "r_refl");
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kFracRefl12, "Yield1OverYield2");
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kM0Refl1, "m0_1");
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kSigmaRefl1, "sigma_1");
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kM0Refl2, "m0_2");
        fitsGroup.f_reflections.back()->SetParName(ParameterSlot::kSigmaRefl2, "sigma_2");

        // Freeze ALL 26 slots (in ROOT, FixParameter(i, 0) really fixes)
        for (int iPar = 0; iPar < ParameterSlot::kNPar; iPar++) {
            fitsGroup.f_reflections.back()->FixParameter(iPar, 0.);
        }
        fitsGroup.f_reflections.back()->FixParameter(ParameterSlot::kYield, fitsGroup.f_signal.back()->GetParameter(ParameterSlot::kYield));
        fitsGroup.f_reflections.back()->FixParameter(ParameterSlot::kNBins, histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->GetNbinsX());
        fitsGroup.f_reflections.back()->FixParameter(ParameterSlot::kBinWidth, histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->GetBinWidth(1));
        fitsGroup.f_reflections.back()->FixParameter(ParameterSlot::kFitLow, lowMassLimit);
        fitsGroup.f_reflections.back()->ReleaseParameter(ParameterSlot::kKRefl);
        fitsGroup.f_reflections.back()->ReleaseParameter(ParameterSlot::kFracRefl12);
        fitsGroup.f_reflections.back()->ReleaseParameter(ParameterSlot::kM0Refl1);
        fitsGroup.f_reflections.back()->ReleaseParameter(ParameterSlot::kSigmaRefl1);
        fitsGroup.f_reflections.back()->ReleaseParameter(ParameterSlot::kM0Refl2);
        fitsGroup.f_reflections.back()->ReleaseParameter(ParameterSlot::kSigmaRefl2);

        const double r_refl = histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->Integral() / fitsGroup.f_signal.back()->GetParameter(ParameterSlot::kYield);;
        // Set initial guesses
        fitsGroup.f_reflections.back()->SetParameter(ParameterSlot::kKRefl, r_refl); // r_refl = Ncounts_refl / Ncounts_signal
        fitsGroup.f_reflections.back()->SetParameter(ParameterSlot::kFracRefl12, 0.6); // ratio of Ncounts between 1st and 2nd Gaussians
        fitsGroup.f_reflections.back()->SetParameter(ParameterSlot::kM0Refl1, FitsGroup::m0);
        fitsGroup.f_reflections.back()->SetParameter(ParameterSlot::kSigmaRefl1, 5 * FitsGroup::sigma0);
        fitsGroup.f_reflections.back()->SetParameter(ParameterSlot::kM0Refl2, FitsGroup::m0);
        fitsGroup.f_reflections.back()->SetParameter(ParameterSlot::kSigmaRefl2, 5 * FitsGroup::sigma0);
        // Set parameter limtis
        fitsGroup.f_reflections.back()->SetParLimits(ParameterSlot::kKRefl, 0., 5 * r_refl); // Limit yield to be positive and not exceed 1000 times the initial guess
        fitsGroup.f_reflections.back()->SetParLimits(ParameterSlot::kFracRefl12, 0., 1.); // f = Nrefl1 / Nrefl2 is between 0 and 1
        fitsGroup.f_reflections.back()->SetParLimits(ParameterSlot::kM0Refl1, lowMassLimit + 0 * FitsGroup::sigma0, highMassLimit - 0 * FitsGroup::sigma0); // Limit m0 to be within ±sigma of the PDG value
        fitsGroup.f_reflections.back()->SetParLimits(ParameterSlot::kSigmaRefl1, 4 * FitsGroup::sigma0, 20 * FitsGroup::sigma0); // Limit sigma to be within a reasonable range
        fitsGroup.f_reflections.back()->SetParLimits(ParameterSlot::kM0Refl2, lowMassLimit + 0 * FitsGroup::sigma0, highMassLimit - 0 * FitsGroup::sigma0); // Limit m0 to be within ±sigma of the PDG value
        fitsGroup.f_reflections.back()->SetParLimits(ParameterSlot::kSigmaRefl2, 4 * FitsGroup::sigma0, 20 * FitsGroup::sigma0); // Limit sigma to be within a reasonable range
        fitsGroup.f_reflections.back()->SetLineColor(kRed);
        fitsGroup.f_reflections.back()->SetLineWidth(1);
        // Fit the reflections histogram with the double gaussian function
        histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->Fit(fitsGroup.f_reflections.back(), "RQNSL"); // Binned Poisson likelihood is better for low statistics
        // Obs.: R = only in fit range, Q=no printout, N=no drawing,S=returns the full fit function, L=binned Poisson likelihood instead of Chi2
        // Create single Gaussian contributions for reflections
        TF1* f_reflection_single1 = new TF1(Form("f_reflection_single1_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), PrimaryGaussianFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar);
        f_reflection_single1->FixParameter(ParameterSlot::kYield, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kYield));
        f_reflection_single1->FixParameter(ParameterSlot::kNBins, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kNBins));
        f_reflection_single1->FixParameter(ParameterSlot::kBinWidth, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kBinWidth));
        f_reflection_single1->FixParameter(ParameterSlot::kFitLow, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kFitLow));
        f_reflection_single1->FixParameter(ParameterSlot::kKRefl, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kKRefl));
        f_reflection_single1->FixParameter(ParameterSlot::kFracRefl12, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kFracRefl12));
        f_reflection_single1->FixParameter(ParameterSlot::kM0Refl1, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kM0Refl1));
        f_reflection_single1->FixParameter(ParameterSlot::kSigmaRefl1, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kSigmaRefl1));
        f_reflection_single1->SetLineColor(kRed);
        f_reflection_single1->SetLineStyle(kDashed);
        f_reflection_single1->SetLineWidth(1);
        TF1* f_reflection_single2 = new TF1(Form("f_reflection_single2_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), SecondaryGaussianFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar);
        f_reflection_single2->FixParameter(ParameterSlot::kYield, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kYield));
        f_reflection_single2->FixParameter(ParameterSlot::kNBins, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kNBins));
        f_reflection_single2->FixParameter(ParameterSlot::kBinWidth, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kBinWidth));
        f_reflection_single2->FixParameter(ParameterSlot::kFitLow, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kFitLow));
        f_reflection_single2->FixParameter(ParameterSlot::kKRefl, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kKRefl));
        f_reflection_single2->FixParameter(ParameterSlot::kFracRefl12, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kFracRefl12));
        f_reflection_single2->FixParameter(ParameterSlot::kM0Refl2, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kM0Refl2));
        f_reflection_single2->FixParameter(ParameterSlot::kSigmaRefl2, fitsGroup.f_reflections.back()->GetParameter(ParameterSlot::kSigmaRefl2));
        f_reflection_single2->SetLineColor(kRed);
        f_reflection_single2->SetLineStyle(kDashed);
        f_reflection_single2->SetLineWidth(1);
        fitsGroup.f_reflections_single_contrib.emplace_back(std::make_pair(f_reflection_single1, f_reflection_single2));
    }

    std::cout << "Fits performed." << std::endl;
    return fitsGroup;
}

void PlotHistograms(const FitsGroup& fitsGroup, const MCTemplateHistograms& histogramsGroup, const BinningStruct& binning, const double& jetptMin, const double& jetptMax) {
    
    // Defining canvases dimensions before plotting
    int nHistos = histogramsGroup.h_invariant_mass_1d_signal.size();
    // Start with a square layout (or close to it)
    int nCols = static_cast<int>(std::ceil(std::sqrt(nHistos)));
    int nRows = static_cast<int>(std::ceil(nHistos / static_cast<double>(nCols)));

    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.04);

    // Create canvases objects
    TCanvas* c2DDensity = new TCanvas(Form("c2DDensity_%.0f_to_%.0fGeV", jetptMin, jetptMax),"2D density histograms");
    c2DDensity->Divide(nCols,nRows);
    TCanvas* c1DProjection = new TCanvas(Form("c1DProjection_%.0f_to_%.0fGeV", jetptMin, jetptMax),"1D projection histograms");
    c1DProjection->Divide(nCols,nRows);
    TCanvas* c1DSignalFit = new TCanvas(Form("c1DSignalFit_%.0f_to_%.0fGeV", jetptMin, jetptMax),"1D signal fit histograms");
    c1DSignalFit->Divide(nCols,nRows);
    TCanvas* c1DReflectionFit = new TCanvas(Form("c1DReflectionFit_%.0f_to_%.0fGeV", jetptMin, jetptMax),"1D reflection fit histograms");
    c1DReflectionFit->Divide(nCols,nRows);
    TCanvas* cDiagnose = new TCanvas(Form("cDiagnose_%.0f_to_%.0fGeV", jetptMin, jetptMax),"Diagnose of fraction of correlated background");
    cDiagnose->Divide(2,2);
    TH1D* hCorrBackCounts = new TH1D(Form("hCorrBackCounts_%.0f_to_%.0fGeV", jetptMin, jetptMax), "Total correlated background counts;p_{T,D^{0}};N_{corr. back}^{counts}", binning.ptHFBinEdges_detector.size() - 1, binning.ptHFBinEdges_detector.data());
    TH1D* hSignalCounts = new TH1D(Form("hSignalCounts_%.0f_to_%.0fGeV", jetptMin, jetptMax), "Total signal counts;p_{T,D^{0}};N_{signal}^{counts}", binning.ptHFBinEdges_detector.size() - 1, binning.ptHFBinEdges_detector.data());
    TH1D* hCorrBackFraction;
    std::vector<TLegend*> leg2DDensity = std::vector<TLegend*>(histogramsGroup.h_invariant_mass_2d_signal.size());
    std::vector<TCanvas*> cDeltaRShapeRatios = {new TCanvas("cDeltaRShapeRatios_full", "Shapes of different channels with respect to signal DeltaR"), new TCanvas("cDeltaRShapeRatios_signal", "Shapes of different channels in signal region"), new TCanvas("cDeltaRShapeRatios_sideband", "Shapes of different channels in sideband region")};
    cDeltaRShapeRatios[0]->Divide(nCols,nRows);
    cDeltaRShapeRatios[1]->Divide(nCols,nRows);
    cDeltaRShapeRatios[2]->Divide(nCols,nRows);
    for (size_t iHFPt = 0; iHFPt < histogramsGroup.h_invariant_mass_2d_signal.size(); iHFPt++) {
        // 2D density histograms for each HF pT interval
        c2DDensity->cd(iHFPt + 1);
        double alpha = 0.5; // Transparency level for the histograms
        histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->SetMarkerColorAlpha(kBlue, alpha);
        histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->Draw("scat"); // D0ToPiK
        histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->SetMarkerColorAlpha(kRed, alpha);
        histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->Draw("scat same");
        histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->SetMarkerColorAlpha(kGreen+2, alpha);
        histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->Draw("scat same");
        histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->SetMarkerColorAlpha(kOrange, alpha);
        histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->Draw("scat same");
        histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->SetMarkerColorAlpha(kViolet, alpha);
        histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->Draw("scat same");
        histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->SetMarkerColorAlpha(kCyan+1, alpha);
        histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->Draw("scat same");
        // histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt]->SetMarkerColorAlpha(kBlack+1, alpha);
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
        // Add legends
        leg2DDensity[iHFPt] = new TLegend(0.6, 0.6, 0.9, 0.9);
        leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_signal[iHFPt], "Signal", "lp");
        leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_reflections[iHFPt], "Reflections", "lp");
        leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt], "D^{0}#rightarrow K^{-}#pi^{+}#pi^{0}", "lp");
        leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt], "D^{0}#rightarrow #pi^{-}#pi^{+}", "lp");
        leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt], "D^{0}#rightarrow #pi^{-}#pi^{+}#pi^{0}", "lp");
        leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt], "D^{0}#rightarrow K^{-}K^{+}", "lp");
        //leg2DDensity[iHFPt]->AddEntry(histogramsGroup.h_invariant_mass_2d_AllCorrBack[iHFPt], "Correlated Background", "lp");
        leg2DDensity[iHFPt]->Draw();

        // 1D projection histograms for each HF pT interval
        c1DProjection->cd(iHFPt + 1);
        histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_D0ToPiPi[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_D0ToKK[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_AllChannels[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_AllCorrBack[iHFPt]->SetStats(0);
        histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->Draw();
        histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->Draw("same");
        histogramsGroup.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->Draw("same");
        histogramsGroup.h_invariant_mass_1d_D0ToPiPi[iHFPt]->Draw("same");
        histogramsGroup.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->Draw("same");
        histogramsGroup.h_invariant_mass_1d_D0ToKK[iHFPt]->Draw("same");
        // histogramsGroup.h_invariant_mass_1d_AllChannels[iHFPt]->Draw("same");
        histogramsGroup.h_invariant_mass_1d_AllCorrBack[iHFPt]->Draw("same");
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));

        // Signal projection with fit overlay
        c1DSignalFit->cd(iHFPt + 1);
        histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->Draw();
        fitsGroup.f_signal[iHFPt]->Draw("same");
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
        latex->DrawLatex(0.15, 0.75, Form("#Chi^{2}/ndf = %.2f", fitsGroup.f_signal[iHFPt]->GetChisquare() / fitsGroup.f_signal[iHFPt]->GetNDF()));
        latex->DrawLatex(0.15, 0.65, Form("N_{counts}^{histogram} = %.0f", histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->Integral()));
        latex->DrawLatex(0.15, 0.55, Form("N_{counts}^{fit} = %.0f #pm %.0f", fitsGroup.f_signal[iHFPt]->GetParameter(ParameterSlot::kYield), fitsGroup.f_signal[iHFPt]->GetParError(ParameterSlot::kYield)));

        // Reflection projection with fit overlay
        c1DReflectionFit->cd(iHFPt + 1);
        histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->SetMinimum(0);
        histogramsGroup.h_invariant_mass_1d_reflections[iHFPt]->Draw();
        fitsGroup.f_reflections[iHFPt]->Draw("same");
        fitsGroup.f_reflections_single_contrib[iHFPt].first->Draw("same");
        fitsGroup.f_reflections_single_contrib[iHFPt].second->Draw("same");
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
        latex->DrawLatex(0.15, 0.75, Form("#Chi^{2}/ndf = %.2f", fitsGroup.f_reflections[iHFPt]->GetChisquare() / fitsGroup.f_reflections[iHFPt]->GetNDF()));
        latex->DrawLatex(0.15, 0.15, Form("TH1s smoothed by a factor of 10^{3}"));
        
        // Calculate fraction of counts corr. back. / signal
        double Ncorrback = histogramsGroup.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->Integral() + histogramsGroup.h_invariant_mass_1d_D0ToPiPi[iHFPt]->Integral() + histogramsGroup.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->Integral()+ histogramsGroup.h_invariant_mass_1d_D0ToKK[iHFPt]->Integral();
        hCorrBackCounts->SetBinContent(iHFPt+1, Ncorrback);
        hCorrBackCounts->SetBinError(iHFPt+1, sqrt(Ncorrback)); // error following Poisson statistics
        double Nsignal =  histogramsGroup.h_invariant_mass_1d_signal[iHFPt]->Integral();
        hSignalCounts->SetBinContent(iHFPt+1, Nsignal);
        hSignalCounts->SetBinError(iHFPt+1, sqrt(Nsignal)); // error following Poisson statistics

        // one for the entire inv. mass range, one for the signal region, one for the sidebands region
        std::vector<TH1D*> h_delta_r_signal = {nullptr, nullptr, nullptr};
        std::vector<TH1D*> h_delta_r_reflections_ratio = {nullptr, nullptr, nullptr};
        std::vector<TH1D*> h_delta_r_D0ToPiKPi0_ratio = {nullptr, nullptr, nullptr};
        std::vector<TH1D*> h_delta_r_D0ToPiPi_ratio = {nullptr, nullptr, nullptr};
        std::vector<TH1D*> h_delta_r_D0ToPiPiPi0_ratio = {nullptr, nullptr, nullptr};
        std::vector<TH1D*> h_delta_r_D0ToKK_ratio = {nullptr, nullptr, nullptr};
        // in the full invariant mass range
        cDeltaRShapeRatios[0]->cd(iHFPt + 1);
        h_delta_r_signal[0] = (TH1D*) histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->ProjectionY(Form("h_delta_r_signal_ratio_full_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), 1, histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetNbinsX());
        h_delta_r_reflections_ratio[0] = (TH1D*) histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->ProjectionY(Form("h_delta_r_reflections_ratio_full_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), 1, histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->GetNbinsX());
        h_delta_r_D0ToPiKPi0_ratio[0] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiKPi0_ratio_full_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), 1, histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->GetNbinsX());
        h_delta_r_D0ToPiPi_ratio[0] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPi_ratio_full_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), 1, histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->GetNbinsX());
        h_delta_r_D0ToPiPiPi0_ratio[0] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPiPi0_ratio_full_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), 1, histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->GetNbinsX());
        h_delta_r_D0ToKK_ratio[0] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->ProjectionY(Form("h_delta_r_D0ToKK_ratio_full_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), 1, histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->GetNbinsX());
        h_delta_r_reflections_ratio[0]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiKPi0_ratio[0]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiPi_ratio[0]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiPiPi0_ratio[0]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToKK_ratio[0]->Divide(h_delta_r_signal[0]);
        h_delta_r_reflections_ratio[0]->GetYaxis()->SetRangeUser(0., 1.3 * h_delta_r_reflections_ratio[0]->GetMaximum());
        h_delta_r_reflections_ratio[0]->GetYaxis()->SetTitle("channel / signal");
        h_delta_r_reflections_ratio[0]->Draw();
        h_delta_r_D0ToPiKPi0_ratio[0]->Draw("same");
        h_delta_r_D0ToPiPi_ratio[0]->Draw("same");
        h_delta_r_D0ToPiPiPi0_ratio[0]->Draw("same");
        h_delta_r_D0ToKK_ratio[0]->Draw("same");
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
        latex->DrawLatex(0.15, 0.75, Form("Full m_{inv} range"));
        std::vector<TLegend*> legDeltaRShapeRatios = {new TLegend(0.6, 0.6, 0.9, 0.9), new TLegend(0.6, 0.6, 0.9, 0.9), new TLegend(0.6, 0.6, 0.9, 0.9)};
        legDeltaRShapeRatios[0]->AddEntry(h_delta_r_reflections_ratio[0], "Reflections", "lp");
        legDeltaRShapeRatios[0]->AddEntry(h_delta_r_D0ToPiKPi0_ratio[0], "D^{0}#rightarrow K^{-}#pi^{+}#pi^{0}", "lp");
        legDeltaRShapeRatios[0]->AddEntry(h_delta_r_D0ToPiPi_ratio[0], "D^{0}#rightarrow #pi^{-}#pi^{+}", "lp");
        legDeltaRShapeRatios[0]->AddEntry(h_delta_r_D0ToPiPiPi0_ratio[0], "D^{0}#rightarrow #pi^{-}#pi^{+}#pi^{0}", "lp");
        legDeltaRShapeRatios[0]->AddEntry(h_delta_r_D0ToKK_ratio[0], "D^{0}#rightarrow K^{-}K^{+}", "lp");
        legDeltaRShapeRatios[0]->Draw();
        // in the signal region
        cDeltaRShapeRatios[1]->cd(iHFPt + 1);
        // signal/side-band region parameters
        const double signalSigmas = 2;      // default delta = 2
        const double sidebandSigmas = 4;    // default delta = 4
        const double startSideband = 4;     // default position = 4
        double fitMean = fitsGroup.f_signal[iHFPt]->GetParameter(ParameterSlot::kM0);
        double fitSigma = fitsGroup.f_signal[iHFPt]->GetParameter(ParameterSlot::kSigma);
        int firstbin = histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetXaxis()->FindBin(fitMean - signalSigmas * fitSigma);
        int lastbin = histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetXaxis()->FindBin(fitMean + signalSigmas * fitSigma);
        h_delta_r_signal[1] = (TH1D*) histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->ProjectionY(Form("h_delta_r_signal_ratio_signal_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_reflections_ratio[1] = (TH1D*) histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->ProjectionY(Form("h_delta_r_reflections_ratio_signal_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiKPi0_ratio[1] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiKPi0_ratio_signal_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiPi_ratio[1] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPi_ratio_signal_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiPiPi0_ratio[1] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPiPi0_ratio_signal_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToKK_ratio[1] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->ProjectionY(Form("h_delta_r_D0ToKK_ratio_signal_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_reflections_ratio[1]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiKPi0_ratio[1]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiPi_ratio[1]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiPiPi0_ratio[1]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToKK_ratio[1]->Divide(h_delta_r_signal[0]);
        h_delta_r_reflections_ratio[1]->GetYaxis()->SetRangeUser(0., 1.3 * h_delta_r_reflections_ratio[1]->GetMaximum());
        h_delta_r_reflections_ratio[1]->GetYaxis()->SetTitle("channel / signal");
        h_delta_r_reflections_ratio[1]->Draw();
        h_delta_r_D0ToPiKPi0_ratio[1]->Draw("same");
        h_delta_r_D0ToPiPi_ratio[1]->Draw("same");
        h_delta_r_D0ToPiPiPi0_ratio[1]->Draw("same");
        h_delta_r_D0ToKK_ratio[1]->Draw("same");
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
        latex->DrawLatex(0.15, 0.75, Form("Signal region"));
        legDeltaRShapeRatios[1]->AddEntry(h_delta_r_reflections_ratio[1], "Reflections", "lp");
        legDeltaRShapeRatios[1]->AddEntry(h_delta_r_D0ToPiKPi0_ratio[1], "D^{0}#rightarrow K^{-}#pi^{+}#pi^{0}", "lp");
        legDeltaRShapeRatios[1]->AddEntry(h_delta_r_D0ToPiPi_ratio[1], "D^{0}#rightarrow #pi^{-}#pi^{+}", "lp");
        legDeltaRShapeRatios[1]->AddEntry(h_delta_r_D0ToPiPiPi0_ratio[1], "D^{0}#rightarrow #pi^{-}#pi^{+}#pi^{0}", "lp");
        legDeltaRShapeRatios[1]->AddEntry(h_delta_r_D0ToKK_ratio[1], "D^{0}#rightarrow K^{-}K^{+}", "lp");
        legDeltaRShapeRatios[1]->Draw();
        // in the sideband region
        cDeltaRShapeRatios[2]->cd(iHFPt + 1);
        // right sideband first
        firstbin = histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetXaxis()->FindBin(fitMean + startSideband * fitSigma);
        lastbin = histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetXaxis()->FindBin(fitMean + (startSideband + sidebandSigmas) * fitSigma);
        lastbin = (lastbin > histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetNbinsX()) ? histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetNbinsX() : lastbin;
        h_delta_r_signal[2] = (TH1D*) histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->ProjectionY(Form("h_delta_r_signal_ratio_right_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_reflections_ratio[2] = (TH1D*) histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->ProjectionY(Form("h_delta_r_reflections_ratio_right_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiKPi0_ratio[2] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiKPi0_ratio_right_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiPi_ratio[2] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPi_ratio_right_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiPiPi0_ratio[2] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPiPi0_ratio_right_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToKK_ratio[2] = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->ProjectionY(Form("h_delta_r_D0ToKK_ratio_right_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        TH1D* hLeftSidebandDeltarCopy;
        firstbin = histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetXaxis()->FindBin(fitMean - startSideband * fitSigma);
        firstbin = (firstbin < 1) ? 1 : firstbin;
        lastbin = histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->GetXaxis()->FindBin(fitMean - (startSideband + sidebandSigmas) * fitSigma);
        hLeftSidebandDeltarCopy = (TH1D*) histogramsGroup.h_invariant_mass_2d_signal[iHFPt]->ProjectionY(Form("h_delta_r_signal_ratio_left_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_signal[2]->Add(hLeftSidebandDeltarCopy); delete hLeftSidebandDeltarCopy;
        hLeftSidebandDeltarCopy = (TH1D*) histogramsGroup.h_invariant_mass_2d_reflections[iHFPt]->ProjectionY(Form("h_delta_r_reflections_ratio_left_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_reflections_ratio[2]->Add(hLeftSidebandDeltarCopy); delete hLeftSidebandDeltarCopy;
        hLeftSidebandDeltarCopy = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiKPi0_ratio_left_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiKPi0_ratio[2]->Add(hLeftSidebandDeltarCopy); delete hLeftSidebandDeltarCopy;
        hLeftSidebandDeltarCopy = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPi[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPi_ratio_left_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiPi_ratio[2]->Add(hLeftSidebandDeltarCopy); delete hLeftSidebandDeltarCopy;
        hLeftSidebandDeltarCopy = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->ProjectionY(Form("h_delta_r_D0ToPiPiPi0_ratio_left_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToPiPiPi0_ratio[2]->Add(hLeftSidebandDeltarCopy); delete hLeftSidebandDeltarCopy;
        hLeftSidebandDeltarCopy = (TH1D*) histogramsGroup.h_invariant_mass_2d_D0ToKK[iHFPt]->ProjectionY(Form("h_delta_r_D0ToKK_ratio_left_HF%zu_jet%.0f_%.0f", iHFPt, jetptMin, jetptMax), firstbin, lastbin);
        h_delta_r_D0ToKK_ratio[2]->Add(hLeftSidebandDeltarCopy); delete hLeftSidebandDeltarCopy;
        h_delta_r_reflections_ratio[2]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiKPi0_ratio[2]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiPi_ratio[2]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToPiPiPi0_ratio[2]->Divide(h_delta_r_signal[0]);
        h_delta_r_D0ToKK_ratio[2]->Divide(h_delta_r_signal[0]);
        h_delta_r_reflections_ratio[2]->GetYaxis()->SetRangeUser(0., 1.3 * h_delta_r_reflections_ratio[2]->GetMaximum());
        h_delta_r_reflections_ratio[2]->GetYaxis()->SetTitle("channel / signal");
        h_delta_r_reflections_ratio[2]->Draw();
        h_delta_r_D0ToPiKPi0_ratio[2]->Draw("same");
        h_delta_r_D0ToPiPi_ratio[2]->Draw("same");
        h_delta_r_D0ToPiPiPi0_ratio[2]->Draw("same");
        h_delta_r_D0ToKK_ratio[2]->Draw("same");
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
        latex->DrawLatex(0.15, 0.75, Form("Sideband region"));
        legDeltaRShapeRatios[2]->AddEntry(h_delta_r_reflections_ratio[2], "Reflections", "lp");
        legDeltaRShapeRatios[2]->AddEntry(h_delta_r_D0ToPiKPi0_ratio[2], "D^{0}#rightarrow K^{-}#pi^{+}#pi^{0}", "lp");
        legDeltaRShapeRatios[2]->AddEntry(h_delta_r_D0ToPiPi_ratio[2], "D^{0}#rightarrow #pi^{-}#pi^{+}", "lp");
        legDeltaRShapeRatios[2]->AddEntry(h_delta_r_D0ToPiPiPi0_ratio[2], "D^{0}#rightarrow #pi^{-}#pi^{+}#pi^{0}", "lp");
        legDeltaRShapeRatios[2]->AddEntry(h_delta_r_D0ToKK_ratio[2], "D^{0}#rightarrow K^{-}K^{+}", "lp");
        legDeltaRShapeRatios[2]->Draw();
    }
    hCorrBackFraction = (TH1D*) hCorrBackCounts->Clone("hCorrBackFraction");
    hCorrBackFraction->SetTitle("Correlated background fraction;p_{T,D^{0}};N_{corr. back.}^{counts}/N_{signal}^{counts}");
    hCorrBackFraction->Divide(hSignalCounts);
    cDiagnose->cd(1);
    hSignalCounts->Draw();
    cDiagnose->cd(2);
    hCorrBackFraction->Draw();
    cDiagnose->cd(3);
    hCorrBackCounts->Draw();
    
    //
    // Storing images on PDF files
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../../Images/1-SignalTreatment/Reflections/" + sEmmaBins + "/" + binning.dataPeriod + "/";
    TString jetPtRange = Form("%.0f_to_%.0fGeV", jetptMin, jetptMax);
    //
    // Storing in a single pdf file
    //
    c2DDensity->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf(",jetPtRange.Data()));
    c1DProjection->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    c1DSignalFit->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    c1DReflectionFit->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    cDiagnose->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    cDeltaRShapeRatios[0]->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    cDeltaRShapeRatios[1]->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf",jetPtRange.Data()));
    cDeltaRShapeRatios[2]->Print(Form(imagePath + "mc_templates_module_" + sEmmaBins + "_%s.pdf)",jetPtRange.Data()));

    std::cout << "Histograms plotted." << std::endl;
}

// Module to save histograms and fits to output file
void SaveData(MCTemplatesData* mcTemplatesData, const BinningStruct& binning, const double& jetptMin, const double& jetptMax) {
    //
    TFile* fOutput = new TFile(Form("Outputs/mc_templates_%.0f_to_%.0fGeV_" + binning.dataPeriod + ".root", jetptMin, jetptMax),"recreate");
    if (!fOutput || fOutput->IsZombie()) {
        std::cerr << "Error: Unable to open the output ROOT file." << std::endl;
    }

    // Store the TH1 templates
    TDirectory* dirHistograms = fOutput->mkdir("Histograms");
    dirHistograms->mkdir("2_d");
    dirHistograms->mkdir("1_d");
    // dirHistograms->WriteTObject(hSomething);

    // Store the fits
    TDirectory* dirFits = fOutput->mkdir("Fits");
    dirFits->mkdir("Signal");
    dirFits->mkdir("Reflections");

    int nHistograms = mcTemplatesData->histograms.h_invariant_mass_1d_signal.size();
    for (size_t iHFPt = 0; iHFPt < nHistograms; iHFPt++) {
        dirHistograms->cd("2_d");
        mcTemplatesData->histograms.h_invariant_mass_2d_signal[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_reflections[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_D0ToPiKPi0[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_D0ToPiPi[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_D0ToPiPiPi0[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_D0ToKK[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_AllChannels[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_2d_AllCorrBack[iHFPt]->Write();

        dirHistograms->cd("1_d");
        mcTemplatesData->histograms.h_invariant_mass_1d_signal[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_reflections[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_D0ToPiPi[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_D0ToKK[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_AllChannels[iHFPt]->Write();
        mcTemplatesData->histograms.h_invariant_mass_1d_AllCorrBack[iHFPt]->Write();

        dirFits->cd("Signal");
        mcTemplatesData->fits.f_signal[iHFPt]->Write();
        dirFits->cd("Reflections");
        mcTemplatesData->fits.f_reflections[iHFPt]->Write();
    }
    

    // Store binning information in the output file for later use
    storeBinningInFile(fOutput, binning);
}