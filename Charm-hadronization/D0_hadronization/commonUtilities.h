/*
 * .h file containing common utilities and functions used throughout the analysis
 * 
 * 
 * 
 * Author: Christian Reckziegel
**/

#include "RooUnfoldResponse.h"

using namespace std;

enum DecayChannelMain : int8_t {
  // D0
  D0ToPiK = 1,      // π+ K−
  D0ToPiKPi0 = 2,   // π+ K− π0
  D0ToPiPi = 3,     // π+ π−
  D0ToPiPiPi0 = 4,  // π+ π− π0
  D0ToKK = 5,       // K+ K−
  // J/ψ
  JpsiToEE = 6,     // e+ e−
  JpsiToMuMu = 7,   // μ+ μ−
  //
  NChannelsMain = JpsiToMuMu // last channel
};
// Selected as...:D0 = +1, D0bar = -1, neither = 0
enum class D0Species : int {
    D0BAR = -1,
    NEITHER = 0,
    D0 = +1
};
enum OriginType {
    None = 0,
    Prompt,
    NonPrompt
};
// Conversion function
D0Species intToD0Species(int value) {
    switch(value) {
        case -1: return D0Species::D0BAR;
        case 0:  return D0Species::NEITHER;
        case 1:  return D0Species::D0;
        default: return D0Species::NEITHER; // Handle unexpected values
    }
}
bool isReflection(const int& MCDhfMatchedFrom, const int& MCDhfSelectedAs) {
    bool isReflectedD0 = (MCDhfMatchedFrom == static_cast<int>(DecayChannelMain::D0ToPiK)) && (MCDhfSelectedAs == static_cast<int>(D0Species::D0BAR));
    bool isReflectedD0bar = (MCDhfMatchedFrom == -static_cast<int>(DecayChannelMain::D0ToPiK)) && (MCDhfSelectedAs == static_cast<int>(D0Species::D0));
    bool isReflection = isReflectedD0 || isReflectedD0bar;
    
    return isReflection;
}
bool isTrueSignal(const int& MCDhfMatchedFrom, const int& MCDhfSelectedAs) {
    bool isD0 = (MCDhfMatchedFrom == static_cast<int>(DecayChannelMain::D0ToPiK)) && (MCDhfSelectedAs == static_cast<int>(D0Species::D0));
    bool isD0bar = (MCDhfMatchedFrom == -static_cast<int>(DecayChannelMain::D0ToPiK)) && (MCDhfSelectedAs == static_cast<int>(D0Species::D0BAR));
    bool isTrueSignal = isD0 || isD0bar;

    return isTrueSignal;
}
bool isD0ToKPiPi0(const int& MCDhfMatchedFrom, const int& MCDhfSelectedAs) {
    bool cameFromD0ToPiKPi0 = (MCDhfMatchedFrom == static_cast<int>(DecayChannelMain::D0ToPiKPi0));

    return cameFromD0ToPiKPi0;
}
// Calculate delta phi such that 0 < delta phi < 2*pi
double DeltaPhi(double phi1, double phi2) {
    // Compute the absolute difference between phi1 and phi2
    double dphi = std::abs(phi1 - phi2); 
    if (dphi > M_PI) {
        // subtract 2pi if the difference if bigger than pi
        dphi = dphi - 2*M_PI;
    }

    return dphi;
}

// Get the optimal BDT score cut for the corresponding pT,D of the entry
double GetBkgProbabilityCut(double pT, const std::vector<std::pair<double, double>>& bdtPtCuts) {
    for (size_t i = 0; i < bdtPtCuts.size() - 1; ++i) {
        if (pT >= bdtPtCuts[i].first && pT < bdtPtCuts[i + 1].first) { // if pT \in [ptmin; ptmax]
            return bdtPtCuts[i].second;
        }
    }
    return 1.0; // Default: accept all if out of range
}
/*___________________________________________________Binning information (start)______________________________________________________________________________________*/
// Binning object creation, storage and retrieval
struct BinningStruct {
    // Detector level binning
    std::vector<double> ptjetBinEdges_detector;
    std::vector<double> deltaRBinEdges_detector;
    std::vector<double> ptHFBinEdges_detector;
    
    // Particle level binning
    std::vector<double> ptjetBinEdges_particle;
    std::vector<double> deltaRBinEdges_particle;
    std::vector<double> ptHFBinEdges_particle;

    // BDT cut values for each pT,HF bin
    std::vector<std::pair<double, double>> bdtPtCuts;
    std::vector<double> ptHfBfDTBinEdges;
    // Efficiency binning (comes from the BDT cuts binning)
    std::vector<double> ptHFEfficiencyBinEdges_particle;
    std::vector<double> ptHFEfficiencyBinEdges_detector;

    // Flag to indicate whether Emma Yeats binning is used
    bool useEmmaYeatsBins = false;

    // Mass histogram configuration
    double massBinDensity = 50.0 / (2.06 - 1.72);       // bins per GeV/c² → keeps bin width constant
    std::vector<double> minMass;                        // global lower mass edge (same for all pT,D bins)
    std::vector<double> maxMass;                        // per pT,D upper mass edge

    TString dataPeriod;                                 // year
    std::pair<TString, TString> inputMC;                // first = name, second = path
    std::pair<TString, TString> inputDATA;              // first = name, second = path
};
void efficiencyBinEdges(BinningStruct& binning) {

    // Reserve space, "0-1" and "16-50" intervals are excluded
    binning.ptHFEfficiencyBinEdges_particle.reserve(binning.bdtPtCuts.size()-2);
    binning.ptHFEfficiencyBinEdges_detector.reserve(binning.bdtPtCuts.size()-2);

    // Loop through intervals  of pT,HF
    for (size_t iInterval = 1; iInterval < binning.bdtPtCuts.size()-1; iInterval++) {
        binning.ptHFEfficiencyBinEdges_particle.emplace_back(binning.bdtPtCuts[iInterval].first);
    }

    // Add padding bin for folding/unfolding operations
    if (!binning.useEmmaYeatsBins) {
        binning.ptHFEfficiencyBinEdges_particle.emplace_back(36.);
        binning.ptHFEfficiencyBinEdges_particle.emplace_back(50.);
    } else {
        binning.ptHFEfficiencyBinEdges_particle.emplace_back(20.);
        binning.ptHFEfficiencyBinEdges_particle.emplace_back(50.);
    }
    
    // Detector binning is the same as particle binning
    binning.ptHFEfficiencyBinEdges_detector = binning.ptHFEfficiencyBinEdges_particle;
}
std::vector<double> LoadBinning(TFile* fInput, const char* pathInFile) {
    auto* vec = (TVectorD*)fInput->Get(pathInFile);
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", pathInFile));
    }
    return std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());
}
void storeBinningInFile(TFile* fOutput, const BinningStruct& binning) {
    
    // Create a directory for axes
    fOutput->mkdir("axes");
    fOutput->cd("axes");
    // Create TVectorD with same content
    // (i) detector level
    TVectorD vecDeltaR_detector(binning.deltaRBinEdges_detector.size());
    for (size_t i = 0; i < binning.deltaRBinEdges_detector.size(); ++i) {
        vecDeltaR_detector[i] = binning.deltaRBinEdges_detector[i];
    }
    vecDeltaR_detector.Write("deltaRBinEdges_detector");
    TVectorD vecPtJet_detector(binning.ptjetBinEdges_detector.size());
    for (size_t i = 0; i < binning.ptjetBinEdges_detector.size(); ++i) {
        vecPtJet_detector[i] = binning.ptjetBinEdges_detector[i];
    }
    vecPtJet_detector.Write("ptjetBinEdges_detector");
    TVectorD vecPtHF_detector(binning.ptHFBinEdges_detector.size());
    for (size_t i = 0; i < binning.ptHFBinEdges_detector.size(); ++i) {
        vecPtHF_detector[i] = binning.ptHFBinEdges_detector[i];
    }
    vecPtHF_detector.Write("ptHFBinEdges_detector");
    // (ii) particle level
    // Create TVectorD with same content
    TVectorD vecDeltaR_particle(binning.deltaRBinEdges_particle.size());
    for (size_t i = 0; i < binning.deltaRBinEdges_particle.size(); ++i) {
        vecDeltaR_particle[i] = binning.deltaRBinEdges_particle[i];
    }
    vecDeltaR_particle.Write("deltaRBinEdges_particle");
    TVectorD vecPtJet_particle(binning.ptjetBinEdges_particle.size());
    for (size_t i = 0; i < binning.ptjetBinEdges_particle.size(); ++i) {
        vecPtJet_particle[i] = binning.ptjetBinEdges_particle[i];
    }
    vecPtJet_particle.Write("ptjetBinEdges_particle");
    TVectorD vecPtHF_particle(binning.ptHFBinEdges_particle.size());
    for (size_t i = 0; i < binning.ptHFBinEdges_particle.size(); ++i) {
        vecPtHF_particle[i] = binning.ptHFBinEdges_particle[i];
    }
    vecPtHF_particle.Write("ptHFBinEdges_particle");
    for (size_t i = 0; i < binning.ptHFBinEdges_particle.size(); ++i) {
        vecPtHF_particle[i] = binning.ptHFBinEdges_particle[i];
    }
    vecPtHF_particle.Write("ptHFBinEdges_particle");
    // Return to root directory
    fOutput->cd();

    // Create a directory for BDT cuts
    fOutput->mkdir("bdt");
    fOutput->cd("bdt");
    TVectorD ptEdges(binning.bdtPtCuts.size());
    TVectorD bdtCuts(binning.bdtPtCuts.size());

    for (size_t i = 0; i < binning.bdtPtCuts.size(); ++i) {
        ptEdges[i] = binning.bdtPtCuts[i].first;
        bdtCuts[i] = binning.bdtPtCuts[i].second;
    }
    ptEdges.Write("ptHfBDTBinEdges");
    bdtCuts.Write("bdtCutValues");

    // Return to root directory
    fOutput->cd();
    TVectorD vecPtHFEff(binning.ptHFEfficiencyBinEdges_particle.size());
    for (size_t i = 0; i < binning.ptHFEfficiencyBinEdges_particle.size(); ++i) {
        vecPtHFEff[i] = binning.ptHFEfficiencyBinEdges_particle[i];
    }
    vecPtHFEff.Write("ptHFEfficiencyBinEdges");

    // Return to root directory
    fOutput->cd();
    TParameter<bool> useEmmaYeatsBins("useEmmaYeatsBins", binning.useEmmaYeatsBins);
    useEmmaYeatsBins.Write();

    // Return to root directory
    fOutput->cd();

    // Store mass range configuration
    fOutput->mkdir("massBins");
    fOutput->cd("massBins");
    

    TVectorD vMassBinDensity(1);
    vMassBinDensity[0] = binning.massBinDensity;
    vMassBinDensity.Write("massBinDensity");

    TVectorD vMinMass(binning.minMass.size());
    for (size_t i = 0; i < binning.minMass.size(); ++i) {
        vMinMass[i] = binning.minMass[i];
    }
    vMinMass.Write("minMass");

    TVectorD vMaxMass(binning.maxMass.size());
    for (size_t i = 0; i < binning.maxMass.size(); ++i) {
        vMaxMass[i] = binning.maxMass[i];
    }
    vMaxMass.Write("maxMass");

    // Return to root directory
    fOutput->cd();

    // Store data period used and local storage address
    fOutput->mkdir("DataPeriod");
    fOutput->cd("DataPeriod");
    TObjString(binning.dataPeriod).Write("dataPeriod");
    fOutput->mkdir("DataPeriod/DATA");
    fOutput->cd("DataPeriod/DATA");
    TObjString(binning.inputDATA.first).Write("name");
    TObjString(binning.inputDATA.second).Write("path");
    fOutput->cd("DataPeriod");
    fOutput->mkdir("DataPeriod/MC");
    fOutput->cd("DataPeriod/MC");
    TObjString(binning.inputMC.first).Write("name");
    TObjString(binning.inputMC.second).Write("path");

    // Return to root directory
    fOutput->cd();
}
BinningStruct retrieveBinningFromFile(TFile* fInput) {
    
    // Create struct to hold all binning information
    BinningStruct binning;

    //
    // Load detector level binning
    //
    TVectorD* vec = nullptr;
    vec = (TVectorD*)fInput->Get("axes/ptjetBinEdges_detector");
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", "axes/ptjetBinEdges_detector"));
    }
    binning.ptjetBinEdges_detector = std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());
    vec = (TVectorD*)fInput->Get("axes/deltaRBinEdges_detector");
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", "axes/deltaRBinEdges_detector"));
    }
    binning.deltaRBinEdges_detector = std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());
    vec = (TVectorD*)fInput->Get("axes/ptHFBinEdges_detector");
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", "axes/ptHFBinEdges_detector"));
    }
    binning.ptHFBinEdges_detector = std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());
    
    //
    // Load particle level binning
    //
    vec = (TVectorD*)fInput->Get("axes/ptjetBinEdges_particle");
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", "axes/ptjetBinEdges_particle"));
    }
    binning.ptjetBinEdges_particle = std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());
    vec = (TVectorD*)fInput->Get("axes/deltaRBinEdges_particle");
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", "axes/deltaRBinEdges_particle"));
    }
    binning.deltaRBinEdges_particle = std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());
    vec = (TVectorD*)fInput->Get("axes/ptHFBinEdges_particle");
    if (!vec) {
        throw std::runtime_error(Form("Could not find TVectorD at '%s'", "axes/ptHFBinEdges_particle"));
    }
    binning.ptHFBinEdges_particle = std::vector<double>(vec->GetMatrixArray(), vec->GetMatrixArray() + vec->GetNoElements());

    //
    // --- Load BDT cut values
    //
    fInput->cd(); // return to root directory before accessing bdt directory
    TVectorD* vecPt = (TVectorD*)fInput->Get("bdt/ptHfBDTBinEdges");
    TVectorD* vecCut = (TVectorD*)fInput->Get("bdt/bdtCutValues");
    if (!vecPt || !vecCut) {
        throw std::runtime_error("Could not find BDT cut vectors in file");
    }
    if (vecPt->GetNoElements() != vecCut->GetNoElements()) {
        throw std::runtime_error("BDT pT bins and cut vectors have different sizes");
    }
    
    binning.bdtPtCuts.clear();
    binning.ptHfBfDTBinEdges.clear();
    for (int i = 0; i < vecPt->GetNoElements(); ++i) {
        binning.bdtPtCuts.emplace_back((*vecPt)[i], (*vecCut)[i]);
        binning.ptHfBfDTBinEdges.emplace_back((*vecPt)[i]);
    }

    //
    // --- Load efficiency bin edges, which are the same as the BDT cut pT,HF bin edges, except for the last one which is the upper edge of the last BDT interval
    //
    TVectorD* vecPtHFEff = (TVectorD*)fInput->Get("ptHFEfficiencyBinEdges");
    for (int i = 0; i < vecPtHFEff->GetNoElements(); ++i) {
        binning.ptHFEfficiencyBinEdges_particle.emplace_back((*vecPtHFEff)[i]);
    }
    binning.ptHFEfficiencyBinEdges_detector = binning.ptHFEfficiencyBinEdges_particle;

    // Retrieve boolean flag
    TParameter<bool>* fileUseEmmaYeatsBins = (TParameter<bool>*)fInput->Get("useEmmaYeatsBins");
    if (fileUseEmmaYeatsBins) {
        binning.useEmmaYeatsBins = fileUseEmmaYeatsBins->GetVal();
    } else {
        std::cerr << "Warning: 'useEmmaYeatsBins' boolean flag not found in file, setting to false" << std::endl;
        binning.useEmmaYeatsBins = false;
    }

    //
    // --- Retrieve mass range configuration
    //
    TVectorD* vMassBinDensity = (TVectorD*)fInput->Get("massBins/massBinDensity");
    if (vMassBinDensity) binning.massBinDensity = (*vMassBinDensity)[0];

    TVectorD* vMinMass = (TVectorD*)fInput->Get("massBins/minMass");
    if (vMinMass) {
        binning.minMass.resize(vMinMass->GetNrows());
        for (int i = 0; i < vMinMass->GetNrows(); ++i) {
            binning.minMass[i] = (*vMinMass)[i];
        }
    }

    TVectorD* vMaxMass = (TVectorD*)fInput->Get("massBins/maxMass");
    if (vMaxMass) {
        binning.maxMass.resize(vMaxMass->GetNrows());
        for (int i = 0; i < vMaxMass->GetNrows(); ++i) {
            binning.maxMass[i] = (*vMaxMass)[i];
        }
    }

    //
    // --- Load data period and path
    //
    TObjString* objDataPeriod = (TObjString*)fInput->Get("DataPeriod/dataPeriod");
    binning.dataPeriod = objDataPeriod->GetString();

    TObjString *objName = (TObjString*)fInput->Get("DataPeriod/DATA/name");
    TObjString *objPath = (TObjString*)fInput->Get("DataPeriod/DATA/path");
    binning.inputDATA.first = objName->GetString();
    binning.inputDATA.second = objPath->GetString();

    TObjString *objMCName = (TObjString*)fInput->Get("DataPeriod/MC/name");
    TObjString *objMCPath = (TObjString*)fInput->Get("DataPeriod/MC/path");
    binning.inputMC.first = objMCName->GetString();
    binning.inputMC.second = objMCPath->GetString();

    return binning;
}
/*___________________________________________________Binning information (end)______________________________________________________________________________________________*/

// Check for discontinuities in the histogram
// ToDo: include options for
// - number of bins defining the discontinuity (e.g., 2 empty bins surrounded by 2 filled bins)
// - region of the histogram to check (e.g., only a number of sigmas around the mean, or the entire histogram)
bool checkHistoDiscontinuity(const TH1D* histogram) {
    for (int iBin = 1; iBin < histogram->GetNbinsX() - 1; ++iBin) {
        double countsCurrentBin = histogram->GetBinContent(iBin + 1);
        double countsNextBin = histogram->GetBinContent(iBin + 2);
        double countsNextNextBin = histogram->GetBinContent(iBin + 3);
        if (countsNextBin == 0 && countsCurrentBin > 0 && countsNextNextBin > 0) {
            return true; // Discontinuity found
        }
    }
    return false;
}
/*___________________________________________________Background subtraction (start)______________________________________________________________________________________*/
// Define the enum class with descriptive names
enum class FitModelType {
    StandardSideBand,               // Standard side-band subtraction method
    FullPowerLaw,                   // Signal + Reflections + power law Background,
    FullPoly2,                      // Signal + Reflections + 2nd order polynominal Background,
    FullSingleGaussian,             // Signal as single Gaussian + Reflections + power law background,
    SignalReflectionsOnly,          // Signal + Reflections only
    SignalOnly,                     // Only Signal
    ReflectionsOnly,                // Only Reflections
    DoubleCrystalBallOnly           // Signal as double Crystal Ball
};
// Check if histogram should be erased before storing (in case the fit failed)
bool eraseHistogram(std::vector<bool>& workingFits, const size_t& histoIndex) {
    
    // --- Find largest contiguous block of "true"
    size_t bestStart = 0, bestEnd = 0;
    size_t maxLength = 0;

    for (size_t i = 0; i < workingFits.size(); ++i) {
        if (workingFits[i]) {
            size_t j = i;

            while (j < workingFits.size() && workingFits[j]) {
                ++j;
            }

            size_t length = j - i;
            // Prioritize longer blocks, and in case of ties, the one starting at a higher index
            if (length > maxLength || (length == maxLength && i > bestStart)) {
                maxLength = length;
                bestStart = i;
                bestEnd = j - 1;
            }

            i = j; // skip checked region
        }
    }

    // --- If no valid block exists → erase everything
    if (maxLength == 0) {
        return true;
    }

    // --- Keep only histograms inside the best block

    bool shouldErase = !((histoIndex >= bestStart) && (histoIndex <= bestEnd));
    // Make sure to mark the workingFits vector
    if (shouldErase) {
        workingFits[histoIndex] = false;
    }
    
    return shouldErase;
}
// Emma's work applied specific cuts to certain pT,jet bins
bool passEmmaCut(double jetPt, double hfPt) {
    
    // Define bins: {jetPt_min, jetPt_max, hfPt_min, hfPt_max}
    const std::vector<std::tuple<double,double,double,double>> cuts = {
        {5., 7., 2., 7.},
        {7., 10., 3., 10.},
        {10., 20., 5., 20.},
        {20., 50., 12., 20.},
        // {5., 50., 1., 36.} // allow full range for the inclusive distribution (5 < jetPt < 50)
    };

    for (const auto& [jetMin, jetMax, hfMin, hfMax] : cuts) {
        if (jetPt >= jetMin && jetPt < jetMax) {
            return (hfPt >= hfMin) && (hfPt < hfMax);
        }
    }

    return false; // outside defined ranges → reject
}
bool passChrisCut(double jetPt, double hfPt) {
    
    // Define bins: {jetPt_min, jetPt_max, hfPt_min, hfPt_max}
    const std::vector<std::tuple<double,double,double,double>> cuts = {
        {5., 7., 1., 7.},
        {7., 10., 1., 10.},
        {10., 16., 1., 16.},
        {16., 36., 2., 36.},
        {36., 50., 12., 36.},
        {5., 50., 1., 36.} // allow full range for the inclusive distribution (5 < jetPt < 50)
    };

    for (const auto& [jetMin, jetMax, hfMin, hfMax] : cuts) {
        if (jetPt >= jetMin && jetPt < jetMax) {
            return (hfPt >= hfMin) && (hfPt < hfMax);
        }
    }

    return false; // outside defined ranges → reject
}
/*___________________________________________________Background subtraction (end)______________________________________________________________________________________________*/

/*___________________________________________________Folding/Unfolding (start)______________________________________________________________________________________*/
// Multiply hTruth and response matrix, The result will the the folded histogram
template<typename T>
T manualFolding(RooUnfoldResponse response, T hTruth, T hMeasured, TString name = "hFolded") {

    // Check if T is TH1 or TH2 or TH3
    if constexpr (std::is_same_v<T, TH1D*>) {
        TH1D* hFolded = (TH1D*)hMeasured->Clone(name);
        hFolded->Reset();
        hFolded->Sumw2();

        int nBinsXMeasured = hFolded->GetNbinsX();
        int nBinsXTruth = hTruth->GetNbinsX();

        for (int iMeasured = 0; iMeasured < nBinsXMeasured; iMeasured++) {
            double foldedValue = 0;
            double foldedError2 = 0;

            for (int iTruth = 0; iTruth < nBinsXTruth; iTruth++) {
                double truthValue = hTruth->GetBinContent(iTruth + 1);
                double responseValue = response(iMeasured, iTruth);
                
                foldedValue += truthValue * responseValue;
                foldedError2 += std::pow(hTruth->GetBinError(iTruth + 1), 2) * std::pow(responseValue, 2);
            }
            hFolded->SetBinContent(iMeasured + 1, foldedValue);
            hFolded->SetBinError(iMeasured + 1, std::sqrt(foldedError2));
        }
        std::cout << "Manual 1D folding performed." << std::endl;
        return hFolded;
    } else if constexpr (std::is_same_v<T, TH2D*>) {
        // Create empty histogram for the folded data
        TH2D* hFolded = (TH2D*)hMeasured->Clone(name);
        hFolded->Reset();
        hFolded->Sumw2();

        // Get the number of bins in measured and truth histograms
        int nBinsXMeasured = hFolded->GetNbinsX();
        int nBinsYMeasured = hFolded->GetNbinsY();
        int nBinsXTruth = hTruth->GetNbinsX();
        int nBinsYTruth = hTruth->GetNbinsY();
        
        // Debug: print a few values from the response matrix
        bool debug = false;
        if (debug) {
            std::cout << "Measured histogram: " << nBinsXMeasured << " x " << nBinsYMeasured << std::endl;
            // std::cout << "Response matrix dimensions: " << response.GetNbinsMeasured() << " x " << response.GetNbinsTruth() << std::endl;// only present on newer versions on the RooUnfold package
            const TH2* hResp = response.Hresponse();
            std::cout << "Response matrix dimensions: " << hResp->GetNbinsX() << " x " << hResp->GetNbinsY() << std::endl;
        }

        // loop through detector level bins
        for (int iMeasured = 0; iMeasured < nBinsXMeasured; iMeasured++) {
            for (int jMeasured = 0; jMeasured < nBinsYMeasured; jMeasured++) {
                double foldedValue = 0;
                double foldedError2 = 0;

                // obtaining flattened 1D index through row-major ordering
                int index_x_measured = iMeasured + nBinsXMeasured*jMeasured;

                // calculating element iMeasured,jMeasured of folded 2D matrix
                for (int iTruth = 0; iTruth < nBinsXTruth; iTruth++) {
                    for (int jTruth = 0; jTruth < nBinsYTruth; jTruth++) {
                        // obtaining flattened 1D index through row-major ordering
                        int index_x_truth = iTruth + nBinsXTruth*jTruth;
                        // calculating matrix element product
                        double truthValue = hTruth->GetBinContent(iTruth + 1,jTruth + 1);
                        double responseValue = response(index_x_measured, index_x_truth);
                        foldedValue += truthValue*responseValue;
                        foldedError2 += std::pow(hTruth->GetBinError(iTruth + 1,jTruth + 1),2) * std::pow(response(index_x_measured, index_x_truth),2);
                    }
                }
                hFolded->SetBinContent(iMeasured + 1, jMeasured + 1, foldedValue);
                hFolded->SetBinError(iMeasured + 1, jMeasured + 1, std::sqrt(foldedError2));
            }
        }
        
        std::cout << "Manual 2D folding performed." << std::endl;

        return hFolded;
    }
    else if constexpr (std::is_same_v<T, TH3D*>) {
        // Create empty histogram for the folded data
        TH3D* hFolded = (TH3D*)hMeasured->Clone(name);
        hFolded->Reset();
        hFolded->Sumw2();

        // Get the number of bins in measured and truth histograms
        int nBinsXMeasured = hFolded->GetNbinsX();
        int nBinsYMeasured = hFolded->GetNbinsY();
        int nBinsZMeasured = hFolded->GetNbinsZ();
        int nBinsXTruth = hTruth->GetNbinsX();
        int nBinsYTruth = hTruth->GetNbinsY();
        int nBinsZTruth = hTruth->GetNbinsZ();

        // Debug: print a few values from the response matrix
        bool debug = false;
        if (debug) {
            // std::cout << "Measured histogram: " << nBinsXMeasured << " x " << nBinsYMeasured << " x " << nBinsZMeasured << std::endl;
            // std::cout << "Response matrix dimensions: " << response.GetNbinsMeasured() << " x " << response.GetNbinsTruth() << std::endl;
            const TH2* hResp = response.Hresponse();
            std::cout << "Response matrix dimensions: " << hResp->GetNbinsX() << " x " << hResp->GetNbinsY() << std::endl;

        }

        // loop through detector level bins
        for (int iMeasured = 0; iMeasured < nBinsXMeasured; iMeasured++) {
            for (int jMeasured = 0; jMeasured < nBinsYMeasured; jMeasured++) {
                for (int kMeasured = 0; kMeasured < nBinsZMeasured; kMeasured++) {
                    double foldedValue = 0;
                    double foldedError2 = 0;

                    // obtaining flattened 1D index through row-major ordering
                    int index_x_measured = iMeasured + (nBinsXMeasured * jMeasured) + (nBinsXMeasured * nBinsYMeasured * kMeasured);

                    // calculating element iMeasured,jMeasured of folded 2D matrix
                    for (int iTruth = 0; iTruth < nBinsXTruth; iTruth++) {
                        for (int jTruth = 0; jTruth < nBinsYTruth; jTruth++) {
                            for (int kTruth = 0; kTruth < nBinsZTruth; kTruth++) {
                                // obtaining flattened 1D index through row-major ordering
                                int index_x_truth = iTruth + (nBinsXTruth * jTruth) + (nBinsXTruth * nBinsYTruth * kTruth);
                                // calculating matrix element product
                                double truthValue = hTruth->GetBinContent(iTruth + 1,jTruth + 1, kTruth + 1);
                                double responseValue = response(index_x_measured, index_x_truth);
                                foldedValue += truthValue*responseValue;
                                foldedError2 += std::pow(hTruth->GetBinError(iTruth + 1,jTruth + 1, kTruth + 1),2) * std::pow(response(index_x_measured, index_x_truth),2);
                            }
                        }
                    }
                    hFolded->SetBinContent(iMeasured + 1, jMeasured + 1, kMeasured + 1, foldedValue);
                    hFolded->SetBinError(iMeasured + 1, jMeasured + 1, kMeasured + 1, std::sqrt(foldedError2));
                }
            }
        }
        
        std::cout << "Manual 3D folding performed." << std::endl;

        return hFolded;
    } else {
        static_assert(sizeof(T) == 0, "Unsupported histogram type! Only TH1D*, TH2D*, and TH3D* are accepted.");
    }
}
/*___________________________________________________Folding/Unfolding (end)______________________________________________________________________________________*/

/*___________________________________________________Feed-down (end)______________________________________________________________________________________*/
void scale3DByEfficiency(TH3D* hInput, TH1D* hEfficiency, TString operation = "direct") {

    // Correct by the run 3 style detector level selection efficiency
    for (size_t iXBin = 1; iXBin <= hInput->GetNbinsX(); iXBin++) {                   // x-axis = DeltaR
        for (size_t iYBin = 1; iYBin <= hInput->GetNbinsY(); iYBin++) {               // y-axis = pT,jet
            for (size_t iZBin = 1; iZBin <= hInput->GetNbinsZ(); iZBin++) {           // z-axis = pT,HF

                // Calculate efficiency
                double binCenter = 0.5 * (hInput->GetZaxis()->GetBinLowEdge(iZBin) + hInput->GetZaxis()->GetBinUpEdge(iZBin)); // Use bin center position
                int efficiencyBin = hEfficiency->FindBin(binCenter);
                double efficiency = hEfficiency->GetBinContent(efficiencyBin);
                double efficiencyError = hEfficiency->GetBinError(efficiencyBin);
                if (!std::isfinite(efficiency) || !std::isfinite(efficiencyError) || (efficiency <= 0.)) {
                    std::cout << "Warning: efficiency of eff=" << efficiency << " found!" << std::endl;
                }

                // Calculate scale factor
                double scaleFactor = 0.;
                double scaleFactorError = 0.;
                if (operation == "direct") {
                    scaleFactor = efficiency;
                    scaleFactorError = efficiencyError;
                } else if (operation == "inverse") {
                    scaleFactor = 1. / efficiency;
                    scaleFactorError = efficiencyError / std::pow(efficiency,2); // propagate inverse error
                }
                if (!std::isfinite(scaleFactor) || !std::isfinite(scaleFactorError) || (scaleFactor <= 0.)) {
                    std::cout << "Warning: scaleFactor of " << scaleFactor << " found!" << std::endl;
                }

                // Get old content
                double content = hInput->GetBinContent(iXBin, iYBin, iZBin);
                double error = hInput->GetBinError(iXBin, iYBin, iZBin);
                
                if (!std::isfinite(scaleFactor) || !std::isfinite(scaleFactorError) || (scaleFactor <= 0.)) { // avoid (content / 0.)
                    hInput->SetBinContent(iXBin, iYBin, iZBin, 0.);
                    hInput->SetBinError(iXBin, iYBin, iZBin, 0.);
                    continue;
                } else if (!std::isfinite(content) || !std::isfinite(error)) { // avoid (error/0.)
                    hInput->SetBinContent(iXBin, iYBin, iZBin, 0.);
                    hInput->SetBinError(iXBin, iYBin, iZBin, 0.);
                } else if (content <= 0.) { // make sure the error is also reset to zero and not propagated on later steps
                    hInput->SetBinContent(iXBin, iYBin, iZBin, 0.);
                    hInput->SetBinError(iXBin, iYBin, iZBin, 0.);
                    continue;
                } else {
                    // Calculate new error (using old content): propagate product formula
                    error = (content * scaleFactor) * std::sqrt(std::pow(error/content,2) + std::pow(scaleFactorError / scaleFactor,2));
                    // Calculate new content
                    content = content * scaleFactor;
                    
                    // Update corrected values
                    hInput->SetBinContent(iXBin, iYBin, iZBin, content);
                    hInput->SetBinError(iXBin, iYBin, iZBin, error);
                }
            }
        }
    }
}
/*___________________________________________________Feed-down (end)______________________________________________________________________________________*/
/*___________________________________________________Debugging (start)______________________________________________________________________________________*/
bool usingEmmasBinning(TH1D* hIsEmmaYeatsBinning) {
    if (hIsEmmaYeatsBinning->GetBinContent(1) > 0.) {
        return false; // using standard binning
    } else if (hIsEmmaYeatsBinning->GetBinContent(2) > 0.) {
        return true; // using Emma Yeats binning
    }
    return false; // default case
}
/*___________________________________________________Debugging (end)______________________________________________________________________________________*/
