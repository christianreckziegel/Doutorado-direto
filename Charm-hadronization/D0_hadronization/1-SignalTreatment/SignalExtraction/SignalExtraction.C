/**
 * D0 meson analysis
 * @file SignalExtraction.C
 * @author Christian Reckziegel
 * @brief Macro for obtaining the fit parameters, integrals and reflection scaling parameter for each invariant mass histogram fit
 * Date: November 2026
**/

#include "SignalExtraction.h"




//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

//-----------------------------------------------------------------------------Main workflow functions---------------------------------------------------------------------------------------------------------


void SaveData() {
    //
}
//-----------------------------------------------------------------------------Multiple jet pT intervals---------------------------------------------------------------------------------------------------------
void JetPtIterator(std::vector<std::pair<SignalExtractionData*, SignalExtractionData*>>& jetPtContainer, const double jetptMin, const double jetptMax, const BinningStruct& binning) {
    std::cout << "============================================= " << jetptMin << " GeV/c < pT,jet < " << jetptMax << " GeV/c =============================================" << std::endl;

    // Opening MC file
    // TFile* fInputFile = new TFile("../../" + binning.inputMC.second + "/AO2D_mergedDFs.root","read");  // 671273=matched MC
    TFile* fMCInputFile = new TFile("../../Data/MonteCarlo/Train_777672/AO2D_mergedDFs.root","read");       // 777672=correlated background
    if (!fMCInputFile || fMCInputFile->IsZombie()) {
        std::cerr << "Error: Unable to open the input ROOT file." << std::endl;
    }
    
    // --- Create MC template histograms
    SignalExtractionData* mcContainer = new SignalExtractionData();

    // Create multiple histograms
    mcContainer->histogramsGroup = createHistograms(binning, jetptMin, jetptMax, "MC");

    // Fill MC histograms
    fillInvMassHistograms(fMCInputFile, mcContainer->histogramsGroup, jetptMin, jetptMax, binning, "MC");

    // Perform MC fits
    FitModelType modelToUse = FitModelType::DoubleCrystalBallOnly;
    mcContainer->fitsGroup = performMCFits(mcContainer->histogramsGroup, jetptMin, jetptMax, binning, modelToUse);

    // Opening DATA file
    TFile* fDATAInputFile = new TFile("../../" + binning.inputDATA.second + "/AO2D_mergedDFs.root","read");
    if (!fDATAInputFile || fDATAInputFile->IsZombie()) {
        std::cerr << "Error: Unable to open the input ROOT file." << std::endl;
    }
    // --- Create DATA histograms
    SignalExtractionData* dataContainer = new SignalExtractionData();
    dataContainer->histogramsGroup = createHistograms(binning, jetptMin, jetptMax, "DATA");
    
    // Fill DATA histograms
    fillInvMassHistograms(fDATAInputFile, dataContainer->histogramsGroup, jetptMin, jetptMax, binning, "DATA");

    // Perform DATA fits
    modelToUse = FitModelType::FullPowerLaw;
    dataContainer->fitsGroup = performDATAFits(mcContainer->histogramsGroup, mcContainer->fitsGroup, dataContainer->histogramsGroup, jetptMin, jetptMax, binning, modelToUse);
    
    // Extract signal
    ExtractSignal(dataContainer->histogramsGroup, dataContainer->fitsGroup, jetptMin, jetptMax, binning, modelToUse);

    // Overall container for objects of this current jet pT bin
    jetPtContainer.emplace_back(std::make_pair(mcContainer, dataContainer));

    // Plot histograms
    PlotHistograms(jetPtContainer.back(), binning, jetptMin, jetptMax);
}

void SignalExtraction() {
    // Execution time calculation
    time_t start, end;
    time(&start); // initial instant of program execution
    
    // Select whether to use Emma Yeats reported analysis bins or not
    bool useEmmaYeatsBins = false;
    TString sEmmaBins;
    if (useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    // Select data period to retrieve the corresponding binning information and BDT score thresholds
    TString dataPeriod = "2023";
    // Open binning information file with optimal BDT score thresholds
    TFile* fBinning = new TFile("../BDTOptimization/binningInfo_" + dataPeriod + "_" + sEmmaBins + ".root", "read");
    if (!fBinning || fBinning->IsZombie()) {
        std::cerr << "Error: Unable to open the binning info ROOT file." << std::endl;
    }
    BinningStruct binning = retrieveBinningFromFile(fBinning);
    // Define mass range here — this is the ONLY place you need to change it
    binning.massBinDensity = 1. / 0.006; // = 6 MeV/c^2 per bin = 0.006 GeV/c^2 per bin
    std::cout << "ptHFBinEdges = [";
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_particle.size(); iHFPt++) {
        std::cout << binning.ptHFBinEdges_particle[iHFPt] << ((iHFPt < binning.ptHFBinEdges_particle.size() - 1) ? ",\t" : "]\n");
    }
    std::cout << "ptHFEfficiencyBinEdges = [";
    for (size_t iHFPt = 0; iHFPt < binning.ptHFEfficiencyBinEdges_particle.size(); iHFPt++) {
        std::cout << binning.ptHFEfficiencyBinEdges_particle[iHFPt] << ((iHFPt < binning.ptHFEfficiencyBinEdges_particle.size() - 1) ? ",\t" : "]\n");
    }

    // // Emma Yeats reported analysis bins: (no need for this, since the origin binning file is opened)
    // binning.useEmmaYeatsBins = useEmmaYeatsBins;
    // if (binning.useEmmaYeatsBins) {
    //     // pT,jet cuts
    //     binning.ptjetBinEdges_detector = {5., 7., 10., 20., 50.};
    //     binning.ptjetBinEdges_particle = binning.ptjetBinEdges_detector;
    //     // DeltaR bins
    //     binning.deltaRBinEdges_detector = {0., 0.01, 0.03, 0.05, 0.12, 0.2};
    //     binning.deltaRBinEdges_particle = binning.deltaRBinEdges_detector;
    // }

    // Changing binning configuration
    binning.minMass.assign(binning.ptHFBinEdges_detector.size() - 1, 1.72); // 1.72 = default, 1.65 as in D2H AN
    binning.minMass = {1.72, 1.71, 1.71, 1.71, 1.7, 1.69, 1.68, 1.67, 1.63, 1.62, 1.62}; // as from the D2H code
    binning.maxMass = {2.02, 2.03, 2.03, 2.04, 2.06, 2.07, 2.09, 2.12, 2.12, 2.14, 2.18}; // as from the D2H code
    binning.massBinDensity = 1. / 0.008; // = 8 MeV/c^2 per bin = 0.008 GeV/c^2 per bin

    // Container to store the histograms and fits for each pT,jet bin
    std::vector<std::pair<SignalExtractionData*, SignalExtractionData*>> jetPtContainer; // MC and DATA

    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1; iJetPt++) {
        
        // Apply side-band method to each pT,jet bin
        double jetptMin = binning.ptjetBinEdges_detector[iJetPt];
        double jetptMax = binning.ptjetBinEdges_detector[iJetPt+1];

        JetPtIterator(jetPtContainer, jetptMin, jetptMax, binning);
    }

    // Compute the entire range too
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    JetPtIterator(jetPtContainer, jetptMin, jetptMax, binning);

    // Create the TH3 distribution of the extracted signal (for all jet pT)
    TH3D* h_extracted_signal_3d = create3Distribution(jetPtContainer, jetptMin, jetptMax, binning);

    // Storing final histograms to output file
    SaveData(h_extracted_signal_3d, jetPtContainer, jetptMin, jetptMax, binning);

    // Also store separate binning file without mention to data period in order to automatize workflow
    TFile* fBinningNoPeriod = new TFile("binningInfo.root", "recreate");
    storeBinningInFile(fBinningNoPeriod, binning);
    fBinningNoPeriod->Close();
    fBinning->Close();

    time(&end); // end instant of program execution
    // Calculating total time taken by the program. 
    double time_taken = double(end - start); 
    cout << "Time taken by program is : " << fixed 
         << time_taken/60 << setprecision(5); 
    cout << " min " << endl;

    std::time_t now = std::time(nullptr);
    std::cout << "Finished at: " << std::ctime(&now);
}

int main(){
    SignalExtraction();
    return 0;
}



