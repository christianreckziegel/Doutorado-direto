/*
 *
 *
 * Macro for performing B feed-down subtraction 
 * and applying correction to BackgroundSubtraction.C
 * and SignalExtraction.C resulting distributions.
 * 
 * 
 * 
 * 
**/
#include "FeeddownModule.h"

void FeeddownModule() {
    // Execution time calculation
    time_t start, end;
    time(&start); // initial instant of program execution

    // Load binning from reflections file
    TFile* fBinning = new TFile(Form("../1-SignalTreatment/Reflections/binningInfo.root"),"read");
    if (!fBinning || fBinning->IsZombie()) {
        std::cerr << "Error: Unable to open the first ROOT binning info file." << std::endl;
    }
    BinningStruct binning = retrieveBinningFromFile(fBinning);
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    
    // Open files
    TFile* fEfficiency = new TFile(Form("../2-Efficiency/Outputs/efficiency_module_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"read");
    if (!fEfficiency || fEfficiency->IsZombie()) {
        std::cerr << "Error: Unable to open estimated selection efficiency ROOT file." << std::endl;
    }
    TFile* fPowhegNonPrompt = new TFile("../Data/MonteCarlo/POWHEG/OldRun2/trees_powheg_fd_central.root","read");
    if (!fPowhegNonPrompt || fPowhegNonPrompt->IsZombie()) {
        std::cerr << "Error: Unable to open POWHEG non-prompt data ROOT file." << std::endl;
    }
    // TFile* fSimulatedMCMatched = new TFile("../" + binning.inputMC.second + "/AO2D_mergedDFs.root","read");
    TFile* fSimulatedMCMatched = new TFile("../Data/MonteCarlo/Train_779118/AO2D_mergedDFs.root","read");       // 777672=correlated background
    if (!fSimulatedMCMatched || fSimulatedMCMatched->IsZombie()) {
        std::cerr << "Error: Unable to open simulated MC matched data ROOT file." << std::endl;
    }
    TFile* fDataLumi = new TFile("../" + binning.inputDATA.second + "/AnalysisResults_merged.root","read"); // previously: "AO2D_mergedDFs"
    if (!fDataLumi || fDataLumi->IsZombie()) {
        std::cerr << "Error: Unable to open luminosity data ROOT file." << std::endl;
    } else {
        std::cout << "Luminosity file " << fDataLumi->GetName() << " opened successfully." << std::endl;
    }
    
    // Instantiate all histograms and structs
    FeedDownData dataContainer = createHistograms(binning);
    
    // Use custom BDT cuts (not the optimized ones) for comparison with colleague's measurements: Vit's background cut
    const std::vector<std::pair<double,double>> customBdtCuts = {{1, 0.02}, {2, 0.02}, {3, 0.02}, {4, 0.05}, {5, 0.06}, {6, 0.08}, {7, 0.08}, {8, 0.10}, {10, 0.10}, {12, 0.20}, {16, 0.25}, {50, -1}};

    // Fill histograms and fetch selection efficiencies
    fillHistograms(fEfficiency, fPowhegNonPrompt, fSimulatedMCMatched, dataContainer, jetptMin, jetptMax, binning);
    
    // Calculate the kinematic efficiencies and fetch the luminosities
    calculateKinEffAndLuminosities(fPowhegNonPrompt, fDataLumi, dataContainer);

    // Create proportional estimate of non-prompt distribution
    smearGeneratorData(dataContainer);

    // Subtract non-prompt contribution
    subtractNonprompts(dataContainer, binning);

    // Plot histograms
    plotHistograms(dataContainer, jetptMin, jetptMax, binning);

    // Store output to .root file
    saveData(dataContainer, jetptMin, jetptMax, binning);

    time(&end); // end instant of program execution
    
    // Calculating total time taken by the program. 
    double time_taken = double(end - start); 
    std::cout << "Time taken by program is : " << fixed << time_taken/60 << setprecision(5) << " min " << std::endl; 

    std::time_t now = std::time(nullptr);
    std::cout << "Finished at: " << std::ctime(&now);
}
int main() {
    FeeddownModule();
    return 0;
}
