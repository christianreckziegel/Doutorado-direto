/**
 * Calculates
 * - run 2 style efficiency
 * - run 3 style efficiency
 *   (i) particle level
 *   (ii) detector level: requires folding of denominator using pT,HF smearing
 **/
#include "EfficiencyModule.h"

void EfficiencyModule() {

    // Execution time calculation
    time_t start, end;
    time(&start); // initial instant of program execution

    // Load binning file
    TFile* fBinning = new TFile(Form("../1-SignalTreatment/Reflections/binningInfo.root"),"read");
    if (!fBinning || fBinning->IsZombie()) {
        std::cerr << "Error: Unable to open the first ROOT binning info file." << std::endl;
    }
    // Load binning from background subtracted file
    BinningStruct binning = retrieveBinningFromFile(fBinning);
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    // binning.ptHFEfficiencyBinEdges_detector = {1., 2., 3., 4., 5., 6., 7., 8., 10., 12., 16., 50.};
    // binning.ptHFEfficiencyBinEdges_particle = {1., 2., 3., 4., 5., 6., 7., 8., 10., 12., 16., 50.};
    std::cout << "Christian's optimized cuts:" << std::endl;
    printBDTCuts(binning.bdtPtCuts);
    // Open MC dataset
    // TFile* fSimulated = new TFile("../" + binning.inputMC.second + "/AO2D_mergedDFs.root","read","read");
    TFile* fSimulated = new TFile("../Data/MonteCarlo/Train_779118/AO2D_mergedDFs.root","read");       // 777672=correlated background
    if (!fSimulated || fSimulated->IsZombie()) {
        std::cerr << "Error: Unable to open full (not matched) simulated data ROOT file." << std::endl;
    }
    // Open DATA dataset
    TFile* fMeasured = new TFile(Form("../1-SignalTreatment/SideBand/Outputs/backSub_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"read"); // existing file
    if (!fMeasured || fMeasured->IsZombie()) {
        std::cerr << "Error: Unable to open the output ROOT file." << std::endl;
    }
    
    // Create histograms and response matrix
    EfficiencyContainer dataContainer = createHistograms(binning);

    // Use custom BDT cuts (not the optimized ones) for comparison with colleague's measurements: Vit's background cut
    const std::vector<std::pair<double,double>> customBdtCuts = {{1, 0.02}, {2, 0.02}, {3, 0.02}, {4, 0.05}, {5, 0.06}, {6, 0.08}, {7, 0.08}, {8, 0.10}, {10, 0.10}, {12, 0.20}, {16, 0.25}, {50, -1}};
    std::cout << "Vit's optimized cuts:" << std::endl;
    printBDTCuts(customBdtCuts);
    // Pass 1: Run 2 + Run 3 particle-level num/den
    fillSelectionEfficiencies(fSimulated, dataContainer, binning); //, customBdtCuts);

    // Ratios -> needed as response weights
    computeSelectionEfficiencies(dataContainer);

    // Pass 2: weighted (by efficiency run 2 style) response + kinematic effs
    fillResponseAndKinematics(fSimulated, dataContainer, binning); //, customBdtCuts);

    // Fold the MCP denominator into MCD and calculate the run 3 style detector level efficiency
    foldDenominators(dataContainer);
    
    // Perform correction to background subtracted DATA histogram
    correctData(fMeasured, dataContainer, binning);
    
    // Plot distributions on a PDF file
    plotHistograms(dataContainer, binning);

    // Save data to .root file
    SaveData(dataContainer, binning, jetptMin, jetptMax);

    // Calculating total time taken by the program. 
    double time_taken = double(end - start); 
    std::cout << "Time taken by program is : " << fixed 
              << time_taken/60 << setprecision(5) 
              << " min " << endl;
    std::time_t now = std::time(nullptr);
    std::cout << "Finished at: " << std::ctime(&now);
}

int main() {
    EfficiencyModule();
    return 0;
}
