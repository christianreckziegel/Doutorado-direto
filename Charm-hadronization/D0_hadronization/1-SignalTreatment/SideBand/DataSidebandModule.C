/**
 * D0 meson analysis
 * @file DataSidebandModule.C
 * @brief Background subtraction using sideband method
 * Input: 
 * Outputs: 
 * 
 * 
 * 
 * @author: Christian Reckziegel
 * Date: November 2026
 */

//#include "../../commonUtilities.h"
#include "../Reflections/MCTemplatesModule.h"
#include "DataSidebandModule.h"

void aggregateTH3Distribution(MCTemplateHistograms& histogramsGroup, TH3D* h_delta_r_3d, const double jetptMin, const double jetptMax, const BinningStruct& binning) {
    // Find the Z bin number corresponding to the jet pT window
    size_t iYBin = h_delta_r_3d->GetYaxis()->FindBin(0.5 * (jetptMin + jetptMax));  // y-axis = pT,jet; use bin center when finding it
    for (size_t iZBin = 1; iZBin <= h_delta_r_3d->GetNbinsZ(); iZBin++) {           // z-axis = pT,HF
        for (size_t iXBin = 1; iXBin <= h_delta_r_3d->GetNbinsX(); iXBin++) {       // x-axis = DeltaR
            size_t iHFPt = iZBin - 1;
            double content = histogramsGroup.h_delta_r[iHFPt] ? histogramsGroup.h_delta_r[iHFPt]->GetBinContent(iXBin) : 0.;
            double error = histogramsGroup.h_delta_r[iHFPt] ? histogramsGroup.h_delta_r[iHFPt]->GetBinError(iXBin) : 0.;
            h_delta_r_3d->SetBinContent(iXBin, iYBin, iZBin, content);
            h_delta_r_3d->SetBinError(iXBin, iYBin, iZBin, error);
        }
    }
}
void JetPtIterator(TFile* fInputFile, std::vector<MCTemplatesData*>& jetPtContainer, const double jetptMin, const double jetptMax, const BinningStruct& binning,
                   const FitModelType& modelToUse, const double& signalSigmas, const double& sidebandSigmas, const double& startSideband,
                   TH3D* h_delta_r_3d = nullptr) {
    std::cout << "============================================= " << jetptMin << " GeV/c < pT,jet < " << jetptMax << " GeV/c =============================================" << std::endl;

    // Opening template file
    TFile* fMCTemplates = new TFile(Form("../Reflections/Outputs/mc_templates_%.0f_to_%.0fGeV_" + binning.dataPeriod + ".root",jetptMin,jetptMax),"read");
    if (!fMCTemplates || fMCTemplates->IsZombie()) {
        std::cerr << "Error: Unable to open the ROOT reflections file." << std::endl;
    }

    // Overall container for objects of this current jet pT bin
    jetPtContainer.emplace_back(new MCTemplatesData());

    // Create multiple histograms
    bool isMonteCarlo = false; // should be called for DATA instead of MC
    TString typeOfData = "DATA";
    jetPtContainer.back()->histograms = createHistograms(binning, jetptMin, jetptMax, typeOfData);

    // Fill histograms
    fillInvMassHistograms(fInputFile, jetPtContainer.back()->histograms, jetptMin, jetptMax, binning, typeOfData);

    // Perform fits
    jetPtContainer.back()->fits = performDATAFits(jetPtContainer.back()->histograms, jetptMin, jetptMax, binning, modelToUse, fMCTemplates);

    // Subtract side-band from signal
    subtractSidebands(jetPtContainer.back()->histograms, jetPtContainer.back()->fits, jetptMin, jetptMax, binning, signalSigmas, sidebandSigmas, startSideband);

    // Add extracted signal to the final 3D distribution
    if (h_delta_r_3d) {
        aggregateTH3Distribution(jetPtContainer.back()->histograms, h_delta_r_3d, jetptMin, jetptMax, binning);
    }

    // Plot histograms
    PlotHistograms(jetPtContainer.back(), binning, jetptMin, jetptMax);

    // Storing final histograms to output file
    SaveData(jetPtContainer.back()->histograms, binning, jetptMin, jetptMax);
}

void DataSidebandModule() {
    
    // Execution time calculation
    time_t start, end;
    time(&start); // initial instant of program execution

    // Opening binning file
    TFile* fBinning = new TFile(Form("../Reflections/binningInfo.root"),"read");
    if (!fBinning || fBinning->IsZombie()) {
        std::cerr << "Error: Unable to open the first ROOT binning info file." << std::endl;
    }
    // Load binning from reflections file
    BinningStruct binning = retrieveBinningFromFile(fBinning);
    // Opening data file
    TFile* fInputFile = new TFile("../../" + binning.inputDATA.second + "/AO2D_mergedDFs.root","read");
    if (!fInputFile || fInputFile->IsZombie()) {
        std::cerr << "Error: Unable to open the ROOT data file." << std::endl;
    }
    // Opening template file
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    TFile* fMCTemplates = new TFile(Form("../Reflections/Outputs/mc_templates_%.0f_to_%.0fGeV_" + binning.dataPeriod + ".root",jetptMin,jetptMax),"read");
    if (!fMCTemplates || fMCTemplates->IsZombie()) {
        std::cerr << "Error: Unable to open the ROOT MC templates file." << std::endl;
    }

    
    // Anchored MC
    binning.inputMC.first = "HF_LHC24h1c_All_D0"; // for correlated background description: HF_LHC25e4_All_D0, for efficiency: HF_LHC24h1c_All_D0
    binning.inputMC.second = "Data/MonteCarlo/Train_671273";

    FitModelType modelToUse = FitModelType::FullPowerLaw; // options: StandardSideBand, FullPowerLaw, FullPoly2, SignalReflectionsOnly, SignalOnly, ReflectionsOnly
    // signal/side-band region parameters
    const double signalSigmas = 2;      // default delta = 2
    const double sidebandSigmas = 4;    // default delta = 4
    const double startSideband = 4;     // default position = 4

    // Container to store the histograms and fits for each pT,jet bin
    std::vector<MCTemplatesData*> jetPtContainer;
    // Final 3D distribution of extracted signal
    TH3D* h_delta_r_3d = new TH3D("h_delta_r_3d","Extracted signal;#DeltaR^{reco};#it{p}_{T,ch. jet}^{reco} (GeV/#it{c});#it{p}_{T,D^{0}}^{reco} (GeV/#it{c})", binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),
                                         binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                         binning.ptHFBinEdges_detector.size() - 1, binning.ptHFBinEdges_detector.data());

    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1; iJetPt++) {
        // Apply side-band method to each pT,jet bin
        jetptMin = binning.ptjetBinEdges_detector[iJetPt];
        jetptMax = binning.ptjetBinEdges_detector[iJetPt+1];
        JetPtIterator(fInputFile, jetPtContainer, jetptMin, jetptMax, binning, modelToUse, signalSigmas, sidebandSigmas, startSideband, h_delta_r_3d);
        std::cout << "Processed pT,jet bin: " << binning.ptjetBinEdges_detector[iJetPt] << " to " << binning.ptjetBinEdges_detector[iJetPt+1] << " GeV/c" << std::endl;
    }

    // Compute the entire range too
    jetptMin = binning.ptjetBinEdges_detector[0];
    jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    JetPtIterator(fInputFile, jetPtContainer, jetptMin, jetptMax, binning, modelToUse, signalSigmas, sidebandSigmas, startSideband);

    // Store TH3 on separate file
    TFile* fOutput = new TFile(Form("Outputs/backSub_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"UPDATE"); // existing file
    if (!fOutput || fOutput->IsZombie()) {
        std::cerr << "Error: Unable to open the output ROOT file." << std::endl;
    }
    fOutput->cd();
    h_delta_r_3d->Write();
    fOutput->Close();

    time(&end); // end instant of program execution
    // Calculating total time taken by the program. 
    double time_taken = double(end - start); 
    std::cout << "Time taken by program is : " << fixed << time_taken/60 << setprecision(5) << " min " << std::endl;

    std::time_t now = std::time(nullptr);
    std::cout << "Finished at: " << std::ctime(&now);
}

int main() {
    DataSidebandModule();
    return 0;
}
