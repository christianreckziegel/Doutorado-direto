/**
 * Calculates
 * - run 2 style efficiency
 * - run 3 style efficiency
 *   (i) particle level
 *   (ii) detector level: requires
 **/
#include "../commonUtilities.h"

enum DecayOrigin {
    kPrompt = 0,
    kNonPrompt,
    kNDecayOrigins
};
const TString originName[kNDecayOrigins] = {"prompt", "nonprompt"};

struct RatioStruct {
    TString name;
    TH2D* numerator = nullptr;
    TH2D* denominator = nullptr;
    TH2D* ratio = nullptr;
    TH1D* numeratorProjection = nullptr;
    TH1D* denominatorProjection = nullptr;
    TH1D* ratioProjection = nullptr;

    void book(const TString& baseName, const TString& titleNum, const TString& titleDen,
        std::vector<double>& xEdges, std::vector<double>& yEdges) {
        name = baseName;
        numerator = new TH2D(Form("%s_num_2d", name.Data()), Form("%s", titleNum.Data()), xEdges.size() -1, xEdges.data(), yEdges.size() -1, yEdges.data());
        denominator = new TH2D(Form("%s_den_2d", name.Data()), Form("%s", titleDen.Data()), xEdges.size() -1, xEdges.data(), yEdges.size() -1, yEdges.data());
        numerator->SetLineColor(kBlue);
        denominator->SetLineColor(kBlack);
        numerator->Sumw2();
        denominator->Sumw2();
    }
    void computeRatio() {
        ratio = (TH2D*) numerator->Clone(Form("%s_ratio_2d", name.Data()));
        ratio->Divide(denominator);
    }

    void computeProjectedRatio(const TString& yAxisTitle = "Efficiency #times Acceptance") { // name = \varepsilon_{run 3}^{particle}, \varepsilon_{run 3}^{detector} or \varepsilon_{run 2}
        numeratorProjection = numerator->ProjectionX(Form("%s_num_projX", name.Data()), 1, numerator->GetNbinsY()); // assuming x-axis is pT,HF
        denominatorProjection = denominator->ProjectionX(Form("%s_den_projX", name.Data()), 1, denominator->GetNbinsY());
        ratioProjection = (TH1D*) numeratorProjection->Clone(Form("%s_ratio_projX", name.Data()));
        ratioProjection->Divide(denominatorProjection);
        ratioProjection->GetYaxis()->SetTitle(yAxisTitle);
    }
};
struct FoldingSteps {
    TH2D* input = nullptr;              // truth -> before anything, pointer to an existing histogram
    TH2D* kinPartCorrected = nullptr;   // input x kinEffPart (truth axes)
    TH2D* folded = nullptr;             // kinPartCorrected folded through the response (reco axes)
    TH2D* output = nullptr;             // folded / kinEffDet (reco axes) -> Run 3 detector level denominator
};
struct DecayOriginHistograms {
    // --- Run 2 style efficiency
    RatioStruct hRun2Efficiency;

    // --- Run 3 style efficiency
    // (i) particle level:
    RatioStruct hRun3PartEfficiency; // numerator is the same as from hRun2Efficiency
    // kinematic efficiencies:
    RatioStruct hKinEffPart; // particle level -> before folding the denominator distribution
    RatioStruct hKinEffDet;  // detector level -> after folding the denominator distribution
    // Response matrix
    RooUnfoldResponse* response = nullptr;
    std::vector<TH2D*> responseProjections = {nullptr, nullptr}; // (pT,HF x pT,HF), (pT,jet x pT,jet)

    // (ii) detector level:
    FoldingSteps run3DetFolding; // every stage of the folding procedure is stored
    RatioStruct hRun3DetEfficiency;
};
struct EfficiencyContainer {
    std::array<DecayOriginHistograms, kNDecayOrigins> decayOrigins;
    
    TH3D* hBeforeEfficiencyCorrection; // from background subtraction
    TH3D* hAfterEfficiencyCorrection;
    TH2D* hAfterEfficiencyCorrection_2d;
};

void printBDTCuts(const std::vector<std::pair<double,double>>& customBdtCuts = {}) {
    std::cout << "pT,HF range\t Bkg score" << std::endl;
    for (size_t iHFPt = 0; iHFPt < customBdtCuts.size() - 1; iHFPt++) {
        std::cout << customBdtCuts[iHFPt].first << "--" << customBdtCuts[iHFPt+1].first << "\t\t\t" << customBdtCuts[iHFPt].second << std::endl;
    }
    
}

EfficiencyContainer createHistograms(const BinningStruct& binning) {
    std::cout << "Creating histograms..." << std::endl;

    EfficiencyContainer dataContainer;

    // Axis convention:
    std::vector<double> xEdges = binning.ptHFEfficiencyBinEdges_detector; // ptHFEfficiencyBinEdges_detector, ptHFBinEdges_detector
    std::vector<double> yEdges = binning.ptjetBinEdges_detector;
    TString sReco = ";#it{p}_{T,D^{0}}^{reco} (GeV/#it{c});#it{p}_{T,ch. jet}^{reco} (GeV/#it{c})";
    TString sTruth = ";#it{p}_{T,D^{0}}^{truth} (GeV/#it{c});#it{p}_{T,ch. jet}^{truth} (GeV/#it{c})";
    
    for (size_t iDecayOrigin = 0; iDecayOrigin < kNDecayOrigins; iDecayOrigin++) {
        TString tag = Form("_%s", originName[iDecayOrigin].Data());

        dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.book(Form("hRun2Eff_%s", tag.Data()), sReco, sTruth, xEdges, yEdges);
        dataContainer.decayOrigins[iDecayOrigin].hRun3PartEfficiency.book(Form("hRun3PartEff_%s", tag.Data()), sTruth, sTruth, xEdges, yEdges);
        dataContainer.decayOrigins[iDecayOrigin].hKinEffPart.book(Form("hKinEffPart_%s", tag.Data()), sTruth, sTruth, xEdges, yEdges);
        dataContainer.decayOrigins[iDecayOrigin].hKinEffDet.book(Form("hKinEffDet_%s", tag.Data()), sReco, sReco, xEdges, yEdges);
        // hRun3DetEfficiency: numerator = clone of the filled Run 2 numerator, denominator = folded truth -> both are created in the fold/compute steps, not here
        // dataContainer.decayOrigins[iDecayOrigin].hRun3DetEfficiency.book(Form("hRun3DetEff_%s", tag.Data()), sReco, sTruth, xEdges, yEdges); // same numerator distribution as hRun2Efficiency, create a clone in this case
        // dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.input = new TH2D(Form("hRun3DetEff_input_%s_den_2d", tag.Data()), Form("%s", sReco.Data()), xEdges.size() -1, xEdges.data(), yEdges.size() -1, yEdges.data());

        // Response matrix has the dimensions of the input (pT,HF x pT,jet on particle level) and output (pT,HF x pT,jet on detector level) histograms
        dataContainer.decayOrigins[iDecayOrigin].response = new RooUnfoldResponse(dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.numerator, dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.denominator); // (measured, true)
        dataContainer.decayOrigins[iDecayOrigin].responseProjections[0] = new TH2D(Form("responseProjections_HF_%s", originName[iDecayOrigin].Data()), ";#it{p}_{T,D^{0}}^{reco} (GeV/#it{c});#it{p}_{T,D^{0}}^{truth} (GeV/#it{c})",
        xEdges.size() -1, xEdges.data(), xEdges.size() -1, xEdges.data());
        dataContainer.decayOrigins[iDecayOrigin].responseProjections[1] = new TH2D(Form("responseProjections_jet_%s", originName[iDecayOrigin].Data()), ";#it{p}_{T,ch. jet}^{reco} (GeV/#it{c});#it{p}_{T,ch. jet}^{truth} (GeV/#it{c})",
        yEdges.size() -1, yEdges.data(), yEdges.size() -1, yEdges.data());
    }
    

    std::cout << "Histograms created." << std::endl;
    return dataContainer;
}

void fillSelectionEfficiencies(TFile* fSimulated, EfficiencyContainer& dataContainer, const BinningStruct& binning, const std::vector<std::pair<double,double>>& customBdtCuts = {}) {
    std::cout << "Filling selection efficiencies histograms..." << std::endl;
    // Defining cuts
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double jetptMin = binning.ptjetBinEdges_particle[0]; // on both levels jet
    const double jetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1]; // on both levels jet
    // const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    // const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    // const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    // const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0

    // Accessing detector level data TTree
    TTree* tree = (TTree*)fSimulated->Get("DF_merged/O2matchtable");

    // Assuming histograms and tree data correspond in some way
    if (!tree) {
        cout << "Error opening tree.\n";
    }
    // defining variables for accessing particle level data on TTree
    float MCPDeltaR, MCPjetPt, MCPjetEta, MCPjetPhi;
    float MCPhfPt, MCPhfEta, MCPhfPhi, MCPhfMass, MCPhfY;
    bool MCPhfprompt;
    int MCPjetNConst;
    // defining variables for accessing detector level data on TTree
    float MCDDeltaR, MCDjetPt, MCDjetEta, MCDjetPhi;
    float MCDhfPt, MCDhfEta, MCDhfPhi, MCDhfMass, MCDhfY;
    bool MCDhfprompt;
    int MCDhfMatchedFrom, MCDhfSelectedAs, MCDjetNConst;
    // defining ML score variables for accessing the TTree
    float MCDhfMlScore0, MCDhfMlScore1, MCDhfMlScore2;
    // defining event selection variables
    bool MCDrecoCollZCut, MCDrecoCollSel8;
    bool MCPmcCollZCut, MCPmcCollSel8;
    int MCPmcCollNumCollisions, MCPmcCollNumSelectedCollisions;

    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPDeltaR);
    tree->SetBranchAddress("fMcJetPt",&MCPjetPt);
    tree->SetBranchAddress("fMcJetEta",&MCPjetEta);
    tree->SetBranchAddress("fMcJetPhi",&MCPjetPhi);
    tree->SetBranchAddress("fMcJetNConst",&MCPjetNConst); // double
    tree->SetBranchAddress("fMcHfPt",&MCPhfPt);
    tree->SetBranchAddress("fMcHfEta",&MCPhfEta);
    tree->SetBranchAddress("fMcHfPhi",&MCPhfPhi);
    MCPhfMass = 1.86484; // D0 rest mass in GeV/c^2 (hard-coded)
    tree->SetBranchAddress("fMcHfY",&MCPhfY);
    tree->SetBranchAddress("fMcHfPrompt",&MCPhfprompt);
    tree->SetBranchAddress("fMcCollZCut",&MCPmcCollZCut);
    tree->SetBranchAddress("fMcCollSel8",&MCPmcCollSel8);
    tree->SetBranchAddress("fMcCollNumCollisions",&MCPmcCollNumCollisions);
    tree->SetBranchAddress("fMcCollNumSelectedCollisions",&MCPmcCollNumSelectedCollisions);
    // detector level branches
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
    tree->SetBranchAddress("fHfPrompt",&MCDhfprompt);
    tree->SetBranchAddress("fHfMlScore0",&MCDhfMlScore0); // background
    tree->SetBranchAddress("fHfMlScore1",&MCDhfMlScore1); // prompt
    tree->SetBranchAddress("fHfMlScore2",&MCDhfMlScore2); // non-prompt
    tree->SetBranchAddress("fHfMatchedFrom",&MCDhfMatchedFrom);
    tree->SetBranchAddress("fHfSelectedAs",&MCDhfSelectedAs);
    tree->SetBranchAddress("fRecoCollZCut",&MCDrecoCollZCut);
    tree->SetBranchAddress("fRecoCollSel8",&MCDrecoCollSel8);
    
    for (size_t iEntry = 0; iEntry < tree->GetEntries(); iEntry++) {
        tree->GetEntry(iEntry);

        // Calculating MC event selections
        bool recoCollisionSelection = MCDrecoCollZCut && MCDrecoCollSel8;
        bool mcCollisionSelection = (MCPmcCollNumSelectedCollisions > 0); // mccollisions must have at least one associated selected reconstructed collision
        bool eventSelection = mcCollisionSelection;    
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax);//, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPDeltaR >= binning.deltaRBinEdges_particle[0]) && (MCPDeltaR < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genDeltaRRange && genAcceptance && genHfPtRange;
        // Reconstruction level selection cuts
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = (MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut);
        bool recoDeltaRRange = (MCDDeltaR >= binning.deltaRBinEdges_detector[0]) && (MCDDeltaR < MCDDeltaRcut);
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        double maxBkgProb = (customBdtCuts.empty()) ? GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts) : GetBkgProbabilityCut(MCDhfPt, customBdtCuts);
        // double maxPromptProb = GetBkgProbabilityCut(MCDhfPt, promptCuts); // inclusion of 
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance && passBDTcut;

        // Candidate status
        bool MCPhfmatch = (MCPjetNConst != -2) ? true : false;              // fake and correlated background reconstructed HF hadrons which never existed on MCP level (have -2 as MCP values)
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;              // Only look for entries with existing reconstructed candidate (some MCP entries may not be reconstructed)
        bool isRealHF = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);    // not reflection or combinatorial background decays

        // all events must pass the event selection
        if (eventSelection) {
            // 1 --- start: run 2 style selection efficiency
            // numerator
            if (recoLevelRange && MCDhfmatch && isRealHF) { // only actual reconstructed and REAL HF hadrons (not reflections or fake background candidates)
                if (MCDhfprompt) {
                    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.numerator->Fill(MCDhfPt, MCDjetPt);
                } else {
                    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.numerator->Fill(MCDhfPt, MCDjetPt);
                }
            }
            // denominator
            if (genLevelRange && MCPhfmatch && (!MCDhfmatch || isRealHF)) { // every generated D0 in range, excluding reflections of reconstructed ones; correlated background entries have -2 MCP values
                // if it was actually reconstructed, do NOT include reflections -> must be true signal
                if (MCPhfprompt) {
                    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.denominator->Fill(MCPhfPt, MCPjetPt);
                } else {
                    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.denominator->Fill(MCPhfPt, MCPjetPt);
                }
            }
            // 1 --- end: run 2 style selection efficiency

            // 2 --- start: run 3 style particle level selection efficiency
            // numerator only (denominator is copied from hRun2Efficiency): apply selections to the MCD level, but store the MCP counterpart
            if (recoLevelRange && MCDhfmatch && isRealHF) { // only actual reconstructed and REAL HF hadrons (not reflections or fake background candidates)
                if (MCPhfprompt) {
                    dataContainer.decayOrigins[kPrompt].hRun3PartEfficiency.numerator->Fill(MCPhfPt, MCPjetPt);
                } else {
                    dataContainer.decayOrigins[kNonPrompt].hRun3PartEfficiency.numerator->Fill(MCPhfPt, MCPjetPt);
                }
            }
            // 2 --- end: run 3 style particle level selection efficiency

            // 3 --- start: run 3 style detector level selection efficiency
            // numerator is copied from hRun2Efficiency numerator
            // run3DetFolding.input denominator is copied from hRun2Efficiency denominator (will be folded later)
            // 3 --- end: run 3 style detector level selection efficiency
        }
    }
    
    // Some histograms are copies of components of run 2 style efficiency (filling only once minimize the number of bugs)
    for (size_t iDecayOrigin = 0; iDecayOrigin < kNDecayOrigins; iDecayOrigin++) {
        // Create hRun3PartEfficiency denominator from hRun2Efficiency denominator's copy
        dataContainer.decayOrigins[iDecayOrigin].hRun3PartEfficiency.denominator = (TH2D*) dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.denominator->Clone(Form("hRun3PartEff__%s_den_2d", originName[iDecayOrigin].Data()));

        // Create hRun3DetEfficiency numerator from hRun2Efficiency numerator's copy
        dataContainer.decayOrigins[iDecayOrigin].hRun3DetEfficiency.numerator = (TH2D*) dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.numerator->Clone(Form("hRun3DetEff__%s_num_2d", originName[iDecayOrigin].Data()));
        // Obs.: run 3 detector level denominator is copied from the folded distribution treatment that will be performed later on with run3DetFolding filled TH2
        // Create run3DetFolding input denominator from hRun2Efficiency denominator's copy
        dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.input = (TH2D*) dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.denominator->Clone(Form("hRun3DetEff_input_%s_den_2d", originName[iDecayOrigin].Data()));
    }
    
    if (false) {
        std::cout << "All rows:                          " << tree->GetEntries() << "\n"
                  << "Never reconstructed (MCD = -2):    " << tree->GetEntries("fJetNConst == -2") << "\n"
                  << "  ... with fHfPrompt   (MCD flag): " << tree->GetEntries("fJetNConst == -2 && fHfPrompt") << "\n"
                  << "  ... with fMcHfPrompt (MCP flag): " << tree->GetEntries("fJetNConst == -2 && fMcHfPrompt") << "\n"
                  << "Fakes (MCP = -2):                  " << tree->GetEntries("fMcJetNConst == -2") << "\n";
    }
    
    // Folding objects make use of a first estimation of efficiency, so a dedicated separate function is used
    std::cout << "Selection efficiencies histograms filled." << std::endl;
}

// Run 2 and run 3 particle style selection efficiencies
void computeSelectionEfficiencies(EfficiencyContainer& dataContainer) {
    
    // Calculate for prompt and non-prompt HF hadrons
    for (size_t iDecayOrigin = 0; iDecayOrigin < kNDecayOrigins; iDecayOrigin++) {
        // Calculate 2D run 2 style efficiency
        dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.computeRatio();

        // Calculate 1D run 2 style efficiency
        dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.computeProjectedRatio();

        // Calculate 2D particle level run 3 style efficiency
        dataContainer.decayOrigins[iDecayOrigin].hRun3PartEfficiency.computeRatio();

        // Calculate 1D particle level run 3 style efficiency
        dataContainer.decayOrigins[iDecayOrigin].hRun3PartEfficiency.computeProjectedRatio();
    }
}

void fillResponseAndKinematics(TFile* fSimulated, EfficiencyContainer& dataContainer, const BinningStruct& binning, const std::vector<std::pair<double,double>>& customBdtCuts = {}) {
    //
    std::cout << "Filling response histograms..." << std::endl;
    // Defining cuts
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double jetptMin = binning.ptjetBinEdges_particle[0]; // on both levels jet
    const double jetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1]; // on both levels jet
    // const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    // const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    // const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    // const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0

    // Accessing detector level data TTree
    TTree* tree = (TTree*)fSimulated->Get("DF_merged/O2matchtable");

    // Assuming histograms and tree data correspond in some way
    if (!tree) {
        cout << "Error opening tree.\n";
    }
    // defining variables for accessing particle level data on TTree
    float MCPDeltaR, MCPjetPt, MCPjetEta, MCPjetPhi;
    float MCPhfPt, MCPhfEta, MCPhfPhi, MCPhfMass, MCPhfY;
    bool MCPhfprompt;
    int MCPjetNConst;
    // defining variables for accessing detector level data on TTree
    float MCDDeltaR, MCDjetPt, MCDjetEta, MCDjetPhi;
    float MCDhfPt, MCDhfEta, MCDhfPhi, MCDhfMass, MCDhfY;
    bool MCDhfprompt;
    int MCDhfMatchedFrom, MCDhfSelectedAs, MCDjetNConst;
    // defining ML score variables for accessing the TTree
    float MCDhfMlScore0, MCDhfMlScore1, MCDhfMlScore2;
    // defining event selection variables
    bool MCDrecoCollZCut, MCDrecoCollSel8;
    bool MCPmcCollZCut, MCPmcCollSel8;
    int MCPmcCollNumCollisions, MCPmcCollNumSelectedCollisions;

    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPDeltaR);
    tree->SetBranchAddress("fMcJetPt",&MCPjetPt);
    tree->SetBranchAddress("fMcJetEta",&MCPjetEta);
    tree->SetBranchAddress("fMcJetPhi",&MCPjetPhi);
    tree->SetBranchAddress("fMcJetNConst",&MCPjetNConst); // double
    tree->SetBranchAddress("fMcHfPt",&MCPhfPt);
    tree->SetBranchAddress("fMcHfEta",&MCPhfEta);
    tree->SetBranchAddress("fMcHfPhi",&MCPhfPhi);
    MCPhfMass = 1.86484; // D0 rest mass in GeV/c^2 (hard-coded)
    tree->SetBranchAddress("fMcHfY",&MCPhfY);
    tree->SetBranchAddress("fMcHfPrompt",&MCPhfprompt);
    tree->SetBranchAddress("fMcCollZCut",&MCPmcCollZCut);
    tree->SetBranchAddress("fMcCollSel8",&MCPmcCollSel8);
    tree->SetBranchAddress("fMcCollNumCollisions",&MCPmcCollNumCollisions);
    tree->SetBranchAddress("fMcCollNumSelectedCollisions",&MCPmcCollNumSelectedCollisions);
    // detector level branches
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
    tree->SetBranchAddress("fHfPrompt",&MCDhfprompt);
    tree->SetBranchAddress("fHfMlScore0",&MCDhfMlScore0); // background
    tree->SetBranchAddress("fHfMlScore1",&MCDhfMlScore1); // prompt
    tree->SetBranchAddress("fHfMlScore2",&MCDhfMlScore2); // non-prompt
    tree->SetBranchAddress("fHfMatchedFrom",&MCDhfMatchedFrom);
    tree->SetBranchAddress("fHfSelectedAs",&MCDhfSelectedAs);
    tree->SetBranchAddress("fRecoCollZCut",&MCDrecoCollZCut);
    tree->SetBranchAddress("fRecoCollSel8",&MCDrecoCollSel8);

    // Fill kinematic efficiency objects and response matrices
    for (size_t iEntry = 0; iEntry < tree->GetEntries(); iEntry++) {
        tree->GetEntry(iEntry);

        // Calculating MC event selections
        bool recoCollisionSelection = MCDrecoCollZCut && MCDrecoCollSel8;
        bool mcCollisionSelection = (MCPmcCollNumSelectedCollisions > 0); // mccollisions must have at least one associated selected reconstructed collision
        bool eventSelection = mcCollisionSelection;    
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax);//, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPDeltaR >= binning.deltaRBinEdges_particle[0]) && (MCPDeltaR < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genDeltaRRange && genAcceptance && genHfPtRange;
        // Reconstruction level selection cuts
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = (MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut);
        bool recoDeltaRRange = (MCDDeltaR >= binning.deltaRBinEdges_detector[0]) && (MCDDeltaR < MCDDeltaRcut);
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        double maxBkgProb = (customBdtCuts.empty()) ? GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts) : GetBkgProbabilityCut(MCDhfPt, customBdtCuts);
        // double maxPromptProb = GetBkgProbabilityCut(MCDhfPt, promptCuts); // inclusion of 
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;

        // Candidate status
        bool MCPhfmatch = (MCPjetNConst != -2) ? true : false;              // fake and correlated background reconstructed HF hadrons which never existed on MCP level (have -2 as MCP values)
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;              // Only look for entries with existing reconstructed candidate (some MCP entries may not be reconstructed)
        bool isRealHF = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);    // not reflection or combinatorial background decays
        int promptnessOrigin = MCPhfprompt ? kPrompt : kNonPrompt;          // only compute once for choosing correct histogram fill
        // Calculate efficiency
        double efficiency[2] = {dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->GetBinContent(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->FindBin(MCDhfPt)),
                               dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->GetBinContent(dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->FindBin(MCDhfPt))};

        if (eventSelection) {
            // only matched entries (of real signal, not fake candidates) are used for migration description
            if (MCPhfmatch && MCDhfmatch && isRealHF) {
                // 4 --- start: particle level kinematic efficiency (for run 3 style denominator efficiency folding)
                // numerator: intersection of selections
                if (genLevelRange && recoLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.decayOrigins[promptnessOrigin].hKinEffPart.numerator->Fill(MCPhfPt, MCPjetPt, 1. / efficiency[promptnessOrigin]); // , 1. / efficiency[promptnessOrigin]
                }
                // denominator: only particle level selections
                if (genLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.decayOrigins[promptnessOrigin].hKinEffPart.denominator->Fill(MCPhfPt, MCPjetPt, 1. / efficiency[promptnessOrigin]); // , 1. / efficiency[promptnessOrigin]
                }
                // 4 --- end: particle level kinematic efficiency (for run 3 style denominator efficiency folding)

                // 5 --- start: detector level kinematic efficiency (for run 3 style denominator efficiency folding)
                // numerator: intersection of selections
                if (genLevelRange && recoLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.decayOrigins[promptnessOrigin].hKinEffDet.numerator->Fill(MCDhfPt, MCDjetPt, 1. / efficiency[promptnessOrigin]); // , 1. / efficiency[promptnessOrigin]
                }
                // denominator: only detector level selections
                if (recoLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.decayOrigins[promptnessOrigin].hKinEffDet.denominator->Fill(MCDhfPt, MCDjetPt, 1. / efficiency[promptnessOrigin]); // , 1. / efficiency[promptnessOrigin]
                }
                // 5 --- end: detector level kinematic efficiency (for run 3 style denominator efficiency folding)

                // 6 --- start: response matrix (for run 3 style denominator efficiency folding)
                if (genLevelRange && recoLevelRange && passBDTcut) {
                    dataContainer.decayOrigins[promptnessOrigin].response->Fill(MCDhfPt, MCDjetPt, MCPhfPt, MCPjetPt, 1. / efficiency[promptnessOrigin]);
                    dataContainer.decayOrigins[promptnessOrigin].responseProjections[0]->Fill(MCDhfPt, MCPhfPt, 1. / efficiency[promptnessOrigin]);    // pT,HF
                    dataContainer.decayOrigins[promptnessOrigin].responseProjections[1]->Fill(MCDjetPt, MCPjetPt, 1. / efficiency[promptnessOrigin]);  // pT,jet
                }
                // 6 --- end: response matrix (for run 3 style denominator efficiency folding)
            }
        } // event selection
    }

    std::cout << "Response histograms filled." << std::endl;
}
// Fold the MCP denominator into MCD and calculate the run 3 style detector level efficiency
void foldDenominators(EfficiencyContainer& dataContainer) {
    std::cout << "Folding denominator distribution for run 3 style efficiency..." << std::endl;
    // Perform calculation for prompt and non-prompt HF-jets
    for (size_t iDecayOrigin = 0; iDecayOrigin < kNDecayOrigins; iDecayOrigin++) {
        // 1st --- apply (multiply) particle level kinematic efficiency: remove entries whose response matrix cannot describe
        // 1.1: calculate kinematic efficiency
        dataContainer.decayOrigins[iDecayOrigin].hKinEffPart.computeRatio();
        // 1.2: multiply the input distribution by the kinematic efficiency
        dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.kinPartCorrected = (TH2D*) dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.input->Clone(Form("hRun3DetEff_kinPartCorrected_%s_den_2d", originName[iDecayOrigin].Data()));
        dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.kinPartCorrected->Multiply(dataContainer.decayOrigins[iDecayOrigin].hKinEffPart.ratio);
        // 2nd --- fold the distribution with the response matrix
        dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.folded = manualFolding(*dataContainer.decayOrigins[iDecayOrigin].response,                           // response matrix; '*' turns the pointer into the object it points to
                                                                                       dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.kinPartCorrected,    // T hTruth (will be folded)
                                                                                       dataContainer.decayOrigins[iDecayOrigin].hRun2Efficiency.numerator,          // T hMeasured (only provides the reco binning)
                                                                                       Form("hRun3DetEff_folded_%s_den_2d", originName[iDecayOrigin].Data()));      // name of the histogram
        // 3rd --- apply (divide) detector level kinematic efficiency: add entries whose response matrix cannot describe
        // 3.1: calculate kinematic efficiency
        dataContainer.decayOrigins[iDecayOrigin].hKinEffDet.computeRatio();
        // 3.2: divide the folded distribution by the kinematic efficiency
        dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.output = (TH2D*) dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.folded->Clone(Form("hRun3DetEff_output_%s_den_2d", originName[iDecayOrigin].Data()));
        dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.output->Divide(dataContainer.decayOrigins[iDecayOrigin].hKinEffDet.ratio);

        // 4th --- make final denominator distribution a clone from the folded kinematically corrected distribution
        dataContainer.decayOrigins[iDecayOrigin].hRun3DetEfficiency.denominator = (TH2D*) dataContainer.decayOrigins[iDecayOrigin].run3DetFolding.output->Clone(Form("hRun3DetEff_%s_den_2d", originName[iDecayOrigin].Data()));
        
        // 5th --- calculate run 3 detector level selection efficiency
        dataContainer.decayOrigins[iDecayOrigin].hRun3DetEfficiency.name = Form("hRun3DetEff_%s", originName[iDecayOrigin].Data());
        dataContainer.decayOrigins[iDecayOrigin].hRun3DetEfficiency.computeRatio();
        dataContainer.decayOrigins[iDecayOrigin].hRun3DetEfficiency.computeProjectedRatio();
    }
    std::cout << "Denominator distribution for run 3 style efficiency folded." << std::endl;
}

// Correct background subtracted DATA histogram
void correctData(TFile* fMeasured, EfficiencyContainer& dataContainer, const BinningStruct& binning) {

    // Fetch background subtracted histogram
    dataContainer.hBeforeEfficiencyCorrection = (TH3D*) fMeasured->Get("h_delta_r_3d")->Clone("hBeforeEfficiencyCorrection");
    dataContainer.hAfterEfficiencyCorrection = (TH3D*) dataContainer.hBeforeEfficiencyCorrection->Clone("hAfterEfficiencyCorrection");
    dataContainer.hAfterEfficiencyCorrection->Sumw2(); // before editing bin errors
    
    // Correct by the run 3 style detector level selection efficiency
    scale3DByEfficiency(dataContainer.hAfterEfficiencyCorrection, dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection, "inverse");

    // Also create 2D projection on pT,D0
    // Get the bin center of the last bin of ptHFBinEdges_detector
    double binMin = binning.ptHFBinEdges_detector[0];
    double binMax = binning.ptHFBinEdges_detector[1];
    double binCenter = 0.5 * (binMin + binMax);
    int zBinMin = dataContainer.hAfterEfficiencyCorrection->GetZaxis()->FindBin(binCenter);
    binMin = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size()-2];
    binMax = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size()-1];
    binCenter = 0.5 * (binMin + binMax);
    int zBinMax = dataContainer.hAfterEfficiencyCorrection->GetZaxis()->FindBin(binCenter);
    // Restrict intervals before projecting
    dataContainer.hAfterEfficiencyCorrection->GetZaxis()->SetRange(zBinMin, zBinMax);
    // Create X vs. Y projection (with errors propagated)
    dataContainer.hAfterEfficiencyCorrection_2d = (TH2D*) dataContainer.hAfterEfficiencyCorrection->Project3D("yxe");
    dataContainer.hAfterEfficiencyCorrection_2d->SetName("hAfterEfficiencyCorrection_2d");
    // Clear range in order not to affect next projections
    dataContainer.hAfterEfficiencyCorrection->GetZaxis()->SetRange(0, 0);
}

void compareWithVit(TH1D* myNum, TH1D* myDen) {
    TFile* fVit = TFile::Open("VitEfficiencies.root");
    TH1D* vitDen = (TH1D*) fVit->Get("h_pthf_pr_gen;1");
    TH1D* vitNum = (TH1D*) fVit->Get("h_pthf_pr_det;1");
    TH1D* vitEff = (TH1D*) fVit->Get("h_eff_pr");

    auto printTable = [](const char* label, TH1D* mine, TH1D* his) {
        std::cout << "\n" << label << "  (normalised shapes)\n"
                  << "bin edges (mine)\tmine\t\tbin edges (Vit)\tVit\n";
        const int n = std::max(mine->GetNbinsX(), his->GetNbinsX());
        for (int i = 1; i <= n; i++) {
            if (i <= mine->GetNbinsX())
                std::cout << mine->GetXaxis()->GetBinLowEdge(i) << "-" << mine->GetXaxis()->GetBinUpEdge(i) << "\t\t"
                          << mine->GetBinContent(i) / mine->Integral() << "\t";
            else std::cout << "\t\t\t\t";
            if (i <= his->GetNbinsX())
                std::cout << his->GetXaxis()->GetBinLowEdge(i) << "-" << his->GetXaxis()->GetBinUpEdge(i) << "\t\t"
                          << his->GetBinContent(i) / his->Integral();
            std::cout << "\n";
        }
    };
    printTable("DENOMINATOR (generated D0 jets)", myDen, vitDen);
    printTable("NUMERATOR (selected reco D0 jets)", myNum, vitNum);
    std::cout << "\nVit's h_eff_pr:\n";
    for (int i = 1; i <= vitEff->GetNbinsX(); i++)
        std::cout << vitEff->GetXaxis()->GetBinLowEdge(i) << "-" << vitEff->GetXaxis()->GetBinUpEdge(i)
                  << "\t" << vitEff->GetBinContent(i) << "\n";
}
void checkVitKeys(TH1D* myEff) {
    TFile* fVit = TFile::Open("VitEfficiencies.root");
    TH1D* vitNum = (TH1D*) fVit->Get("h_pthf_pr_det");
    TH1D* vitEff = (TH1D*) fVit->Get("h_eff_pr");
    TIter next(fVit->GetListOfKeys());
    while (TKey* key = (TKey*) next()) {
        if (TString(key->GetName()) != "h_pthf_pr_gen") continue;
        TH1D* gen = (TH1D*) key->ReadObj();
        std::cout << "\nh_pthf_pr_gen at cycle " << key->GetCycle() << ", integral " << gen->Integral() << "\n"
                  << "bin\tdet/gen\t\th_eff_pr\n";
        for (int i = 1; i <= gen->GetNbinsX(); i++)
            std::cout << gen->GetXaxis()->GetBinLowEdge(i) << "-" << gen->GetXaxis()->GetBinUpEdge(i) << "\t"
                      << vitNum->GetBinContent(i) / gen->GetBinContent(i) << "\t" << vitEff->GetBinContent(i) << "\n";
    }
    std::cout << "\nmine / Vit (h_eff_pr):\n";
    for (int i = 1; i <= vitEff->GetNbinsX(); i++)
        std::cout << vitEff->GetXaxis()->GetBinLowEdge(i) << "-" << vitEff->GetXaxis()->GetBinUpEdge(i) << "\t"
                  << myEff->GetBinContent(i) / vitEff->GetBinContent(i) << "\n";
}
TCanvas* compareHistograms(TH1D* hMine, const TString& sVitsName, const TString& sBaseName, const TString& latexText = "") {
    TCanvas* cCanvas = new TCanvas(Form("cCanvas_%s", sBaseName.Data()), Form("Comparison %s", sBaseName.Data()));
    TPad* padTop = new TPad(Form("pad1_%s", sBaseName.Data()), "Sub-pad 1", 0.0, 0.5, 1.0, 1.0);
    TPad* padBottom = new TPad(Form("pad2_%s", sBaseName.Data()), "Sub-pad 2", 0.0, 0.0, 1.0, 0.5);
    padTop->Draw();
    padBottom->Draw();
    // Create histograms
    TFile* fVit = TFile::Open("VitEfficiencies.root");
    TH1D* hVits = (TH1D*) fVit->Get(sVitsName.Data());
    hVits->SetLineColor(kMagenta+1);
    TH1D* hRatio = (TH1D*) hMine->Clone(Form("%s", sBaseName.Data()));
    hRatio->SetTitle(Form(";p_{T}^{HF} (GeV/c);(Mine)/(Vit's)"));
    hRatio->Divide(hVits);
    // Plot histograms
    padTop->cd();
    hMine->GetYaxis()->SetTitle(sBaseName);
    hMine->Draw();
    hVits->Draw("same");
    TLegend* leg = new TLegend(0.65,0.45,0.9,0.68);
    leg->AddEntry(hMine, "Christian's", "lpe");
    leg->AddEntry(hVits, "Vit's", "lpe");
    leg->Draw();
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.08);
    latex->DrawLatex(0.15, 0.30, latexText);
    padBottom->cd();
    hRatio->SetMinimum();   // default argument -1111 means "not set": forget what Clone() copied from hMine
    hRatio->SetMaximum();
    hRatio->SetMinimum(0.95 * hRatio->GetMinimum());
    hRatio->SetMaximum(1.05 * hRatio->GetMaximum());
    hRatio->Draw();

    return cCanvas;
}
void listVitKeys() {
    TFile* fVit = TFile::Open("VitEfficiencies.root");
    TIter next(fVit->GetListOfKeys());
    while (TKey* key = (TKey*) next()) {
        TObject* obj = key->ReadObj();
        std::cout << key->GetName() << ";" << key->GetCycle() << "\t-> " << obj->GetName();
        if (TH1* h = dynamic_cast<TH1*>(obj)) std::cout << "\t entries: " << h->GetEntries();
        std::cout << "\n";
    }
}
void plotHistograms(const EfficiencyContainer& dataContainer, const BinningStruct& binning) {
    std::cout << "Plotting histograms..." << std::endl;
    
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double jetptMin = binning.ptjetBinEdges_particle[0]; // on both levels jet
    const double jetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1]; // on both levels jet
    // const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    // const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    // const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    // const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0

    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.03);

    // Run 2 style efficiency
    TCanvas* cRun2EfficiencyPrompt = new TCanvas("cRun2EfficiencyPrompt", "Run 2 style prompt D0s efficiency");
    cRun2EfficiencyPrompt->Divide(2,2);
    cRun2EfficiencyPrompt->cd(1);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.numerator->Draw("colz");
    cRun2EfficiencyPrompt->cd(2);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.denominator->Draw("colz");
    cRun2EfficiencyPrompt->cd(3);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetLineColor(kPrompt+2);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMinimum(0.);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->Draw();
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->SetLineColor(kNonPrompt+2);
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->Draw("same");
    TLegend* legRun2Efficiency = new TLegend(0.65,0.45,0.9,0.68);
    legRun2Efficiency->AddEntry(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection, Form("%s", originName[kPrompt].Data()), "lpe");
    legRun2Efficiency->AddEntry(dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection, Form("%s", originName[kNonPrompt].Data()), "lpe");
    legRun2Efficiency->Draw();
    cRun2EfficiencyPrompt->cd(4);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.denominatorProjection->SetMinimum(0.);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.denominatorProjection->Draw();
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.numeratorProjection->Draw("same");
    TLegend* legRun2Efficiency_NumDen = new TLegend(0.65,0.45,0.9,0.68);
    legRun2Efficiency_NumDen->AddEntry(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.numeratorProjection, Form("numerator"), "lpe");
    legRun2Efficiency_NumDen->AddEntry(dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.denominatorProjection, Form("denominator"), "lpe");
    legRun2Efficiency_NumDen->Draw();

    // compareWithVit(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.numeratorProjection, dataContainer.decayOrigins[kPrompt].hRun2Efficiency.denominatorProjection);
    // checkVitKeys(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection);
    // listVitKeys();

    // Folding procedure
    TCanvas* cFoldingPrompt = new TCanvas("cFoldingPrompt", "Folding objects for prompt originated HFs");
    cFoldingPrompt->Divide(2,2);
    cFoldingPrompt->cd(1);
    cFoldingPrompt->SetLogx();
    gPad->SetLogx(1);
    dataContainer.decayOrigins[kPrompt].hKinEffPart.ratio->Draw("text");
    cFoldingPrompt->cd(2);
    cFoldingPrompt->SetLogx();
    gPad->SetLogx(1);
    dataContainer.decayOrigins[kPrompt].hKinEffDet.ratio->Draw("text");
    cFoldingPrompt->cd(3);
    dataContainer.decayOrigins[kPrompt].responseProjections[0]->Draw("colz"); // pT,HF x pT,HF
    cFoldingPrompt->cd(4);
    dataContainer.decayOrigins[kPrompt].responseProjections[1]->Draw("colz"); // pT,jet x pT,jet

    TCanvas* cSelectionEfficiencies = new TCanvas("cSelectionEfficiencies", "Selection efficiencies comparison");
    cSelectionEfficiencies->cd();
    // Vit's efficiency
    TFile* fVit = new TFile(Form("VitEfficiencies.root"),"read");
    if (!fVit || fVit->IsZombie()) {
        std::cerr << "Error: Unable to open Vit's file." << std::endl;
    }
    TH1D* hVitPromptEfficiency = (TH1D*) fVit->Get("h_pthf_effnew_pr");
    hVitPromptEfficiency->SetMinimum(0.);
    hVitPromptEfficiency->SetMaximum(1.1 * dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->GetMaximum());
    hVitPromptEfficiency->SetLineColor(kBlack);
    hVitPromptEfficiency->Draw("HIST");
    // run 2 style
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMinimum(0.);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetLineColor(kRed+2);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->Draw("same");
    // run 3 style particle level
    dataContainer.decayOrigins[kPrompt].hRun3PartEfficiency.ratioProjection->SetLineColor(kGreen+2);
    dataContainer.decayOrigins[kPrompt].hRun3PartEfficiency.ratioProjection->Draw("same");
    // run 3 style detector level
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetLineColor(kBlue+2);
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->Draw("same");
    TLegend* legSelectionEfficiencies = new TLegend(0.65,0.35,0.9,0.5);
    legSelectionEfficiencies->AddEntry(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection, Form("run 2 style"), "lpe");
    legSelectionEfficiencies->AddEntry(dataContainer.decayOrigins[kPrompt].hRun3PartEfficiency.ratioProjection, Form("run 3 style particle level"), "lpe");
    legSelectionEfficiencies->AddEntry(dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection, Form("run 3 style detector level"), "lpe");
    legSelectionEfficiencies->AddEntry(hVitPromptEfficiency, Form("Vit's"), "lpe");
    legSelectionEfficiencies->Draw();
    latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c", jetptMin, jetptMax));
    latex->DrawLatex(0.15, 0.80, Form("%.0f < p_{T,D^{0}} < %.0f GeV/c", MCDHfPtMincut, MCDHfPtMaxcut));
    latex->DrawLatex(0.15, 0.75, Form("|#eta_{jet}| < %.1f - R ", 0.9));
    latex->DrawLatex(0.15, 0.70, Form("|y_{D^{0}}| < %.1f", MCDyCut));
    
    // TCanvas* cSelecEffRatio = new TCanvas("cSelecEffRatio", "Ratio of efficiencies");
    // cSelecEffRatio->Divide(2,2);
    // cSelecEffRatio->cd(1);
    // TH1D* hRatioMineToVits = (TH1D*) dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->Clone("hRatioRun2ToVits");
    // hRatioMineToVits->Divide(hVitPromptEfficiency);
    // hRatioMineToVits->SetTitle("Efficiency ratios;#it{p}_{T,D^{0}}^{reco} (GeV/#it{c});(My run 3 det's)/(Vit's)");
    // hRatioMineToVits->Draw();
    // cSelecEffRatio->cd(3);
    // TH1D* hNumeratorMineToVits = (TH1D*) dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.numeratorProjection->Clone("hRatioRun2ToVits");
    // hNumeratorMineToVits->Divide();
    // hNumeratorMineToVits->SetTitle("Numerator ratios;#it{p}_{T,D^{0}}^{reco} (GeV/#it{c});(My run 3 det's)/(Vit's)");
    // hNumeratorMineToVits->Draw();
    // cSelecEffRatio->cd(4);
    // TH1D* hDenominatorMineToVits = (TH1D*) dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.denominatorProjection->Clone("hRatioRun2ToVits");
    // hDenominatorMineToVits->Divide();
    // hDenominatorMineToVits->SetTitle("Denominator ratios;#it{p}_{T,D^{0}}^{reco} (GeV/#it{c});(My run 3 det's)/(Vit's)");
    // hDenominatorMineToVits->Draw();
    
    // TCanvas* cRun3_eff_Vit_comparison = compareHistograms(dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection, "h_pthf_effnew_pr;1", "run3_Eff_Vit_comparison", "run 3 efficiency");

    // TCanvas* cRun2_den_Vit_comparison = compareHistograms(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.denominatorProjection, "h_pthf_pr_gen;1", "run2_den_Vit_comparison", "run 2 denominator");

    // TCanvas* cRun2_num_Vit_comparison = compareHistograms(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.numeratorProjection, "h_pthf_pr_det;1", "run2_num_Vit_comparison", "run 2 numerator");

    // TCanvas* cRun2_eff_Vit_comparison = compareHistograms(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection, "h_eff_pr;1", "run2_eff_Vit_comparison", "run 2 efficiency");


    // Thesis run 2 style prompt and non-prompt efficiencies
    TCanvas* cThesisRun2Style = new TCanvas("cThesisRun2Style", "Thesis' run 2 style efficiencies");
    cThesisRun2Style->cd();
    // dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMarkerStyle(kFullDotMedium);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMarkerColor(kPrompt+2);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetLineColor(kPrompt+2);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMinimum(0.);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->GetYaxis()->SetTitle("Acceptance#times Efficiency");
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMaximum(1.2 * std::max(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->GetMaximum(), dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->GetMaximum()));
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetMaximum(0.5);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->SetStats(0);
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->Draw();
    // dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->SetMarkerStyle(kFullDotMedium);
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->SetMarkerColor(kNonPrompt+2);
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->SetLineColor(kNonPrompt+2);
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->SetStats(0);
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->Draw("same");
    TLegend* legRun2EffThesis = new TLegend(0.65,0.65,0.8,0.8);
    legRun2EffThesis->AddEntry(dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection, Form("prompt D^{0}s"), "lpe");
    legRun2EffThesis->AddEntry(dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection, Form("non-prompt D^{0}s"), "lpe");
    legRun2EffThesis->Draw();
    latex->SetTextSize(0.03);
    latex->DrawLatex(0.15, 0.85, "D^{0}#rightarrow K^{-}#pi^{+} and charge conj.");
    latex->DrawLatex(0.15, 0.80, "in charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(0.15, 0.75, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(0.15, 0.70, Form("%.0f < p_{T,jet} < %.0f GeV/c", jetptMin, jetptMax));

    // Thesis run 3 style detector level prompt and non-prompt efficiencies
    TCanvas* cThesisRun3StyleDet = new TCanvas("cThesisRun3StyleDet", "Thesis' run 2 style efficiencies");
    cThesisRun3StyleDet->cd();
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetMarkerColor(kPrompt+2);
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetLineColor(kPrompt+2);
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetMinimum(0.);
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->GetYaxis()->SetTitle("Acceptance#times Efficiency");
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetMaximum(1.2 * std::max(dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->GetMaximum(), dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->GetMaximum()));
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetMaximum(0.5);
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->SetStats(0);
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->Draw();
    // dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->SetMarkerStyle(kFullDotMedium);
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->SetMarkerColor(kNonPrompt+2);
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->SetLineColor(kNonPrompt+2);
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->SetStats(0);
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->Draw("same");
    TLegend* legRun3EffDetThesis = new TLegend(0.65,0.65,0.8,0.8);
    legRun3EffDetThesis->AddEntry(dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection, Form("prompt D^{0}s"), "lpe");
    legRun3EffDetThesis->AddEntry(dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection, Form("non-prompt D^{0}s"), "lpe");
    legRun3EffDetThesis->Draw();
    latex->SetTextSize(0.03);
    latex->DrawLatex(0.15, 0.85, "D^{0}#rightarrow K^{-}#pi^{+} and charge conj.");
    latex->DrawLatex(0.15, 0.80, "in charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(0.15, 0.75, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(0.15, 0.70, Form("%.0f < p_{T,jet} < %.0f GeV/c", jetptMin, jetptMax));

    // Thesis response matrix projections for prompt and non-prompt
    TCanvas* cThesisResponseProjections = new TCanvas("cThesisResponseProjections", "Thesis' response matrix projections");
    cThesisResponseProjections->SetLogz(1); // Log color scale (z-axis)
    cThesisResponseProjections->Divide(2,2);
    cThesisResponseProjections->cd(1);
    dataContainer.decayOrigins[kPrompt].responseProjections[0]->SetStats(0);
    dataContainer.decayOrigins[kPrompt].responseProjections[0]->Draw("colz"); // pT,HF x pT,HF
    gPad->Update();
    const double textSize = 0.035;
    const double dy = 1.35 * textSize; // vertical step scales with font size
    const double padX = 0.05;          // horizontal inset from frame edge
    const double padY = 0.05;          // vertical inset from frame edge
    const double xL = gPad->GetLeftMargin() + padX;
    const double yT = 1.0 - gPad->GetTopMargin() - padY;
    const double xR = 1.0 - gPad->GetRightMargin() - padX;
    const double yB = gPad->GetBottomMargin() + padY;
    latex->SetNDC(); latex->SetTextFont(42); latex->SetTextSize(textSize);
    latex->SetTextAlign(13); // top-left
    latex->DrawLatex(xL, yT, "pp, #sqrt{s} = 13.6 TeV");
    latex->DrawLatex(xL, yT - dy, "Prompt D^{0}");
    latex->SetTextAlign(31); // bottom-right
    latex->DrawLatex(xR, yB + 3 * dy, "charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(xR, yB + 2 * dy, "with D^{0}#rightarrow K_{-}#pi^{+} and charge conj.");
    latex->DrawLatex(xR, yB + 1 * dy, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(xR, yB + 0 * dy, Form("%.0f < p_{T,D^{0}} < %.0f GeV/c, %.0f < p_{T,jet} < %.0f GeV/c", MCDHfPtMincut, MCDHfPtMaxcut, jetptMin, jetptMax));
    cThesisResponseProjections->cd(2);
    dataContainer.decayOrigins[kPrompt].responseProjections[1]->SetStats(0);
    dataContainer.decayOrigins[kPrompt].responseProjections[1]->Draw("colz"); // pT,jet x pT,jet
    gPad->Update();
    latex->SetTextAlign(13); // top-left
    latex->DrawLatex(xL, yT, "pp, #sqrt{s} = 13.6 TeV");
    latex->DrawLatex(xL, yT - dy, "Prompt D^{0}");
    latex->SetTextAlign(31); // bottom-right
    latex->DrawLatex(xR, yB + 3 * dy, "charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(xR, yB + 2 * dy, "with D^{0}#rightarrow K_{-}#pi^{+} and charge conj.");
    latex->DrawLatex(xR, yB + 1 * dy, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(xR, yB + 0 * dy, Form("%.0f < p_{T,D^{0}} < %.0f GeV/c, %.0f < p_{T,jet} < %.0f GeV/c", MCDHfPtMincut, MCDHfPtMaxcut, jetptMin, jetptMax));
    cThesisResponseProjections->cd(3);
    dataContainer.decayOrigins[kNonPrompt].responseProjections[0]->SetStats(0);
    dataContainer.decayOrigins[kNonPrompt].responseProjections[0]->Draw("colz"); // pT,HF x pT,HF
    gPad->Update();
    latex->SetTextAlign(13); // top-left
    latex->DrawLatex(xL, yT, "pp, #sqrt{s} = 13.6 TeV");
    latex->DrawLatex(xL, yT - dy, "Prompt D^{0}");
    latex->SetTextAlign(31); // bottom-right
    latex->DrawLatex(xR, yB + 3 * dy, "charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(xR, yB + 2 * dy, "with D^{0}#rightarrow K_{-}#pi^{+} and charge conj.");
    latex->DrawLatex(xR, yB + 1 * dy, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(xR, yB + 0 * dy, Form("%.0f < p_{T,D^{0}} < %.0f GeV/c, %.0f < p_{T,jet} < %.0f GeV/c", MCDHfPtMincut, MCDHfPtMaxcut, jetptMin, jetptMax));
    cThesisResponseProjections->cd(4);
    dataContainer.decayOrigins[kNonPrompt].responseProjections[1]->SetStats(0);
    dataContainer.decayOrigins[kNonPrompt].responseProjections[1]->Draw("colz"); // pT,jet x pT,jet
    gPad->Update();
    latex->SetTextAlign(13); // top-left
    latex->DrawLatex(xL, yT, "pp, #sqrt{s} = 13.6 TeV");
    latex->DrawLatex(xL, yT - dy, "Prompt D^{0}");
    latex->SetTextAlign(31); // bottom-right
    latex->DrawLatex(xR, yB + 3 * dy, "charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(xR, yB + 2 * dy, "with D^{0}#rightarrow K_{-}#pi^{+} and charge conj.");
    latex->DrawLatex(xR, yB + 1 * dy, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(xR, yB + 0 * dy, Form("%.0f < p_{T,D^{0}} < %.0f GeV/c, %.0f < p_{T,jet} < %.0f GeV/c", MCDHfPtMincut, MCDHfPtMaxcut, jetptMin, jetptMax));
    
    // Thesis kinematic efficiencies for prompt (top) and non-prompt (bottom) for particle (left) and detector (right) levels
    TCanvas* cThesisKinematicEff = new TCanvas("cThesisKinematicEff", "Thesis' kinematic efficiencies");
    cThesisKinematicEff->Divide(2,2);
    cThesisKinematicEff->cd(1);
    gPad->SetLogx(1);
    dataContainer.decayOrigins[kPrompt].hKinEffPart.ratio->Draw("text");
    cThesisKinematicEff->cd(2);
    gPad->SetLogx(1);
    dataContainer.decayOrigins[kPrompt].hKinEffDet.ratio->Draw("text");
    cThesisKinematicEff->cd(3);
    gPad->SetLogx(1);
    dataContainer.decayOrigins[kNonPrompt].hKinEffPart.ratio->Draw("text");
    cThesisKinematicEff->cd(4);
    gPad->SetLogx(1);
    dataContainer.decayOrigins[kNonPrompt].hKinEffDet.ratio->Draw("text");

    //
    // Storing in a single pdf file
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../Images/2-Efficiency/Run3Style/" + sEmmaBins + "/" + binning.dataPeriod + "/";
    cRun2EfficiencyPrompt->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf(",jetptMin,jetptMax));
    cFoldingPrompt->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cSelectionEfficiencies->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));
    // cSelecEffRatio->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    // cRun3_eff_Vit_comparison->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    // cRun2_den_Vit_comparison->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    // cRun2_num_Vit_comparison->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    // cRun2_eff_Vit_comparison->Print(imagePath + Form("run3_style_efficiency_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));

    // Thesis figures on separate PDF files
    cThesisRun2Style->Print(imagePath + Form("eff_run2_style_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cThesisRun3StyleDet->Print(imagePath + Form("eff_run3_style_det_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cThesisResponseProjections->Print(imagePath + Form("eff_response_projections_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cThesisKinematicEff->Print(imagePath + Form("eff_kinematic_projections_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));

    std::cout << "Histograms plotted." << std::endl;
}

void SaveData(const EfficiencyContainer& dataContainer, const BinningStruct& binning, const double& jetptMin, const double& jetptMax) {
    std::cout << "Saving data..." << std::endl;
    
    // Open output file
    TFile* fOutput = new TFile(Form("Outputs/efficiency_module_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"recreate");
    
    // --- Efficiency corrected TH3 distribution
    dataContainer.hAfterEfficiencyCorrection->Write();          // TH3: DeltaR vs. pT,jet vs. pT,D0
    dataContainer.hAfterEfficiencyCorrection_2d->Write();       // TH2: DeltaR vs. pT,jet

    // --- Prompt HF
    TDirectory* dirPrompt = fOutput->mkdir("Prompt");
    dirPrompt->mkdir("Selection");
    dirPrompt->mkdir("Kinematic");
    // Selection efficiencies
    dirPrompt->cd("Selection");
    dataContainer.decayOrigins[kPrompt].hRun2Efficiency.ratioProjection->Write("hRun2SelectionEffPrompt");
    dataContainer.decayOrigins[kPrompt].hRun3PartEfficiency.ratioProjection->Write("hRun3PartSelectionEffPrompt");
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.numeratorProjection->Write();
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.denominatorProjection->Write();
    dataContainer.decayOrigins[kPrompt].hRun3DetEfficiency.ratioProjection->Write("hRun3DetSelectionEffPrompt");
    // Kinematic
    dirPrompt->cd("Kinematic");
    dataContainer.decayOrigins[kPrompt].hKinEffPart.ratio->Write();
    dataContainer.decayOrigins[kPrompt].hKinEffDet.ratio->Write();
    
    // --- Non-prompt HF
    TDirectory* dirNonprompt = fOutput->mkdir("Nonprompt");
    dirNonprompt->mkdir("Selection");
    dirNonprompt->mkdir("Kinematic");
    // Selection efficiencies
    dirNonprompt->cd("Selection");
    dataContainer.decayOrigins[kNonPrompt].hRun2Efficiency.ratioProjection->Write("hRun2SelectionEffNonprompt");
    dataContainer.decayOrigins[kNonPrompt].hRun3PartEfficiency.ratioProjection->Write("hRun3PartSelectionEffNonprompt");
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.numeratorProjection->Write();
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.denominatorProjection->Write();
    dataContainer.decayOrigins[kNonPrompt].hRun3DetEfficiency.ratioProjection->Write("hRun3DetSelectionEffNonprompt");
    // Kinematic
    dirNonprompt->cd("Kinematic");
    dataContainer.decayOrigins[kNonPrompt].hKinEffPart.ratio->Write();
    dataContainer.decayOrigins[kNonPrompt].hKinEffDet.ratio->Write();
    
    // Also store the axes used for the histograms
    storeBinningInFile(fOutput, binning);

    fOutput->Close();
    delete fOutput;

    std::cout << "Data stored.\n";
}
