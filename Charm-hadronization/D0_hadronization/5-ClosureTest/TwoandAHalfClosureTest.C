/*
 *
 *
 * Macro for performing unfolding on prompt D0s measured 
 * data and applying correction to FeedDownSubtraction.C
 * resulting distributions.
 * 
 * 
 * 
 * 
**/

#include "../commonUtilities.h"

using namespace std;

struct TwoAndAHalfData {

    // Test 1: detector level selection efficiency
    // Detector level selection efficiency calculation
    std::pair<TH1D*,TH1D*> hDetectorSelectionEfficiency = {nullptr, nullptr};     // first = prompt, second = non-prompt
    std::pair<TH2D*,TH2D*> hNumerator = {nullptr, nullptr};                               // first = prompt, second = non-prompt
    std::pair<TH2D*,TH2D*> hDenominator = {nullptr, nullptr};                             // first = prompt, second = non-prompt
    std::pair<RooUnfoldResponse,RooUnfoldResponse> responseDenominator;         // first = prompt, second = non-prompt
    std::vector<TH2D*> hKineEffParticleDenFolding = {nullptr, nullptr, nullptr};   // particle level kinematic efficiency -> 0 = numerator, 1 = denominator, 2 = efficiency
    std::vector<TH2D*> hKineEffDetectorDenFolding = {nullptr, nullptr, nullptr};   // detector level kinematic efficiency -> 0 = numerator, 1 = denominator, 2 = efficiency
    std::pair<TH2D*,TH2D*> hDenominatorKinEffDetCorrected = {nullptr, nullptr};                    // first = prompt, second = non-prompt

    // Comparison objects
    std::pair<TH3D*,TH3D*> hTotalGen = {nullptr, nullptr};                          // raw total distribution: first = prompt, second = non-prompt
    std::pair<TH3D*,TH3D*> hTotalReco = {nullptr, nullptr};                          // corrected/folded distribution: first = prompt, second = non-prompt
    std::pair<TH3D*,TH3D*> hSelectedReco = {nullptr, nullptr};                      // reference distribution: first = prompt, second = non-prompt
    std::pair<RooUnfoldResponse,RooUnfoldResponse> responseComparison;              // first = prompt, second = non-prompt
    std::vector<TH3D*> hKineEffParticleComparison = {nullptr, nullptr, nullptr};    // particle level kinematic efficiency -> 0 = numerator, 1 = denominator, 2 = efficiency
    std::vector<TH3D*> hKineEffDetectorComparison = {nullptr, nullptr, nullptr};    // detector level kinematic efficiency -> 0 = numerator, 1 = denominator, 2 = efficiency

    // Final distributions to be compared
    std::vector<std::vector<TH1D*>> hTotalDeltaR;                                   // for each jet pT, a vector of DeltaR distributions (one for each pT,D⁰ bin)
    std::vector<std::vector<TH1D*>> hSelectedDeltaR;                                // for each jet pT, a vector of DeltaR distributions (one for each pT,D⁰ bin)

    // Test 2: particle level selection efficiency
    std::pair<TH1D*,TH1D*> hParticleSelectionEfficiency = {nullptr, nullptr};       // first = prompt, second = non-prompt
    std::pair<TH2D*,TH2D*> hNumerator_particle_level = {nullptr, nullptr};
    std::pair<TH2D*,TH2D*> hDenominator_particle_level = {nullptr, nullptr};
};

TwoAndAHalfData createHistograms(const BinningStruct& binning) {
    //
    TwoAndAHalfData dataContainer;

    //
    // --- Detector level selection efficiency calculation
    //
    // Selection efficiency objects
    dataContainer.hNumerator.first = new TH2D("hNumeratorPrompt","Numerator prompt #varepsilon_{sel}^{detector} distribution;p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hDenominator.first = new TH2D("hDenominatorPrompt","Denominator prompt #varepsilon_{sel}^{detector} distribution;p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hNumerator.second = new TH2D("hNumeratorNonprompt","Numerator non-prompt #varepsilon_{sel}^{detector} distribution;p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hDenominator.second = new TH2D("hDenominatorNonprompt","Denominator non-prompt #varepsilon_{sel}^{detector} distribution;p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hNumerator.first->Sumw2();
    dataContainer.hDenominator.first->Sumw2();
    dataContainer.hNumerator.second->Sumw2();
    dataContainer.hDenominator.second->Sumw2();
    
    // Kinematic efficiency objects
    dataContainer.hKineEffParticleDenFolding[0] = new TH2D("hKineEffParticleDenFoldingPromptNum","Numerator prompt #varepsilon_{kin}^{particle} distribution;p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    dataContainer.hKineEffParticleDenFolding[1] = new TH2D("hKineEffParticleDenFoldingPromptDen","Denominator prompt #varepsilon_{kin}^{particle} distribution;p_{T,jet}^{particle}; (GeV/c)p_{T,D^{0}}^{particle} (GeV/c)",binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    dataContainer.hKineEffDetectorDenFolding[0] = new TH2D("hKineEffDetectorDenFoldingPromptNum","Numerator prompt #varepsilon_{kin}^{detector} distribution;p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hKineEffDetectorDenFolding[1] = new TH2D("hKineEffDetectorDenFoldingPromptDen","Denominator prompt #varepsilon_{kin}^{detector} distribution;p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hKineEffParticleDenFolding[0]->Sumw2();
    dataContainer.hKineEffParticleDenFolding[1]->Sumw2();
    dataContainer.hKineEffDetectorDenFolding[0]->Sumw2();
    dataContainer.hKineEffDetectorDenFolding[1]->Sumw2();

    // Response matrix to fold the denominator distribution -> use kinematic efficiency structures to set the response binning structure on detector and particle level
    dataContainer.responseDenominator.first = RooUnfoldResponse(dataContainer.hKineEffDetectorDenFolding[0], dataContainer.hKineEffParticleDenFolding[0]);
    dataContainer.responseDenominator.second = RooUnfoldResponse(dataContainer.hKineEffDetectorDenFolding[0], dataContainer.hKineEffParticleDenFolding[0]);

    //
    // --- Particle level selection efficiency calculation (ToDo on another moment)
    //
    // Selection efficiency objects
    dataContainer.hNumerator_particle_level.first = new TH2D("hhNumerator_particle_levelPrompt","Numerator prompt #varepsilon_{sel}^{particle} distribution;p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hDenominator_particle_level.first = new TH2D("hhDenominator_particle_levelPrompt","Denominator prompt #varepsilon_{sel}^{particle} distribution;p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hNumerator_particle_level.second = new TH2D("hhNumerator_particle_levelNonprompt","Numerator non-prompt #varepsilon_{sel}^{particle} distribution;p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hDenominator_particle_level.second = new TH2D("hhDenominator_particle_levelNonprompt","Denominator non-prompt #varepsilon_{sel}^{particle} distribution;p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                                            binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hNumerator_particle_level.first->Sumw2();
    dataContainer.hDenominator_particle_level.first->Sumw2();
    dataContainer.hNumerator_particle_level.second->Sumw2();
    dataContainer.hDenominator_particle_level.second->Sumw2();

    //
    // --- Comparison objects
    //
    dataContainer.hTotalGen.first = new TH3D("hTotalGen","Total corrected #DeltaR distributions for prompt D^{0}-jets;#DeltaR^{detector};p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}} (GeV/c)",
                                              binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data(),
                                              binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                              binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    dataContainer.hSelectedReco.first = new TH3D("hSelectedReco","Selected #DeltaR distributions for prompt D^{0}-jets;#DeltaR^{detector};p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}} (GeV/c)",
                                              binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),
                                              binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                              binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hTotalGen.first->Sumw2();
    dataContainer.hSelectedReco.first->Sumw2();

    // Kinematic efficiency objects
    dataContainer.hKineEffParticleComparison[0] = new TH3D("hKineEffParticleComparisonPromptNum","Comparison numerator prompt #varepsilon_{kin}^{particle} distribution;#DeltaR^{particle};p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",
                                                           binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data(),                                                   
                                                           binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                           binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    dataContainer.hKineEffParticleComparison[1] = new TH3D("hKineEffParticleComparisonPromptDen","Comparison denominator prompt #varepsilon_{kin}^{particle} distribution;#DeltaR^{particle};p_{T,jet}^{particle} (GeV/c);p_{T,D^{0}}^{particle} (GeV/c)",
                                                           binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data(),                                                   
                                                           binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                           binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    dataContainer.hKineEffDetectorComparison[0] = new TH3D("hKineEffDetectorComparisonPromptNum","Comparison numerator prompt #varepsilon_{kin}^{detector} distribution;#DeltaR^{detector};p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",
                                                           binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),                                                   
                                                           binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                           binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hKineEffDetectorComparison[1] = new TH3D("hKineEffDetectorComparisonPromptDen","Comparison denominator prompt #varepsilon_{kin}^{detector} distribution;#DeltaR^{detector};p_{T,jet}^{detector} (GeV/c);p_{T,D^{0}}^{detector} (GeV/c)",
                                                           binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),                                                   
                                                           binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                           binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    dataContainer.hKineEffParticleComparison[0]->Sumw2();
    dataContainer.hKineEffParticleComparison[1]->Sumw2();
    dataContainer.hKineEffDetectorComparison[0]->Sumw2();
    dataContainer.hKineEffDetectorComparison[1]->Sumw2();
    
    // Response matrix to fold the denominator distribution -> use kinematic efficiency structures to set the response binning structure on detector and particle level
    dataContainer.responseComparison.first = RooUnfoldResponse(dataContainer.hKineEffDetectorComparison[0], dataContainer.hKineEffParticleComparison[0]);
    dataContainer.responseComparison.second = RooUnfoldResponse(dataContainer.hKineEffDetectorComparison[0], dataContainer.hKineEffParticleComparison[0]);

    std::cout << "Histograms created." << std::endl;

    return dataContainer;
}

void fillHistograms(TFile* fClosureInput, const BinningStruct& binning, TwoAndAHalfData& dataContainer) {
    
    std::cout << "Filling histograms..." << std::endl;
    
    // --- Define cuts
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double jetptMin = binning.ptjetBinEdges_detector[0]; // on both levels jet
    const double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1]; // on both levels jet
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0

    // --- Set TTree branch addresses
    // defining variables for accessing PARTICLE level data on TTree
    float MCPaxisDistance, MCPjetPt, MCPjetEta, MCPjetPhi;
    float MCPhfPt, MCPhfEta, MCPhfPhi, MCPhfMass, MCPhfY;
    bool MCPhfprompt;
    int MCPjetNConst;
    // defining variables for accessing DETECTOR level data on TTree
    float MCDaxisDistance, MCDjetPt, MCDjetEta, MCDjetPhi;
    float MCDhfPt, MCDhfEta, MCDhfPhi, MCDhfMass, MCDhfY;
    bool MCDhfprompt;
    // defining ML score variables for accessing the TTree
    float MCDhfMlScore0, MCDhfMlScore1, MCDhfMlScore2;
    int MCDjetNConst, MCDhfMatchedFrom, MCDhfSelectedAs;
    // Accessing TTree
    TTree* tree = (TTree*)fClosureInput->Get("CorrectionTree");
    // Check for correct access
    if (!tree) {
        cout << "Error opening correction data tree.\n";
    }
    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPaxisDistance);
    tree->SetBranchAddress("fMcJetPt",&MCPjetPt);
    tree->SetBranchAddress("fMcJetEta",&MCPjetEta);
    tree->SetBranchAddress("fMcJetPhi",&MCPjetPhi);
    tree->SetBranchAddress("fMcJetNConst",&MCPjetNConst); // float
    tree->SetBranchAddress("fMcHfPt",&MCPhfPt);
    tree->SetBranchAddress("fMcHfEta",&MCPhfEta);
    tree->SetBranchAddress("fMcHfPhi",&MCPhfPhi);
    MCPhfMass = 1.86483; // D0 rest mass in GeV/c^2
    tree->SetBranchAddress("fMcHfY",&MCPhfY);
    tree->SetBranchAddress("fMcHfPrompt",&MCPhfprompt);
    // detector level branches
    tree->SetBranchAddress("fJetHfDist",&MCDaxisDistance);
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
    tree->SetBranchAddress("fHfMlScore0",&MCDhfMlScore0);
    tree->SetBranchAddress("fHfMlScore1",&MCDhfMlScore1);
    tree->SetBranchAddress("fHfMlScore2",&MCDhfMlScore2);
    tree->SetBranchAddress("fHfMatchedFrom",&MCDhfMatchedFrom);
    tree->SetBranchAddress("fHfSelectedAs",&MCDhfSelectedAs);

    // --- Calculate particle level selection efficiency
    int nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // Generator level selection cuts
        double MCPdeltaR = MCPaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax);
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut));
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange;
        
        // Reconstruction level selection cuts
        double MCDdeltaR = MCDaxisDistance;
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb);
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = ((MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut));
        bool recoDeltaRRange = ((MCDaxisDistance >= binning.deltaRBinEdges_detector[0]) && (MCDaxisDistance < MCDDeltaRcut));
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;
        //bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoAcceptance;
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;
        bool isRealD0 = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);

        // Denominator
        if (genLevelRange) {
            if (MCPhfprompt) {
                if (MCDhfmatch && isRealD0) { // genLevelRange && MCPhfprompt && MCDhfmatch && isRealD0
                    dataContainer.hDenominator_particle_level.first->Fill(MCPjetPt,MCPhfPt);
                } else if (!MCDhfmatch) {
                    dataContainer.hDenominator_particle_level.first->Fill(MCPjetPt,MCPhfPt);
                }
            } else {
                
                if (MCDhfmatch && isRealD0) {
                    dataContainer.hDenominator_particle_level.second->Fill(MCPjetPt,MCPhfPt);
                } else if (!MCDhfmatch) {
                    dataContainer.hDenominator_particle_level.second->Fill(MCPjetPt,MCPhfPt);
                }
            }

            // Numerator
            if (isRealD0 && MCDhfmatch && recoLevelRange && passBDTcut) {
                if (MCPhfprompt) {
                    dataContainer.hNumerator_particle_level.first->Fill(MCPjetPt,MCPhfPt);
                } else {
                    dataContainer.hNumerator_particle_level.second->Fill(MCPjetPt,MCPhfPt);
                }
            }
        }

        
    }
    // Calculate the particle level selection efficiency
    TH1D* hTempProjNum = (TH1D*) dataContainer.hNumerator_particle_level.first->ProjectionY("hParticleSelectionEfficiencyPromptProjYNum");
    dataContainer.hParticleSelectionEfficiency.first = (TH1D*) hTempProjNum->Clone("hParticleSelectionEfficiencyPrompt");
    TH1D* hTempProjDen = (TH1D*) dataContainer.hDenominator_particle_level.first->ProjectionY("hParticleSelectionEfficiencyPromptProjYDen");
    dataContainer.hParticleSelectionEfficiency.first->Divide(hTempProjDen);
    dataContainer.hParticleSelectionEfficiency.first->SetTitle("Prompt D^{0} particle level selection efficiency;p_{T,D^{0}}^{gen};#varepsilon_{sel}^{particle}");
    hTempProjNum = (TH1D*) dataContainer.hNumerator_particle_level.second->ProjectionY("hParticleSelectionEfficiencyNonpromptProjYNum");
    dataContainer.hParticleSelectionEfficiency.second = (TH1D*) hTempProjNum->Clone("hParticleSelectionEfficiencyNonprompt");
    hTempProjDen = (TH1D*) dataContainer.hDenominator_particle_level.second->ProjectionY("hParticleSelectionEfficiencyNonpromptProjYNum");
    dataContainer.hParticleSelectionEfficiency.second->Divide(hTempProjDen);
    dataContainer.hParticleSelectionEfficiency.second->SetTitle("Non-prompt D^{0} particle level selection efficiency;p_{T,D^{0}}^{gen};#varepsilon_{sel}^{particle}");
    std::cout << "Particle level selection efficiency calculated." << std::endl;

    // Fill TTree with all entries
    nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // Generator level selection cuts
        double MCPdeltaR = MCPaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax);
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut));
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange;
        
        // Reconstruction level selection cuts
        double MCDdeltaR = MCDaxisDistance;
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb);
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = ((MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut));
        bool recoDeltaRRange = ((MCDaxisDistance >= binning.deltaRBinEdges_detector[0]) && (MCDaxisDistance < MCDDeltaRcut));
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;
        //bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoAcceptance;
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;
        bool isRealD0 = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);

        // Numerator of detector level selection efficiency
        if (isRealD0 && MCDhfmatch && recoLevelRange && passBDTcut) {
            if (MCPhfprompt) {
                dataContainer.hNumerator.first->Fill(MCDjetPt,MCDhfPt);
            } else {
                dataContainer.hNumerator.second->Fill(MCDjetPt,MCDhfPt);
            }
            
        }
        
        // Denominator of detector level selection efficiency at particle level to begin with
        if (genLevelRange) {
            if (MCPhfprompt) {
                if (MCDhfmatch && isRealD0) {
                    dataContainer.hDenominator.first->Fill(MCPjetPt,MCPhfPt);
                } else if (!MCDhfmatch) {
                    dataContainer.hDenominator.first->Fill(MCPjetPt,MCPhfPt);
                }
            } else {
                
                if (MCDhfmatch && isRealD0) {
                    dataContainer.hDenominator.second->Fill(MCPjetPt,MCPhfPt);
                } else if (!MCDhfmatch) {
                    dataContainer.hDenominator.second->Fill(MCPjetPt,MCPhfPt);
                }
            }
            
        }
        // Get efficiency estimate to weight the response matrix: jet pT shape is influenced by D0 pT efficiency
        int bin = dataContainer.hParticleSelectionEfficiency.first->FindBin(MCPhfPt);
        double effPromptParticle = dataContainer.hParticleSelectionEfficiency.first->GetBinContent(bin);

        if (MCDhfmatch && isRealD0 && MCPhfprompt) {
            // Response matrix
            if (genLevelRange && recoLevelRange && passBDTcut) {
                // Folding of efficiency denominator
                dataContainer.responseDenominator.first.Fill(MCDjetPt, MCDhfPt, MCPjetPt, MCPhfPt, 1 / effPromptParticle);
                
                // Folding of TH3 total distribution to be corrected
                dataContainer.responseComparison.first.Fill(MCDaxisDistance, MCDjetPt, MCDhfPt, MCPaxisDistance, MCPjetPt, MCPhfPt, 1 / effPromptParticle);
            }
            
            // Particle and detector level kinematic efficiency numerator
            if (genLevelRange && recoLevelRange) {
                // Detector level denominator
                dataContainer.hKineEffParticleDenFolding[0]->Fill(MCPjetPt, MCPhfPt);
                dataContainer.hKineEffDetectorDenFolding[0]->Fill(MCDjetPt, MCDhfPt);
                
                // Full 3D distribution
                dataContainer.hKineEffParticleComparison[0]->Fill(MCPaxisDistance, MCPjetPt, MCPhfPt);
                dataContainer.hKineEffDetectorComparison[0]->Fill(MCDaxisDistance, MCDjetPt, MCDhfPt);
            }
            

            // Particle level kinematic efficiency denominator
            if (genLevelRange) {
                dataContainer.hKineEffParticleDenFolding[1]->Fill(MCPjetPt, MCPhfPt);
                dataContainer.hKineEffParticleComparison[1]->Fill(MCPaxisDistance, MCPjetPt, MCPhfPt);
            }
            
            // Detector level kinematic efficiency denominator
            if (recoLevelRange) {
                dataContainer.hKineEffDetectorDenFolding[1]->Fill(MCDjetPt, MCDhfPt);
                dataContainer.hKineEffDetectorComparison[1]->Fill(MCDaxisDistance, MCDjetPt, MCDhfPt);
            }
        }
        
    }
    //
    // Use the INPUT TTree to fill the comparison objects
    //
    tree = (TTree*)fClosureInput->Get("InputTree");
    // Check for correct access
    if (!tree) {
        cout << "Error opening correction data tree.\n";
    }
    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPaxisDistance);
    tree->SetBranchAddress("fMcJetPt",&MCPjetPt);
    tree->SetBranchAddress("fMcJetEta",&MCPjetEta);
    tree->SetBranchAddress("fMcJetPhi",&MCPjetPhi);
    tree->SetBranchAddress("fMcJetNConst",&MCPjetNConst); // float
    tree->SetBranchAddress("fMcHfPt",&MCPhfPt);
    tree->SetBranchAddress("fMcHfEta",&MCPhfEta);
    tree->SetBranchAddress("fMcHfPhi",&MCPhfPhi);
    MCPhfMass = 1.86483; // D0 rest mass in GeV/c^2
    tree->SetBranchAddress("fMcHfY",&MCPhfY);
    tree->SetBranchAddress("fMcHfPrompt",&MCPhfprompt);
    // detector level branches
    tree->SetBranchAddress("fJetHfDist",&MCDaxisDistance);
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
    tree->SetBranchAddress("fHfMlScore0",&MCDhfMlScore0);
    tree->SetBranchAddress("fHfMlScore1",&MCDhfMlScore1);
    tree->SetBranchAddress("fHfMlScore2",&MCDhfMlScore2);
    tree->SetBranchAddress("fHfMatchedFrom",&MCDhfMatchedFrom);
    tree->SetBranchAddress("fHfSelectedAs",&MCDhfSelectedAs);

    // --- Fill comparison histograms
    nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // Generator level selection cuts
        double MCPdeltaR = MCPaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax);
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut));
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange;
        
        // Reconstruction level selection cuts
        double MCDdeltaR = MCDaxisDistance;
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb);
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = ((MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut));
        bool recoDeltaRRange = ((MCDaxisDistance >= binning.deltaRBinEdges_detector[0]) && (MCDaxisDistance < MCDDeltaRcut));
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;
        //bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoAcceptance;
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;
        bool isRealD0 = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);

        // --- Comparison histograms
        if (MCPhfprompt) {
            // Fill reference and to be corrected 3D distributions using the input TTree
            if (genLevelRange) {
                // Matched entries must not be reflections, non-matched doesn't require this check and enters automatically
                if (!MCDhfmatch || isRealD0) {
                    dataContainer.hTotalGen.first->Fill(MCPaxisDistance, MCPjetPt, MCPhfPt);
                }
            }
            if (isRealD0 && MCDhfmatch && recoLevelRange && passBDTcut) {
                dataContainer.hSelectedReco.first->Fill(MCDaxisDistance, MCDjetPt, MCDhfPt);
            }
        }
    }

    std::cout << "Histograms filled." << std::endl;
}

void calculateDetectorSelectionEfficiency(TwoAndAHalfData& dataContainer, const BinningStruct& binning) {

    // 1 - Calculate particle level kinematic efficiency
    dataContainer.hKineEffParticleDenFolding[2] = (TH2D*) dataContainer.hKineEffParticleDenFolding[0]->Clone("hKineEffParticleDenFolding");
    dataContainer.hKineEffParticleDenFolding[2]->Sumw2();
    dataContainer.hKineEffParticleDenFolding[2]->Divide(dataContainer.hKineEffParticleDenFolding[1]);

    // 2-  Apply particle level kinematic efficiency
    TH2D* hDenominatorKinEffPartCorrected = (TH2D*) dataContainer.hDenominator.first->Clone("hDenominatorKinEffPartCorrected");
    hDenominatorKinEffPartCorrected->Sumw2();
    hDenominatorKinEffPartCorrected->Multiply(dataContainer.hKineEffParticleDenFolding[2]);

    // Fold the denominator distribution
    TH2D* foldedDenominator = manualFolding(dataContainer.responseDenominator.first, hDenominatorKinEffPartCorrected, dataContainer.hNumerator.first); // last histogram won't be modified, just copied

    // Calculate detector level kinematic efficiency
    dataContainer.hKineEffDetectorDenFolding[2] = (TH2D*) dataContainer.hKineEffDetectorDenFolding[0]->Clone("hKineEffDetectorDenFolding");
    dataContainer.hKineEffDetectorDenFolding[2]->Sumw2();
    dataContainer.hKineEffDetectorDenFolding[2]->Divide(dataContainer.hKineEffDetectorDenFolding[1]);

    // Apply detector level kinematic efficiency
    dataContainer.hDenominatorKinEffDetCorrected.first = (TH2D*) foldedDenominator->Clone("hDenominatorKinEffDetCorrected");
    dataContainer.hDenominatorKinEffDetCorrected.first->Sumw2();
    dataContainer.hDenominatorKinEffDetCorrected.first->Divide(dataContainer.hKineEffDetectorDenFolding[2]);

    // Create the TH1 projections out of the TH2 distributions
    TH1D* hDenominatorKinEffDetCorrected1D = (TH1D*) dataContainer.hDenominatorKinEffDetCorrected.first->ProjectionY("hDenominatorKinEffDetCorrected1D");
    TH1D* hNumeratorKinEffDetCorrected1D = (TH1D*) dataContainer.hNumerator.first->ProjectionY("hNumeratorKinEffDetCorrected1D");

    // Divide numerator over denominator
    dataContainer.hDetectorSelectionEfficiency.first = (TH1D*) hNumeratorKinEffDetCorrected1D->Clone("hDetectorSelectionEfficiencyPrompt");
    dataContainer.hDetectorSelectionEfficiency.first->Divide(hDenominatorKinEffDetCorrected1D);

    std::cout << "Prompt detector level selection efficiency calculated." << std::endl;
}

void doDetectorComparisonTest(TwoAndAHalfData& dataContainer, const BinningStruct& binning) {
    
    // --- Total distribution

    // Calculate particle level kinematic efficiency
    dataContainer.hKineEffParticleComparison[2] = (TH3D*) dataContainer.hKineEffParticleComparison[0]->Clone("hKineEffParticleComparison");
    dataContainer.hKineEffParticleComparison[2]->Sumw2();
    dataContainer.hKineEffParticleComparison[2]->Divide(dataContainer.hKineEffParticleComparison[1]);

    // Calculate particle level kinematic efficiency
    dataContainer.hKineEffDetectorComparison[2] = (TH3D*) dataContainer.hKineEffDetectorComparison[0]->Clone("hKineEffDetectorComparison");
    dataContainer.hKineEffDetectorComparison[2]->Sumw2();
    dataContainer.hKineEffDetectorComparison[2]->Divide(dataContainer.hKineEffDetectorComparison[1]);

    // Apply particle level kinematic efficiency (multiply)
    TH3D* hTotalGenPartkineff = (TH3D*) dataContainer.hTotalGen.first->Clone("hTotalGenPartkineff");
    hTotalGenPartkineff->Multiply(dataContainer.hKineEffParticleComparison[2]);

    // Fold with 6D response matrix
    TH3D* hFoldedComparison = manualFolding(dataContainer.responseComparison.first, hTotalGenPartkineff, dataContainer.hKineEffDetectorComparison[2]);

    // Apply detector level kinematic efficiency (divide)
    dataContainer.hTotalReco.first = (TH3D*) hFoldedComparison->Clone("hTotalReco");
    dataContainer.hTotalReco.first->Divide(dataContainer.hKineEffDetectorComparison[2]);

    // --- Create selected DeltaR distributions out of the TH3 projections
    for (size_t iJetPtBin = 0; iJetPtBin < binning.ptjetBinEdges_detector.size(); iJetPtBin++) {
        // Initialize vectors of HF bins
        std::vector<TH1D*> hTotalDeltaRPerHFBin;
        std::vector<TH1D*> hSelectedDeltaRPerHFBin;
        
        // Loop over all pT,HF bins
        for (size_t iHFPtBin = 0; iHFPtBin < binning.ptHFBinEdges_detector.size(); iHFPtBin++) {            
            
            // --- Create reference DeltaR distribution (project TH3 into a TH1 for a specific jet/HF pT)
            int ptjetBin = dataContainer.hSelectedReco.first->GetYaxis()->FindBin(binning.ptjetBinEdges_detector[iJetPtBin]);
            int HFBin = dataContainer.hSelectedReco.first->GetZaxis()->FindBin(binning.ptHFBinEdges_detector[iHFPtBin]);
            // Project onto X (DeltaR) - ProjectionX honors the active Y and Z ranges set above
            TH1D* hSelected1D = (TH1D*) dataContainer.hSelectedReco.first->ProjectionX(
                Form("hSelected1D_jet%zu_HF%zu", iJetPtBin, iHFPtBin),
                ptjetBin, ptjetBin, // Y range:
                HFBin, HFBin,       // Z range:
                "e");               // compute errors
            // Store histogram
            hSelectedDeltaRPerHFBin.emplace_back(hSelected1D);

            // --- Create total DeltaR distribution (project TH3 into a TH1 for a specific jet/HF pT)
            ptjetBin = dataContainer.hTotalReco.first->GetYaxis()->FindBin(binning.ptjetBinEdges_detector[iJetPtBin]);
            HFBin = dataContainer.hTotalReco.first->GetZaxis()->FindBin(binning.ptHFBinEdges_detector[iHFPtBin]);
            // Project onto X (DeltaR) - ProjectionX honors the active Y and Z ranges set above
            TH1D* hTotal1D = (TH1D*) dataContainer.hTotalReco.first->ProjectionX(
                Form("hTotal1D_jet%zu_HF%zu", iJetPtBin, iHFPtBin),
                ptjetBin, ptjetBin, // Y range:
                HFBin, HFBin,       // Z range:
                "e");               // compute errors
            // Get corresponding efficiency given the pT,HF
            int ptHFBin = dataContainer.hDetectorSelectionEfficiency.first->FindBin(binning.ptHFBinEdges_detector[iHFPtBin]);
            double effDetPrompt = dataContainer.hDetectorSelectionEfficiency.first->GetBinContent(ptHFBin);
            // Scale total DeltaR distribution by corresponding pT,HF
            hTotal1D->Scale(effDetPrompt);
            // Store histogram
            hTotalDeltaRPerHFBin.emplace_back(hTotal1D);
        }

        // Store on data container
        dataContainer.hTotalDeltaR.emplace_back(hTotalDeltaRPerHFBin);
        dataContainer.hSelectedDeltaR.emplace_back(hSelectedDeltaRPerHFBin);
    }

}

void doParticleComparisonTest() {
    //
}

void plotHistograms(TwoAndAHalfData& dataContainer, const BinningStruct& binning) {
    
    std::cout << "Plotting histograms..." << std::endl;

    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.03);

    double jetptMin = binning.ptjetBinEdges_particle[0];
    double jetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1];

    // --- Plot particle level selection efficiency
    TCanvas* cParticleSelectionEfficiency = new TCanvas("cParticleSelectionEfficiency","Particle level selection efficiency", 1920,1080);
    cParticleSelectionEfficiency->cd();
    dataContainer.hParticleSelectionEfficiency.first->SetLineColor(kGreen+2);
    dataContainer.hParticleSelectionEfficiency.first->Draw();
    dataContainer.hParticleSelectionEfficiency.second->SetLineColor(kRed+2);
    dataContainer.hParticleSelectionEfficiency.second->Draw("same");
    TLegend* legParticleLevelSelectionEfficiency = new TLegend(0.5, 0.4, 0.7, 0.5);
    legParticleLevelSelectionEfficiency->AddEntry(dataContainer.hParticleSelectionEfficiency.first, "Prompt D^{0}", "LP");
    legParticleLevelSelectionEfficiency->AddEntry(dataContainer.hParticleSelectionEfficiency.second, "Non-prompt D^{0}", "LP");
    legParticleLevelSelectionEfficiency->Draw();

    // --- Plot detector level selection efficiency
    TCanvas* cDetectorSelectionEfficiency = new TCanvas("cDetectorSelectionEfficiency","Detector level selection efficiency", 1920,1080);
    cDetectorSelectionEfficiency->cd();
    dataContainer.hParticleSelectionEfficiency.first->SetLineColor(kGreen+2);
    dataContainer.hParticleSelectionEfficiency.first->SetLineWidth(1);
    dataContainer.hParticleSelectionEfficiency.first->Draw();
    dataContainer.hDetectorSelectionEfficiency.first->SetLineColor(kRed+2);
    dataContainer.hDetectorSelectionEfficiency.first->SetLineWidth(1);
    dataContainer.hDetectorSelectionEfficiency.first->Draw("same");
    TLegend* legDetectorLevelSelectionEfficiency = new TLegend(0.5, 0.4, 0.7, 0.5);
    legDetectorLevelSelectionEfficiency->AddEntry(dataContainer.hParticleSelectionEfficiency.first, "Particle level efficiency", "LP");
    legDetectorLevelSelectionEfficiency->AddEntry(dataContainer.hDetectorSelectionEfficiency.first, "Detector level efficiency", "LP");
    legDetectorLevelSelectionEfficiency->Draw();

    TCanvas* cDetEffPerJetpt = new TCanvas("cDetEffPerJetpt", "Detector level efficiency per jet pT", 1920, 1080);
    cDetEffPerJetpt->cd();
    TLegend* legDetEffPerJetpt = new TLegend(0.65,0.63,0.9,0.9);
    legDetEffPerJetpt->SetFillStyle(0);  // Transparent background box
    legDetEffPerJetpt->SetBorderSize(0); // Removes the border and shadow
    double maxAmp = -1.;
    double minAmp = +1.;
    std::vector<TH1D*> hDetSelEffJetptVector;
    // Calculating detector level selection efficiency for each pT,jet interval
    for (size_t iJetpt = 0; iJetpt < binning.ptjetBinEdges_detector.size() - 1; iJetpt++) {
        int jetptBin = dataContainer.hDenominatorKinEffDetCorrected.first->GetXaxis()->FindBin(binning.ptjetBinEdges_detector[iJetpt]);
        TH1D* hDetSelEffJetptDenominator = (TH1D*) dataContainer.hDenominatorKinEffDetCorrected.first->ProjectionY(Form("hDetSelEffDenJetptDenominator_%zu", iJetpt), jetptBin, jetptBin);
        TH1D* hDetSelEffJetpt = (TH1D*) dataContainer.hNumerator.first->ProjectionY(Form("hDetSelEffDenJetpt_%zu", iJetpt), jetptBin, jetptBin);
        hDetSelEffJetptDenominator->Sumw2();
        hDetSelEffJetpt->Sumw2();
        hDetSelEffJetpt->Divide(hDetSelEffJetptDenominator);
        hDetSelEffJetpt->SetLineColor(kBlack+iJetpt);
        if (hDetSelEffJetpt->GetMaximum() > maxAmp) {
            maxAmp = hDetSelEffJetpt->GetMaximum();
        }
        if (hDetSelEffJetpt->GetMinimum() < minAmp) {
            minAmp = hDetSelEffJetpt->GetMinimum();
        }
        legDetEffPerJetpt->AddEntry(hDetSelEffJetpt, Form("%.0f < p_{T,jet}^{det} < %.0f GeV/c", binning.ptjetBinEdges_detector[iJetpt], binning.ptjetBinEdges_detector[iJetpt+1]), "lp");
        hDetSelEffJetptVector.emplace_back(hDetSelEffJetpt);
    }
    // Draw fitting all amplitudes on same canvas
    for (size_t iJetpt = 0; iJetpt < binning.ptjetBinEdges_detector.size() - 1; iJetpt++) {
        if (iJetpt == 0) {
            hDetSelEffJetptVector[iJetpt]->GetYaxis()->SetRangeUser(minAmp, maxAmp);
            hDetSelEffJetptVector[iJetpt]->SetTitle("Detector level selection efficiency per jet pT interval");
            hDetSelEffJetptVector[iJetpt]->SetStats(0);
            hDetSelEffJetptVector[iJetpt]->Draw();
        } else {
            hDetSelEffJetptVector[iJetpt]->Draw("same");
        }
    }
    legDetEffPerJetpt->Draw();

    // --- Plot DeltaR distributions per pT,HF, for each pT,jet interval canvas
    std::vector<TCanvas*> cDeltaR(binning.ptjetBinEdges_detector.size() - 1);
    // Start with a square layout (or close to it)
    int nHistos = binning.deltaRBinEdges_detector.size() - 1;
    int nCols = static_cast<int>(std::ceil(std::sqrt(nHistos)));
    int nRows = static_cast<int>(std::ceil(nHistos / static_cast<double>(nCols)));
    for (size_t iJetPtBin = 0; iJetPtBin < binning.ptjetBinEdges_detector.size() - 1; iJetPtBin++) {

        // Initialize canvas
        cDeltaR[iJetPtBin] = new TCanvas(Form("cDeltaR_jet_%zu",iJetPtBin),Form("%0.f < p_{T,jet} < %0.f",binning.ptjetBinEdges_detector[iJetPtBin],binning.ptjetBinEdges_detector[iJetPtBin + 1]),1920,1080);
        cDeltaR[iJetPtBin]->Divide(nCols,nRows); // columns, lines
        std::vector<TH1D*> hSelectedDeltaRPerHFBin = dataContainer.hSelectedDeltaR[iJetPtBin];
        std::vector<TH1D*> hTotalDeltaRPerHFBin = dataContainer.hTotalDeltaR[iJetPtBin];
        // Loop over all pT,HF bins
        for (size_t iHFPtBin = 0; iHFPtBin < binning.ptHFBinEdges_detector.size() - 1; iHFPtBin++) {
            
            // Move to right pad of pT,jet canvas
            cDeltaR[iJetPtBin]->cd(iHFPtBin + 1);

            // Create subpads to plot the ratio on the bottom one
            TPad* padTop = new TPad(Form("padTop_jet%zu_HF%zu", iJetPtBin, iHFPtBin),"",0.0, 0.30,1.0, 1.0);
            TPad* padBottom = new TPad(Form("padBottom_jet%zu_HF%zu", iJetPtBin, iHFPtBin),"",0.0, 0.0,1.0, 0.30);
            padTop->SetBottomMargin(0.02);
            padBottom->SetTopMargin(0.02);
            padBottom->SetBottomMargin(0.30);
            padTop->Draw();
            padBottom->Draw();

            padTop->cd();
            // Draw reference DeltaR distribution (project TH3 into a TH1 for a specific bin)
            hSelectedDeltaRPerHFBin[iHFPtBin]->SetLineColor(kGreen+2);
            hSelectedDeltaRPerHFBin[iHFPtBin]->SetLineWidth(1);
            hSelectedDeltaRPerHFBin[iHFPtBin]->SetTitle(Form("%0.f < p_{T,D^{0}} < %0.f;#DeltaR;Entries", binning.ptHFBinEdges_detector[iHFPtBin], binning.ptHFBinEdges_detector[iHFPtBin+1]));
            hSelectedDeltaRPerHFBin[iHFPtBin]->SetStats(0);
            hSelectedDeltaRPerHFBin[iHFPtBin]->Draw();

            // Draw corrected DeltaR distribution (project TH3 into a TH1 for a specific bin)
            hTotalDeltaRPerHFBin[iHFPtBin]->SetLineColor(kRed+2);
            hTotalDeltaRPerHFBin[iHFPtBin]->SetLineWidth(1);
            hTotalDeltaRPerHFBin[iHFPtBin]->SetTitle(Form("%0.f < p_{T,D^{0}} < %0.f;#DeltaR;Entries", binning.ptHFBinEdges_detector[iHFPtBin], binning.ptHFBinEdges_detector[iHFPtBin+1]));
            hTotalDeltaRPerHFBin[iHFPtBin]->Draw("same");

            // Draw some additional information latex
            latex->DrawLatex(0.15, 0.85, Form("Projected in p_{T,jet} #in [%.0f, %.0f] GeV/c", binning.ptjetBinEdges_detector[iJetPtBin], binning.ptjetBinEdges_detector[iJetPtBin + 1]));
            // Create legend
            TLegend* legDeltarComparison = new TLegend(0.5, 0.5, 0.9, 0.7);
            legDeltarComparison->SetFillStyle(0);  // Transparent background box
            legDeltarComparison->SetBorderSize(0); // Removes the border and shadow
            legDeltarComparison->AddEntry(hSelectedDeltaRPerHFBin[iHFPtBin],"Reference (selected)","lp");
            legDeltarComparison->AddEntry(hTotalDeltaRPerHFBin[iHFPtBin],"Corrected (total scaled by #varepsilon_{sel}^{detector})","lp");
            legDeltarComparison->Draw();

            // Draw ratio
            padBottom->cd();
            TH1D* hRatio = (TH1D*) hSelectedDeltaRPerHFBin[iHFPtBin]->Clone(Form("hRatio_jet%zu_HF%zu", iJetPtBin, iHFPtBin));
            hRatio->Divide(hTotalDeltaRPerHFBin[iHFPtBin]);
            hRatio->SetTitle("");
            hRatio->GetYaxis()->SetTitle("Selected/Corrected");
            hRatio->GetXaxis()->SetTitle("#DeltaR");
            hRatio->GetYaxis()->SetNdivisions(505);
            // Axis formatting for small ratio pad
            hRatio->GetXaxis()->SetTitleSize(0.10);
            hRatio->GetXaxis()->SetLabelSize(0.08);
            hRatio->GetYaxis()->SetTitleSize(0.08);
            hRatio->GetYaxis()->SetTitleOffset(0.5);
            hRatio->GetYaxis()->SetLabelSize(0.08);
            // hRatio->SetMinimum(0.5);
            // hRatio->SetMaximum(1.5);
            hRatio->SetMarkerStyle(20);
            hRatio->SetMarkerSize(0.7);
            hRatio->SetStats(0);
            hRatio->Draw("EP");
            // Ratio = 1 line
            TLine* line = new TLine(hRatio->GetXaxis()->GetXmin(),1.0,hRatio->GetXaxis()->GetXmax(),1.0);
            line->SetLineStyle(kDashed);
            line->Draw("same");
        }
        
    }

    // Plot projections of selected data
    TCanvas* cSelected2D = new TCanvas("cSelected2D","cSelected2D", 1920, 1080);
    cSelected2D->Divide(2,2);
    cSelected2D->cd(1);
    TH2D* hSelected2Dxy = (TH2D*) dataContainer.hSelectedReco.first->Project3D("xy");
    hSelected2Dxy->Draw("colz");
    cSelected2D->cd(2);
    TH2D* hSelected2Dyz = (TH2D*) dataContainer.hSelectedReco.first->Project3D("yz");
    hSelected2Dyz->Draw("colz");
    cSelected2D->cd(3);
    TH2D* hSelected2Dzx = (TH2D*) dataContainer.hSelectedReco.first->Project3D("zx");
    hSelected2Dzx->Draw("colz");

    // Plot projections of total data
    TCanvas* cTotal2D = new TCanvas("cTotal2D","cTotal2D", 1920, 1080);
    cTotal2D->Divide(2,2);
    cTotal2D->cd(1);
    TH2D* hTotal2Dxy = (TH2D*) dataContainer.hTotalReco.first->Project3D("xy");
    hTotal2Dxy->Draw("colz");
    cTotal2D->cd(2);
    TH2D* hTotal2Dyz = (TH2D*) dataContainer.hTotalReco.first->Project3D("yz");
    hTotal2Dyz->Draw("colz");
    cTotal2D->cd(3);
    TH2D* hTotal2Dzx = (TH2D*) dataContainer.hTotalReco.first->Project3D("zx");
    hTotal2Dzx->Draw("colz");

    TCanvas* cEfficiencyDependence = new TCanvas("cEfficiencyDependence","Detector selection efficiency dependence", 1920, 1080);
    cEfficiencyDependence->Divide(2,2);
    cEfficiencyDependence->cd(1);
    TH2D* hDetSelDependence2Dxy = (TH2D*) hSelected2Dxy->Clone("hDetSelDependence2Dxy");
    hDetSelDependence2Dxy->Divide(hTotal2Dxy);
    hDetSelDependence2Dxy->SetTitle("Detector level selection efficiency dependence");
    hDetSelDependence2Dxy->Draw("colz");
    cEfficiencyDependence->cd(2);
    TH2D* hDetSelDependence2Dyz = (TH2D*) hSelected2Dyz->Clone("hDetSelDependence2Dyz");
    hDetSelDependence2Dyz->Divide(hTotal2Dyz);
    hDetSelDependence2Dyz->SetTitle("Detector level selection efficiency dependence");
    hDetSelDependence2Dyz->Draw("colz");
    cEfficiencyDependence->cd(3);
    TH2D* hDetSelDependence2Dzx = (TH2D*) hSelected2Dzx->Clone("hDetSelDependence2Dzx");
    hDetSelDependence2Dzx->Divide(hTotal2Dzx);
    hDetSelDependence2Dzx->SetTitle("Detector level selection efficiency dependence");
    hDetSelDependence2Dzx->Draw("colz");

    // Plot DeltaR distributions per pT,jet (pT,HF summed)
    TH2D* hDeltaRPerJetPtSelected2D = (TH2D*) dataContainer.hSelectedReco.first->Project3D("yx");
    TH2D* hDeltaRPerJetPtTotal2D = (TH2D*) dataContainer.hTotalReco.first->Project3D("yx");
    std::vector<TCanvas*> cDeltaRPerJetPtVector;
    for (size_t iJetptBin = 0; iJetptBin < hDeltaRPerJetPtSelected2D->GetNbinsY(); iJetptBin++) {
        std::cout << "Plotting DeltaR distribution for jet pT bin " << iJetptBin << Form(" with bin edges [%.3f, %.3f]", hDeltaRPerJetPtSelected2D->GetYaxis()->GetBinLowEdge(iJetptBin+1), hDeltaRPerJetPtSelected2D->GetYaxis()->GetBinUpEdge(iJetptBin+1)) << std::endl;
        // Create 1D projections for selected and total distributions
        TH1D* hDeltaRPerJetPtSelected1D = (TH1D*) hDeltaRPerJetPtSelected2D->ProjectionX(Form("hDeltaRPerJetPtSelected1d_%zu", iJetptBin), iJetptBin+1, iJetptBin+1);
        TH1D* hDeltaRPerJetPtTotal1D = (TH1D*) hDeltaRPerJetPtTotal2D->ProjectionX(Form("hDeltaRPerJetPtTotal1d_%zu", iJetptBin), iJetptBin+1, iJetptBin+1);

        hDeltaRPerJetPtSelected1D->SetLineColor(kGreen + 2);
        hDeltaRPerJetPtTotal1D->SetLineColor(kRed + 2);

        // Create canvas for each jet pT bin
        cDeltaRPerJetPtVector.emplace_back(new TCanvas(Form("cDeltaRPerJetPt_jet%zu", iJetptBin), Form("DeltaR distribution for %.0f < p_{T,jet} < %.0f GeV/c", binning.ptjetBinEdges_detector[iJetptBin], binning.ptjetBinEdges_detector[iJetptBin + 1]), 1920, 1080));
        cDeltaRPerJetPtVector.back()->cd();
        TPad* padTop = new TPad(Form("padTopPerjetpt_%zu", iJetptBin),"",0.0, 0.30,1.0, 1.0);
        TPad* padBottom = new TPad(Form("padBottomPerjetpt_%zu", iJetptBin),"",0.0, 0.0,1.0, 0.30);
        padTop->SetBottomMargin(0.02);
        padBottom->SetTopMargin(0.02);
        padBottom->SetBottomMargin(0.30);
        padTop->Draw();
        padBottom->Draw();

        // Draw DeltaR distributions on top pad
        padTop->cd();
        hDeltaRPerJetPtSelected1D->SetTitle("DeltaR distribution per jet pT interval;#DeltaR^{detector};Entries");
        hDeltaRPerJetPtSelected1D->SetStats(0);
        hDeltaRPerJetPtSelected1D->GetYaxis()->SetRangeUser(0.9 * std::min(hDeltaRPerJetPtSelected1D->GetMinimum(), hDeltaRPerJetPtTotal1D->GetMinimum()), 1.1 * std::max(hDeltaRPerJetPtSelected1D->GetMaximum(), hDeltaRPerJetPtTotal1D->GetMaximum()));
        hDeltaRPerJetPtSelected1D->Draw();
        hDeltaRPerJetPtTotal1D->Draw("same");
        latex->DrawLatex(0.15, 0.85, Form("Projected in p_{T,jet} #in [%.0f, %.0f] GeV/c", binning.ptjetBinEdges_detector[iJetptBin], binning.ptjetBinEdges_detector[iJetptBin + 1]));

        // Draw ratio on bottom pad
        padBottom->cd();
        TH1D* hRatio = (TH1D*) hDeltaRPerJetPtSelected1D->Clone(Form("hRatioPerJetPt_jet%zu", iJetptBin));
        hRatio->Divide(hDeltaRPerJetPtTotal1D);

        // Remove bins with inf/nan values
        for (int bin = 1; bin <= hRatio->GetNbinsX(); bin++) {
            double ratioVal = hRatio->GetBinContent(bin);
            if (std::isinf(ratioVal) || std::isnan(ratioVal)) {
                hRatio->SetBinContent(bin, 0);
                hRatio->SetBinError(bin, 0);
            }
        }

        hRatio->SetTitle("");
        hRatio->GetYaxis()->SetTitle("Selected/Total");
        hRatio->GetXaxis()->SetTitle("#DeltaR");
        hRatio->GetYaxis()->SetNdivisions(505);
        // Axis formatting for small ratio pad
        hRatio->GetXaxis()->SetTitleSize(0.10);
        hRatio->GetXaxis()->SetLabelSize(0.08);
        hRatio->GetYaxis()->SetTitleSize(0.08);
        hRatio->GetYaxis()->SetTitleOffset(0.5);
        hRatio->GetYaxis()->SetLabelSize(0.08);
        hRatio->SetMinimum(0.);
        hRatio->SetMaximum(0.6);
        //hRatio->GetYaxis()->SetRangeUser(hRatio->GetMinimum() * 0.8, hRatio->GetMaximum() * 1.2);
        hRatio->SetMarkerStyle(20);
        hRatio->SetMarkerSize(0.7);
        hRatio->SetStats(0);
        hRatio->Draw();
        // Ratio = 1 line
        TLine* line = new TLine(hRatio->GetXaxis()->GetXmin(),1.0,hRatio->GetXaxis()->GetXmax(),1.0);
        line->SetLineStyle(kDashed);
        //line->Draw("same");
    }
    
    // Plot DeltaR distributions per pT,HF (pT,jet summed)
    TH2D* hDeltaRPerHFPtSelected2D_xz = (TH2D*) dataContainer.hSelectedReco.first->Project3D("zx");
    TH2D* hDeltaRPerHFPtTotal2D_xz = (TH2D*) dataContainer.hTotalReco.first->Project3D("zx");
    std::vector<TCanvas*> cDeltaRPerHFPtVector;
    for (size_t iHFPtBin = 0; iHFPtBin < hDeltaRPerHFPtSelected2D_xz->GetNbinsY(); iHFPtBin++) {
        // Create 1D projections for selected and total distributions
        TH1D* hDeltaRPerHFPtSelected1D = (TH1D*) hDeltaRPerHFPtSelected2D_xz->ProjectionX(Form("hDeltaRPerHFPtSelected1d_%zu", iHFPtBin), iHFPtBin+1, iHFPtBin+1);
        TH1D* hDeltaRPerHFPtTotal1D = (TH1D*) hDeltaRPerHFPtTotal2D_xz->ProjectionX(Form("hDeltaRPerHFPtTotal1d_%zu", iHFPtBin), iHFPtBin+1, iHFPtBin+1);

        hDeltaRPerHFPtSelected1D->SetLineColor(kGreen + 2);
        hDeltaRPerHFPtTotal1D->SetLineColor(kRed + 2);

        // Create canvas for each jet pT bin
        cDeltaRPerHFPtVector.emplace_back(new TCanvas(Form("cDeltaRPerHFPt_hf%zu", iHFPtBin), Form("DeltaR distribution for %.0f < p_{T,HF} < %.0f GeV/c", binning.ptHFBinEdges_detector[iHFPtBin], binning.ptHFBinEdges_detector[iHFPtBin + 1]), 1920, 1080));
        cDeltaRPerHFPtVector.back()->cd();
        TPad* padTop = new TPad(Form("padTopPerhfpT_%zu", iHFPtBin),"",0.0, 0.30,1.0, 1.0);
        TPad* padBottom = new TPad(Form("padBottomPerhfpT_%zu", iHFPtBin),"",0.0, 0.0,1.0, 0.30);
        padTop->SetBottomMargin(0.02);
        padBottom->SetTopMargin(0.02);
        padBottom->SetBottomMargin(0.30);
        padTop->Draw();
        padBottom->Draw();

        // Draw DeltaR distributions on top pad
        padTop->cd();
        hDeltaRPerHFPtSelected1D->SetTitle("DeltaR distribution per HF pT interval;#DeltaR^{detector};Entries");
        hDeltaRPerHFPtSelected1D->SetStats(0);
        hDeltaRPerHFPtSelected1D->GetYaxis()->SetRangeUser(0.9 * std::min(hDeltaRPerHFPtSelected1D->GetMinimum(), hDeltaRPerHFPtTotal1D->GetMinimum()), 1.1 * std::max(hDeltaRPerHFPtSelected1D->GetMaximum(), hDeltaRPerHFPtTotal1D->GetMaximum()));
        hDeltaRPerHFPtSelected1D->Draw();
        hDeltaRPerHFPtTotal1D->Draw("same");
        latex->DrawLatex(0.15, 0.85, Form("Projected in p_{T,HF} #in [%.0f, %.0f] GeV/c", binning.ptHFBinEdges_detector[iHFPtBin], binning.ptHFBinEdges_detector[iHFPtBin + 1]));

        // Draw ratio on bottom pad
        padBottom->cd();
        TH1D* hRatio = (TH1D*) hDeltaRPerHFPtSelected1D->Clone(Form("hRatioPerHFPt_hf%zu", iHFPtBin));
        hRatio->Divide(hDeltaRPerHFPtTotal1D);

        for (int bin = 1; bin <= hRatio->GetNbinsX(); bin++) {
            double ratioVal = hRatio->GetBinContent(bin);
            if (std::isinf(ratioVal) || std::isnan(ratioVal)) {
                hRatio->SetBinContent(bin, 0);
                hRatio->SetBinError(bin, 0);
            }
        }

        hRatio->SetTitle("");
        hRatio->GetYaxis()->SetTitle("Selected/Total");
        hRatio->GetXaxis()->SetTitle("#DeltaR");
        hRatio->GetYaxis()->SetNdivisions(505);
        // Axis formatting for small ratio pad
        hRatio->GetXaxis()->SetTitleSize(0.10);
        hRatio->GetXaxis()->SetLabelSize(0.08);
        hRatio->GetYaxis()->SetTitleSize(0.08);
        hRatio->GetYaxis()->SetTitleOffset(0.5);
        hRatio->GetYaxis()->SetLabelSize(0.08);
        hRatio->SetMinimum(0.);
        hRatio->SetMaximum(0.6);
        // hRatio->GetYaxis()->SetRangeUser(hRatio->GetMinimum()*0.8, hRatio->GetMaximum()*1.2);
        hRatio->SetMarkerStyle(20);
        hRatio->SetMarkerSize(0.7);
        hRatio->SetStats(0);
        hRatio->Draw();
        // Ratio = 1 line
        TLine* line = new TLine(hRatio->GetXaxis()->GetXmin(),1.0,hRatio->GetXaxis()->GetXmax(),1.0);
        line->SetLineStyle(kDashed);
        //line->Draw("same");
    }

    //
    // Storing in a single pdf file
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../Images/5-ClosureTest/TwoAndAHalf/" + sEmmaBins + "/" + binning.dataPeriod + "/";
    cParticleSelectionEfficiency->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf(",jetptMin,jetptMax));
    cDetectorSelectionEfficiency->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cDetEffPerJetpt->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    for (size_t iCanva = 0; iCanva < cDeltaR.size(); iCanva++) {
        cDeltaR[iCanva]->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    }
    cSelected2D->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cTotal2D->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    for (size_t iCanva = 0; iCanva < cDeltaRPerJetPtVector.size(); iCanva++) {
        cDeltaRPerJetPtVector[iCanva]->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    }
    for (size_t iCanva = 0; iCanva < cDeltaRPerHFPtVector.size(); iCanva++) {
        cDeltaRPerHFPtVector[iCanva]->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    }
    cEfficiencyDependence->Print(imagePath + Form("twoAndAHalfTest_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));
    
    
}

// 1 - Unfolding closure test
void TwoandAHalfClosureTest(){
    // Execution time calculation
    time_t start, end;
    time(&start); // initial instant of program execution
    
    // Number of unfolding procedure iterations
    int iterationNumber = 8;

    // Load binning from reflections file
    TFile* fBinning = new TFile(Form("../1-SignalTreatment/Reflections/binningInfo.root"),"read");
    if (!fBinning || fBinning->IsZombie()) {
        std::cerr << "Error: Unable to open the first ROOT binning info file." << std::endl;
    }
    BinningStruct binning = retrieveBinningFromFile(fBinning);
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    double minDeltaR = binning.deltaRBinEdges_detector[0];
    double maxDeltaR = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1];
    double hfptMin = binning.ptHFBinEdges_detector[0]; //ptHFBinEdges[0] - should start from 0 or from the lowest pT,D value?
    double hfptMax = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1];

    TFile* fEfficiency = new TFile(Form("../2-Efficiency/selection_efficiency_run3style_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"read");
    if (!fEfficiency || fEfficiency->IsZombie()) {
        std::cerr << "Error: Unable to open estimated selection efficiency ROOT file." << std::endl;
    }

    // Opening files
    TFile* fClosureInput = new TFile("mc_closure_input_data_" + binning.dataPeriod + ".root","read");
    if (!fClosureInput || fClosureInput->IsZombie()) {
        std::cerr << "Error: Unable to open 1st closure input ROOT file." << std::endl;
    }

    // Create histograms to be used
    TwoAndAHalfData dataContainer = createHistograms(binning);

    // Fill the histograms
    fillHistograms(fClosureInput, binning, dataContainer);

    // Detector level selection efficiency calculation
    calculateDetectorSelectionEfficiency(dataContainer, binning);

    // Perform correction for comparison and create TH1's DeltaR distributions for each jet/HF bin
    doDetectorComparisonTest(dataContainer, binning);

    // Plot the efficiency histogram and further corrected histograms
    plotHistograms(dataContainer, binning);

    // Save corrected distributions to file
    //saveData(dataContainer, jetptMin, jetptMax, binning);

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
    TwoandAHalfClosureTest();
    return 0;
}
