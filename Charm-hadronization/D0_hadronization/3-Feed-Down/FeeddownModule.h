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
#include "../commonUtilities.h"

using namespace std;

enum DecayOrigin {
    kPrompt = 0,
    kNonPrompt,
    kNDecayOrigins
};
const TString originName[DecayOrigin::kNDecayOrigins] = {"prompt", "nonprompt"};

enum SimulationLevels {
    kParticleLevel = 0,
    kDetectorLevel,
    kNSimulationLevels
};
const TString simLevelName[SimulationLevels::kNSimulationLevels] = {"particle", "detector"};
// ---------------------- Data container struct
struct Luminosity {
    double PowhegPythia = 0;

    double Data = 0;
};
struct NonPromptPipeline {
    // POWHEG x eff_sel_particle(nonprompt)
    TH3D* truthAfterPartSelEff = nullptr;
    // divided by eff_kin_particle(nonprompt)
    TH3D* truthAfterPartKinEff = nullptr;
    // through response matrix
    TH3D* folded = nullptr;
    // divided by eff_kin_detector(nonprompt)
    TH3D* recoAfterDetKinEff = nullptr;
    // divided by eff_sel_detector(prompt)
    TH3D* recoAfterDetSelEff = nullptr;
    // L_data x BR (1 / L_mc is done in the first step)
    TH3D* scaledToData = nullptr;
    // 3D->2D projection: what gets subtracted
    TH2D* contribution2d = nullptr;

};
struct ResponseProjections {
    TH2D* deltaR  = nullptr;   // ΔR_reco   vs ΔR_gen
    TH2D* ptJet   = nullptr;   // pT,jet_reco vs pT,jet_gen
    TH2D* ptHF    = nullptr;   // pT,HF_reco  vs pT,HF_gen
};
struct KinematicEff {
    TH3D* numerator;
    TH3D* denominator;
    TH3D* ratio;
    std::vector<TH2D*> projections;
};
struct SelectionEff {
    TH1D* hSelectionEfficiency;
};
struct Efficiencies {
    std::array<KinematicEff, SimulationLevels::kNSimulationLevels> kinematic;

    std::array<SelectionEff, SimulationLevels::kNSimulationLevels> selection;
};
struct FeedDownData {
    // Selection and kinematic efficiencies
    std::array<Efficiencies,DecayOrigin::kNDecayOrigins> efficiencies;

    // Response matrix
    RooUnfoldResponse* response = nullptr;
    ResponseProjections responseProjections;    // (DeltaR x DeltaR), (pT,jet x pT,jet), (pT,HF x pT,HF)

    TH3D* hPowhegInput = nullptr;
    NonPromptPipeline pipeline;

    TH2D* hDataBeforeFeeddown = nullptr;        // background subtracted and efficiency corrected
    std::vector<TH1D*> hDataBeforeFeeddown_1ds;
    TH2D* hDataAfterFeeddown = nullptr;         // hDataBeforeFeeddown subtracted from pipeline.contribution2d
    TH2D* hFeeddownFraction = nullptr;
    std::vector<TH1D*> hFeeddownFraction_1ds;

    const double BR_D0ToPiK = 3.936e-2;         // D0->K-pi+ Branching Ratio

    Luminosity luminosities;                    // in microbarns
};


// ---------------------- Functions

// Create histograms
FeedDownData createHistograms(const BinningStruct& binning) {
    
    std::cout << "Creating histograms..." << std::endl;
    
    // Create struct to store data
    FeedDownData dataContainer;
    
    // Create 3D POWHEG data histogram
    dataContainer.hPowhegInput = new TH3D("hPowheg", "POWHEG + PYTHIA input;#DeltaR^{gen};p_{T,jet}^{gen ch} (GeV/#it{c});p_{T,D^{0}}^{gen}",
                                     binning.deltaRBinEdges_particle.size()-1, binning.deltaRBinEdges_particle.data(),
                                     binning.ptjetBinEdges_particle.size()-1, binning.ptjetBinEdges_particle.data(),
                                     binning.ptHFBinEdges_particle.size()-1, binning.ptHFBinEdges_particle.data());
    // Kinematic efficiencies: particle and detector level
    for (size_t iSimLevel = 0; iSimLevel < SimulationLevels::kNSimulationLevels; iSimLevel++) {
        // assign the correct binning for each level
        std::vector<double> deltaRBinEdges;
        std::vector<double> ptjetBinEdges;
        std::vector<double> ptHFBinEdges;
        TString sLevel = "";
        if (iSimLevel == SimulationLevels::kParticleLevel) {
            deltaRBinEdges = binning.deltaRBinEdges_particle;
            ptjetBinEdges = binning.ptjetBinEdges_particle;
            ptHFBinEdges = binning.ptHFBinEdges_particle; // additional bin for padding during the folding/unfolding
            sLevel = "gen";
        } else {
            deltaRBinEdges = binning.deltaRBinEdges_detector;
            ptjetBinEdges = binning.ptjetBinEdges_detector;
            ptHFBinEdges = binning.ptHFBinEdges_detector;
            sLevel = "reco";
        }
        // numerator
        dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[iSimLevel].numerator = new TH3D(Form("efficiency_%s_%s_numerator", originName[DecayOrigin::kNonPrompt].Data(), simLevelName[iSimLevel].Data()), Form("#epsilon_{kinematic}^{%s}'s numerator;#DeltaR^{%s};p_{T,jet}^{%s ch} (GeV/#it{c});p_{T,D^{0}}^{%s}", simLevelName[iSimLevel].Data(), sLevel.Data(), sLevel.Data(), sLevel.Data()),
                                                                                             deltaRBinEdges.size()-1, deltaRBinEdges.data(),
                                                                                             ptjetBinEdges.size()-1, ptjetBinEdges.data(),
                                                                                             ptHFBinEdges.size()-1, ptHFBinEdges.data());
        // denominator
        dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[iSimLevel].denominator = new TH3D(Form("efficiency_%s_%s_denominator", originName[DecayOrigin::kNonPrompt].Data(), simLevelName[iSimLevel].Data()), Form("#epsilon_{kinematic}^{%s}'s denominator;#DeltaR^{%s};p_{T,jet}^{%s ch} (GeV/#it{c});p_{T,D^{0}}^{%s}", simLevelName[iSimLevel].Data(), sLevel.Data(), sLevel.Data(), sLevel.Data()), 
                                                                                             deltaRBinEdges.size()-1, deltaRBinEdges.data(),
                                                                                             ptjetBinEdges.size()-1, ptjetBinEdges.data(),
                                                                                             ptHFBinEdges.size()-1, ptHFBinEdges.data());
    }
    
    // Response matrix
    dataContainer.response = new RooUnfoldResponse(dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].numerator, dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].numerator);
    
    // Projections of the response matrix
    dataContainer.responseProjections.deltaR = new TH2D("responseProjection_deltaR","Response matrix #DeltaR projection;#DeltaR^{reco};#DeltaR^{gen}",
                                                                                  binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),
                                                                                  binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data());
    dataContainer.responseProjections.ptJet = new TH2D("responseProjection_ptJet","Response matrix p_{T,jet} projection;p_{T,jet}^{reco ch};p_{T,jet}^{gen}",
                                                                                  binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                                                  binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data());
    dataContainer.responseProjections.ptHF = new TH2D("responseProjection_ptHF","Response matrix p_{T,HF} projection;p_{T,HF}^{reco};p_{T,HF}^{gen}",
                                                                                  binning.ptHFBinEdges_detector.size() - 1, binning.ptHFBinEdges_detector.data(),
                                                                                  binning.ptHFBinEdges_particle.size() - 1, binning.ptHFBinEdges_particle.data());
    std::cout << "Histograms created." << std::endl;
    return dataContainer;
}

// Fill histograms with data from files:
void fillHistograms(TFile* fEfficiency, TFile* fPowhegNonPrompt, TFile* fSimulatedMCMatched, FeedDownData& dataContainer, const double& jetptMin, const double& jetptMax, const BinningStruct& binning,
                    const std::vector<std::pair<double,double>>& customBdtCuts = {}) {
    
    // Defining cuts
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double MCPjetptMin = binning.ptjetBinEdges_particle[0]; // on both levels jet
    const double MCPjetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1]; // on both levels jet
    const double MCDjetptMin = MCPjetptMin;
    const double MCDjetptMax = MCPjetptMax;
    // const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    // const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    // const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    // const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0
    const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0

    std::cout << "Fetching selection efficiencies..." << std::endl;
    dataContainer.efficiencies[DecayOrigin::kPrompt].selection[SimulationLevels::kParticleLevel].hSelectionEfficiency = (TH1D*) fEfficiency->Get("Prompt/Selection/hRun3PartSelectionEffPrompt")->Clone("hRun3PartSelectionEffPrompt");
    dataContainer.efficiencies[DecayOrigin::kPrompt].selection[SimulationLevels::kDetectorLevel].hSelectionEfficiency = (TH1D*) fEfficiency->Get("Prompt/Selection/hRun3DetSelectionEffPrompt")->Clone("hRun3DetSelectionEffPrompt");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].selection[SimulationLevels::kParticleLevel].hSelectionEfficiency = (TH1D*) fEfficiency->Get("Nonprompt/Selection/hRun3PartSelectionEffNonprompt")->Clone("hRun3PartSelectionEffNonprompt");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].selection[SimulationLevels::kDetectorLevel].hSelectionEfficiency = (TH1D*) fEfficiency->Get("Nonprompt/Selection/hRun3DetSelectionEffNonprompt")->Clone("hRun3DetSelectionEffNonprompt");

    std::cout << "Fetching efficiency corrected (and background subtracted) TH3 distribution..." << std::endl;
    dataContainer.hDataBeforeFeeddown = (TH2D*) fEfficiency->Get("hAfterEfficiencyCorrection_2d")->Clone("hDataBeforeFeeddown");
    
    // defining variables for accessing POWHEG+PYTHIA (double) data on TTree
    double MCPDeltaR_double, MCPjetPt_double, MCPjetEta_double, MCPjetPhi_double;
    double MCPhfPt_double, MCPhfEta_double, MCPhfPhi_double, MCPhfY_double;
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

    std::cout << "Filling POWHEG input histogram..." << std::endl;
    // Accessing powheg particle level data TTree
    TTree* tree = (TTree*)fPowhegNonPrompt->Get("tree_D0");
    // Assuming histograms and tree data correspond in some way
    if (!tree) {
        std::cout << "Error opening POWHEG MC data tree.\n";
    }
    tree->SetBranchAddress("delta_r_jet",&MCPDeltaR_double);
    tree->SetBranchAddress("pt_jet",&MCPjetPt_double);
    tree->SetBranchAddress("eta_jet",&MCPjetEta_double);
    tree->SetBranchAddress("phi_jet",&MCPjetPhi_double);
    tree->SetBranchAddress("pt_cand",&MCPhfPt_double);
    tree->SetBranchAddress("eta_cand",&MCPhfEta_double);
    tree->SetBranchAddress("phi_cand",&MCPhfPhi_double);
    tree->SetBranchAddress("y_cand",&MCPhfY_double);
    for (size_t iEntry = 0; iEntry < tree->GetEntries(); iEntry++) {
        tree->GetEntry(iEntry);

        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt_double >= jetptMin) && (MCPjetPt_double < jetptMax);//, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt_double >= MCPHfPtMincut) && (MCPhfPt_double < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPDeltaR_double >= binning.deltaRBinEdges_particle[0]) && (MCPDeltaR_double < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta_double) < MCPetaCut) && (abs(MCPhfY_double) < MCPyCut);
        bool genLevelRange = genJetPtRange && genDeltaRRange && genAcceptance && genHfPtRange;

        if (genLevelRange) {
            // use Emma's run 2 cuts in case useEmmaYeatsBins is true
            if (!binning.useEmmaYeatsBins || passEmmaCut(MCPjetPt_double, MCPhfPt_double)) { // ToDo: remove Emma correspondent bins only at detector level, after all corrections, before luminosity scaling
                dataContainer.hPowhegInput->Fill(MCPDeltaR_double, MCPjetPt_double, MCPhfPt_double);
            }
        }
    }
    std::cout << "POWHEG input histogram filled." << std::endl;

    std::cout << "Filling response and kinematic histograms..." << std::endl;
    // Accessing mc matched  level data TTree
    tree = (TTree*)fSimulatedMCMatched->Get("DF_merged/O2matchtable");
    // Assuming histograms and tree data correspond in some way
    if (!tree) {
        std::cout << "Error opening matched MC data tree.\n";
    }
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
        int promptnessOrigin = MCPhfprompt ? DecayOrigin::kPrompt : DecayOrigin::kNonPrompt;          // only compute once for choosing correct histogram fill
        // Calculate efficiency particle and detector levels
        int binIndexMCP = dataContainer.efficiencies[promptnessOrigin].selection[SimulationLevels::kParticleLevel].hSelectionEfficiency->FindBin(MCPhfPt);
        double efficiencyParticle = dataContainer.efficiencies[promptnessOrigin].selection[SimulationLevels::kParticleLevel].hSelectionEfficiency->GetBinContent(binIndexMCP);
        int binIndexMCD = dataContainer.efficiencies[promptnessOrigin].selection[SimulationLevels::kDetectorLevel].hSelectionEfficiency->FindBin(MCDhfPt);
        double efficiencyDetector = dataContainer.efficiencies[promptnessOrigin].selection[SimulationLevels::kDetectorLevel].hSelectionEfficiency->GetBinContent(binIndexMCD);
        if (eventSelection) {
            // only matched entries (of real signal, not fake candidates) are used for migration description
            if (MCPhfmatch && MCDhfmatch && isRealHF && (promptnessOrigin == DecayOrigin::kNonPrompt)) {
                // 4 --- start: particle level kinematic efficiency (for run 3 style denominator efficiency folding)
                // numerator: intersection of selections
                if (genLevelRange && recoLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.efficiencies[promptnessOrigin].kinematic[SimulationLevels::kParticleLevel].numerator->Fill(MCPDeltaR, MCPjetPt, MCPhfPt); // 1. / efficiencyParticle
                }
                
                // denominator: only particle level selections
                if (genLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.efficiencies[promptnessOrigin].kinematic[SimulationLevels::kParticleLevel].denominator->Fill(MCPDeltaR, MCPjetPt, MCPhfPt); // 1. / efficiencyParticle
                }
                // 4 --- end: particle level kinematic efficiency (for run 3 style denominator efficiency folding)
                
                // 5 --- start: detector level kinematic efficiency (for run 3 style denominator efficiency folding)
                // numerator: intersection of selections
                if (genLevelRange && recoLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.efficiencies[promptnessOrigin].kinematic[SimulationLevels::kDetectorLevel].numerator->Fill(MCDDeltaR, MCDjetPt, MCDhfPt); // 1. / efficiencyDetector
                }
                
                // denominator: only detector level selections
                if (recoLevelRange && passBDTcut) { // should I use BDT cuts here?
                    dataContainer.efficiencies[promptnessOrigin].kinematic[SimulationLevels::kDetectorLevel].denominator->Fill(MCDDeltaR, MCDjetPt, MCDhfPt); // 1. / efficiencyDetector
                }
                // 5 --- end: detector level kinematic efficiency (for run 3 style denominator efficiency folding)
                
                // 6 --- start: response matrix (for run 3 style denominator efficiency folding)
                if (genLevelRange && recoLevelRange && passBDTcut) {
                    dataContainer.response->Fill(MCDDeltaR, MCDjetPt, MCDhfPt, MCPDeltaR, MCPjetPt, MCPhfPt);
                    dataContainer.responseProjections.deltaR->Fill(MCDDeltaR, MCPDeltaR);     // ΔR_reco   vs ΔR_gen
                    dataContainer.responseProjections.ptJet->Fill(MCDjetPt, MCPjetPt);        // pT,jet_reco vs pT,jet_gen
                    dataContainer.responseProjections.ptHF->Fill(MCDhfPt, MCPhfPt);           // pT,HF_reco  vs pT,HF_gen
                }
                // 6 --- end: response matrix (for run 3 style denominator efficiency folding)
            }
        } // event selection
        

    }
    std::cout << "Response and kinematic histograms filled." << std::endl;
}


void calculateKinEffAndLuminosities(TFile* fPowhegNonPrompt, TFile* fDataLumi, FeedDownData& dataContainer) {
    
    // --- Calculate particle level kinematic efficiency
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].ratio = (TH3D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].numerator->Clone("KinEffPartNonprompt");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].ratio->Divide(dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].denominator);

    // --- Calculate detector level kinematic efficiency
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].ratio = (TH3D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].numerator->Clone("KinEffDetNonprompt");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].ratio->Divide(dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].denominator);

    // --- Create kinematic efficiencies of each pair of dimensions
    // Particle level
    TH2D* hNumerator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].numerator->Project3D("xy");
    TH2D* hDenominator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].denominator->Project3D("xy");
    hNumerator->Divide(hDenominator);
    hNumerator->SetTitle("Particle level kinematic efficiency (non-prompt D^{0}'s) xy projection");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].projections.emplace_back(hNumerator);
    hNumerator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].numerator->Project3D("yz");
    hDenominator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].denominator->Project3D("yz");
    hNumerator->Divide(hDenominator);
    hNumerator->SetTitle("Particle level kinematic efficiency (non-prompt D^{0}'s) yz projection");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].projections.emplace_back(hNumerator);
    hNumerator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].numerator->Project3D("zx");
    hDenominator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].denominator->Project3D("zx");
    hNumerator->Divide(hDenominator);
    hNumerator->SetTitle("Particle level kinematic efficiency (non-prompt D^{0}'s) zx projection");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].projections.emplace_back(hNumerator);
    // Detector level
    hNumerator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].numerator->Project3D("xy");
    hDenominator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].denominator->Project3D("xy");
    hNumerator->Divide(hDenominator);
    hNumerator->SetTitle("Detector level kinematic efficiency (non-prompt D^{0}'s) xy projection");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].projections.emplace_back(hNumerator);
    hNumerator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].numerator->Project3D("yz");
    hDenominator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].denominator->Project3D("yz");
    hNumerator->Divide(hDenominator);
    hNumerator->SetTitle("Detector level kinematic efficiency (non-prompt D^{0}'s) yz projection");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].projections.emplace_back(hNumerator);
    hNumerator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].numerator->Project3D("zx");
    hDenominator = (TH2D*) dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].denominator->Project3D("zx");
    hNumerator->Divide(hDenominator);
    hNumerator->SetTitle("Detector level kinematic efficiency (non-prompt D^{0}'s) zx projection");
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].projections.emplace_back(hNumerator);


    // --- Fetch POWHEG luminosity
    // Properly fetch as a TProfile
    TProfile* pLumi = dynamic_cast<TProfile*>(fPowhegNonPrompt->Get("fHistXsection"));
    if (!pLumi) {
        std::cerr << "Error: fHistXsection is missing or not a TProfile!" << std::endl;
    }
    TTree* tree = dynamic_cast<TTree*>(fPowhegNonPrompt->Get("tree_D0"));
    std::cout << "pLumi TProfile has " << pLumi->GetEntries() << " entries, \t mean " << pLumi->GetMean(2) << " and [" << pLumi->GetTitle() << "] title." << std::endl;
    std::cout << "pLumi TProfile X-axis: " << pLumi->GetXaxis()->GetTitle() << ", Y-axis: " << pLumi->GetYaxis()->GetTitle() << std::endl;
    std::cout << "POWHEG tree entries: " << tree->GetEntries() << std::endl;  // requires tree open
    std::cout << "pLumi GetNbinsX(): " << pLumi->GetNbinsX() << std::endl;
    std::cout << "pLumi GetEffectiveEntries(): " << pLumi->GetEffectiveEntries() << std::endl;
    std::cout << "pLumi total sum of weights (per-bin): " << std::endl;
    // 1. Get the average cross section (Mean Y = 0.4263 mb)
    double sigmaPowheg_mb = pLumi->GetMean(2); // 2 specifies the Y-axis mean
    // 2. Get the total number of generated events (Entries = 2e7)
    double nEventsPowheg = pLumi->GetEntries(); // it's not the same number of entries on the D0 TTree
    // 3. Calculate MC Luminosity in mb^-1
    // L = 20,000,000 / 0.4263 mb = ~4.69e7 mb^-1
    double powhegLuminosity_mb = nEventsPowheg / sigmaPowheg_mb;
    // 4. Convert to ub^-1 for consistency with data (1 mb^-1 = 1000 ub^-1)
    double powhegLuminosity_ub = powhegLuminosity_mb / 1000.0;

    // --- Fetch DATA luminosity
    // Get general histogram
    TH1D* hLumiGeneral = (TH1D*) fDataLumi->Get("jet-luminosity-calculator/counter");

    // Bunch crossings counting
    int binIndex = hLumiGeneral->GetXaxis()->FindBin("BC+TVX"); // Find the bin index for the specified bin name
    long long bcTVXSum = hLumiGeneral->GetBinContent(binIndex); // Use long long to avoid integer overflow loops

    // Collisions counting
    binIndex = hLumiGeneral->GetXaxis()->FindBin("Coll+TVX+VtxZ+Sel8");
    long long selectionSum = hLumiGeneral->GetBinContent(binIndex);
    binIndex = hLumiGeneral->GetXaxis()->FindBin("Coll+TVX"); 
    long long collTVXSum = hLumiGeneral->GetBinContent(binIndex);

    // Interaction cross section for TVX trigger in pp @ 13.6 TeV (in microbarns)
    const double csTVX_ub = 0.0594e6;

    // Train selection efficiency correction
    double efficiencyFactor = 0.0;
    if (collTVXSum > 0) {
        efficiencyFactor = static_cast<double>(selectionSum) / static_cast<double>(collTVXSum);
    }

    // L = (N_BC / sigma_trigger) * efficiency
    double dataLuminosity_ub = (static_cast<double>(bcTVXSum) / csTVX_ub) * efficiencyFactor;

    // Store in data container
    dataContainer.luminosities.PowhegPythia = powhegLuminosity_ub;
    dataContainer.luminosities.Data = dataLuminosity_ub;

    std::cout << "POWHEG luminosity = " << powhegLuminosity_ub << " ub^-1" << std::endl;
    std::cout << "Data luminosity = " << dataLuminosity_ub << " ub^-1" << std::endl;
}

void smearGeneratorData(FeedDownData& dataContainer) {
    
    // ---------------------------------------------------------
    // 1. Scale powheg input by inverse of the POWHEG luminosity
    // ---------------------------------------------------------
    dataContainer.pipeline.truthAfterPartSelEff = (TH3D*) dataContainer.hPowhegInput->Clone("truthAfterPartSelEff");
    dataContainer.pipeline.truthAfterPartSelEff->SetTitle("");
    dataContainer.pipeline.truthAfterPartSelEff->Scale(1. / dataContainer.luminosities.PowhegPythia);

    // ---------------------------------------------------------
    // 2. Scale powheg input by selection non-prompt particle efficiency
    // ---------------------------------------------------------
    scale3DByEfficiency(dataContainer.pipeline.truthAfterPartSelEff, dataContainer.efficiencies[DecayOrigin::kNonPrompt].selection[SimulationLevels::kParticleLevel].hSelectionEfficiency, "direct");

    // ---------------------------------------------------------
    // 3. Apply particle level kinematic efficiency (multiply)
    // ---------------------------------------------------------
    dataContainer.pipeline.truthAfterPartKinEff = (TH3D*) dataContainer.pipeline.truthAfterPartSelEff->Clone("truthAfterPartKinEff");
    dataContainer.pipeline.truthAfterPartKinEff->SetTitle("");
    dataContainer.pipeline.truthAfterPartKinEff->Multiply(dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].ratio);

    // ---------------------------------------------------------
    // 4. Fold with the response matrix
    // ---------------------------------------------------------
    dataContainer.pipeline.folded = manualFolding(*dataContainer.response, 
                                                  dataContainer.pipeline.truthAfterPartKinEff, 
                                                  dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].numerator,
                                                  "folded");
    dataContainer.pipeline.folded->SetTitle("Just folded");
    // ---------------------------------------------------------
    // 5. Apply detector level kinematic efficiency (divide)
    // ---------------------------------------------------------
    dataContainer.pipeline.recoAfterDetKinEff = (TH3D*) dataContainer.pipeline.folded->Clone("recoAfterDetKinEff");
    dataContainer.pipeline.recoAfterDetKinEff->SetTitle("");
    dataContainer.pipeline.recoAfterDetKinEff->Divide(dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].ratio);

    // ---------------------------------------------------------
    // 6. Scale by the inverse of selection prompt detector level efficiency
    // ---------------------------------------------------------
    dataContainer.pipeline.recoAfterDetSelEff = (TH3D*) dataContainer.pipeline.recoAfterDetKinEff->Clone("recoAfterDetSelEff");
    scale3DByEfficiency(dataContainer.pipeline.recoAfterDetSelEff, dataContainer.efficiencies[DecayOrigin::kPrompt].selection[SimulationLevels::kDetectorLevel].hSelectionEfficiency, "inverse");
    dataContainer.pipeline.recoAfterDetSelEff->SetTitle("");

    // ---------------------------------------------------------
    // 7. Scale by DATA luminosity and Branching Ratio of the interest decay channel
    // ---------------------------------------------------------
    dataContainer.pipeline.scaledToData = (TH3D*) dataContainer.pipeline.recoAfterDetSelEff->Clone("scaledToData");
    dataContainer.pipeline.scaledToData->Scale(dataContainer.luminosities.Data * dataContainer.BR_D0ToPiK);
    dataContainer.pipeline.scaledToData->SetTitle("Non-prompt corrected distribution");

    // ---------------------------------------------------------
    // 7. Project onto a TH2 DeltaR vs. pT,jet distribution
    // ---------------------------------------------------------
    dataContainer.pipeline.contribution2d = (TH2D*) dataContainer.pipeline.scaledToData->Project3D("yxe");
}

void subtractNonprompts(FeedDownData& dataContainer, const BinningStruct& binning) {
    
    // Check that dimensions of the histograms are consistent
    if (dataContainer.hDataBeforeFeeddown->GetXaxis()->GetNbins() != dataContainer.pipeline.contribution2d->GetXaxis()->GetNbins() ||
        dataContainer.hDataBeforeFeeddown->GetYaxis()->GetNbins() != dataContainer.pipeline.contribution2d->GetYaxis()->GetNbins()) {
        std::cerr << "ERROR: binning mismatch between data and non-prompt contribution." << std::endl;
        return;
    }
    
    //---- Subtract non-prompt contribution from the signal distribution
    dataContainer.hDataAfterFeeddown = (TH2D*) dataContainer.hDataBeforeFeeddown->Clone("hDataAfterFeeddown");
    dataContainer.hDataAfterFeeddown->Add(dataContainer.pipeline.contribution2d, -1);
    //--------------------------------------------------------------------

    // --- Calculate non-prompt fraction
    dataContainer.hFeeddownFraction = (TH2D*) dataContainer.pipeline.contribution2d->Clone("hFeeddownFraction");
    dataContainer.hFeeddownFraction->Divide(dataContainer.hDataBeforeFeeddown);

    // --- Create TH1 fractions for each interval of pT,jet
    dataContainer.hDataBeforeFeeddown_1ds.reserve(dataContainer.hDataBeforeFeeddown->GetNbinsY());
    dataContainer.hFeeddownFraction_1ds.reserve(dataContainer.hFeeddownFraction->GetNbinsY());
    if ((binning.ptjetBinEdges_detector.size() - 1) != dataContainer.hFeeddownFraction->GetNbinsY()) {
        std::cout << "ERROR: jet pT binning has different dimension than TH2 histograms." << std::endl;
    }
    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1; iJetPt++) {
        // Create projections
        dataContainer.hDataBeforeFeeddown_1ds.emplace_back(dataContainer.hDataBeforeFeeddown->ProjectionX(Form("hDataBeforeFeeddown_1ds_jetpt_%.0f_%.0f", binning.ptjetBinEdges_detector[iJetPt], binning.ptjetBinEdges_detector[iJetPt+1]), iJetPt+1, iJetPt+1));
        dataContainer.hFeeddownFraction_1ds.emplace_back(dataContainer.hFeeddownFraction->ProjectionX(Form("hFeeddownFraction_1ds_jetpt_%.0f_%.0f", binning.ptjetBinEdges_detector[iJetPt], binning.ptjetBinEdges_detector[iJetPt+1]), iJetPt+1, iJetPt+1));
    }
}

void plotHistograms(FeedDownData& dataContainer, const double& jetptMin, const double& jetptMax, const BinningStruct& binning) {
    std::cout << "Plotting histograms..." << std::endl;
    
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double MCPjetptMin = binning.ptjetBinEdges_particle[0]; // on both levels jet
    const double MCPjetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1]; // on both levels jet
    // const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    // const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    // const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    // const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0
    const double MCPHfPtMincut = binning.ptHFBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFBinEdges_particle[binning.ptHFBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFBinEdges_detector[binning.ptHFBinEdges_detector.size() - 1]; // on detector level D0

    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.03);
    latex->SetTextFont(42); // 42 = Helvetica normal (not bold); 62 = Helvetica bold

    // Response matrix and projections
    TCanvas* cResponseMatrices = new TCanvas("cResponseMatrices", "Response matrices");
    cResponseMatrices->Divide(2,2);
    cResponseMatrices->cd(1);
    dataContainer.responseProjections.deltaR->Draw("colz");
    cResponseMatrices->cd(2);
    dataContainer.responseProjections.ptJet->Draw("colz");
    cResponseMatrices->cd(3);
    dataContainer.responseProjections.ptHF->Draw("colz");
    cResponseMatrices->cd(4);
    const TH2* hresponse2D = dataContainer.response->Hresponse();
    TH2D* hresponse2DClone = static_cast<TH2D*>(hresponse2D->Clone("hResponse2D"));
    hresponse2DClone->SetTitle("2D response matrix from 6D RooUnfoldResponse - non-prompt D^{0}'s;3D Reconstructed;3D Truth");
    hresponse2DClone->SetStats(0);
    hresponse2DClone->Draw("colz");

    // Kinematic efficiencies
    TCanvas* cKinEffParticle = new TCanvas("cKinEffParticle", "Particle level kinematic efficiencies");
    cKinEffParticle->Divide(2,2);
    cKinEffParticle->cd(1);
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].projections[0]->Draw("text");
    cKinEffParticle->cd(2);
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].projections[1]->Draw("text");
    cKinEffParticle->cd(3);
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kParticleLevel].projections[2]->Draw("text");

    TCanvas* cKinEffDetector = new TCanvas("cKinEffDetector", "Detector level kinematic efficiencies");
    cKinEffDetector->Divide(2,2);
    cKinEffDetector->cd(1);
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].projections[0]->Draw("text");
    cKinEffDetector->cd(2);
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].projections[1]->Draw("text");
    cKinEffDetector->cd(3);
    dataContainer.efficiencies[DecayOrigin::kNonPrompt].kinematic[SimulationLevels::kDetectorLevel].projections[2]->Draw("text");

    TCanvas* cNonpromptContribution = new TCanvas("cNonpromptContribution", "Non-prompt contribution ");
    cNonpromptContribution->Divide(2,2);
    cNonpromptContribution->cd(1);
    dataContainer.pipeline.scaledToData->Draw();
    cNonpromptContribution->cd(2);
    dataContainer.pipeline.contribution2d->Draw();
    cNonpromptContribution->cd(3);
    dataContainer.hPowhegInput->Draw();

    TCanvas* cPipeline = new TCanvas("cPipeline", "Folding pipeline");
    cPipeline->Divide(4,2);
    cPipeline->cd(1);
    dataContainer.pipeline.truthAfterPartSelEff->Draw();
    cPipeline->cd(2);
    dataContainer.pipeline.truthAfterPartKinEff->Draw();
    cPipeline->cd(3);
    dataContainer.pipeline.folded->Draw();
    cPipeline->cd(4);
    dataContainer.pipeline.recoAfterDetKinEff->Draw();
    cPipeline->cd(5);
    dataContainer.pipeline.recoAfterDetSelEff->Draw();
    cPipeline->cd(6);
    dataContainer.pipeline.scaledToData->Draw();
    cPipeline->cd(7);
    dataContainer.pipeline.contribution2d->Draw();

    // Feed-down fraction for each jet pT bin
    std::vector<TCanvas*> cNonpromptFractionJetPtBin;
    cNonpromptFractionJetPtBin.reserve(dataContainer.hFeeddownFraction->GetNbinsY());
    double fractionMax = -TMath::Infinity();
    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1; iJetPt++) {
        // Create canvas
        cNonpromptFractionJetPtBin.emplace_back(new TCanvas(Form("cNonpromptFractionJetPtBin_%zu", iJetPt), Form("Non-prompt fraction jet bin %zu", iJetPt)));
        cNonpromptFractionJetPtBin.back()->cd();
        // Plot feed-down fraction
        dataContainer.hFeeddownFraction_1ds[iJetPt]->GetYaxis()->SetTitle("non-prompt D^{0} fraction");
        dataContainer.hFeeddownFraction_1ds[iJetPt]->SetLineColor(TColor::GetColorDark(iJetPt+2));
        dataContainer.hFeeddownFraction_1ds[iJetPt]->Draw();
        latex->DrawLatex(0.15, 0.85, "pp, #sqrt{s} = 13.6 TeV");
        latex->DrawLatex(0.15, 0.80, "D^{0}#rightarrow K^{-}#pi^{+} and charge conj.");
        latex->DrawLatex(0.15, 0.75, "in charged jets, anti-k_{T}, R = 0.4");
        latex->DrawLatex(0.15, 0.70, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
        latex->DrawLatex(0.15, 0.65, Form("%.0f < p_{T,jet} < %.0f GeV/c", binning.ptjetBinEdges_detector[iJetPt], binning.ptjetBinEdges_detector[iJetPt+1]));

        // calculate minimum and maximum of all histograms
        if (dataContainer.hFeeddownFraction_1ds[iJetPt]->GetMaximum() > fractionMax) {
            fractionMax = dataContainer.hFeeddownFraction_1ds[iJetPt]->GetMaximum();
        }
    }
    // Also create a canvas for all bins on the same pad
    TCanvas* cNonpromptFractionAll = new TCanvas("cNonpromptFractionAll", "Non-prompt fraction for all jet pT,D0 bins");
    TLegend* legNonpromptFraction = new TLegend(0.5,0.70,0.75,0.90);
    legNonpromptFraction->SetBorderSize(0);   // Removes the black border box and shadow
    legNonpromptFraction->SetFillStyle(0);    // Makes the background completely transparent (hollow)
    cNonpromptFractionAll->cd();
    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1; iJetPt++) {
        if (iJetPt == 0) {
            dataContainer.hFeeddownFraction_1ds[iJetPt]->SetStats(0);
            dataContainer.hFeeddownFraction_1ds[iJetPt]->GetYaxis()->SetRangeUser(0., 1.); // (0., fractionMax)
            dataContainer.hFeeddownFraction_1ds[iJetPt]->SetTitle("");
            dataContainer.hFeeddownFraction_1ds[iJetPt]->Draw();
        } else {
            dataContainer.hFeeddownFraction_1ds[iJetPt]->Draw("same");
        }
        legNonpromptFraction->AddEntry(dataContainer.hFeeddownFraction_1ds[iJetPt],Form("%.0f < p_{T,jet} < %.0f GeV/c", binning.ptjetBinEdges_detector[iJetPt], binning.ptjetBinEdges_detector[iJetPt+1]),"lpe");
    }
    legNonpromptFraction->Draw();
    latex->DrawLatex(0.15, 0.85, "pp, #sqrt{s} = 13.6 TeV");
    latex->DrawLatex(0.15, 0.80, "D^{0}#rightarrow K^{-}#pi^{+} and charge conj.");
    latex->DrawLatex(0.15, 0.75, "in charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(0.15, 0.70, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));

    // Corrected final distribution
    TCanvas* cAfterFeeddown = new TCanvas("cAfterFeeddown", "Final corrected distribution");
    cAfterFeeddown->cd();
    gPad->SetLogz(1);
    dataContainer.hDataAfterFeeddown->SetStats(0);
    dataContainer.hDataAfterFeeddown->SetTitle("Feed-down subtracted data");
    dataContainer.hDataAfterFeeddown->Draw("colz");
    latex->SetTextColor(kWhite);
    latex->DrawLatex(0.15, 0.85, "pp, #sqrt{s} = 13.6 TeV");
    latex->DrawLatex(0.15, 0.80, "D^{0}#rightarrow K^{-}#pi^{+} and charge conj.");
    latex->DrawLatex(0.15, 0.75, "in charged jets, anti-k_{T}, R = 0.4");
    latex->DrawLatex(0.15, 0.70, Form("|y_{D^{0}}| < %.1f, |#eta_{jet}| < %.1f - R", MCDyCut, 0.9));
    latex->DrawLatex(0.15, 0.65, Form("%.0f < p_{T,D^{0}} < %.0f GeV/c", MCDHfPtMincut, MCDHfPtMaxcut));

    std::cout << "hDataBeforeFeeddown  X=" << dataContainer.hDataBeforeFeeddown->GetXaxis()->GetTitle()
        << "  Y=" << dataContainer.hDataBeforeFeeddown->GetYaxis()->GetTitle() << std::endl;
    std::cout << "contribution2d       X=" << dataContainer.pipeline.contribution2d->GetXaxis()->GetTitle()
        << "  Y=" << dataContainer.pipeline.contribution2d->GetYaxis()->GetTitle() << std::endl;

    //
    // Storing in a single pdf file
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../Images/3-Feed-Down/" + sEmmaBins + "/" + binning.dataPeriod + "/";
    cResponseMatrices->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf(",jetptMin,jetptMax));
    cKinEffParticle->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cKinEffDetector->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cNonpromptContribution->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cPipeline->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cNonpromptFractionAll->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cAfterFeeddown->Print(imagePath + Form("feeddown_module_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));

    // Thesis figures on separate PDF files
    cNonpromptFractionAll->Print(imagePath + Form("nonprompt_fraction_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cAfterFeeddown->Print(imagePath + Form("after_feeddown_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));

    std::cout << "Histograms plotted." << std::endl;
}

void saveData(FeedDownData& dataContainer, const double& jetptMin, const double& jetptMax, const BinningStruct& binning) {
    std::cout << "Storing output to .root file..." << std::endl;

    // Open output file
    TFile* fOutput = new TFile(Form("Outputs/feeddown_module_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"recreate");
    
    dataContainer.hDataAfterFeeddown->Write();
    TDirectory* dirFraction = fOutput->mkdir("Fraction");
    dirFraction->cd();
    dataContainer.hFeeddownFraction->Write();
    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_detector.size() - 1; iJetPt++) {
        dataContainer.hFeeddownFraction_1ds[iJetPt]->Write();
    }

    // Also store the axes used for the histograms
    storeBinningInFile(fOutput, binning);

    fOutput->Close();
    delete fOutput;

    std::cout << "Data stored.\n";
}

