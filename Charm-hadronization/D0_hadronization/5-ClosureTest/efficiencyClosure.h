/*
 * Macro for performing selection efficiency estimation and correction to second closure test
 * 
 * 
 * 
 * Author: Christian Reckziegel
**/

using namespace std;

struct EfficiencyData {
    //
    // Run 2 style efficiency
    //
    std::vector<TH1D*> hMcpPt;
    std::vector<TH1D*> hMcdPt;
    std::vector<TH1D*> hSelEff_run2style;
    TH3D* hMcpPt_vs_ptJet_vs_deltaR;
    TH3D* hMcdPt_vs_ptJet_vs_deltaR;
    TH3D* hSelEff_run2style3d;
    std::vector<TH1D*> hSelEff_run2style_per_jetpt;
    std::vector<TH1D*> hSelEff_run2style_per_deltaR;

    //
    // Run 3 particle level selection efficiency
    //
    TH1D* hDenominator_prompt_part_run3style;
    TH1D* hNumerator_prompt_part_run3style;
    TH1D* hEfficiency_prompt_part_run3style;                    // prompt D0 selection efficiency histogram
    TH2D* hDenominator_prompt_part_run3style_perJetPt;
    TH2D* hNumerator_prompt_part_run3style_perJetPt;
    TH2D* hEfficiency_prompt_part_run3style_perJetPt;
    TH1D* hDenominator_nonprompt_part_run3style;
    TH1D* hNumerator_nonprompt_part_run3style;
    TH1D* hEfficiency_nonprompt_part_run3style;                 // non-prompt D0 selection efficiency histogram
    
    //
    // Run 3 style detector level selection efficiency
    //
    
    // Yield 2D histograms: pT,jet vs pT,D: first = prompt D0 data distribution, second = non-prompt D0 distribution
    std::pair<TH2D*, TH2D*> hYieldTruth;                        // all particle level entries (denominator): will be kinematically corrected and folded
    std::pair<TH2D*, TH2D*> hYieldMeasured;                     // detector level entries (numerator): went over smearing effects and passed the selection cuts

    // Response matrices
    std::pair<RooUnfoldResponse, RooUnfoldResponse> response;               // first = prompt D0s, second = non-prompt D0s
    std::pair<std::vector<TH2D*>, std::vector<TH2D*>> responseProjections;  // response projections matrix: first = prompt D^{0}, second = non-prompt D^{0}

    //
    // Kinematic efficiency histograms: first = prompt D0s, second = non-prompt D0s
    //
    // Response range
    std::pair<TH2D*, TH2D*> hKEffResponseParticle; // response range, particle level entries
    std::pair<TH2D*, TH2D*> hKEffResponseDetector; // response range, detector level entries
    // Response range / total particle range
    std::pair<TH2D*, TH2D*> hKEffTruthTotalParticle; // total truth range, particle level entries
    std::pair<TH2D*, TH2D*> hKEffResponseParticle_Over_TotalParticle; // first = prompt D0s, second = non-prompt D0s
    // Response range / total detector range
    std::pair<TH2D*, TH2D*> hKEffRecoTotalDetector; // total reco range, detector level entries
    std::pair<TH2D*, TH2D*> hKEffResponseDetector_Over_TotalDetector; // first = prompt D0s, second = non-prompt D0s

    // All particle level entries with corrections applied (kinematically corrected and folded)
    std::pair<TH2D*, TH2D*> hYieldTruthCorrected;

    // Final distributions to be treated and divided at the end: first = prompt D0s, second = non-prompt D0s
    std::pair<TH2D*, TH2D*> hNumeratorRun3Style; // detector level entries: went over smearing effects and passed the selection cuts
    std::pair<TH2D*, TH2D*> hDenominatorRun3Style; // all particle level entries: will be kinematically corrected and folded

    // Denominator original and corrected pT histograms: projection of the 2D histograms
    std::pair<TH1D*, TH1D*> hHfPtYieldTruth;
    std::pair<TH1D*, TH1D*> hHfPtYieldTruthCorrected;

    //
    // Final efficiency histograms (numerator / denominator): first = prompt D0s, second = non-prompt D0s
    //
    std::pair<TH1D*, TH1D*> hSelectionEfficiency; // efficiency = numerator / denominator
    std::vector<TH1D*> hSelEff_run3style = {nullptr, nullptr};

    // Investigation histograms
    TH1D* hBDTBackgroundScore;

    // Efficiency corrected data (after background subtraction and now efficiency)
    std::pair<TH3D*, TH2D*> hEfficiencyDataBeforeCorrection;
    //std::pair<TH3D*, TH2D*> hEfficiencyDataBeforeCorrectionWithKinEff; // ToDo
    std::pair<TH3D*, TH2D*> hEfficiencyCorrectedData;
    //std::pair<TH3D*, TH2D*> hEfficiencyCorrectedDataWithKinEff; // ToDo

    // Oracle objects
    std::pair<TH3D*, TH2D*> hEfficiencyCorrectedDataMCPOracle;
    std::pair<TH3D*, TH2D*> hEfficiencyCorrectedDataMCDOracle; // folded distribution can be compared to hEfficiencyCorrectedData
    std::pair<RooUnfoldResponse, RooUnfoldResponse> responseComparison;
    std::vector<TH3D*> hKineEffParticleComparison = {nullptr, nullptr, nullptr};    // particle level kinematic efficiency -> 0 = numerator, 1 = denominator, 2 = efficiency
    std::vector<TH3D*> hKineEffDetectorComparison = {nullptr, nullptr, nullptr};
};

// Estimate the selection efficiency from detector level MC data (run 2 style)
EfficiencyData run2StyleEfficiency(TFile* fClosureInput, const BinningStruct& binning) { // modified testing version
    
    EfficiencyData histStruct;

    // The output object of efficiencies: inclusive, prompt only, non-prompt only
    std::vector<TH1D*> hSelEff_run2style;

    // 1 ----- Create pT,D histograms for efficiency calculation (3 cases: inclusive = 0, prompt only = 1, non-prompt only = 2)
    int histCaseNum = 3;
    for (size_t i = 0; i < histCaseNum; ++i) {
        histStruct.hMcpPt.push_back(new TH1D(Form("mcp_pt_%zu",i), ";#it{p}_{T,D}^{truth};dN^{truth}", binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data()));
        histStruct.hMcpPt[i]->SetMarkerColor(kBlack);
        histStruct.hMcpPt[i]->SetLineColor(kBlack);
        histStruct.hMcpPt[i]->SetMarkerStyle(kOpenCircle);
        histStruct.hMcpPt[i]->Sumw2();
        histStruct.hMcpPt[i]->SetStats(0);
        histStruct.hMcdPt.push_back(new TH1D(Form("mcd_pt_%zu",i), ";#it{p}_{T,D}^{reco};dN^{reco}", binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data()));
        histStruct.hMcdPt[i]->SetMarkerColor(kBlue);
        histStruct.hMcdPt[i]->SetLineColor(kBlue);
        histStruct.hMcdPt[i]->SetMarkerStyle(kFullCircle);
        histStruct.hMcdPt[i]->Sumw2();
        histStruct.hMcdPt[i]->SetStats(0);
    }
    // 3D run 2 style efficiency pT,HF vs DeltaR (check deltaR dependence)
    histStruct.hMcpPt_vs_ptJet_vs_deltaR = new TH3D("hMcpPt_vs_ptJet_vs_deltaR", "Run 2 style prompt 3D efficiency;#it{p}_{T,D}^{truth};#it{p}_{T,jet}^{truth};#DeltaR^{truth}",binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data(), binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data());
    histStruct.hMcpPt_vs_ptJet_vs_deltaR->Sumw2();
    histStruct.hMcpPt_vs_ptJet_vs_deltaR->SetStats(0);
    histStruct.hMcdPt_vs_ptJet_vs_deltaR = new TH3D("hMcdPt_vs_ptJet_vs_deltaR", "Run 2 style prompt 3D efficiency;#it{p}_{T,D}^{reco};#it{p}_{T,jet}^{reco};#DeltaR^{reco}",binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data(), binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data());
    histStruct.hMcdPt_vs_ptJet_vs_deltaR->Sumw2();
    histStruct.hMcdPt_vs_ptJet_vs_deltaR->SetStats(0);

    // Run 3 style particle level prompt selection efficiency histograms
    histStruct.hDenominator_prompt_part_run3style = new TH1D("mcp_pt_prompt_part_run3style", ";#it{p}_{T,D^{0}}^{truth};Entries", binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hDenominator_prompt_part_run3style->SetMarkerStyle(kOpenCircle);
    histStruct.hDenominator_prompt_part_run3style->Sumw2();
    histStruct.hDenominator_prompt_part_run3style->SetStats(0);
    histStruct.hNumerator_prompt_part_run3style = new TH1D("mcd_pt_prompt_det_run3style", ";#it{p}_{T,D^{0}}^{truth};Entries", binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hNumerator_prompt_part_run3style->SetMarkerStyle(kOpenCircle);
    histStruct.hNumerator_prompt_part_run3style->SetMarkerColor(kBlue);
    histStruct.hNumerator_prompt_part_run3style->SetLineColor(kBlue);
    histStruct.hNumerator_prompt_part_run3style->Sumw2();
    histStruct.hNumerator_prompt_part_run3style->SetStats(0);

    // Run 3 style 2D particle level prompt selection efficiency histograms per jet pT interval
    histStruct.hDenominator_prompt_part_run3style_perJetPt = new TH2D("mcp_pt_prompt_part_run3style_2D", ";#it{p}_{T,jet}^{truth}#it{p}_{T,D^{0}}^{truth}", binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hDenominator_prompt_part_run3style_perJetPt->SetMarkerStyle(kOpenCircle);
    histStruct.hDenominator_prompt_part_run3style_perJetPt->Sumw2();
    histStruct.hDenominator_prompt_part_run3style_perJetPt->SetStats(0);
    histStruct.hNumerator_prompt_part_run3style_perJetPt = new TH2D("mcd_pt_prompt_det_run3style_2D", ";#it{p}_{T,jet}^{truth};#it{p}_{T,D^{0}}^{truth}", binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hNumerator_prompt_part_run3style_perJetPt->SetMarkerStyle(kOpenCircle);
    histStruct.hNumerator_prompt_part_run3style_perJetPt->SetMarkerColor(kRed+2);
    histStruct.hNumerator_prompt_part_run3style_perJetPt->SetLineColor(kRed+2);
    histStruct.hNumerator_prompt_part_run3style_perJetPt->Sumw2();
    histStruct.hNumerator_prompt_part_run3style_perJetPt->SetStats(0);

    // Run 3 style particle level non-prompt selection efficiency histograms
    histStruct.hDenominator_nonprompt_part_run3style = new TH1D("mcp_pt_nonprompt_part_run3style", ";#it{p}_{T,D^{0}}^{truth};dN/d#it{p}_{T,D^{0}}^{truth}", binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hDenominator_nonprompt_part_run3style->SetMarkerStyle(kOpenCircle);
    histStruct.hDenominator_nonprompt_part_run3style->Sumw2();
    histStruct.hDenominator_nonprompt_part_run3style->SetStats(0);
    histStruct.hNumerator_nonprompt_part_run3style = new TH1D("mcd_pt_nonprompt_det_run3style", ";#it{p}_{T,D^{0}}^{truth};dN/d#it{p}_{T,D^{0}}^{truth}", binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hNumerator_nonprompt_part_run3style->SetMarkerStyle(kOpenCircle);
    histStruct.hNumerator_nonprompt_part_run3style->SetMarkerColor(kRed);
    histStruct.hNumerator_nonprompt_part_run3style->SetLineColor(kRed);
    histStruct.hNumerator_nonprompt_part_run3style->Sumw2();
    histStruct.hNumerator_nonprompt_part_run3style->SetStats(0);

    // 2 ------ Fill histograms from TFile data
    const double jetRadius = 0.4;
    const double MCPetaCut = 0.9 - jetRadius; // on particle level jet
    const double MCDetaCut = 0.9 - jetRadius; // on detector level jet
    const double MCPyCut = 0.8; // on particle level D0
    const double MCDyCut = 0.8; // on detector level D0
    const double MCPDeltaRcut = binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size() - 1]; // on particle level delta R
    const double MCDDeltaRcut = binning.deltaRBinEdges_detector[binning.deltaRBinEdges_detector.size() - 1]; // on detector level delta R
    const double jetptMin = binning.ptjetBinEdges_particle[0]; // on both levels jet
    const double jetptMax = binning.ptjetBinEdges_particle[binning.ptjetBinEdges_particle.size() - 1]; // on both levels jet
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0
    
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
    int nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // Generator level selection cuts
        double MCPdeltaR = MCPaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax); //, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange;
        //bool genLevelRange = genJetPtRange && genAcceptance && genHfPtRange;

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
        
        if (genLevelRange) {

            // Matched entries must be of real D0s, not reflections or combinatorial background
            if (MCDhfmatch) {
                if (isRealD0) {
                    // Fill particle level entry
                    histStruct.hMcpPt[0]->Fill(MCPhfPt);// Fill inclusive histogram
                    if (MCPhfprompt) { // genLevelRange && MCDhfmatch && isRealD0 && MCPhfprompt
                        histStruct.hMcpPt[1]->Fill(MCPhfPt);// fill prompt efficiency histogram
                        histStruct.hMcpPt_vs_ptJet_vs_deltaR->Fill(MCPhfPt, MCPjetPt, MCPdeltaR);
                        // Run 3 style prompt particle level efficiency histogram
                        histStruct.hDenominator_prompt_part_run3style->Fill(MCPhfPt);
                        histStruct.hDenominator_prompt_part_run3style_perJetPt->Fill(MCPjetPt, MCPhfPt);
                        if (MCPhfPt > 36.) {
                            // std::cout << "Denominator prompt particle level entry higher than 36 GeV/c of HF pT: pT,HF = " << MCPhfPt << ", pT,jet = " << MCPjetPt << ", deltaR = " << MCPdeltaR << endl;
                        }
                    } else{
                        histStruct.hMcpPt[2]->Fill(MCPhfPt);// fill non-prompt efficiency histogram
                        // Run 3 style non-prompt particle level efficiency histogram
                        histStruct.hDenominator_nonprompt_part_run3style->Fill(MCPhfPt);
                    }
                    // Fill detector level entry
                    if (recoLevelRange && passBDTcut) {
                        // Fill inclusive histogram
                        histStruct.hMcdPt[0]->Fill(MCDhfPt);
                        // fill prompt efficiency histogram
                        if (MCDhfprompt) {
                            histStruct.hMcdPt[1]->Fill(MCDhfPt);
                            histStruct.hMcdPt_vs_ptJet_vs_deltaR->Fill(MCDhfPt, MCDjetPt, MCDdeltaR);
                            // Run 3 style prompt particle level efficiency histogram
                            histStruct.hNumerator_prompt_part_run3style->Fill(MCPhfPt);
                            histStruct.hNumerator_prompt_part_run3style_perJetPt->Fill(MCPjetPt, MCPhfPt);
                            if (MCPhfPt > 36.) {
                                // std::cout << "Numerator prompt particle level entry higher than 36 GeV/c of HF pT: pT,HF = " << MCPhfPt << ", pT,jet = " << MCPjetPt << ", deltaR = " << MCPdeltaR << endl;
                            }
                        } else{
                            // fill non-prompt efficiency histogram
                            histStruct.hMcdPt[2]->Fill(MCDhfPt);
                            // Run 3 style non-prompt particle level efficiency histogram
                            histStruct.hNumerator_nonprompt_part_run3style->Fill(MCPhfPt);
                        }
                    } else if (recoLevelRange && !passBDTcut) {
                        // histStruct.hBDTBackgroundScore->Fill(MCDhfMlScore0);
                    }
                }
            } else {// fill particle level even if not matched
                histStruct.hMcpPt[0]->Fill(MCPhfPt);// Fill inclusive histogram
                if (MCPhfprompt) {
                    histStruct.hMcpPt[1]->Fill(MCPhfPt);// fill prompt efficiency histogram
                    histStruct.hMcpPt_vs_ptJet_vs_deltaR->Fill(MCPhfPt, MCPjetPt, MCPdeltaR);
                    // Run 3 style prompt particle level efficiency histogram
                    histStruct.hDenominator_prompt_part_run3style->Fill(MCPhfPt);
                    histStruct.hDenominator_prompt_part_run3style_perJetPt->Fill(MCPjetPt, MCPhfPt);
                } else{
                    histStruct.hMcpPt[2]->Fill(MCPhfPt);// fill non-prompt efficiency histogram
                    // Run 3 style non-prompt particle level efficiency histogram
                    histStruct.hDenominator_nonprompt_part_run3style->Fill(MCPhfPt);
                }
            }   
        }

    }

    // 3 ----- Calculate efficiency distributions
    const char* efficiencyNames[] = {"inclusive", "prompt", "nonprompt"};
    // Loop through histogram cases: inclusive = 0, prompt only = 1, non-prompt only = 2
    //TCanvas* cPtEffRun2 = new TCanvas("cPtEffRun2", "pT,D distributions for efficiency run 2 style calculation",,1920,1080);
    //cPtEffRun2->Divide(2,2);
    for (int iEff = 0; iEff < histCaseNum; iEff++) {
        // Obtain MC pT distributions
        TH1D* mcpHist = histStruct.hMcpPt[iEff];
        TH1D* mcdHist = histStruct.hMcdPt[iEff];

        // Otain efficiency by dividing tempHist by parameter -> mcd/mcp
        TH1D* efficiencyHist = static_cast<TH1D*>(mcdHist->Clone(Form("efficiency_%s", efficiencyNames[iEff]))); // static needed to explicitly cast the cloned histogram to TH1D. ensures that the function returns a TH1D*, matching the return type.
        efficiencyHist->Divide(mcpHist);
        efficiencyHist->SetMarkerStyle(kFullCircle);
        efficiencyHist->SetMarkerColor(30+iEff*10); // 30 = not so bright green
        efficiencyHist->SetLineColor(30+iEff*10);
        efficiencyHist->SetTitle(";#it{p}_{T,D}^{truth};Efficiency#times Acceptance");
        efficiencyHist->SetStats(0);
        
        // Store efficiency distribution in struct
        histStruct.hSelEff_run2style.push_back(efficiencyHist);

    }

    // Dependence on pT,jet
    // Project 3D hMcpPt and hMcdPt in pT,HF vs pT,jet over full DeltaR space
    TH2D* hMcpPt2d_ptjet = (TH2D*) histStruct.hMcpPt_vs_ptJet_vs_deltaR->Project3D("xy"); // pT,HF vs pT,jet
    TH2D* hMcdPt2d_ptjet = (TH2D*) histStruct.hMcdPt_vs_ptJet_vs_deltaR->Project3D("xy");
    for (size_t iJetPt = 0; iJetPt < binning.ptjetBinEdges_particle.size() - 1; iJetPt++) {
        // Project the 2D into a 1D pT,HF distribution on the corresponding pT,jet bin
        int bin = iJetPt+1;
        TH1D* hMcpPt1d = hMcpPt2d_ptjet->ProjectionY(Form("hMcpPt1d_ptjet_%d", bin), bin, bin);
        TH1D* hMcdPt1d = hMcdPt2d_ptjet->ProjectionY(Form("hMcdPt1d_ptjet_%d", bin), bin, bin);

        // Calculate pT,HF dependant efficiency for each pT,jet interval
        histStruct.hSelEff_run2style_per_jetpt.emplace_back((TH1D*)hMcdPt1d->Clone(Form("hRun2style_per_jetpt_%d",bin)));
        histStruct.hSelEff_run2style_per_jetpt.back()->Divide(hMcpPt1d);
    }
    
    // Dependence on DeltaR
    // Project 3D hMcpPt and hMcdPt in pT,HF vs pT,jet over full DeltaR space
    TH2D* hMcpPt2d_deltaR = (TH2D*) histStruct.hMcpPt_vs_ptJet_vs_deltaR->Project3D("xz"); // pT,HF vs pT,jet
    TH2D* hMcdPt2d_deltaR = (TH2D*) histStruct.hMcdPt_vs_ptJet_vs_deltaR->Project3D("xz");
    for (size_t iDeltaR = 0; iDeltaR < binning.deltaRBinEdges_particle.size() - 1; iDeltaR++) {
        // Project the 2D into a 1D pT,HF distribution on the corresponding pT,jet bin
        int bin = iDeltaR+1;
        TH1D* hMcpPt1d = hMcpPt2d_deltaR->ProjectionY(Form("hMcpPt1d_deltaR_%d", bin), bin, bin);
        TH1D* hMcdPt1d = hMcdPt2d_deltaR->ProjectionY(Form("hMcdPt1d_deltaR_%d", bin), bin, bin);

        // Calculate pT,HF dependant efficiency for each pT,jet interval
        histStruct.hSelEff_run2style_per_deltaR.emplace_back((TH1D*)hMcdPt1d->Clone(Form("hRun2style_per_deltaR_%d",bin)));
        histStruct.hSelEff_run2style_per_deltaR.back()->Divide(hMcpPt1d);
    }

    // Run 3 style particle level prompt selection efficiency calculation
    histStruct.hEfficiency_prompt_part_run3style = static_cast<TH1D*>(histStruct.hNumerator_prompt_part_run3style->Clone("efficiency_prompt_run3style_particleLevel"));
    histStruct.hEfficiency_prompt_part_run3style->Divide(histStruct.hDenominator_prompt_part_run3style);

    // Run 3 style non-prompt particle level selection efficiency calculation
    histStruct.hEfficiency_nonprompt_part_run3style = static_cast<TH1D*>(histStruct.hNumerator_nonprompt_part_run3style->Clone("efficiency_nonprompt_run3style_particleLevel"));
    histStruct.hEfficiency_nonprompt_part_run3style->Divide(histStruct.hDenominator_nonprompt_part_run3style);

    // Run 3 style 2D particle level prompt selection efficiency calculation per jet pT interval
    histStruct.hEfficiency_prompt_part_run3style_perJetPt = static_cast<TH2D*>(histStruct.hNumerator_prompt_part_run3style_perJetPt->Clone("efficiency_prompt_run3style_particleLevel_perJetPt"));
    histStruct.hEfficiency_prompt_part_run3style_perJetPt->Divide(histStruct.hDenominator_prompt_part_run3style_perJetPt);

    return histStruct;
}

void foldingObjects(TFile* fClosureInput, EfficiencyData& histStruct, const BinningStruct& binning, TH3D* hBackgroundSubtracted) { // modified testing version
    // 1 ----- Define histograms
    // Create 2D histograms for prompt D0s: raw and folded
    histStruct.hYieldTruth.first = new TH2D("hYieldTruthPrompt", "Particle level data prompt yield distribution;#it{p}_{T, ch. jet}^{gen} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})", 
                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), 
                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hYieldTruth.first->Sumw2();
    histStruct.hYieldMeasured.first = new TH2D("hYieldMeasuredPrompt", "Detector level data prompt yield distribution;#it{p}_{T, ch. jet}^{det} (GeV/#it{c});#it{p}_{T, D^{0}}^{det} (GeV/#it{c})", 
                                                binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), 
                                                binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());
    // Create 2D histograms for non-prompt D0s: raw and folded
    histStruct.hYieldTruth.second = new TH2D("hYieldTruthNonPrompt", "Particle level data non-prompt yield distribution;#it{p}_{T, ch. jet}^{gen} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})", 
                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), 
                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hYieldTruth.second->Sumw2();
    histStruct.hYieldMeasured.second = new TH2D("hYieldMeasuredNonPrompt", "Detector level data non-prompt yield distribution;#it{p}_{T, ch. jet}^{det} (GeV/#it{c});#it{p}_{T, D^{0}}^{det} (GeV/#it{c})",
                                                binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), 
                                                binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());

    // Create RooUnfoldResponse objects for prompt and non-prompt D0s
    histStruct.response.first = RooUnfoldResponse(histStruct.hYieldMeasured.first, histStruct.hYieldTruth.first); // prompt D0s
    histStruct.response.second = RooUnfoldResponse(histStruct.hYieldMeasured.second, histStruct.hYieldTruth.second); // non-prompt D0s
    // Create projections of response matrix object for prompt and non-prompt D^{0}
    histStruct.responseProjections.first.push_back(new TH2D("responseProjectionsPtJetPrompt", "Prompt D^{0}'s reponse matrix #it{p}_{T, ch. jet} projection;#it{p}_{T, ch. jet}^{det} (GeV/#it{c});#it{p}_{T, ch. jet}^{gen} (GeV/#it{c})", binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data()));
    histStruct.responseProjections.first.push_back(new TH2D("responseProjectionsPtHFPrompt", "Prompt D^{0}'s reponse matrix p_{T,D^{0}} projection;#it{p}_{T, D^{0}}^{det} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})", binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data(), binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data()));
    histStruct.responseProjections.first.push_back(new TH2D("responseProjectionsDeltaRPrompt", "Prompt D^{0}'s reponse matrix #DeltaR projection;#DeltaR^{det};#DeltaR^{gen}", binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(), binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data()));
    histStruct.responseProjections.second.push_back(new TH2D("responseProjectionsPtJetNonPrompt", "Non-prompt D^{0}'s reponse matrix #it{p}_{T, ch. jet} projection;#it{p}_{T, ch. jet}^{det} (GeV/#it{c});#it{p}_{T, ch. jet}^{gen} (GeV/#it{c})", binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data()));
    histStruct.responseProjections.second.push_back(new TH2D("responseProjectionsPtHFNonPrompt", "Non-prompt D^{0}'s reponse matrix p_{T,D^{0}} projection;#it{p}_{T, D^{0}}^{det} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})", binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data(), binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data()));
    
    // Kinematic efficiency histograms
    histStruct.hKEffResponseParticle.first = new TH2D("hKEffResponseParticlePrompt", "Truth prompt D^{0}'s within response range;#it{p}_{T, ch. jet}^{gen} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})", 
                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), 
                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hKEffResponseParticle.second = new TH2D("hKEffResponseParticleNonPrompt", "Truth non-prompt D^{0}'s within response range;#it{p}_{T, ch. jet}^{gen} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})", 
                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), 
                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hKEffTruthTotalParticle.first = new TH2D("hKEffTruthTotalParticlePrompt", "Truth prompt D^{0}'s within total particle range;#it{p}_{T, ch. jet}^{gen} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})",
                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), 
                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hKEffTruthTotalParticle.second = new TH2D("hKEffTruthTotalParticleNonPrompt", "Truth non-prompt D^{0}'s within total particle range;#it{p}_{T, ch. jet}^{gen} (GeV/#it{c});#it{p}_{T, D^{0}}^{gen} (GeV/#it{c})",
                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(), 
                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1, binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hKEffResponseDetector.first = new TH2D("hKEffResponseDetectorPrompt", "Reconstructed prompt D^{0}'s within response range;#it{p}_{T, ch. jet}^{reco};#it{p}_{T, D^{0}}^{reco}", 
            binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), 
            binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());
    histStruct.hKEffResponseDetector.second = new TH2D("hKEffResponseDetectorNonPrompt", "Reconstructed non-prompt D^{0}'s within response range;#it{p}_{T, ch. jet}^{reco};#it{p}_{T, D^{0}}^{reco}", 
            binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), 
            binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());
    histStruct.hKEffRecoTotalDetector.first = new TH2D("hKEffRecoTotalDetectorPrompt", "Reconstructed prompt D^{0}'s within total detector range;#it{p}_{T, ch. jet}^{reco};#it{p}_{T, D^{0}}^{reco}",
            binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), 
            binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());
    histStruct.hKEffRecoTotalDetector.second = new TH2D("hKEffRecoTotalDetectorNonPrompt", "Reconstructed non-prompt D^{0}'s within total detector range;#it{p}_{T, ch. jet}^{reco};#it{p}_{T, D^{0}}^{reco}",
            binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(), 
            binning.ptHFEfficiencyBinEdges_detector.size() - 1, binning.ptHFEfficiencyBinEdges_detector.data());

    // 2 ----- Fill histograms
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
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0
    TTree* tree = (TTree*)fClosureInput->Get("CorrectionTree");
    // Check for correct access
    if (!tree) {
        cout << "Error opening matched closure tree.\n";
    }
    // defining variables for accessing particle level data on TTree
    float MCPaxisDistance, MCPjetPt, MCPjetEta, MCPjetPhi;
    float MCPhfPt, MCPhfEta, MCPhfPhi, MCPhfMass, MCPhfY;
    bool MCPhfprompt;
    int MCPjetNConst;
    // defining variables for accessing detector level data on TTree
    float MCDaxisDistance, MCDjetPt, MCDjetEta, MCDjetPhi;
    float MCDhfPt, MCDhfEta, MCDhfPhi, MCDhfMass, MCDhfY;
    bool MCDhfprompt;
    int MCDhfMatchedFrom, MCDhfSelectedAs, MCDjetNConst;
    // defining ML score variables for accessing the TTree
    float MCDhfMlScore0, MCDhfMlScore1, MCDhfMlScore2;

    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPaxisDistance);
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

    TH1D* hEffWeight; // Histogram for efficiency weighting of response matrix
    int nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // calculating delta R
        double MCPDeltaR = MCPaxisDistance;
        double MCDDeltaR = MCDaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax); //, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange; // --> this is new!
        //bool genLevelRange = genJetPtRange && genAcceptance && genHfPtRange;

        // Reconstruction level selection cuts
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb) ? true : false;
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = (MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut);
        bool recoDeltaRRange = (MCDaxisDistance >= binning.deltaRBinEdges_detector[0]) && (MCDaxisDistance < MCDDeltaRcut);
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;
        //bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoAcceptance;
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;
        bool isRealD0 = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);

        // 1 --- Selection efficiencies
        if (genLevelRange) {

            // Matched entries must be of real D0s, not reflections or combinatorial background
            if (!MCDhfmatch || isRealD0) {
                // Fill particle level entry
                if (MCPhfprompt) {
                    histStruct.hYieldTruth.first->Fill(MCPjetPt, MCPhfPt); // prompt particle level denominator
                } else{
                    histStruct.hYieldTruth.second->Fill(MCPjetPt, MCPhfPt); // non-prompt particle level denonimator
                }
                // Fill detector level entry
                if (recoLevelRange && passBDTcut) {
                    if (MCDhfprompt) {
                        // prompt detector level numerator
                        histStruct.hYieldMeasured.first->Fill(MCDjetPt, MCDhfPt);
                    } else{
                        // non-prompt detector level numerator
                        histStruct.hYieldMeasured.second->Fill(MCDjetPt, MCDhfPt);
                    }
                } else if (recoLevelRange && !passBDTcut) {
                    //histStruct.hBDTBackgroundScore->Fill(MCDhfMlScore0);
                }
            } else {// fill particle level even if not matched
                if (MCPhfprompt) {
                    histStruct.hYieldTruth.first->Fill(MCPjetPt, MCPhfPt); // prompt particle level denominator
                } else{
                    histStruct.hYieldTruth.second->Fill(MCPjetPt, MCPhfPt); // non-prompt particle level denonimator
                }
            }
        }

        // 2 --- Response matrix: fill histograms considering jet pT and detector acceptance (response range)
        if (MCDhfmatch && isRealD0) {
            if (genLevelRange && recoLevelRange && passBDTcut) {

                // fill 2D yields histograms
                if (MCPhfprompt) {

                    // Get efficiency estimate to weight the response matrix
                    //hEffWeight = histStruct.hSelEff_run2style[1];
                    // Get efficiency estimate to weight the response matrix: jet pT shape is influenced by D0 pT efficiency
                    int bin = histStruct.hEfficiency_prompt_part_run3style->FindBin(MCPhfPt);
                    double estimatedEfficiency = histStruct.hEfficiency_prompt_part_run3style->GetBinContent(bin);
                    if (estimatedEfficiency == 0) {
                        std::cout << "Warning: Prompt efficiency is zero for pT,HF = " << MCPhfPt << " GeV/c with bin " << bin << " of efficiency_prompt run 2 histogram. Setting it to 1. How to properly deal with these entries?" << std::endl;
                        estimatedEfficiency = 1; // Avoid division by zero
                    }

                    // Fill 4D RooUnfoldResponse object
                    histStruct.response.first.Fill(MCDjetPt, MCDhfPt, MCPjetPt, MCPhfPt, 1 / estimatedEfficiency); // jet pT shape is influenced by D0 pT efficiency
                    histStruct.responseProjections.first[0]->Fill(MCDjetPt, MCPjetPt,1 / estimatedEfficiency); // pT,jet projection, prompt D^{0}
                    histStruct.responseProjections.first[1]->Fill(MCDhfPt, MCPhfPt, 1 / estimatedEfficiency); // pT,HF projection, prompt D^{0}
                    histStruct.responseProjections.first[2]->Fill(MCDDeltaR, MCPDeltaR, 1 / estimatedEfficiency); // pT,HF projection, prompt D^{0}

                } else{

                    // Get efficiency estimate to weight the response matrix
                    //hEffWeight = histStruct.hSelEff_run2style[2];
                    // Get efficiency estimate to weight the response matrix: jet pT shape is influenced by D0 pT efficiency
                    int bin = histStruct.hEfficiency_nonprompt_part_run3style->FindBin(MCPhfPt);
                    double estimatedEfficiency = histStruct.hEfficiency_nonprompt_part_run3style->GetBinContent(bin);
                    if (estimatedEfficiency == 0) {
                        //std::cout << "Warning: Prompt efficiency is zero for pT = " << MCDhfPt << " with bin " << bin << ". Setting it to 1." << std::endl;
                        estimatedEfficiency = 1; // Avoid division by zero
                    }

                    // Fill 4D RooUnfoldResponse object
                    histStruct.response.second.Fill(MCDjetPt, MCDhfPt, MCPjetPt, MCPhfPt, 1 / estimatedEfficiency); // jet pT shape is influenced by D0 pT efficiency
                    histStruct.responseProjections.second[0]->Fill(MCDjetPt, MCPjetPt,1 / estimatedEfficiency); // pT,jet projection, non-prompt D^{0}
                    histStruct.responseProjections.second[1]->Fill(MCDhfPt, MCPhfPt, 1 / estimatedEfficiency); // pT,HF projection, non-prompt D^{0}
                }
            }
        }

        // Get efficiency estimate to weight the response matrix: jet pT shape is influenced by D0 pT efficiency
        int bin = histStruct.hEfficiency_prompt_part_run3style->FindBin(MCPhfPt);
        double effPromptParticle = histStruct.hEfficiency_prompt_part_run3style->GetBinContent(bin);
        bin = histStruct.hEfficiency_nonprompt_part_run3style->FindBin(MCPhfPt);
        double effNonpromptParticle = histStruct.hEfficiency_nonprompt_part_run3style->GetBinContent(bin);
        // bin = histStruct.hSelectionEfficiency.first->FindBin(MCDhfPt);
        // double effPromptDetector = histStruct.hSelectionEfficiency.first->GetBinContent(bin);
        // 3 --- Kinematic efficiencies
        if (MCDhfmatch && isRealD0) {
            // Particle level kinematic efficiency
            if (genLevelRange) {// && passBDTcut
                // prompt D0s
                if (MCPhfprompt) {
                    // fill prompt 2D yield: total particle range (denominator)
                    histStruct.hKEffTruthTotalParticle.first->Fill(MCPjetPt, MCPhfPt);//, 1. / effPromptParticle
                    if (recoLevelRange) {// && passBDTcut
                        // fill prompt 2D yield: response range
                        histStruct.hKEffResponseParticle.first->Fill(MCPjetPt, MCPhfPt);//, 1. / effPromptParticle
                    }
                } else {
                    // non-prompt D0s
                    histStruct.hKEffTruthTotalParticle.second->Fill(MCPjetPt, MCPhfPt);//, 1. / effPromptParticle
                    if (recoLevelRange) {// && passBDTcut
                        // fill prompt 2D yield: particle level matched
                        histStruct.hKEffResponseParticle.second->Fill(MCPjetPt, MCPhfPt);//, 1. / effPromptParticle
                    }
                } 
            }

            // Detector level kinematic efficiency
            if (recoLevelRange) {// && passBDTcut
                if (MCPhfprompt) {
                    // fill prompt 2D yield: total detector range
                    histStruct.hKEffRecoTotalDetector.first->Fill(MCDjetPt, MCDhfPt);//, 1. / effPromptParticle
                    if (genLevelRange) {// && passBDTcut
                        // fill prompt 2D yield: response range
                        histStruct.hKEffResponseDetector.first->Fill(MCDjetPt, MCDhfPt);//, 1. / effPromptParticle
                    }
                } else {
                    histStruct.hKEffRecoTotalDetector.second->Fill(MCDjetPt, MCDhfPt);//, 1. / effPromptParticle
                    if (genLevelRange) {// && passBDTcut
                        // fill prompt 2D yield: detector level matched
                        histStruct.hKEffResponseDetector.second->Fill(MCDjetPt, MCDhfPt);//, 1. / effPromptParticle
                    }
                }
            }
        }

    } // end of loop through TTree entries

    // 3 ----- Calculate kinematic efficiencies
    // Truth kinematic efficiency
    histStruct.hKEffResponseParticle_Over_TotalParticle.first = (TH2D*)histStruct.hKEffResponseParticle.first->Clone("hKEffTruthPrompt");
    histStruct.hKEffResponseParticle_Over_TotalParticle.second = (TH2D*)histStruct.hKEffResponseParticle.second->Clone("hKEffTruthNonPrompt");
    histStruct.hKEffResponseParticle_Over_TotalParticle.first->Sumw2(); // necessary for correct error propagation
    histStruct.hKEffResponseParticle_Over_TotalParticle.second->Sumw2();
    histStruct.hKEffResponseParticle_Over_TotalParticle.first->Divide(histStruct.hKEffTruthTotalParticle.first);
    histStruct.hKEffResponseParticle_Over_TotalParticle.second->Divide(histStruct.hKEffTruthTotalParticle.second);
    histStruct.hKEffResponseParticle_Over_TotalParticle.first->SetTitle("#varepsilon_{kinematic} of particle level prompt D0s;#it{p}_{T, ch. jet};#it{p}_{T, D^{0}}");
    histStruct.hKEffResponseParticle_Over_TotalParticle.second->SetTitle("#varepsilon_{kinematic} of particle level non-prompt D0s;#it{p}_{T, ch. jet};#it{p}_{T, D^{0}}");
    // Reco kinematic efficiency
    histStruct.hKEffResponseDetector_Over_TotalDetector.first = (TH2D*)histStruct.hKEffResponseDetector.first->Clone("hKEffRecoPrompt");
    histStruct.hKEffResponseDetector_Over_TotalDetector.second = (TH2D*)histStruct.hKEffResponseDetector.second->Clone("hKEffRecoNonPrompt");
    histStruct.hKEffResponseDetector_Over_TotalDetector.first->Sumw2();
    histStruct.hKEffResponseDetector_Over_TotalDetector.second->Sumw2();
    histStruct.hKEffResponseDetector_Over_TotalDetector.first->Divide(histStruct.hKEffRecoTotalDetector.first);
    histStruct.hKEffResponseDetector_Over_TotalDetector.second->Divide(histStruct.hKEffRecoTotalDetector.second);
    histStruct.hKEffResponseDetector_Over_TotalDetector.first->SetTitle("#varepsilon_{kinematic} of detector level prompt D0s;#it{p}_{T, ch. jet};#it{p}_{T, D^{0}}");
    histStruct.hKEffResponseDetector_Over_TotalDetector.second->SetTitle("#varepsilon_{kinematic} of detector level non-prompt D0s;#it{p}_{T, ch. jet};#it{p}_{T, D^{0}}");
    
}

void run3StyleEfficiency(TFile* fClosureInput, EfficiencyData& histStruct, const BinningStruct& binning) {
    
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    
    // 2 ----- Convert the pT,D denominator distribution into an appropriate detector level quantity
    // Correct the particle level input histogram: remove entries from input distribution whose matched entry is outside of detector level range encoding
    histStruct.hYieldTruthCorrected.first = (TH2D*)histStruct.hYieldTruth.first->Clone("hYieldTruthCorrectedPrompt");
    histStruct.hYieldTruthCorrected.second = (TH2D*)histStruct.hYieldTruth.second->Clone("hYieldTruthCorrectedNonPrompt");
    histStruct.hYieldTruthCorrected.first->Sumw2();
    histStruct.hYieldTruthCorrected.second->Sumw2();
    histStruct.hYieldTruthCorrected.first->Multiply(histStruct.hKEffResponseParticle_Over_TotalParticle.first);
    histStruct.hYieldTruthCorrected.second->Multiply(histStruct.hKEffResponseParticle_Over_TotalParticle.second);
    // Fold the corrected distribution into the response matrix
    histStruct.hYieldTruthCorrected.first = manualFolding(histStruct.response.first, histStruct.hYieldTruthCorrected.first, histStruct.hYieldMeasured.first, "hYieldTruthCorrected_first");
    histStruct.hYieldTruthCorrected.second = manualFolding(histStruct.response.second, histStruct.hYieldTruthCorrected.second, histStruct.hYieldMeasured.second, "hYieldTruthCorrected_second");
    // Correct the detector level output histogram: add entries to the output distribution which would be present at outside ranges of the response matrix at particle level
    histStruct.hYieldTruthCorrected.first->Divide(histStruct.hKEffResponseDetector_Over_TotalDetector.first);
    histStruct.hYieldTruthCorrected.second->Divide(histStruct.hKEffResponseDetector_Over_TotalDetector.second);

    // 3 ----- Calculate the run 3 style efficiency
    // Obtain pT projection histograms
    int minBin, maxBin;
    minBin = histStruct.hYieldTruth.first->GetXaxis()->FindBin(jetptMin);
    maxBin = histStruct.hYieldTruth.first->GetNbinsX() + 1; // + 1, should include overflow?
    //maxBin = histStruct.hYieldTruth.first->GetXaxis()->FindBin(jetptMax - 1e-6); // // Tiny epsilon to stay within range: This includes the nearest bin center for jetptMax, but if jetptMax lies between two bins, it might give slightly unintuitive results
    histStruct.hHfPtYieldTruth.first = histStruct.hYieldTruth.first->ProjectionY("hHfPtYieldTruthPrompt", minBin, maxBin);
    histStruct.hHfPtYieldTruth.first->SetTitle("Denominator prompt D^{0} p_{T} distribution before correction; #it{p}_{T, D^{0}}^{gen}; Counts");
    minBin = histStruct.hYieldTruth.second->GetXaxis()->FindBin(jetptMin);
    maxBin = histStruct.hYieldTruth.second->GetNbinsX() + 1; // + 1, should include overflow?
    //maxBin = histStruct.hYieldTruth.second->GetXaxis()->FindBin(jetptMax - 1e-6);
    histStruct.hHfPtYieldTruth.second = histStruct.hYieldTruth.second->ProjectionY("hHfPtYieldTruthNonPrompt", minBin, maxBin);
    histStruct.hHfPtYieldTruth.second->SetTitle("Denominator non-prompt D^{0} p_{T} distribution before correction; #it{p}_{T, D^{0}}^{gen}; Counts");
    minBin = histStruct.hYieldTruthCorrected.first->GetXaxis()->FindBin(jetptMin);
    //maxBin = histStruct.hYieldTruthCorrected.first->GetXaxis()->FindBin(jetptMax - 1e-6);
    maxBin = histStruct.hYieldTruthCorrected.first->GetNbinsX() + 1; // + 1, should include overflow?
    histStruct.hHfPtYieldTruthCorrected.first = histStruct.hYieldTruthCorrected.first->ProjectionY("hHfPtYieldTruthCorrectedPrompt", minBin, maxBin);
    histStruct.hHfPtYieldTruthCorrected.first->SetTitle("Denominator prompt D^{0} p_{T} distribution after correction; #it{p}_{T, D^{0}}^{gen}; Counts");
    minBin = histStruct.hYieldTruthCorrected.second->GetXaxis()->FindBin(jetptMin);
    maxBin = histStruct.hYieldTruthCorrected.second->GetNbinsX() + 1; // + 1, should include overflow?
    //maxBin = histStruct.hYieldTruthCorrected.second->GetXaxis()->FindBin(jetptMax - 1e-6);
    histStruct.hHfPtYieldTruthCorrected.second = histStruct.hYieldTruthCorrected.second->ProjectionY("hHfPtYieldTruthCorrectedNonPrompt", minBin, maxBin);
    histStruct.hHfPtYieldTruthCorrected.second->SetTitle("Denominator non-prompt D^{0} p_{T} distribution after correction; #it{p}_{T, D^{0}}^{gen}; Counts");
    // Calculate the efficiency distributions with the pT projections
    histStruct.hSelectionEfficiency.first = histStruct.hYieldMeasured.first->ProjectionY("hSelectionEfficiencyPrompt", minBin, maxBin);
    histStruct.hSelectionEfficiency.second = histStruct.hYieldMeasured.second->ProjectionY("hSelectionEfficiencyNonPrompt", minBin, maxBin);
    histStruct.hSelectionEfficiency.first->SetTitle("Efficiency prompt D^{0} p_{T} distribution; #it{p}_{T, D^{0}}^{reco}; Efficiency#times Acceptance");
    histStruct.hSelectionEfficiency.second->SetTitle("Efficiency non-prompt D^{0} p_{T} distribution; #it{p}_{T, D^{0}}^{reco}; Efficiency#times Acceptance");
    histStruct.hSelectionEfficiency.first->Sumw2();
    histStruct.hSelectionEfficiency.second->Sumw2();
    histStruct.hSelectionEfficiency.first->Divide(histStruct.hHfPtYieldTruthCorrected.first);
    histStruct.hSelectionEfficiency.second->Divide(histStruct.hHfPtYieldTruthCorrected.second);

}


TH2D* performEfficiencyCorrection(TH3D* hBackgroundSubtracted, EfficiencyData& histStruct) {
    cleanNaNs(hBackgroundSubtracted);
    // 1 - Clone background subtracted distribution
    histStruct.hEfficiencyDataBeforeCorrection.first = (TH3D*) hBackgroundSubtracted->Clone("hEfficiencyDataBeforeCorrection");
    histStruct.hEfficiencyCorrectedData.first = (TH3D*) hBackgroundSubtracted->Clone("h3DEfficiencyCorrected");
    histStruct.hEfficiencyCorrectedData.first->SetTitle("Background subtracted, efficiency corrected");
    int xBins = histStruct.hEfficiencyCorrectedData.first->GetXaxis()->GetNbins();
    int yBins = histStruct.hEfficiencyCorrectedData.first->GetYaxis()->GetNbins();
    int zBins = histStruct.hEfficiencyCorrectedData.first->GetZaxis()->GetNbins();
    for (int xBin = 1; xBin <= xBins; xBin++) {
        for (int yBin = 1; yBin <= yBins; yBin++) {
            for (int zBin = 1; zBin <= zBins; zBin++) { // pT,D bins will be corrected by 1/prompt_efficiency
                
                // Get current content and error
                double content = histStruct.hEfficiencyCorrectedData.first->GetBinContent(xBin, yBin, zBin);
                double error = histStruct.hEfficiencyCorrectedData.first->GetBinError(xBin, yBin, zBin);

                // Get the pT,D bin center from the Z axis of the 3D histogram
                double ptDcenter = histStruct.hEfficiencyCorrectedData.first->GetZaxis()->GetBinCenter(zBin);
                
                // Find corresponding bin in efficiency histogram
                int effBin = histStruct.hSelectionEfficiency.first->GetXaxis()->FindBin(ptDcenter);
                double eff = histStruct.hSelectionEfficiency.first->GetBinContent(effBin);

                // Avoid divide by zero or nonsense values
                if (eff > 0) { // eff > 0
                    double correction = 1. / eff;
                    histStruct.hEfficiencyCorrectedData.first->SetBinContent(xBin, yBin, zBin, content * correction);
                    histStruct.hEfficiencyCorrectedData.first->SetBinError(xBin, yBin, zBin, error * correction);
                } else {
                    // Optionally warn about zero efficiency
                    std::cerr << "Zero or invalid efficiency at pT,HF = " << ptDcenter << " (eff bin = " << effBin << ")" << std::endl;
                }
            }
        }
    }

    // 2 - Project the z axis (pT,D) in order to obtain a 2D distribution of pT,jet (x axis) vs DeltaR (y axis)
    TH2D* h2D = (TH2D*)histStruct.hEfficiencyDataBeforeCorrection.first->Project3D("yx");
    histStruct.hEfficiencyDataBeforeCorrection.second = (TH2D*)h2D->Clone("h2DEfficiencyDataBeforeCorrection");
    delete h2D;
    h2D = (TH2D*)histStruct.hEfficiencyCorrectedData.first->Project3D("yx");
    histStruct.hEfficiencyCorrectedData.second = (TH2D*)h2D->Clone("h2DEfficiencyCorrected");
    delete h2D;
    histStruct.hEfficiencyCorrectedData.second->SetTitle("Background subtracted, efficiency corrected");
    
    std::cout << "Efficiency (run 3 style) corrected." << std::endl;
    return histStruct.hEfficiencyCorrectedData.second;
}

void createOracleDistribution(TFile* fClosureInput, EfficiencyData& histStruct, const BinningStruct& binning, TH3D* hBackgroundSubtracted) {
    std::cout << "Creating oracle distributions and calculating kinematic efficiencies...\n";
    // Printing efficiency values
    std::cout << "Printing efficiency values for debugging:\n";
    std::cout << "pT,HF (GeV/c)\t ---\t Efficiency\t ---\t Bin" << std::endl;
    for (int iHfBin = 1; iHfBin <= histStruct.hSelectionEfficiency.first->GetNbinsX(); iHfBin++) {
        double eff = histStruct.hSelectionEfficiency.first->GetBinContent(iHfBin);
        double binCenter = histStruct.hSelectionEfficiency.first->GetXaxis()->GetBinCenter(iHfBin);
        double binLowEdge = histStruct.hSelectionEfficiency.first->GetXaxis()->GetBinLowEdge(iHfBin);
        double binUpEdge = histStruct.hSelectionEfficiency.first->GetXaxis()->GetBinLowEdge(iHfBin+1);
        std::cout << "[" << binLowEdge << "-" << binUpEdge << "] GeV/c\t\t ---\t " << eff << "\t ---\t " << iHfBin << std::endl;
    }
    
    //
    // --- Create oracle objects
    //
    histStruct.hKineEffParticleComparison[0] = new TH3D("hKineEffParticleComparisonPromptNum","Comparison numerator prompt #varepsilon_{kin}^{particle} distribution;p_{T,jet}^{particle} (GeV/c);#DeltaR^{particle};p_{T,D^{0}}^{particle} (GeV/c)",
                                                           binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                           binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data(),
                                                           binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hKineEffParticleComparison[1] = new TH3D("hKineEffParticleComparisonPromptDen","Comparison denominator prompt #varepsilon_{kin}^{particle} distribution;p_{T,jet}^{particle} (GeV/c);#DeltaR^{particle};p_{T,D^{0}}^{particle} (GeV/c)",
                                                           binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                           binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data(),
                                                           binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    histStruct.hKineEffDetectorComparison[0] = new TH3D("hKineEffDetectorComparisonPromptNum","Comparison numerator prompt #varepsilon_{kin}^{detector} distribution;p_{T,jet}^{detector} (GeV/c);#DeltaR^{detector};p_{T,D^{0}}^{detector} (GeV/c)",
                                                           binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                           binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),
                                                           binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    histStruct.hKineEffDetectorComparison[1] = new TH3D("hKineEffDetectorComparisonPromptDen","Comparison denominator prompt #varepsilon_{kin}^{detector} distribution;p_{T,jet}^{detector} (GeV/c);#DeltaR^{detector};p_{T,D^{0}}^{detector} (GeV/c)",
                                                           binning.ptjetBinEdges_detector.size() - 1, binning.ptjetBinEdges_detector.data(),
                                                           binning.deltaRBinEdges_detector.size() - 1, binning.deltaRBinEdges_detector.data(),
                                                           binning.ptHFEfficiencyBinEdges_detector.size() - 1,binning.ptHFEfficiencyBinEdges_detector.data());
    histStruct.hKineEffParticleComparison[0]->Sumw2();
    histStruct.hKineEffParticleComparison[1]->Sumw2();
    histStruct.hKineEffDetectorComparison[0]->Sumw2();
    histStruct.hKineEffDetectorComparison[1]->Sumw2();
    // Response matrix to fold the denominator distribution -> use kinematic efficiency structures to set the response binning structure on detector and particle level
    histStruct.responseComparison.first = RooUnfoldResponse(histStruct.hKineEffDetectorComparison[0], histStruct.hKineEffParticleComparison[0]);
    histStruct.responseComparison.second = RooUnfoldResponse(histStruct.hKineEffDetectorComparison[0], histStruct.hKineEffParticleComparison[0]);

    //
    // --- Fill oracle response matrix and kinematic efficiency histograms
    //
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
    const double MCPHfPtMincut = binning.ptHFEfficiencyBinEdges_particle[0]; // on particle level D0
    const double MCDHfPtMincut = binning.ptHFEfficiencyBinEdges_detector[0]; // on detector level D0
    const double MCPHfPtMaxcut = binning.ptHFEfficiencyBinEdges_particle[binning.ptHFEfficiencyBinEdges_particle.size() - 1]; // on particle level D0
    const double MCDHfPtMaxcut = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 1]; // on detector level D0
    TTree* tree = (TTree*)fClosureInput->Get("CorrectionTree");
    // Check for correct access
    if (!tree) {
        cout << "Error opening matched closure tree.\n";
    }
    // defining variables for accessing particle level data on TTree
    float MCPaxisDistance, MCPjetPt, MCPjetEta, MCPjetPhi;
    float MCPhfPt, MCPhfEta, MCPhfPhi, MCPhfMass, MCPhfY;
    bool MCPhfprompt;
    int MCPjetNConst;
    // defining variables for accessing detector level data on TTree
    float MCDaxisDistance, MCDjetPt, MCDjetEta, MCDjetPhi;
    float MCDhfPt, MCDhfEta, MCDhfPhi, MCDhfMass, MCDhfY;
    bool MCDhfprompt;
    int MCDhfMatchedFrom, MCDhfSelectedAs, MCDjetNConst;
    // defining ML score variables for accessing the TTree
    float MCDhfMlScore0, MCDhfMlScore1, MCDhfMlScore2;

    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPaxisDistance);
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
    TH1D* hEffWeight; // Histogram for efficiency weighting of response matrix
    int nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // calculating delta R
        double MCPDeltaR = MCPaxisDistance;
        double MCDDeltaR = MCDaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax); //, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange; // --> this is new!
        //bool genLevelRange = genJetPtRange && genAcceptance && genHfPtRange;

        // Reconstruction level selection cuts
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb) ? true : false;
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = (MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut);
        bool recoDeltaRRange = (MCDaxisDistance >= binning.deltaRBinEdges_detector[0]) && (MCDaxisDistance < MCDDeltaRcut);
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;
        //bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoAcceptance;
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;
        bool isRealD0 = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);
        
        // Get efficiency estimate to weight the response matrix: jet pT shape is influenced by D0 pT efficiency
        int bin = histStruct.hEfficiency_prompt_part_run3style->FindBin(MCPhfPt);
        double effPromptParticle = histStruct.hEfficiency_prompt_part_run3style->GetBinContent(bin);
        bin = histStruct.hSelectionEfficiency.first->FindBin(MCDhfPt);
        double effPromptDetector = histStruct.hSelectionEfficiency.first->GetBinContent(bin);

        if (MCDhfmatch && isRealD0 && MCPhfprompt) {
            // Response matrix
            if (genLevelRange && recoLevelRange && passBDTcut) {
                if (effPromptDetector == 0) {
                    std::cout << "Warning: Prompt efficiency is zero for pT = " << MCDhfPt << " with bin " << bin << ". Setting it to 1." << std::endl;
                    effPromptDetector = 1; // Avoid division by zero
                }
                
                // Folding of TH3 total distribution to be corrected
                histStruct.responseComparison.first.Fill(MCDjetPt, MCDaxisDistance, MCDhfPt, MCPjetPt, MCPaxisDistance, MCPhfPt, 1. / effPromptDetector);
            }
            
            // Particle and detector level kinematic efficiency numerator
            if (genLevelRange && recoLevelRange) {// && passBDTcut
                
                // Full 3D distribution
                histStruct.hKineEffParticleComparison[0]->Fill(MCPjetPt, MCPaxisDistance, MCPhfPt);//, 1. / effPromptDetector
                histStruct.hKineEffDetectorComparison[0]->Fill(MCDjetPt, MCDaxisDistance, MCDhfPt);//, 1. / effPromptDetector
            }
            // Particle level kinematic efficiency denominator
            if (genLevelRange) {// && passBDTcut
                histStruct.hKineEffParticleComparison[1]->Fill(MCPjetPt, MCPaxisDistance, MCPhfPt);//, 1. / effPromptDetector
            }
            // Detector level kinematic efficiency denominator
            if (recoLevelRange) {// && passBDTcut
                histStruct.hKineEffDetectorComparison[1]->Fill(MCDjetPt, MCDaxisDistance, MCDhfPt);//, 1. / effPromptDetector
            }
        }
    }

    //
    // --- Fill oracle input histogram
    //
    histStruct.hEfficiencyCorrectedDataMCPOracle.first = new TH3D("hEfficiencyCorrectedDataMCPOracle", "Oracle particle level efficiency corrected distribution;p_{T,jet}^{gen} (GeV/c);#DeltaR^{gen};p_{T,D}^{gen} (GeV/c)",
                                                                binning.ptjetBinEdges_particle.size() - 1, binning.ptjetBinEdges_particle.data(),
                                                                binning.deltaRBinEdges_particle.size() - 1, binning.deltaRBinEdges_particle.data(),
                                                                binning.ptHFEfficiencyBinEdges_particle.size() - 1,binning.ptHFEfficiencyBinEdges_particle.data());
    // histStruct.hEfficiencyCorrectedDataMCPOracle.first = (TH3D*) hBackgroundSubtracted->Clone("hEfficiencyCorrectedDataMCPOracle");
    //histStruct.hEfficiencyCorrectedDataMCPOracle.first->Reset();
    histStruct.hEfficiencyCorrectedDataMCPOracle.first->SetTitle("Oracle efficiency corrected distribution;p_{T,jet}^{gen} (GeV/c);#DeltaR^{gen};p_{T,D}^{gen} (GeV/c)");
    tree = (TTree*)fClosureInput->Get("InputTree");
    // Check for correct access
    if (!tree) {
        cout << "Error opening matched closure tree.\n";
    }
    // particle level branches
    tree->SetBranchAddress("fMcJetHfDist",&MCPaxisDistance);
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
    nEntries = tree->GetEntries();
    for (int entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);

        // calculating delta R
        double MCPDeltaR = MCPaxisDistance;
        double MCDDeltaR = MCDaxisDistance;
        // Generator level selection cuts
        bool genJetPtRange = (MCPjetPt >= jetptMin) && (MCPjetPt < jetptMax); //, remove upper bound for particle level
        bool genHfPtRange = ((MCPhfPt >= MCPHfPtMincut) && (MCPhfPt < MCPHfPtMaxcut)); // remove entirely for particle level
        bool genDeltaRRange = ((MCPaxisDistance >= binning.deltaRBinEdges_particle[0]) && (MCPaxisDistance < MCPDeltaRcut));
        bool genAcceptance = (abs(MCPjetEta) < MCPetaCut) && (abs(MCPhfY) < MCPyCut);
        bool genLevelRange = genJetPtRange && genAcceptance && genDeltaRRange && genHfPtRange; // --> this is new!
        //bool genLevelRange = genJetPtRange && genAcceptance && genHfPtRange;

        // Reconstruction level selection cuts
        double maxBkgProb = GetBkgProbabilityCut(MCDhfPt, binning.bdtPtCuts);
        bool passBDTcut = (MCDhfMlScore0 < maxBkgProb) ? true : false;
        bool recoJetPtRange = (MCDjetPt >= jetptMin) && (MCDjetPt < jetptMax);
        bool recoHfPtRange = (MCDhfPt >= MCDHfPtMincut) && (MCDhfPt < MCDHfPtMaxcut);
        bool recoDeltaRRange = (MCDaxisDistance >= binning.deltaRBinEdges_detector[0]) && (MCDaxisDistance < MCDDeltaRcut);
        bool recoAcceptance = (abs(MCDjetEta) < MCDetaCut) && (abs(MCDhfY) < MCDyCut);
        bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoDeltaRRange && recoAcceptance;
        //bool recoLevelRange = recoJetPtRange && recoHfPtRange && recoAcceptance;
        bool MCDhfmatch = (MCDjetNConst != -2) ? true : false;
        bool isRealD0 = isTrueSignal(MCDhfMatchedFrom, MCDhfSelectedAs);

        if (MCPhfprompt) {
            // Fill reference and to be corrected 3D distributions using the input TTree
            if (genLevelRange) {
                // Matched entries must not be reflections, non-matched doesn't require this check and enters automatically
                if (!MCDhfmatch || isRealD0) {
                    histStruct.hEfficiencyCorrectedDataMCPOracle.first->Fill(MCPjetPt, MCPDeltaR, MCPhfPt);
                }
            }
        }
    }


    
    //
    // --- Fold the oracle distribution
    //
    // Calculate particle level kinematic efficiency
    histStruct.hKineEffParticleComparison[2] = (TH3D*) histStruct.hKineEffParticleComparison[0]->Clone("hKineEffParticleComparison");
    histStruct.hKineEffParticleComparison[2]->Sumw2();
    histStruct.hKineEffParticleComparison[2]->Divide(histStruct.hKineEffParticleComparison[1]);

    // Calculate particle level kinematic efficiency
    histStruct.hKineEffDetectorComparison[2] = (TH3D*) histStruct.hKineEffDetectorComparison[0]->Clone("hKineEffDetectorComparison");
    histStruct.hKineEffDetectorComparison[2]->Sumw2();
    histStruct.hKineEffDetectorComparison[2]->Divide(histStruct.hKineEffDetectorComparison[1]);

    // Apply particle level kinematic efficiency (multiply)
    TH3D* hTotalGenPartkineff = (TH3D*) histStruct.hEfficiencyCorrectedDataMCPOracle.first->Clone("hTotalGenPartkineff");
    hTotalGenPartkineff->Multiply(histStruct.hKineEffParticleComparison[2]);

    // Fold with 6D response matrix
    TH3D* hFoldedOracle = manualFolding(histStruct.responseComparison.first, hTotalGenPartkineff, histStruct.hKineEffDetectorComparison[2], "hFoldedOracle");

    // Apply detector level kinematic efficiency (divide)
    histStruct.hEfficiencyCorrectedDataMCDOracle.first = (TH3D*) hFoldedOracle->Clone("hEfficiencyCorrectedDataMCDOracle");
    histStruct.hEfficiencyCorrectedDataMCDOracle.first->Divide(histStruct.hKineEffDetectorComparison[2]);

    // Clear padding bins to avoid issues with projections and plotting: 36 < pT,HF < 50 GeV/c
    double hfMin = binning.ptHFEfficiencyBinEdges_detector[0];
    double hfMax = binning.ptHFEfficiencyBinEdges_detector[binning.ptHFEfficiencyBinEdges_detector.size() - 2];
    int hfPtMinBin = histStruct.hEfficiencyCorrectedDataMCDOracle.first->GetZaxis()->FindBin(hfMin);
    int hfPtMaxBin = histStruct.hEfficiencyCorrectedDataMCDOracle.first->GetZaxis()->FindBin(hfMax - 1e-6);
    for (int xBin = 1; xBin <= histStruct.hEfficiencyCorrectedDataMCDOracle.first->GetXaxis()->GetNbins(); xBin++) {
        for (int yBin = 1; yBin <= histStruct.hEfficiencyCorrectedDataMCDOracle.first->GetYaxis()->GetNbins(); yBin++) {
            for (int zBin = 1; zBin <= histStruct.hEfficiencyCorrectedDataMCDOracle.first->GetZaxis()->GetNbins(); zBin++) {
                if (zBin < hfPtMinBin || zBin > hfPtMaxBin) {
                    histStruct.hEfficiencyCorrectedDataMCDOracle.first->SetBinContent(xBin, yBin, zBin, 0);
                    histStruct.hEfficiencyCorrectedDataMCDOracle.first->SetBinError(xBin, yBin, zBin, 0);
                }
            }
        }
    }

    // Create 2D projection
    TH2D* h2D = (TH2D*)histStruct.hEfficiencyCorrectedDataMCDOracle.first->Project3D("yx"); // pT,jet vs DeltaR vs pT,HF
    histStruct.hEfficiencyCorrectedDataMCDOracle.second = (TH2D*) h2D->Clone("h2DEfficiencyCorrectedMCDOracle");
    delete h2D;

    bool useOracle = true;
    if (useOracle) {

        histStruct.hEfficiencyCorrectedData.first = (TH3D*) histStruct.hEfficiencyCorrectedDataMCDOracle.first->Clone(Form("%s_copy", histStruct.hEfficiencyCorrectedDataMCDOracle.first->GetName()));
        histStruct.hEfficiencyCorrectedData.second = (TH2D*) histStruct.hEfficiencyCorrectedDataMCDOracle.second->Clone(Form("%s_copy", histStruct.hEfficiencyCorrectedDataMCDOracle.second->GetName()));
    }
}

void plotHistograms(const EfficiencyData& histStruct, const BinningStruct& binning) {

    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.03);

    //
    double jetptMin = binning.ptjetBinEdges_detector[0];
    double jetptMax = binning.ptjetBinEdges_detector[binning.ptjetBinEdges_detector.size() - 1];
    
    TCanvas* cRun2StyleEfficiency = new TCanvas("cRun2StyleEfficiency", "Run 2 style efficiency", 1920,1080);
    histStruct.hSelEff_run2style[1]->SetMarkerStyle(kOpenCircle);
    histStruct.hSelEff_run2style[1]->SetMarkerColor(30+1*10);
    histStruct.hSelEff_run2style[1]->SetLineColor(30+1*10);
    histStruct.hSelEff_run2style[2]->SetMarkerStyle(kOpenCircle);
    histStruct.hSelEff_run2style[2]->SetMarkerColor(30+2*10);
    histStruct.hSelEff_run2style[2]->SetLineColor(30+2*10);
    histStruct.hSelEff_run2style[1]->SetTitle("Run 2 style efficiency");
    histStruct.hSelEff_run2style[1]->GetXaxis()->SetTitle("p_{T,D^{0}}^{particle} (GeV/c)");
    histStruct.hSelEff_run2style[1]->Draw();
    histStruct.hSelEff_run2style[2]->Draw("same");
    TLegend* legendRun2 = new TLegend(0.5, 0.4, 0.7, 0.5);
    legendRun2->AddEntry(histStruct.hSelEff_run2style[1], "Prompt D^{0}", "LP");
    legendRun2->AddEntry(histStruct.hSelEff_run2style[2], "Non-prompt D^{0}", "LP");
    legendRun2->Draw();

    TCanvas* cResponse = new TCanvas("cResponse", "Response matrix projections", 1920,1080);
    cResponse->Divide(2,2);
    cResponse->cd(1);
    histStruct.responseProjections.first[0]->Draw("colz");
    cResponse->cd(2);
    histStruct.responseProjections.second[0]->Draw("colz");
    cResponse->cd(3);
    histStruct.responseProjections.first[1]->Draw("colz");
    cResponse->cd(4);
    histStruct.responseProjections.second[1]->Draw("colz");

    TCanvas* cKinematicEfficiencies = new TCanvas("cKinematicEfficiencies", "Kinematic efficiencies", 1920,1080);
    cKinematicEfficiencies->Divide(2,2);
    cKinematicEfficiencies->cd(1);
    histStruct.hKEffResponseParticle_Over_TotalParticle.first->Draw("text");
    cKinematicEfficiencies->cd(2);
    histStruct.hKEffResponseParticle_Over_TotalParticle.second->Draw("text");
    cKinematicEfficiencies->cd(3);
    histStruct.hKEffResponseDetector_Over_TotalDetector.first->Draw("text");
    cKinematicEfficiencies->cd(4);
    histStruct.hKEffResponseDetector_Over_TotalDetector.second->Draw("text");
    TCanvas* cKinematicEfficienciesNumDen = new TCanvas("cKinematicEfficienciesNumDen", "Detector kinematic efficiencies numerators and denominators", 1920,1080);
    cKinematicEfficienciesNumDen->Divide(2,2);
    cKinematicEfficienciesNumDen->cd(1);
    histStruct.hKEffResponseParticle.first->SetTitle("Particle level kinematic efficiency numerator");
    histStruct.hKEffResponseParticle.first->Draw("text");
    cKinematicEfficienciesNumDen->cd(2);
    histStruct.hKEffTruthTotalParticle.first->SetTitle("Particle level total distribution for kinematic efficiency");
    histStruct.hKEffTruthTotalParticle.first->Draw("text");
    cKinematicEfficienciesNumDen->cd(3);
    histStruct.hKEffResponseDetector.first->SetTitle("Detector level kinematic efficiency numerator");
    histStruct.hKEffResponseDetector.first->Draw("text");
    cKinematicEfficienciesNumDen->cd(4);
    histStruct.hKEffRecoTotalDetector.first->SetTitle("Detector level total distribution for kinematic efficiency");
    histStruct.hKEffRecoTotalDetector.first->Draw("text");

    TCanvas* cRun3StyleEfficiency = new TCanvas("cRun3StyleEfficiency", "Run 3 style efficiency", 1920,1080);
    histStruct.hSelectionEfficiency.first->SetMarkerStyle(kFullCircle);
    histStruct.hSelectionEfficiency.first->SetMarkerColor(kGreen+2);
    histStruct.hSelectionEfficiency.first->SetLineColor(kGreen+2);
    histStruct.hSelectionEfficiency.second->SetMarkerStyle(kFullCircle);
    histStruct.hSelectionEfficiency.second->SetMarkerColor(kBlue+2);
    histStruct.hSelectionEfficiency.second->SetLineColor(kBlue+2);
    histStruct.hSelectionEfficiency.first->SetTitle("Run 3 style efficiency");
    histStruct.hSelectionEfficiency.first->GetXaxis()->SetTitle("p_{T,D^{0}}^{reco} (GeV/c)");
    histStruct.hSelectionEfficiency.first->Draw();
    histStruct.hSelectionEfficiency.second->Draw("same");
    TLegend* legendRun3 = new TLegend(0.7, 0.8, 0.9, 0.9);
    legendRun3->AddEntry(histStruct.hSelectionEfficiency.first, "Prompt D^{0}", "LP");
    legendRun3->AddEntry(histStruct.hSelectionEfficiency.second, "Non-prompt D^{0}", "LP");
    legendRun3->Draw();
    // Printing efficiency values
    std::cout << "Printing efficiency values for debugging:\n";
    std::cout << "pT,HF (GeV/c)\t ---\t Efficiency\t ---\t Bin" << std::endl;
    for (int iHfBin = 1; iHfBin <= histStruct.hSelectionEfficiency.first->GetNbinsX(); iHfBin++) {
        double eff = histStruct.hSelectionEfficiency.first->GetBinContent(iHfBin);
        double binCenter = histStruct.hSelectionEfficiency.first->GetXaxis()->GetBinCenter(iHfBin);
        double binLowEdge = histStruct.hSelectionEfficiency.first->GetXaxis()->GetBinLowEdge(iHfBin);
        double binUpEdge = histStruct.hSelectionEfficiency.first->GetXaxis()->GetBinLowEdge(iHfBin+1);
        std::cout << "[" << binLowEdge << "-" << binUpEdge << "] GeV/c\t\t ---\t " << eff << "\t ---\t " << iHfBin << std::endl;
    }

    TCanvas* cBeforeAfterScaling = new TCanvas("cBeforeAfterScaling","Before and after scaling",1920,1080);
    cBeforeAfterScaling->cd();
    TH1D* h1DEfficiencyDataBeforeCorrection = histStruct.hEfficiencyDataBeforeCorrection.second->ProjectionY("h1DEfficiencyDataBeforeCorrection");
    h1DEfficiencyDataBeforeCorrection->SetLineColor(kRed+2);
    TH1D* h1DEfficiencyCorrectedData = histStruct.hEfficiencyCorrectedData.second->ProjectionY("h1DEfficiencyCorrectedData");
    h1DEfficiencyCorrectedData->SetLineColor(kBlue+2);
    TLegend* legBefAft = new TLegend(0.6,0.6,0.8,0.75);
    legBefAft->AddEntry(h1DEfficiencyDataBeforeCorrection,"Before correction","lp");
    legBefAft->AddEntry(h1DEfficiencyCorrectedData,"After correction","lp");
    legBefAft->Draw();

    TCanvas* cDenominators = new TCanvas("cDenominators","Denominator distributions used for efficiency estimation",1920,1080);
    gStyle->SetOptStat(1111);
    cDenominators->Divide(3,3);
    cDenominators->cd(1);
    histStruct.hHfPtYieldTruth.first->SetTitle("Prompt denominator before folding");
    histStruct.hHfPtYieldTruth.first->SetMarkerStyle(kOpenCircle);
    gPad->SetLogy(1);
    histStruct.hHfPtYieldTruth.first->Draw();
    cDenominators->cd(2);
    histStruct.hHfPtYieldTruthCorrected.first->SetTitle("Prompt denominator after folding");
    histStruct.hHfPtYieldTruthCorrected.first->SetMarkerStyle(kOpenCircle);
    gPad->SetLogy(1);
    histStruct.hHfPtYieldTruthCorrected.first->Draw();
    cDenominators->cd(4);
    histStruct.hHfPtYieldTruth.second->SetTitle("Non-prompt denominator before folding");
    histStruct.hHfPtYieldTruth.second->SetMarkerStyle(kOpenCircle);
    gPad->SetLogy(1);
    histStruct.hHfPtYieldTruth.second->Draw();
    cDenominators->cd(5);
    histStruct.hHfPtYieldTruthCorrected.second->SetTitle("Non-prompt denominator after folding");
    histStruct.hHfPtYieldTruthCorrected.second->SetMarkerStyle(kOpenCircle);
    gPad->SetLogy(1);
    histStruct.hHfPtYieldTruthCorrected.second->Draw();
    cDenominators->cd(7);
    histStruct.hMcpPt[1]->SetTitle("Prompt denominator from run 2 style efficiency");
    histStruct.hMcpPt[1]->SetMarkerStyle(kOpenCircle);
    gPad->SetLogy(1);
    histStruct.hMcpPt[1]->Draw();
    cDenominators->cd(8);
    histStruct.hMcdPt[1]->SetTitle("Prompt numerator from run 2 style efficiency");
    histStruct.hMcdPt[1]->SetMarkerStyle(kOpenCircle);
    gPad->SetLogy(1);
    histStruct.hMcdPt[1]->Draw();
    cDenominators->cd(9);
    int minBin, maxBin;
    minBin = histStruct.hYieldTruth.first->GetXaxis()->FindBin(jetptMin);
    //maxBin = histStruct.hYieldTruth.first->GetXaxis()->FindBin(jetptMax - 1e-6);
    maxBin = histStruct.hYieldTruth.first->GetNbinsX();
    TH1D* hRun3StyleNumerator = histStruct.hYieldMeasured.first->ProjectionY("hRun3StyleNumerator", minBin, maxBin);
    hRun3StyleNumerator->SetTitle("Prompt numerator from run 3 style efficiency");
    hRun3StyleNumerator->Sumw2();
    gPad->SetLogy(1);
    hRun3StyleNumerator->Draw();
    cDenominators->cd(6);
    TH1D* hNumeratorRun2Run3Ratio = (TH1D*) histStruct.hMcdPt[1]->Clone("hNumeratorRun2Run3Ratio");
    hNumeratorRun2Run3Ratio->SetTitle("(run 2)/(run 3) numerators ratio both at detector level");
    hNumeratorRun2Run3Ratio->Divide(hRun3StyleNumerator);
    gPad->SetLogy(1);
    hNumeratorRun2Run3Ratio->Draw();
    cDenominators->cd(3);
    TH1D* hDenominatorRun2Run3Ratio = (TH1D*) histStruct.hMcpPt[1]->Clone("hDenominatorRun2Run3Ratio");
    hDenominatorRun2Run3Ratio->SetTitle("(run 2)/(run 3) denominators ratio both at particle level");
    hDenominatorRun2Run3Ratio->Divide(histStruct.hHfPtYieldTruth.first);
    gPad->SetLogy(1);
    hDenominatorRun2Run3Ratio->Draw();

    TCanvas* cNumerators = new TCanvas("","Numerator distributions used for efficiency estimation",1920,1080);
    cNumerators->SetLogy(1);
    cNumerators->Divide(2,2);
    cNumerators->cd(1);
    minBin = histStruct.hYieldMeasured.first->GetXaxis()->FindBin(jetptMin);
    maxBin = histStruct.hYieldMeasured.first->GetNbinsX(); // include all jets above jetptMin
    TH1D* hHfPtYieldMeasuredPromptNumerator = (TH1D*) histStruct.hYieldMeasured.first->ProjectionY("hHfPtYieldMeasuredPromptNumerator", minBin, maxBin);
    hHfPtYieldMeasuredPromptNumerator->Sumw2();
    hHfPtYieldMeasuredPromptNumerator->SetTitle("Prompt numerator from run 3 style detector selection efficiency");
    gPad->SetLogy(1);
    hHfPtYieldMeasuredPromptNumerator->Draw();
    cNumerators->cd(2);
    minBin = histStruct.hNumerator_prompt_part_run3style_perJetPt->GetXaxis()->FindBin(jetptMin);
    maxBin = histStruct.hNumerator_prompt_part_run3style_perJetPt->GetNbinsX(); // include all jets above jetptMin
    TH1D* hHfPtYieldTruthPromptNumerator = (TH1D*) histStruct.hNumerator_prompt_part_run3style_perJetPt->ProjectionY("hHfPtYieldTruthPromptNumerator", minBin, maxBin);
    hHfPtYieldTruthPromptNumerator->Sumw2();
    hHfPtYieldTruthPromptNumerator->SetTitle("Prompt numerator from run 3 style particle selection efficiency");
    gPad->SetLogy(1);
    hHfPtYieldTruthPromptNumerator->Draw();
    cNumerators->cd(3);
    histStruct.hYieldMeasured.first->Draw("colz");
    cNumerators->cd(4);
    histStruct.hNumerator_prompt_part_run3style_perJetPt->Draw("colz");

    // Efficiency per jet pT interval
    TCanvas* cEfficiencyPerJetPt = new TCanvas("cEfficiencyPerJetPt","Efficiency per jet pT interval",1800,1000);
    cEfficiencyPerJetPt->cd();
    TLegend* leg_per_jetpt = new TLegend(0.7, 0.7, 0.9, 0.9);
    for (int iJetPt = 0; iJetPt < histStruct.hSelEff_run2style_per_jetpt.size(); iJetPt++) {
        //
        histStruct.hSelEff_run2style_per_jetpt[iJetPt]->SetLineColor(kBlack+iJetPt);
        histStruct.hSelEff_run2style_per_jetpt[iJetPt]->SetMarkerStyle(kFullCircle);
        double iJetptMin = binning.ptjetBinEdges_particle[iJetPt];
        double iJetptMax = binning.ptjetBinEdges_particle[iJetPt+1];
        histStruct.hSelEff_run2style_per_jetpt[iJetPt]->GetYaxis()->SetTitle("Efficiency#times Acceptance");
        histStruct.hSelEff_run2style_per_jetpt[iJetPt]->GetYaxis()->SetRangeUser(0.,0.3);
        histStruct.hSelEff_run2style_per_jetpt[iJetPt]->Draw(iJetPt == 0 ? "" : "same");
        leg_per_jetpt->AddEntry(histStruct.hSelEff_run2style_per_jetpt[iJetPt],Form("p_{T,jet}#in[%.0f-%.0f] GeV/c",iJetptMin,iJetptMax),"ple");
    }
    latex->DrawLatex(0.15, 0.85, Form("Projected in #DeltaR #in [%.0f, %.1f]", binning.deltaRBinEdges_particle[0], binning.deltaRBinEdges_particle[binning.deltaRBinEdges_particle.size()-1]));
    leg_per_jetpt->Draw();

    TCanvas* cEfficiencyPerJetPtDetector = new TCanvas("cEfficiencyPerJetPtDetector","Efficiency per jet pT interval at detector level",1800,1000);
    cEfficiencyPerJetPtDetector->cd();
    TLegend* leg_per_jetpt_detector = new TLegend(0.7, 0.7, 0.9, 0.9);
    for (int iJetBin = 0; iJetBin < histStruct.hYieldMeasured.first->GetNbinsX(); iJetBin++) {
        //
        int theBin = iJetBin + 1; // binning starts at 1 in ROOT
        
        TH1D* hNumerator = histStruct.hYieldMeasured.first->ProjectionY(Form("hEffDetPerJetptPromptNumerator_%d", theBin), theBin, theBin);
        hNumerator->Sumw2();
        hNumerator->SetTitle("Prompt detector level selection efficiency per jet pT interval");
        TH1D* hDenominator = histStruct.hYieldTruthCorrected.first->ProjectionY(Form("hEffDetPerJetptPromptDenominator_%d", theBin), theBin, theBin);
        hDenominator->Sumw2();
        hNumerator->Divide(hDenominator);
        hNumerator->SetLineColor(kBlack+theBin);
        hNumerator->SetMarkerColor(kBlack+theBin);
        hNumerator->SetMarkerStyle(kFullCircle);
        hNumerator->GetYaxis()->SetTitle("Efficiency#times Acceptance");
        hNumerator->GetYaxis()->SetRangeUser(0.,0.3);
        hNumerator->SetStats(0);
        hNumerator->Draw(iJetBin == 0 ? "" : "same");

        leg_per_jetpt_detector->AddEntry(hNumerator, Form("p_{T,jet}#in[%.0f-%.0f] GeV/c", binning.ptjetBinEdges_detector[iJetBin], binning.ptjetBinEdges_detector[iJetBin+1]), "ple");
        std::cout << "Detector selection efficiency for jet pT in [" << binning.ptjetBinEdges_detector[iJetBin] << ", " << binning.ptjetBinEdges_detector[iJetBin+1] << "] GeV/c at HF bin 1 is " << hNumerator->GetBinContent(1) << std::endl;
    }
    histStruct.hSelectionEfficiency.first->SetLineColor(kBlack);
    histStruct.hSelectionEfficiency.first->SetMarkerColor(kBlack);
    histStruct.hSelectionEfficiency.first->Draw("same");
    leg_per_jetpt_detector->AddEntry(histStruct.hSelectionEfficiency.first, "Overall", "LP");
    leg_per_jetpt_detector->Draw();
    for (int j=1;j<=2;++j) {  // [5,7] and [7,10]
        printf("jet bin %d: num=%.1f  den=%.4f\n", j, histStruct.hYieldMeasured.first->GetBinContent(j,1), histStruct.hYieldTruthCorrected.first->GetBinContent(j,1));
    }
    TCanvas* cEffKinNumDen = new TCanvas("cEffKinNumDen","Kinematic efficiency numerator and denominator for jet pT in [5,7] GeV/c", 1920,1080);
    cEffKinNumDen->Divide(2,2);
    cEffKinNumDen->cd(1);
    histStruct.hYieldMeasured.first->SetTitle("Numerator of #varepsilon_{sel}^{reco}");
    histStruct.hYieldMeasured.first->Draw("colz");
    cEffKinNumDen->cd(2);
    histStruct.hYieldTruthCorrected.first->SetTitle("Denominator of #varepsilon_{sel}^{reco}");
    histStruct.hYieldTruthCorrected.first->Draw("colz");
    cEffKinNumDen->cd(3);
    histStruct.hYieldMeasured.first->Draw("text");
    cEffKinNumDen->cd(4);
    histStruct.hYieldTruthCorrected.first->Draw("text");

    TCanvas* cEfficiencyPerJetPtParticle = new TCanvas("cEfficiencyPerJetPtParticle","Efficiency per jet pT interval at particle level",1800,1000);
    cEfficiencyPerJetPtParticle->cd();
    TLegend* leg_per_jetpt_particle = new TLegend(0.7, 0.7, 0.9, 0.9);
    for (int iJetBin = 0; iJetBin < histStruct.hEfficiency_prompt_part_run3style_perJetPt->GetNbinsX(); iJetBin++) {

        int theBin = iJetBin + 1; // binning starts at 1 in ROOT

        TH1D* hEfficiencyPerJetPtParticlePrompt = (TH1D*) histStruct.hEfficiency_prompt_part_run3style_perJetPt->ProjectionY(Form("hEffPartPerJetptPromptNumerator_%d", theBin), theBin, theBin);
        hEfficiencyPerJetPtParticlePrompt->SetTitle("Prompt particle level selection efficiency per jet pT interval");
        hEfficiencyPerJetPtParticlePrompt->SetLineColor(kBlack+theBin);
        hEfficiencyPerJetPtParticlePrompt->SetMarkerColor(kBlack+theBin);
        hEfficiencyPerJetPtParticlePrompt->SetMarkerStyle(kFullCircle);
        hEfficiencyPerJetPtParticlePrompt->GetYaxis()->SetTitle("Efficiency#times Acceptance");
        hEfficiencyPerJetPtParticlePrompt->GetYaxis()->SetRangeUser(0.,0.3);
        hEfficiencyPerJetPtParticlePrompt->SetStats(0);
        hEfficiencyPerJetPtParticlePrompt->Draw(iJetBin == 0 ? "" : "same");

        leg_per_jetpt_particle->AddEntry(hEfficiencyPerJetPtParticlePrompt, Form("p_{T,jet}#in[%.0f-%.0f] GeV/c", binning.ptjetBinEdges_detector[iJetBin], binning.ptjetBinEdges_detector[iJetBin+1]), "ple");

    }
    histStruct.hEfficiency_prompt_part_run3style->SetLineColor(kBlack);
    histStruct.hEfficiency_prompt_part_run3style->SetMarkerColor(kBlack);
    histStruct.hEfficiency_prompt_part_run3style->Draw("same");
    leg_per_jetpt_particle->AddEntry(histStruct.hEfficiency_prompt_part_run3style, "Overall", "LP");
    leg_per_jetpt_particle->Draw();

    // Efficiency per deltaR interval
    TCanvas* cEfficiencyPerDeltaR = new TCanvas("cEfficiencyPerDeltaR","Efficiency per jet pT interval",1800,1000);
    cEfficiencyPerDeltaR->cd();
    TLegend* leg_per_deltaR = new TLegend(0.7, 0.6, 0.9, 0.9);
    for (int iDeltaR = 0; iDeltaR < histStruct.hSelEff_run2style_per_deltaR.size(); iDeltaR++) {
        //
        histStruct.hSelEff_run2style_per_deltaR[iDeltaR]->SetLineColor(kBlack+iDeltaR);
        histStruct.hSelEff_run2style_per_deltaR[iDeltaR]->SetMarkerStyle(kFullCircle);
        double iDeltaRMin = binning.deltaRBinEdges_particle[iDeltaR];
        double iDeltaRMax = binning.deltaRBinEdges_particle[iDeltaR+1];
        histStruct.hSelEff_run2style_per_deltaR[iDeltaR]->GetYaxis()->SetTitle("Efficiency#times Acceptance");
        histStruct.hSelEff_run2style_per_deltaR[iDeltaR]->GetYaxis()->SetRangeUser(0.,1.0);
        histStruct.hSelEff_run2style_per_deltaR[iDeltaR]->Draw(iDeltaR == 0 ? "" : "same");
        leg_per_deltaR->AddEntry(histStruct.hSelEff_run2style_per_deltaR[iDeltaR],Form("#DeltaR#in[%.2f-%.2f]",iDeltaRMin,iDeltaRMax),"ple");
    }
    latex->DrawLatex(0.15, 0.85, Form("Projected in p_{T,jet} #in [%.0f, %.0f] GeV/c", jetptMin, jetptMax));
    leg_per_deltaR->Draw();

    // Efficiency corrected distribution
    TCanvas* cEfficiencyCorrectedData = new TCanvas("cEfficiencyCorrectedData", "Efficiency corrected data", 1920,1080);
    cEfficiencyCorrectedData->Divide(2,2);
    cEfficiencyCorrectedData->cd(1);
    histStruct.hEfficiencyCorrectedData.first->Draw("colz");//hEfficiencyCorrectedDataMCDOracle, hEfficiencyCorrectedData, hEfficiencyCorrectedDataMCPOracle
    cEfficiencyCorrectedData->cd(2);
    histStruct.hEfficiencyCorrectedData.second->Draw("colz");
    // Particle level kinematic efficiency used for oracle calculation
    TCanvas* cOraclePartKineEff = new TCanvas("cOraclePartKineEff", "Kinematic efficiency used for oracle calculation", 1920,1080);
    cOraclePartKineEff->Divide(2,2);
    cOraclePartKineEff->cd(1);
    TH2D* hOraclePartKineEff_yx = (TH2D*) histStruct.hKineEffParticleComparison[0]->Project3D("yx"); // copy numerator
    TH2D* hOraclePartKineEffDen_yx = (TH2D*) histStruct.hKineEffParticleComparison[1]->Project3D("yx");
    hOraclePartKineEff_yx->Divide(hOraclePartKineEffDen_yx);
    hOraclePartKineEff_yx->Draw("text");
    cOraclePartKineEff->cd(2);
    TH2D* hOraclePartKineEff_zy = (TH2D*) histStruct.hKineEffParticleComparison[0]->Project3D("zy"); // copy numerator
    TH2D* hOraclePartKineEffDen_zy = (TH2D*) histStruct.hKineEffParticleComparison[1]->Project3D("zy");
    hOraclePartKineEff_zy->Divide(hOraclePartKineEffDen_zy);
    hOraclePartKineEff_zy->Draw("text");
    cOraclePartKineEff->cd(3);
    TH2D* hOraclePartKineEff_xz = (TH2D*) histStruct.hKineEffParticleComparison[0]->Project3D("xz"); // copy numerator
    TH2D* hOraclePartKineEffDen_xz = (TH2D*) histStruct.hKineEffParticleComparison[1]->Project3D("xz");
    hOraclePartKineEff_xz->Divide(hOraclePartKineEffDen_xz);
    gPad->SetLogx();
    hOraclePartKineEff_xz->Draw("text");
    // Detector level kinematic efficiency used for oracle calculation
    TCanvas* cOracleDetKineEff = new TCanvas("cOracleDetKineEff", "Kinematic efficiency used for oracle calculation", 1920,1080);
    cOracleDetKineEff->Divide(2,2);
    cOracleDetKineEff->cd(1);
    TH2D* hOracleDetKineEff_yx = (TH2D*) histStruct.hKineEffDetectorComparison[0]->Project3D("yx"); // copy numerator
    TH2D* hOracleDetKineEffDen_yx = (TH2D*) histStruct.hKineEffDetectorComparison[1]->Project3D("yx");
    hOracleDetKineEff_yx->Divide(hOracleDetKineEffDen_yx);
    hOracleDetKineEff_yx->Draw("text");
    cOracleDetKineEff->cd(2);
    TH2D* hOracleDetKineEff_zy = (TH2D*) histStruct.hKineEffDetectorComparison[0]->Project3D("zy"); // copy numerator
    TH2D* hOracleDetKineEffDen_zy = (TH2D*) histStruct.hKineEffDetectorComparison[1]->Project3D("zy");
    hOracleDetKineEff_zy->Divide(hOracleDetKineEffDen_zy);
    hOracleDetKineEff_zy->Draw("text");
    cOracleDetKineEff->cd(3);
    TH2D* hOracleDetKineEff_xz = (TH2D*) histStruct.hKineEffDetectorComparison[0]->Project3D("xz"); // copy numerator
    TH2D* hOracleDetKineEffDen_xz = (TH2D*) histStruct.hKineEffDetectorComparison[1]->Project3D("xz");
    hOracleDetKineEff_xz->Divide(hOracleDetKineEffDen_xz);
    gPad->SetLogx();
    hOracleDetKineEff_xz->Draw("text");

    TCanvas* cResponseComparison = new TCanvas("cResponseComparison", "Response comparison", 1920,1080);
    cResponseComparison->Divide(2,2);
    cResponseComparison->cd(1);
    gPad->SetLogz();
    TH2D* hResponseComparison = (TH2D*) histStruct.responseComparison.first.Hresponse();
    hResponseComparison->Draw("colz");
    cResponseComparison->cd(2);
    histStruct.responseProjections.first[0]->Draw("text"); // pT,jet
    cResponseComparison->cd(3);
    histStruct.responseProjections.first[1]->Draw("text"); // pT,HF
    cResponseComparison->cd(4);
    histStruct.responseProjections.first[2]->Draw("colz"); // DeltaR
    //
    // Storing in a single pdf file
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../Images/5-ClosureTest/Second/" + sEmmaBins + "/" + binning.dataPeriod + "/";
    cRun2StyleEfficiency->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf(",jetptMin,jetptMax));
    cResponse->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cKinematicEfficiencies->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cKinematicEfficienciesNumDen->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cNumerators->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cDenominators->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cRun3StyleEfficiency->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cEfficiencyPerJetPt->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cEfficiencyPerJetPtDetector->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cEffKinNumDen->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cEfficiencyPerJetPtParticle->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cEfficiencyPerDeltaR->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cEfficiencyCorrectedData->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cOraclePartKineEff->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cOracleDetKineEff->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cResponseComparison->Print(imagePath + Form("closureTest2_efficiency_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));
}

EfficiencyData EfficiencyClosure(TFile* fClosureInput, TH3D* hBackgroundSubtracted, const BinningStruct& binning) {

    std::cout << "Calculating efficiencies..." << std::endl;

    // Calculate run 2 style efficiency (to be used in run 3 style calculation): inclusive, prompt-only, non-prompt only
    EfficiencyData histStruct = run2StyleEfficiency(fClosureInput, binning);

    // Calculate particle and detector level kinematic efficiencies
    foldingObjects(fClosureInput, histStruct, binning, hBackgroundSubtracted);

    // Calculate run 3 style efficiency: 0 = prompt, 1 = non-prompt
    run3StyleEfficiency(fClosureInput, histStruct, binning);

    // Perform efficiency correction to background subtracted data
    TH2D* hEfficiencyCorrectedData = performEfficiencyCorrection(hBackgroundSubtracted, histStruct);
    
    // Create oracle distribution on detector level
    createOracleDistribution(fClosureInput, histStruct, binning, hBackgroundSubtracted);

    // Plot selection/kinematic efficiencies and response matrix projections
    plotHistograms(histStruct, binning);

    std::cout << "Efficiencies calculated and correction applied." << std::endl;

    return histStruct;
}
