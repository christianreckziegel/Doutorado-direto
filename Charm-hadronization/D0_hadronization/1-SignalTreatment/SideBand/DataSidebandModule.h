#include <variant> // parameter accept two types of entities

Double_t PowerLaw(double* x, double* par) {
    Double_t m = x[0];
    Double_t a = par[ParameterSlot::kBkg0];
    Double_t b = par[ParameterSlot::kBkg1];

    // Defining the custom function
    Double_t result = a * TMath::Power(m, b);
    return result;
}

TF1* MakeChannelTF1(const TString& name,TH1* hTemplate, int kRatioSlot, double lowMassLimit, double highMassLimit) {
    const double norm = hTemplate ? hTemplate->Integral() : 0.;
    
    // Lambda function for the actual function pointer (can use external parameters)
    auto channel = [hTemplate, norm, kRatioSlot](double* x, double* p) -> double {
        if (!hTemplate || (norm <= 0.)) {
            return 0.;
        }
        // Linear interpolation between bin centres. At a bin centre it returns exactlu the bin content.
        // The fit evaluates the TF1 at the bin centres, so the fit is identical to using GetBinContent,
        // but the drawn component is a smooth line instead of a staircase
        const double probability = hTemplate->Interpolate(x[0]) / norm;
        return p[ParameterSlot::kYield] * p[kRatioSlot] * probability;
    };
    return new TF1(name, channel, lowMassLimit, highMassLimit, ParameterSlot::kNPar);
}

FitsGroup performDATAFits(const MCTemplateHistograms& histogramsGroup, const double& jetptMin, const double& jetptMax, const BinningStruct& binning,
                          const FitModelType modelToUse,
                          std::variant<MCTemplatesData*, TFile*> mcTemplatesSource, // either a mcTemplatesDataMC pointer or a TFile* will be passed to fetch the MC templates
                          TString bdtScanHistName = "") {
    
    FitsGroup fitsGroupDATA;
    MCTemplatesData* mcTemplatesDataMC = nullptr;
    
    //
    // Fetch the MC templates
    //
    if (std::holds_alternative<TFile*>(mcTemplatesSource)) {
        TFile* fMCTemplates = std::get<TFile*>(mcTemplatesSource);
        if (fMCTemplates && !fMCTemplates->IsZombie()) {
            // Fill MCTemplatesData with stuff from fMCTemplates file
            mcTemplatesDataMC = new MCTemplatesData();
            int nHistos = binning.ptHFBinEdges_detector.size() - 1;
            for (size_t iHFPt = 0; iHFPt < nHistos; iHFPt++) {
                // Get all correlated background channels for each HF pT bin
                mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal.emplace_back((TH1D*) fMCTemplates->Get(Form("Histograms/1_d/h_invariant_mass_1dprojection_signal_HF_pt%d_projection", (int)iHFPt)));
                mcTemplatesDataMC->histograms.h_invariant_mass_1d_reflections.emplace_back((TH1D*) fMCTemplates->Get(Form("Histograms/1_d/h_invariant_mass_1dprojection_reflections_HF_pt%d_projection", (int)iHFPt)));
                mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiKPi0.emplace_back((TH1D*) fMCTemplates->Get(Form("Histograms/1_d/h_invariant_mass_1dprojection_D0ToPiKPi0_HF_pt%d_projection", (int)iHFPt)));
                mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPi.emplace_back((TH1D*) fMCTemplates->Get(Form("Histograms/1_d/h_invariant_mass_1dprojection_D0ToPiPi_HF_pt%d_projection", (int)iHFPt)));
                mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPiPi0.emplace_back((TH1D*) fMCTemplates->Get(Form("Histograms/1_d/h_invariant_mass_1dprojection_D0ToPiPiPi0_HF_pt%d_projection", (int)iHFPt)));
                mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToKK.emplace_back((TH1D*) fMCTemplates->Get(Form("Histograms/1_d/h_invariant_mass_1dprojection_D0ToKK_HF_pt%d_projection", (int)iHFPt)));
                
                // Get signal and reflections fits
                mcTemplatesDataMC->fits.f_signal.emplace_back((TF1*) fMCTemplates->Get(Form("Fits/Signal/f_signal_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data())));
                mcTemplatesDataMC->fits.f_reflections.emplace_back((TF1*) fMCTemplates->Get(Form("Fits/Reflections/f_reflections_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data())));

            }
        }
    } else if (std::holds_alternative<MCTemplatesData*>(mcTemplatesSource)) {
        mcTemplatesDataMC = std::get<MCTemplatesData*>(mcTemplatesSource);
    } else {
        std::cout << "Warning: no MC templates given." << std::endl;
    }
    
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {
        const double lowMassLimit = binning.minMass[iHFPt];
        const double highMassLimit = binning.maxMass[iHFPt];

        if (modelToUse == FitModelType::FullPowerLaw) {
            // --- Create the TF1 model for each correlated background channel by using its TH1 shape and N_channel/N_signal as a parameter
            fitsGroupDATA.f_signal.emplace_back(new TF1(Form("f_signal_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), DSCBFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
            fitsGroupDATA.f_combinatorial_background.emplace_back(new TF1(Form("f_combinatorial_background_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), PowerLaw, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
            // The reflections can be obtained through the fit on the MC template or through the TH1 template itself
            fitsGroupDATA.f_reflections.emplace_back(new TF1(Form("f_reflections_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), DoubleGaussianFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
            // fitsGroupDATA.f_reflections.emplace_back(MakeChannelTF1(Form("f_reflections_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), mcTemplatesDataMC->histograms.h_invariant_mass_1d_reflections[iHFPt], ParameterSlot::kKRefl, lowMassLimit, highMassLimit));
            fitsGroupDATA.f_D0ToPiKPi0.emplace_back(MakeChannelTF1(Form("f_D0ToPiKPi0_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiKPi0[iHFPt], ParameterSlot::kKPiKPi0, lowMassLimit, highMassLimit));
            fitsGroupDATA.f_D0ToPiPi.emplace_back(MakeChannelTF1(Form("f_D0ToPiPi_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPi[iHFPt], ParameterSlot::kKPiPi, lowMassLimit, highMassLimit));
            fitsGroupDATA.f_D0ToPiPiPi0.emplace_back(MakeChannelTF1(Form("f_D0ToPiPiPi0_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt], ParameterSlot::kKPiPiPi0, lowMassLimit, highMassLimit));
            fitsGroupDATA.f_D0ToKK.emplace_back(MakeChannelTF1(Form("f_D0ToKK_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToKK[iHFPt], ParameterSlot::kKKK, lowMassLimit, highMassLimit));
            // --- Create the total TF1 model including all contributions
            std::vector<TF1*> components = {fitsGroupDATA.f_signal.back(), fitsGroupDATA.f_combinatorial_background.back(), fitsGroupDATA.f_reflections.back(), fitsGroupDATA.f_D0ToPiKPi0.back(), fitsGroupDATA.f_D0ToPiPi.back(), fitsGroupDATA.f_D0ToPiPiPi0.back(), fitsGroupDATA.f_D0ToKK.back()};
            auto TotalFitFunction = [components](double* x, double* p) -> double {
                double sum = 0.;
                // Evaluate each piece with the TOTAL's parameters
                for (TF1* component : components) {
                    sum += component->EvalPar(x, p);
                }
                return sum;
            };
            fitsGroupDATA.f_total_data.emplace_back(new TF1(Form("f_total_data_DATA_hfpt%zu_jetpt_%.0f_%.0f_%s", iHFPt, jetptMin, jetptMax, bdtScanHistName.Data()), TotalFitFunction, lowMassLimit, highMassLimit, ParameterSlot::kNPar));
            // Set parameters' names
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kYield, "Yield");      // free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kM0, "m0");            // free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kSigma, "sigma");      // free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kAlphaL, "alphaL");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kNL, "nL");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kAlphaR, "alphaR");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kNR, "nR");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kNBins, "nBins");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kBinWidth, "binWidth");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kFitLow, "fitLowBound");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kKRefl, "ratioRefl");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kKPiKPi0, "ratioPiKPi0");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kKPiPi, "ratioPiPi");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kKPiPiPi0, "ratioPiPiPi0");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kKKK, "ratioKK");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kBkg0, "back0");       // free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kBkg1, "back1");       // free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kBkg2, "back2");       // free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kFracRefl12, "Nrefl1OverNrefl2"); // reflection fit: double gaussian; free parameter
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kM0Refl1, "m0Refl1");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kSigmaRefl1, "sigmaRefl1");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kM0Refl2, "m0Refl2");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kSigmaRefl2, "sigmaRefl2");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kAlphaLRefl, "alphaLRefl"); // reflection fit: double sided crystal ball
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kNLRefl, "nLRefl");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kAlphaRRefl, "alphaRRefl");
            fitsGroupDATA.f_total_data.back()->SetParName(ParameterSlot::kNRRefl, "nRRefl");
            // Fix parameters
            double r_reflections = mcTemplatesDataMC->histograms.h_invariant_mass_1d_reflections[iHFPt]->Integral() / mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal[iHFPt]->Integral();
            double r_D0ToPiKPi0 = mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->Integral() / mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal[iHFPt]->Integral();
            double r_D0ToPiPi = mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPi[iHFPt]->Integral() / mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal[iHFPt]->Integral();
            double r_D0ToPiPiPi0 = mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->Integral() / mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal[iHFPt]->Integral();
            double r_D0ToKK = mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToKK[iHFPt]->Integral() / mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal[iHFPt]->Integral();
            // fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kYield, "Yield"); // free parameter
            // fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kM0, "m0"); // free parameter
            // fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kSigma, "sigma"); // free parameter
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kAlphaL, mcTemplatesDataMC->fits.f_signal[iHFPt]->GetParameter(ParameterSlot::kAlphaL));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kNL, mcTemplatesDataMC->fits.f_signal[iHFPt]->GetParameter(ParameterSlot::kNL));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kAlphaR, mcTemplatesDataMC->fits.f_signal[iHFPt]->GetParameter(ParameterSlot::kAlphaR));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kNR, mcTemplatesDataMC->fits.f_signal[iHFPt]->GetParameter(ParameterSlot::kNR));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kNBins, histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetNbinsX());
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kBinWidth, histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetBinWidth(1));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kFitLow, lowMassLimit);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kKRefl, r_reflections);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kKPiKPi0, r_D0ToPiKPi0);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kKPiPi, r_D0ToPiPi);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kKPiPiPi0, r_D0ToPiPiPi0);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kKKK, r_D0ToKK);
            // fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kBkg0, "back0"); // free parameter
            // fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kBkg1, "back1"); // free parameter
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kBkg2, 0.); // free parameter if power law function was chosen
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kFracRefl12, mcTemplatesDataMC->fits.f_reflections[iHFPt]->GetParameter(ParameterSlot::kFracRefl12)); // reflection fit: double gaussian;
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kM0Refl1, mcTemplatesDataMC->fits.f_reflections[iHFPt]->GetParameter(ParameterSlot::kM0Refl1));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kSigmaRefl1, mcTemplatesDataMC->fits.f_reflections[iHFPt]->GetParameter(ParameterSlot::kSigmaRefl1));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kM0Refl2, mcTemplatesDataMC->fits.f_reflections[iHFPt]->GetParameter(ParameterSlot::kM0Refl2));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kSigmaRefl2, mcTemplatesDataMC->fits.f_reflections[iHFPt]->GetParameter(ParameterSlot::kSigmaRefl2));
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kAlphaLRefl, 0.); // reflection fit: double sided crystal ball
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kNLRefl, 0.);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kAlphaRRefl, 0.);
            fitsGroupDATA.f_total_data.back()->FixParameter(ParameterSlot::kNRRefl, 0.);
            // Set parameter limits
            fitsGroupDATA.f_total_data.back()->SetParLimits(ParameterSlot::kYield, 0., 1.5 * histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->Integral());
            fitsGroupDATA.f_total_data.back()->SetParLimits(ParameterSlot::kM0, FitsGroup::m0 - FitsGroup::sigma0, FitsGroup::m0 + FitsGroup::sigma0);
            fitsGroupDATA.f_total_data.back()->SetParLimits(ParameterSlot::kSigma, 0.1 * FitsGroup::sigma0, 3 * FitsGroup::sigma0);
            fitsGroupDATA.f_total_data.back()->SetParLimits(ParameterSlot::kBkg0, 0.,TMath::Infinity()); // Power law background: [0] * x ^[1]
            fitsGroupDATA.f_total_data.back()->SetParLimits(ParameterSlot::kBkg1, -TMath::Infinity(), 0.);
            // Set parameter initial values
            fitsGroupDATA.f_total_data.back()->SetParameter(ParameterSlot::kYield, 0.2 * histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->Integral());
            fitsGroupDATA.f_total_data.back()->SetParameter(ParameterSlot::kM0, FitsGroup::m0);
            fitsGroupDATA.f_total_data.back()->SetParameter(ParameterSlot::kSigma, FitsGroup::sigma0);
            fitsGroupDATA.f_total_data.back()->SetParameter(ParameterSlot::kBkg0, 0.5 * histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->Integral());
            fitsGroupDATA.f_total_data.back()->SetParameter(ParameterSlot::kBkg1, -10.);
            // Perform actual fit
            histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->Fit(fitsGroupDATA.f_total_data.back(), "RQNSL");
            fitsGroupDATA.f_total_data.back()->SetLineColor(histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetLineColor()); // inherit color from the histogram
        
            // Correct channel parameters by the one obtained through the TOTAL
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kYield, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kYield));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kKRefl, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kKRefl));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kBinWidth, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kBinWidth));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kNBins, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kNBins));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kFitLow, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kFitLow));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kFracRefl12, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kFracRefl12));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kM0Refl1, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kM0Refl1));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kSigmaRefl1, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kSigmaRefl1));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kM0Refl2, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kM0Refl2));
            fitsGroupDATA.f_reflections.back()->FixParameter(ParameterSlot::kSigmaRefl2, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kSigmaRefl2));
            fitsGroupDATA.f_reflections.back()->SetLineColor(mcTemplatesDataMC->histograms.h_invariant_mass_1d_reflections[iHFPt]->GetLineColor()); // inherit its color from the MC histogram
            fitsGroupDATA.f_combinatorial_background.back()->FixParameter(ParameterSlot::kBkg0, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kBkg0));
            fitsGroupDATA.f_combinatorial_background.back()->FixParameter(ParameterSlot::kBkg1, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kBkg1));
            fitsGroupDATA.f_combinatorial_background.back()->SetLineColor(kBrown);
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kYield, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kYield));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kM0, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kM0));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kSigma, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kSigma));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kAlphaL, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kAlphaL));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kNL, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kNL));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kAlphaR, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kAlphaR));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kNR, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kNR));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kNBins, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kNBins));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kBinWidth, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kBinWidth));
            fitsGroupDATA.f_signal.back()->FixParameter(ParameterSlot::kFitLow, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kFitLow));
            fitsGroupDATA.f_signal[iHFPt]->SetLineColor(mcTemplatesDataMC->histograms.h_invariant_mass_1d_signal[iHFPt]->GetLineColor()); // inherit its color from the MC histogram
            fitsGroupDATA.f_D0ToPiKPi0.back()->SetParameter(ParameterSlot::kYield, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kYield));
            fitsGroupDATA.f_D0ToPiKPi0.back()->FixParameter(ParameterSlot::kKPiKPi0, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kKPiKPi0));
            fitsGroupDATA.f_D0ToPiKPi0[iHFPt]->SetLineColor(mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiKPi0[iHFPt]->GetLineColor());
            fitsGroupDATA.f_D0ToPiPi.back()->SetParameter(ParameterSlot::kYield, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kYield));
            fitsGroupDATA.f_D0ToPiPi.back()->FixParameter(ParameterSlot::kKPiPi, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kKPiPi));
            fitsGroupDATA.f_D0ToPiPi[iHFPt]->SetLineColor(mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPi[iHFPt]->GetLineColor());
            fitsGroupDATA.f_D0ToPiPiPi0.back()->SetParameter(ParameterSlot::kYield, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kYield));
            fitsGroupDATA.f_D0ToPiPiPi0.back()->FixParameter(ParameterSlot::kKPiPiPi0, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kKPiPiPi0));
            fitsGroupDATA.f_D0ToPiPiPi0[iHFPt]->SetLineColor(mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToPiPiPi0[iHFPt]->GetLineColor());
            fitsGroupDATA.f_D0ToKK.back()->SetParameter(ParameterSlot::kYield, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kYield));
            fitsGroupDATA.f_D0ToKK.back()->FixParameter(ParameterSlot::kKKK, fitsGroupDATA.f_total_data.back()->GetParameter(ParameterSlot::kKKK));
            fitsGroupDATA.f_D0ToKK[iHFPt]->SetLineColor(mcTemplatesDataMC->histograms.h_invariant_mass_1d_D0ToKK[iHFPt]->GetLineColor());
        }
    }
    

    // Avoid memory leaks
    if (std::holds_alternative<TFile*>(mcTemplatesSource)) {
        delete mcTemplatesDataMC;
    }
    
    std::cout << "Fits performed." << std::endl;
    return fitsGroupDATA;
}

// Ensure no under/over-flow is taken as bin number
template <typename HistT>
int safeLowBin(HistT* histogram, double position, TString axis = "x") {
    if (axis == "x") {
        int bin = histogram->GetXaxis()->FindFixBin(position);
        return std::max(bin, 1);
    } else if (axis == "y") {
        int bin = histogram->GetYaxis()->FindFixBin(position);
        return std::max(bin, 1);
    } else {
        std::cout << "Warning: no axis found for safe low bin calculation." << std::endl;
        return -1;
    }
}
template <typename HistT>
int safeHighBin(HistT* histogram, double position, TString axis = "x") {
    if (axis == "x") {
        int bin = histogram->GetXaxis()->FindFixBin(position);
        return std::min(bin, histogram->GetXaxis()->GetNbins());
    } else if (axis == "y") {
        int bin = histogram->GetXaxis()->FindFixBin(position);
        return std::min(bin, histogram->GetXaxis()->GetNbins());
    } else {
        std::cout << "Warning: no axis found for safe high bin calculation." << std::endl;
        return -1;
    }
}
void copyTH1Range(TH1* hOriginal, TH1* hCopy, const int& xBinMin, const int& xBinMax) {
    //Loop over bins: only copy the bins within range
    for (size_t iBin = xBinMin; iBin <= xBinMax; iBin++) {
        hCopy->SetBinContent(iBin, hOriginal->GetBinContent(iBin));
        hCopy->SetBinError(iBin, hOriginal->GetBinError(iBin));
    }
}
// Set bins with negative content to zero counts
void fixNegativeBins(TH1D* h_delta_r) {
    // Loop over bins
    for (size_t iBin = 1; iBin <= h_delta_r->GetNbinsX(); iBin++) {
        double content = h_delta_r->GetBinContent(iBin);
        if (!std::isfinite(content) || content < 0) {
            h_delta_r->SetBinContent(iBin, 0.);
            h_delta_r->SetBinError(iBin, 0.);
        }
    }
}
void subtractSidebands(MCTemplateHistograms& histogramsGroup, const FitsGroup& fits, const double& jetptMin, const double& jetptMax, const BinningStruct& binning,
		       const double& signalSigmas, const double& sidebandSigmas, const double& startSideband) {
    //
    for (size_t iHFPt = 0; iHFPt < binning.ptHFBinEdges_detector.size() - 1; iHFPt++) {

        double massMin = binning.minMass[iHFPt];
        double massMax = binning.maxMass[iHFPt];
        double mean = fits.f_total_data[iHFPt]->GetParameter(ParameterSlot::kM0);
        double sigma = fits.f_total_data[iHFPt]->GetParameter(ParameterSlot::kSigma);

        // --- Signal calculations
        int firstBin = safeLowBin(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], mean - signalSigmas * sigma, "x");
        int lastBin = safeHighBin(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], mean + signalSigmas * sigma, "x");
        // signal region yield histogram (project on y/deltaR axis)
        TH1D* Y_S = (TH1D*) histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->ProjectionY(Form("%s_deltar_projection_Y_S", histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetName()), firstBin, lastBin);
        // signal region drawing on invariant mass histogram
        histogramsGroup.signalRegionHistDrawing.emplace_back((TH1D*) histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->Clone(Form("%s_signal_drawing", histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetName())));
        histogramsGroup.signalRegionHistDrawing.back()->Reset();
        // Copy invariant mass bins to the drawing histogram
        copyTH1Range(histogramsGroup.h_invariant_mass_1d_total_data[iHFPt], histogramsGroup.signalRegionHistDrawing.back(), firstBin, lastBin);
        // signal region areas
        double area_S = fits.f_signal[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
        double area_Rs = fits.f_reflections[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
        double area_Bs = fits.f_combinatorial_background[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
        std::vector<double> area_Cs = {fits.f_D0ToPiKPi0[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin)),
                                       fits.f_D0ToPiPi[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin)),
                                       fits.f_D0ToPiPiPi0[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin)),
                                       fits.f_D0ToKK[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin))};
        // --- Sideband calculations
        // Obtain sidebands region yield histogram (project on y/deltaR axis)
        TH1D* Y_SB = (TH1D*) histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->ProjectionY(Form("%s_deltar_projection_Y_SB", histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetName()));
        Y_SB->Reset(); // start with an empty histogram of same dimensions of DeltaR
        // band region drawing on invariant mass histogram
        histogramsGroup.sidebandRegionHistDrawing.emplace_back((TH1D*) histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->Clone(Form("%s_sideband_drawing", histogramsGroup.h_invariant_mass_1d_total_data[iHFPt]->GetName())));
        histogramsGroup.sidebandRegionHistDrawing.back()->Reset();
        // sideband region areas
        double area_R = 0;
        double area_B = 0;
        double area_Ssb = 0;
        std::vector<double> area_C = {0., 0., 0., 0.};
        // use left sideband
        if ((mean - startSideband * sigma) > massMin) {
            firstBin = safeLowBin(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], mean - (startSideband + sidebandSigmas) * sigma, "x");  // from left
            lastBin = safeLowBin(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], mean - startSideband * sigma, "x");                     // to right
            // Add DeltaR contribution
            Y_SB->Add(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->ProjectionY(Form("%s_deltar_projection_Y_SB_left", histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetName()), firstBin, lastBin));
            // Add R area
            area_R += fits.f_reflections[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add B area
            area_B += fits.f_combinatorial_background[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add Ssb area
            area_Ssb += fits.f_signal[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToPiKPi0
            area_C[0] += fits.f_D0ToPiKPi0[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToPiPi
            area_C[1] += fits.f_D0ToPiPi[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToPiPiPi0
            area_C[2] += fits.f_D0ToPiPiPi0[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToKK
            area_C[3] += fits.f_D0ToKK[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Copy invariant mass bins to the drawing histogram
            copyTH1Range(histogramsGroup.h_invariant_mass_1d_total_data[iHFPt], histogramsGroup.sidebandRegionHistDrawing.back(), firstBin, lastBin);
        }
        // use right sideband
        if ((mean + startSideband * sigma) < massMax) {
            firstBin = safeHighBin(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], mean + startSideband * sigma, "x");                    // from left
            lastBin = safeHighBin(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt], mean + (startSideband + sidebandSigmas) * sigma, "x");  // to right
            // Add DeltaR contribution
            Y_SB->Add(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->ProjectionY(Form("%s_deltar_projection_Y_SB_right", histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetName()), firstBin, lastBin));
            // Add R area
            area_R += fits.f_reflections[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add B area
            area_B += fits.f_combinatorial_background[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add Ssb area
            area_Ssb += fits.f_signal[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToPiKPi0
            area_C[0] += fits.f_D0ToPiKPi0[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToPiPi
            area_C[1] += fits.f_D0ToPiPi[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToPiPiPi0
            area_C[2] += fits.f_D0ToPiPiPi0[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Add D0ToKK
            area_C[3] += fits.f_D0ToKK[iHFPt]->Integral(histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinLowEdge(firstBin), histogramsGroup.h_invariant_mass_2d_total_data[iHFPt]->GetXaxis()->GetBinUpEdge(lastBin));
            // Copy invariant mass bins to the drawing histogram
            copyTH1Range(histogramsGroup.h_invariant_mass_1d_total_data[iHFPt], histogramsGroup.sidebandRegionHistDrawing.back(), firstBin, lastBin);
        }
        // no sideband available on any side
        if (((mean - startSideband * sigma) < massMin) && ((mean + startSideband * sigma) > massMax)) {
            std::cout << "Warning: no space for any sideband." << std::endl;
        }

        // Performing sideband subtraction method
        TH1D* J_S = (TH1D*) Y_S->Clone(Form("%s_raw_signal_J_S", Y_S->GetName()));
        Y_SB->Scale(area_Bs / area_B);
        J_S->Add(Y_SB, -1.);
        double sum_Cs = std::accumulate(area_Cs.begin(), area_Cs.end(), 0.);
        double sum_C = std::accumulate(area_C.begin(), area_C.end(), 0.);
        double factor = 1 + (area_Rs / area_S) - ((area_Bs / area_B) * (area_R / area_S)) - ((area_Bs / area_B) * (area_Ssb / area_S)) + (sum_Cs / area_S) - ((area_Bs / area_B) * (1 / area_S) * sum_C);
        // double factor = area_S / (area_S + area_Rs - ((area_Bs / area_B) * area_R)); // old method without correlated background
        J_S->Scale(1 / factor);
        // need to account that 2 sigma is not the full number of signal counts in the invariant mass range
        double twoSigmaFraction = area_S / fits.f_signal[iHFPt]->Integral(massMin, massMax);
        J_S->Scale(1. / twoSigmaFraction);

        // Store extracted signal distribution for corresponding pT,HF interval
        histogramsGroup.h_delta_r.emplace_back(J_S);
        
        // Set bins with negative content to zero counts
        fixNegativeBins(histogramsGroup.h_delta_r.back());
    }
    
}

void PlotHistograms(MCTemplatesData* mcTemplatesData, const BinningStruct& binning, const double& jetptMin, const double& jetptMax) {
    
    // Defining canvases dimensions before plotting
    int nHistos = mcTemplatesData->histograms.h_invariant_mass_1d_total_data.size();
    // Start with a square layout (or close to it)
    int nCols = static_cast<int>(std::ceil(std::sqrt(nHistos)));
    int nRows = static_cast<int>(std::ceil(nHistos / static_cast<double>(nCols)));

    // Create a TLatex object to display text on the canvas
    TLatex* latex = new TLatex();
    latex->SetNDC(); // Set the coordinates to be normalized device coordinates
    latex->SetTextSize(0.04);

    // Create canvas objects
    TCanvas* c2DDensity = new TCanvas(Form("c2DDensity_%.0f_to_%.0fGeV", jetptMin, jetptMax),"2D density histograms");
    c2DDensity->Divide(nCols,nRows);
    TCanvas* c1DProjection = new TCanvas(Form("c1DProjection_%.0f_to_%.0fGeV", jetptMin, jetptMax),"1D projection histograms");
    c1DProjection->Divide(nCols,nRows);
    TCanvas* c1DProjectionPureTH1 = new TCanvas(Form("c1DProjectionPureTH1_%.0f_to_%.0fGeV", jetptMin, jetptMax),"1D projection histograms w/o fits");
    c1DProjectionPureTH1->Divide(nCols,nRows);
    TCanvas* cExtractedSignal = new TCanvas(Form("cExtractedSignal_%.0f_to_%.0fGeV", jetptMin, jetptMax),"Raw signal extracted distributions");
    cExtractedSignal->Divide(nCols,nRows);
    for (size_t iHFPt = 0; iHFPt < nHistos; iHFPt++) {
        // 2D density histograms for each HF pT interval
        c2DDensity->cd(iHFPt + 1);
        mcTemplatesData->histograms.h_invariant_mass_2d_total_data[iHFPt]->Draw("colz");
        // Display jet pT cut applied
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));

        // 1D projection histograms for each HF pT interval
        c1DProjection->cd(iHFPt + 1);
        mcTemplatesData->histograms.h_invariant_mass_1d_total_data[iHFPt]->SetStats(0);
        mcTemplatesData->histograms.h_invariant_mass_1d_total_data[iHFPt]->SetMinimum(0);
        mcTemplatesData->histograms.h_invariant_mass_1d_total_data[iHFPt]->Draw();
        mcTemplatesData->histograms.sidebandRegionHistDrawing[iHFPt]->SetFillColorAlpha(kRed, 0.15); // 15% opacity
        mcTemplatesData->histograms.signalRegionHistDrawing[iHFPt]->SetFillColorAlpha(kBlue, 0.15);
        mcTemplatesData->histograms.sidebandRegionHistDrawing[iHFPt]->Draw("same hist");
        mcTemplatesData->histograms.signalRegionHistDrawing[iHFPt]->Draw("same hist");
        mcTemplatesData->fits.f_total_data[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_total_data[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_signal[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_signal[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_signal[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_combinatorial_background[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_combinatorial_background[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_combinatorial_background[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_reflections[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_reflections[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_reflections[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_D0ToPiKPi0[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_D0ToPiKPi0[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_D0ToPiKPi0[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_D0ToPiPi[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_D0ToPiPi[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_D0ToPiPi[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_D0ToPiPiPi0[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_D0ToPiPiPi0[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_D0ToPiPiPi0[iHFPt]->Draw("same");
        mcTemplatesData->fits.f_D0ToKK[iHFPt]->SetLineWidth(1);
        mcTemplatesData->fits.f_D0ToKK[iHFPt]->SetLineStyle(kDashed);
        mcTemplatesData->fits.f_D0ToKK[iHFPt]->Draw("same");
        latex->DrawLatex(0.15, 0.75, Form("#Chi^{2}/ndf = %.2f", mcTemplatesData->fits.f_total_data[iHFPt]->GetChisquare() / mcTemplatesData->fits.f_total_data[iHFPt]->GetNDF()));

        c1DProjectionPureTH1->cd(iHFPt + 1);
        mcTemplatesData->histograms.h_invariant_mass_1d_total_data[iHFPt]->SetStats(0);
        mcTemplatesData->histograms.h_invariant_mass_1d_total_data[iHFPt]->SetMinimum(0);
        mcTemplatesData->histograms.h_invariant_mass_1d_total_data[iHFPt]->Draw();
        mcTemplatesData->histograms.sidebandRegionHistDrawing[iHFPt]->SetFillColorAlpha(kRed, 0.15); // 15% opacity
        mcTemplatesData->histograms.signalRegionHistDrawing[iHFPt]->SetFillColorAlpha(kBlue, 0.15);
        mcTemplatesData->histograms.sidebandRegionHistDrawing[iHFPt]->Draw("same hist");
        mcTemplatesData->histograms.signalRegionHistDrawing[iHFPt]->Draw("same hist");
        latex->DrawLatex(0.15, 0.75, Form("#Chi^{2}/NDF = %.2f/%d", mcTemplatesData->fits.f_total_data[iHFPt]->GetChisquare(), mcTemplatesData->fits.f_total_data[iHFPt]->GetNDF()));

        cExtractedSignal->cd(iHFPt + 1);
        mcTemplatesData->histograms.h_delta_r[iHFPt]->SetStats(0);
        mcTemplatesData->histograms.h_delta_r[iHFPt]->SetMinimum(0);
        mcTemplatesData->histograms.h_delta_r[iHFPt]->Draw();
        latex->DrawLatex(0.15, 0.85, Form("%.0f < p_{T,jet} < %.0f GeV/c",jetptMin,jetptMax));
    }

    //
    // Storing images
    //
    TString sEmmaBins;
    if (binning.useEmmaYeatsBins) {
        sEmmaBins = "EmmaYeatsBins";
    } else {
        sEmmaBins = "";
    }
    TString imagePath = "../../Images/1-SignalTreatment/SideBand/" + sEmmaBins + "/" + binning.dataPeriod + "/";   
    std::cout << "Image path is: " << imagePath << std::endl;
    //
    // Storing in a single pdf file
    // //
    c2DDensity->Print(imagePath + Form("background_subtracted_module_deltaR_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf(",jetptMin,jetptMax));
    c1DProjection->Print(imagePath + Form("background_subtracted_module_deltaR_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    c1DProjectionPureTH1->Print(imagePath + Form("background_subtracted_module_deltaR_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    cExtractedSignal->Print(imagePath + Form("background_subtracted_module_deltaR_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));
    // cCorrBackFraction->Print(imagePath + Form("background_subtracted_module_deltaR_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf",jetptMin,jetptMax));
    // c1DProjection->Print(imagePath + Form("background_subtracted_module_deltaR_" + sEmmaBins + "_%.0f_to_%.0fGeV.pdf)",jetptMin,jetptMax));
    std::cout << "Histograms plotted." << std::endl;
}

void SaveData(const MCTemplateHistograms& histogramsGroup, const BinningStruct& binning, const double& jetptMin, const double& jetptMax) {
    // Open output file
    TFile* fOutput = new TFile(Form("Outputs/backSub_%d_to_%d_jetpt_" + binning.dataPeriod + ".root",static_cast<int>(jetptMin),static_cast<int>(jetptMax)),"recreate");
    if (!fOutput || fOutput->IsZombie()) {
        std::cerr << "Error: Unable to open the output ROOT file." << std::endl;
    }

    // Store the TH1 background subtracted real signal distributions of DeltaR
    TDirectory* dirHistograms = fOutput->mkdir("SidebandSubtracted");

    for (size_t iHFPt = 0; iHFPt < histogramsGroup.h_delta_r.size(); iHFPt++) {
        dirHistograms->cd();
        histogramsGroup.h_delta_r[iHFPt]->Write();
    }
    
    // Store binning information in the output file for later use
    storeBinningInFile(fOutput, binning);

    // Close the file after storing the relevant data
    fOutput->Close();
}
