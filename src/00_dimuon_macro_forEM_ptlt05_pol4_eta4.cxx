#include <TFile.h>
#include <TH1.h>
#include <iostream>
#include "myAnalysis.h"

void PeakFit_CrystalBall_pol4_ptlt05(TFile *inputSig);
void YieldCalcuration_CrystalBall_pol4_ptlt05(TFile *inputFitResult);

void dimuon_macro_forEM_ptlt05_pol4_eta4()
{
    TH1::SetDefaultSumw2();

    SetLikeSignKinematicLabel("p_{T,#mu} > 0.3 GeV/#it{c}, -4.0 < #eta_{#mu} < -2.5");
    SetLikeSignRapidityLabel("-4.0 < y_{#mu#mu} < -2.5");
    SetPtLt05YieldKinematicLabel("p_{T,#mu} > 0.3 GeV/c, -4.0 < #eta_{#mu} < -2.5");
    SetPtLt05YieldRapidityLabel("-4.0 < y_{#mu#mu} < -2.5");
    SetMaking1DPtEdges({0.0, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0,
                        3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5,
                        8.0, 8.5, 9.0, 9.5, 10.0});

    auto *inputResults = new TFile("AnalysisResults.root");
    if (!inputResults || inputResults->IsZombie()) {
        std::cerr << "Error: Could not open AnalysisResults.root" << std::endl;
        return;
    }

    Making1DfromHnSparse(inputResults);

    auto *made1D = new TFile("Made1Dhist.root");
    if (!made1D || made1D->IsZombie()) {
        std::cerr << "Error: Could not open Made1Dhist.root" << std::endl;
        return;
    }
    LikeSignMethod(made1D);
    made1D->Close();

    auto *likeSign = new TFile("LikeSignMethod.root");
    if (!likeSign || likeSign->IsZombie()) {
        std::cerr << "Error: Could not open LikeSignMethod.root" << std::endl;
        return;
    }
    PeakFit_CrystalBall_pol4_ptlt05(likeSign);
    likeSign->Close();

    auto *peakFit = new TFile("PeakFit_CrystalBall_pol4_lowpt_exp_highpt_Results.root");
    if (!peakFit || peakFit->IsZombie()) {
        std::cerr << "Error: Could not open PeakFit_CrystalBall_pol4_lowpt_exp_highpt_Results.root" << std::endl;
        return;
    }
    YieldCalcuration_CrystalBall_pol4_ptlt05(peakFit);
    peakFit->Close();
}

int main()
{
    dimuon_macro_forEM_ptlt05_pol4_eta4();
    return 0;
}
