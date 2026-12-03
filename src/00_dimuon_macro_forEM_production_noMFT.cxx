#include <TFile.h>
#include <TH1.h>
#include <iostream>
#include "myAnalysis.h"

void dimuon_macro_forEM_production_noMFT()
{
    TH1::SetDefaultSumw2();

    // Both the sliced bins and the inclusive-yield range start at 0.3 GeV/c.
    SetMaking1DPtEdges({0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0,
                        3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5,
                        8.0, 8.5, 9.0, 9.5, 10.0});
    SetMaking1DAllPtRange(0.3, 10.0);
    SetMaking1DRapidityRange(-4.0, -2.5);
    SetLikeSignRapidityLabel("-4.0 < y_{#mu#mu} < -2.5");
    SetMaking1DOutputFileNames("Made2Dhist_noMFT.root", "Made1Dhist_noMFT.root");
    SetLikeSignOutputFileName("LikeSignMethod_noMFT.root");
    SetLikeSignImageOutputEnabled(false);
    SetCorrectionImageOutputEnabled(false);

    auto *inputResults = TFile::Open("AnalysisResults.root");
    if (!inputResults || inputResults->IsZombie()) {
        std::cerr << "Error: Could not open AnalysisResults.root" << std::endl;
        return;
    }
    Making1DfromHnSparse(inputResults);
    inputResults->Close();

    auto *made1D = TFile::Open("Made1Dhist_noMFT.root");
    if (!made1D || made1D->IsZombie()) {
        std::cerr << "Error: Could not open Made1Dhist_noMFT.root" << std::endl;
        return;
    }
    LikeSignMethod(made1D);
    made1D->Close();

    auto *likeSign = TFile::Open("LikeSignMethod_noMFT.root");
    if (!likeSign || likeSign->IsZombie()) {
        std::cerr << "Error: Could not open LikeSignMethod_noMFT.root" << std::endl;
        return;
    }
    PeakFit_CrystalBall_pol4_noMFT(likeSign);
    likeSign->Close();

    auto *peakFit = TFile::Open("PeakFit_CrystalBall_pol4_noMFT_Results.root");
    if (!peakFit || peakFit->IsZombie()) {
        std::cerr << "Error: Could not open PeakFit_CrystalBall_pol4_noMFT_Results.root" << std::endl;
        return;
    }
    YieldCalcuration_CrystalBall_pol4_noMFT(peakFit);
    peakFit->Close();

    auto *yield = TFile::Open("Yield_Results_CrystalBall_pol4_noMFT.root");
    if (!yield || yield->IsZombie()) {
        std::cerr << "Error: Could not open Yield_Results_CrystalBall_pol4_noMFT.root" << std::endl;
        return;
    }
    auto *efficiency = TFile::Open("AcceptanceEfficiency_Both.root");
    if (!efficiency || efficiency->IsZombie()) {
        std::cerr << "Warning: AcceptanceEfficiency_Both.root not found; "
                  << "raw noMFT yields were produced, but correction was skipped" << std::endl;
        return;
    }
    auto *inputResultsForCorrection = TFile::Open("AnalysisResults.root");
    if (!inputResultsForCorrection || inputResultsForCorrection->IsZombie()) {
        std::cerr << "Error: Could not reopen AnalysisResults.root for correction" << std::endl;
        return;
    }
    SetCorrectionOutputTag("CB_noMFT");
    correction(inputResultsForCorrection, yield, efficiency, "CB");
    inputResultsForCorrection->Close();
    yield->Close();
    efficiency->Close();
}

int main()
{
    dimuon_macro_forEM_production_noMFT();
    return 0;
}
