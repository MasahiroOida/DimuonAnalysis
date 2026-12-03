#include <TFile.h>
#include <TH1.h>
#include <iostream>
#include <vector>
#include "myAnalysis.h"

void PeakFit_CrystalBall_pol4_ptlt05(TFile *inputSig);
void YieldCalcuration_CrystalBall_pol4_ptlt05(TFile *inputFitResult);
void SetLikeSignCollisionLabel(const char *label);
void SetPtLt05YieldCollisionLabel(const char *label);

void dimuon_macro_forEM_ptlt05_pol4_OO()
{
    TH1::SetDefaultSumw2();

    constexpr const char *collisionLabel = "O-O, #sqrt{s_{NN}} = 5.36 TeV";
    SetLikeSignCollisionLabel(collisionLabel);
    SetPtLt05YieldCollisionLabel(collisionLabel);
    SetMaking1DAllPtRange(1.0, 10.0);
    SetMaking1DPtEdges({0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0});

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
    dimuon_macro_forEM_ptlt05_pol4_OO();
    return 0;
}
