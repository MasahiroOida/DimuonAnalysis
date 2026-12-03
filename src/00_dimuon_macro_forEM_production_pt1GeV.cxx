#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <THnSparse.h>
#include <TKey.h>

#include <cmath>
#include <iostream>

#include "myAnalysis.h"

namespace {
constexpr const char *kInputResultsFileName = "AnalysisResults.root";
constexpr const char *kInputEfficiencyFileName = "AcceptanceEfficiency_Both.root";
constexpr const char *kMade2DFileName = "Made2Dhist_pt1GeV.root";
constexpr const char *kMade1DFileName = "Made1Dhist_pt1GeV.root";
constexpr const char *kLikeSignFileName = "LikeSignMethod_pt1GeV.root";
constexpr const char *kPeakFitFileName = "PeakFit_CrystalBall_pol4_pt1GeV_Results.root";
constexpr const char *kYieldFileName = "Yield_Results_CrystalBall_pol4_pt1GeV.root";
constexpr const char *kCorrectionOutputTag = "CB_pt1GeV";
constexpr double kTargetMassBinWidthGeV = 0.025;

bool ConfigureMassRebinning(TFile *inputResults)
{
    constexpr double kTolerance = 1.e-6;
    int commonRebinFactor = 0;
    bool foundMassAxis = false;

    TIter next(inputResults->GetListOfKeys());
    while (auto *key = static_cast<TKey *>(next())) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;

        const TString selectionName = key->GetName();
        auto *selectionDir = dynamic_cast<TDirectory *>(inputResults->Get(selectionName));
        if (!selectionDir || !selectionDir->Get("Pair")) continue;

        auto *sparse = dynamic_cast<THnSparse *>(
            inputResults->Get(Form("%s/Pair/same/uls/hs", selectionName.Data())));
        if (!sparse || sparse->GetNdimensions() < 1) {
            std::cerr << "Error: Could not inspect the mass axis for "
                      << selectionName << std::endl;
            return false;
        }

        auto *massAxis = sparse->GetAxis(0);
        const int nMassBins = massAxis->GetNbins();
        const double inputBinWidth = massAxis->GetBinWidth(1);
        if (nMassBins <= 0 || inputBinWidth <= 0.0) {
            std::cerr << "Error: Invalid mass axis for " << selectionName << std::endl;
            return false;
        }
        for (int iBin = 2; iBin <= nMassBins; ++iBin) {
            if (std::abs(massAxis->GetBinWidth(iBin) - inputBinWidth) >
                kTolerance * inputBinWidth) {
                std::cerr << "Error: A uniform 25 MeV/c^2 mass bin cannot be made from "
                          << "the variable-width input axis in " << selectionName << std::endl;
                return false;
            }
        }

        const double factorValue = kTargetMassBinWidthGeV / inputBinWidth;
        const int rebinFactor = static_cast<int>(std::lround(factorValue));
        if (rebinFactor < 1 || std::abs(factorValue - rebinFactor) > kTolerance ||
            nMassBins % rebinFactor != 0) {
            std::cerr << "Error: Input mass-bin width " << inputBinWidth
                      << " GeV/c^2 in " << selectionName
                      << " cannot be rebinned exactly to 0.025 GeV/c^2" << std::endl;
            return false;
        }
        if (commonRebinFactor != 0 && commonRebinFactor != rebinFactor) {
            std::cerr << "Error: Mass-bin widths differ between selections" << std::endl;
            return false;
        }

        commonRebinFactor = rebinFactor;
        foundMassAxis = true;
    }

    if (!foundMassAxis) {
        std::cerr << "Error: No production mass axis was found in "
                  << kInputResultsFileName << std::endl;
        return false;
    }

    SetMaking1DMassRebinFactor(commonRebinFactor);
    std::cout << "Mass-bin width: 0.025 GeV/c^2 (rebin factor "
              << commonRebinFactor << ")" << std::endl;
    return true;
}
} // namespace

void dimuon_macro_forEM_production_pt1GeV()
{
    TH1::SetDefaultSumw2();

    // Differential bins use lower-inclusive and upper-exclusive boundaries.
    SetMaking1DPtEdges({0.3, 1.0, 2.0, 3.0, 4.0, 5.0,
                        6.0, 7.0, 8.0, 9.0, 10.0});
    SetMaking1DAllPtRange(0.3, 10.0);
    SetYieldCrystalBallPol4InclusivePtRange(0.3, 10.0);

    // Keep this variant's outputs separate from the standard production chain.
    SetMaking1DOutputFileNames(kMade2DFileName, kMade1DFileName);
    SetLikeSignOutputFileName(kLikeSignFileName);
    SetLikeSignImageOutputEnabled(false);
    SetPeakFitCrystalBallPol4OutputFileName(kPeakFitFileName);
    SetYieldCrystalBallPol4OutputFileName(kYieldFileName);
    SetCorrectionOutputTag(kCorrectionOutputTag);
    SetCorrectionImageOutputEnabled(false);

    auto *inputResults = TFile::Open(kInputResultsFileName);
    if (!inputResults || inputResults->IsZombie()) {
        std::cerr << "Error: Could not open " << kInputResultsFileName << std::endl;
        return;
    }
    if (!ConfigureMassRebinning(inputResults)) {
        inputResults->Close();
        return;
    }
    Making1DfromHnSparse(inputResults);

    auto *made1D = TFile::Open(kMade1DFileName);
    if (!made1D || made1D->IsZombie()) {
        std::cerr << "Error: Could not open " << kMade1DFileName << std::endl;
        inputResults->Close();
        return;
    }
    LikeSignMethod(made1D);
    made1D->Close();

    auto *likeSign = TFile::Open(kLikeSignFileName);
    if (!likeSign || likeSign->IsZombie()) {
        std::cerr << "Error: Could not open " << kLikeSignFileName << std::endl;
        inputResults->Close();
        return;
    }
    PeakFit_CrystalBall_pol4(likeSign);
    likeSign->Close();

    auto *peakFit = TFile::Open(kPeakFitFileName);
    if (!peakFit || peakFit->IsZombie()) {
        std::cerr << "Error: Could not open " << kPeakFitFileName << std::endl;
        inputResults->Close();
        return;
    }
    YieldCalcuration_CrystalBall_pol4(peakFit);
    peakFit->Close();

    auto *yield = TFile::Open(kYieldFileName);
    if (!yield || yield->IsZombie()) {
        std::cerr << "Error: Could not open " << kYieldFileName << std::endl;
        inputResults->Close();
        return;
    }
    auto *efficiency = TFile::Open(kInputEfficiencyFileName);
    if (!efficiency || efficiency->IsZombie()) {
        std::cerr << "Warning: Could not open " << kInputEfficiencyFileName
                  << "; raw yields were produced, but correction was skipped" << std::endl;
        yield->Close();
        inputResults->Close();
        return;
    }

    correction(inputResults, yield, efficiency, "CB");
    efficiency->Close();
    yield->Close();
    inputResults->Close();
}

int main()
{
    dimuon_macro_forEM_production_pt1GeV();
    return 0;
}
