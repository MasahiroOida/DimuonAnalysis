#ifndef MYANALYSIS
#define MYANALYSIS

#include <TString.h>

#include <array>
#include <vector>

inline constexpr int kNominalPeakWindowSigmas = 3;
inline constexpr std::array<int, 2> kAdditionalPeakWindowSigmas = {1, 2};
inline constexpr std::array<const char*, 4> kWeightedFitPilotPtBins = {
    "Pt_0.30to0.50", "Pt_0.75to1.00", "Pt_5.00to5.50", "Pt_8.50to9.00"};

void SetMaking1DPtEdges(const std::vector<double> &ptEdges);
void SetMaking1DDoubleDifferentialPtEdges(const std::vector<double> &ptEdges);
const std::vector<double> &GetMaking1DPtEdges();
const std::vector<double> &GetMaking1DDoubleDifferentialPtEdges();
const std::vector<double> &GetMaking1DRapidityEdges();
void SetMaking1DAllPtRange(double ptMin, double ptMax);
void SetMaking1DRapidityRange(double rapidityMin, double rapidityMax);
void SetMaking1DRapidityProjectionsEnabled(bool enabled);
void SetMaking1DRapidityEdges(const std::vector<double> &rapidityEdges);
void SetAcceptanceEfficiencyRapidityEdges(const std::vector<double> &rapidityEdges);
void SetMaking1DMassRebinFactor(int factor);
void SetMaking1DOutputFileNames(const char *output2D, const char *output1D);
void Making1DfromHnSparse(TFile *inputAnalysisResult_EM);
void Making1DfromHnSparse(TFile *inputAnalysisResult_EM, const char *directoryFilter,
                          int firstRapidityBin = 0, int endRapidityBin = -1);
void Making1DfromHnSparse_mc(TFile *inputAnalysisResult_EM_mc);
void Making1DfromHnSparse_mc(TFile *inputAnalysisResult_EM_mc, int massRebinFactor);
void SetLikeSignCollisionLabel(const char *label);
void SetLikeSignKinematicLabel(const char *label);
void SetLikeSignRapidityLabel(const char *label);
void SetLikeSignImageOutputEnabled(bool enabled);
void SetLikeSignCanvasOutputEnabled(bool enabled);
void SetLikeSignOutputFileName(const char *outputFileName);
void SetPeakFitCrystalBallImageOutputEnabled(bool enabled);
void SetPeakFitCrystalBallPol2PtMax(double ptMax);
void SetPeakFitCrystalBallSigmaSeeds(double omegaSigmaSeed, double phiSigmaSeed);
void SetPeakFitCrystalBallPol4OutputFileName(const char *outputFileName);
void SetYieldCrystalBallPol4OutputFileName(const char *outputFileName);
void SetYieldCrystalBallPol4InclusivePtRange(double ptMin, double ptMax);
void SetPtLt05YieldCollisionLabel(const char *label);
void SetPtLt05YieldKinematicLabel(const char *label);
void SetPtLt05YieldRapidityLabel(const char *label);
void Check_mc_mass();
void CalAcceptance_Efficiency();
void CalAcceptance_Efficiency(bool comparePeakWindows);
void CalAcceptance_Efficiency(bool comparePeakWindows, const std::vector<double>& ptEdges);
void CalAcceptance_Efficiency_noMFT();
void LikeSignMethod(TFile *input_SeparetePt);
void PeakFit_Gauss(TFile *input_Sig);
void PeakFit_CrystalBall(TFile *input_Sig);
void PeakFit_CrystalBall(TFile *input_Sig, bool retryFailedFits);
void PeakFit_CrystalBallWeightedPilot(TFile* input);
void PeakFit_CrystalBall_pol4(TFile *input_Sig);
void PeakFit_CrystalBall_pol4_noMFT(TFile *input_Sig);
void YieldCalcuration_Gauss(TFile *input_FitResult);
void YieldCalcuration_CrystalBall(TFile *input_FitResult);
bool YieldCalcuration_CrystalBall(TFile *input_FitResult, bool comparePeakWindows);
void SetFixedWindowBackgroundError(bool enabled);
void YieldCalcuration_CrystalBall_pol4(TFile *input_FitResult);
void YieldCalcuration_CrystalBall_pol4_noMFT(TFile *input_FitResult);
void Significance_CrystalBall(TFile *input_FitResult);
void Significance_CrystalBall_pol4(TFile *input_FitResult);
void Significance_GlobalChi2_pol4(TFile *input_FitResult);
void Significance_CrystalBall_pol4_minpt(TFile *input_FitResult);
void Significance_MFTnCluster(TFile *input_FitResult);
void Significance_MCHnCluster(TFile *input_FitResult);
void _06_dR_MFTnCluster_Scan_2D();
void _06_dR_MCHnCluster_Scan_2D();
void _06_dR_Chi2_Scan_2D_pol4();
void _06_dR_minpt_Scan_2D_pol4();
inline TString GetEfficiencyDirectoryName(const TString& topDirName) {
    if (topDirName == "dimuon") {
        return "dimuon-mc";
    }
    if (topDirName.BeginsWith("dimuon_")) {
        TString topDirNameEff = topDirName;
        topDirNameEff.ReplaceAll("dimuon_", "dimuon-mc_");
        return topDirNameEff;
    }
    return topDirName + "-mc";
}

void SetCorrectionOutputTag(const char *outputTag);
void SetCorrectionImageOutputEnabled(bool enabled);
void correction(TFile *input_Lumi,TFile *input_Yield, TFile *input_efficiency, TString fitType = "CB");

#endif // MYANALYSIS
