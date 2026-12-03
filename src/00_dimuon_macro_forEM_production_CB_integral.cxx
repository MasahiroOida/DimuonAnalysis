#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TKey.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TString.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <vector>

#include "CrystalBallIntegralYield.h"
#include "myAnalysis.h"

void CalculateRatio1D(TH1D* numerator, TH1D* denominator, const char* name, const char* title);

namespace
{
constexpr char kDataInputFile[] = "AnalysisResults_real.root";
constexpr char kMcInputFile[] = "AnalysisResults_mc.root";
constexpr char kDataProjectionFile[] = "Made1Dhist.root";
constexpr char kMcProjectionFile[] = "Made1Dhist_mc.root";
constexpr char kRawYieldFile[] = "Yield_Results_CrystalBall_Integral.root";
constexpr char kEfficiencyFile[] = "AcceptanceEfficiency_CrystalBall_Integral.root";
constexpr char kEventCountPath[] = "Event/after/hZvtx";
#if defined(DIMUON_CB_FIX_N_ALPHA_FROM_MC)
constexpr int kMassRebinFactor = 2;
constexpr bool kFixTailNFromMc = true;
constexpr bool kFixTailAlphaFromMc = true;
constexpr char kProductionOutputDirectory[] = "corrected_yield_cb_integral_mc_fixed_n_alpha_rebin2";
#elif defined(DIMUON_CB_FIX_N_FROM_MC)
constexpr int kMassRebinFactor = 1;
constexpr bool kFixTailNFromMc = true;
constexpr bool kFixTailAlphaFromMc = false;
constexpr char kProductionOutputDirectory[] = "corrected_yield_cb_integral_mc_fixed_n";
#else
constexpr int kMassRebinFactor = 1;
constexpr bool kFixTailNFromMc = false;
constexpr bool kFixTailAlphaFromMc = false;
constexpr auto& kProductionOutputDirectory = kIntegralCorrectedYieldDirectory;
#endif
const std::vector<double> kPtEdges = {0.0, 0.3, 0.5, 0.7, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0};

bool FillMcEfficiencyCounts(TDirectory& mc, const char* particle, const TString& ptBin,
                           int bin, TH1D& generated, TH1D& reconstructed)
{
    const auto* gen = mc.Get<TH1>(Form("Generated_All/%s/%s/SEPM", particle, ptBin.Data()));
    const auto* reco = mc.Get<TH1>(Form("Reconstructed/%s/%s/SEPM", particle, ptBin.Data()));
    if (!gen || !reco) {
        std::cerr << "Missing " << particle << " MC mass distribution in " << mc.GetPath()
                  << "/" << ptBin << '\n';
        return false;
    }

    // Match the reconstructed mass interval to the data yield. Use complete MC bins.
    constexpr double edgeTolerance = 1.e-6; // GeV/c^2
    const auto& massAxis = *reco->GetXaxis();
    const int first = massAxis.FindFixBin(kIntegralYieldMassMin + edgeTolerance);
    const int last = massAxis.FindFixBin(kIntegralYieldMassMax - edgeTolerance);
    if (first < 1 || last > massAxis.GetNbins() || first > last ||
        std::abs(massAxis.GetBinLowEdge(first) - kIntegralYieldMassMin) > edgeTolerance ||
        std::abs(massAxis.GetBinUpEdge(last) - kIntegralYieldMassMax) > edgeTolerance) {
        std::cerr << "The integral mass limits do not match the reconstructed " << particle
                  << " MC bin edges in " << mc.GetPath() << "/" << ptBin << '\n';
        return false;
    }

    double genError = 0.0, recoError = 0.0;
    const double genCount = gen->IntegralAndError(1, gen->GetNbinsX(), genError);
    const double recoCount = reco->IntegralAndError(first, last, recoError);
    if (!(std::isfinite(genCount) && genCount > 0.0 &&
          std::isfinite(recoCount) && recoCount > 0.0 &&
          std::isfinite(genError) && std::isfinite(recoError))) {
        std::cerr << "Invalid " << particle << " efficiency counts in " << mc.GetPath()
                  << "/" << ptBin << '\n';
        return false;
    }
    generated.SetBinContent(bin, genCount);
    generated.SetBinError(bin, genError);
    reconstructed.SetBinContent(bin, recoCount);
    reconstructed.SetBinError(bin, recoError);
    return true;
}

bool WriteIntegralYieldCorrectionInputs(TFile& dataFits, TFile& mcProjection,
                                        TFile& rawYields, TFile& efficiency)
{
    bool wroteInputs = false;
    TIter next(dataFits.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;
        const TString dataName = key->GetName();
        auto* data = dataFits.GetDirectory(dataName);
        TString mcName = GetEfficiencyDirectoryName(dataName);
        auto* mc = mcProjection.GetDirectory(mcName);
        if (!mc && mcName.Contains("nodRcut")) {
            mcName.ReplaceAll("nodRcut", "nodRut");
            mc = mcProjection.GetDirectory(mcName);
        }
        if (!data || !mc) {
            std::cerr << "No matching MC selection for " << dataName << '\n';
            continue;
        }

        const int nBins = static_cast<int>(kPtEdges.size()) - 1;
        TH1D omegaGenerated("hGenPt_Omega", "Generated #omega", nBins, kPtEdges.data());
        TH1D omegaReco("hRecPt_Omega", "Reconstructed #omega in the integral range", nBins, kPtEdges.data());
        TH1D phiGenerated("hGenPt_Phi", "Generated #phi", nBins, kPtEdges.data());
        TH1D phiReco("hRecPt_Phi", "Reconstructed #phi in the integral range", nBins, kPtEdges.data());
        for (auto* hist : {&omegaGenerated, &omegaReco, &phiGenerated, &phiReco}) {
            hist->SetDirectory(nullptr);
        }
        TGraphErrors omega, phi;
        for (int bin = 1; bin <= nBins; ++bin) {
            const double low = kPtEdges[bin - 1];
            const double high = kPtEdges[bin];
            const TString ptBin = Form("Pt_%.2fto%.2f", low, high);
            auto* fit = data->GetDirectory(ptBin);
            const auto* omegaYield = fit ? fit->Get<TParameter<double>>("omega_yield") : nullptr;
            const auto* omegaError = fit ? fit->Get<TParameter<double>>("omega_yield_err") : nullptr;
            const auto* phiYield = fit ? fit->Get<TParameter<double>>("phi_yield") : nullptr;
            const auto* phiError = fit ? fit->Get<TParameter<double>>("phi_yield_err") : nullptr;
            if (!omegaYield || !omegaError || !phiYield || !phiError) {
                std::cerr << "No valid integral yield in " << dataName << "/" << ptBin << '\n';
                continue;
            }
            if (!FillMcEfficiencyCounts(*mc, "Omega", ptBin, bin, omegaGenerated, omegaReco) ||
                !FillMcEfficiencyCounts(*mc, "Phi", ptBin, bin, phiGenerated, phiReco)) continue;

            const double pt = (low + high) / 2.0;
            const double halfWidth = (high - low) / 2.0;
            const int point = omega.GetN();
            omega.SetPoint(point, pt, omegaYield->GetVal());
            omega.SetPointError(point, halfWidth, omegaError->GetVal());
            phi.SetPoint(point, pt, phiYield->GetVal());
            phi.SetPointError(point, halfWidth, phiError->GetVal());
        }
        if (omega.GetN() == 0) continue;

        auto* yieldDir = rawYields.mkdir(dataName);
        // The known nodRut MC alias is written under the canonical data-to-MC mapping.
        const TString efficiencyName = GetEfficiencyDirectoryName(dataName);
        auto* omegaDir = efficiency.mkdir(efficiencyName + "/CB/Omega", "", true);
        auto* phiDir = efficiency.mkdir(efficiencyName + "/CB/Phi", "", true);
        if (!yieldDir || !omegaDir || !phiDir) {
            std::cerr << "Cannot create correction output directories for " << dataName << '\n';
            return false;
        }
        yieldDir->cd();
        omega.Write("omega_yield_ptspectrum");
        phi.Write("phi_yield_ptspectrum");
        omegaDir->cd();
        omegaGenerated.Write();
        omegaReco.Write();
        CalculateRatio1D(&omegaReco, &omegaGenerated, "AccEff_Omega_Pt", "#omega acceptance #times efficiency");
        phiDir->cd();
        phiGenerated.Write();
        phiReco.Write();
        CalculateRatio1D(&phiReco, &phiGenerated, "AccEff_Phi_Pt", "#phi acceptance #times efficiency");
        wroteInputs = true;
    }
    return wroteInputs;
}

bool WritePerEventCorrectedYields(TFile& data, TFile& rawYields, TFile& efficiencies)
{
    TFile output(kIntegralCorrectedYieldFile, "NEW");
    if (output.IsZombie()) return false;
    output.cd();
    TNamed("eventCountSource", "Each data selection's Event/after/hZvtx GetEntries()").Write();
    TNamed("yieldDefinition", "Nraw/(Nevents*A*eff); density also divides by pT bin width").Write();
    TNamed("yieldError", "Independent data-fit and MC-efficiency statistical errors; Nevents fixed").Write();
    TParameter<int>("massRebinFactor", kMassRebinFactor).Write();
    TParameter<double>("reconstructedMassMin", kIntegralYieldMassMin).Write();
    TParameter<double>("reconstructedMassMax", kIntegralYieldMassMax).Write();

    bool wroteYields = false;
    TIter next(rawYields.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;
        const TString selection = key->GetName();
        const TString eventPath = selection + "/" + kEventCountPath;
        const auto* eventCounts = data.Get<TH1>(eventPath);
        const double nEvents = eventCounts ? eventCounts->GetEntries() : 0.0;
        if (!std::isfinite(nEvents) || nEvents <= 0.0) {
            std::cerr << "No valid selected-event count at " << eventPath << '\n';
            continue;
        }

        auto* selectionOutput = output.mkdir(selection);
        if (!selectionOutput) return false;
        selectionOutput->cd();
        TParameter<double>("nEvents", nEvents).Write();
        const TString mcSelection = GetEfficiencyDirectoryName(selection);
        for (const char* particle : {"Omega", "Phi"}) {
            TString lowerParticle(particle);
            lowerParticle.ToLower();
            const auto* raw = rawYields.Get<TGraphErrors>(selection + "/" + lowerParticle + "_yield_ptspectrum");
            const TString efficiencyPath = mcSelection + Form("/CB/%s/AccEff_%s_Pt", particle, particle);
            const auto* efficiency = efficiencies.Get<TH1>(efficiencyPath);
            if (!raw || !efficiency) {
                std::cerr << "Missing raw yield or MC efficiency for " << selection << "/" << particle << '\n';
                continue;
            }

            TGraphErrors perBin, density;
            perBin.SetTitle("Corrected yield per event;#it{p}_{T} (GeV/#it{c});N/N_{ev}");
            density.SetTitle("Corrected yield density per event;#it{p}_{T} (GeV/#it{c});(1/N_{ev}) dN/d#it{p}_{T} ((GeV/#it{c})^{-1})");
            for (int i = 0; i < raw->GetN(); ++i) {
                double pt = 0.0, yield = 0.0;
                raw->GetPoint(i, pt, yield);
                const auto& axis = *efficiency->GetXaxis();
                const int bin = axis.FindFixBin(pt);
                const double halfWidth = raw->GetErrorX(i);
                constexpr double edgeTolerance = 1.e-6; // GeV/c
                if (bin < 1 || bin > axis.GetNbins() ||
                    std::abs(axis.GetBinLowEdge(bin) - (pt - halfWidth)) > edgeTolerance ||
                    std::abs(axis.GetBinUpEdge(bin) - (pt + halfWidth)) > edgeTolerance) {
                    std::cerr << "Incompatible data and MC pT bins for " << selection << "/"
                              << particle << " at " << pt << '\n';
                    continue;
                }
                const double accEff = efficiency->GetBinContent(bin);
                const double accEffError = efficiency->GetBinError(bin);
                if (!std::isfinite(accEff) || accEff <= 0.0 || !std::isfinite(accEffError)) {
                    std::cerr << "Invalid acceptance-efficiency for " << selection << "/"
                              << particle << " at " << pt << '\n';
                    continue;
                }
                const double norm = nEvents * accEff;
                const double corrected = yield / norm;
                const double error = std::hypot(raw->GetErrorY(i) / norm, corrected * accEffError / accEff);
                const double width = axis.GetBinWidth(bin);
                const int point = perBin.GetN();
                perBin.SetPoint(point, pt, corrected);
                perBin.SetPointError(point, halfWidth, error);
                density.SetPoint(point, pt, corrected / width);
                density.SetPointError(point, halfWidth, error / width);
            }
            if (perBin.GetN() == 0) continue;
            auto* particleOutput = selectionOutput->mkdir(particle);
            if (!particleOutput) return false;
            particleOutput->cd();
            perBin.Write("corrected_yield_per_bin");
            density.Write("corrected_yield_density");
            wroteYields = true;
        }
    }
    output.Close();
    if (!wroteYields || output.TestBit(TFile::kWriteError)) {
        std::cerr << "Could not write per-event corrected yields to " << kIntegralCorrectedYieldFile << '\n';
        return false;
    }
    std::cout << "Per-event corrected yields saved to " << kProductionOutputDirectory << "/"
              << kIntegralCorrectedYieldFile << '\n';
    return true;
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TFile data(kDataInputFile, "READ");
    TFile mc(kMcInputFile, "READ");
    if (data.IsZombie() || mc.IsZombie()) {
        std::cerr << "Inputs required in the launch directory: " << kDataInputFile << ", "
                  << kMcInputFile << '\n';
        return 1;
    }
    if (gSystem->mkdir(kProductionOutputDirectory, false) != 0 ||
        !gSystem->ChangeDirectory(kProductionOutputDirectory)) {
        std::cerr << "Cannot create and enter a new output directory: " << kProductionOutputDirectory << '\n';
        return 1;
    }

    TH1::SetDefaultSumw2();
    SetMaking1DPtEdges(kPtEdges);
    SetMaking1DAllPtRange(kPtEdges.front(), kPtEdges.back());
    SetMaking1DMassRebinFactor(kMassRebinFactor);
    SetMaking1DRapidityProjectionsEnabled(false);
    SetLikeSignCanvasOutputEnabled(false);

    Making1DfromHnSparse(&data);
    TFile dataProjection(kDataProjectionFile, "READ");
    if (dataProjection.IsZombie()) return 1;
    LikeSignMethod(&dataProjection);
    TFile likeSign(kIntegralYieldLikeSignFile, "READ");
    if (likeSign.IsZombie()) return 1;
    if (!kFixTailNFromMc && !PeakFit_CrystalBall_IntegralYield(likeSign)) return 1;

    Making1DfromHnSparse_mc(&mc, kMassRebinFactor);
    TFile mcProjection(kMcProjectionFile, "READ");
    if (mcProjection.IsZombie()) return 1;
    if (kFixTailNFromMc && !PeakFit_CrystalBall_IntegralYield(likeSign, &mcProjection, kFixTailAlphaFromMc)) return 1;
    TFile dataFits(kIntegralYieldFitFile, "READ");
    if (dataFits.IsZombie()) return 1;
    {
        TFile rawYields(kRawYieldFile, "NEW");
        TFile efficiency(kEfficiencyFile, "NEW");
        if (rawYields.IsZombie() || efficiency.IsZombie()) return 1;
        efficiency.cd();
        TParameter<double>("reconstructedMassMin", kIntegralYieldMassMin).Write();
        TParameter<double>("reconstructedMassMax", kIntegralYieldMassMax).Write();
        const bool wroteInputs = WriteIntegralYieldCorrectionInputs(dataFits, mcProjection, rawYields, efficiency);
        rawYields.Close();
        efficiency.Close();
        if (!wroteInputs || rawYields.TestBit(TFile::kWriteError) || efficiency.TestBit(TFile::kWriteError)) {
            std::cerr << "Could not prepare integral yields and matching MC efficiencies\n";
            return 1;
        }
    }
    TFile rawYields(kRawYieldFile, "READ");
    TFile efficiency(kEfficiencyFile, "READ");
    if (rawYields.IsZombie() || efficiency.IsZombie()) return 1;
    if (!WritePerEventCorrectedYields(data, rawYields, efficiency)) return 1;
    return WriteCorrectedYieldTTCA(".");
}
