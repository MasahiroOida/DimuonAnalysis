#include <TFile.h>
#include <TList.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TObject.h>
#include <TStyle.h>
#include <TLegend.h>
#include <cmath>
#include <TH2.h>
#include <TF1.h>
#include <iostream>
#include <TKey.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TVectorF.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TMath.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TMatrixDSym.h>
#include <TRandom3.h>
#include <TTree.h>
#include <TPad.h>
#include <TLine.h>
#include <map>
#include <algorithm>
#include <memory>
#include <utility>
#include <vector>

#include "myAnalysis.h"
#include "CrystalBallWindowYield.h"

using CrystalBallWindowYield::AdditionalWindowYields;
using CrystalBallWindowYield::CountPeakWindow;
using CrystalBallWindowYield::PropagateYieldErrors;
using CrystalBallWindowYield::kMinimumAcceptedYieldToys;
using CrystalBallWindowYield::kYieldToyCount;
using CrystalBallWindowYield::kYieldToySeed;

TGraphErrors *CloneGraphForComparison(TGraphErrors *source, const char *name, int color)
{
    if (!source) return nullptr;
    TGraphErrors *graph = (TGraphErrors *)source->Clone(name);
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.0);
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetLineWidth(1);
    return graph;
}

bool GetGraphPointAtX(TGraphErrors *graph, double x, double &y, double tolerance = 1e-6)
{
    if (!graph) return false;

    for (int i = 0; i < graph->GetN(); ++i) {
        double xRef = 0.0;
        double yRef = 0.0;
        graph->GetPoint(i, xRef, yRef);
        if (std::abs(xRef - x) < tolerance) {
            y = yRef;
            return true;
        }
    }

    return false;
}

TLegend *CreateSignificanceSelectionLegend()
{
    TLegend *leg = new TLegend(0.16, 0.72, 0.62, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.032);
    leg->AddEntry((TObject *)nullptr, "p-p, #sqrt{#it{s}}=13.6 TeV", "");
    leg->AddEntry((TObject *)nullptr, "#it{p}_{T,#mu} > 0.3 GeV/#it{c}, -4.0 < #eta_{#eta} < -2.5", "");
    leg->AddEntry((TObject *)nullptr, "-4.0 < y_{#mu#mu} < -2.5", "");
    return leg;
}

void WriteRawYieldComparisonCanvas(TFile *outfile,
                                   const std::map<TString, TGraphErrors *> &graphs,
                                   const char *graphName,
                                   const char *canvasName,
                                   const char *canvasTitle)
{
    if (!outfile) return;

    struct GraphSpec {
        TString dirName;
        TString label;
        int color;
    };

    const GraphSpec specs[] = {
        {"dimuon", "dimuon", kBlack},
        {"dimuon_nodRcut", "dimuon_nodRcut", kGreen + 2},
        {"dimuon_noMatchingcut", "dimuon_noMatchingcut", kOrange + 1},
    };

    std::vector<TGraphErrors *> overlayGraphs;
    std::vector<TString> labels;
    double yMax = 0.0;
    double yMinPositive = 0.0;
    double xMax = 0.0;
    TGraphErrors *ratioRefGraph = nullptr;

    for (const auto &spec : specs) {
        auto it = graphs.find(spec.dirName);
        if (it == graphs.end() || !it->second) continue;

        TGraphErrors *graph = CloneGraphForComparison(
            it->second,
            Form("%s_%s", graphName, spec.dirName.Data()),
            spec.color);
        if (!graph) continue;

        overlayGraphs.push_back(graph);
        labels.push_back(spec.label);
        if (spec.dirName == "dimuon_nodRcut") ratioRefGraph = graph;

        for (int i = 0; i < graph->GetN(); ++i) {
            double x = 0.0, y = 0.0;
            graph->GetPoint(i, x, y);
            xMax = std::max(xMax, x + graph->GetErrorX(i));
            double yErr = graph->GetErrorY(i);
            yMax = std::max(yMax, y + yErr);
            double yLow = y - yErr;
            if (yLow > 0.0 && (yMinPositive <= 0.0 || yLow < yMinPositive)) {
                yMinPositive = yLow;
            }
        }
    }

    if (overlayGraphs.empty() || !ratioRefGraph) return;

    outfile->cd();
    TCanvas *canvas = new TCanvas(canvasName, canvasTitle, 800, 900);

    TPad *pad1 = new TPad(Form("%s_pad1", canvasName), "pad1", 0, 0.3, 1, 1.0);
    pad1->SetBottomMargin(0.02);
    pad1->SetLogy();
    pad1->SetGridx();
    pad1->SetGridy();
    pad1->Draw();
    pad1->cd();

    TH1F *frame = pad1->DrawFrame(0.0,
                                  yMinPositive > 0.0 ? yMinPositive * 0.7 : 1e-1,
                                  xMax > 0.0 ? xMax : 10.0,
                                  yMax > 0.0 ? yMax * 1.5 : 1e5);
    frame->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});Yield", canvasTitle));
    frame->GetYaxis()->SetTitleOffset(1.2);

    for (TGraphErrors *graph : overlayGraphs) {
        graph->SetMarkerSize(0.75);
        graph->Draw("P,E,SAME");
    }

    TLegend *leg = new TLegend(0.35, 0.60, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    for (size_t i = 0; i < overlayGraphs.size(); ++i) {
        leg->AddEntry(overlayGraphs[i], labels[i], "lep");
    }
    leg->Draw();

    canvas->cd();
    TPad *pad2 = new TPad(Form("%s_pad2", canvasName), "pad2", 0, 0.05, 1, 0.3);
    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.3);
    pad2->SetGridx();
    pad2->SetGridy();
    pad2->Draw();
    pad2->cd();

    TH1F *frameRatio = pad2->DrawFrame(0.0, -0.5, xMax > 0.0 ? xMax : 10.0, 0.5);
    frameRatio->SetTitle(";#it{p}_{T,#mu#mu} (GeV/#it{c});(other - Green) / Green");
    frameRatio->GetXaxis()->SetLabelSize(0.1);
    frameRatio->GetYaxis()->SetLabelSize(0.1);
    frameRatio->GetXaxis()->SetTitleSize(0.12);
    frameRatio->GetYaxis()->SetTitleSize(0.08);
    frameRatio->GetYaxis()->SetTitleOffset(0.6);

    for (TGraphErrors *graph : overlayGraphs) {
        TGraphErrors *ratioGraph = new TGraphErrors();
        for (int i = 0; i < graph->GetN(); ++i) {
            double x = 0.0;
            double y = 0.0;
            graph->GetPoint(i, x, y);
            double yRef = 0.0;
            if (!GetGraphPointAtX(ratioRefGraph, x, yRef) || yRef <= 0.0) continue;

            const double ex = graph->GetErrorX(i);
            const double ey = graph->GetErrorY(i);
            const double ratio = (y - yRef) / yRef;
            const double ratioErr = ey / yRef;
            const int n = ratioGraph->GetN();
            ratioGraph->SetPoint(n, x, ratio);
            ratioGraph->SetPointError(n, ex, ratioErr);
        }
        ratioGraph->SetMarkerStyle(graph->GetMarkerStyle());
        ratioGraph->SetMarkerSize(graph->GetMarkerSize());
        ratioGraph->SetMarkerColor(graph->GetMarkerColor());
        ratioGraph->SetLineColor(graph->GetLineColor());
        ratioGraph->Draw("P,E,SAME");
    }

    TLine *line = new TLine(0.0, 0.0, xMax > 0.0 ? xMax : 10.0, 0.0);
    line->SetLineStyle(2);
    line->SetLineColor(kGray + 2);
    line->Draw();

    canvas->Write();
    delete canvas;
}

namespace
{
bool gUseFixedWindowBackgroundError = false;

// Propagate the fitted continuum covariance over the same fixed bins used for the yield.
bool AddBackgroundVariance(TH1& signal, const TF1& fit, const TFitResult& result,
                           int model, double pivot, int offset, int windowSigmas,
                           double& error)
{
    if (result.CovMatrixStatus() != 3) return false;
    const int npar = model == 1 ? 3 : 2;
    const int first = signal.FindBin(fit.GetParameter(offset + 1) - windowSigmas * fit.GetParameter(offset + 2));
    const int last = signal.FindBin(fit.GetParameter(offset + 1) + windowSigmas * fit.GetParameter(offset + 2));
    double gradient[3] = {0., 0., 0.};
    for (int bin = first; bin <= last; ++bin) {
        const double x = signal.GetBinCenter(bin) - pivot;
        if (model == 1) {
            gradient[0] += 1.; gradient[1] += x; gradient[2] += x * x;
        } else {
            const double exponential = std::exp(-fit.GetParameter(1) * x);
            gradient[0] += exponential;
            gradient[1] -= fit.GetParameter(0) * x * exponential;
        }
    }
    double variance = 0.;
    for (int i = 0; i < npar; ++i)
        for (int j = 0; j < npar; ++j)
            variance += gradient[i] * result.CovMatrix(i, j) * gradient[j];
    if (!std::isfinite(variance) || variance < 0.) return false;
    error = std::sqrt(error * error + variance);
    return std::isfinite(error);
}

} // namespace

Yield yieldCal_CrystalBall(TH1 *Sig, TF1 *Totalfun, int backgroundModel,
                          int windowSigmas = kNominalPeakWindowSigmas, double backgroundPivot = 0.0)
{
    if (!Sig || !Totalfun) return {0,0,0,0,0,0};
    const int omegaOffset = backgroundModel == 1 ? 3 : 2;
    const int phiOffset = omegaOffset + 5;
    TF1 background("fBG", CrystalBallBackgroundFormula(backgroundModel, backgroundPivot).Data(), 0.6, 1.4);
    background.SetParameters(Totalfun->GetParameters());
    const auto omega = CountPeakWindow(*Sig, background, *Totalfun, omegaOffset, windowSigmas);
    const auto phi = CountPeakWindow(*Sig, background, *Totalfun, phiOffset, windowSigmas);
    return {omega.yield, std::sqrt(omega.variance), omega.background,
            phi.yield, std::sqrt(phi.variance), phi.background};
}

void SetFixedWindowBackgroundError(bool enabled)
{
    gUseFixedWindowBackgroundError = enabled;
}

void WriteRapidityYieldGraphs(TDirectory *inputTopDir, TDirectory *outputTopDir)
{
    auto *rapiditySlices = inputTopDir->GetDirectory("rapiditySlices");
    if (!rapiditySlices) return;

    struct RapidityYieldPoint {
        double center;
        double halfWidth;
        Yield yield;
    };
    std::vector<RapidityYieldPoint> points;

    TIter nextY(rapiditySlices->GetListOfKeys());
    TKey *yKey;
    while ((yKey = static_cast<TKey *>(nextY()))) {
        if (TString(yKey->GetClassName()) != "TDirectoryFile") continue;
        auto *yDirectory = static_cast<TDirectory *>(yKey->ReadObj());
        auto *yMin = dynamic_cast<TParameter<double> *>(yDirectory->Get("ymin"));
        auto *yMax = dynamic_cast<TParameter<double> *>(yDirectory->Get("ymax"));
        if (!yMin || !yMax) continue;

        TDirectory *widestPtDirectory = nullptr;
        double widestPtRange = -1.0;
        TIter nextPt(yDirectory->GetListOfKeys());
        TKey *ptKey;
        while ((ptKey = static_cast<TKey *>(nextPt()))) {
            if (TString(ptKey->GetClassName()) != "TDirectoryFile") continue;
            auto *ptDirectory = static_cast<TDirectory *>(ptKey->ReadObj());
            auto *ptRange = dynamic_cast<TParameter<double> *>(ptDirectory->Get("ptrange"));
            if (ptRange && ptRange->GetVal() > widestPtRange) {
                widestPtRange = ptRange->GetVal();
                widestPtDirectory = ptDirectory;
            }
        }
        if (!widestPtDirectory) continue;

        auto *signal = dynamic_cast<TH1 *>(widestPtDirectory->Get("LikeSignSig_fit"));
        auto *totalFit = dynamic_cast<TF1 *>(widestPtDirectory->Get("totalfit"));
        auto *backgroundModel =
            dynamic_cast<TParameter<int> *>(widestPtDirectory->Get("backgroundModel"));
        if (!signal || !totalFit) continue;
        points.push_back({0.5 * (yMin->GetVal() + yMax->GetVal()),
                          0.5 * (yMax->GetVal() - yMin->GetVal()),
                          yieldCal_CrystalBall(signal,
                                               totalFit,
                                               backgroundModel ? backgroundModel->GetVal() : 0)});
    }
    if (points.empty()) return;
    std::sort(points.begin(), points.end(),
              [](const RapidityYieldPoint &a, const RapidityYieldPoint &b) {
                  return a.center < b.center;
              });

    std::vector<double> y, yError, omega, omegaError, phi, phiError;
    for (const auto &point : points) {
        y.push_back(point.center);
        yError.push_back(point.halfWidth);
        omega.push_back(point.yield.Omega_yield);
        omegaError.push_back(point.yield.Omega_yield_err);
        phi.push_back(point.yield.Phi_yield);
        phiError.push_back(point.yield.Phi_yield_err);
    }

    auto *outputDirectory = outputTopDir->mkdir("rapidityYield");
    if (!outputDirectory) return;
    outputDirectory->cd();
    auto writeGraphAndCanvas = [&](const std::vector<double> &values,
                                   const std::vector<double> &errors,
                                   const char *name,
                                   const char *title) {
        auto *graph = new TGraphErrors(y.size(), y.data(), values.data(), yError.data(), errors.data());
        graph->SetName(name);
        graph->SetTitle(Form("%s;#it{y}_{#mu#mu};Raw yield", title));
        graph->SetMarkerStyle(kFullCircle);
        graph->SetMarkerColor(kBlack);
        graph->SetLineColor(kBlack);
        graph->Write();
        auto *canvas = new TCanvas(Form("%s_canvas", name), title, 800, 600);
        canvas->SetGrid();
        graph->Draw("APZ");
        canvas->Write();
        delete canvas;
        delete graph;
    };
    writeGraphAndCanvas(omega, omegaError, "omega_yield_yspectrum", "#omega raw yield vs rapidity");
    writeGraphAndCanvas(phi, phiError, "phi_yield_yspectrum", "#phi raw yield vs rapidity");
}

void WriteDoubleDifferentialYieldMaps(TDirectory *inputTopDir, TDirectory *outputTopDir)
{
    if (!inputTopDir || !outputTopDir) return;
    auto *rapiditySlices = inputTopDir->GetDirectory("rapiditySlices");
    const auto &yEdges = GetMaking1DRapidityEdges();
    if (!rapiditySlices || yEdges.size() < 2) return;

    auto *outputDirectory = outputTopDir->mkdir("doubleDifferential");
    if (!outputDirectory) return;
    const std::vector<std::pair<TString, const std::vector<double>*>> binnings = {
        {"fine", &GetMaking1DPtEdges()},
        {"coarse", &GetMaking1DDoubleDifferentialPtEdges()}};

    for (const auto &binning : binnings) {
        const TString &binningName = binning.first;
        const auto &ptEdges = *binning.second;
        if (ptEdges.size() < 2) continue;
        auto *omega = new TH2D(Form("omega_raw_yield_%s_pt_y", binningName.Data()),
                               "#omega raw yield;#it{p}_{T,#mu#mu} (GeV/#it{c});#it{y}_{#mu#mu}",
                               ptEdges.size() - 1, ptEdges.data(),
                               yEdges.size() - 1, yEdges.data());
        auto *phi = new TH2D(Form("phi_raw_yield_%s_pt_y", binningName.Data()),
                             "#phi raw yield;#it{p}_{T,#mu#mu} (GeV/#it{c});#it{y}_{#mu#mu}",
                             ptEdges.size() - 1, ptEdges.data(),
                             yEdges.size() - 1, yEdges.data());
        omega->Sumw2();
        phi->Sumw2();

        for (size_t iY = 0; iY + 1 < yEdges.size(); ++iY) {
            const TString yRange = Form("Y_%.4fto%.4f", yEdges[iY], yEdges[iY + 1]);
            for (size_t iPt = 0; iPt + 1 < ptEdges.size(); ++iPt) {
                const TString ptRange = Form("Pt_%.2fto%.2f", ptEdges[iPt], ptEdges[iPt + 1]);
                auto *ptDirectory = rapiditySlices->GetDirectory(Form("%s/%s", yRange.Data(), ptRange.Data()));
                if (!ptDirectory) continue;
                auto *signal = dynamic_cast<TH1 *>(ptDirectory->Get("LikeSignSig_fit"));
                auto *totalFit = dynamic_cast<TF1 *>(ptDirectory->Get("totalfit"));
                auto *backgroundModel = dynamic_cast<TParameter<int> *>(ptDirectory->Get("backgroundModel"));
                if (!signal || !totalFit) continue;
                const Yield yield = yieldCal_CrystalBall(
                    signal, totalFit, backgroundModel ? backgroundModel->GetVal() : 0);
                omega->SetBinContent(iPt + 1, iY + 1, yield.Omega_yield);
                omega->SetBinError(iPt + 1, iY + 1, yield.Omega_yield_err);
                phi->SetBinContent(iPt + 1, iY + 1, yield.Phi_yield);
                phi->SetBinError(iPt + 1, iY + 1, yield.Phi_yield_err);
            }
        }

        outputDirectory->cd();
        omega->Write();
        phi->Write();
        delete omega;
        delete phi;
    }
}

bool YieldCalcuration_CrystalBall(TFile *input_FitResult, const TString &outputFileName,
                                 const TString &inputLabel, bool comparePeakWindows) {
    TFile *outfile = new TFile(outputFileName, "RECREATE");
    if (outfile->IsZombie()) {
        delete outfile;
        return false;
    }
    TRandom3 random(kYieldToySeed);
    bool allYieldErrorsAvailable = true;
    if (comparePeakWindows && gUseFixedWindowBackgroundError) {
        outfile->cd();
        TNamed("rawYieldErrorMethod", "Fixed nominal mass window: independent quadrature of LikeSignSig bin errors and fitted residual-background covariance; signal-background and mass-bin covariance omitted.").Write();
    } else if (comparePeakWindows) {
        outfile->cd();
        TNamed("rawYieldErrorMethod",
               "Sample standard deviation of Gaussian LikeSignSig bin toys, each refitted and counted in its own inclusive FindBin window. Bin covariance is not included.").Write();
        TParameter<int>("rawYieldToyCount", kYieldToyCount).Write();
        TParameter<int>("rawYieldMinimumAcceptedToys", kMinimumAcceptedYieldToys).Write();
        TParameter<int>("rawYieldToySeed", kYieldToySeed).Write();
        TNamed("rawYieldFitAttemptCodes",
               "Attempt: 0 original, 1 reseeded steps, 2 symmetric tails, 3 asymmetric tails, 4 fixed-tail seed fit, 5 full fit from staged seed, 6-10 ranked seeds with profiled continuum and amplitudes, 11 lowest-chi2 provisional minimum, 12 lowest-EDM nearby provisional minimum, 13 lowest-chi2 provisional minimum with smaller steps. Reason: 0 passed, 1 no result, 2 nonzero status, 3 invalid, 4 no NDF, 5 invalid chi2 or parameters. at_limit_mask uses TF1 parameter indices.").Write();
    }
    std::map<TString, TGraphErrors *> omegaYieldGraphs;
    std::map<TString, TGraphErrors *> phiYieldGraphs;
    TIter next(input_FitResult->GetListOfKeys());
    TKey *key;
    while ((key = (TKey *)next())) {
        if (TString(key->GetClassName()) == "TDirectoryFile") {
            TDirectory *topDir = (TDirectory *)key->ReadObj();
            TDirectory *outTopDir = outfile->mkdir(topDir->GetName());
            std::vector<double> pt_vec, pt_err_vec, omega_yield_vec, omega_yield_err_vec, phi_yield_vec, phi_yield_err_vec;
            std::array<TGraphErrors, kAdditionalPeakWindowSigmas.size()> omegaWindowYields, phiWindowYields;
            std::vector<double> omega_s_over_b_vec, omega_s_over_b_err_vec, omega_significance_vec, omega_significance_err_vec;
            std::vector<double> phi_s_over_b_vec, phi_s_over_b_err_vec, phi_significance_vec, phi_significance_err_vec;
            std::vector<double> omega_mean_vec, omega_mean_err_vec, omega_sigma_vec, omega_sigma_err_vec;
            std::vector<double> phi_mean_vec, phi_mean_err_vec, phi_sigma_vec, phi_sigma_err_vec;
            
            TIter nextPt(topDir->GetListOfKeys());
            TKey *keyPt;
            while ((keyPt = (TKey *)nextPt())) {
                if (TString(keyPt->GetClassName()) == "TDirectoryFile") {
                    TDirectory *ptDir = (TDirectory *)keyPt->ReadObj();
                    TDirectory *outPtDir = outTopDir->mkdir(ptDir->GetName());

                    TH1 *LikeSignSig = dynamic_cast<TH1 *>(ptDir->Get("LikeSignSig_fit"));
                    TF1 *totalfit = (TF1 *)ptDir->Get("totalfit");
                    const auto* accepted = dynamic_cast<TParameter<int>*>(ptDir->Get("tailSeedFitAccepted"));
                    TParameter<double>* p_range = (TParameter<double>*)ptDir->Get("ptrange");
                    TParameter<double>* p_min = (TParameter<double>*)ptDir->Get("ptmin");
                    TParameter<double>* p_max = (TParameter<double>*)ptDir->Get("ptmax");

                    TParameter<int>* p_backgroundModel = (TParameter<int>*)ptDir->Get("backgroundModel");
                    const int backgroundModel = p_backgroundModel ? p_backgroundModel->GetVal() : 0;
                    const auto* backgroundPivot = dynamic_cast<TParameter<double>*>(ptDir->Get("backgroundMassPivot"));
                    const double massPivot = backgroundPivot ? backgroundPivot->GetVal() : 0.0;
                    const int omegaOffset = backgroundModel == 1 ? 3 : 2;
                    const int phiOffset = omegaOffset + 5;
                    if (LikeSignSig && totalfit && p_range && p_min && p_max && (!accepted || accepted->GetVal() == 1)) {
                        const Yield binCounting = yieldCal_CrystalBall(
                            LikeSignSig, totalfit, backgroundModel, kNominalPeakWindowSigmas, massPivot);
                        Yield y = binCounting;
                        AdditionalWindowYields additional{};
                        if (comparePeakWindows) {
                            const auto* nominalFit = dynamic_cast<TFitResult*>(ptDir->Get("fitResult"));
                            const int nominalRejection = CrystalBallFitRejection(nominalFit, *totalfit);
                            const bool nominalFitUsable = nominalRejection == 0;
                            const auto* prefitSeed = dynamic_cast<TF1*>(ptDir->Get("totalfit_initial"));
                            for (std::size_t w = 0; w < additional.size(); ++w) {
                                additional[w] = yieldCal_CrystalBall(
                                    LikeSignSig, totalfit, backgroundModel, kAdditionalPeakWindowSigmas[w], massPivot);
                            }
                            outPtDir->cd();
                            TParameter<int>("rawYieldNominalFitRejection", nominalRejection).Write();
                            if (gUseFixedWindowBackgroundError) {
                                auto addErrors = [&](Yield& value, int window) {
                                    return nominalFitUsable && nominalFit &&
                                        AddBackgroundVariance(*LikeSignSig, *totalfit, *nominalFit, backgroundModel, massPivot, omegaOffset, window, value.Omega_yield_err) &&
                                        AddBackgroundVariance(*LikeSignSig, *totalfit, *nominalFit, backgroundModel, massPivot, phiOffset, window, value.Phi_yield_err);
                                };
                                bool valid = addErrors(y, kNominalPeakWindowSigmas);
                                for (std::size_t w = 0; w < additional.size(); ++w)
                                    valid = addErrors(additional[w], kAdditionalPeakWindowSigmas[w]) && valid;
                                if (!valid) {
                                    std::cerr << "Error: fixed-window background covariance unavailable for " << ptDir->GetPath() << std::endl;
                                    allYieldErrorsAvailable = false;
                                    continue;
                                }
                            } else {
                            const bool haveOriginalLimits = !backgroundPivot || prefitSeed;
                            const int acceptedToys = nominalFitUsable && haveOriginalLimits
                                ? PropagateYieldErrors(*LikeSignSig, *totalfit, prefitSeed, backgroundModel, backgroundPivot,
                                                       random, y, &additional) : 0;
                            TParameter<int>("rawYieldAcceptedToys", acceptedToys).Write();
                            if (acceptedToys < kMinimumAcceptedYieldToys) {
                                std::cerr << "Error: raw yield uncertainty unavailable for " << ptDir->GetPath()
                                          << " (" << acceptedToys << "/" << kYieldToyCount << " accepted toys"
                                          << (nominalFitUsable ? "" : ", nominal fit invalid")
                                          << (haveOriginalLimits ? "" : ", original fit limits missing")
                                          << ")" << std::endl;
                                allYieldErrorsAvailable = false;
                                continue;
                            }
                            }
                        }
                        
                        // Only add to spectrum vectors if it's not a total pt bin (e.g., range < 9.0)
                        if (p_range->GetVal() < 9.0) {
                            pt_vec.push_back(0.5 * (p_max->GetVal() + p_min->GetVal()));
                            pt_err_vec.push_back(0.5 * p_range->GetVal());
                            omega_yield_vec.push_back(y.Omega_yield);
                            omega_yield_err_vec.push_back(y.Omega_yield_err);
                            phi_yield_vec.push_back(y.Phi_yield);
                            phi_yield_err_vec.push_back(y.Phi_yield_err);
                            if (comparePeakWindows) {
                                const int point = static_cast<int>(pt_vec.size()) - 1;
                                for (std::size_t w = 0; w < kAdditionalPeakWindowSigmas.size(); ++w) {
                                    const auto& yield = additional[w];
                                    omegaWindowYields[w].SetPoint(point, pt_vec.back(), yield.Omega_yield);
                                    omegaWindowYields[w].SetPointError(point, pt_err_vec.back(), yield.Omega_yield_err);
                                    phiWindowYields[w].SetPoint(point, pt_vec.back(), yield.Phi_yield);
                                    phiWindowYields[w].SetPointError(point, pt_err_vec.back(), yield.Phi_yield_err);
                                }
                            }

                            const double omega_bg = y.Omega_bg;
                            const double phi_bg = y.Phi_bg;
                            const double omega_total_for_sig = y.Omega_yield + 2.0 * omega_bg;
                            const double phi_total_for_sig = y.Phi_yield + 2.0 * phi_bg;

                            omega_s_over_b_vec.push_back(omega_bg > 0.0 ? y.Omega_yield / omega_bg : 0.0);
                            omega_s_over_b_err_vec.push_back(omega_bg > 0.0 ? binCounting.Omega_yield_err / omega_bg : 0.0);
                            omega_significance_vec.push_back(omega_total_for_sig > 0.0 ? y.Omega_yield / TMath::Sqrt(omega_total_for_sig) : 0.0);
                            omega_significance_err_vec.push_back(omega_total_for_sig > 0.0 ? TMath::Abs((y.Omega_yield + 4.0 * omega_bg) / (2.0 * TMath::Power(omega_total_for_sig, 1.5))) * binCounting.Omega_yield_err : 0.0);

                            phi_s_over_b_vec.push_back(phi_bg > 0.0 ? y.Phi_yield / phi_bg : 0.0);
                            phi_s_over_b_err_vec.push_back(phi_bg > 0.0 ? binCounting.Phi_yield_err / phi_bg : 0.0);
                            phi_significance_vec.push_back(phi_total_for_sig > 0.0 ? y.Phi_yield / TMath::Sqrt(phi_total_for_sig) : 0.0);
                            phi_significance_err_vec.push_back(phi_total_for_sig > 0.0 ? TMath::Abs((y.Phi_yield + 4.0 * phi_bg) / (2.0 * TMath::Power(phi_total_for_sig, 1.5))) * binCounting.Phi_yield_err : 0.0);

                            omega_mean_vec.push_back(totalfit->GetParameter(omegaOffset + 1));
                            omega_mean_err_vec.push_back(totalfit->GetParError(omegaOffset + 1));
                            omega_sigma_vec.push_back(totalfit->GetParameter(omegaOffset + 2));
                            omega_sigma_err_vec.push_back(totalfit->GetParError(omegaOffset + 2));

                            phi_mean_vec.push_back(totalfit->GetParameter(phiOffset + 1));
                            phi_mean_err_vec.push_back(totalfit->GetParError(phiOffset + 1));
                            phi_sigma_vec.push_back(totalfit->GetParameter(phiOffset + 2));
                            phi_sigma_err_vec.push_back(totalfit->GetParError(phiOffset + 2));
                        }

                        // --- Add Canvas for Fit Visualization ---
                        outPtDir->cd();
                        // Save calculated Yields
                        (new TParameter<double>("omega_yield", y.Omega_yield))->Write();
                        (new TParameter<double>("omega_yield_err", y.Omega_yield_err))->Write();
                        (new TParameter<double>("omega_bg_under_peak", y.Omega_bg))->Write();
                        (new TParameter<double>("phi_yield", y.Phi_yield))->Write();
                        (new TParameter<double>("phi_yield_err", y.Phi_yield_err))->Write();
                        (new TParameter<double>("phi_bg_under_peak", y.Phi_bg))->Write();
                        p_range->Write("ptrange");
                        p_min->Write("ptmin");
                        p_max->Write("ptmax");
                        if (p_backgroundModel) p_backgroundModel->Write("backgroundModel");
                        if (backgroundPivot) backgroundPivot->Write("backgroundMassPivot");

                        TCanvas *cFit = new TCanvas("cFitResult", Form("Fit Result %s", ptDir->GetName()), 800, 600);
                        gStyle->SetOptFit(1111);
                        LikeSignSig->SetMarkerStyle(20); LikeSignSig->SetMarkerSize(0.8);
                        LikeSignSig->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
                        LikeSignSig->Draw("EP");

                        TF1 *fBG = new TF1("fBG_draw",
                                            CrystalBallBackgroundFormula(backgroundModel, massPivot).Data(),
                                            0.6, 1.2);
                        for (int i = 0; i < omegaOffset; ++i) {
                            fBG->SetParameter(i, totalfit->GetParameter(i));
                        }
                        fBG->SetLineColor(kGreen+2); fBG->SetLineStyle(2);

                        TF1 *fOmega = new TF1("fOmega_draw", "crystalball", 0.6, 1.2);
                        for(int i=0; i<5; ++i) fOmega->SetParameter(i, totalfit->GetParameter(omegaOffset+i));
                        fOmega->SetLineColor(kBlue); fOmega->SetLineStyle(2);

                        TF1 *fPhi = new TF1("fPhi_draw", "crystalball", 0.6, 1.2);
                        for(int i=0; i<5; ++i) fPhi->SetParameter(i, totalfit->GetParameter(phiOffset+i));
                        fPhi->SetLineColor(kRed); fPhi->SetLineStyle(2);

                        fBG->Draw("SAME"); fOmega->Draw("SAME"); fPhi->Draw("SAME");
                        totalfit->SetLineColor(kMagenta); totalfit->SetLineWidth(3);
                        totalfit->Draw("SAME");

                        TLegend *leg = new TLegend(0.6, 0.4, 0.88, 0.65);
                        leg->AddEntry(LikeSignSig, inputLabel, "lp");
                        leg->AddEntry(totalfit, "Total Fit", "l");
                        leg->AddEntry(fOmega, "#omega Signal (CB)", "l");
                        leg->AddEntry(fPhi, "#phi Signal (CB)", "l");
                        leg->AddEntry(fBG, "Background (Exp)", "l");
                        leg->Draw();

                        cFit->Write();
                        delete cFit; delete fBG; delete fOmega; delete fPhi;
                    }
                }
            }
            outTopDir->cd();
            if (!pt_vec.empty()) {
                auto saveYieldGraphAndCanvas = [&](std::vector<double>& y, std::vector<double>& yerr,
                                                  const char* name, const char* title, int color) {
                    TGraphErrors *gr = new TGraphErrors(pt_vec.size(), &pt_vec[0], &y[0], &pt_err_vec[0], &yerr[0]);
                    gr->SetName(name);
                    gr->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});Yield", title));
                    gr->SetMarkerStyle(20);
                    gr->SetMarkerColor(color);
                    gr->SetLineColor(color);
                    gr->SetLineWidth(1);
                    gr->Write();

                    TCanvas *c = new TCanvas(Form("%s_canvas", name), title, 800, 600);
                    c->SetTicks(1, 1);
                    c->SetLogy();
                    gr->Draw("APZ");
                    c->Write();
                    delete c;
                    delete gr;
                };

                auto saveParamGraphAndCanvas = [&](std::vector<double>& y, std::vector<double>& yerr, const char* name, const char* title, const char* ytitle, int color) {
                    TGraphErrors *gr = new TGraphErrors(pt_vec.size(), &pt_vec[0], &y[0], &pt_err_vec[0], &yerr[0]);
                    gr->SetName(name);
                    gr->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});%s", title, ytitle));
                    gr->SetMarkerStyle(20);
                    gr->SetMarkerColor(color);
                    gr->SetLineColor(color);
                    gr->Write();

                    TCanvas *c = new TCanvas(Form("%s_canvas", name), title, 800, 600);
                    c->SetGrid();
                    gr->Draw("APZ");
                    c->Write();
                    delete c;
                    delete gr;
                };

                auto saveOmegaPhiOverlayCanvas = [&](std::vector<double>& omegaY, std::vector<double>& omegaYerr,
                                                     std::vector<double>& phiY, std::vector<double>& phiYerr,
                                                     const char* canvasName, const char* title, const char* ytitle) {
                    TGraphErrors *gOmega = new TGraphErrors(pt_vec.size(), &pt_vec[0], &omegaY[0], &pt_err_vec[0], &omegaYerr[0]);
                    TGraphErrors *gPhi = new TGraphErrors(pt_vec.size(), &pt_vec[0], &phiY[0], &pt_err_vec[0], &phiYerr[0]);

                    gOmega->SetName(Form("%s_omega", canvasName));
                    gPhi->SetName(Form("%s_phi", canvasName));
                    gOmega->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});%s", title, ytitle));
                    gOmega->SetMarkerStyle(20);
                    gOmega->SetMarkerColor(kBlue);
                    gOmega->SetLineColor(kBlue);
                    gPhi->SetMarkerStyle(21);
                    gPhi->SetMarkerColor(kRed);
                    gPhi->SetLineColor(kRed);

                    double yMin = 0.0;
                    double yMax = 0.0;
                    bool first = true;
                    for (size_t i = 0; i < pt_vec.size(); ++i) {
                        const double vals[] = {omegaY[i] - omegaYerr[i], phiY[i] - phiYerr[i],
                                               omegaY[i] + omegaYerr[i], phiY[i] + phiYerr[i]};
                        for (double v : vals) {
                            if (first) {
                                yMin = yMax = v;
                                first = false;
                            } else {
                                yMin = std::min(yMin, v);
                                yMax = std::max(yMax, v);
                            }
                        }
                    }

                    TCanvas *c = new TCanvas(canvasName, title, 800, 600);
                    c->SetGrid();
                    gOmega->Draw("APZ");
                    if (yMax > yMin) {
                        gOmega->SetMinimum(yMin < 0.0 ? yMin * 1.2 : 0.0);
                        gOmega->SetMaximum(yMax * 1.25);
                    }
                    gPhi->Draw("PZ SAME");

                    TLegend *leg = new TLegend(0.62, 0.74, 0.88, 0.88);
                    leg->SetBorderSize(0);
                    leg->SetFillStyle(0);
                    leg->AddEntry(gOmega, "#omega", "lep");
                    leg->AddEntry(gPhi, "#phi", "lep");
                    leg->Draw();

                    c->Write();
                    delete leg;
                    delete c;
                    delete gOmega;
                    delete gPhi;
                };

                auto saveParamGraphAndCanvasMinPt = [&](std::vector<double>& y, std::vector<double>& yerr,
                                                        const char* name, const char* title,
                                                        const char* ytitle, int color, double minPt) {
                    std::vector<double> filteredPt;
                    std::vector<double> filteredPtErr;
                    std::vector<double> filteredY;
                    std::vector<double> filteredYerr;
                    for (size_t i = 0; i < pt_vec.size(); ++i) {
                        if (pt_vec[i] <= minPt) continue;
                        filteredPt.push_back(pt_vec[i]);
                        filteredPtErr.push_back(pt_err_vec[i]);
                        filteredY.push_back(y[i]);
                        filteredYerr.push_back(yerr[i]);
                    }
                    if (filteredPt.empty()) return;

                    TGraphErrors *gr = new TGraphErrors(filteredPt.size(), filteredPt.data(), filteredY.data(), filteredPtErr.data(), filteredYerr.data());
                    gr->SetName(name);
                    gr->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});%s", title, ytitle));
                    gr->SetMarkerStyle(20);
                    gr->SetMarkerColor(color);
                    gr->SetLineColor(color);
                    gr->SetMinimum(1.0);
                    gr->SetMaximum(250.0);
                    gr->Write();

                    TCanvas *c = new TCanvas(Form("%s_canvas", name), title, 800, 600);
                    c->SetGrid();
                    c->SetLogy();
                    gr->Draw("APZ");
                    TLegend *selectionLeg = CreateSignificanceSelectionLegend();
                    selectionLeg->Draw();
                    c->Write();
                    delete selectionLeg;
                    delete c;
                    delete gr;
                };

                auto saveOmegaPhiOverlayCanvasMinPt = [&](std::vector<double>& omegaY, std::vector<double>& omegaYerr,
                                                          std::vector<double>& phiY, std::vector<double>& phiYerr,
                                                          const char* canvasName, const char* title,
                                                          const char* ytitle, double minPt) {
                    std::vector<double> filteredPt;
                    std::vector<double> filteredPtErr;
                    std::vector<double> filteredOmegaY;
                    std::vector<double> filteredOmegaYerr;
                    std::vector<double> filteredPhiY;
                    std::vector<double> filteredPhiYerr;
                    for (size_t i = 0; i < pt_vec.size(); ++i) {
                        if (pt_vec[i] <= minPt) continue;
                        filteredPt.push_back(pt_vec[i]);
                        filteredPtErr.push_back(pt_err_vec[i]);
                        filteredOmegaY.push_back(omegaY[i]);
                        filteredOmegaYerr.push_back(omegaYerr[i]);
                        filteredPhiY.push_back(phiY[i]);
                        filteredPhiYerr.push_back(phiYerr[i]);
                    }
                    if (filteredPt.empty()) return;

                    TGraphErrors *gOmega = new TGraphErrors(filteredPt.size(), filteredPt.data(), filteredOmegaY.data(), filteredPtErr.data(), filteredOmegaYerr.data());
                    TGraphErrors *gPhi = new TGraphErrors(filteredPt.size(), filteredPt.data(), filteredPhiY.data(), filteredPtErr.data(), filteredPhiYerr.data());

                    gOmega->SetName(Form("%s_omega", canvasName));
                    gPhi->SetName(Form("%s_phi", canvasName));
                    gOmega->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});%s", title, ytitle));
                    gOmega->SetMarkerStyle(20);
                    gOmega->SetMarkerColor(kBlue);
                    gOmega->SetLineColor(kBlue);
                    gPhi->SetMarkerStyle(21);
                    gPhi->SetMarkerColor(kRed);
                    gPhi->SetLineColor(kRed);
                    gOmega->SetMinimum(1.0);
                    gOmega->SetMaximum(250.0);

                    TCanvas *c = new TCanvas(canvasName, title, 800, 600);
                    c->SetGrid();
                    c->SetLogy();
                    gOmega->Draw("APZ");
                    gPhi->Draw("PZ SAME");

                    TLegend *leg = new TLegend(0.62, 0.74, 0.88, 0.88);
                    leg->SetBorderSize(0);
                    leg->SetFillStyle(0);
                    leg->AddEntry(gOmega, "#omega", "lep");
                    leg->AddEntry(gPhi, "#phi", "lep");
                    leg->Draw();
                    TLegend *selectionLeg = CreateSignificanceSelectionLegend();
                    selectionLeg->Draw();

                    c->Write();
                    delete selectionLeg;
                    delete leg;
                    delete c;
                    delete gOmega;
                    delete gPhi;
                };

                saveYieldGraphAndCanvas(omega_yield_vec, omega_yield_err_vec,
                                        "omega_yield_ptspectrum", "Omega Yield", kBlack);
                saveYieldGraphAndCanvas(phi_yield_vec, phi_yield_err_vec,
                                        "phi_yield_ptspectrum", "Phi Yield", kBlack);
                saveParamGraphAndCanvas(omega_s_over_b_vec, omega_s_over_b_err_vec, "omega_s_over_b_ptspectrum", "Omega S/B", "S/B", kBlue);
                saveParamGraphAndCanvasMinPt(omega_significance_vec, omega_significance_err_vec, "omega_significance_s_over_sqrt_s_plus_2b_ptspectrum", "Omega Significance", "S/#sqrt{S+2B}", kBlue, 0.5);
                saveParamGraphAndCanvas(phi_s_over_b_vec, phi_s_over_b_err_vec, "phi_s_over_b_ptspectrum", "Phi S/B", "S/B", kRed);
                saveParamGraphAndCanvasMinPt(phi_significance_vec, phi_significance_err_vec, "phi_significance_s_over_sqrt_s_plus_2b_ptspectrum", "Phi Significance", "S/#sqrt{S+2B}", kRed, 0.5);
                saveOmegaPhiOverlayCanvas(omega_s_over_b_vec, omega_s_over_b_err_vec,
                                          phi_s_over_b_vec, phi_s_over_b_err_vec,
                                          "omega_phi_s_over_b_ptspectrum_canvas", "Omega/Phi S/B", "S/B");
                saveOmegaPhiOverlayCanvasMinPt(omega_significance_vec, omega_significance_err_vec,
                                               phi_significance_vec, phi_significance_err_vec,
                                               "omega_phi_significance_s_over_sqrt_s_plus_2b_ptspectrum_canvas",
                                               "Omega/Phi Significance", "S/#sqrt{S+2B}", 0.5);

                omegaYieldGraphs[topDir->GetName()] =
                    (TGraphErrors *)outTopDir->Get("omega_yield_ptspectrum");
                phiYieldGraphs[topDir->GetName()] =
                    (TGraphErrors *)outTopDir->Get("phi_yield_ptspectrum");

                saveParamGraphAndCanvas(omega_mean_vec, omega_mean_err_vec, "omega_mean_ptspectrum", "Omega Mean Mass", "Mean (GeV/#it{c}^{2})", kBlue);
                saveParamGraphAndCanvas(omega_sigma_vec, omega_sigma_err_vec, "omega_sigma_ptspectrum", "Omega Sigma", "#sigma (GeV/#it{c}^{2})", kBlue);

                saveParamGraphAndCanvas(phi_mean_vec, phi_mean_err_vec, "phi_mean_ptspectrum", "Phi Mean Mass", "Mean (GeV/#it{c}^{2})", kRed);
                saveParamGraphAndCanvas(phi_sigma_vec, phi_sigma_err_vec, "phi_sigma_ptspectrum", "Phi Sigma", "#sigma (GeV/#it{c}^{2})", kRed);
            }
            if (comparePeakWindows) {
                for (std::size_t w = 0; w < kAdditionalPeakWindowSigmas.size(); ++w) {
                    auto* window = outTopDir->mkdir(Form("mass_windows/%dsigma", kAdditionalPeakWindowSigmas[w]), "", true);
                    if (!window) continue;
                    window->cd();
                    omegaWindowYields[w].Write("omega_yield_ptspectrum");
                    phiWindowYields[w].Write("phi_yield_ptspectrum");
                }
            }
            WriteRapidityYieldGraphs(topDir, outTopDir);
            WriteDoubleDifferentialYieldMaps(topDir, outTopDir);
        }
    }
    WriteRawYieldComparisonCanvas(outfile, omegaYieldGraphs,
                                  "omega_yield_ptspectrum",
                                  "omega_yield_ptspectrum_comparison_canvas",
                                  "Omega Raw Yield Comparison");
    WriteRawYieldComparisonCanvas(outfile, phiYieldGraphs,
                                  "phi_yield_ptspectrum",
                                  "phi_yield_ptspectrum_comparison_canvas",
                                  "Phi Raw Yield Comparison");
    outfile->Close();
    const bool writeSucceeded = !outfile->TestBit(TFile::kWriteError);
    delete outfile;
    return allYieldErrorsAvailable && writeSucceeded;
}

void YieldCalcuration_CrystalBall(TFile *input_FitResult, const TString &outputFileName,
                                 const TString &inputLabel)
{
    YieldCalcuration_CrystalBall(input_FitResult, outputFileName, inputLabel, false);
}

bool YieldCalcuration_CrystalBall(TFile *input_FitResult, bool comparePeakWindows)
{
    return YieldCalcuration_CrystalBall(input_FitResult, "Yield_Results_CrystalBall.root",
                                       "Data (LS Subtracted)", comparePeakWindows);
}

void YieldCalcuration_CrystalBall(TFile *input_FitResult)
{
    YieldCalcuration_CrystalBall(input_FitResult, false);
}
