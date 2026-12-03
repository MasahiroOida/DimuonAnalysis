#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TMath.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TGraphErrors.h>
#include <TFitResult.h>
#include <algorithm>
#include <iostream>
#include <utility>
#include <vector>
#include <TString.h>
#include <TDirectory.h>
#include <TKey.h>

#include <memory>

#include "myAnalysis.h"

double gAcceptanceEfficiencyMassSigmaSeed = 0.020;
std::vector<double> gAcceptanceEfficiencyRapidityEdges = {
    -3.6, -3.35, -3.10, -2.85, -2.60, -2.50};

void SetAcceptanceEfficiencyRapidityEdges(const std::vector<double>& rapidityEdges)
{
    if (rapidityEdges.empty() ||
        (rapidityEdges.size() >= 2 && std::is_sorted(rapidityEdges.begin(), rapidityEdges.end()))) {
        gAcceptanceEfficiencyRapidityEdges = rapidityEdges;
    }
}

void SetPlotStyle(TH1D* h, int color, int marker, double size, TString xTitle) {
    if (!h) return;
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(size);
    h->SetStats(0);
    h->GetXaxis()->SetTitle(xTitle);
    h->GetXaxis()->SetTitleSize(0.05);
    h->GetYaxis()->SetTitleSize(0.05);
    h->GetXaxis()->SetLabelSize(0.04);
    h->GetYaxis()->SetLabelSize(0.04);
}

void WriteFitParameterGraph(const std::vector<double>& pt,
                            const std::vector<double>& ptErr,
                            const std::vector<double>& value,
                            const std::vector<double>& valueErr,
                            const char* name,
                            const char* title,
                            const char* yTitle,
                            int color) {
    if (pt.empty()) return;

    TGraphErrors *gr = new TGraphErrors(pt.size(), &pt[0], &value[0], &ptErr[0], &valueErr[0]);
    gr->SetName(name);
    gr->SetTitle(title);
    gr->SetMarkerStyle(20);
    gr->SetMarkerSize(0.8);
    gr->SetMarkerColor(color);
    gr->SetLineColor(color);
    gr->GetXaxis()->SetTitle("p_{T} (GeV/c)");
    gr->GetYaxis()->SetTitle(yTitle);
    gr->Write(name);

    TCanvas *c = new TCanvas(Form("c_%s", name), title, 800, 600);
    gr->Draw("AP");
    c->Write(Form("%s_canvas", name));
    delete c;
    delete gr;
}

// --- Crystal Ball Fit ---
TF1* MakeMcCrystalBallMassFunction(const TH1D& histogram, const TString& particle, const TString& nameTag)
{
    TF1 *fitFunc = nullptr;
    if (particle.Contains("Omega", TString::kIgnoreCase)) {
        fitFunc = new TF1(Form("fCB_%s", nameTag.Data()), "crystalball", 0.70, 0.86);
        fitFunc->SetParLimits(1, 0.75, 0.85);
        fitFunc->SetParLimits(2, 0.005, 0.05); // sigma
        fitFunc->SetParLimits(3, 0.5, 5.0);    // alpha
        fitFunc->SetParLimits(4, 1.0, 10.0);   // n
        fitFunc->SetParameters(histogram.GetMaximum(), 0.78, gAcceptanceEfficiencyMassSigmaSeed, 1.5, 2.0);
    } else if (particle.Contains("Phi", TString::kIgnoreCase)) {
        fitFunc = new TF1(Form("fCB_%s", nameTag.Data()), "crystalball", 0.92, 1.15);
        fitFunc->SetParLimits(1, 0.9, 1.1);
        fitFunc->SetParLimits(2, 0.005, 0.05); // sigma
        fitFunc->SetParLimits(3, 0.5, 5.0);    // alpha
        fitFunc->SetParLimits(4, 1.0, 10.0);   // n
        fitFunc->SetParameters(histogram.GetMaximum(), 1.02, gAcceptanceEfficiencyMassSigmaSeed, 1.5, 2.0);
    } else {
        return nullptr;
    }
    return fitFunc;
}

std::pair<double, double> CountCbMassWindow(TH1D& hist, double mean, double sigma, int windowSigmas)
{
    const int first = hist.FindBin(mean - windowSigmas * sigma);
    const int last = hist.FindBin(mean + windowSigmas * sigma);
    double yield = 0., variance = 0.;
    for (int bin = first; bin <= last; ++bin) {
        yield += hist.GetBinContent(bin);
        const double error = hist.GetBinError(bin);
        variance += error * error;
    }
    return {yield, TMath::Sqrt(variance)};
}

double GetYieldFromFitCB(TH1D* h, TString particle, double &yieldErr, TFile* fitFile, TString nameTag,
                         double *meanOut = nullptr, double *meanErrOut = nullptr,
                         double *sigmaOut = nullptr, double *sigmaErrOut = nullptr,
                         TF1 **fitOut = nullptr) {
    if (fitOut) *fitOut = nullptr;
    if (meanOut) *meanOut = 0;
    if (meanErrOut) *meanErrOut = 0;
    if (sigmaOut) *sigmaOut = 0;
    if (sigmaErrOut) *sigmaErrOut = 0;

    if (!h || h->GetEntries() < 10) {
        yieldErr = 0;
        return 0;
    }

    TF1* fitFunc = MakeMcCrystalBallMassFunction(*h, particle, nameTag);
    if (!fitFunc) {
        yieldErr = 0;
        return 0;
    }

    TFitResultPtr r = h->Fit(fitFunc, "SRQ");
    double yield = 0; yieldErr = 0;
    if (int(r) == 0 || int(r) == 2) {
        if (fitOut) *fitOut = (TF1*)fitFunc->Clone(Form("%s_display", fitFunc->GetName()));
        double mean = fitFunc->GetParameter(1);
        double sigma = fitFunc->GetParameter(2);
        if (meanOut) *meanOut = mean;
        if (meanErrOut) *meanErrOut = fitFunc->GetParError(1);
        if (sigmaOut) *sigmaOut = sigma;
        if (sigmaErrOut) *sigmaErrOut = fitFunc->GetParError(2);
        const auto counts = CountCbMassWindow(*h, mean, sigma, kNominalPeakWindowSigmas);
        yield = counts.first;
        yieldErr = counts.second;
        if (fitFile) {
            fitFile->cd();
            TCanvas *c = new TCanvas(Form("cCB_%s", nameTag.Data()), nameTag + "_CB", 800, 600);
            h->Draw(); fitFunc->Draw("same"); c->Write(); delete c;
        }
    }
    delete fitFunc;
    return yield;
}

// --- Gaussian Fit ---
double GetYieldFromFitGauss(TH1D* h, TString particle, double &yieldErr, TFile* fitFile, TString nameTag,
                            double *meanOut = nullptr, double *meanErrOut = nullptr,
                            double *sigmaOut = nullptr, double *sigmaErrOut = nullptr,
                            TF1 **fitOut = nullptr) {
    if (fitOut) *fitOut = nullptr;
    if (meanOut) *meanOut = 0;
    if (meanErrOut) *meanErrOut = 0;
    if (sigmaOut) *sigmaOut = 0;
    if (sigmaErrOut) *sigmaErrOut = 0;

    if (!h || h->GetEntries() < 10) {
        yieldErr = 0; return 0;
    }

    TF1 *fitFunc = nullptr;
    if (particle.Contains("Omega", TString::kIgnoreCase)) {
        fitFunc = new TF1(Form("fGaus_%s", nameTag.Data()), "gaus", 0.70, 0.86);
        fitFunc->SetParLimits(1, 0.75, 0.85);
        fitFunc->SetParLimits(2, 0.005, 0.05); // sigma
        fitFunc->SetParameters(h->GetMaximum(), 0.78, gAcceptanceEfficiencyMassSigmaSeed);
    } else if (particle.Contains("Phi", TString::kIgnoreCase)) {
        fitFunc = new TF1(Form("fGaus_%s", nameTag.Data()), "gaus", 0.92, 1.15);
        fitFunc->SetParLimits(1, 0.9, 1.1);
        fitFunc->SetParLimits(2, 0.005, 0.05); // sigma
        fitFunc->SetParameters(h->GetMaximum(), 1.02, gAcceptanceEfficiencyMassSigmaSeed);
    } else {
        yieldErr = 0; return 0;
    }

    TFitResultPtr r = h->Fit(fitFunc, "SRQ");
    double yield = 0; yieldErr = 0;
    if (int(r) == 0 || int(r) == 2) {
        if (fitOut) *fitOut = (TF1*)fitFunc->Clone(Form("%s_display", fitFunc->GetName()));
        double mean = fitFunc->GetParameter(1);
        double sigma = fitFunc->GetParameter(2);
        if (meanOut) *meanOut = mean;
        if (meanErrOut) *meanErrOut = fitFunc->GetParError(1);
        if (sigmaOut) *sigmaOut = sigma;
        if (sigmaErrOut) *sigmaErrOut = fitFunc->GetParError(2);
        int binLow = h->FindBin(mean - 3 * sigma);
        int binHigh = h->FindBin(mean + 3 * sigma);
        double sum = 0, sumErr2 = 0;
        for (int i = binLow; i <= binHigh; ++i) {
            sum += h->GetBinContent(i);
            double err = h->GetBinError(i);
            sumErr2 += err * err;
        }
        yield = sum; yieldErr = TMath::Sqrt(sumErr2);
        if (fitFile) {
            fitFile->cd();
            TCanvas *c = new TCanvas(Form("cGaus_%s", nameTag.Data()), nameTag + "_Gauss", 800, 600);
            h->Draw(); fitFunc->Draw("same"); c->Write(); delete c;
        }
    }
    delete fitFunc;
    return yield;
}

void CalculateRatio1D(TH1D* hNum, TH1D* hDen, const char* name, const char* title) {
    if (!hNum || !hDen) return;
    TH1D* hRatio = (TH1D*)hNum->Clone(name);
    hRatio->SetTitle(title); hRatio->Reset();
    for (int i = 1; i <= hNum->GetNbinsX(); ++i) {
        double num = hNum->GetBinContent(i); double den = hDen->GetBinContent(i);
        double numErr = hNum->GetBinError(i); double denErr = hDen->GetBinError(i);
        if (den > 0) {
            double ratio = num / den; if (ratio > 1.2) ratio = 1.0; 
            double err = (num <= den) ? TMath::Sqrt(ratio * (1.0 - ratio) / den) : ratio * TMath::Sqrt(TMath::Power(numErr/num, 2) + TMath::Power(denErr/den, 2));
            hRatio->SetBinContent(i, ratio); hRatio->SetBinError(i, err);
        }
    }
    hRatio->Write();
}

void WriteDoubleDifferentialEfficiencyMaps(TDirectory* topDirIn,
                                           TDirectory* particleOutputDir,
                                           TFile* fitFile,
                                           const TString& fitType,
                                           const TString& particle)
{
    if (!topDirIn || !particleOutputDir) return;
    const auto& yEdges = GetMaking1DRapidityEdges();
    if (yEdges.size() < 2) return;

    auto* outputDirectory = particleOutputDir->mkdir("doubleDifferential");
    if (!outputDirectory) return;
    const std::vector<std::pair<TString, const std::vector<double>*>> binnings = {
        {"fine", &GetMaking1DPtEdges()},
        {"coarse", &GetMaking1DDoubleDifferentialPtEdges()}};
    const std::vector<TString> categories = {"Generated_All", "Generated_Acc", "Reconstructed"};

    for (const auto& binning : binnings) {
        const TString& binningName = binning.first;
        const auto& ptEdges = *binning.second;
        if (ptEdges.size() < 2) continue;
        auto* generated = new TH2D(Form("hGenPtY_%s_%s", particle.Data(), binningName.Data()),
                                   "Generated yield;#it{p}_{T,#mu#mu} (GeV/#it{c});#it{y}_{#mu#mu}",
                                   ptEdges.size() - 1, ptEdges.data(),
                                   yEdges.size() - 1, yEdges.data());
        auto* accepted = new TH2D(Form("hAccPtY_%s_%s", particle.Data(), binningName.Data()),
                                  "Accepted yield;#it{p}_{T,#mu#mu} (GeV/#it{c});#it{y}_{#mu#mu}",
                                  ptEdges.size() - 1, ptEdges.data(),
                                  yEdges.size() - 1, yEdges.data());
        auto* reconstructed = new TH2D(Form("hRecPtY_%s_%s", particle.Data(), binningName.Data()),
                                       "Truth-matched reconstructed yield;#it{p}_{T,#mu#mu} (GeV/#it{c});#it{y}_{#mu#mu}",
                                       ptEdges.size() - 1, ptEdges.data(),
                                       yEdges.size() - 1, yEdges.data());
        generated->Sumw2();
        accepted->Sumw2();
        reconstructed->Sumw2();

        for (size_t iY = 0; iY + 1 < yEdges.size(); ++iY) {
            const TString yRange = Form("Y_%.4fto%.4f", yEdges[iY], yEdges[iY + 1]);
            for (size_t iPt = 0; iPt + 1 < ptEdges.size(); ++iPt) {
                const TString ptRange = Form("Pt_%.2fto%.2f", ptEdges[iPt], ptEdges[iPt + 1]);
                for (const auto& category : categories) {
                    const TString path = Form("%s/%s/rapiditySlices/%s/%s/SEPM",
                                              category.Data(), particle.Data(),
                                              yRange.Data(), ptRange.Data());
                    auto* mass = dynamic_cast<TH1D*>(topDirIn->Get(path));
                    if (!mass) continue;
                    double yield = 0.0;
                    double yieldError = 0.0;
                    if (category.BeginsWith("Generated")) {
                        yield = mass->IntegralAndError(1, mass->GetNbinsX(), yieldError);
                    } else if (fitType == "CB") {
                        yield = GetYieldFromFitCB(
                            mass, particle, yieldError, fitFile,
                            Form("%s_%s_%s_%s_%s_%s", topDirIn->GetName(), fitType.Data(),
                                 particle.Data(), binningName.Data(), yRange.Data(), ptRange.Data()));
                    } else {
                        yield = GetYieldFromFitGauss(
                            mass, particle, yieldError, fitFile,
                            Form("%s_%s_%s_%s_%s_%s", topDirIn->GetName(), fitType.Data(),
                                 particle.Data(), binningName.Data(), yRange.Data(), ptRange.Data()));
                    }
                    TH2D* target = category == "Generated_All" ? generated
                                   : category == "Generated_Acc" ? accepted
                                   : reconstructed;
                    target->SetBinContent(iPt + 1, iY + 1, yield);
                    target->SetBinError(iPt + 1, iY + 1, yieldError);
                }
            }
        }

        auto* acceptanceEfficiency = dynamic_cast<TH2D*>(
            reconstructed->Clone(Form("AccEffPtY_%s_%s", particle.Data(), binningName.Data())));
        acceptanceEfficiency->SetTitle("Acceptance #times efficiency;#it{p}_{T,#mu#mu} (GeV/#it{c});#it{y}_{#mu#mu}");
        acceptanceEfficiency->Reset("ICES");
        for (int iPt = 1; iPt <= generated->GetNbinsX(); ++iPt) {
            for (int iY = 1; iY <= generated->GetNbinsY(); ++iY) {
                const double denominator = generated->GetBinContent(iPt, iY);
                const double numerator = reconstructed->GetBinContent(iPt, iY);
                if (!(denominator > 0.0)) continue;
                const double ratio = numerator / denominator;
                const double numeratorError = reconstructed->GetBinError(iPt, iY);
                const double denominatorError = generated->GetBinError(iPt, iY);
                const double variance = numerator >= 0.0 && numerator <= denominator
                    ? ratio * (1.0 - ratio) / denominator
                    : std::pow(numeratorError / denominator, 2) +
                      std::pow(numerator * denominatorError / (denominator * denominator), 2);
                acceptanceEfficiency->SetBinContent(iPt, iY, ratio);
                acceptanceEfficiency->SetBinError(iPt, iY, std::sqrt(std::max(0.0, variance)));
            }
        }

        outputDirectory->cd();
        generated->Write();
        accepted->Write();
        reconstructed->Write();
        acceptanceEfficiency->Write();
        delete generated;
        delete accepted;
        delete reconstructed;
        delete acceptanceEfficiency;
    }
}

void ProcessAnalysisForTopDir(TDirectory* topDirIn, TDirectory* topDirOut, TFile* fileFits,
                              TString fitType, const std::vector<double>& pt_bin_edges,
                              bool comparePeakWindows) {
    std::vector<TString> particles = {"Omega", "Phi"};
    std::vector<TString> categories = {"Generated_All", "Generated_Acc", "Reconstructed"};
    const std::vector<double>& y_bin_edges = gAcceptanceEfficiencyRapidityEdges;

    for (const auto& particle : particles) {
        TDirectory *partDir = topDirOut->mkdir(Form("%s/%s", fitType.Data(), particle.Data()), "", true);
        partDir->cd();

        TH1D* hGenPt = new TH1D(Form("hGenPt_%s", particle.Data()), "Gen Pt", pt_bin_edges.size()-1, &pt_bin_edges[0]);
        TH1D* hAccPt = new TH1D(Form("hAccPt_%s", particle.Data()), "Acc Pt", pt_bin_edges.size()-1, &pt_bin_edges[0]);
        TH1D* hRecPt = new TH1D(Form("hRecPt_%s", particle.Data()), "Rec Pt", pt_bin_edges.size()-1, &pt_bin_edges[0]);
        std::array<std::unique_ptr<TH1D>, kAdditionalPeakWindowSigmas.size()> recoByWindow;
        if (comparePeakWindows) {
            for (std::size_t w = 0; w < recoByWindow.size(); ++w) {
                recoByWindow[w] = std::make_unique<TH1D>(
                    Form("hRecPt_%s_%dsigma", particle.Data(), kAdditionalPeakWindowSigmas[w]),
                    "Rec Pt", pt_bin_edges.size() - 1, pt_bin_edges.data());
                recoByWindow[w]->SetDirectory(nullptr);
            }
        }
        std::vector<double> fitPt, fitPtErr, fitMean, fitMeanErr, fitSigma, fitSigmaErr;

        for (size_t i = 0; i < pt_bin_edges.size() - 1; ++i) {
            TString ptRange = Form("Pt_%.2fto%.2f", pt_bin_edges[i], pt_bin_edges[i+1]);
            for (const auto& cat : categories) {
                TString path = Form("%s/%s/%s/SEPM", cat.Data(), particle.Data(), ptRange.Data());
                TH1D* hMass = (TH1D*)topDirIn->Get(path); if (!hMass) continue;
                double yield = 0, yieldErr = 0;
                if (cat.Contains("Generated")) yield = hMass->IntegralAndError(1, hMass->GetNbinsX(), yieldErr);
                else {
                    double mean = 0, meanErr = 0, sigma = 0, sigmaErr = 0;
                    if (fitType == "CB") yield = GetYieldFromFitCB(hMass, particle, yieldErr, fileFits, Form("%s_CB_%s_%s_%s", topDirIn->GetName(), particle.Data(), cat.Data(), ptRange.Data()), &mean, &meanErr, &sigma, &sigmaErr);
                    else if (fitType == "Gauss") yield = GetYieldFromFitGauss(hMass, particle, yieldErr, fileFits, Form("%s_Gauss_%s_%s_%s", topDirIn->GetName(), particle.Data(), cat.Data(), ptRange.Data()), &mean, &meanErr, &sigma, &sigmaErr);
                    if (cat == "Reconstructed" && yield > 0 && sigma > 0) {
                        if (comparePeakWindows) {
                            for (std::size_t w = 0; w < recoByWindow.size(); ++w) {
                                const auto counts = CountCbMassWindow(*hMass, mean, sigma, kAdditionalPeakWindowSigmas[w]);
                                recoByWindow[w]->SetBinContent(i + 1, counts.first);
                                recoByWindow[w]->SetBinError(i + 1, counts.second);
                            }
                        }
                        fitPt.push_back(0.5 * (pt_bin_edges[i] + pt_bin_edges[i+1]));
                        fitPtErr.push_back(0.5 * (pt_bin_edges[i+1] - pt_bin_edges[i]));
                        fitMean.push_back(mean);
                        fitMeanErr.push_back(meanErr);
                        fitSigma.push_back(sigma);
                        fitSigmaErr.push_back(sigmaErr);
                    }
                }
                if (cat == "Generated_All") { hGenPt->SetBinContent(i+1, yield); hGenPt->SetBinError(i+1, yieldErr); }
                else if (cat == "Generated_Acc") { hAccPt->SetBinContent(i+1, yield); hAccPt->SetBinError(i+1, yieldErr); }
                else if (cat == "Reconstructed") { hRecPt->SetBinContent(i+1, yield); hRecPt->SetBinError(i+1, yieldErr); }
            }
        }
        partDir->cd();
        hGenPt->Write(); hAccPt->Write(); hRecPt->Write();
        WriteFitParameterGraph(fitPt, fitPtErr, fitMean, fitMeanErr,
                               Form("MeanMass_%s_Pt", particle.Data()),
                               Form("%s mean mass vs p_{T} (%s)", particle.Data(), fitType.Data()),
                               "Mean mass (GeV/c^{2})",
                               particle == "Omega" ? kBlue : kRed);
        WriteFitParameterGraph(fitPt, fitPtErr, fitSigma, fitSigmaErr,
                               Form("MassWidth_%s_Pt", particle.Data()),
                               Form("%s mass width vs p_{T} (%s)", particle.Data(), fitType.Data()),
                               "#sigma (GeV/c^{2})",
                               particle == "Omega" ? kBlue : kRed);
        CalculateRatio1D(hAccPt, hGenPt, Form("Acceptance_%s_Pt", particle.Data()), "Acceptance vs Pt");
        CalculateRatio1D(hRecPt, hAccPt, Form("Efficiency_%s_Pt", particle.Data()), "Efficiency vs Pt");
        CalculateRatio1D(hRecPt, hGenPt, Form("AccEff_%s_Pt", particle.Data()), "Acc*Eff vs Pt");
        if (comparePeakWindows) {
            for (std::size_t w = 0; w < recoByWindow.size(); ++w) {
                auto* window = partDir->mkdir(Form("mass_windows/%dsigma", kAdditionalPeakWindowSigmas[w]), "", true);
                if (!window) continue;
                window->cd();
                recoByWindow[w]->Write(hRecPt->GetName());
                CalculateRatio1D(recoByWindow[w].get(), hGenPt, Form("AccEff_%s_Pt", particle.Data()), "Acc*Eff vs Pt");
            }
            partDir->cd();
        }
        if (!y_bin_edges.empty()) {
            TH1D* hGenY = new TH1D(Form("hGenY_%s", particle.Data()), "Gen Y", y_bin_edges.size()-1, &y_bin_edges[0]);
            TH1D* hAccY = new TH1D(Form("hAccY_%s", particle.Data()), "Acc Y", y_bin_edges.size()-1, &y_bin_edges[0]);
            TH1D* hRecY = new TH1D(Form("hRecY_%s", particle.Data()), "Rec Y", y_bin_edges.size()-1, &y_bin_edges[0]);
            for (size_t i = 0; i < y_bin_edges.size() - 1; ++i) {
                TString yRange = Form("Y_%.2fto%.2f", y_bin_edges[i], y_bin_edges[i+1]);
                for (const auto& cat : categories) {
                    TString path = Form("%s/%s/%s/SEPM", cat.Data(), particle.Data(), yRange.Data());
                    TH1D* hMass = (TH1D*)topDirIn->Get(path); if (!hMass) continue;
                    double yield = 0, yieldErr = 0;
                    if (cat.Contains("Generated")) yield = hMass->IntegralAndError(1, hMass->GetNbinsX(), yieldErr);
                    else {
                        if (fitType == "CB") yield = GetYieldFromFitCB(hMass, particle, yieldErr, fileFits, Form("%s_CB_%s_%s_%s", topDirIn->GetName(), particle.Data(), cat.Data(), yRange.Data()));
                        else if (fitType == "Gauss") yield = GetYieldFromFitGauss(hMass, particle, yieldErr, fileFits, Form("%s_Gauss_%s_%s_%s", topDirIn->GetName(), particle.Data(), cat.Data(), yRange.Data()));
                    }
                    if (cat == "Generated_All") { hGenY->SetBinContent(i+1, yield); hGenY->SetBinError(i+1, yieldErr); }
                    else if (cat == "Generated_Acc") { hAccY->SetBinContent(i+1, yield); hAccY->SetBinError(i+1, yieldErr); }
                    else if (cat == "Reconstructed") { hRecY->SetBinContent(i+1, yield); hRecY->SetBinError(i+1, yieldErr); }
                }
            }
            partDir->cd();
            hGenY->Write(); hAccY->Write(); hRecY->Write();
            CalculateRatio1D(hAccY, hGenY, Form("Acceptance_%s_Y", particle.Data()), "Acceptance vs Y");
            CalculateRatio1D(hRecY, hAccY, Form("Efficiency_%s_Y", particle.Data()), "Efficiency vs Y");
            CalculateRatio1D(hRecY, hGenY, Form("AccEff_%s_Y", particle.Data()), "Acc*Eff vs Y");
            WriteDoubleDifferentialEfficiencyMaps(topDirIn, partDir, fileFits, fitType, particle);
        }

        // --- Integrated (0-10 GeV) ---
        double genAll = hGenPt->Integral();
        double accAll = hAccPt->Integral();
        double recAll = hRecPt->Integral();
        if (genAll > 0 && accAll > 0) {
            double acc = accAll / genAll;
            double eff = recAll / accAll;
            double acceff = recAll / genAll;
            std::cout << "    [Acc/Eff 0-10 GeV] " << particle << " (" << fitType << "): "
                      << "Acc=" << acc << ", Eff=" << eff << ", Acc*Eff=" << acceff << std::endl;
        }
    }
}

void WriteAllPtOmegaPhiFitCanvas(TDirectory* topDirIn, TFile* fileFits, const TString& fitType) {
    const TString ptRange = "Pt_0.00to10.00";
    TH1D* hOmega = (TH1D*)topDirIn->Get(Form("Reconstructed/Omega/%s/SEPM", ptRange.Data()));
    TH1D* hPhi = (TH1D*)topDirIn->Get(Form("Reconstructed/Phi/%s/SEPM", ptRange.Data()));
    if (!hOmega || !hPhi) {
        std::cerr << "Missing reconstructed all-pT omega/phi mass histogram in " << topDirIn->GetName() << std::endl;
        return;
    }

    TH1D* hOmegaFit = (TH1D*)hOmega->Clone(Form("hOmegaAllPtFit_%s", fitType.Data()));
    TH1D* hPhiFit = (TH1D*)hPhi->Clone(Form("hPhiAllPtFit_%s", fitType.Data()));
    hOmegaFit->SetDirectory(nullptr);
    hPhiFit->SetDirectory(nullptr);
    TF1 *fOmega = nullptr, *fPhi = nullptr;
    double yieldErr = 0;
    const TString omegaTag = Form("%s_%s_Omega_Reconstructed_%s", topDirIn->GetName(), fitType.Data(), ptRange.Data());
    const TString phiTag = Form("%s_%s_Phi_Reconstructed_%s", topDirIn->GetName(), fitType.Data(), ptRange.Data());
    if (fitType == "CB") {
        GetYieldFromFitCB(hOmegaFit, "Omega", yieldErr, fileFits, omegaTag, nullptr, nullptr, nullptr, nullptr, &fOmega);
        GetYieldFromFitCB(hPhiFit, "Phi", yieldErr, fileFits, phiTag, nullptr, nullptr, nullptr, nullptr, &fPhi);
    } else {
        GetYieldFromFitGauss(hOmegaFit, "Omega", yieldErr, fileFits, omegaTag, nullptr, nullptr, nullptr, nullptr, &fOmega);
        GetYieldFromFitGauss(hPhiFit, "Phi", yieldErr, fileFits, phiTag, nullptr, nullptr, nullptr, nullptr, &fPhi);
    }
    delete hOmegaFit;
    delete hPhiFit;
    if (!fOmega || !fPhi) {
        std::cerr << "All-pT omega/phi " << fitType << " fit unavailable in " << topDirIn->GetName() << std::endl;
        delete fOmega;
        delete fPhi;
        return;
    }

    TH1D* hOmegaDraw = (TH1D*)hOmega->Clone(Form("hOmegaAllPtDraw_%s", fitType.Data()));
    TH1D* hPhiDraw = (TH1D*)hPhi->Clone(Form("hPhiAllPtDraw_%s", fitType.Data()));
    hOmegaDraw->SetDirectory(nullptr);
    hPhiDraw->SetDirectory(nullptr);
    SetPlotStyle(hOmegaDraw, kBlue+1, kFullCircle, 0.7, "#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
    SetPlotStyle(hPhiDraw, kRed+1, kFullSquare, 0.7, "#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
    hOmegaDraw->GetYaxis()->SetTitle("Counts");
    hOmegaDraw->GetXaxis()->SetRangeUser(0.65, 1.20);
    hOmegaDraw->SetMaximum(1.2 * std::max(hOmegaDraw->GetMaximum(), hPhiDraw->GetMaximum()));
    fOmega->SetLineColor(kBlue+1);
    fPhi->SetLineColor(kRed+1);
    fOmega->SetLineWidth(2);
    fPhi->SetLineWidth(2);

    fileFits->cd();
    TCanvas* canvas = new TCanvas(Form("c_%s_%s_Reconstructed_PtAll_OmegaPhi", topDirIn->GetName(), fitType.Data()),
                                  Form("#omega and #phi peak fits, 0 < #it{p}_{T} < 10 GeV/#it{c} (%s)", fitType.Data()), 900, 650);
    hOmegaDraw->Draw("E P");
    hPhiDraw->Draw("E P SAME");
    fOmega->Draw("SAME");
    fPhi->Draw("SAME");
    TLegend* legend = new TLegend(0.60, 0.67, 0.88, 0.88);
    legend->SetHeader("0 < #it{p}_{T} < 10 GeV/#it{c}");
    legend->AddEntry(hOmegaDraw, "#omega reconstructed", "pe");
    legend->AddEntry(fOmega, Form("#omega %s fit", fitType.Data()), "l");
    legend->AddEntry(hPhiDraw, "#phi reconstructed", "pe");
    legend->AddEntry(fPhi, Form("#phi %s fit", fitType.Data()), "l");
    legend->Draw();
    canvas->Write();
    delete canvas;
    delete legend;
    delete hOmegaDraw;
    delete hPhiDraw;
    delete fOmega;
    delete fPhi;
}

void CalAcceptance_Efficiency(bool comparePeakWindows, const std::vector<double>& ptEdges) {
    gStyle->SetOptFit(1111); gStyle->SetOptTitle(0); gStyle->SetPadLeftMargin(0.15); gStyle->SetPadBottomMargin(0.12);
    TFile *fileIn = new TFile("Made1Dhist_mc.root", "READ"); if (!fileIn || fileIn->IsZombie()) return;
    TFile *fileOut = new TFile("AcceptanceEfficiency_Both.root", "RECREATE");
    TFile *fileFits = new TFile("AcceptanceEfficiency_Fits_Both.root", "RECREATE");

    TIter nextKey(fileIn->GetListOfKeys());
    TKey *key;
    while ((key = (TKey*)nextKey())) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;
        TString topDirName = key->GetName();
        if (!topDirName.BeginsWith("dimuon-mc")) continue;
        TDirectory *topDirIn = (TDirectory*)fileIn->Get(topDirName);
        TDirectory *topDirOut = fileOut->mkdir(topDirName);
        std::cout << "Calculating Efficiency for Top Directory: " << topDirName << std::endl;
        ProcessAnalysisForTopDir(topDirIn, topDirOut, fileFits, "CB", ptEdges, comparePeakWindows);
        ProcessAnalysisForTopDir(topDirIn, topDirOut, fileFits, "Gauss", ptEdges, false);
        WriteAllPtOmegaPhiFitCanvas(topDirIn, fileFits, "CB");
        WriteAllPtOmegaPhiFitCanvas(topDirIn, fileFits, "Gauss");
    }
    fileOut->Close(); fileFits->Close(); fileIn->Close();
    std::cout << "Acceptance and Efficiency calculation finished." << std::endl;
}

void CalAcceptance_Efficiency(bool comparePeakWindows)
{
    const std::vector<double> defaultPtEdges = {
        0, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5,
        6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0};
    CalAcceptance_Efficiency(comparePeakWindows, defaultPtEdges);
}

void CalAcceptance_Efficiency()
{
    CalAcceptance_Efficiency(false);
}

void CalAcceptance_Efficiency_noMFT()
{
    const double defaultSigmaSeed = gAcceptanceEfficiencyMassSigmaSeed;
    // MCH-MID track mass-resolution hypothesis for both omega and phi fits.
    gAcceptanceEfficiencyMassSigmaSeed = 0.030;
    CalAcceptance_Efficiency();
    gAcceptanceEfficiencyMassSigmaSeed = defaultSigmaSeed;
}
