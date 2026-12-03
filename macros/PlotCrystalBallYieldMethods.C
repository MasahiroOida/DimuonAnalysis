#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

#include "../include/CrystalBallIntegralYield.h"

namespace CrystalBallYieldComparison
{
constexpr char kWindowToyYieldFile[] = "Yield_Results_CrystalBall_MassWindowToy.root";
constexpr char kYieldComparisonFile[] = "Yield_Results_CrystalBall_MethodComparison_StatErrors.root";
constexpr char kPtAxisTitle[] = "#it{p}_{T,#mu#mu} (GeV/#it{c})";
constexpr char kStatErrorAxisTitle[] = "#sigma_{stat}(raw yield)";

struct SpectrumLimits {
    double ptMin = std::numeric_limits<double>::infinity();
    double ptMax = -ptMin;
    double yieldMin = 0.0;
    double yieldMax = 0.0;
};

inline void FillSpectrum(TDirectory& selection, const char* particle, TGraphErrors& spectrum,
                         SpectrumLimits& limits)
{
    TIter next(selection.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (key != selection.GetKey(key->GetName())) continue;
        auto* bin = selection.GetDirectory(key->GetName());
        if (!bin) continue;
        const auto* ptMin = bin->Get<TParameter<double>>("ptmin");
        const auto* ptMax = bin->Get<TParameter<double>>("ptmax");
        if (!ptMin || !ptMax) continue;
        const double low = ptMin->GetVal();
        const double high = ptMax->GetVal();
        // The data projection names differential bins with two decimals and the integrated bin with one.
        if (!std::isfinite(low) || !std::isfinite(high) || high <= low ||
            TString(key->GetName()) != Form("Pt_%.2fto%.2f", low, high)) continue;
        const auto* yield = bin->Get<TParameter<double>>(Form("%s_yield", particle));
        const auto* uncertainty = bin->Get<TParameter<double>>(Form("%s_yield_err", particle));
        if (!yield || !uncertainty || !std::isfinite(yield->GetVal()) ||
            !std::isfinite(uncertainty->GetVal()) || uncertainty->GetVal() < 0.0) continue;

        const int point = spectrum.GetN();
        spectrum.SetPoint(point, 0.5 * (low + high), yield->GetVal());
        spectrum.SetPointError(point, 0.5 * (high - low), uncertainty->GetVal());
        limits.ptMin = std::min(limits.ptMin, low);
        limits.ptMax = std::max(limits.ptMax, high);
        limits.yieldMin = std::min(limits.yieldMin, yield->GetVal() - uncertainty->GetVal());
        limits.yieldMax = std::max(limits.yieldMax, yield->GetVal() + uncertainty->GetVal());
    }
}

inline double SetStatErrorPoints(const TGraphErrors& spectrum, TGraphErrors& errors)
{
    double maximum = 0.0;
    for (int i = 0; i < spectrum.GetN(); ++i) {
        const double uncertainty = spectrum.GetErrorY(i);
        errors.SetPoint(i, spectrum.GetPointX(i), uncertainty);
        errors.SetPointError(i, spectrum.GetErrorX(i), 0.0);
        maximum = std::max(maximum, uncertainty);
    }
    return maximum;
}

inline bool WriteSpectrumOverlay(TDirectory& window, TDirectory& integral, TDirectory& output,
                                 const char* particle, const char* particleLabel, int windowSigmas,
                                 const TString& integralLabel)
{
    SpectrumLimits limits;
    TGraphErrors windowSpectrum, integralSpectrum;
    windowSpectrum.SetName("window_toy_yield_ptspectrum");
    integralSpectrum.SetName("integral_yield_ptspectrum");
    for (auto* graph : {&windowSpectrum, &integralSpectrum}) {
        graph->SetTitle(Form("%s raw yield;%s;Raw yield per #it{p}_{T} bin", particleLabel, kPtAxisTitle));
        graph->SetMarkerSize(1.05);
        graph->SetLineWidth(2);
    }
    windowSpectrum.SetMarkerStyle(kFullCircle);
    windowSpectrum.SetMarkerColor(kBlack);
    windowSpectrum.SetLineColor(kBlack);
    integralSpectrum.SetMarkerStyle(kFullSquare);
    integralSpectrum.SetMarkerColor(kBlue + 1);
    integralSpectrum.SetLineColor(kBlue + 1);
    FillSpectrum(window, particle, windowSpectrum, limits);
    FillSpectrum(integral, particle, integralSpectrum, limits);
    if (windowSpectrum.GetN() == 0 && integralSpectrum.GetN() == 0) return false;

    TDirectory::TContext context(&output);
    if (windowSpectrum.GetN() > 0) windowSpectrum.Write();
    if (integralSpectrum.GetN() > 0) integralSpectrum.Write();
    if (windowSpectrum.GetN() == 0 || integralSpectrum.GetN() == 0) {
        std::cerr << "A yield-method spectrum is missing in " << window.GetPath() << "/" << particle << '\n';
        return false;
    }

    TGraphErrors windowErrors(windowSpectrum), integralErrors(integralSpectrum);
    windowErrors.SetName("window_toy_yield_stat_error_ptspectrum");
    integralErrors.SetName("integral_yield_stat_error_ptspectrum");
    const double windowMax = SetStatErrorPoints(windowSpectrum, windowErrors);
    const double integralMax = SetStatErrorPoints(integralSpectrum, integralErrors);
    for (auto* graph : {&windowErrors, &integralErrors}) {
        graph->SetTitle(Form("%s statistical error;%s;%s", particleLabel, kPtAxisTitle, kStatErrorAxisTitle));
        if (graph->Write() <= 0) return false;
    }

    const TString canvasName = Form("c_%s_%s_yield_methods", window.GetName(), particle);
    TCanvas canvas(canvasName, canvasName, 950, 880);
    TPad yieldPad("yield_pad", "", 0.0, 0.33, 1.0, 1.0);
    TPad errorsPad("stat_errors_pad", "", 0.0, 0.0, 1.0, 0.33);
    yieldPad.SetMargin(0.15, 0.05, 0.025, 0.05);
    errorsPad.SetMargin(0.15, 0.05, 0.26, 0.03);
    for (auto* pad : {&yieldPad, &errorsPad}) {
        pad->SetFrameLineColor(kBlack);
        pad->SetTicks(1, 1);
        pad->SetGrid(0, 0);
        pad->Draw();
    }
    yieldPad.cd();
    const double span = std::max(1.0, limits.yieldMax - limits.yieldMin);
    auto* frame = yieldPad.DrawFrame(limits.ptMin, limits.yieldMin - 0.05 * span,
                                     limits.ptMax, limits.yieldMax + 0.42 * span);
    frame->GetXaxis()->SetNdivisions(510);
    frame->GetXaxis()->SetLabelSize(0.0);
    frame->GetYaxis()->SetTitle("Raw yield per #it{p}_{T} bin");
    frame->GetYaxis()->SetTitleSize(0.050);
    frame->GetYaxis()->SetLabelSize(0.042);
    frame->GetYaxis()->SetNdivisions(510);
    frame->GetYaxis()->SetTitleOffset(1.28);
    windowSpectrum.Draw("PZ SAME");
    integralSpectrum.Draw("PZ SAME");

    TLegend legend(0.57, 0.75, 0.93, 0.92);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.033);
    legend.AddEntry(&windowSpectrum, Form("Window count (#mu #pm %d#sigma)", windowSigmas), "lep");
    legend.AddEntry(&integralSpectrum, integralLabel, "lep");
    legend.Draw();

    TString selectionName = window.GetName();
    if (selectionName == "dimuon") selectionName = "TTCA=true";
    if (selectionName == "dimuon_falseTTCA" || selectionName == "dimuon_TTCAfalse") selectionName = "TTCA=false";
    if (selectionName == "dimuon_Norm_N_TTCA" || selectionName == "dimuon_TTCAtrue_weight") selectionName = "TTCA=true_weight";
    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.038);
    label.DrawLatex(0.18, 0.90, Form("%s, pp, #sqrt{#it{s}} = 13.6 TeV", particleLabel));
    label.DrawLatex(0.18, 0.85, "TrackType: MFT-MCH-MID");
    label.DrawLatex(0.18, 0.80, selectionName);
    errorsPad.cd();
    const double maximum = std::max({1.0, windowMax, integralMax});
    auto* errorFrame = errorsPad.DrawFrame(limits.ptMin, -0.035 * maximum, limits.ptMax, 1.18 * maximum);
    errorFrame->GetXaxis()->SetTitle(kPtAxisTitle);
    errorFrame->GetXaxis()->SetTitleSize(0.102);
    errorFrame->GetXaxis()->SetLabelSize(0.085);
    errorFrame->GetXaxis()->SetNdivisions(510);
    errorFrame->GetYaxis()->SetTitle(kStatErrorAxisTitle);
    errorFrame->GetYaxis()->SetTitleSize(0.090);
    errorFrame->GetYaxis()->SetLabelSize(0.075);
    errorFrame->GetYaxis()->SetTitleOffset(0.70);
    errorFrame->GetYaxis()->SetNdivisions(505);
    windowErrors.Draw("PZ SAME");
    integralErrors.Draw("PZ SAME");
    yieldPad.RedrawAxis();
    errorsPad.RedrawAxis();
    return canvas.Write("yield_methods_canvas") > 0;
}

inline int WriteYieldSpectra(TFile& window, TFile& integral, TFile& output)
{
    const auto* windowSigmas = window.Get<TParameter<int>>("massWindowSigmas");
    const auto* integralSigmas = integral.Get<TParameter<int>>("fixedIntegralWindowSigmas");
    const auto* massMin = integral.Get<TParameter<double>>("integralMassMin");
    const auto* massMax = integral.Get<TParameter<double>>("integralMassMax");
    if (!windowSigmas || (!integralSigmas && (!massMin || !massMax))) {
        std::cerr << "Missing signal mass-range metadata for yield-method comparison\n";
        return 0;
    }
    const TString integralLabel = integralSigmas
        ? Form("Fit integral (fixed #mu #pm %d#sigma bins)", integralSigmas->GetVal())
        : Form("Fit integral (%.2f-%.2f GeV/#it{c}^{2})", massMin->GetVal(), massMax->GetVal());
    auto* spectra = output.mkdir("pt_spectra");
    if (!spectra) return 0;
    int overlays = 0;
    TIter next(window.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (key != window.GetKey(key->GetName())) continue;
        auto* windowSelection = window.GetDirectory(key->GetName());
        auto* integralSelection = integral.GetDirectory(key->GetName());
        if (!windowSelection || !integralSelection) continue;
        auto* selection = spectra->mkdir(key->GetName());
        if (!selection) continue;
        for (const char* particle : {"omega", "phi"}) {
            const char* label = TString(particle) == "omega" ? "#omega" : "#phi";
            auto* meson = selection->mkdir(particle);
            if (meson && WriteSpectrumOverlay(*windowSelection, *integralSelection, *meson,
                                              particle, label, windowSigmas->GetVal(),
                                              integralLabel)) ++overlays;
        }
    }
    return overlays;
}
} // namespace CrystalBallYieldComparison

void PlotCrystalBallYieldMethods()
{
    using namespace CrystalBallYieldComparison;
    const TString resultDir = TString(kIntegralCorrectedYieldDirectory) + "/";
    TFile window(resultDir + kWindowToyYieldFile, "READ");
    TFile integral(resultDir + kIntegralYieldFitFile, "READ");
    if (window.IsZombie() || integral.IsZombie()) return;
    TFile output(resultDir + kYieldComparisonFile, "NEW");
    if (output.IsZombie()) return;
    const int overlays = WriteYieldSpectra(window, integral, output);
    output.Close();
    if (overlays == 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "No usable yield-method comparison was saved\n";
        return;
    }
    std::cout << "Wrote " << overlays << " yield-method overlays to " << resultDir << kYieldComparisonFile << '\n';
}
