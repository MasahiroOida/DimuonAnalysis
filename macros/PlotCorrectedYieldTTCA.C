#include <TAxis.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>

#include "../include/CrystalBallIntegralYield.h"

namespace
{
constexpr char kTTCAOutputFile[] = "CorrectedYield_CB_Integral_TTCA_PtBinWidth.root";
constexpr char kPtTitle[] = "#it{p}_{T,#mu#mu} (GeV/#it{c})";
constexpr char kCollisionLabel[] = "pp, #sqrt{#it{s}} = 13.6 TeV";
constexpr char kTrackLabel[] = "TrackType: MFT-MCH-MID";
constexpr double kPtMatchTolerance = 1.e-6; // GeV/c
constexpr double kPtAxisMin = 0.0;
constexpr double kPtAxisMax = 10.0;
constexpr double kMinDisplayedPtBinEdge = 0.7; // GeV/c

struct TTCASelection {
    const char* label;
    Color_t color;
    Style_t marker;
};

constexpr std::array<TTCASelection, 3> kSelections = {{
    {"true", kBlue + 1, kFullSquare},
    {"false", kRed + 1, kFullDiamond},
    {"true_weight", kBlack, kFullCircle},
}};
using TTCASelectionDirectories = std::array<const char*, kSelections.size()>;
constexpr TTCASelectionDirectories kSelectionDirectories2023 = {
    "dimuon", "dimuon_falseTTCA", "dimuon_Norm_N_TTCA"};
constexpr TTCASelectionDirectories kSelectionDirectories2026 = {
    "dimuon", "dimuon_TTCAfalse", "dimuon_TTCAtrue_weight"};
constexpr std::size_t kReference = 2;

void StyleTTCAPlotGraph(TGraphErrors& graph, const TTCASelection& selection)
{
    graph.SetMarkerStyle(selection.marker);
    graph.SetMarkerColor(selection.color);
    graph.SetMarkerSize(1.1);
    graph.SetLineColor(selection.color);
    graph.SetLineWidth(2);
}

bool IsDisplayedTTCAptBin(double center, double halfWidth)
{
    return center - halfWidth >= kMinDisplayedPtBinEdge - kPtMatchTolerance;
}

bool DrawCorrectedYieldTTCA(TFile& input, TDirectory& output,
                            const TTCASelectionDirectories& selectionDirectories, const char* particle,
                            const char* particleLabel, const char* quantity, const char* yTitle,
                            const TString& massLabel)
{
    std::array<const TGraphErrors*, kSelections.size()> source{};
    std::array<TGraphErrors, kSelections.size()> upper;
    std::array<TGraphErrors, kReference> ratios;
    std::array<TGraphErrors, kReference> displayedRatios;
    double yMax = 0.0;

    for (std::size_t state = 0; state < kSelections.size(); ++state) {
        const auto& selection = kSelections[state];
        const TString path = Form("%s/%s/%s", selectionDirectories[state], particle, quantity);
        source[state] = input.Get<TGraphErrors>(path);
        if (!source[state] || source[state]->GetN() == 0) {
            std::cerr << "Missing corrected-yield graph " << path << '\n';
            return false;
        }
        upper[state].SetName(Form("ttca_%s", selection.label));
        StyleTTCAPlotGraph(upper[state], selection);
        for (int i = 0; i < source[state]->GetN(); ++i) {
            double x = 0.0, y = 0.0;
            source[state]->GetPoint(i, x, y);
            const double halfWidth = source[state]->GetErrorX(i);
            const double error = source[state]->GetErrorY(i);
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(halfWidth) ||
                !std::isfinite(error) || !IsDisplayedTTCAptBin(x, halfWidth)) continue;
            const int point = upper[state].GetN();
            upper[state].SetPoint(point, x, y);
            upper[state].SetPointError(point, halfWidth, error);
            yMax = std::max(yMax, y + error);
        }
        if (upper[state].GetN() == 0) return false;
    }

    const auto& reference = *source[kReference];
    double ratioMin = 1.0, ratioMax = 1.0;
    for (std::size_t state = 0; state < kReference; ++state) {
        const auto& numerator = *source[state];
        auto& ratio = ratios[state];
        ratio.SetName(Form("ttca_%s_over_true_weight", kSelections[state].label));
        StyleTTCAPlotGraph(ratio, kSelections[state]);
        for (int i = 0; i < numerator.GetN(); ++i) {
            double x = 0.0, yield = 0.0;
            numerator.GetPoint(i, x, yield);
            const double halfWidth = numerator.GetErrorX(i);
            if (!std::isfinite(x) || !std::isfinite(halfWidth)) continue;
            for (int j = 0; j < reference.GetN(); ++j) {
                double refX = 0.0, refYield = 0.0;
                reference.GetPoint(j, refX, refYield);
                const double refHalfWidth = reference.GetErrorX(j);
                if (!std::isfinite(refX) || !std::isfinite(refHalfWidth) ||
                    std::abs(x - refX) > kPtMatchTolerance ||
                    std::abs(halfWidth - refHalfWidth) > kPtMatchTolerance ||
                    !std::isfinite(refYield) || refYield <= 0.0) continue;

                const double value = yield / refYield;
                // State-to-state covariance is unavailable in the saved spectra.
                const double error = std::hypot(numerator.GetErrorY(i) / refYield,
                                                value * reference.GetErrorY(j) / refYield);
                if (!std::isfinite(value) || !std::isfinite(error)) break;
                const int point = ratio.GetN();
                ratio.SetPoint(point, x, value);
                ratio.SetPointError(point, halfWidth, error);
                break;
            }
        }
        if (ratio.GetN() == 0) {
            std::cerr << "No common pT bins with true_weight for " << particle << "/"
                      << quantity << " (TTCA=" << kSelections[state].label << ")\n";
            return false;
        }
        auto& displayed = displayedRatios[state];
        displayed = ratio;
        for (int i = displayed.GetN() - 1; i >= 0; --i) {
            double x = 0.0, value = 0.0;
            displayed.GetPoint(i, x, value);
            if (!IsDisplayedTTCAptBin(x, displayed.GetErrorX(i))) {
                displayed.RemovePoint(i);
                continue;
            }
            const double error = displayed.GetErrorY(i);
            ratioMin = std::min(ratioMin, value - error);
            ratioMax = std::max(ratioMax, value + error);
        }
    }

    if (yMax <= 0.0) return false;
    TDirectory::TContext context(&output);
    const TString canvasName = Form("c_%s_%s_TTCA", particle, quantity);
    TCanvas canvas(canvasName, canvasName, 920, 880);
    TPad top("yield_pad", "", 0.0, 0.33, 1.0, 1.0);
    TPad bottom("ratio_pad", "", 0.0, 0.0, 1.0, 0.33);
    for (auto* pad : {&top, &bottom}) {
        pad->SetLeftMargin(0.15);
        pad->SetRightMargin(0.055);
        pad->SetTicks(1, 1);
        pad->SetGrid(0, 0);
        pad->SetFrameLineColor(kBlack);
        pad->SetFrameLineWidth(1);
        pad->Draw();
    }
    top.SetTopMargin(0.045);
    top.SetBottomMargin(0.025);
    bottom.SetTopMargin(0.027);
    bottom.SetBottomMargin(0.26);

    top.cd();
    auto* upperFrame = top.DrawFrame(kPtAxisMin, 0.0, kPtAxisMax, 1.55 * yMax);
    upperFrame->GetXaxis()->SetNdivisions(510);
    upperFrame->GetXaxis()->SetLabelSize(0.0);
    auto* upperAxis = upperFrame->GetYaxis();
    upperAxis->SetTitle(yTitle);
    upperAxis->SetTitleSize(0.055);
    upperAxis->SetLabelSize(0.046);
    for (auto& graph : upper) graph.Draw("PZ SAME");

    TLatex annotation;
    annotation.SetNDC();
    annotation.SetTextFont(42);
    annotation.SetTextSize(0.041);
    annotation.DrawLatex(0.19, 0.91, Form("%s, %s", particleLabel, kCollisionLabel));
    annotation.DrawLatex(0.19, 0.855, kTrackLabel);
    annotation.DrawLatex(0.19, 0.80, massLabel);
    annotation.DrawLatex(0.19, 0.745, Form("Shown bins: #it{p}_{T,#mu#mu} #geq %.2f GeV/#it{c}", kMinDisplayedPtBinEdge));

    TLegend legend(0.64, 0.75, 0.92, 0.94);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.043);
    for (std::size_t state = 0; state < kSelections.size(); ++state) {
        legend.AddEntry(&upper[state], Form("TTCA=%s", kSelections[state].label), "p");
    }
    legend.Draw();

    bottom.cd();
    const double padding = 0.12 * std::max(0.10, ratioMax - ratioMin);
    auto* ratioFrame = bottom.DrawFrame(kPtAxisMin, ratioMin - padding, kPtAxisMax, ratioMax + padding);
    auto* xAxis = ratioFrame->GetXaxis();
    xAxis->SetTitle(kPtTitle);
    xAxis->SetTitleSize(0.105);
    xAxis->SetLabelSize(0.087);
    xAxis->SetNdivisions(510);
    xAxis->SetTitleOffset(1.05);
    auto* ratioAxis = ratioFrame->GetYaxis();
    ratioAxis->SetTitle("Yield / true_weight");
    ratioAxis->SetTitleSize(0.09);
    ratioAxis->SetLabelSize(0.078);
    ratioAxis->SetTitleOffset(0.70);
    ratioAxis->SetNdivisions(505);
    TLine unity(kPtAxisMin, 1.0, kPtAxisMax, 1.0);
    unity.SetLineColor(kGray + 2);
    unity.Draw();
    for (auto& ratio : displayedRatios) {
        if (ratio.GetN() > 0) ratio.Draw("PZ SAME");
    }
    for (auto& ratio : ratios) {
        if (ratio.Write() <= 0) return false;
    }
    top.RedrawAxis();
    bottom.RedrawAxis();
    canvas.Modified();
    canvas.Update();
    return canvas.Write() > 0;
}
} // namespace

int WriteCorrectedYieldTTCA(const char* directory)
{
    const TString inputFile = TString(directory) + "/" + kIntegralCorrectedYieldFile;
    const TString outputFile = TString(directory) + "/" + kTTCAOutputFile;
    TFile input(inputFile, "READ");
    if (input.IsZombie()) return 1;
    const auto hasSelections = [&input](const TTCASelectionDirectories& names) {
        return std::all_of(names.begin(), names.end(), [&input](const char* name) {
            return input.GetDirectory(name) != nullptr;
        });
    };
    const TTCASelectionDirectories* selectionDirectories = nullptr;
    for (const auto* names : {&kSelectionDirectories2023, &kSelectionDirectories2026}) {
        if (hasSelections(*names)) {
            selectionDirectories = names;
            break;
        }
    }
    if (!selectionDirectories) {
        std::cerr << "Missing a complete set of TTCA selections in " << inputFile << '\n';
        return 1;
    }
    const auto* massMin = input.Get<TParameter<double>>("reconstructedMassMin");
    const auto* massMax = input.Get<TParameter<double>>("reconstructedMassMax");
    if (!massMin || !massMax) {
        std::cerr << "Missing reconstructed mass limits in " << inputFile << '\n';
        return 1;
    }
    const TString massLabel = Form("%.2f < #it{m}_{#mu#mu} < %.2f GeV/#it{c}^{2}",
                                   massMin->GetVal(), massMax->GetVal());
    TFile output(outputFile, "NEW");
    if (output.IsZombie()) return 1;
    TNamed("ttcaReferenceSelection", (*selectionDirectories)[kReference]).Write();
    TNamed("ratioStatisticalUncertainty", "Propagated from the graph errors with zero covariance between TTCA states").Write();

    int written = 0;
    for (const char* particle : {"Omega", "Phi"}) {
        const char* particleLabel = TString(particle) == "Omega" ? "#omega #rightarrow #mu^{+}#mu^{-}"
                                                                : "#phi #rightarrow #mu^{+}#mu^{-}";
        auto* particleDir = output.mkdir(particle);
        if (!particleDir) continue;
        for (const char* quantity : {"corrected_yield_per_bin", "corrected_yield_density"}) {
            auto* plotDir = particleDir->mkdir(quantity);
            if (!plotDir) continue;
            const char* yTitle = TString(quantity) == "corrected_yield_per_bin"
                ? "#it{N}_{corr}/#it{N}_{ev}"
                : "(1/#it{N}_{ev}) d#it{N}_{corr}/d#it{p}_{T} ((GeV/#it{c})^{-1})";
            if (DrawCorrectedYieldTTCA(input, *plotDir, *selectionDirectories,
                                       particle, particleLabel, quantity, yTitle, massLabel)) ++written;
        }
    }
    output.Close();
    if (written != 4 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "Incomplete TTCA comparison in " << outputFile << '\n';
        return 1;
    }
    std::cout << "Wrote four TTCA comparison canvases to " << outputFile << '\n';
    return 0;
}

int PlotCorrectedYieldTTCA()
{
    return WriteCorrectedYieldTTCA(kIntegralCorrectedYieldDirectory);
}
