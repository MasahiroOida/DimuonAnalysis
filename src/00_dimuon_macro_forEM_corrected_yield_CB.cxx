// Build from the repository root (ROOT environment must be active):
// g++ -std=c++17 src/00_dimuon_macro_forEM_corrected_yield_CB.cxx \
//   src/01_Making1DmassfromHnSparse.cxx src/02_CalAcceptance_Efficiency.cxx \
//   src/02_LikeSignMethod.cxx src/03_PeakFit_CrystalBall.cxx \
//   src/04_YieldCalcuration_CrystalBall.cxx \
//   -Iinclude $(root-config --cflags --libs) -o macros/run_corrected_yield_cb
// Run without arguments: ./macros/run_corrected_yield_cb
// Input and output paths are relative to the launch directory.
// Existing output directories are never reused; choose a new outputDirectory to rerun.

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <THnSparse.h>
#include <TKey.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../include/myAnalysis.h"

void PeakFit_CrystalBall(TFile*, const TString&, const TString&);
void YieldCalcuration_CrystalBall(TFile*, const TString&, const TString&);

// Existing MC extraction helpers; declarations are local to this driver so the
// shared header and the 01_/02_/03_/04_ implementations remain unchanged.
double GetYieldFromFitCB(TH1D*, TString, double&, TFile*, TString,
                        double*, double*, double*, double*, TF1**);
double GetYieldFromFitGauss(TH1D*, TString, double&, TFile*, TString,
                           double*, double*, double*, double*, TF1**);
void CalculateRatio1D(TH1D*, TH1D*, const char*, const char*);
void WriteFitParameterGraph(const std::vector<double>&, const std::vector<double>&,
                            const std::vector<double>&, const std::vector<double>&,
                            const char*, const char*, const char*, int);
void WriteAllPtOmegaPhiFitCanvas(TDirectory*, TFile*, const TString&);
void SetMaking1DRapidityProjectionsEnabled(bool);

namespace CorrectedYieldCB {

// Keep the intermediate basenames required by the unchanged analysis functions.
const TString realInputFile = "AnalysisResults_real.root";
const TString mcInputFile = "AnalysisResults_mc.root";
const TString outputDirectory = "corrected_yield_CB_SEPM_TTCA";
const TString finalOutputFile = "CorrectedYield_CB.root";
const TString dataProjectionFile = "Made1Dhist.root";
const TString dataProjection2DFile = "Made2Dhist.root";
const TString mcProjectionFile = "Made1Dhist_mc.root";
const TString efficiencyFile = "AcceptanceEfficiency_Both.root";
const TString efficiencyFitFile = "AcceptanceEfficiency_Fits_Both.root";
const TString likeSignFile = "LikeSignMethod.root";
const TString fitFile = "PeakFit_CrystalBall_Results.root";
const TString rawYieldFile = "Yield_Results_CrystalBall.root";
const TString sepmFitFile = "PeakFit_CrystalBall_SEPM_Results.root";
const TString sepmRawYieldFile = "Yield_SEPM_Results_CrystalBall.root";
const TString eventCountPath = "Event/after/hZvtx";

// Shared by data/MC projections, MC efficiency calculation and corrected yields.
const std::vector<double> ptEdges = {
    0, 0.3, 0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5,
    5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0};
const double pol2PtUpperEdge = 0.75;
const double edgeTolerance = 1.e-6;

struct Selection {
    TString dataName;
    TString mcName;
    double nEvents;
};

std::unique_ptr<TFile> OpenInput(const TString& path)
{
    std::unique_ptr<TFile> file(TFile::Open(path, "READ"));
    if (!file || file->IsZombie()) {
        throw std::runtime_error(("Cannot read " + path).Data());
    }
    return file;
}

template <typename T>
T* Require(TDirectory& directory, const TString& path)
{
    auto* object = dynamic_cast<T*>(directory.Get(path));
    if (!object) {
        throw std::runtime_error(Form("Missing/wrong-type object: %s/%s",
                                      directory.GetPath(), path.Data()));
    }
    return object;
}

void CheckEdges(const TAxis& axis, const std::vector<double>& edges, const TString& path)
{
    for (double edge : edges) {
        bool found = false;
        for (int bin = 1; bin <= axis.GetNbins() + 1; ++bin) {
            if (std::abs(axis.GetBinLowEdge(bin) - edge) < edgeTolerance) {
                found = true;
                break;
            }
        }
        if (!found) {
            throw std::runtime_error(Form(
                "%s: requested edge %.8g is not an input bin edge; refusing partial-bin selection",
                path.Data(), edge));
        }
    }
}

void CheckSparse(THnSparse& sparse, const TString& path)
{
    if (sparse.GetNdimensions() < 2) {
        throw std::runtime_error(("Too few sparse dimensions: " + path).Data());
    }
    CheckEdges(*sparse.GetAxis(1), ptEdges, path + " pT");
    // The inherited pT spectra project the full remaining axes, without new cuts.
    for (int dimension = 0; dimension < sparse.GetNdimensions(); ++dimension) {
        if (sparse.GetAxis(dimension)->TestBit(TAxis::kAxisRange)) {
            throw std::runtime_error(("Unexpected pre-existing axis range: " + path).Data());
        }
    }
}

std::vector<Selection> CheckInputs(TFile& data, TFile& mc)
{
    std::vector<Selection> selections;
    TIter next(data.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        auto* directory = data.GetDirectory(key->GetName());
        if (!directory || !directory->GetDirectory("Pair")) continue;
        const TString dataName = key->GetName();
        if (dataName != "dimuon" && dataName != "dimuon_falseTTCA") continue;
        TString mcName = dataName;
        if (dataName == "dimuon") mcName = "dimuon-mc";
        else if (dataName.BeginsWith("dimuon_")) mcName.Replace(0, 6, "dimuon-mc");
        else throw std::runtime_error(("Unrecognized data selection: " + dataName).Data());
        // Retain the documented legacy spelling supported by correction().
        if (!mc.GetDirectory(mcName) && dataName == "dimuon_nodRcut" &&
            mc.GetDirectory("dimuon-mc_nodRut")) mcName = "dimuon-mc_nodRut";
        Require<TDirectory>(mc, mcName);
        auto* reference = Require<THnSparse>(data, dataName + "/Pair/same/uls/hs");
        CheckSparse(*reference, dataName + "/Pair/same/uls/hs");
        for (const TString eventType : {"same", "mix"}) {
            for (const TString sign : {"uls", "lspp", "lsmm"}) {
                const TString path = dataName + "/Pair/" + eventType + "/" + sign + "/hs";
                auto* sparse = Require<THnSparse>(data, path);
                CheckSparse(*sparse, path);
                // Projection() uses the ULS pT bin indices for all six input histograms.
                const auto* refPt = reference->GetAxis(1);
                const auto* pt = sparse->GetAxis(1);
                const auto* refMass = reference->GetAxis(0);
                const auto* mass = sparse->GetAxis(0);
                for (const auto& axes : {std::make_pair(refPt, pt), std::make_pair(refMass, mass)}) {
                    if (axes.first->GetNbins() != axes.second->GetNbins()) {
                        throw std::runtime_error(("Data mass/pT bin counts differ: " + path).Data());
                    }
                    for (int bin = 1; bin <= axes.first->GetNbins() + 1; ++bin) {
                        if (std::abs(axes.first->GetBinLowEdge(bin) -
                                     axes.second->GetBinLowEdge(bin)) > edgeTolerance) {
                            throw std::runtime_error(("Data mass/pT bin edges differ: " + path).Data());
                        }
                    }
                }
            }
        }
        for (const TString particle : {"Omega", "Phi"}) {
            for (const TString category : {"Generated/sm/", "Generated/VM/Acc/", "Pair/sm/"}) {
                const TString path = mcName + "/" + category + particle +
                    (category == "Pair/sm/" ? "2ll/uls/hs" :
                     category == "Generated/sm/" ? "2ll/uls/hs" : "/hs");
                auto* sparse = dynamic_cast<THnSparse*>(mc.Get(path));
                if (!sparse) throw std::runtime_error(("Missing MC sparse: " + path).Data());
                CheckSparse(*sparse, path);
            }
        }
        const TString selectionEventCountPath = dataName + "/" + eventCountPath;
        const double nEvents = Require<TH1>(data, selectionEventCountPath)->GetEntries();
        if (!std::isfinite(nEvents) || nEvents <= 0.0) {
            throw std::runtime_error(("Invalid selected-event count: " + selectionEventCountPath).Data());
        }
        selections.push_back({dataName, mcName, nEvents});
    }
    if (selections.size() != 2) {
        throw std::runtime_error("Both dimuon and dimuon_falseTTCA Pair selections are required");
    }
    return selections;
}

// Restore the launch directory even if an inherited stage or a validation fails.
struct WorkingDirectoryGuard {
    TString original = gSystem->WorkingDirectory();
    ~WorkingDirectoryGuard() { gSystem->ChangeDirectory(original); }
};

void WriteGraph(TGraphErrors& graph, const TString& name, const TString& title,
                const TString& xTitle, const TString& yTitle)
{
    graph.SetName(name);
    graph.SetTitle(title + ";" + xTitle + ";" + yTitle);
    graph.SetMarkerStyle(kFullCircle);
    graph.SetMarkerColor(kBlack);
    graph.SetLineColor(kBlack);
    graph.SetLineStyle(1);
    graph.Write();
    if (graph.GetN() == 0) return;
    TCanvas canvas(name + "_canvas", title, 900, 650);
    canvas.SetTicks(1, 1);
    graph.Draw("APZ");
    graph.GetXaxis()->SetTitleSize(0.05);
    graph.GetYaxis()->SetTitleSize(0.05);
    graph.GetXaxis()->SetLabelSize(0.04);
    graph.GetYaxis()->SetLabelSize(0.04);
    canvas.Write();
}

// Store only valid points in the graphs. The status histogram also represents
// missing bins explicitly, so an uncorrectable bin cannot masquerade as zero yield.
int WriteCorrectedSpectrum(TDirectory& rawDirectory, TDirectory& efficiencyDirectory,
                           TDirectory& output, const TString& particle,
                           const TString& variable, const std::vector<double>& edges,
                           double nEvents, const TString& sourceLabel = "LS-background-subtracted")
{
    const bool isPt = variable == "Pt";
    TString lowerParticle = particle;
    lowerParticle.ToLower();
    const TString rawPath = isPt ? lowerParticle + "_yield_ptspectrum"
                                : "rapidityYield/" + lowerParticle + "_yield_yspectrum";
    auto* raw = Require<TGraphErrors>(rawDirectory, rawPath);
    auto* efficiency = Require<TH1>(efficiencyDirectory, "CB/" + particle + "/AccEff_" +
                                    particle + "_" + variable);
    auto* generated = Require<TH1>(efficiencyDirectory, "CB/" + particle + "/hGen" + variable + "_" + particle);
    auto* reconstructed = Require<TH1>(efficiencyDirectory, "CB/" + particle + "/hRec" + variable + "_" + particle);
    for (auto* histogram : {efficiency, generated, reconstructed}) {
        if (histogram->GetNbinsX() != static_cast<int>(edges.size()) - 1) {
            throw std::runtime_error("Efficiency/output bin counts differ");
        }
        CheckEdges(*histogram->GetXaxis(), edges, histogram->GetName());
    }
    std::vector<int> pointForBin(edges.size() - 1, -1);
    for (int point = 0; point < raw->GetN(); ++point) {
        double x = 0, value = 0;
        raw->GetPoint(point, x, value);
        const double halfWidth = raw->GetErrorX(point);
        bool matched = false;
        for (size_t bin = 0; bin + 1 < edges.size(); ++bin) {
            if (std::abs(x - halfWidth - edges[bin]) < edgeTolerance &&
                std::abs(x + halfWidth - edges[bin + 1]) < edgeTolerance) {
                if (pointForBin[bin] >= 0) throw std::runtime_error("Duplicate raw-yield bin");
                pointForBin[bin] = point;
                matched = true;
                break;
            }
        }
        if (!matched) throw std::runtime_error(("Raw-yield bin does not match efficiency: " + rawPath).Data());
    }
    output.cd();
    TGraphErrors rawPlot(*raw);
    const TString xTitle = isPt ? "#it{p}_{T,#mu#mu} (GeV/#it{c})" : "#it{y}_{#mu#mu}";
    const TString title = particle == "Omega" ? "#omega" : "#phi";
    WriteGraph(rawPlot, "raw_yield", title + " raw yield (" + sourceLabel + ")",
               xTitle, "Raw yield per bin");
    efficiency->Write("acceptance_efficiency");
    generated->Write("generated_counts");
    reconstructed->Write("reconstructed_counts");
    TH1I status("bin_status", "0=valid;bin;status", edges.size() - 1, edges.data());
    status.SetDirectory(nullptr);
    TNamed("bin_status_codes",
           "0=valid; 1=missing raw yield; 2=nonfinite raw yield/error; "
           "3=invalid efficiency/counts/error; 4=efficiency differs from rec/gen (legacy clipping)").Write();
    TGraphErrors corrected, perEvent;
    int invalidBins = 0;
    for (size_t bin = 0; bin + 1 < edges.size(); ++bin) {
        const int rootBin = static_cast<int>(bin) + 1;
        const int point = pointForBin[bin];
        int code = 0;
        double x = 0, rawYield = 0, rawError = 0;
        if (point < 0) code = 1;
        else {
            raw->GetPoint(point, x, rawYield);
            rawError = raw->GetErrorY(point);
            if (!std::isfinite(rawYield) || !std::isfinite(rawError) || rawError < 0) code = 2;
        }
        const double eff = efficiency->GetBinContent(rootBin);
        const double effError = efficiency->GetBinError(rootBin);
        const double gen = generated->GetBinContent(rootBin);
        const double rec = reconstructed->GetBinContent(rootBin);
        if (!code && (!std::isfinite(eff) || !std::isfinite(effError) ||
                      !std::isfinite(gen) || !std::isfinite(rec) ||
                      eff <= 0 || eff > 1 || effError < 0 || gen <= 0 || rec <= 0)) code = 3;
        if (!code && std::abs(eff - rec / gen) > 1.e-10 * std::max(1.0, std::abs(rec / gen))) code = 4;
        if (code) {
            status.SetBinContent(rootBin, code);
            ++invalidBins;
            std::cerr << output.GetPath() << ": omit bin [" << edges[bin] << ", "
                      << edges[bin + 1] << "], status " << code << std::endl;
            continue;
        }
        const double width = edges[bin + 1] - edges[bin];
        const double value = rawYield / eff;
        // Independent real-data and MC samples; the event count is conditioned on,
        // not treated as an independent Poisson variable correlated with rawYield.
        const double error = std::hypot(rawError / eff, rawYield * effError / (eff * eff));
        if (!std::isfinite(value) || !std::isfinite(error)) {
            status.SetBinContent(rootBin, 3);
            ++invalidBins;
            continue;
        }
        const int index = corrected.GetN();
        corrected.SetPoint(index, x, value);
        corrected.SetPointError(index, width / 2., error);
        perEvent.SetPoint(index, x, value / (nEvents * width));
        perEvent.SetPointError(index, width / 2., error / (nEvents * width));
    }
    status.Write();
    WriteGraph(corrected, "corrected_yield_A", title + " corrected dimuon yield",
               xTitle, "N_{raw}/(A#times#varepsilon)");
    WriteGraph(perEvent, "corrected_yield_B", title + " corrected dimuon yield per event",
               xTitle, isPt ? "(1/N_{evt}) dN_{corr}/d#it{p}_{T} ((GeV/#it{c})^{-1})"
                            : "(1/N_{evt}) dN_{corr}/d#it{y}");
    return invalidBins;
}

void WriteCorrectedYieldComparison(TFile& output, TDirectory& destination,
                                   const TString& particle, const TString& variable,
                                   const TString& yieldName,
                                   const TString& sourceSubdirectory = "")
{
    const TString objectPath = sourceSubdirectory + particle + "/" + variable + "/" + yieldName;
    auto* dimuonSource = Require<TGraphErrors>(output, "dimuon/" + objectPath);
    auto* falseTTCASource = Require<TGraphErrors>(output, "dimuon_falseTTCA/" + objectPath);
    if (dimuonSource->GetN() == 0 && falseTTCASource->GetN() == 0) return;

    TGraphErrors dimuonGraph(*dimuonSource);
    TGraphErrors falseTTCAGraph(*falseTTCASource);
    dimuonGraph.SetName("dimuon");
    dimuonGraph.SetMarkerStyle(kFullCircle);
    dimuonGraph.SetMarkerColor(kBlack);
    dimuonGraph.SetLineColor(kBlack);
    dimuonGraph.SetLineStyle(1);
    falseTTCAGraph.SetName("dimuon_falseTTCA");
    falseTTCAGraph.SetMarkerStyle(kFullSquare);
    falseTTCAGraph.SetMarkerColor(kBlue + 1);
    falseTTCAGraph.SetLineColor(kBlue + 1);
    falseTTCAGraph.SetLineStyle(1);

    TGraphErrors relativeDifference;
    relativeDifference.SetName(yieldName + "_relative_difference");
    for (int falsePoint = 0; falsePoint < falseTTCAGraph.GetN(); ++falsePoint) {
        double xFalse = 0, yFalse = 0;
        falseTTCAGraph.GetPoint(falsePoint, xFalse, yFalse);
        if (!std::isfinite(yFalse) ||
            std::abs(yFalse) <= std::numeric_limits<double>::epsilon()) continue;

        int truePoint = -1;
        double yTrue = 0;
        for (int point = 0; point < dimuonGraph.GetN(); ++point) {
            double xTrue = 0;
            dimuonGraph.GetPoint(point, xTrue, yTrue);
            if (std::abs(xTrue - xFalse) < edgeTolerance) {
                truePoint = point;
                break;
            }
        }
        if (truePoint < 0 || !std::isfinite(yTrue)) continue;

        const double trueError = dimuonGraph.GetErrorY(truePoint);
        const double falseError = falseTTCAGraph.GetErrorY(falsePoint);
        const double value = (yFalse - yTrue) / yFalse;
        // The covariance of the nested TTCA selections is unavailable.
        // Propagate their corrected-yield errors as uncorrelated.
        const double variance = std::pow(trueError / yFalse, 2) +
            std::pow(yTrue * falseError / (yFalse * yFalse), 2);
        const int ratioPoint = relativeDifference.GetN();
        relativeDifference.SetPoint(ratioPoint, xFalse, value);
        relativeDifference.SetPointError(
            ratioPoint,
            std::max(dimuonGraph.GetErrorX(truePoint),
                     falseTTCAGraph.GetErrorX(falsePoint)),
            std::sqrt(std::max(0.0, variance)));
    }
    relativeDifference.SetMarkerStyle(kFullCircle);
    relativeDifference.SetMarkerColor(kBlack);
    relativeDifference.SetLineColor(kBlack);
    relativeDifference.SetLineStyle(1);

    double yMin = std::numeric_limits<double>::infinity();
    double yMax = -std::numeric_limits<double>::infinity();
    auto extendRange = [&](const TGraphErrors& graph) {
        for (int point = 0; point < graph.GetN(); ++point) {
            double x = 0, y = 0;
            graph.GetPoint(point, x, y);
            yMin = std::min(yMin, y - graph.GetErrorY(point));
            yMax = std::max(yMax, y + graph.GetErrorY(point));
        }
    };
    extendRange(dimuonGraph);
    extendRange(falseTTCAGraph);
    const double span = std::max(1.e-12, yMax - yMin);
    const double plotMinimum = yMin >= 0.0 ? 0.0 : yMin - 0.10 * span;
    const double plotMaximum = yMax + 0.15 * span;

    const bool isPt = variable == "Pt";
    const bool isPerEvent = yieldName == "corrected_yield_B";
    const TString particleLabel = particle == "Omega" ? "#omega" : "#phi";
    const TString xTitle = isPt ? "#it{p}_{T,#mu#mu} (GeV/#it{c})" : "#it{y}_{#mu#mu}";
    const TString yTitle = !isPerEvent
        ? "N_{raw}/(A#times#varepsilon)"
        : (isPt ? "(1/N_{evt}) dN_{corr}/d#it{p}_{T} ((GeV/#it{c})^{-1})"
                : "(1/N_{evt}) dN_{corr}/d#it{y}");
    const TString canvasName = yieldName + "_dimuon_vs_falseTTCA_canvas";
    const TString title = particleLabel + " corrected yield" +
        (sourceSubdirectory == "" ? "" : " (SEPM fit)") + ": dimuon vs false TTCA";

    TCanvas canvas(canvasName, title, 900, 850);
    TPad topPad(canvasName + "_top", "", 0.0, 0.31, 1.0, 1.0);
    TPad bottomPad(canvasName + "_bottom", "", 0.0, 0.0, 1.0, 0.31);
    topPad.SetMargin(0.14, 0.04, 0.02, 0.07);
    bottomPad.SetMargin(0.14, 0.04, 0.32, 0.02);
    topPad.SetTicks(1, 1);
    bottomPad.SetTicks(1, 1);
    canvas.cd();
    topPad.Draw();
    bottomPad.Draw();

    topPad.cd();
    TGraphErrors* axisGraph = dimuonGraph.GetN() > 0 ? &dimuonGraph : &falseTTCAGraph;
    TGraphErrors* overlayGraph = axisGraph == &dimuonGraph ? &falseTTCAGraph : &dimuonGraph;
    axisGraph->SetTitle(title + ";" + xTitle + ";" + yTitle);
    axisGraph->SetMinimum(plotMinimum);
    axisGraph->SetMaximum(plotMaximum);
    axisGraph->Draw("APZ");
    const auto& edges = ptEdges;
    axisGraph->GetXaxis()->SetLimits(edges.front(), edges.back());
    axisGraph->GetXaxis()->SetLabelSize(0.0);
    axisGraph->GetXaxis()->SetTitleSize(0.0);
    if (overlayGraph->GetN() > 0) overlayGraph->Draw("PZ SAME");

    TLegend legend(0.61, 0.75, 0.90, 0.90);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.AddEntry(&dimuonGraph, "TTCA = true", "lep");
    legend.AddEntry(&falseTTCAGraph, "TTCA = false", "lep");
    legend.Draw();

    bottomPad.cd();
    double ratioMinimum = -0.1;
    double ratioMaximum = 0.1;
    if (relativeDifference.GetN() > 0) {
        double measuredMinimum = std::numeric_limits<double>::infinity();
        double measuredMaximum = -std::numeric_limits<double>::infinity();
        for (int point = 0; point < relativeDifference.GetN(); ++point) {
            double x = 0, y = 0;
            relativeDifference.GetPoint(point, x, y);
            measuredMinimum = std::min(measuredMinimum,
                                       y - relativeDifference.GetErrorY(point));
            measuredMaximum = std::max(measuredMaximum,
                                       y + relativeDifference.GetErrorY(point));
        }
        const double ratioSpan = std::max(0.1, measuredMaximum - measuredMinimum);
        ratioMinimum = std::min(-0.05, measuredMinimum - 0.15 * ratioSpan);
        ratioMaximum = std::max(0.05, measuredMaximum + 0.15 * ratioSpan);
    }
    auto* ratioFrame = bottomPad.DrawFrame(edges.front(), ratioMinimum,
                                           edges.back(), ratioMaximum);
    ratioFrame->SetTitle(";" + xTitle + ";(TTCA=false - TTCA=true)/TTCA=false");
    ratioFrame->GetXaxis()->SetTitleSize(0.12);
    ratioFrame->GetXaxis()->SetLabelSize(0.10);
    ratioFrame->GetYaxis()->SetTitleSize(0.085);
    ratioFrame->GetYaxis()->SetLabelSize(0.085);
    ratioFrame->GetYaxis()->SetTitleOffset(0.72);
    ratioFrame->GetYaxis()->SetNdivisions(505);
    TLine zeroLine(edges.front(), 0.0, edges.back(), 0.0);
    zeroLine.SetLineColor(kGray + 2);
    zeroLine.SetLineStyle(2);
    zeroLine.Draw();
    if (relativeDifference.GetN() > 0) relativeDifference.Draw("PZ SAME");

    destination.cd();
    relativeDifference.Write();
    canvas.Write();
}

// ProcessAnalysisForTopDir has fixed pT edges. Keep its yield extraction and
// ratio routines, but drive them with the same bin edges as the data projection.
void CalculateEfficiencyWithSharedBins(const std::vector<Selection>& selections)
{
    auto input = OpenInput(mcProjectionFile);
    std::unique_ptr<TFile> output(TFile::Open(efficiencyFile, "NEW"));
    std::unique_ptr<TFile> fits(TFile::Open(efficiencyFitFile, "NEW"));
    if (!output || output->IsZombie() || !fits || fits->IsZombie()) {
        throw std::runtime_error("Cannot create MC efficiency outputs");
    }
    for (const auto& selection : selections) {
        auto* inputSelection = Require<TDirectory>(*input, selection.mcName);
        auto* outputSelection = output->mkdir(selection.mcName);
        for (const TString fitType : {"CB", "Gauss"}) {
            auto* fitDirectory = outputSelection->mkdir(fitType);
            for (const TString particle : {"Omega", "Phi"}) {
                auto* particleDirectory = fitDirectory->mkdir(particle);
                for (const TString variable : {"Pt"}) {
                    const auto& edges = ptEdges;
                    particleDirectory->cd();
                    TH1D generated("hGen" + variable + "_" + particle, "Generated",
                                   edges.size() - 1, edges.data());
                    TH1D accepted("hAcc" + variable + "_" + particle, "Accepted",
                                  edges.size() - 1, edges.data());
                    TH1D reconstructed("hRec" + variable + "_" + particle, "Reconstructed",
                                       edges.size() - 1, edges.data());
                    // Fits change gDirectory; these stack-owned histograms must
                    // not be deleted by either output TFile.
                    generated.SetDirectory(nullptr);
                    accepted.SetDirectory(nullptr);
                    reconstructed.SetDirectory(nullptr);
                    std::vector<double> centers, halfWidths, means, meanErrors, sigmas, sigmaErrors;
                    for (size_t bin = 0; bin + 1 < edges.size(); ++bin) {
                        const TString interval = Form("%s_%.2fto%.2f",
                                                       variable.Data(), edges[bin], edges[bin + 1]);
                        for (const TString category : {"Generated_All", "Generated_Acc", "Reconstructed"}) {
                            const TString path = category + "/" + particle + "/" + interval + "/SEPM";
                            auto* mass = Require<TH1D>(*inputSelection, path);
                            double value = 0, error = 0;
                            TH1D* counts = nullptr;
                            if (category == "Reconstructed") {
                                counts = &reconstructed;
                                double mean = 0, meanError = 0, sigma = 0, sigmaError = 0;
                                const TString tag = selection.mcName + "_" + fitType + "_" +
                                                    particle + "_" + category + "_" + interval;
                                auto extractYield = fitType == "CB" ? GetYieldFromFitCB : GetYieldFromFitGauss;
                                value = extractYield(mass, particle, error, fits.get(), tag,
                                                     &mean, &meanError, &sigma, &sigmaError, nullptr);
                                if (variable == "Pt" && value > 0 && sigma > 0) {
                                    centers.push_back(0.5 * (edges[bin] + edges[bin + 1]));
                                    halfWidths.push_back(0.5 * (edges[bin + 1] - edges[bin]));
                                    means.push_back(mean);
                                    meanErrors.push_back(meanError);
                                    sigmas.push_back(sigma);
                                    sigmaErrors.push_back(sigmaError);
                                }
                            } else {
                                counts = category == "Generated_All" ? &generated : &accepted;
                                value = mass->IntegralAndError(1, mass->GetNbinsX(), error);
                            }
                            counts->SetBinContent(bin + 1, value);
                            counts->SetBinError(bin + 1, error);
                        }
                    }
                    particleDirectory->cd();
                    generated.Write();
                    accepted.Write();
                    reconstructed.Write();
                    const TString suffix = particle + "_" + variable;
                    CalculateRatio1D(&accepted, &generated, "Acceptance_" + suffix, "Acceptance");
                    CalculateRatio1D(&reconstructed, &accepted, "Efficiency_" + suffix, "Efficiency");
                    CalculateRatio1D(&reconstructed, &generated, "AccEff_" + suffix, "Acceptance * Efficiency");
                    if (variable == "Pt") {
                        WriteFitParameterGraph(centers, halfWidths, means, meanErrors,
                                               "MeanMass_" + suffix, particle + " mean mass",
                                               "Mean mass (GeV/c^{2})", particle == "Omega" ? kBlue : kRed);
                        WriteFitParameterGraph(centers, halfWidths, sigmas, sigmaErrors,
                                               "MassWidth_" + suffix, particle + " mass width",
                                               "#sigma (GeV/c^{2})", particle == "Omega" ? kBlue : kRed);
                    }
                }
            }
            WriteAllPtOmegaPhiFitCanvas(inputSelection, fits.get(), fitType);
        }
    }
    output->Close();
    fits->Close();
}

int Run()
{
    WorkingDirectoryGuard workingDirectory;
    const auto absolutePath = [&](const TString& path) {
        return gSystem->IsAbsoluteFileName(path) ? path : workingDirectory.original + "/" + path;
    };
    const TString dataPath = absolutePath(realInputFile);
    const TString mcPath = absolutePath(mcInputFile);
    const TString outputPath = absolutePath(outputDirectory);
    auto data = OpenInput(dataPath);
    auto mc = OpenInput(mcPath);
    auto* eventCount = Require<TH1>(*data, "dimuon/" + eventCountPath);
    const double nEvents = eventCount->GetEntries();
    if (!std::isfinite(nEvents) || nEvents <= 0) throw std::runtime_error("Invalid selected-event count");
    const auto selections = CheckInputs(*data, *mc);
    if (!gSystem->AccessPathName(outputPath)) {
        throw std::runtime_error(("Output already exists; choose a new outputDirectory: " + outputPath).Data());
    }
    if (gSystem->mkdir(outputPath, kTRUE) != 0 || !gSystem->ChangeDirectory(outputPath)) {
        throw std::runtime_error(("Cannot create/enter output directory: " + outputPath).Data());
    }

    gROOT->SetBatch(kTRUE);
    TH1::SetDefaultSumw2();
    gStyle->SetEndErrorSize(0);
    SetMaking1DPtEdges(ptEdges);
    SetMaking1DAllPtRange(ptEdges.front(), ptEdges.back());
    SetMaking1DRapidityProjectionsEnabled(false);
    SetMaking1DMassRebinFactor(2);
    SetMaking1DOutputFileNames(dataProjection2DFile, dataProjectionFile);
    SetLikeSignOutputFileName(likeSignFile);
    SetLikeSignImageOutputEnabled(false);
    SetPeakFitCrystalBallImageOutputEnabled(false);
    SetPeakFitCrystalBallPol2PtMax(pol2PtUpperEdge);
    SetLikeSignRapidityLabel("");

    Making1DfromHnSparse_mc(mc.get());
    CalculateEfficiencyWithSharedBins(selections);
    auto efficiencies = OpenInput(efficiencyFile);

    Making1DfromHnSparse(data.get());
    auto projection = OpenInput(dataProjectionFile);
    LikeSignMethod(projection.get());
    auto likeSign = OpenInput(likeSignFile);
    PeakFit_CrystalBall(likeSign.get());
    auto fits = OpenInput(fitFile);
    YieldCalcuration_CrystalBall(fits.get());
    auto rawYields = OpenInput(rawYieldFile);
    PeakFit_CrystalBall(likeSign.get(), "SEPM", sepmFitFile);
    auto sepmFits = OpenInput(sepmFitFile);
    YieldCalcuration_CrystalBall(sepmFits.get(), sepmRawYieldFile, "Data (SEPM)");
    auto sepmRawYields = OpenInput(sepmRawYieldFile);

    std::unique_ptr<TFile> output(TFile::Open(finalOutputFile, "NEW"));
    if (!output || output->IsZombie()) throw std::runtime_error("Cannot create final output");
    output->cd();
    TNamed("real_input", dataPath.Data()).Write();
    TNamed("mc_input", mcPath.Data()).Write();
    TNamed("event_count_source", "Each selection's Event/after/hZvtx GetEntries()").Write();
    TParameter<double>("nEvents", nEvents).Write();
    TNamed("nEvents_scope", "Root-level nEvents is dimuon (TTCA=true); each selection also stores its own nEvents").Write();
    TNamed("definition_A", "Nraw/(Acceptance*Efficiency); dimuon decay yield; no branching-ratio correction").Write();
    TNamed("definition_B", "A/(selection nEvents*pT bin width); dN/dpT; no division by the integrated-axis interval").Write();
    TNamed("generated_source", "Generated/sm/{Omega2ll,Phi2ll}/uls/hs").Write();
    TNamed("uncertainties", "Independent raw-yield and MC-efficiency errors propagated; nEvents fixed; "
           "inherited raw/efficiency uncertainties; no additional fit-model, BR, event-normalization "
           "or bin-to-bin covariance uncertainties").Write();
    TNamed("mc_method", "Generated normal mass-bin integral; reconstructed CB mean +/- 3 sigma "
           "inclusive FindBin counts; inherited efficiency errors; invalid/clipped bins omitted").Write();
    TNamed("background", "pol2 for pT-bin upper edge <=0.75 GeV/c; exponential otherwise").Write();
    TNamed("sepm_raw_yield_definition", "SEPM counts minus fitted residual background in the fitted mean +/- 3 sigma mass bins; same extraction as Like-Sign-subtracted yield").Write();
    TNamed("projection_convention", "pT: full remaining input axes as in existing code (including inherited "
           "underflow/overflow behavior); no rapidity selection; requested pT edges must align with input bins").Write();
    int invalidBins = 0;
    int sepmInvalidBins = 0;
    for (const auto& selection : selections) {
        auto* rawDirectory = Require<TDirectory>(*rawYields, selection.dataName);
        auto* sepmRawDirectory = Require<TDirectory>(*sepmRawYields, selection.dataName);
        auto* efficiencyDirectory = Require<TDirectory>(*efficiencies, selection.mcName);
        auto* selectionOutput = output->mkdir(selection.dataName);
        selectionOutput->cd();
        TNamed("mc_selection", selection.mcName.Data()).Write();
        TParameter<double>("nEvents", selection.nEvents).Write();
        auto* sepmOutput = selectionOutput->mkdir("SEPM");
        sepmOutput->cd();
        TNamed("raw_yield_source", "SEPM mass spectrum with Crystal Ball omega/phi plus fitted background").Write();
        for (const TString particle : {"Omega", "Phi"}) {
            auto* particleOutput = selectionOutput->mkdir(particle);
            auto* ptOutput = particleOutput->mkdir("Pt");
            invalidBins += WriteCorrectedSpectrum(*rawDirectory, *efficiencyDirectory,
                                                  *ptOutput, particle, "Pt", ptEdges, selection.nEvents);
            auto* sepmPtOutput = sepmOutput->mkdir(particle)->mkdir("Pt");
            sepmInvalidBins += WriteCorrectedSpectrum(*sepmRawDirectory, *efficiencyDirectory,
                                                      *sepmPtOutput, particle, "Pt", ptEdges, selection.nEvents,
                                                      "SEPM fit");
        }
    }

    auto* comparisonRoot = output->mkdir("comparisons");
    for (const TString sourceSubdirectory : {"", "SEPM/"}) {
        auto* selectionComparison = comparisonRoot->mkdir(
            sourceSubdirectory == "" ? "dimuon_vs_falseTTCA"
                                     : "dimuon_vs_falseTTCA_SEPM");
        selectionComparison->cd();
        TNamed("raw_yield_method", sourceSubdirectory == ""
                ? "Like-Sign-background-subtracted mass fit" : "SEPM mass fit").Write();
        TNamed("relative_difference_definition",
               "(dimuon_falseTTCA - dimuon) / dimuon_falseTTCA; "
               "dimuon is TTCA=true and dimuon_falseTTCA is TTCA=false").Write();
        TNamed("relative_difference_uncertainty",
               "Corrected-yield errors propagated as uncorrelated; covariance between "
               "the nested TTCA selections is unavailable and not included").Write();
        for (const TString particle : {"Omega", "Phi"}) {
            auto* particleComparison = selectionComparison->mkdir(particle);
            auto* variableComparison = particleComparison->mkdir("Pt");
            for (const TString yieldName : {"corrected_yield_A", "corrected_yield_B"}) {
                WriteCorrectedYieldComparison(*output, *variableComparison,
                                              particle, "Pt", yieldName,
                                              sourceSubdirectory);
            }
        }
    }
    output->cd();
    TParameter<int>("invalid_bin_count", invalidBins).Write();
    TParameter<int>("sepm_invalid_bin_count", sepmInvalidBins).Write();
    TParameter<int>("processing_complete", 1).Write();
    output->Close();
    std::cout << "Saved " << outputPath << "/" << finalOutputFile
              << "; omitted LS bins: " << invalidBins
              << "; omitted SEPM bins: " << sepmInvalidBins << std::endl;
    // A nonzero status makes partially usable spectra visible to batch callers.
    return invalidBins || sepmInvalidBins ? 2 : 0;
}

} // namespace CorrectedYieldCB

int main()
{
    try {
        return CorrectedYieldCB::Run();
    } catch (const std::exception& error) {
        std::cerr << "Corrected-yield analysis stopped: " << error.what() << std::endl;
        return 1;
    }
}
