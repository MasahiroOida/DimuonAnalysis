#include <TAttLine.h>
#include <TAttMarker.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THnSparse.h>
#include <TKey.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TROOT.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "myAnalysis.h"

// Existing mass slicing stage in 01_Making1DmassfromHnSparse.cxx.
void make1Dfrom2Dhist(TDirectory*, TDirectory*, double);
void PeakFit_CrystalBall(TFile*, const TString&, const TString&,
                         const std::vector<std::pair<double, double>>&, const std::pair<double, double>&);
void YieldCalcuration_CrystalBall(TFile*, const TString&, const TString&);
TF1* MakeMcCrystalBallMassFunction(const TH1D&, const TString&, const TString&);

namespace
{
const char* realInput = "AnalysisResults_real.root";
const char* mcInput = "AnalysisResults_mc.root";
const char* outputDirectory = "ttca_dca_comparison";
const char* comparisonFile = "TTCA_DCA_Comparison.root";
const char* projected2DFile = "Made2Dhist.root";
const char* projectedMassFile = "Made1Dhist.root";
const char* likeSignFile = "LikeSignMethod.root";
const char* peakFitFile = "PeakFit_CrystalBall_Results.root";
const char* fittedYieldFile = "Yield_Results_CrystalBall.root";

constexpr std::array<const char*, 2> states{"ttca_true", "ttca_false"};
constexpr std::array<const char*, states.size()> ttcaLabels{"TTCA = true", "TTCA = false"};
constexpr std::array<const char*, 2> realIds{"_id69387", "_id69389"};
constexpr std::array<const char*, 2> mcIds{"_id69390", "_id69391"};
const std::vector<double> ptEdges{0.0, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5,
                                  4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0};
const char* collisionLabel = "pp, #sqrt{#it{s}} = 13.6 TeV";
const char* trackTypeLabel = "TrackType: MFT-MCH-MID";
const char* muonKinematicsLabel = "#it{p}_{T,#mu} > 0.3 GeV/#it{c}, -3.6 < #it{#eta}_{#mu} < -2.5";
const char* dimuonRapidityLabel = "-3.6 < #it{y}_{#mu#mu} < -2.5";
const char* muonRabsLabel = "27.5 < #it{R}_{abs} < 89.5 cm";
const char* matchingLabel = "MFT-MCH matching #it{#chi}^{2} < 40";
constexpr double edgeTolerance = 1.e-6;
constexpr int massRebinFactor = 2;
constexpr double mcPeakWindowSigmas = 3.0;
constexpr double minMcFitEntries = 10.0;
constexpr double firstVisibleYieldPt = 0.3;
constexpr std::pair<double, double> stagedShapePtBin{0.3, 0.5};
const std::vector<std::pair<double, double>> tailSeedRetryPtBins{
  stagedShapePtBin, {1.5, 2.0}, {ptEdges.front(), ptEdges.back()}
};

const char* baselineCutName = "baseline";
const char* singleMuonDcaCutPrefix = "single_muon_dca_";
const char* sepmMassName = "SEPM";
const char* correlatedMassName = "LikeSignSig";
constexpr std::array<std::pair<const char*, double>, 7> dcaCutLimitsCm{{
  {"005", 0.05}, {"01", 0.10}, {"02", 0.20}, {"04", 0.40}, {"06", 0.60}, {"08", 0.80}, {"1", 1.00}
}};
constexpr std::array<std::array<const char*, 4>, 2> mesonSpecs{{
  {"omega", "Omega2ll", "#omega", "Omega"}, {"phi", "Phi2ll", "#phi", "Phi"}
}};

using StateDirectories = std::array<std::string, states.size()>;

struct CutInputs {
  std::string cut;
  StateDirectories real;
  StateDirectories mc;
  std::array<double, states.size()> events{};
};

struct McCorrectionPlot {
  const char* key;
  const char* title;
  const char* yTitle;
};

constexpr std::array<McCorrectionPlot, 3> mcCorrectionPlots{{
  {"acceptance", "Acceptance", "#it{A}"},
  {"efficiency", "Efficiency", "#varepsilon"},
  {"acceptance_efficiency", "Acceptance #times efficiency", "#it{A} #times #varepsilon"}
}};

struct PtInterval {
  TString directory;
  double low;
  double high;
};

template <typename T>
T& Require(TDirectory& dir, const TString& path)
{
  auto* object = dynamic_cast<T*>(dir.Get(path));
  if (!object) throw std::runtime_error(std::string(dir.GetPath()) + "/" + path.Data());
  return *object;
}

void CheckFile(const TFile& file)
{
  if (!file.IsOpen() || file.IsZombie()) throw std::runtime_error(std::string("Cannot open ") + file.GetName());
}

std::map<std::string, StateDirectories> ReadCutDirectories(TFile& file, const std::string& prefix,
                                                          const StateDirectories& ids)
{
  std::map<std::string, StateDirectories> cuts;
  TIter next(file.GetListOfKeys());
  while (auto* key = static_cast<TKey*>(next())) {
    const std::string name = key->GetName();
    if (std::string(key->GetClassName()) != "TDirectoryFile" || name.compare(0, prefix.size(), prefix) != 0) continue;
    for (size_t state = 0; state < states.size(); ++state) {
      const auto& id = ids[state];
      if (name.size() < prefix.size() + id.size() ||
          name.compare(name.size() - id.size(), id.size(), id) != 0) continue;
      const auto suffix = name.substr(prefix.size(), name.size() - prefix.size() - id.size());
      if (!suffix.empty() && suffix.front() != '_') continue;
      const std::string cut = suffix.empty() ? baselineCutName : suffix.substr(1);
      auto& directory = cuts[cut][state];
      if (!directory.empty() && directory != name) {
        throw std::runtime_error(std::string(file.GetName()) + ": duplicate cut " + cut + " for " + states[state]);
      }
      directory = name;
    }
  }
  return cuts;
}

std::vector<CutInputs> MatchCuts(TFile& real, TFile& mc)
{
  const auto realCuts = ReadCutDirectories(real, "dimuon", {realIds[0], realIds[1]});
  auto mcCuts = ReadCutDirectories(mc, "dimuon-mc", {mcIds[0], mcIds[1]});
  // The final DCA setting uses different spellings in these two productions.
  if (mcCuts.count("single_muon_dca_10")) {
    if (mcCuts.count("single_muon_dca_1")) {
      throw std::runtime_error("MC contains both spellings of the final DCA cut");
    }
    auto alias = mcCuts.extract("single_muon_dca_10");
    alias.key() = "single_muon_dca_1";
    mcCuts.insert(std::move(alias));
  }
  std::vector<CutInputs> matched;
  for (const auto& [cut, realDirs] : realCuts) {
    const auto mcCut = mcCuts.find(cut);
    bool complete = true;
    for (size_t state = 0; state < states.size(); ++state) {
      if (realDirs[state].empty() || mcCut == mcCuts.end() || mcCut->second[state].empty()) {
        std::cerr << "Unmatched " << cut << " " << states[state]
                  << " (Real: " << (realDirs[state].empty() ? "missing" : realDirs[state])
                  << ", MC: " << (mcCut == mcCuts.end() || mcCut->second[state].empty()
                                      ? "missing" : mcCut->second[state]) << ")\n";
        complete = false;
      }
    }
    if (mcCut == mcCuts.end()) continue;
    if (complete) {
      CutInputs input{cut, realDirs, mcCut->second};
      for (size_t state = 0; state < states.size(); ++state) {
        const TString path = TString(input.real[state].c_str()) + "/Event/after/hZvtx";
        input.events[state] = Require<TH1>(real, path).GetEntries();
        if (!(input.events[state] > 0.0) || !std::isfinite(input.events[state])) {
          throw std::runtime_error(std::string("Invalid selected-event count in ") + path.Data());
        }
      }
      matched.push_back(input);
    }
    mcCuts.erase(mcCut);
  }
  for (const auto& [cut, dirs] : mcCuts) {
    std::cerr << "Unmatched MC cut " << cut << ": " << dirs[0] << ", " << dirs[1] << '\n';
  }
  if (matched.empty()) throw std::runtime_error("No complete Real/MC cut and TTCA matches");
  return matched;
}

int RequireAxisEdge(const TAxis& axis, double edge)
{
  const int bin = axis.FindFixBin(edge + edgeTolerance);
  if (bin < 1 || std::abs(axis.GetBinLowEdge(bin) - edge) > edgeTolerance) {
    throw std::runtime_error(Form("No edge at %.6g on axis %s", edge, axis.GetTitle()));
  }
  return bin;
}

void CheckSameAxis(const TAxis& a, const TAxis& b)
{
  if (a.GetNbins() != b.GetNbins()) throw std::runtime_error("Different histogram bin counts");
  for (int bin = 1; bin <= a.GetNbins() + 1; ++bin) {
    if (std::abs(a.GetBinLowEdge(bin) - b.GetBinLowEdge(bin)) > edgeTolerance) {
      throw std::runtime_error("Different histogram bin edges");
    }
  }
}

void ProjectRealMass(const TString& realPath, const std::vector<CutInputs>& cuts)
{
  TFile projected2D(projected2DFile, "CREATE");
  TFile projectedMass(projectedMassFile, "CREATE");
  CheckFile(projected2D);
  CheckFile(projectedMass);
  for (const auto& cut : cuts) {
    for (size_t state = 0; state < states.size(); ++state) {
      TFile real(realPath, "READ");
      CheckFile(real);
      const TString name = cut.real[state].c_str();
      auto& source = Require<TDirectory>(real, name);
      std::unique_ptr<THnSparse> reference(&Require<THnSparse>(source, "Pair/same/uls/hs"));
      for (const auto edge : ptEdges) RequireAxisEdge(*reference->GetAxis(1), edge);
      if (reference->GetAxis(0)->GetNbins() % massRebinFactor != 0) {
        throw std::runtime_error(std::string(name.Data()) + ": mass bins are incompatible with rebinning by 2");
      }
      auto* massPt = projected2D.mkdir(name);
      auto* spectra = projectedMass.mkdir(name);
      if (!massPt || !spectra) throw std::runtime_error("Cannot create projection directories");
      for (const auto* event : {"same", "mix"}) {
        for (const auto* sign : {"uls", "lspp", "lsmm"}) {
          const TString path = Form("Pair/%s/%s/hs", event, sign);
          std::unique_ptr<THnSparse> input;
          if (path != "Pair/same/uls/hs") input.reset(&Require<THnSparse>(source, path));
          auto& sparse = input ? *input : *reference;
          CheckSameAxis(*reference->GetAxis(0), *sparse.GetAxis(0));
          CheckSameAxis(*reference->GetAxis(1), *sparse.GetAxis(1));
          TDirectory::TContext context(massPt);
          std::unique_ptr<TH2D> projection(sparse.Projection(1, 0, "E"));
          projection->SetName(Form("Mass_pt_%s_%s", event, sign));
          projection->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
          projection->GetYaxis()->SetTitle("#it{p}_{T,#mu#mu} (GeV/#it{c})");
          projection->Write();
        }
      }
      make1Dfrom2Dhist(massPt, spectra, cut.events[state]);
    }
  }
}

void StyleSeries(TAttMarker& marker, TAttLine& line, size_t state)
{
  const Color_t color = state == 0 ? kBlack : kBlue + 1;
  marker.SetMarkerStyle(state == 0 ? kFullCircle : kFullSquare);
  marker.SetMarkerColor(color);
  marker.SetMarkerSize(0.75);
  line.SetLineColor(color);
  line.SetLineStyle(1);
}

void AddRatioPoint(TGraphErrors& graph, double x, double xError, double numerator, double numeratorError,
                   double denominator, double denominatorError)
{
  if (denominator == 0.0) return;
  const double ratio = numerator / denominator;
  // The statistical covariance between TTCA settings is unavailable.
  const double error = std::hypot(numeratorError / denominator, ratio * (denominatorError / denominator));
  if (!std::isfinite(ratio) || !std::isfinite(error)) return;

  const int point = graph.GetN();
  graph.SetPoint(point, x, ratio);
  graph.SetPointError(point, xError, error);
}

TGraphErrors MakeRatio(const TH1& ttcaTrue, const TH1& ttcaFalse)
{
  TGraphErrors ratio;
  const auto& axis = *ttcaTrue.GetXaxis();
  CheckSameAxis(axis, *ttcaFalse.GetXaxis());
  for (int bin = 1; bin <= axis.GetNbins(); ++bin) {
    AddRatioPoint(ratio, axis.GetBinCenter(bin), 0.5 * axis.GetBinWidth(bin),
                  ttcaTrue.GetBinContent(bin), ttcaTrue.GetBinError(bin),
                  ttcaFalse.GetBinContent(bin), ttcaFalse.GetBinError(bin));
  }
  return ratio;
}

TGraphErrors MakeRatio(const TGraphErrors& ttcaTrue, const TGraphErrors& ttcaFalse)
{
  TGraphErrors ratio;
  // A missing fit or correction can leave gaps in either input graph.
  for (int on = 0; on < ttcaTrue.GetN(); ++on) {
    const double x = ttcaTrue.GetPointX(on);
    const double xError = ttcaTrue.GetErrorX(on);
    for (int off = 0; off < ttcaFalse.GetN(); ++off) {
      if (std::abs(x - ttcaFalse.GetPointX(off)) > edgeTolerance ||
          std::abs(xError - ttcaFalse.GetErrorX(off)) > edgeTolerance) continue;

      AddRatioPoint(ratio, x, xError, ttcaTrue.GetPointY(on), ttcaTrue.GetErrorY(on),
                    ttcaFalse.GetPointY(off), ttcaFalse.GetErrorY(off));
      break;
    }
  }
  return ratio;
}

void RemovePointsOutsidePlotRange(TGraphErrors& graph, double xMin, double xMax)
{
  for (int point = graph.GetN() - 1; point >= 0; --point) {
    const double x = graph.GetPointX(point);
    if (x < xMin || x > xMax) graph.RemovePoint(point);
  }
}

TString DcaSelectionLabel(const std::string& cut)
{
  if (cut == baselineCutName) return "No DCA cut";
  for (const auto& [suffix, limitCm] : dcaCutLimitsCm) {
    if (cut == std::string(singleMuonDcaCutPrefix) + suffix) {
      return Form("DCA max: %.2f cm", limitCm);
    }
  }
  return "";
}

void DrawComparison(TDirectory& output, const char* title, const char* cut, const TString& ptLabel,
                    const char* xTitle, const char* yTitle, double xMin, double xMax,
                    double yMin, double yMax, std::array<TObject*, states.size()> series,
                    const char* drawOption, TGraphErrors ratio, double ratioPointMin)
{
  TDirectory::TContext context(&output);
  constexpr double ratioPadHeight = 0.30;
  constexpr double leftMargin = 0.15;
  constexpr double rightMargin = 0.06;
  const char* ratioTitle = "TTCA true / TTCA false";

  TCanvas canvas("comparison", title, 950, 1000);
  TPad overlayPad("overlay_pad", "", 0.0, ratioPadHeight, 1.0, 1.0);
  TPad ratioPad("ratio_pad", "", 0.0, 0.0, 1.0, ratioPadHeight);
  overlayPad.SetMargin(leftMargin, rightMargin, 0.045, 0.065);
  ratioPad.SetMargin(leftMargin, rightMargin, 0.29, 0.03);
  for (auto* pad : {&overlayPad, &ratioPad}) {
    pad->SetTicks(1, 1);
    pad->SetGrid(0, 0);
    pad->Draw();
  }
  overlayPad.cd();

  constexpr double annotationBottom = 0.66;
  constexpr double annotationTop = 0.915;
  const double span = yMax > yMin ? yMax - yMin : 1.0;
  const double frameMin = yMin < 0.0 ? yMin - 0.07 * span : 0.0;
  // Keep the largest data error bar below the in-frame annotation.
  const double bottom = overlayPad.GetBottomMargin();
  const double frameHeight = 1.0 - overlayPad.GetTopMargin() - bottom;
  const double dataFraction = (annotationBottom - 0.025 - bottom) / frameHeight;
  const double frameMax = frameMin + std::max(yMax - frameMin, 0.10 * span) / dataFraction;
  auto* frame = overlayPad.DrawFrame(xMin, frameMin, xMax, frameMax);
  frame->GetYaxis()->SetTitle(yTitle);
  frame->SetStats(false);
  for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
    axis->SetTitleSize(0.047);
    axis->SetLabelSize(0.040);
    axis->SetNdivisions(510);
  }
  frame->GetXaxis()->SetLabelSize(0);
  frame->GetYaxis()->SetTitleOffset(1.45);
  const TString dcaLabel = DcaSelectionLabel(cut);
  TLegend legend(0.72, dcaLabel.IsNull() ? 0.805 : 0.77, 0.92, annotationTop);
  if (!dcaLabel.IsNull()) legend.SetHeader(dcaLabel.Data(), "C");
  legend.SetBorderSize(1);
  legend.SetLineColor(kGray + 1);
  legend.SetFillColor(kWhite);
  legend.SetFillStyle(1001);
  legend.SetTextSize(0.033);
  for (size_t state = 0; state < states.size(); ++state) {
    series[state]->Draw(drawOption);
    legend.AddEntry(series[state], ttcaLabels[state], "lep");
  }
  legend.Draw();
  TPaveText annotation(0.17, annotationBottom, 0.71, annotationTop, "NDC");
  annotation.SetBorderSize(1);
  annotation.SetLineColor(kGray + 1);
  annotation.SetFillColor(kWhite);
  annotation.SetFillStyle(1001);
  annotation.SetMargin(0.01);
  annotation.SetTextAlign(12);
  annotation.SetTextFont(42);
  annotation.SetTextSize(0.027);
  annotation.AddText(Form("%s  |  %s", title, collisionLabel));
  annotation.AddText(Form("%s  |  %s", trackTypeLabel, cut));
  annotation.AddText(muonKinematicsLabel);
  annotation.AddText(dimuonRapidityLabel);
  annotation.AddText(muonRabsLabel);
  annotation.AddText(matchingLabel);
  annotation.AddText(ptLabel.Data());
  annotation.Draw();
  overlayPad.RedrawAxis();

  ratio.SetName("ttca_true_over_false");
  ratio.SetTitle(Form(";%s;%s", xTitle, ratioTitle));
  StyleSeries(ratio, ratio, 0);
  TGraphErrors visibleRatio(ratio);
  RemovePointsOutsidePlotRange(visibleRatio, ratioPointMin, xMax);

  double ratioMin = 0.8;
  double ratioMax = 1.2;
  for (int point = 0; point < visibleRatio.GetN(); ++point) {
    const double value = visibleRatio.GetPointY(point);
    const double error = visibleRatio.GetErrorY(point);
    ratioMin = std::min(ratioMin, value - error);
    ratioMax = std::max(ratioMax, value + error);
  }
  const double ratioMargin = 0.07 * (ratioMax - ratioMin);
  ratioPad.cd();
  auto* ratioFrame = ratioPad.DrawFrame(xMin, ratioMin - ratioMargin, xMax, ratioMax + ratioMargin);
  ratioFrame->SetStats(false);
  ratioFrame->GetXaxis()->SetTitle(xTitle);
  ratioFrame->GetYaxis()->SetTitle(ratioTitle);
  ratioFrame->GetXaxis()->SetNdivisions(510);
  ratioFrame->GetYaxis()->SetNdivisions(505);
  ratioFrame->GetXaxis()->SetTitleSize(0.11);
  ratioFrame->GetXaxis()->SetLabelSize(0.09);
  ratioFrame->GetYaxis()->SetTitleSize(0.09);
  ratioFrame->GetYaxis()->SetLabelSize(0.08);
  ratioFrame->GetYaxis()->SetTitleOffset(0.70);

  TLine unity(xMin, 1.0, xMax, 1.0);
  unity.SetLineColor(kGray + 2);
  unity.SetLineStyle(2);
  unity.Draw();
  if (visibleRatio.GetN() > 0) visibleRatio.Draw("PZ SAME");
  ratioPad.RedrawAxis();

  canvas.cd();
  ratio.Write();
  canvas.Write();
}

TString PtLabel(double low, double high)
{
  return Form("%.2f #leq #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}", low, high);
}

TString InclusivePtDirectoryName()
{
  return Form("Pt_%.1fto%.1f", ptEdges.front(), ptEdges.back());
}

std::vector<PtInterval> MassPtIntervals()
{
  std::vector<PtInterval> intervals{{InclusivePtDirectoryName(), ptEdges.front(), ptEdges.back()}};
  for (size_t i = 1; i < ptEdges.size(); ++i) {
    intervals.push_back({Form("Pt_%.2fto%.2f", ptEdges[i - 1], ptEdges[i]), ptEdges[i - 1], ptEdges[i]});
  }
  return intervals;
}

void WriteMassComparisons(TDirectory& output, TFile& mass, TFile& likeSign, const CutInputs& cut)
{
  auto* massOutput = output.mkdir("mass");
  for (const auto& pt : MassPtIntervals()) {
    auto* ptOutput = massOutput->mkdir(pt.directory);
    TDirectory::TContext ptContext(ptOutput);
    TParameter<double>("ptmin", pt.low).Write();
    TParameter<double>("ptmax", pt.high).Write();
    for (const auto* name : {sepmMassName, correlatedMassName, "LikeSignBG", "Rfactor"}) {
      const std::string quantity(name);
      const bool isRfactor = quantity == "Rfactor";
      auto* quantityOutput = ptOutput->mkdir(name);
      TDirectory::TContext context(quantityOutput);
      std::array<std::unique_ptr<TH1>, states.size()> comparison;
      double yMin = 0.0, yMax = 0.0;
      for (size_t state = 0; state < states.size(); ++state) {
        const TString path = TString(cut.real[state].c_str()) + "/" + pt.directory + "/" + name;
        auto& source = Require<TH1>(quantity == sepmMassName ? mass : likeSign, path);
        if (!isRfactor) source.Write(Form("raw_%s", states[state]));
        auto* histogram = static_cast<TH1*>(source.Clone(states[state]));
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        histogram->GetXaxis()->SetRange(0, 0);
        if (!isRfactor) histogram->Scale(1.0 / cut.events[state]);
        StyleSeries(*histogram, *histogram, state);
        for (int bin = 1; bin <= histogram->GetNbinsX(); ++bin) {
          yMin = std::min(yMin, histogram->GetBinContent(bin) - histogram->GetBinError(bin));
          yMax = std::max(yMax, histogram->GetBinContent(bin) + histogram->GetBinError(bin));
        }
        histogram->Write();
        comparison[state].reset(histogram);
      }
      const auto* axis = comparison[0]->GetXaxis();
      DrawComparison(*quantityOutput, name, cut.cut.c_str(), PtLabel(pt.low, pt.high),
                     "#it{m}_{#mu#mu} (GeV/#it{c}^{2})",
                     isRfactor ? "R factor" : "Pairs / selected event / mass bin",
                     axis->GetXmin(), axis->GetXmax(), yMin, yMax,
                     {comparison[0].get(), comparison[1].get()}, "EP SAME",
                     MakeRatio(*comparison[0], *comparison[1]), axis->GetXmin());
    }
  }
}

void WriteMassDcaComparisons(TFile& output, const std::vector<CutInputs>& cuts,
                             const char* histogramName, const char* directoryName,
                             const char* canvasTitle, const char* yTitle, const char* definition)
{
  std::array<std::string, dcaCutLimitsCm.size() + 1> orderedCuts;
  orderedCuts[0] = baselineCutName;
  for (size_t i = 0; i < dcaCutLimitsCm.size(); ++i) {
    orderedCuts[i + 1] = std::string(singleMuonDcaCutPrefix) + dcaCutLimitsCm[i].first;
  }
  constexpr std::array<Color_t, dcaCutLimitsCm.size() + 1> colors{
    kBlack, kBlue + 1, kRed + 1, kGreen + 2, kOrange + 7, kViolet - 6, kCyan + 2, kMagenta - 3
  };
  constexpr std::array<Style_t, dcaCutLimitsCm.size() + 1> markers{
    kFullCircle, kFullSquare, kFullDiamond, kFullCross, kFullCrossX, kFullStar, kFullDoubleDiamond, kFullDotLarge
  };
  std::array<bool, dcaCutLimitsCm.size() + 1> available{};
  for (size_t i = 0; i < orderedCuts.size(); ++i) {
    available[i] = std::any_of(cuts.begin(), cuts.end(),
                               [&](const auto& cut) { return cut.cut == orderedCuts[i]; });
  }
  if (std::none_of(available.begin(), available.end(), [](bool present) { return present; })) return;

  auto* comparisonOutput = output.mkdir(directoryName);
  TDirectory::TContext context(comparisonOutput);
  TNamed("definition", definition).Write();
  for (size_t state = 0; state < states.size(); ++state) {
    auto* stateOutput = comparisonOutput->mkdir(states[state]);
    for (const auto& pt : MassPtIntervals()) {
      auto* destination = stateOutput->mkdir(pt.directory);
      TDirectory::TContext ptContext(destination);
      std::array<std::unique_ptr<TH1>, dcaCutLimitsCm.size() + 1> spectra;
      const TAxis* referenceAxis = nullptr;
      double yMin = 0.0, yMax = 0.0;
      for (size_t i = 0; i < orderedCuts.size(); ++i) {
        if (!available[i]) continue;
        const TString path = TString(orderedCuts[i].c_str()) + "/mass/" + pt.directory + "/" +
                             histogramName + "/" + states[state];
        auto& source = Require<TH1>(output, path);
        auto* spectrum = static_cast<TH1*>(source.Clone(orderedCuts[i].c_str()));
        spectra[i].reset(spectrum);
        spectrum->SetDirectory(nullptr);
        spectrum->SetMarkerColor(colors[i]);
        spectrum->SetLineColor(colors[i]);
        spectrum->SetMarkerStyle(markers[i]);
        spectrum->SetMarkerSize(0.75);
        if (referenceAxis) CheckSameAxis(*referenceAxis, *spectrum->GetXaxis());
        else referenceAxis = spectrum->GetXaxis();
        for (int bin = 1; bin <= spectrum->GetNbinsX(); ++bin) {
          const double count = spectrum->GetBinContent(bin), error = spectrum->GetBinError(bin);
          yMin = std::min(yMin, count - error);
          yMax = std::max(yMax, count + error);
        }
      }

      TCanvas canvas("comparison", canvasTitle, 1000, 740);
      canvas.SetMargin(0.15, 0.06, 0.13, 0.065);
      canvas.SetTicks(1, 1);
      canvas.SetGrid(0, 0);
      constexpr double annotationBottom = 0.63, annotationTop = 0.915;
      const double span = yMax > yMin ? yMax - yMin : 1.0;
      const double frameMin = yMin < 0.0 ? yMin - 0.07 * span : 0.0;
      const double bottom = canvas.GetBottomMargin();
      const double dataFraction = (annotationBottom - 0.025 - bottom) / (1.0 - canvas.GetTopMargin() - bottom);
      const double frameMax = frameMin + std::max(yMax - frameMin, 0.10 * span) / dataFraction;
      auto* frame = canvas.DrawFrame(referenceAxis->GetXmin(), frameMin, referenceAxis->GetXmax(), frameMax);
      frame->SetStats(false);
      frame->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
      frame->GetYaxis()->SetTitle(yTitle);
      frame->GetYaxis()->SetTitleOffset(1.45);
      for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
        axis->SetTitleSize(0.047);
        axis->SetLabelSize(0.040);
        axis->SetNdivisions(510);
      }

      TLegend legend(0.72, annotationBottom, 0.92, annotationTop);
      legend.SetBorderSize(1);
      legend.SetLineColor(kGray + 1);
      legend.SetFillColor(kWhite);
      legend.SetTextSize(0.027);
      for (size_t i = 0; i < spectra.size(); ++i) {
        if (!spectra[i]) continue;
        spectra[i]->Draw("EP SAME");
        legend.AddEntry(spectra[i].get(), DcaSelectionLabel(orderedCuts[i]).Data(), "lep");
      }
      legend.Draw();

      TPaveText annotation(0.17, annotationBottom, 0.71, annotationTop, "NDC");
      annotation.SetBorderSize(1);
      annotation.SetLineColor(kGray + 1);
      annotation.SetFillColor(kWhite);
      annotation.SetMargin(0.01);
      annotation.SetTextAlign(12);
      annotation.SetTextFont(42);
      annotation.SetTextSize(0.027);
      annotation.AddText(Form("%s  |  %s", collisionLabel, ttcaLabels[state]));
      annotation.AddText(trackTypeLabel);
      annotation.AddText(muonKinematicsLabel);
      annotation.AddText(dimuonRapidityLabel);
      annotation.AddText(muonRabsLabel);
      annotation.AddText(matchingLabel);
      annotation.AddText(PtLabel(pt.low, pt.high).Data());
      annotation.Draw();
      canvas.RedrawAxis();
      canvas.Write();
    }
  }
}

std::unique_ptr<TH1D> ProjectTruthCounts(TFile& mc, const TString& path, const char* name)
{
  std::unique_ptr<THnSparse> input(&Require<THnSparse>(mc, path));
  auto& sparse = *input;
  for (const auto edge : ptEdges) RequireAxisEdge(*sparse.GetAxis(1), edge);
  // Integrate the regular mass bins as in the generated-yield calculation.
  sparse.GetAxis(0)->SetRange(1, sparse.GetAxis(0)->GetNbins());
  TDirectory::TContext context(nullptr);
  std::unique_ptr<TH1D> native(sparse.Projection(1, "E"));
  auto* rebinned = static_cast<TH1D*>(native->Rebin(ptEdges.size() - 1, name, ptEdges.data()));
  rebinned->SetDirectory(nullptr);
  rebinned->GetXaxis()->SetTitle("#it{p}_{T,#mu#mu} (GeV/#it{c})");
  return std::unique_ptr<TH1D>(rebinned);
}

void WriteMcPeakFitCanvas(TH1D& mass, TF1& function, const CutInputs& cut, size_t state,
                          const char* mesonLabel, double ptLow, double ptHigh, bool accepted)
{
  const TString title = TString(mesonLabel) + " truth-matched MC mass fit";
  TCanvas canvas("comparison", title, 950, 720);
  canvas.SetMargin(0.15, 0.06, 0.13, 0.065);
  canvas.SetTicks(1, 1);
  canvas.SetGrid(0, 0);
  const double xMin = function.GetXmin() - 0.08;
  const double xMax = function.GetXmax() + 0.08;
  double yMax = 1.0;
  for (int bin = 1; bin <= mass.GetNbinsX(); ++bin) {
    const double x = mass.GetBinCenter(bin);
    if (x >= xMin && x <= xMax) {
      yMax = std::max(yMax, mass.GetBinContent(bin) + mass.GetBinError(bin));
    }
  }
  auto* frame = canvas.DrawFrame(xMin, 0.0, xMax, 1.7 * yMax);
  frame->SetStats(false);
  frame->GetXaxis()->SetTitle(mass.GetXaxis()->GetTitle());
  frame->GetYaxis()->SetTitle("Truth-matched counts / mass bin");
  frame->GetYaxis()->SetTitleOffset(1.45);
  for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
    axis->SetTitleSize(0.047);
    axis->SetLabelSize(0.040);
  }
  StyleSeries(mass, mass, state);
  mass.Draw("EP SAME");
  function.SetLineColor(kRed + 1);
  function.Draw("SAME");

  TLegend legend(0.70, 0.77, 0.93, 0.915);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(0.028);
  const TString dcaLabel = DcaSelectionLabel(cut.cut);
  if (!dcaLabel.IsNull()) legend.SetHeader(dcaLabel.Data(), "C");
  legend.AddEntry(&mass, ttcaLabels[state], "lep");
  legend.AddEntry(&function, accepted ? "Crystal Ball fit" : "Fit not accepted", "l");
  legend.Draw();

  TPaveText annotation(0.17, 0.66, 0.69, 0.915, "NDC");
  annotation.SetBorderSize(0);
  annotation.SetFillStyle(0);
  annotation.SetTextAlign(12);
  annotation.SetTextFont(42);
  annotation.SetTextSize(0.027);
  annotation.AddText(Form("%s MC  |  %s", mesonLabel, collisionLabel));
  annotation.AddText(trackTypeLabel);
  annotation.AddText(muonKinematicsLabel);
  annotation.AddText(dimuonRapidityLabel);
  annotation.AddText(muonRabsLabel);
  annotation.AddText(matchingLabel);
  annotation.AddText(PtLabel(ptLow, ptHigh).Data());
  annotation.Draw();
  canvas.RedrawAxis();
  canvas.Write();
}

std::unique_ptr<TH1D> ProjectFittedReconstructedCounts(TFile& mc, const TString& path,
                                                       const char* meson, const char* label,
                                                       const CutInputs& cut, size_t state,
                                                       TDirectory& output, TH1D& fitAccepted)
{
  std::unique_ptr<THnSparse> sparse(&Require<THnSparse>(mc, path));
  const auto& ptAxis = *sparse->GetAxis(1);
  std::vector<int> ptBins;
  for (const double edge : ptEdges) ptBins.push_back(RequireAxisEdge(ptAxis, edge));
  auto* fitDirectory = output.mkdir("mc_peak_fit");
  TDirectory::TContext detached(nullptr);
  std::unique_ptr<TH2D> massPt(sparse->Projection(1, 0, "E"));
  massPt->SetDirectory(nullptr);
  auto counts = std::make_unique<TH1D>("reconstructed",
    ";#it{p}_{T,#mu#mu} (GeV/#it{c});Truth-matched counts in the mass window",
    ptEdges.size() - 1, ptEdges.data());
  counts->SetDirectory(nullptr);

  for (int bin = 1; bin <= counts->GetNbinsX(); ++bin) {
    const double low = ptEdges[bin - 1], high = ptEdges[bin];
    std::unique_ptr<TH1D> mass(massPt->ProjectionX("mass", ptBins[bin - 1], ptBins[bin] - 1, "e"));
    mass->SetDirectory(nullptr);
    mass->SetStats(false);
    mass->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
    auto* destination = fitDirectory->mkdir(Form("Pt_%.2fto%.2f", low, high));
    TDirectory::TContext context(destination);
    std::unique_ptr<TF1> function(MakeMcCrystalBallMassFunction(*mass, meson, "mc_peak"));
    TFitResultPtr result;
    if (function && mass->GetEntries() >= minMcFitEntries) {
      result = mass->Fit(function.get(), "BSRQN");
    }
    const int status = result.Get() ? result->Status() : static_cast<int>(result);
    bool accepted = false;
    mass->Write("mass");
    if (result.Get()) {
      result->Write("fitResult");
      const double mean = result->Parameter(1), sigma = result->Parameter(2);
      TParameter<double>("mean", mean).Write();
      TParameter<double>("sigma", sigma).Write();
      if (status == 0 && result->IsValid() && result->Ndf() > 0 &&
          std::isfinite(mean) && std::isfinite(sigma) && sigma > 0.0) {
        const int first = mass->GetXaxis()->FindFixBin(mean - mcPeakWindowSigmas * sigma);
        const int last = mass->GetXaxis()->FindFixBin(mean + mcPeakWindowSigmas * sigma);
        if (first >= 1 && last <= mass->GetNbinsX() && last >= first) {
          double error = 0.0;
          const double value = mass->IntegralAndError(first, last, error);
          if (std::isfinite(value) && value >= 0.0 && std::isfinite(error)) {
            accepted = true;
            counts->SetBinContent(bin, value);
            counts->SetBinError(bin, error);
            TParameter<int>("first_mass_bin", first).Write();
            TParameter<int>("last_mass_bin", last).Write();
          }
        }
      }
    }
    if (function) {
      function->Write("fit_function");
      WriteMcPeakFitCanvas(*mass, *function, cut, state, label, low, high, accepted);
    }
    TParameter<int>("status", status).Write();
    fitAccepted.SetBinContent(bin, accepted);
    if (!accepted) std::cerr << path << ": MC mass fit rejected for pT " << low << "-" << high
                            << " (status " << status << ")\n";
  }
  return counts;
}

std::pair<double, double> AcceptanceEfficiency(double generated, double reconstructed,
                                              double generatedError, double reconstructedError)
{
  if (!(generated > 0.0) || !(reconstructed >= 0.0)) return {0.0, 0.0};

  const double efficiency = reconstructed / generated;
  // Use the standard weighted-binomial variance for a reconstructed subset.
  const double recVariance = reconstructedError * reconstructedError;
  const double genVariance = generatedError * generatedError;
  const double variance = (1.0 - 2.0 * efficiency) * recVariance + efficiency * efficiency * genVariance;
  const double error = reconstructed <= generated ? std::sqrt(std::abs(variance)) / generated
      : std::hypot(std::sqrt(recVariance), efficiency * std::sqrt(genVariance)) / generated;
  return {efficiency, error};
}

void WriteSingleYieldCanvas(const TGraphErrors& spectrum, const CutInputs& cut, size_t state,
                            const char* name, const TString& title,
                            const char* xTitle, const char* yTitle)
{
  const double ptMax = ptEdges.back();
  TGraphErrors visible(spectrum);
  RemovePointsOutsidePlotRange(visible, firstVisibleYieldPt, ptMax);
  double yMin = 0.0, yMax = 0.0;
  for (int point = 0; point < visible.GetN(); ++point) {
    const double value = visible.GetPointY(point);
    const double error = visible.GetErrorY(point);
    yMin = std::min(yMin, value - error);
    yMax = std::max(yMax, value + error);
  }

  TCanvas canvas(name, title, 950, 720);
  canvas.SetMargin(0.15, 0.06, 0.13, 0.065);
  canvas.SetTicks(1, 1);
  canvas.SetGrid(0, 0);
  const double span = yMax > yMin ? yMax - yMin : 1.0;
  const double frameMin = yMin < 0.0 ? yMin - 0.07 * span : 0.0;
  constexpr double annotationBottom = 0.66, annotationTop = 0.915;
  const double bottom = canvas.GetBottomMargin();
  const double dataFraction = (annotationBottom - 0.025 - bottom) / (1.0 - canvas.GetTopMargin() - bottom);
  const double frameMax = frameMin + std::max(yMax - frameMin, 0.10 * span) / dataFraction;
  auto* frame = canvas.DrawFrame(ptEdges.front(), frameMin, ptMax, frameMax);
  frame->SetStats(false);
  frame->GetXaxis()->SetTitle(xTitle);
  frame->GetYaxis()->SetTitle(yTitle);
  frame->GetYaxis()->SetTitleOffset(1.45);
  for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
    axis->SetTitleSize(0.047);
    axis->SetLabelSize(0.040);
    axis->SetNdivisions(510);
  }
  if (visible.GetN() > 0) visible.Draw("PZ SAME");

  TLegend legend(0.72, 0.805, 0.92, annotationTop);
  legend.SetBorderSize(1);
  legend.SetLineColor(kGray + 1);
  legend.SetFillColor(kWhite);
  legend.SetTextSize(0.033);
  const TString dcaLabel = DcaSelectionLabel(cut.cut);
  if (!dcaLabel.IsNull()) legend.SetHeader(dcaLabel.Data(), "C");
  legend.AddEntry(&visible, ttcaLabels[state], "lep");
  legend.Draw();

  TPaveText annotation(0.17, annotationBottom, 0.71, annotationTop, "NDC");
  annotation.SetBorderSize(1);
  annotation.SetLineColor(kGray + 1);
  annotation.SetFillColor(kWhite);
  annotation.SetMargin(0.01);
  annotation.SetTextAlign(12);
  annotation.SetTextFont(42);
  annotation.SetTextSize(0.027);
  annotation.AddText(Form("%s  |  %s", title.Data(), collisionLabel));
  annotation.AddText(trackTypeLabel);
  annotation.AddText(muonKinematicsLabel);
  annotation.AddText(dimuonRapidityLabel);
  annotation.AddText(muonRabsLabel);
  annotation.AddText(matchingLabel);
  annotation.AddText(PtLabel(firstVisibleYieldPt, ptMax).Data());
  annotation.Draw();
  canvas.RedrawAxis();
  canvas.Write();
}

void WriteYieldComparisons(TDirectory& output, TFile& fits, TFile& yields,
                           const TString& mcPath, const CutInputs& cut)
{
  auto* yieldOutput = output.mkdir("yield");
  const char* ptTitle = "#it{p}_{T,#mu#mu} (GeV/#it{c})";
  const char* rawDensityTitle = "#it{N}_{raw}/#Delta#it{p}_{T} ((GeV/#it{c})^{-1})";
  const char* correctedDensityTitle = "(1/#it{N}_{evt}) d#it{N}_{corr}/d#it{p}_{T} ((GeV/#it{c})^{-1})";
  for (const auto& [meson, truth, label, vm] : mesonSpecs) {
    const TString rawTitle = TString(label) + " raw yield per #it{p}_{T}";
    const TString correctedTitle = TString(label) + " corrected yield";
    auto* mesonOutput = yieldOutput->mkdir(meson);
    TDirectory::TContext context(mesonOutput);
    std::array<TGraphErrors, states.size()> raw, rawDensity, corrected;
    for (size_t state = 0; state < states.size(); ++state) {
      auto* stateOutput = mesonOutput->mkdir(states[state]);
      TDirectory::TContext stateContext(stateOutput);
      TFile mc(mcPath, "READ");
      CheckFile(mc);
      const TString mcDir = cut.mc[state].c_str();
      auto generated = ProjectTruthCounts(mc, mcDir + "/Generated/sm/" + truth + "/uls/hs", "generated");
      const TString vmParent = mcDir + "/Generated/VM/";
      auto generatedAll = ProjectTruthCounts(mc, vmParent + "All/" + vm + "/hs", "generated_all");
      auto generatedAccepted = ProjectTruthCounts(mc, vmParent + "Acc/" + vm + "/hs", "generated_accepted");
      stateOutput->cd();
      TH1D mcFitAccepted("mc_fit_accepted", ";#it{p}_{T,#mu#mu} (GeV/#it{c});Accepted MC mass fit",
                         ptEdges.size() - 1, ptEdges.data());
      mcFitAccepted.SetDirectory(nullptr);
      auto reconstructed = ProjectFittedReconstructedCounts(mc, mcDir + "/Pair/sm/" + truth + "/uls/hs",
                                                            meson, label, cut, state, *stateOutput, mcFitAccepted);
      TH1D efficiency("acceptance_efficiency", ";#it{p}_{T,#mu#mu} (GeV/#it{c});#it{A} #times #varepsilon",
                      ptEdges.size() - 1, ptEdges.data());
      efficiency.SetDirectory(nullptr);
      TH1D fitStatus("fit_status", ";#it{p}_{T,#mu#mu} (GeV/#it{c});Fit status (-1: missing)",
                     ptEdges.size() - 1, ptEdges.data());
      fitStatus.SetDirectory(nullptr);
      auto& rawGraph = raw[state];
      rawGraph.SetName(states[state]);
      StyleSeries(rawGraph, rawGraph, state);
      auto& rawDensityGraph = rawDensity[state];
      rawDensityGraph.SetName(states[state]);
      rawDensityGraph.SetTitle(Form(";%s;%s", ptTitle, rawDensityTitle));
      StyleSeries(rawDensityGraph, rawDensityGraph, state);
      auto& graph = corrected[state];
      graph.SetName(states[state]);
      StyleSeries(graph, graph, state);
      for (int bin = 1; bin <= efficiency.GetNbinsX(); ++bin) {
        const double low = efficiency.GetXaxis()->GetBinLowEdge(bin);
        const double high = efficiency.GetXaxis()->GetBinUpEdge(bin);
        const double width = high - low;
        const double x = efficiency.GetXaxis()->GetBinCenter(bin);
        const TString realBin = Form("%s/Pt_%.2fto%.2f", cut.real[state].c_str(), low, high);
        auto* result = dynamic_cast<TFitResult*>(fits.Get(realBin + "/fitResult"));
        const auto* accepted = dynamic_cast<TParameter<int>*>(fits.Get(realBin + "/tailSeedFitAccepted"));
        if (accepted && accepted->GetVal() == 0 && std::string(meson) == "omega") {
          std::cerr << realBin << ": no accepted Crystal Ball tail-seed trial\n";
        }
        fitStatus.SetBinContent(bin, result ? result->Status() : -1);
        if ((!result || result->Status() != 0) && std::string(meson) == "omega") {
          std::cerr << realBin << ": Crystal Ball fit status " << fitStatus.GetBinContent(bin) << '\n';
        }
        auto* value = dynamic_cast<TParameter<double>*>(yields.Get(realBin + "/" + meson + "_yield"));
        auto* error = dynamic_cast<TParameter<double>*>(yields.Get(realBin + "/" + meson + "_yield_err"));
        const double gen = generated->GetBinContent(bin);
        const double rec = reconstructed->GetBinContent(bin);
        const auto [accEff, accEffError] =
          AcceptanceEfficiency(gen, rec, generated->GetBinError(bin), reconstructed->GetBinError(bin));
        if (mcFitAccepted.GetBinContent(bin) == 1.0 && gen > 0.0 && rec >= 0.0) {
          efficiency.SetBinContent(bin, accEff);
          efficiency.SetBinError(bin, accEffError);
          if (rec > gen) std::cerr << mcDir << " " << meson << " " << low << "-" << high
                                   << ": Nrec > Ngen (pT migration or normalization)\n";
        }
        if (!value || !error || !std::isfinite(value->GetVal()) || !std::isfinite(error->GetVal())) {
          std::cerr << realBin << " " << meson << ": missing or non-finite yield\n";
          continue;
        }
        int point = rawGraph.GetN();
        rawGraph.SetPoint(point, x, value->GetVal());
        rawGraph.SetPointError(point, width / 2.0, error->GetVal());
        rawDensityGraph.SetPoint(point, x, value->GetVal() / width);
        rawDensityGraph.SetPointError(point, width / 2.0, error->GetVal() / width);
        if (mcFitAccepted.GetBinContent(bin) != 1.0) continue;
        if (!(accEff > 0.0)) {
          std::cerr << realBin << " " << meson << ": non-positive A*epsilon\n";
          continue;
        }
        const double denominator = cut.events[state] * width * accEff;
        const double correctedValue = value->GetVal() / denominator;
        const double correctedError = std::hypot(error->GetVal() / denominator,
                                                 correctedValue * accEffError / accEff);
        point = graph.GetN();
        graph.SetPoint(point, x, correctedValue);
        graph.SetPointError(point, width / 2.0, correctedError);
      }
      generated->Write();
      generatedAll->Write();
      generatedAccepted->Write();
      reconstructed->Write();
      mcFitAccepted.Write();
      efficiency.Write();
      fitStatus.Write();
      rawGraph.Write("raw");
      rawDensityGraph.Write("raw_per_pt");
      WriteSingleYieldCanvas(rawDensityGraph, cut, state, "raw_per_pt_canvas", rawTitle, ptTitle, rawDensityTitle);
      graph.Write("corrected");
      WriteSingleYieldCanvas(graph, cut, state, "corrected_canvas", correctedTitle, ptTitle, correctedDensityTitle);
    }
    const double ptMax = ptEdges.back();
    const TString ptLabel = PtLabel(firstVisibleYieldPt, ptMax);
    const auto drawYield = [&](const char* directory, const TString& title, const char* yTitle,
                               const std::array<TGraphErrors, states.size()>& spectra) {
      auto visible = spectra;
      double yMin = 0.0, yMax = 0.0;
      for (auto& graph : visible) {
        RemovePointsOutsidePlotRange(graph, firstVisibleYieldPt, ptMax);
        for (int point = 0; point < graph.GetN(); ++point) {
          const double value = graph.GetPointY(point);
          const double error = graph.GetErrorY(point);
          yMin = std::min(yMin, value - error);
          yMax = std::max(yMax, value + error);
        }
      }
      DrawComparison(*mesonOutput->mkdir(directory), title, cut.cut.c_str(), ptLabel, ptTitle, yTitle,
                     ptEdges.front(), ptMax, yMin, yMax, {&visible[0], &visible[1]}, "PZ SAME",
                     MakeRatio(spectra[0], spectra[1]), firstVisibleYieldPt);
    };
    drawYield("raw_comparison", TString(label) + " raw yield", "Fitted yield / #it{p}_{T} bin", raw);
    drawYield("raw_per_pt_comparison", rawTitle, rawDensityTitle, rawDensity);
    drawYield("corrected_comparison", correctedTitle, correctedDensityTitle, corrected);
  }
}
void WriteMcCorrectionCanvas(TDirectory& output, const McCorrectionPlot& plot,
                             const CutInputs& cut, size_t state,
                             std::array<TGraphErrors, mesonSpecs.size()>& spectra)
{
  TDirectory::TContext context(&output);
  const char* xTitle = "#it{p}_{T,#mu#mu} (GeV/#it{c})";
  constexpr double annotationBottom = 0.70, annotationTop = 0.915;
  TCanvas canvas(Form("%s_canvas", plot.key), plot.title, 950, 720);
  canvas.SetMargin(0.15, 0.06, 0.13, 0.065);
  canvas.SetTicks(1, 1);
  canvas.SetGrid(0, 0);

  double yMax = 0.0;
  for (const auto& graph : spectra) {
    for (int point = 0; point < graph.GetN(); ++point) {
      yMax = std::max(yMax, graph.GetPointY(point) + graph.GetErrorY(point));
    }
  }
  const double bottom = canvas.GetBottomMargin();
  const double fraction = (annotationBottom - 0.025 - bottom) / (1.0 - canvas.GetTopMargin() - bottom);
  auto* frame = canvas.DrawFrame(ptEdges.front(), 0.0, ptEdges.back(), std::max(yMax, 0.01) / fraction);
  frame->SetStats(false);
  frame->GetXaxis()->SetTitle(xTitle);
  frame->GetYaxis()->SetTitle(plot.yTitle);
  frame->GetYaxis()->SetTitleOffset(1.45);
  for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
    axis->SetTitleSize(0.047);
    axis->SetLabelSize(0.040);
    axis->SetNdivisions(510);
  }

  TLegend legend(0.70, 0.77, 0.92, annotationTop);
  legend.SetBorderSize(1);
  legend.SetLineColor(kGray + 1);
  legend.SetFillColor(kWhite);
  legend.SetTextSize(0.031);
  legend.SetHeader(ttcaLabels[state], "C");
  for (size_t j = 0; j < spectra.size(); ++j) {
    auto& graph = spectra[j];
    graph.SetName(Form("%s_%s", plot.key, mesonSpecs[j][0]));
    graph.SetTitle(Form(";%s;%s", xTitle, plot.yTitle));
    StyleSeries(graph, graph, j);
    const Color_t color = j == 0 ? kBlue + 1 : kRed + 1;
    graph.SetMarkerColor(color);
    graph.SetLineColor(color);
    graph.Write();
    if (graph.GetN() > 0) graph.Draw("PZ SAME");
    legend.AddEntry(&graph, Form("%s #rightarrow #mu^{+}#mu^{-}", mesonSpecs[j][2]), "lep");
  }
  legend.Draw();

  TPaveText annotation(0.17, annotationBottom, 0.69, annotationTop, "NDC");
  annotation.SetBorderSize(0);
  annotation.SetFillStyle(0);
  annotation.SetTextAlign(12);
  annotation.SetTextFont(42);
  annotation.SetTextSize(0.027);
  annotation.AddText(Form("MC  |  %s", collisionLabel));
  annotation.AddText(trackTypeLabel);
  annotation.AddText(DcaSelectionLabel(cut.cut).Data());
  annotation.AddText(muonKinematicsLabel);
  annotation.AddText(muonRabsLabel);
  annotation.AddText(matchingLabel);
  annotation.Draw();
  canvas.RedrawAxis();
  canvas.Write();
}

void WriteMcCorrectionComparisons(TDirectory& output, const CutInputs& cut)
{
  auto* plotOutput = output.mkdir("mc_acceptance_efficiency");
  TDirectory::TContext context(plotOutput);
  TNamed("definition",
         "A = generated_accepted / generated_all; efficiency = reconstructed / generated_accepted; "
         "A times efficiency = reconstructed / generated_all. "
         "Denominators are Generated/VM/Acc and Generated/VM/All. Reconstructed counts use accepted MC mass fits.").Write();

  for (size_t state = 0; state < states.size(); ++state) {
    auto* stateOutput = plotOutput->mkdir(states[state]);
    std::array<std::array<TGraphErrors, mesonSpecs.size()>, mcCorrectionPlots.size()> spectra;
    for (size_t j = 0; j < mesonSpecs.size(); ++j) {
      const TString path = Form("yield/%s/%s/", mesonSpecs[j][0], states[state]);
      const auto& all = Require<TH1>(output, path + "generated_all");
      const auto& acc = Require<TH1>(output, path + "generated_accepted");
      const auto& rec = Require<TH1>(output, path + "reconstructed");
      const auto& fitAccepted = Require<TH1>(output, path + "mc_fit_accepted");
      for (int bin = 1; bin <= all.GetNbinsX(); ++bin) {
        const bool validFit = fitAccepted.GetBinContent(bin) == 1.0;
        const auto addRatio = [&](TGraphErrors& graph, const TH1& numerator, const TH1& denominator) {
          const double num = numerator.GetBinContent(bin), den = denominator.GetBinContent(bin);
          if (!(den > 0.0) || !(num >= 0.0)) return;
          const auto [value, error] =
            AcceptanceEfficiency(den, num, denominator.GetBinError(bin), numerator.GetBinError(bin));
          if (!std::isfinite(value) || !std::isfinite(error)) return;
          const int point = graph.GetN();
          graph.SetPoint(point, all.GetBinCenter(bin), value);
          graph.SetPointError(point, all.GetBinWidth(bin) / 2.0, error);
        };
        addRatio(spectra[0][j], acc, all);
        if (validFit) {
          addRatio(spectra[1][j], rec, acc);
          addRatio(spectra[2][j], rec, all);
        }
      }
    }
    for (size_t j = 0; j < mcCorrectionPlots.size(); ++j) {
      WriteMcCorrectionCanvas(*stateOutput, mcCorrectionPlots[j], cut, state, spectra[j]);
    }
  }
}

void WriteInclusiveDcaComparisons(TFile& output, TFile& fits, TFile& yields,
                                 const std::vector<CutInputs>& cuts)
{
  std::vector<std::pair<const CutInputs*, double>> scan;
  for (const auto& [suffix, limitCm] : dcaCutLimitsCm) {
    const std::string key = std::string(singleMuonDcaCutPrefix) + suffix;
    const auto cut = std::find_if(cuts.begin(), cuts.end(), [&](const auto& values) { return values.cut == key; });
    if (cut != cuts.end()) scan.emplace_back(&*cut, limitCm);
  }
  if (scan.empty()) return;

  auto* scanOutput = output.mkdir("inclusive_pt_dca");
  TDirectory::TContext context(scanOutput);
  TNamed("yield_definition", "Inclusive mass-fit Nraw / (selected Real events * (sum Nrec / sum Ngen)), pT in [0,10) GeV/c").Write();
  TNamed("dca_axis", "Single-muon DCA upper limit in cm; baseline excluded").Write();
  TNamed("fit_accepted_definition", "1: fit accepted and consistent; 0: rejected or inconsistent; -1: missing acceptance flag").Write();
  TNamed("fit_function_matches_result_definition", "1: matching parameters; 0: different parameters; -1: missing fit object").Write();
  const TString ptDirectory = InclusivePtDirectoryName();
  const int nCuts = static_cast<int>(scan.size());
  std::array<std::array<TGraphErrors, states.size()>, mesonSpecs.size()> corrected;
  bool hasRejectedFit = false;
  for (size_t state = 0; state < states.size(); ++state) {
    TH1D fitStatus(Form("fit_status_%s", states[state]), "Inclusive fit status (-1: missing)",
                   nCuts, 0.5, nCuts + 0.5);
    TH1D matches(Form("fit_function_matches_result_%s", states[state]), "Inclusive fit parameter agreement",
                 nCuts, 0.5, nCuts + 0.5);
    TH1D acceptedFit(Form("fit_accepted_%s", states[state]), "Inclusive fit acceptance",
                     nCuts, 0.5, nCuts + 0.5);
    for (int i = 0; i < nCuts; ++i) {
      const auto& [candidate, limitCm] = scan[i];
      const auto& cut = *candidate;
      const TString fitPath = TString(cut.real[state].c_str()) + "/" + ptDirectory + "/";
      const auto* function = dynamic_cast<TF1*>(fits.Get(fitPath + "totalfit"));
      const auto* result = dynamic_cast<TFitResult*>(fits.Get(fitPath + "fitResult"));
      int agreement = -1;
      if (function && result) {
        agreement = function->GetNpar() == static_cast<int>(result->NPar());
        for (int par = 0; agreement && par < function->GetNpar(); ++par) {
          const double value = function->GetParameter(par);
          agreement = std::abs(value - result->Parameter(par)) <= edgeTolerance * std::max(1.0, std::abs(value));
        }
      }
      const auto* accepted = dynamic_cast<TParameter<int>*>(fits.Get(fitPath + "tailSeedFitAccepted"));
      const bool useYield = accepted && accepted->GetVal() == 1 && agreement == 1 && result->Status() == 0;
      const TString cutLabel = Form("%.2f", limitCm);
      fitStatus.GetXaxis()->SetBinLabel(i + 1, cutLabel);
      matches.GetXaxis()->SetBinLabel(i + 1, cutLabel);
      acceptedFit.GetXaxis()->SetBinLabel(i + 1, cutLabel);
      fitStatus.SetBinContent(i + 1, result ? result->Status() : -1);
      matches.SetBinContent(i + 1, agreement);
      acceptedFit.SetBinContent(i + 1, accepted ? static_cast<int>(useYield) : -1);
      if (!useYield) {
        hasRejectedFit = true;
        std::cerr << fitPath << ": inclusive fit omitted from DCA comparison\n";
        continue;
      }

      for (size_t j = 0; j < mesonSpecs.size(); ++j) {
        const char* meson = mesonSpecs[j][0];
        const auto* raw = dynamic_cast<TParameter<double>*>(yields.Get(fitPath + meson + "_yield"));
        const auto* rawError = dynamic_cast<TParameter<double>*>(yields.Get(fitPath + meson + "_yield_err"));
        if (!raw || !rawError) continue;

        const TString mcPath = Form("%s/yield/%s/%s/", cut.cut.c_str(), meson, states[state]);
        const auto& generated = Require<TH1>(output, mcPath + "generated");
        const auto& reconstructed = Require<TH1>(output, mcPath + "reconstructed");
        const auto& mcFitAccepted = Require<TH1>(output, mcPath + "mc_fit_accepted");
        const int nPtBins = reconstructed.GetNbinsX();
        if (mcFitAccepted.Integral(1, nPtBins) != nPtBins) {
          std::cerr << mcPath << ": inclusive yield omitted because MC mass fits are incomplete\n";
          continue;
        }
        double genError = 0.0, recError = 0.0;
        const double gen = generated.IntegralAndError(1, generated.GetNbinsX(), genError);
        const double rec = reconstructed.IntegralAndError(1, reconstructed.GetNbinsX(), recError);
        const auto [efficiency, efficiencyError] = AcceptanceEfficiency(gen, rec, genError, recError);
        if (!(efficiency > 0.0)) continue;

        const double denominator = cut.events[state] * efficiency;
        const double value = raw->GetVal() / denominator;
        const double error = std::hypot(rawError->GetVal() / denominator, value * efficiencyError / efficiency);
        if (!std::isfinite(value) || !std::isfinite(error)) continue;

        auto& graph = corrected[j][state];
        const int point = graph.GetN();
        graph.SetPoint(point, limitCm, value);
        graph.SetPointError(point, 0.0, error);
      }
    }
    scanOutput->cd();
    fitStatus.Write();
    matches.Write();
    acceptedFit.Write();
  }

  const char* scanLabel = hasRejectedFit ? "DCA scan (rejected fits omitted)" : "DCA scan";
  const char* xTitle = "Single-muon DCA upper limit (cm)";
  const char* yTitle = "Corrected yield / selected event";
  const double xMin = 0.0, xMax = 1.05 * dcaCutLimitsCm.back().second;
  const TString ptLabel = PtLabel(ptEdges.front(), ptEdges.back());
  for (size_t j = 0; j < mesonSpecs.size(); ++j) {
    auto* destination = scanOutput->mkdir(mesonSpecs[j][0]);
    TDirectory::TContext mesonContext(destination);
    auto& spectra = corrected[j];
    double yMin = 0.0, yMax = 0.0;
    for (size_t state = 0; state < states.size(); ++state) {
      auto& graph = spectra[state];
      graph.SetName(states[state]);
      graph.SetTitle(Form(";%s;%s", xTitle, yTitle));
      StyleSeries(graph, graph, state);
      for (int point = 0; point < graph.GetN(); ++point) {
        const double value = graph.GetPointY(point);
        const double error = graph.GetErrorY(point);
        yMin = std::min(yMin, value - error);
        yMax = std::max(yMax, value + error);
      }
      graph.Write();
    }
    DrawComparison(*destination, TString(mesonSpecs[j][2]) + " inclusive corrected yield",
                   scanLabel, ptLabel, xTitle, yTitle, xMin, xMax, yMin, yMax,
                   {&spectra[0], &spectra[1]}, "PZ SAME", MakeRatio(spectra[0], spectra[1]), xMin);
  }
}
} // namespace

int main()
{
  try {
    gROOT->SetBatch(true);
    TH1::SetDefaultSumw2();
    SetMaking1DPtEdges(ptEdges);
    SetMaking1DAllPtRange(ptEdges.front(), ptEdges.back());
    SetMaking1DMassRebinFactor(massRebinFactor);
    SetLikeSignImageOutputEnabled(false);
    SetLikeSignOutputFileName(likeSignFile);
    SetLikeSignCollisionLabel(collisionLabel);
    SetLikeSignKinematicLabel(muonKinematicsLabel);
    SetLikeSignRapidityLabel(dimuonRapidityLabel);
    SetPeakFitCrystalBallImageOutputEnabled(false);
    SetPeakFitCrystalBallPol2PtMax(0.7);
    SetPeakFitCrystalBallSigmaSeeds(0.020, 0.020);

    std::vector<CutInputs> cuts;
    const TString inputDirectory = gSystem->WorkingDirectory();
    const TString realPath = inputDirectory + "/" + realInput;
    const TString mcPath = inputDirectory + "/" + mcInput;
    {
      TFile real(realPath, "READ");
      TFile mc(mcPath, "READ");
      CheckFile(real);
      CheckFile(mc);
      cuts = MatchCuts(real, mc);
    }
    if (gSystem->mkdir(outputDirectory) != 0 || !gSystem->ChangeDirectory(outputDirectory)) {
      throw std::runtime_error(std::string("Cannot create a new output directory: ") + outputDirectory);
    }
    // The existing stages resolve their output files relative to the current directory.
    ProjectRealMass(realPath, cuts);
    {
      TFile mass(projectedMassFile, "READ");
      CheckFile(mass);
      LikeSignMethod(&mass);
    }
    {
      TFile likeSign(likeSignFile, "READ");
      CheckFile(likeSign);
      PeakFit_CrystalBall(&likeSign, "LikeSignSig", peakFitFile, tailSeedRetryPtBins, stagedShapePtBin);
    }
    TFile fits(peakFitFile, "READ");
    CheckFile(fits);
    YieldCalcuration_CrystalBall(&fits, fittedYieldFile, "Data (LS Subtracted)");
    // Read the persisted mass histograms after the fit has modified its inputs in memory.
    TFile mass(projectedMassFile, "READ");
    TFile likeSign(likeSignFile, "READ");
    CheckFile(mass);
    CheckFile(likeSign);
    TFile yields(fittedYieldFile, "READ");
    CheckFile(yields);
    TFile output(comparisonFile, "CREATE");
    CheckFile(output);
    TNamed("collision", collisionLabel).Write();
    TNamed("track_type", trackTypeLabel).Write();
    TNamed("common_selection", Form("%s; %s; %s; %s", muonKinematicsLabel, dimuonRapidityLabel,
                                    muonRabsLabel, matchingLabel)).Write();
    TNamed("mass_definition", "SEPM, LikeSignSig = SEPM - LikeSignBG, LikeSignBG, and Rfactor from Real").Write();
    TNamed("corrected_yield_definition",
           "Nraw / (selected Real events * pT bin width * Aepsilon); dimuon decay channel").Write();
    TNamed("acceptance_efficiency_definition",
           "Truth-matched reconstructed counts within the endpoint-inclusive Crystal Ball mean +/- 3 sigma mass window "
           "divided by generated dimuons in the same pT bin and TTCA state. Rejected MC fits are omitted.").Write();
    TNamed("ttca_ratio_definition",
           "Displayed TTCA=true value divided by TTCA=false in each common bin. "
           "Bins with missing values or zero denominator are omitted. "
           "Ratio errors are propagated as independent; covariance between TTCA settings is unavailable.").Write();
    TNamed("uncertainties",
           "Raw-yield and MC uncertainties propagated as independent; TTCA sample covariance unavailable. "
           "MC ratios use weighted-binomial errors for Nrec <= Ngen, independent count errors otherwise. "
           "MC mass-window parameter uncertainties are not propagated.").Write();
    TNamed("real_input", realPath.Data()).Write();
    TNamed("mc_input", mcPath.Data()).Write();
    for (const auto& cut : cuts) {
      auto* cutOutput = output.mkdir(cut.cut.c_str());
      TDirectory::TContext context(cutOutput);
      const TString dcaLabel = DcaSelectionLabel(cut.cut);
      if (!dcaLabel.IsNull()) TNamed("dca_selection", dcaLabel.Data()).Write();
      for (size_t state = 0; state < states.size(); ++state) {
        TNamed(Form("real_%s", states[state]), cut.real[state].c_str()).Write();
        TNamed(Form("mc_%s", states[state]), cut.mc[state].c_str()).Write();
        TParameter<double>(Form("selected_events_%s", states[state]), cut.events[state]).Write();
      }
      WriteMassComparisons(*cutOutput, mass, likeSign, cut);
      WriteYieldComparisons(*cutOutput, fits, yields, mcPath, cut);
      WriteMcCorrectionComparisons(*cutOutput, cut);
    }
    WriteMassDcaComparisons(output, cuts, correlatedMassName, "correlated_mass_dca",
                            "Correlated dimuon mass vs single-muon DCA cut",
                            "Correlated pairs / selected event / mass bin",
                            "LikeSignSig = SEPM - LikeSignBG, per selected event per mass bin");
    WriteMassDcaComparisons(output, cuts, sepmMassName, "sepm_mass_dca",
                            "Same-event unlike-sign dimuon mass vs single-muon DCA cut",
                            "Same-event unlike-sign pairs / selected event / mass bin",
                            "SEPM, per selected event per mass bin");
    WriteInclusiveDcaComparisons(output, fits, yields, cuts);
    output.Close();
    std::cout << "Wrote " << outputDirectory << "/" << comparisonFile << " for " << cuts.size() << " cuts\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "TTCA comparison failed: " << error.what() << '\n';
    return 1;
  }
}
