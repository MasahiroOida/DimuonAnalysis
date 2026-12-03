// Build from the repository root with the command in README.md, then run
// ./macros/run_ttca_yield_comparison without arguments.
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <THnSparse.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include "myAnalysis.h"

extern char** environ;

namespace
{
bool gUseWithoutMFT = false;
bool gUseRapidity = true;
constexpr char kWeightedDataWorkerArgument[] = "--weighted-data-worker";
constexpr char kWeightedProjectionWorkerArgument[] = "--weighted-projection-worker";
constexpr char kDataMass1DFile[] = "Made1Dhist.root";
constexpr char kDataMass2DFile[] = "Made2Dhist.root";
constexpr int kTTCAProductionMassRebinFactor = 2;

enum class YieldExtractionMode {
  DataLikeSign,
  McTruthMatched
};

struct SampleDefinition {
  TString label;
  TString inputFile;
  TString ttcaOnDirectory;
  TString ttcaOffDirectory;
  TString outputDirectory;
  YieldExtractionMode extractionMode;
};

struct DataProjectionJob {
  TString directory;
  int firstRapidityBin;
  int endRapidityBin;
};

struct TTCAComparison {
  const char* numerator = "true";
  const char* baseline = "false";
  const char* collision = "";
  const char* trackType = "";
};

TString ComparisonObjectName(TString name, const TTCAComparison& comparison)
{
  name.ReplaceAll("ttca_false", "ttca_baseline");
  name.ReplaceAll("ttca_true", Form("ttca_%s", comparison.numerator));
  name.ReplaceAll("ttca_baseline", Form("ttca_%s", comparison.baseline));
  return name;
}

TString ComparisonRatioName(const TTCAComparison& comparison)
{
  return Form("ttca_%s_over_%s", comparison.numerator, comparison.baseline);
}

TString ComparisonRatioLabel(const TTCAComparison& comparison)
{
  return Form("TTCA %s / TTCA %s", comparison.numerator, comparison.baseline);
}

void DrawProductionAnnotation(const TTCAComparison& comparison,
                              const TString& sliceLabel = "",
                              const char* ptRangeLabel = "0.3 #leq #it{p}_{T,#mu#mu} < 10 GeV/#it{c}")
{
  if (!*comparison.collision) return;
  TLatex text;
  text.SetNDC();
  text.SetTextFont(42);
  text.SetTextSize(0.031);
  text.DrawLatex(0.17, 0.93, comparison.collision);
  text.DrawLatex(0.17, 0.89, comparison.trackType);
  text.DrawLatex(0.17, 0.85, ptRangeLabel);
  if (!sliceLabel.IsNull()) text.DrawLatex(0.17, 0.81, sliceLabel);
}

struct GraphPoint {
  double x = 0.0;
  double y = 0.0;
  double ex = 0.0;
  double ey = 0.0;
};

class WorkingDirectoryGuard
{
 public:
  WorkingDirectoryGuard()
    : mOriginalDirectory(gSystem->WorkingDirectory())
  {
  }

  ~WorkingDirectoryGuard()
  {
    gSystem->ChangeDirectory(mOriginalDirectory.Data());
  }

 private:
  TString mOriginalDirectory;
};

bool HasPairDirectory(TFile* inputFile, const TString& directoryName)
{
  if (!inputFile) {
    return false;
  }
  return inputFile->GetDirectory(Form("%s/Pair", directoryName.Data())) != nullptr;
}

bool HasMcTruthMatchedSignalInputs(TFile* inputFile, const TString& directoryName)
{
  if (!inputFile) {
    return false;
  }
  for (const TString particle : {TString("Omega2ll"), TString("Phi2ll")}) {
    const TString path = Form("%s/Pair/sm/%s/uls/hs",
                              directoryName.Data(),
                              particle.Data());
    if (!inputFile->Get(path)) {
      std::cerr << "Error: missing truth-matched MC signal input " << path << std::endl;
      return false;
    }
    const TString generatedPath = Form("%s/Generated/sm/%s/uls/hs",
                                       directoryName.Data(),
                                       particle.Data());
    auto* generated = dynamic_cast<THnSparse*>(inputFile->Get(generatedPath));
    if (!generated || generated->GetEntries() <= 0.0) {
      std::cerr << "Error: missing or empty generated MC input " << generatedPath << std::endl;
      return false;
    }
  }
  return true;
}

bool OpenInputFile(const TString& fileName, TFile*& inputFile)
{
  inputFile = TFile::Open(fileName, "READ");
  if (!inputFile || inputFile->IsZombie()) {
    std::cerr << "Error: could not open input file " << fileName << std::endl;
    if (inputFile) {
      inputFile->Close();
      delete inputFile;
      inputFile = nullptr;
    }
    return false;
  }
  return true;
}

int SpawnWeightedWorker(char* executablePath, const char* mode, pid_t& process,
                        const DataProjectionJob* job = nullptr)
{
  std::string workerMode = mode;
  char* workerArguments[] = {executablePath, workerMode.data(), nullptr, nullptr, nullptr, nullptr};
  if (!job) {
    return posix_spawnp(&process, executablePath, nullptr, nullptr, workerArguments, environ);
  }
  std::string directory = job->directory.Data();
  std::string firstBin = std::to_string(job->firstRapidityBin);
  std::string endBin = std::to_string(job->endRapidityBin);
  workerArguments[2] = directory.data();
  workerArguments[3] = firstBin.data();
  workerArguments[4] = endBin.data();
  return posix_spawnp(&process, executablePath, nullptr, nullptr, workerArguments, environ);
}

bool WaitForWeightedWorker(pid_t process, const TString& label)
{
  int status = 0;
  pid_t result;
  do {
    result = waitpid(process, &status, 0);
  } while (result == -1 && errno == EINTR);
  if (result == -1) {
    std::cerr << "Error: waiting for " << label << " failed: " << std::strerror(errno) << std::endl;
    return false;
  }
  if (WIFSIGNALED(status)) {
    std::cerr << "Error: " << label << " was terminated by signal " << WTERMSIG(status) << std::endl;
    return false;
  }
  if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
    std::cerr << "Error: " << label << " did not complete" << std::endl;
    return false;
  }
  return true;
}

std::vector<DataProjectionJob> PlanDataProjectionJobs(TFile& inputFile,
                                                       const std::vector<TString>& directories)
{
  const int nRapidityBins = static_cast<int>(GetMaking1DRapidityEdges().size()) - 1;
  if (!gUseRapidity) {
    std::vector<DataProjectionJob> jobs;
    for (const auto& directory : directories) jobs.push_back({directory, 0, 0});
    return jobs;
  }
  if (nRapidityBins < 1 || directories.empty()) return {};

  // Each projection scans all filled sparse bins. The uncompressed key sizes
  // estimate that work without loading the histograms in the coordinator.
  std::vector<double> projectionCost;
  for (const auto& directory : directories) {
    double bytes = 0.0;
    for (const char* eventClass : {"same", "mix"}) {
      for (const char* sign : {"uls", "lspp", "lsmm"}) {
        auto* parent = inputFile.GetDirectory(Form("%s/Pair/%s/%s", directory.Data(),
                                                   eventClass, sign));
        if (auto* key = parent ? parent->GetKey("hs") : nullptr) bytes += key->GetObjlen();
      }
    }
    projectionCost.push_back(std::max(1.0, bytes));
  }

  const long nCpu = std::max(1L, sysconf(_SC_NPROCESSORS_ONLN));
  const auto nDirectories = static_cast<long>(directories.size());
  const long nJobs = std::clamp(nCpu, nDirectories, nDirectories * nRapidityBins);
  std::vector<int> jobsPerDirectory(directories.size(), 1);
  for (long job = nDirectories; job < nJobs; ++job) {
    std::size_t next = 0;
    double largestCost = 0.0;
    for (std::size_t i = 0; i < directories.size(); ++i) {
      const double costPerJob = projectionCost[i] / jobsPerDirectory[i];
      if (jobsPerDirectory[i] < nRapidityBins && costPerJob > largestCost) {
        next = i;
        largestCost = costPerJob;
      }
    }
    ++jobsPerDirectory[next];
  }

  std::vector<DataProjectionJob> jobs;
  jobs.reserve(nJobs);
  for (std::size_t i = 0; i < directories.size(); ++i) {
    const int count = jobsPerDirectory[i];
    std::cout << "Data projection workers for " << directories[i] << ": " << count << std::endl;
    for (int j = 0; j < count; ++j) {
      jobs.push_back({directories[i], j * nRapidityBins / count,
                      (j + 1) * nRapidityBins / count});
    }
  }
  return jobs;
}

TString DataProjectionDirectory(const SampleDefinition& data, const DataProjectionJob& job)
{
  return data.outputDirectory + Form("/projection_%s_%d", job.directory.Data(), job.firstRapidityBin);
}

bool RunDataProjectionWorker(const SampleDefinition& data, const DataProjectionJob& job)
{
  const auto& directory = job.directory;
  TFile inputFile(data.inputFile, "READ");
  if (inputFile.IsZombie() || !HasPairDirectory(&inputFile, directory)) {
    std::cerr << "Error: missing input for Data projection: " << directory << std::endl;
    return false;
  }
  const TString outputDirectory = DataProjectionDirectory(data, job);
  if (gSystem->mkdir(outputDirectory, false) != 0) {
    std::cerr << "Error: could not create " << outputDirectory << std::endl;
    return false;
  }
  const TString mass2DPath = outputDirectory + "/" + kDataMass2DFile;
  const TString mass1DPath = outputDirectory + "/" + kDataMass1DFile;
  SetMaking1DOutputFileNames(mass2DPath, mass1DPath);
  Making1DfromHnSparse(&inputFile, directory, job.firstRapidityBin, job.endRapidityBin);

  TFile mass1D(mass1DPath, "READ");
  if (mass1D.IsZombie() || mass1D.TestBit(TFile::kRecovered) ||
      !mass1D.GetDirectory(directory)) return false;
  if (gUseRapidity) {
    auto* slices = mass1D.GetDirectory(directory + "/rapiditySlices");
    if (!slices || slices->GetListOfKeys()->GetSize() <
                   job.endRapidityBin - job.firstRapidityBin + (job.firstRapidityBin == 0 ? 2 : 0)) {
      return false;
    }
  }
  if (job.firstRapidityBin != 0) return true;
  TFile mass2D(mass2DPath, "READ");
  return !mass2D.IsZombie() && !mass2D.TestBit(TFile::kRecovered) && mass2D.GetDirectory(directory);
}

bool CopyDirectoryContents(TDirectory& sourceDirectory, TDirectory& destinationDirectory);

bool RunParallelDataProjections(char* executablePath, const SampleDefinition& data,
                                const std::vector<DataProjectionJob>& jobs)
{
  std::cout << "Running " << jobs.size() << " Data mass projection workers in parallel"
            << std::endl;
  std::vector<std::pair<pid_t, TString>> workers;
  workers.reserve(jobs.size());
  bool success = true;
  for (const auto& job : jobs) {
    const TString label = gUseRapidity
                            ? TString(Form("%s rapidity bins [%d, %d)", job.directory.Data(),
                                           job.firstRapidityBin, job.endRapidityBin))
                            : job.directory;
    pid_t process = 0;
    const int status = SpawnWeightedWorker(executablePath, kWeightedProjectionWorkerArgument,
                                           process, &job);
    if (status != 0) {
      std::cerr << "Error: could not start Data projection for " << label << ": "
                << std::strerror(status) << std::endl;
      success = false;
      break;
    }
    workers.emplace_back(process, label);
  }

  for (const auto& worker : workers) {
    success = WaitForWeightedWorker(worker.first, TString("Data projection ") + worker.second) &&
              success;
  }
  if (!success) return false;

  for (const char* fileName : {kDataMass1DFile, kDataMass2DFile}) {
    const TString outputPath = data.outputDirectory + "/" + fileName;
    TFile outputFile(outputPath, "CREATE");
    if (outputFile.IsZombie()) return false;
    // The first worker for each state also owns the inclusive pT projections.
    // The remaining workers contribute disjoint rapidity subdirectories.
    for (const auto& job : jobs) {
      const bool primary = job.firstRapidityBin == 0;
      if (!primary && std::strcmp(fileName, kDataMass2DFile) == 0) continue;
      const TString path = DataProjectionDirectory(data, job) + "/" + fileName;
      const TString directory = primary ? job.directory : job.directory + "/rapiditySlices";
      TFile inputFile(path, "READ");
      auto* source = inputFile.GetDirectory(directory);
      auto* destination = primary
                            ? (source ? outputFile.mkdir(directory, source->GetTitle()) : nullptr)
                            : outputFile.GetDirectory(directory);
      if (!source || !destination || !CopyDirectoryContents(*source, *destination)) {
        std::cerr << "Error: could not copy Data projection " << directory
                  << " from " << path << " to " << outputPath << std::endl;
        return false;
      }
    }
    outputFile.Close();
    if (outputFile.TestBit(TFile::kWriteError)) {
      std::cerr << "Error: could not write merged Data projections to " << outputPath << std::endl;
      return false;
    }
  }

  for (const auto& job : jobs) {
    const std::filesystem::path scratch(DataProjectionDirectory(data, job).Data());
    std::error_code error;
    std::filesystem::remove(scratch / kDataMass1DFile, error);
    std::filesystem::remove(scratch / kDataMass2DFile, error);
    std::filesystem::remove(scratch, error);
    if (error) {
      std::cerr << "Warning: could not clean up " << scratch << ": "
                << error.message() << std::endl;
    }
  }
  return true;
}

bool RunYieldExtraction(const SampleDefinition& sample,
                        const TString& extraDirectory = "",
                        char* projectionExecutable = nullptr, bool weightedProduction = false,
                        const std::vector<double>* mcPtEdges = nullptr)
{
  TFile* inputFile = nullptr;
  if (!OpenInputFile(sample.inputFile, inputFile)) {
    return false;
  }

  const auto hasInputs = [&](const TString& directoryName) {
    return sample.extractionMode == YieldExtractionMode::McTruthMatched
             ? HasMcTruthMatchedSignalInputs(inputFile, directoryName)
             : HasPairDirectory(inputFile, directoryName);
  };
  std::vector<TString> directories = {sample.ttcaOnDirectory, sample.ttcaOffDirectory};
  if (!extraDirectory.IsNull()) directories.push_back(extraDirectory);
  for (const auto& directory : directories) {
    if (!hasInputs(directory)) {
      std::cerr << "Error: missing TTCA inputs in " << sample.inputFile
                << " for " << directory << std::endl;
      delete inputFile;
      return false;
    }
  }

  if (gSystem->mkdir(sample.outputDirectory, false) != 0) {
    std::cerr << "Error: could not create output directory " << sample.outputDirectory << std::endl;
    inputFile->Close();
    delete inputFile;
    return false;
  }

  if (projectionExecutable) {
    std::vector<TString> projectionDirectories;
    TIter next(inputFile->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
      const TString directory = key->GetName();
      if (std::find(directories.begin(), directories.end(), directory) != directories.end() &&
          std::find(projectionDirectories.begin(), projectionDirectories.end(), directory) ==
            projectionDirectories.end()) {
        projectionDirectories.push_back(directory);
      }
    }
    if (projectionDirectories.size() != directories.size()) {
      delete inputFile;
      return false;
    }
    const auto jobs = PlanDataProjectionJobs(*inputFile, projectionDirectories);
    delete inputFile;
    inputFile = nullptr;
    if (jobs.empty() || !RunParallelDataProjections(projectionExecutable, sample, jobs)) return false;
  }

  WorkingDirectoryGuard workingDirectoryGuard;
  if (!gSystem->ChangeDirectory(sample.outputDirectory.Data())) {
    std::cerr << "Error: could not enter output directory " << sample.outputDirectory << std::endl;
    delete inputFile;
    return false;
  }

  bool success = false;
  if (sample.extractionMode == YieldExtractionMode::McTruthMatched) {
    // The MC file stores reconstructed signals by truth origin, not below Pair/same.
    // Reuse the established MC chain based on Pair/sm/{Omega2ll,Phi2ll}/uls/hs.
    Making1DfromHnSparse_mc(inputFile, weightedProduction ? kTTCAProductionMassRebinFactor : 1);
    inputFile->Close();
    delete inputFile;
    inputFile = nullptr;

    if (gUseWithoutMFT) {
      CalAcceptance_Efficiency_noMFT();
    } else if (mcPtEdges) {
      CalAcceptance_Efficiency(weightedProduction, *mcPtEdges);
    } else {
      CalAcceptance_Efficiency(weightedProduction);
    }
    TFile yieldFile("AcceptanceEfficiency_Both.root", "READ");
    success = !yieldFile.IsZombie();
    for (const auto& directory : directories) {
      success = success &&
                yieldFile.Get(Form("%s/CB/Omega/hRecPt_Omega", directory.Data())) &&
                yieldFile.Get(Form("%s/CB/Phi/hRecPt_Phi", directory.Data())) &&
                (!gUseRapidity || (
                 yieldFile.Get(Form("%s/CB/Omega/hRecY_Omega", directory.Data())) &&
                 yieldFile.Get(Form("%s/CB/Phi/hRecY_Phi", directory.Data()))));
      for (const TString particle : {"Omega", "Phi"}) {
        const TString generatedPtPath = Form("%s/CB/%s/hGenPt_%s",
                                              directory.Data(), particle.Data(), particle.Data());
        auto* generatedPt = dynamic_cast<TH1*>(yieldFile.Get(generatedPtPath));
        if (!generatedPt || generatedPt->Integral() <= 0.0) {
          std::cerr << "Error: projected generated yield is empty: "
                    << generatedPtPath << std::endl;
          success = false;
        }
      }
    }
    yieldFile.Close();
  } else {
    if (inputFile) {
      Making1DfromHnSparse(inputFile);
      delete inputFile;
      inputFile = nullptr;
    }

    TFile made1D(kDataMass1DFile, "READ");
    if (made1D.IsZombie()) {
      std::cerr << "Error: failed to create Made1Dhist.root for " << sample.label << std::endl;
      return false;
    }
    LikeSignMethod(&made1D);
    made1D.Close();

    TFile likeSign("LikeSignMethod.root", "READ");
    if (likeSign.IsZombie()) {
      std::cerr << "Error: failed to create LikeSignMethod.root for " << sample.label << std::endl;
      return false;
    }
    PeakFit_CrystalBall(&likeSign, weightedProduction);
    likeSign.Close();

    TFile peakFit("PeakFit_CrystalBall_Results.root", "READ");
    if (peakFit.IsZombie()) {
      std::cerr << "Error: failed to create PeakFit_CrystalBall_Results.root for "
                << sample.label << std::endl;
      return false;
    }
    const bool yieldSuccess = YieldCalcuration_CrystalBall(&peakFit, weightedProduction);
    peakFit.Close();
    if (!yieldSuccess) return false;

    TFile yieldFile("Yield_Results_CrystalBall.root", "READ");
    success = !yieldFile.IsZombie();
    for (const auto& directory : directories) {
      success = success &&
                yieldFile.Get(Form("%s/omega_yield_ptspectrum", directory.Data())) &&
                yieldFile.Get(Form("%s/phi_yield_ptspectrum", directory.Data())) &&
                (!gUseRapidity || (
                 yieldFile.Get(Form("%s/rapidityYield/omega_yield_yspectrum", directory.Data())) &&
                 yieldFile.Get(Form("%s/rapidityYield/phi_yield_yspectrum", directory.Data()))));
    }
    yieldFile.Close();
  }

  if (inputFile) {
    inputFile->Close();
    delete inputFile;
  }

  if (!success) {
    std::cerr << "Error: one or more expected yield objects are missing for " << sample.label << std::endl;
  }
  return success;
}

TString PeakWindowDirectory(const TString& base, int windowSigmas)
{
  if (windowSigmas == kNominalPeakWindowSigmas) return base;
  return base + Form("/mass_windows/%dsigma", windowSigmas);
}

TGraphErrors* GetYieldGraph(TFile& yieldFile,
                            const TString& directoryName,
                            const TString& meson,
                            const TString& cloneName,
                            int windowSigmas = kNominalPeakWindowSigmas)
{
  const TString spectraDirectory = PeakWindowDirectory(directoryName, windowSigmas);
  auto* source = dynamic_cast<TGraphErrors*>(
    yieldFile.Get(Form("%s/%s_yield_ptspectrum", spectraDirectory.Data(), meson.Data())));
  if (!source) {
    std::cerr << "Error: missing graph " << directoryName << "/" << meson
              << "_yield_ptspectrum in " << yieldFile.GetName() << std::endl;
    return nullptr;
  }
  auto* clone = dynamic_cast<TGraphErrors*>(source->Clone(cloneName));
  return clone;
}

TGraphErrors* GetRapidityYieldGraph(TFile& yieldFile,
                                    const TString& directoryName,
                                    const TString& meson,
                                    const TString& cloneName)
{
  const TString graphPath = Form("%s/rapidityYield/%s_yield_yspectrum",
                                 directoryName.Data(),
                                 meson.Data());
  auto* source = dynamic_cast<TGraphErrors*>(yieldFile.Get(graphPath));
  if (!source) {
    std::cerr << "Error: missing rapidity-yield graph " << graphPath
              << " in " << yieldFile.GetName() << std::endl;
    return nullptr;
  }
  return dynamic_cast<TGraphErrors*>(source->Clone(cloneName));
}

TGraphErrors* GetMcTruthMatchedYieldGraph(TFile& yieldFile,
                                          const TString& directoryName,
                                          const TString& meson,
                                          const TString& cloneName,
                                          int windowSigmas = kNominalPeakWindowSigmas)
{
  const TString particle = meson.EqualTo("omega") ? "Omega" : "Phi";
  const TString spectraDirectory = PeakWindowDirectory(directoryName + "/CB/" + particle, windowSigmas);
  const TString histogramPath = Form("%s/hRecPt_%s", spectraDirectory.Data(), particle.Data());
  auto* source = dynamic_cast<TH1*>(yieldFile.Get(histogramPath));
  if (!source) {
    std::cerr << "Error: missing MC truth-matched yield histogram "
              << histogramPath << " in " << yieldFile.GetName() << std::endl;
    return nullptr;
  }

  auto* graph = new TGraphErrors();
  graph->SetName(cloneName);
  graph->SetTitle(Form("Truth-matched reconstructed %s yield;#it{p}_{T,#mu#mu} (GeV/#it{c});Yield",
                       particle.Data()));
  for (int iBin = 1; iBin <= source->GetNbinsX(); ++iBin) {
    const double yield = source->GetBinContent(iBin);
    if (yield <= 0.0) {
      std::cerr << "Warning: skip non-positive MC " << meson << " yield in "
                << directoryName << " at pT bin ["
                << source->GetXaxis()->GetBinLowEdge(iBin) << ", "
                << source->GetXaxis()->GetBinUpEdge(iBin) << "]" << std::endl;
      continue;
    }
    const int iPoint = graph->GetN();
    graph->SetPoint(iPoint,
                    source->GetXaxis()->GetBinCenter(iBin),
                    yield);
    graph->SetPointError(iPoint,
                         0.5 * source->GetXaxis()->GetBinWidth(iBin),
                         source->GetBinError(iBin));
  }
  return graph;
}

TGraphErrors* GetMcTruthMatchedRapidityYieldGraph(TFile& yieldFile,
                                                  const TString& directoryName,
                                                  const TString& meson,
                                                  const TString& cloneName)
{
  const TString particle = meson.EqualTo("omega") ? "Omega" : "Phi";
  const TString histogramPath = Form("%s/CB/%s/hRecY_%s",
                                     directoryName.Data(),
                                     particle.Data(),
                                     particle.Data());
  auto* source = dynamic_cast<TH1*>(yieldFile.Get(histogramPath));
  if (!source) {
    std::cerr << "Error: missing MC truth-matched rapidity-yield histogram "
              << histogramPath << " in " << yieldFile.GetName() << std::endl;
    return nullptr;
  }

  auto* graph = new TGraphErrors();
  graph->SetName(cloneName);
  graph->SetTitle(Form("Truth-matched reconstructed %s yield;#it{y}_{#mu#mu};Yield",
                       particle.Data()));
  for (int iBin = 1; iBin <= source->GetNbinsX(); ++iBin) {
    const double yield = source->GetBinContent(iBin);
    if (yield <= 0.0) continue;
    const int iPoint = graph->GetN();
    graph->SetPoint(iPoint, source->GetXaxis()->GetBinCenter(iBin), yield);
    graph->SetPointError(iPoint,
                         0.5 * source->GetXaxis()->GetBinWidth(iBin),
                         source->GetBinError(iBin));
  }
  return graph;
}

TH1* GetAcceptanceEfficiencyHistogram(TFile& efficiencyFile,
                                      const TString& directoryName,
                                      const TString& meson,
                                      const TString& cloneName,
                                      int windowSigmas = kNominalPeakWindowSigmas)
{
  const TString particle = meson.EqualTo("omega") ? "Omega" : "Phi";
  const TString spectraDirectory = PeakWindowDirectory(directoryName + "/CB/" + particle, windowSigmas);
  const TString histogramPath = Form("%s/AccEff_%s_Pt", spectraDirectory.Data(), particle.Data());
  auto* source = dynamic_cast<TH1*>(efficiencyFile.Get(histogramPath));
  if (!source) {
    std::cerr << "Error: missing acceptance-efficiency histogram "
              << histogramPath << " in " << efficiencyFile.GetName() << std::endl;
    return nullptr;
  }
  auto* clone = dynamic_cast<TH1*>(source->Clone(cloneName));
  if (clone) {
    clone->SetDirectory(nullptr);
  }
  return clone;
}

TH1* GetAcceptanceEfficiencyRapidityHistogram(TFile& efficiencyFile,
                                              const TString& directoryName,
                                              const TString& meson,
                                              const TString& cloneName)
{
  const TString particle = meson.EqualTo("omega") ? "Omega" : "Phi";
  const TString histogramPath = Form("%s/CB/%s/AccEff_%s_Y",
                                     directoryName.Data(),
                                     particle.Data(),
                                     particle.Data());
  auto* source = dynamic_cast<TH1*>(efficiencyFile.Get(histogramPath));
  if (!source) {
    std::cerr << "Error: missing rapidity acceptance-efficiency histogram "
              << histogramPath << " in " << efficiencyFile.GetName() << std::endl;
    return nullptr;
  }
  auto* clone = dynamic_cast<TH1*>(source->Clone(cloneName));
  if (clone) clone->SetDirectory(nullptr);
  return clone;
}

TH2* GetDoubleDifferentialMap(TFile& inputFile,
                              const TString& objectPath,
                              const TString& cloneName)
{
  auto* source = dynamic_cast<TH2*>(inputFile.Get(objectPath));
  if (!source) {
    std::cerr << "Error: missing double-differential map " << objectPath
              << " in " << inputFile.GetName() << std::endl;
    return nullptr;
  }
  auto* clone = dynamic_cast<TH2*>(source->Clone(cloneName));
  if (clone) clone->SetDirectory(nullptr);
  return clone;
}

TGraphErrors* MakeDoubleDifferentialSliceGraph(const TH2* histogram,
                                               bool projectPt,
                                               int fixedBin,
                                               const TString& graphName)
{
  auto* graph = new TGraphErrors();
  graph->SetName(graphName);
  if (!histogram) return graph;
  const TAxis* coordinateAxis = projectPt ? histogram->GetXaxis() : histogram->GetYaxis();
  const int nBins = coordinateAxis->GetNbins();
  for (int coordinateBin = 1; coordinateBin <= nBins; ++coordinateBin) {
    const int xBin = projectPt ? coordinateBin : fixedBin;
    const int yBin = projectPt ? fixedBin : coordinateBin;
    const double value = histogram->GetBinContent(xBin, yBin);
    const double error = histogram->GetBinError(xBin, yBin);
    if (std::abs(value) <= std::numeric_limits<double>::epsilon() && !(error > 0.0)) continue;
    const int point = graph->GetN();
    graph->SetPoint(point, coordinateAxis->GetBinCenter(coordinateBin), value);
    graph->SetPointError(point, 0.5 * coordinateAxis->GetBinWidth(coordinateBin), error);
  }
  return graph;
}

TGraphErrors* MakeCorrectedDoubleDifferentialSliceGraph(const TH2* rawYield,
                                                        const TH2* acceptanceEfficiency,
                                                        double eventCount,
                                                        bool projectPt,
                                                        int fixedBin,
                                                        const TString& graphName)
{
  auto* graph = new TGraphErrors();
  graph->SetName(graphName);
  if (!rawYield || !acceptanceEfficiency || !(eventCount > 0.0)) return graph;
  const TAxis* coordinateAxis = projectPt ? rawYield->GetXaxis() : rawYield->GetYaxis();
  const int nBins = coordinateAxis->GetNbins();
  for (int coordinateBin = 1; coordinateBin <= nBins; ++coordinateBin) {
    const int xBin = projectPt ? coordinateBin : fixedBin;
    const int yBin = projectPt ? fixedBin : coordinateBin;
    const double efficiency = acceptanceEfficiency->GetBinContent(xBin, yBin);
    if (!(efficiency > 0.0)) continue;
    const double rawValue = rawYield->GetBinContent(xBin, yBin);
    const double rawError = rawYield->GetBinError(xBin, yBin);
    const double efficiencyError = acceptanceEfficiency->GetBinError(xBin, yBin);
    const double ptWidth = rawYield->GetXaxis()->GetBinWidth(xBin);
    const double rapidityWidth = rawYield->GetYaxis()->GetBinWidth(yBin);
    const double denominator = eventCount * efficiency * ptWidth * rapidityWidth;
    const double correctedValue = rawValue / denominator;
    const double variance =
      std::pow(rawError / denominator, 2) +
      std::pow(rawValue * efficiencyError /
                 (eventCount * ptWidth * rapidityWidth * efficiency * efficiency),
               2);
    const int point = graph->GetN();
    graph->SetPoint(point, coordinateAxis->GetBinCenter(coordinateBin), correctedValue);
    graph->SetPointError(point,
                         0.5 * coordinateAxis->GetBinWidth(coordinateBin),
                         std::sqrt(std::max(0.0, variance)));
  }
  return graph;
}

double GetSelectedEventCount(TFile& inputFile, const TString& directoryName)
{
  const TString eventHistogramPath = Form("%s/Event/after/hZvtx", directoryName.Data());
  auto* eventHistogram = dynamic_cast<TH1*>(inputFile.Get(eventHistogramPath));
  if (!eventHistogram) {
    std::cerr << "Error: missing selected-event histogram " << eventHistogramPath
              << " in " << inputFile.GetName() << std::endl;
    return -1.0;
  }
  const double eventCount = eventHistogram->GetEntries();
  if (!(eventCount > 0.0)) {
    std::cerr << "Error: non-positive selected-event count from " << eventHistogramPath
              << " in " << inputFile.GetName() << std::endl;
    return -1.0;
  }
  return eventCount;
}

TDirectory* FindWidestPtDirectory(TFile& inputFile, const TString& directoryName)
{
  auto* topDirectory = inputFile.GetDirectory(directoryName);
  if (!topDirectory) {
    std::cerr << "Error: missing directory " << directoryName
              << " in " << inputFile.GetName() << std::endl;
    return nullptr;
  }

  TDirectory* widestDirectory = nullptr;
  double widestRange = -1.0;
  TIter nextKey(topDirectory->GetListOfKeys());
  while (auto* key = dynamic_cast<TKey*>(nextKey())) {
    if (TString(key->GetClassName()) != "TDirectoryFile") {
      continue;
    }
    auto* ptDirectory = topDirectory->GetDirectory(key->GetName());
    if (!ptDirectory) {
      continue;
    }
    auto* ptRange = dynamic_cast<TParameter<double>*>(ptDirectory->Get("ptrange"));
    if (ptRange && ptRange->GetVal() > widestRange) {
      widestRange = ptRange->GetVal();
      widestDirectory = ptDirectory;
    }
  }
  if (!widestDirectory) {
    std::cerr << "Error: no pT directory with ptrange metadata found below "
              << directoryName << " in " << inputFile.GetName() << std::endl;
  }
  return widestDirectory;
}

TH1* GetInclusiveMassHistogram(TFile& inputFile,
                               const TString& directoryName,
                               const TString& histogramName,
                               const TString& cloneName)
{
  auto* ptDirectory = FindWidestPtDirectory(inputFile, directoryName);
  auto* source = ptDirectory ? dynamic_cast<TH1*>(ptDirectory->Get(histogramName)) : nullptr;
  if (!source) {
    std::cerr << "Error: missing " << histogramName << " in the inclusive-pT directory below "
              << directoryName << " in " << inputFile.GetName() << std::endl;
    return nullptr;
  }
  auto* clone = dynamic_cast<TH1*>(source->Clone(cloneName));
  if (clone) {
    clone->SetDirectory(nullptr);
  }
  return clone;
}

bool CopyDirectoryContents(TDirectory& sourceDirectory, TDirectory& destinationDirectory)
{
  TIter nextKey(sourceDirectory.GetListOfKeys());
  while (auto* key = dynamic_cast<TKey*>(nextKey())) {
    TObject* sourceObject = key->ReadObj();
    if (!sourceObject) {
      std::cerr << "Error: could not read " << key->GetName() << " from "
                << sourceDirectory.GetPath() << std::endl;
      return false;
    }

    if (auto* sourceSubdirectory = dynamic_cast<TDirectory*>(sourceObject)) {
      auto* destinationSubdirectory = destinationDirectory.mkdir(sourceSubdirectory->GetName());
      if (!destinationSubdirectory ||
          !CopyDirectoryContents(*sourceSubdirectory, *destinationSubdirectory)) {
        delete sourceObject;
        return false;
      }
    } else {
      destinationDirectory.cd();
      if (sourceObject->Write(key->GetName()) <= 0) {
        std::cerr << "Error: could not write " << key->GetName() << " to "
                  << destinationDirectory.GetPath() << std::endl;
        delete sourceObject;
        return false;
      }
    }
    delete sourceObject;
  }
  return true;
}

bool CopyPeakFitResults(TDirectory& outputFile,
                        TFile& peakFitFile,
                        const SampleDefinition& data,
                        const TTCAComparison& comparison)
{
  auto* peakFitDirectory = outputFile.mkdir("peak_fit");
  if (!peakFitDirectory) {
    std::cerr << "Error: could not create peak_fit output directory" << std::endl;
    return false;
  }

  const std::vector<std::pair<TString, TString>> configurations = {
    {ComparisonObjectName("ttca_true", comparison), data.ttcaOnDirectory},
    {ComparisonObjectName("ttca_false", comparison), data.ttcaOffDirectory}};
  for (const auto& configuration : configurations) {
    const TString& outputName = configuration.first;
    const TString& inputName = configuration.second;
    auto* sourceDirectory = peakFitFile.GetDirectory(inputName);
    if (!sourceDirectory) {
      std::cerr << "Error: missing peak-fit directory " << inputName << " in "
                << peakFitFile.GetName() << std::endl;
      return false;
    }
    auto* destinationDirectory = peakFitDirectory->mkdir(outputName);
    if (!destinationDirectory ||
        !CopyDirectoryContents(*sourceDirectory, *destinationDirectory)) {
      return false;
    }
  }
  return true;
}

TH1* MakeHistogramRatio(const TH1* numerator,
                        const TH1* denominator,
                        const TString& histogramName)
{
  if (!numerator || !denominator ||
      numerator->GetNbinsX() != denominator->GetNbinsX()) {
    return nullptr;
  }
  auto* ratio = dynamic_cast<TH1*>(numerator->Clone(histogramName));
  if (!ratio) {
    return nullptr;
  }
  ratio->SetDirectory(nullptr);
  ratio->Reset("ICES");
  for (int iBin = 1; iBin <= numerator->GetNbinsX(); ++iBin) {
    const double numeratorValue = numerator->GetBinContent(iBin);
    const double denominatorValue = denominator->GetBinContent(iBin);
    if (std::abs(denominatorValue) <= std::numeric_limits<double>::epsilon()) {
      continue;
    }
    const double numeratorError = numerator->GetBinError(iBin);
    const double denominatorError = denominator->GetBinError(iBin);
    const double value = numeratorValue / denominatorValue;
    const double variance =
      std::pow(numeratorError / denominatorValue, 2) +
      std::pow(numeratorValue * denominatorError /
                 (denominatorValue * denominatorValue),
               2);
    ratio->SetBinContent(iBin, value);
    ratio->SetBinError(iBin, std::sqrt(std::max(0.0, variance)));
  }
  return ratio;
}

TGraphErrors* MakeCorrectedYieldGraph(const TGraphErrors* rawYield,
                                      const TH1* acceptanceEfficiency,
                                      double eventCount,
                                      bool divideByBinWidth,
                                      const TString& graphName)
{
  auto* correctedYield = new TGraphErrors();
  correctedYield->SetName(graphName);
  if (!rawYield || !acceptanceEfficiency || !(eventCount > 0.0)) {
    return correctedYield;
  }

  for (int iPoint = 0; iPoint < rawYield->GetN(); ++iPoint) {
    double coordinate = 0.0;
    double rawValue = 0.0;
    rawYield->GetPoint(iPoint, coordinate, rawValue);
    const int efficiencyBin = acceptanceEfficiency->GetXaxis()->FindFixBin(coordinate);
    if (efficiencyBin < 1 || efficiencyBin > acceptanceEfficiency->GetNbinsX()) {
      std::cerr << "Warning: skip corrected-yield point outside the A*epsilon axis range: "
                << coordinate << std::endl;
      continue;
    }
    const double efficiency = acceptanceEfficiency->GetBinContent(efficiencyBin);
    if (!(efficiency > 0.0)) {
      std::cerr << "Warning: skip corrected-yield point with non-positive A*epsilon at coordinate = "
                << coordinate << std::endl;
      continue;
    }

    const double binWidth = divideByBinWidth
                              ? acceptanceEfficiency->GetXaxis()->GetBinWidth(efficiencyBin)
                              : 1.0;
    const double denominator = eventCount * efficiency * binWidth;
    const double rawError = rawYield->GetErrorY(iPoint);
    const double efficiencyError = acceptanceEfficiency->GetBinError(efficiencyBin);
    const double correctedValue = rawValue / denominator;
    const double variance =
      std::pow(rawError / denominator, 2) +
      std::pow(rawValue * efficiencyError /
                 (eventCount * binWidth * efficiency * efficiency),
               2);
    const int outputPoint = correctedYield->GetN();
    correctedYield->SetPoint(outputPoint, coordinate, correctedValue);
    correctedYield->SetPointError(outputPoint,
                                  rawYield->GetErrorX(iPoint),
                                  std::sqrt(std::max(0.0, variance)));
  }
  return correctedYield;
}

bool FindPointAtX(const TGraphErrors* graph, double x, GraphPoint& point, double tolerance = 1.e-6)
{
  if (!graph) {
    return false;
  }
  for (int iPoint = 0; iPoint < graph->GetN(); ++iPoint) {
    double graphX = 0.0;
    double graphY = 0.0;
    graph->GetPoint(iPoint, graphX, graphY);
    if (std::abs(graphX - x) > tolerance) {
      continue;
    }
    point = {graphX, graphY, graph->GetErrorX(iPoint), graph->GetErrorY(iPoint)};
    return true;
  }
  return false;
}

TGraphErrors* MakeRatioGraph(const TGraphErrors* numerator,
                             const TGraphErrors* denominator,
                             const TString& graphName)
{
  auto* ratioGraph = new TGraphErrors();
  ratioGraph->SetName(graphName);
  if (!numerator || !denominator) {
    return ratioGraph;
  }

  for (int iPoint = 0; iPoint < numerator->GetN(); ++iPoint) {
    double numeratorX = 0.0;
    double numeratorY = 0.0;
    numerator->GetPoint(iPoint, numeratorX, numeratorY);
    const double numeratorError = numerator->GetErrorY(iPoint);

    GraphPoint denominatorPoint;
    if (!FindPointAtX(denominator, numeratorX, denominatorPoint) ||
        std::abs(denominatorPoint.y) <= std::numeric_limits<double>::epsilon()) {
      std::cerr << "Warning: skip ratio point at x = " << numeratorX
                << " because the denominator is missing or zero" << std::endl;
      continue;
    }

    const double ratio = numeratorY / denominatorPoint.y;
    // The fit-yield covariance between nested TTCA samples is unavailable.
    // Propagate the two fit errors as uncorrelated and document this limitation.
    const double ratioVariance =
      std::pow(numeratorError / denominatorPoint.y, 2) +
      std::pow(numeratorY * denominatorPoint.ey /
                 (denominatorPoint.y * denominatorPoint.y),
               2);
    const int outputPoint = ratioGraph->GetN();
    ratioGraph->SetPoint(outputPoint, numeratorX, ratio);
    ratioGraph->SetPointError(outputPoint,
                              std::max(numerator->GetErrorX(iPoint), denominatorPoint.ex),
                              std::sqrt(std::max(0.0, ratioVariance)));
  }
  return ratioGraph;
}

void StyleGraph(TGraphErrors* graph, Color_t color, Style_t markerStyle)
{
  if (!graph) {
    return;
  }
  graph->SetMarkerColor(color);
  graph->SetLineColor(color);
  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.0);
  graph->SetLineWidth(1);
}

void GetGraphRange(const std::vector<TGraphErrors*>& graphs,
                   double& xMinimum,
                   double& xMaximum,
                   double& yMinimum,
                   double& yMaximum)
{
  xMinimum = std::numeric_limits<double>::max();
  xMaximum = std::numeric_limits<double>::lowest();
  yMinimum = std::numeric_limits<double>::max();
  yMaximum = std::numeric_limits<double>::lowest();

  for (const auto* graph : graphs) {
    if (!graph) {
      continue;
    }
    for (int iPoint = 0; iPoint < graph->GetN(); ++iPoint) {
      double x = 0.0;
      double y = 0.0;
      graph->GetPoint(iPoint, x, y);
      const double ex = graph->GetErrorX(iPoint);
      const double ey = graph->GetErrorY(iPoint);
      xMinimum = std::min(xMinimum, x - ex);
      xMaximum = std::max(xMaximum, x + ex);
      yMinimum = std::min(yMinimum, y - ey);
      yMaximum = std::max(yMaximum, y + ey);
    }
  }
}

void DrawUnityLine(double xMinimum, double xMaximum)
{
  auto* unityLine = new TLine(xMinimum, 1.0, xMaximum, 1.0);
  unityLine->SetLineColor(kGray + 2);
  unityLine->SetLineStyle(2);
  unityLine->Draw();
}

void StyleHistogram(TH1* histogram, Color_t color, Style_t markerStyle)
{
  if (!histogram) {
    return;
  }
  histogram->SetStats(false);
  histogram->SetMarkerColor(color);
  histogram->SetLineColor(color);
  histogram->SetMarkerStyle(markerStyle);
  histogram->SetMarkerSize(0.8);
  histogram->SetLineWidth(1);
}

void GetHistogramRange(const std::vector<TH1*>& histograms,
                       double& yMinimum,
                       double& yMaximum,
                       double& minimumPositive)
{
  yMinimum = std::numeric_limits<double>::max();
  yMaximum = std::numeric_limits<double>::lowest();
  minimumPositive = std::numeric_limits<double>::max();
  for (const auto* histogram : histograms) {
    if (!histogram) {
      continue;
    }
    for (int iBin = 1; iBin <= histogram->GetNbinsX(); ++iBin) {
      const double value = histogram->GetBinContent(iBin);
      const double error = histogram->GetBinError(iBin);
      yMinimum = std::min(yMinimum, value - error);
      yMaximum = std::max(yMaximum, value + error);
      if (value > 0.0) {
        minimumPositive = std::min(minimumPositive, value);
      }
    }
  }
}

bool WriteHistogramComparison(TDirectory& outputFile,
                              const TString& outputDirectoryName,
                              TH1* ttcaTrue,
                              TH1* ttcaFalse,
                              const TString& title,
                              const TString& yAxisTitle,
                              bool logarithmicY,
                              const TTCAComparison& comparison)
{
  if (!ttcaTrue || !ttcaFalse) {
    return false;
  }
  auto* ratio = MakeHistogramRatio(ttcaTrue, ttcaFalse, ComparisonRatioName(comparison));
  if (!ratio) {
    std::cerr << "Error: failed to build histogram ratio for " << outputDirectoryName << std::endl;
    delete ratio;
    return false;
  }

  StyleHistogram(ttcaTrue, kBlack, kFullCircle);
  StyleHistogram(ttcaFalse, kBlue + 1, kFullSquare);
  StyleHistogram(ratio, kRed + 1, kFullCircle);

  outputFile.cd();
  auto* outputDirectory = outputFile.mkdir(outputDirectoryName, "", true);
  if (!outputDirectory) {
    delete ratio;
    return false;
  }
  outputDirectory->cd();
  ttcaTrue->Write(ComparisonObjectName(ttcaTrue->GetName(), comparison));
  ttcaFalse->Write(ComparisonObjectName(ttcaFalse->GetName(), comparison));
  ratio->Write();

  const double xMinimum = ttcaTrue->GetXaxis()->GetXmin();
  const double xMaximum = ttcaTrue->GetXaxis()->GetXmax();
  double yMinimum = 0.0;
  double yMaximum = 1.0;
  double minimumPositive = 1.e-12;
  GetHistogramRange({ttcaTrue, ttcaFalse},
                    yMinimum,
                    yMaximum,
                    minimumPositive);
  if (!(yMaximum > yMinimum)) {
    yMinimum = 0.0;
    yMaximum = 1.0;
  }
  if (logarithmicY && minimumPositive < std::numeric_limits<double>::max()) {
    yMinimum = std::max(1.e-30, 0.5 * minimumPositive);
    const double headroom = *comparison.collision ? 0.25 : 0.0;
    const double logRange = std::log10(std::max(10.0, yMaximum / yMinimum));
    yMaximum = std::max(10.0 * yMinimum, 2.0 * yMaximum) * std::pow(10.0, headroom * logRange);
  } else {
    const double span = std::max(1.e-12, yMaximum - yMinimum);
    yMinimum = std::min(0.0, yMinimum - 0.15 * span);
    yMaximum += (*comparison.collision ? 0.40 : 0.20) * span;
  }

  double ratioMinimum = 0.5;
  double ratioMaximum = 1.5;
  double ignoredPositive = 0.0;
  GetHistogramRange({ratio}, ratioMinimum, ratioMaximum, ignoredPositive);
  if (!(ratioMaximum > ratioMinimum)) {
    ratioMinimum = 0.5;
    ratioMaximum = 1.5;
  } else {
    const double ratioSpan = std::max(0.2, ratioMaximum - ratioMinimum);
    ratioMinimum = std::min(0.8, ratioMinimum - 0.15 * ratioSpan);
    ratioMaximum = std::max(1.2, ratioMaximum + 0.15 * ratioSpan);
  }

  auto* canvas = new TCanvas("comparison_canvas", title, 850, 850);
  auto* topPad = new TPad("comparison_top_pad", "comparison_top_pad", 0.0, 0.32, 1.0, 1.0);
  topPad->SetBottomMargin(0.02);
  topPad->SetLeftMargin(0.14);
  topPad->SetLogy(logarithmicY);
  topPad->SetTicks(1, 1);
  topPad->Draw();
  topPad->cd();
  auto* topFrame = topPad->DrawFrame(xMinimum, yMinimum, xMaximum, yMaximum);
  topFrame->SetTitle(Form("%s;;%s", title.Data(), yAxisTitle.Data()));
  topFrame->GetXaxis()->SetNdivisions(510);
  topFrame->GetYaxis()->SetNdivisions(510);
  topFrame->GetYaxis()->SetTitleSize(0.05);
  topFrame->GetYaxis()->SetLabelSize(0.04);
  topFrame->GetYaxis()->SetTitleOffset(1.35);
  ttcaTrue->Draw("E SAME");
  ttcaFalse->Draw("E SAME");
  auto* legend = new TLegend(0.62, 0.72, 0.88, 0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(ttcaTrue, Form("TTCA = %s", comparison.numerator), "lep");
  legend->AddEntry(ttcaFalse, Form("TTCA = %s", comparison.baseline), "lep");
  legend->Draw();
  DrawProductionAnnotation(comparison);

  canvas->cd();
  auto* bottomPad = new TPad("comparison_bottom_pad", "comparison_bottom_pad", 0.0, 0.0, 1.0, 0.32);
  bottomPad->SetTopMargin(0.02);
  bottomPad->SetBottomMargin(0.30);
  bottomPad->SetLeftMargin(0.14);
  bottomPad->SetTicks(1, 1);
  bottomPad->Draw();
  bottomPad->cd();
  auto* bottomFrame = bottomPad->DrawFrame(xMinimum, ratioMinimum, xMaximum, ratioMaximum);
  bottomFrame->SetTitle(Form(";%s;%s", ttcaTrue->GetXaxis()->GetTitle(),
                             ComparisonRatioLabel(comparison).Data()));
  bottomFrame->GetXaxis()->SetNdivisions(510);
  bottomFrame->GetYaxis()->SetNdivisions(510);
  bottomFrame->GetXaxis()->SetTitleSize(0.11);
  bottomFrame->GetXaxis()->SetLabelSize(0.09);
  bottomFrame->GetYaxis()->SetTitleSize(0.09);
  bottomFrame->GetYaxis()->SetLabelSize(0.08);
  bottomFrame->GetYaxis()->SetTitleOffset(0.65);
  ratio->Draw("E SAME");
  DrawUnityLine(xMinimum, xMaximum);

  canvas->cd();
  canvas->Write();
  delete legend;
  delete canvas;
  delete ratio;
  return true;
}

bool WriteGraphComparison(TDirectory& outputFile,
                          const TString& outputDirectoryName,
                          TGraphErrors* ttcaTrue,
                          TGraphErrors* ttcaFalse,
                          const TString& title,
                          const TString& yAxisTitle,
                          const TTCAComparison& comparison,
                          const TString& xAxisTitle = "#it{p}_{T,#mu#mu} (GeV/#it{c})",
                          const TString& sliceLabel = "")
{
  if (!ttcaTrue || !ttcaFalse) {
    return false;
  }
  auto* ratio = MakeRatioGraph(ttcaTrue, ttcaFalse, ComparisonRatioName(comparison));
  if (!ratio || ratio->GetN() == 0) {
    delete ratio;
    return false;
  }
  StyleGraph(ttcaTrue, kBlack, kFullCircle);
  StyleGraph(ttcaFalse, kBlue + 1, kFullSquare);
  StyleGraph(ratio, kRed + 1, kFullCircle);

  outputFile.cd();
  auto* outputDirectory = outputFile.mkdir(outputDirectoryName, "", true);
  if (!outputDirectory) {
    delete ratio;
    return false;
  }
  outputDirectory->cd();
  ttcaTrue->Write(ComparisonObjectName(ttcaTrue->GetName(), comparison));
  ttcaFalse->Write(ComparisonObjectName(ttcaFalse->GetName(), comparison));
  ratio->Write();

  double xMinimum = 0.0;
  double xMaximum = 10.0;
  double yMinimum = 0.0;
  double yMaximum = 1.0;
  GetGraphRange({ttcaTrue, ttcaFalse}, xMinimum, xMaximum, yMinimum, yMaximum);
  if (!(xMaximum > xMinimum)) {
    xMinimum = 0.0;
    xMaximum = 10.0;
  }
  if (!(yMaximum > yMinimum)) {
    yMinimum = 0.0;
    yMaximum = 1.0;
  } else {
    const double span = std::max(1.e-12, yMaximum - yMinimum);
    yMinimum = std::min(0.0, yMinimum - 0.15 * span);
    yMaximum += (*comparison.collision ? 0.40 : 0.20) * span;
  }

  double ignoredXMinimum = 0.0;
  double ignoredXMaximum = 0.0;
  double ratioMinimum = 0.5;
  double ratioMaximum = 1.5;
  GetGraphRange({ratio}, ignoredXMinimum, ignoredXMaximum, ratioMinimum, ratioMaximum);
  const double ratioSpan = std::max(0.2, ratioMaximum - ratioMinimum);
  ratioMinimum = std::min(0.8, ratioMinimum - 0.15 * ratioSpan);
  ratioMaximum = std::max(1.2, ratioMaximum + 0.15 * ratioSpan);

  auto* canvas = new TCanvas("comparison_canvas", title, 850, 850);
  auto* topPad = new TPad("comparison_top_pad", "comparison_top_pad", 0.0, 0.32, 1.0, 1.0);
  topPad->SetBottomMargin(0.02);
  topPad->SetLeftMargin(0.14);
  topPad->SetTicks(1, 1);
  topPad->Draw();
  topPad->cd();
  auto* topFrame = topPad->DrawFrame(xMinimum, yMinimum, xMaximum, yMaximum);
  topFrame->SetTitle(Form("%s;;%s", title.Data(), yAxisTitle.Data()));
  topFrame->GetYaxis()->SetTitleOffset(1.35);
  ttcaTrue->Draw("PZ SAME");
  ttcaFalse->Draw("PZ SAME");
  auto* legend = new TLegend(0.62, 0.72, 0.88, 0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(ttcaTrue, Form("TTCA = %s", comparison.numerator), "p");
  legend->AddEntry(ttcaFalse, Form("TTCA = %s", comparison.baseline), "p");
  legend->Draw();
  DrawProductionAnnotation(comparison, sliceLabel);

  canvas->cd();
  auto* bottomPad = new TPad("comparison_bottom_pad", "comparison_bottom_pad", 0.0, 0.0, 1.0, 0.32);
  bottomPad->SetTopMargin(0.02);
  bottomPad->SetBottomMargin(0.30);
  bottomPad->SetLeftMargin(0.14);
  bottomPad->SetTicks(1, 1);
  bottomPad->Draw();
  bottomPad->cd();
  auto* bottomFrame = bottomPad->DrawFrame(xMinimum, ratioMinimum, xMaximum, ratioMaximum);
  bottomFrame->SetTitle(Form(";%s;%s", xAxisTitle.Data(),
                             ComparisonRatioLabel(comparison).Data()));
  bottomFrame->GetXaxis()->SetTitleSize(0.11);
  bottomFrame->GetXaxis()->SetLabelSize(0.09);
  bottomFrame->GetYaxis()->SetTitleSize(0.09);
  bottomFrame->GetYaxis()->SetLabelSize(0.08);
  bottomFrame->GetYaxis()->SetTitleOffset(0.65);
  ratio->Draw("PZ SAME");
  DrawUnityLine(xMinimum, xMaximum);

  canvas->cd();
  canvas->Write();
  delete legend;
  delete canvas;
  delete ratio;
  return true;
}

bool WriteMesonResult(TDirectory& outputFile,
                      const TString& outputDirectoryName,
                      const TString& meson,
                      const TString& xAxisTitle,
                      const TString& coordinateLabel,
                      TGraphErrors* dataOn,
                      TGraphErrors* dataOff,
                      TGraphErrors* mcOn,
                      TGraphErrors* mcOff,
                      const TTCAComparison& comparison,
                      const TString& selectionLabel = "")
{
  if (!dataOn || !dataOff || !mcOn || !mcOff) {
    return false;
  }

  const bool weightedBaseline = TString(comparison.baseline) == "true_weight";
  const TString ratioName = weightedBaseline ? ComparisonRatioName(comparison)
                                            : TString("ttca_on_over_off");
  auto* dataRatio = MakeRatioGraph(dataOn, dataOff, TString("data_") + ratioName);
  auto* mcRatio = MakeRatioGraph(mcOn, mcOff, TString("mc_") + ratioName);
  auto* doubleRatio = MakeRatioGraph(dataRatio, mcRatio, "data_over_mc_double_ratio");
  if (dataRatio->GetN() == 0 || mcRatio->GetN() == 0 || doubleRatio->GetN() == 0) {
    std::cerr << "Error: no valid " << meson << " ratio points were produced" << std::endl;
    delete dataRatio;
    delete mcRatio;
    delete doubleRatio;
    return false;
  }

  dataOn->SetName(weightedBaseline ? Form("data_ttca_%s_yield", comparison.numerator) : "data_ttca_on_yield");
  dataOff->SetName(weightedBaseline ? Form("data_ttca_%s_yield", comparison.baseline) : "data_ttca_off_yield");
  mcOn->SetName(weightedBaseline ? Form("mc_ttca_%s_yield", comparison.numerator) : "mc_ttca_on_yield");
  mcOff->SetName(weightedBaseline ? Form("mc_ttca_%s_yield", comparison.baseline) : "mc_ttca_off_yield");

  StyleGraph(dataRatio, kBlack, kFullCircle);
  StyleGraph(mcRatio, kBlue + 1, kFullSquare);
  StyleGraph(doubleRatio, kBlack, kFullCircle);

  outputFile.cd();
  TDirectory* mesonDirectory = outputFile.mkdir(outputDirectoryName, "", true);
  if (!mesonDirectory) {
    std::cerr << "Error: could not create output directory for " << meson << std::endl;
    delete dataRatio;
    delete mcRatio;
    delete doubleRatio;
    return false;
  }
  mesonDirectory->cd();
  dataOn->Write();
  dataOff->Write();
  mcOn->Write();
  mcOff->Write();
  dataRatio->Write();
  mcRatio->Write();
  doubleRatio->Write();

  double xMinimum = 0.0;
  double xMaximum = 10.0;
  double topMinimum = 0.0;
  double topMaximum = 1.5;
  GetGraphRange({dataRatio, mcRatio},
                xMinimum,
                xMaximum,
                topMinimum,
                topMaximum);
  if (!(xMinimum < xMaximum)) {
    xMinimum = 0.0;
    xMaximum = 10.0;
  }
  const double topSpan = std::max(0.2, topMaximum - topMinimum);
  topMinimum = std::min(0.0, topMinimum - 0.15 * topSpan);
  const double headroom = *comparison.collision ? 0.40 : 0.20;
  topMaximum = std::max(1.2, topMaximum + headroom * topSpan);

  double ignoredXMinimum = 0.0;
  double ignoredXMaximum = 0.0;
  double bottomMinimum = 0.5;
  double bottomMaximum = 1.5;
  GetGraphRange({doubleRatio},
                ignoredXMinimum,
                ignoredXMaximum,
                bottomMinimum,
                bottomMaximum);
  const double bottomSpan = std::max(0.2, bottomMaximum - bottomMinimum);
  bottomMinimum = std::min(0.8, bottomMinimum - 0.20 * bottomSpan);
  bottomMaximum = std::max(1.2, bottomMaximum + 0.20 * bottomSpan);

  TString canvasName = weightedBaseline
                         ? ComparisonRatioName(comparison) + "_" + outputDirectoryName
                         : outputDirectoryName;
  canvasName.ReplaceAll("/", "_");
  const TString particleLabel = meson.EqualTo("omega") ? "#omega" : "#phi";
  const TString canvasTitle = selectionLabel.IsNull()
                                ? Form("%s TTCA yield double ratio", particleLabel.Data())
                                : Form("%s TTCA yield double ratio, %s",
                                       particleLabel.Data(), selectionLabel.Data());
  const TString selectionSuffix = selectionLabel.IsNull()
                                    ? ""
                                    : Form(", %s", selectionLabel.Data());
  auto* canvas = new TCanvas(Form("%s_ttca_double_ratio_canvas", canvasName.Data()),
                             canvasTitle,
                             850,
                             850);
  auto* topPad = new TPad("topPad", "topPad", 0.0, 0.32, 1.0, 1.0);
  topPad->SetBottomMargin(0.02);
  topPad->SetLeftMargin(0.14);
  topPad->SetTicks(1, 1);
  topPad->Draw();
  topPad->cd();
  auto* topFrame = topPad->DrawFrame(xMinimum, topMinimum, xMaximum, topMaximum);
  const TString yieldRatioLabel = weightedBaseline ? ComparisonRatioLabel(comparison)
                                                  : TString("N_{default}/N_{without TTCA}");
  topFrame->SetTitle(Form("%s TTCA signal-yield ratio%s;;%s",
                          particleLabel.Data(), selectionSuffix.Data(), yieldRatioLabel.Data()));
  topFrame->GetYaxis()->SetTitleOffset(1.35);
  dataRatio->Draw("PZ SAME");
  mcRatio->Draw("PZ SAME");
  DrawUnityLine(xMinimum, xMaximum);
  auto* legend = new TLegend(0.58, 0.72, 0.88, 0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(dataRatio, "Data", "p");
  legend->AddEntry(mcRatio, "MC", "p");
  legend->Draw();
  DrawProductionAnnotation(comparison, selectionLabel);

  canvas->cd();
  auto* bottomPad = new TPad("bottomPad", "bottomPad", 0.0, 0.0, 1.0, 0.32);
  bottomPad->SetTopMargin(0.02);
  bottomPad->SetBottomMargin(0.30);
  bottomPad->SetLeftMargin(0.14);
  bottomPad->SetTicks(1, 1);
  bottomPad->Draw();
  bottomPad->cd();
  auto* bottomFrame = bottomPad->DrawFrame(xMinimum, bottomMinimum, xMaximum, bottomMaximum);
  bottomFrame->SetTitle(Form(";%s;Data / MC", xAxisTitle.Data()));
  bottomFrame->GetXaxis()->SetTitleSize(0.11);
  bottomFrame->GetXaxis()->SetLabelSize(0.09);
  bottomFrame->GetYaxis()->SetTitleSize(0.09);
  bottomFrame->GetYaxis()->SetLabelSize(0.08);
  bottomFrame->GetYaxis()->SetTitleOffset(0.65);
  doubleRatio->Draw("PZ SAME");
  DrawUnityLine(xMinimum, xMaximum);

  canvas->cd();
  canvas->Write();

  std::cout << "\n" << meson << " double ratio vs " << coordinateLabel
            << " (Data / MC)" << std::endl;
  for (int iPoint = 0; iPoint < doubleRatio->GetN(); ++iPoint) {
    double x = 0.0;
    double y = 0.0;
    doubleRatio->GetPoint(iPoint, x, y);
    std::cout << "  " << coordinateLabel << " = " << x << " : " << y
              << " +/- " << doubleRatio->GetErrorY(iPoint) << std::endl;
  }
  delete legend;
  delete canvas;
  delete dataRatio;
  delete mcRatio;
  delete doubleRatio;
  return true;
}

bool MakeDoubleDifferentialResults(TDirectory& outputFile,
                                   TFile& dataYieldFile,
                                   TFile& mcYieldFile,
                                   const SampleDefinition& data,
                                   const SampleDefinition& mc,
                                   double dataOnEventCount,
                                   double dataOffEventCount,
                                   const TTCAComparison& comparison)
{
  outputFile.cd();
  auto* metadataDirectory = outputFile.mkdir("doubleDifferential", "", true);
  if (!metadataDirectory) return false;
  metadataDirectory->cd();
  TNamed("correctedYieldDefinition",
         "d2Ncorr/(dpT dy) = Nraw / (Nevent * Aepsilon * Delta_pT * Delta_y). No branching-ratio correction is applied.")
    .Write();
  TNamed("doubleDifferentialUncertainty",
         "Raw-yield and Aepsilon uncertainties are propagated as independent. Aepsilon uses a binomial uncertainty when 0 <= Nrec <= Ngen. Correlations between TTCA configurations are not included.")
    .Write();
  TNamed("ptInRapiditySlicesDefinition",
         "pT distributions are produced in Delta_y = 0.10 half-open slices [y_low,y_high) over -4.0 <= y_mumu < -2.5.")
    .Write();
  TNamed("rapidityInPtSlicesDefinition",
         "Rapidity distributions are produced in pT bins [0.5,1], [1,2], [2,3], [3,5], and [5,10] GeV/c; 0.3 <= pT < 0.5 GeV/c is excluded from these sliced distributions.")
    .Write();

  bool success = true;
  int doubleRatioCanvasCount = 0;
  int correctedYieldCanvasCount = 0;
  for (const TString meson : {TString("omega"), TString("phi")}) {
    const TString particle = meson.EqualTo("omega") ? "Omega" : "Phi";
    const TString particleLabel = meson.EqualTo("omega") ? "#omega" : "#phi";
    for (const TString binning : {TString("fine"), TString("coarse")}) {
      auto* dataOnMap = GetDoubleDifferentialMap(
        dataYieldFile,
        Form("%s/doubleDifferential/%s_raw_yield_%s_pt_y",
             data.ttcaOnDirectory.Data(), meson.Data(), binning.Data()),
        Form("%s_data_on_%s_pt_y", meson.Data(), binning.Data()));
      auto* dataOffMap = GetDoubleDifferentialMap(
        dataYieldFile,
        Form("%s/doubleDifferential/%s_raw_yield_%s_pt_y",
             data.ttcaOffDirectory.Data(), meson.Data(), binning.Data()),
        Form("%s_data_off_%s_pt_y", meson.Data(), binning.Data()));
      auto* mcOnMap = GetDoubleDifferentialMap(
        mcYieldFile,
        Form("%s/CB/%s/doubleDifferential/hRecPtY_%s_%s",
             mc.ttcaOnDirectory.Data(), particle.Data(), particle.Data(), binning.Data()),
        Form("%s_mc_on_%s_pt_y", meson.Data(), binning.Data()));
      auto* mcOffMap = GetDoubleDifferentialMap(
        mcYieldFile,
        Form("%s/CB/%s/doubleDifferential/hRecPtY_%s_%s",
             mc.ttcaOffDirectory.Data(), particle.Data(), particle.Data(), binning.Data()),
        Form("%s_mc_off_%s_pt_y", meson.Data(), binning.Data()));
      auto* efficiencyOnMap = GetDoubleDifferentialMap(
        mcYieldFile,
        Form("%s/CB/%s/doubleDifferential/AccEffPtY_%s_%s",
             mc.ttcaOnDirectory.Data(), particle.Data(), particle.Data(), binning.Data()),
        Form("%s_efficiency_on_%s_pt_y", meson.Data(), binning.Data()));
      auto* efficiencyOffMap = GetDoubleDifferentialMap(
        mcYieldFile,
        Form("%s/CB/%s/doubleDifferential/AccEffPtY_%s_%s",
             mc.ttcaOffDirectory.Data(), particle.Data(), particle.Data(), binning.Data()),
        Form("%s_efficiency_off_%s_pt_y", meson.Data(), binning.Data()));
      if (!dataOnMap || !dataOffMap || !mcOnMap || !mcOffMap ||
          !efficiencyOnMap || !efficiencyOffMap) {
        success = false;
        delete dataOnMap;
        delete dataOffMap;
        delete mcOnMap;
        delete mcOffMap;
        delete efficiencyOnMap;
        delete efficiencyOffMap;
        continue;
      }

      const bool projectPt = binning == "fine";
      const int nSlices = projectPt ? dataOnMap->GetNbinsY() : dataOnMap->GetNbinsX();
      for (int fixedBin = 1; fixedBin <= nSlices; ++fixedBin) {
        const TAxis* fixedAxis = projectPt ? dataOnMap->GetYaxis() : dataOnMap->GetXaxis();
        const double sliceMin = fixedAxis->GetBinLowEdge(fixedBin);
        const double sliceMax = fixedAxis->GetBinUpEdge(fixedBin);
        const TString sliceName = projectPt
                                    ? Form("Y_%.2fto%.2f", sliceMin, sliceMax)
                                    : Form("Pt_%.2fto%.2f", sliceMin, sliceMax);
        const TString sliceLabel = projectPt
                                     ? Form("%.2f #leq #it{y}_{#mu#mu} < %.2f", sliceMin, sliceMax)
                                     : Form("%.2f #leq #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}",
                                            sliceMin, sliceMax);
        auto* dataOn = MakeDoubleDifferentialSliceGraph(
          dataOnMap, projectPt, fixedBin, Form("%s_data_on", meson.Data()));
        auto* dataOff = MakeDoubleDifferentialSliceGraph(
          dataOffMap, projectPt, fixedBin, Form("%s_data_off", meson.Data()));
        auto* mcOn = MakeDoubleDifferentialSliceGraph(
          mcOnMap, projectPt, fixedBin, Form("%s_mc_on", meson.Data()));
        auto* mcOff = MakeDoubleDifferentialSliceGraph(
          mcOffMap, projectPt, fixedBin, Form("%s_mc_off", meson.Data()));
        const TString coordinateDirectory = projectPt ? "ptInRapiditySlices" : "rapidityInPtSlices";
        const TString xAxisTitle = projectPt
                                     ? "#it{p}_{T,#mu#mu} (GeV/#it{c})"
                                     : "#it{y}_{#mu#mu}";
        if (WriteMesonResult(
              outputFile,
              Form("doubleDifferential/%s/%s/%s",
                   coordinateDirectory.Data(), sliceName.Data(), meson.Data()),
              meson,
              xAxisTitle,
              projectPt ? "pT" : "y",
              dataOn,
              dataOff,
              mcOn,
              mcOff,
              comparison,
              sliceLabel)) {
          ++doubleRatioCanvasCount;
        } else {
          std::cerr << "Warning: no double-ratio canvas was written for "
                    << meson << ", " << sliceLabel << std::endl;
        }

        auto* correctedOn = MakeCorrectedDoubleDifferentialSliceGraph(
          dataOnMap, efficiencyOnMap, dataOnEventCount, projectPt, fixedBin,
          Form("%s_corrected_yield_ttca_true", meson.Data()));
        auto* correctedOff = MakeCorrectedDoubleDifferentialSliceGraph(
          dataOffMap, efficiencyOffMap, dataOffEventCount, projectPt, fixedBin,
          Form("%s_corrected_yield_ttca_false", meson.Data()));
        if (WriteGraphComparison(
              outputFile,
              Form("doubleDifferential/correctedYield/%s/%s/%s",
                   coordinateDirectory.Data(), sliceName.Data(), meson.Data()),
              correctedOn,
              correctedOff,
              Form("%s corrected yield, %s", particleLabel.Data(), sliceLabel.Data()),
              "d^{2}N_{corr}/(d#it{p}_{T}d#it{y}) ((GeV/#it{c})^{-1})",
              comparison,
              xAxisTitle,
              sliceLabel)) {
          ++correctedYieldCanvasCount;
        } else {
          std::cerr << "Warning: no corrected-yield canvas was written for "
                    << meson << ", " << sliceLabel << std::endl;
        }
        delete dataOn;
        delete dataOff;
        delete mcOn;
        delete mcOff;
        delete correctedOn;
        delete correctedOff;
      }
      delete dataOnMap;
      delete dataOffMap;
      delete mcOnMap;
      delete mcOffMap;
      delete efficiencyOnMap;
      delete efficiencyOffMap;
    }
  }
  if (doubleRatioCanvasCount == 0 || correctedYieldCanvasCount == 0) {
    std::cerr << "Error: no double-differential canvases were produced" << std::endl;
    success = false;
  }
  return success;
}

bool MakeDoubleRatios(TDirectory& outputFile,
                      const SampleDefinition& data,
                      const SampleDefinition& mc,
                      const TTCAComparison& comparison)
{
  TFile dataYieldFile(Form("%s/Yield_Results_CrystalBall.root",
                           data.outputDirectory.Data()), "READ");
  TFile mcYieldFile(Form("%s/AcceptanceEfficiency_Both.root", mc.outputDirectory.Data()), "READ");
  TFile dataInputFile(data.inputFile, "READ");
  if (dataYieldFile.IsZombie() || mcYieldFile.IsZombie() || dataInputFile.IsZombie()) {
    std::cerr << "Error: could not open one or both yield files" << std::endl;
    return false;
  }

  outputFile.cd();
  TNamed("ratioDefinition",
         Form("R_TTCA = N(%s) / N(%s). The double ratio is R_Data / R_MC.",
              comparison.numerator, comparison.baseline)).Write();
  const TString trackLabel = gUseWithoutMFT ? "MCH-MID-track without-MFT" : "MFT-track";
  const double sigmaSeed = gUseWithoutMFT ? 0.030 : 0.020;
  TNamed("fitModelData",
         Form("%s fit: like-sign subtraction followed by Crystal Ball omega/phi peaks. A concave-down pol2 correlated background (p2 < 0) is used for pT <= 0.5 GeV/c; an exponential correlated background is used for pT > 0.5 GeV/c. The initial sigma is %.3f GeV/c^2 for both peaks; sigma remains free. Yield is counted in fitted mean +/- 3 sigma.",
              trackLabel.Data(), sigmaSeed))
    .Write();
  TNamed("fitModelMC",
         Form("%s fit: truth-matched reconstructed Pair/sm/{Omega2ll,Phi2ll}/uls/hs. Each signal is fitted with a Crystal Ball using an initial sigma of %.3f GeV/c^2 (not fixed) and counted in fitted mean +/- 3 sigma.",
              trackLabel.Data(), sigmaSeed))
    .Write();
  TNamed("uncertaintyCaveat", "Yield errors are propagated as uncorrelated. Statistical covariance between TTCA configurations is not included.").Write();
  TNamed("physicsScope", "Data fitted raw-yield ratio divided by MC truth-matched reconstructed-signal ratio. The result tests whether MC reproduces the yield dependence on the TTCA configuration; Data can still include background and fit-response effects.").Write();
  TNamed("eventNormalization", "No additional event-count ratio is applied in the raw-yield double ratios.").Write();
  TNamed("rapiditySelection", "Input selection and retained rapidity-slice range: -4.0 < y_mumu < -2.5").Write();
  TNamed("rapidityBinning",
         "Data and MC use common y_mumu bins formed from two native AnalysisResults_real.root bins: Delta_y = 0.10 over -4.00 < y_mumu < -2.50 (15 bins). Rapidity yields are integrated over 0.3 <= pT_mumu <= 10 GeV/c.")
    .Write();
  TNamed("ptSelection", "Data mass spectra and fitted yields use 0.3 <= pT_mumu <= 10 GeV/c; pT < 0.3 GeV/c is excluded.").Write();
  TNamed("outputFormat", "Plots and numerical objects are stored only in ROOT files; PNG and PDF export is disabled.").Write();
  TNamed("dataInput", data.inputFile.Data()).Write();
  TNamed("mcInput", mc.inputFile.Data()).Write();
  TNamed("dataTTCAOnDirectory", data.ttcaOnDirectory.Data()).Write();
  TNamed("dataTTCAOffDirectory", data.ttcaOffDirectory.Data()).Write();
  TNamed("mcTTCAOnDirectory", mc.ttcaOnDirectory.Data()).Write();
  TNamed("mcTTCAOffDirectory", mc.ttcaOffDirectory.Data()).Write();

  bool success = true;
  for (const TString meson : {TString("omega"), TString("phi")}) {
    auto* dataOn = GetYieldGraph(dataYieldFile,
                                 data.ttcaOnDirectory,
                                 meson,
                                 Form("%s_data_ttca_on", meson.Data()));
    auto* dataOff = GetYieldGraph(dataYieldFile,
                                  data.ttcaOffDirectory,
                                  meson,
                                  Form("%s_data_ttca_off", meson.Data()));
    auto* mcOn = GetMcTruthMatchedYieldGraph(mcYieldFile,
                                             mc.ttcaOnDirectory,
                                             meson,
                                             Form("%s_mc_ttca_on", meson.Data()));
    auto* mcOff = GetMcTruthMatchedYieldGraph(mcYieldFile,
                                              mc.ttcaOffDirectory,
                                              meson,
                                              Form("%s_mc_ttca_off", meson.Data()));
    success = WriteMesonResult(outputFile,
                               meson,
                               meson,
                               "#it{p}_{T,#mu#mu} (GeV/#it{c})",
                               "pT",
                               dataOn,
                               dataOff,
                               mcOn,
                               mcOff,
                               comparison) && success;
    delete dataOn;
    delete dataOff;
    delete mcOn;
    delete mcOff;
  }

  for (const TString meson : {TString("omega"), TString("phi")}) {
    auto* dataOn = GetRapidityYieldGraph(dataYieldFile,
                                         data.ttcaOnDirectory,
                                         meson,
                                         Form("%s_data_ttca_on_y", meson.Data()));
    auto* dataOff = GetRapidityYieldGraph(dataYieldFile,
                                          data.ttcaOffDirectory,
                                          meson,
                                          Form("%s_data_ttca_off_y", meson.Data()));
    auto* mcOn = GetMcTruthMatchedRapidityYieldGraph(mcYieldFile,
                                                     mc.ttcaOnDirectory,
                                                     meson,
                                                     Form("%s_mc_ttca_on_y", meson.Data()));
    auto* mcOff = GetMcTruthMatchedRapidityYieldGraph(mcYieldFile,
                                                      mc.ttcaOffDirectory,
                                                      meson,
                                                      Form("%s_mc_ttca_off_y", meson.Data()));
    success = WriteMesonResult(outputFile,
                               Form("rapidity/%s", meson.Data()),
                               meson,
                               "#it{y}_{#mu#mu}",
                               "y",
                               dataOn,
                               dataOff,
                               mcOn,
                               mcOff,
                               comparison) && success;
    delete dataOn;
    delete dataOff;
    delete mcOn;
    delete mcOff;
  }

  const double dataOnEventCount = GetSelectedEventCount(dataInputFile, data.ttcaOnDirectory);
  const double dataOffEventCount = GetSelectedEventCount(dataInputFile, data.ttcaOffDirectory);
  if (!(dataOnEventCount > 0.0) || !(dataOffEventCount > 0.0)) {
    success = false;
  } else {
    success = MakeDoubleDifferentialResults(outputFile,
                                            dataYieldFile,
                                            mcYieldFile,
                                            data,
                                            mc,
                                            dataOnEventCount,
                                            dataOffEventCount,
                                            comparison) && success;
  }

  dataInputFile.Close();
  dataYieldFile.Close();
  mcYieldFile.Close();
  return success;
}

bool WriteMassStep(TDirectory& outputFile,
                   TFile& inputFile,
                   const SampleDefinition& data,
                   double trueEventCount,
                   double falseEventCount,
                   const TString& inputHistogramName,
                   const TString& outputDirectoryName,
                   const TString& title,
                   bool logarithmicY,
                   const TTCAComparison& comparison)
{
  auto* rawTrue = GetInclusiveMassHistogram(inputFile,
                                            data.ttcaOnDirectory,
                                            inputHistogramName,
                                            "raw_counts_ttca_true");
  auto* rawFalse = GetInclusiveMassHistogram(inputFile,
                                             data.ttcaOffDirectory,
                                             inputHistogramName,
                                             "raw_counts_ttca_false");
  if (!rawTrue || !rawFalse) {
    delete rawTrue;
    delete rawFalse;
    return false;
  }
  auto* perEventTrue = dynamic_cast<TH1*>(rawTrue->Clone("per_event_ttca_true"));
  auto* perEventFalse = dynamic_cast<TH1*>(rawFalse->Clone("per_event_ttca_false"));
  if (!perEventTrue || !perEventFalse) {
    delete rawTrue;
    delete rawFalse;
    delete perEventTrue;
    delete perEventFalse;
    return false;
  }
  perEventTrue->SetDirectory(nullptr);
  perEventFalse->SetDirectory(nullptr);
  perEventTrue->Scale(1.0 / trueEventCount);
  perEventFalse->Scale(1.0 / falseEventCount);
  perEventTrue->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
  perEventFalse->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");

  const bool success = WriteHistogramComparison(outputFile,
                                                outputDirectoryName,
                                                perEventTrue,
                                                perEventFalse,
                                                title,
                                                "Pairs / selected event / mass bin",
                                                logarithmicY,
                                                comparison);
  auto* outputDirectory = outputFile.GetDirectory(outputDirectoryName);
  if (outputDirectory) {
    outputDirectory->cd();
    rawTrue->Write(ComparisonObjectName(rawTrue->GetName(), comparison));
    rawFalse->Write(ComparisonObjectName(rawFalse->GetName(), comparison));
  }

  delete rawTrue;
  delete rawFalse;
  delete perEventTrue;
  delete perEventFalse;
  return success;
}

bool WriteLikeSignMetricStep(TDirectory& outputFile,
                             TFile& likeSignFile,
                             const SampleDefinition& data,
                             const TString& inputHistogramName,
                             const TString& outputDirectoryName,
                             const TString& title,
                             const TString& yAxisTitle,
                             const TTCAComparison& comparison)
{
  auto* metricTrue = GetInclusiveMassHistogram(likeSignFile,
                                               data.ttcaOnDirectory,
                                               inputHistogramName,
                                               "ttca_true");
  auto* metricFalse = GetInclusiveMassHistogram(likeSignFile,
                                                data.ttcaOffDirectory,
                                                inputHistogramName,
                                                "ttca_false");
  if (!metricTrue || !metricFalse) {
    delete metricTrue;
    delete metricFalse;
    return false;
  }
  metricTrue->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
  metricFalse->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
  const bool success = WriteHistogramComparison(outputFile,
                                                outputDirectoryName,
                                                metricTrue,
                                                metricFalse,
                                                title,
                                                yAxisTitle,
                                                false,
                                                comparison);
  delete metricTrue;
  delete metricFalse;
  return success;
}

bool MakeAnalysisStepChecks(TDirectory& outputFile,
                            const SampleDefinition& data,
                            const SampleDefinition& mc,
                            const TTCAComparison& comparison)
{
  TFile dataInputFile(data.inputFile, "READ");
  TFile mcInputFile(mc.inputFile, "READ");
  TFile made1DFile(Form("%s/Made1Dhist.root", data.outputDirectory.Data()), "READ");
  TFile likeSignFile(Form("%s/LikeSignMethod.root", data.outputDirectory.Data()), "READ");
  TFile peakFitFile(Form("%s/PeakFit_CrystalBall_Results.root",
                         data.outputDirectory.Data()), "READ");
  TFile dataYieldFile(Form("%s/Yield_Results_CrystalBall.root",
                           data.outputDirectory.Data()), "READ");
  TFile efficiencyFile(Form("%s/AcceptanceEfficiency_Both.root", mc.outputDirectory.Data()), "READ");
  if (dataInputFile.IsZombie() || mcInputFile.IsZombie() || made1DFile.IsZombie() ||
      likeSignFile.IsZombie() || peakFitFile.IsZombie() || dataYieldFile.IsZombie() ||
      efficiencyFile.IsZombie()) {
    std::cerr << "Error: could not open one or more inputs for the TTCA analysis-step checks"
              << std::endl;
    return false;
  }

  const double dataTrueEventCount = GetSelectedEventCount(dataInputFile, data.ttcaOnDirectory);
  const double dataFalseEventCount = GetSelectedEventCount(dataInputFile, data.ttcaOffDirectory);
  const double mcTrueEventCount = GetSelectedEventCount(mcInputFile, mc.ttcaOnDirectory);
  const double mcFalseEventCount = GetSelectedEventCount(mcInputFile, mc.ttcaOffDirectory);
  if (!(dataTrueEventCount > 0.0) || !(dataFalseEventCount > 0.0) ||
      !(mcTrueEventCount > 0.0) || !(mcFalseEventCount > 0.0)) {
    return false;
  }
  const double dataEventRelativeDifference =
    std::abs(dataTrueEventCount - dataFalseEventCount) /
    std::max(dataTrueEventCount, dataFalseEventCount);
  const double mcEventRelativeDifference =
    std::abs(mcTrueEventCount - mcFalseEventCount) /
    std::max(mcTrueEventCount, mcFalseEventCount);
  if (dataEventRelativeDifference > 1.e-12 || mcEventRelativeDifference > 1.e-12) {
    std::cerr << "Warning: TTCA configurations have different selected-event counts; "
              << "each corrected yield will use its own event count." << std::endl;
  }

  outputFile.cd();
  TNamed("ttcaMapping",
         Form("Data: %s: %s; %s: %s. MC: %s: %s; %s: %s.",
              comparison.numerator, data.ttcaOnDirectory.Data(),
              comparison.baseline, data.ttcaOffDirectory.Data(),
              comparison.numerator, mc.ttcaOnDirectory.Data(),
              comparison.baseline, mc.ttcaOffDirectory.Data())).Write();
  TNamed("massDefinition",
         "The widest available pT interval is used. Same-event unlike-sign SEPM, Like-Sign combinatorial background LikeSignBG, and background-subtracted LikeSignSig mass spectra are compared per selected event; raw counts are also stored.")
    .Write();
  TNamed("cbSubtractedMassUncertaintyCaveat",
         "LikeSignSig contains the propagated SEPM and Like-Sign combinatorial-background statistical uncertainties. Correlations between the unlike-sign and like-sign inputs are not included.")
    .Write();
  TNamed("likeSignMetricDefinition",
         "Bin-by-bin Like-Sign estimates: R = 0.5*N_ME,pm/sqrt(N_ME,pp*N_ME,mm), B = 2*R*sqrt(N_pp*N_mm), S = N_pm - B, S/B, and S/sqrt(S+2B). R is dimensionless; these are functions of dimuon mass in the widest available pT interval, not peak-integrated meson metrics.")
    .Write();
  TNamed("eventCountDefinition",
         "Selected-event count = GetEntries() of each configuration's Event/after/hZvtx histogram.")
    .Write();
  TNamed("acceptanceEfficiencyDefinition",
         "A*epsilon = truth-matched reconstructed Pair/sm signal yield / Generated/sm/{Omega2ll,Phi2ll}/uls/hs signal yield from the corresponding MC TTCA configuration.")
    .Write();
  TNamed("correctedYieldPerBinDefinition",
         "Y_corr_bin = N_raw / (N_event * A*epsilon).")
    .Write();
  TNamed("correctedYieldDensityDefinition",
         "dY_corr/dpT = N_raw / (N_event * A*epsilon * Delta_pT).")
    .Write();
  TNamed("correctedYieldRapidityDensityDefinition",
         "dY_corr/dy = N_raw / (N_event * A*epsilon * Delta_y), integrated over 0.3 <= pT_mumu <= 10 GeV/c.")
    .Write();
  TNamed("branchingRatioTreatment",
         "No branching-ratio correction is applied because it cancels in the TTCA comparison.")
    .Write();
  TNamed("uncertaintyCaveat",
         "Data raw-yield and MC A*epsilon uncertainties are propagated as independent. Correlations between TTCA configurations are not included.")
    .Write();
  TNamed("rapiditySelection", "Input selection: -4.0 < y_mumu < -2.5").Write();
  TNamed("ptSelection", "Data mass spectra and fitted yields use 0.3 <= pT_mumu <= 10 GeV/c; pT < 0.3 GeV/c is excluded.").Write();
  TNamed("outputFormat", "All numerical objects and canvases are stored only in ROOT format.")
    .Write();
  TNamed("peakFitDefinition",
         "For every pT interval and TTCA configuration, the LikeSignSig_fit histogram, totalfit, fitResult, peak-only histogram, backgroundModel metadata, and overlay canvas are copied from PeakFit_CrystalBall_Results.root under peak_fit/ for the two TTCA configurations.")
    .Write();
  TNamed("massRebinDefinition",
         "The data mass spectra used for Like-Sign subtraction and peak fits are rebinned by a factor of 2 immediately after the pT projection. SEPM, SEPP, SEMM, MEPM, MEPP, and MEMM use the same rebinned mass bins.")
    .Write();
  TParameter<double>(ComparisonObjectName("data_selected_events_ttca_true", comparison), dataTrueEventCount).Write();
  TParameter<double>(ComparisonObjectName("data_selected_events_ttca_false", comparison), dataFalseEventCount).Write();
  TParameter<double>(ComparisonObjectName("mc_selected_events_ttca_true", comparison), mcTrueEventCount).Write();
  TParameter<double>(ComparisonObjectName("mc_selected_events_ttca_false", comparison), mcFalseEventCount).Write();

  bool success = true;
  success = CopyPeakFitResults(outputFile, peakFitFile, data, comparison) && success;
  success = WriteMassStep(outputFile,
                          made1DFile,
                          data,
                          dataTrueEventCount,
                          dataFalseEventCount,
                          "SEPM",
                          "mass/same_event_unlike_sign",
                          "Same-event unlike-sign dimuon mass",
                          true,
                          comparison) && success;
  success = WriteMassStep(outputFile,
                          likeSignFile,
                          data,
                          dataTrueEventCount,
                          dataFalseEventCount,
                          "LikeSignBG",
                          "mass/like_sign_combinatorial_bg",
                          "Like-Sign combinatorial background dimuon mass",
                          true,
                          comparison) && success;
  success = WriteMassStep(outputFile,
                          likeSignFile,
                          data,
                          dataTrueEventCount,
                          dataFalseEventCount,
                          "LikeSignSig",
                          "mass/cb_subtracted",
                          "Like-Sign combinatorial-background-subtracted dimuon mass",
                          false,
                          comparison) && success;
  success = WriteLikeSignMetricStep(outputFile,
                                    likeSignFile,
                                    data,
                                    "Rfactor",
                                    "mass/like_sign_r_factor",
                                    "Like-Sign mixed-event R factor",
                                    "R factor",
                                    comparison) && success;
  success = WriteLikeSignMetricStep(outputFile,
                                    likeSignFile,
                                    data,
                                    "LikeSign_S_over_B",
                                    "mass/like_sign_s_over_b",
                                    "Like-Sign S/B",
                                    "S/B",
                                    comparison) && success;
  success = WriteLikeSignMetricStep(outputFile,
                                    likeSignFile,
                                    data,
                                    "LikeSign_S_over_sqrtSplus2B",
                                    "mass/like_sign_significance",
                                    "Like-Sign significance",
                                    "S/#sqrt{S+2B}",
                                    comparison) && success;

  for (const TString meson : {TString("omega"), TString("phi")}) {
    const TString particleLabel = meson.EqualTo("omega") ? "#omega" : "#phi";
    auto* rawTrue = GetYieldGraph(dataYieldFile,
                                  data.ttcaOnDirectory,
                                  meson,
                                  Form("%s_raw_yield_ttca_true", meson.Data()));
    auto* rawFalse = GetYieldGraph(dataYieldFile,
                                   data.ttcaOffDirectory,
                                   meson,
                                   Form("%s_raw_yield_ttca_false", meson.Data()));
    auto* efficiencyTrue = GetAcceptanceEfficiencyHistogram(
      efficiencyFile,
      mc.ttcaOnDirectory,
      meson,
      Form("%s_acceptance_efficiency_ttca_true", meson.Data()));
    auto* efficiencyFalse = GetAcceptanceEfficiencyHistogram(
      efficiencyFile,
      mc.ttcaOffDirectory,
      meson,
      Form("%s_acceptance_efficiency_ttca_false", meson.Data()));
    if (!rawTrue || !rawFalse || !efficiencyTrue || !efficiencyFalse) {
      success = false;
      delete rawTrue;
      delete rawFalse;
      delete efficiencyTrue;
      delete efficiencyFalse;
      continue;
    }

    success = WriteGraphComparison(outputFile,
                                   Form("%s/raw_yield", meson.Data()),
                                   rawTrue,
                                   rawFalse,
                                   Form("%s extracted raw signal", particleLabel.Data()),
                                   "Raw yield",
                                   comparison) && success;
    efficiencyTrue->GetXaxis()->SetTitle("#it{p}_{T,#mu#mu} (GeV/#it{c})");
    efficiencyFalse->GetXaxis()->SetTitle("#it{p}_{T,#mu#mu} (GeV/#it{c})");
    success = WriteHistogramComparison(outputFile,
                                       Form("%s/acceptance_efficiency", meson.Data()),
                                       efficiencyTrue,
                                       efficiencyFalse,
                                       Form("%s acceptance #times efficiency", particleLabel.Data()),
                                       "A #times #varepsilon",
                                       false,
                                       comparison) && success;

    auto* correctedPerBinTrue = MakeCorrectedYieldGraph(
      rawTrue,
      efficiencyTrue,
      dataTrueEventCount,
      false,
      Form("%s_corrected_yield_per_bin_ttca_true", meson.Data()));
    auto* correctedPerBinFalse = MakeCorrectedYieldGraph(
      rawFalse,
      efficiencyFalse,
      dataFalseEventCount,
      false,
      Form("%s_corrected_yield_per_bin_ttca_false", meson.Data()));
    auto* correctedDensityTrue = MakeCorrectedYieldGraph(
      rawTrue,
      efficiencyTrue,
      dataTrueEventCount,
      true,
      Form("%s_corrected_yield_density_ttca_true", meson.Data()));
    auto* correctedDensityFalse = MakeCorrectedYieldGraph(
      rawFalse,
      efficiencyFalse,
      dataFalseEventCount,
      true,
      Form("%s_corrected_yield_density_ttca_false", meson.Data()));
    success = WriteGraphComparison(outputFile,
                                   Form("%s/corrected_yield_per_bin", meson.Data()),
                                   correctedPerBinTrue,
                                   correctedPerBinFalse,
                                   Form("%s corrected yield per pT bin", particleLabel.Data()),
                                   "N_{raw}/(N_{event} A#varepsilon)",
                                   comparison) && success;
    success = WriteGraphComparison(outputFile,
                                   Form("%s/corrected_yield_density", meson.Data()),
                                   correctedDensityTrue,
                                   correctedDensityFalse,
                                   Form("%s corrected yield density", particleLabel.Data()),
                                   "1/N_{event} dN_{corr}/d#it{p}_{T}",
                                   comparison) && success;

    delete rawTrue;
    delete rawFalse;
    delete efficiencyTrue;
    delete efficiencyFalse;
    delete correctedPerBinTrue;
    delete correctedPerBinFalse;
    delete correctedDensityTrue;
    delete correctedDensityFalse;
  }

  for (const TString meson : {TString("omega"), TString("phi")}) {
    const TString particleLabel = meson.EqualTo("omega") ? "#omega" : "#phi";
    auto* rawTrue = GetRapidityYieldGraph(dataYieldFile,
                                          data.ttcaOnDirectory,
                                          meson,
                                          Form("%s_raw_yield_y_ttca_true", meson.Data()));
    auto* rawFalse = GetRapidityYieldGraph(dataYieldFile,
                                           data.ttcaOffDirectory,
                                           meson,
                                           Form("%s_raw_yield_y_ttca_false", meson.Data()));
    auto* efficiencyTrue = GetAcceptanceEfficiencyRapidityHistogram(
      efficiencyFile,
      mc.ttcaOnDirectory,
      meson,
      Form("%s_acceptance_efficiency_y_ttca_true", meson.Data()));
    auto* efficiencyFalse = GetAcceptanceEfficiencyRapidityHistogram(
      efficiencyFile,
      mc.ttcaOffDirectory,
      meson,
      Form("%s_acceptance_efficiency_y_ttca_false", meson.Data()));
    if (!rawTrue || !rawFalse || !efficiencyTrue || !efficiencyFalse) {
      success = false;
      delete rawTrue;
      delete rawFalse;
      delete efficiencyTrue;
      delete efficiencyFalse;
      continue;
    }

    const TString xAxisTitle = "#it{y}_{#mu#mu}";
    success = WriteGraphComparison(outputFile,
                                   Form("rapidity/%s/raw_yield", meson.Data()),
                                   rawTrue,
                                   rawFalse,
                                   Form("%s extracted raw signal vs rapidity", particleLabel.Data()),
                                   "Raw yield",
                                   comparison,
                                   xAxisTitle) && success;
    efficiencyTrue->GetXaxis()->SetTitle(xAxisTitle);
    efficiencyFalse->GetXaxis()->SetTitle(xAxisTitle);
    success = WriteHistogramComparison(outputFile,
                                       Form("rapidity/%s/acceptance_efficiency", meson.Data()),
                                       efficiencyTrue,
                                       efficiencyFalse,
                                       Form("%s acceptance #times efficiency vs rapidity",
                                            particleLabel.Data()),
                                       "A #times #varepsilon",
                                       false,
                                       comparison) && success;

    auto* correctedPerBinTrue = MakeCorrectedYieldGraph(
      rawTrue,
      efficiencyTrue,
      dataTrueEventCount,
      false,
      Form("%s_corrected_yield_y_per_bin_ttca_true", meson.Data()));
    auto* correctedPerBinFalse = MakeCorrectedYieldGraph(
      rawFalse,
      efficiencyFalse,
      dataFalseEventCount,
      false,
      Form("%s_corrected_yield_y_per_bin_ttca_false", meson.Data()));
    auto* correctedDensityTrue = MakeCorrectedYieldGraph(
      rawTrue,
      efficiencyTrue,
      dataTrueEventCount,
      true,
      Form("%s_corrected_yield_y_density_ttca_true", meson.Data()));
    auto* correctedDensityFalse = MakeCorrectedYieldGraph(
      rawFalse,
      efficiencyFalse,
      dataFalseEventCount,
      true,
      Form("%s_corrected_yield_y_density_ttca_false", meson.Data()));
    success = WriteGraphComparison(outputFile,
                                   Form("rapidity/%s/corrected_yield_per_bin", meson.Data()),
                                   correctedPerBinTrue,
                                   correctedPerBinFalse,
                                   Form("%s corrected yield per rapidity bin", particleLabel.Data()),
                                   "N_{raw}/(N_{event} A#varepsilon)",
                                   comparison,
                                   xAxisTitle) && success;
    success = WriteGraphComparison(outputFile,
                                   Form("rapidity/%s/corrected_yield_density", meson.Data()),
                                   correctedDensityTrue,
                                   correctedDensityFalse,
                                   Form("%s corrected yield density vs rapidity", particleLabel.Data()),
                                   "1/N_{event} dN_{corr}/d#it{y}_{#mu#mu}",
                                   comparison,
                                   xAxisTitle) && success;

    delete rawTrue;
    delete rawFalse;
    delete efficiencyTrue;
    delete efficiencyFalse;
    delete correctedPerBinTrue;
    delete correctedPerBinFalse;
    delete correctedDensityTrue;
    delete correctedDensityFalse;
  }

  efficiencyFile.Close();
  dataYieldFile.Close();
  peakFitFile.Close();
  likeSignFile.Close();
  made1DFile.Close();
  mcInputFile.Close();
  dataInputFile.Close();
  return success;
}

constexpr std::array<const char*, 3> kWeightedStates = {"true", "false", "true_weight"};
constexpr std::size_t kWeightedBaseline = 2;
constexpr std::array<Color_t, 3> kWeightedDataColors = {kBlue + 1, kRed + 1, kBlack};
constexpr std::array<Color_t, 3> kWeightedMcColors = {kAzure + 2, kRed - 4, kGray + 2};
constexpr std::array<Style_t, 3> kWeightedMarkers = {kFullSquare, kFullDiamond, kFullCircle};
constexpr std::array<Style_t, 3> kWeightedMcMarkers = {kFullCross, kFullCrossX, kFourSquaresX};
constexpr char kPtTitle[] = "#it{p}_{T,#mu#mu} (GeV/#it{c})";
constexpr char kMassTitle[] = "#it{m}_{#mu#mu} (GeV/#it{c}^{2})";
using StateGraphs = std::array<std::unique_ptr<TGraphErrors>, kWeightedStates.size()>;

struct PlotXSelection {
  double axisMinimum;
  double firstPoint;
};

constexpr PlotXSelection kCorrectedYieldPtDisplay{0.0, 0.5};

struct ComparisonSeries {
  TGraphErrors* graph;
  TString label;
};

bool DrawCombinedTTCAComparison(TDirectory& output, const TString& title, const char* xTitle,
                                const char* topTitle, const char* bottomTitle,
                                std::vector<ComparisonSeries> top,
                                std::vector<ComparisonSeries> bottom,
                                const TTCAComparison& annotation, bool logY = false,
                                bool topUnity = false, const PlotXSelection* xSelection = nullptr)
{
  std::vector<std::unique_ptr<TGraphErrors>> shownGraphs;
  if (xSelection) {
    for (auto* seriesList : {&top, &bottom}) {
      for (auto& series : *seriesList) {
        auto shown = std::make_unique<TGraphErrors>(*series.graph);
        for (int i = shown->GetN() - 1; i >= 0; --i) {
          if (shown->GetPointX(i) < xSelection->firstPoint) shown->RemovePoint(i);
        }
        series.graph = shown.get();
        shownGraphs.push_back(std::move(shown));
      }
    }
  }
  std::vector<TGraphErrors*> topGraphs, bottomGraphs;
  for (const auto& series : top) topGraphs.push_back(series.graph);
  for (const auto& series : bottom) bottomGraphs.push_back(series.graph);
  double xMin, xMax, yMin, yMax;
  double unusedXMin, unusedXMax, ratioMin, ratioMax;
  GetGraphRange(topGraphs, xMin, xMax, yMin, yMax);
  GetGraphRange(bottomGraphs, unusedXMin, unusedXMax, ratioMin, ratioMax);
  if (xSelection) xMin = xSelection->axisMinimum;
  if (!(xMax > xMin) || !(yMax >= yMin) || !(ratioMax >= ratioMin)) return false;
  const double ySpan = std::max(1.e-12, yMax - yMin);
  if (logY) {
    double firstPositive = std::numeric_limits<double>::max();
    for (const auto* graph : topGraphs) {
      for (int i = 0; i < graph->GetN(); ++i) {
        const double value = graph->GetPointY(i);
        if (value > 0.) firstPositive = std::min(firstPositive, value);
      }
    }
    logY = firstPositive < std::numeric_limits<double>::max();
    if (logY) {
      yMin = 0.5 * firstPositive;
      yMax = yMin * std::pow(std::max(10., yMax / yMin), 1.45);
    }
  }
  if (!logY) {
    yMin = std::min(yMin - 0.1 * ySpan, topUnity ? 0.9 : 0.);
    yMax = std::max(yMax + 0.50 * ySpan, topUnity ? 1.1 : 0.);
  }
  const double ratioSpan = std::max(0.1, ratioMax - ratioMin);
  ratioMin = std::min(0.9, ratioMin - 0.15 * ratioSpan);
  ratioMax = std::max(1.1, ratioMax + 0.15 * ratioSpan);

  TString canvasName = output.GetName();
  canvasName += "_ttca_canvas";
  TCanvas canvas(canvasName, title, 850, 850);
  auto* upper = new TPad("upper", "", 0., 0.33, 1., 1.);
  upper->SetTicks(1, 1);
  upper->SetLeftMargin(0.16);
  upper->SetBottomMargin(0.02);
  upper->SetTopMargin(0.07);
  upper->SetLogy(logY);
  upper->Draw();
  upper->cd();
  auto* topFrame = upper->DrawFrame(xMin, yMin, xMax, yMax);
  topFrame->GetXaxis()->SetLabelSize(0.);
  topFrame->GetYaxis()->SetTitle(topTitle);
  topFrame->GetYaxis()->SetTitleSize(0.05);
  topFrame->GetYaxis()->SetLabelSize(0.04);
  topFrame->GetYaxis()->SetTitleOffset(1.35);
  if (topUnity) DrawUnityLine(xMin, xMax);
  for (const auto& series : top) series.graph->Draw("PZ SAME");
  auto* legend = new TLegend(0.60, top.size() > 3 ? 0.72 : 0.76, 0.93, 0.91);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.034);
  for (const auto& series : top) legend->AddEntry(series.graph, series.label, "p");
  legend->Draw();
  if (xSelection) {
    DrawProductionAnnotation(annotation, "",
                             Form("Points at #it{p}_{T,#mu#mu} #geq %.1f GeV/#it{c}",
                                  xSelection->firstPoint));
  } else if (TString(xTitle) == kPtTitle) {
    const auto& ptEdges = GetMaking1DPtEdges();
    DrawProductionAnnotation(annotation, "",
                             Form("%.1f #leq #it{p}_{T,#mu#mu} < %.1f GeV/#it{c}",
                                  ptEdges.front(), ptEdges.back()));
  } else {
    DrawProductionAnnotation(annotation);
  }
  TLatex titleText;
  titleText.SetNDC();
  titleText.SetTextFont(42);
  titleText.SetTextSize(0.034);
  titleText.DrawLatex(0.17, 0.79, title);

  canvas.cd();
  auto* lower = new TPad("lower", "", 0., 0., 1., 0.33);
  lower->SetTicks(1, 1);
  lower->SetLeftMargin(0.16);
  lower->SetTopMargin(0.02);
  lower->SetBottomMargin(0.30);
  lower->Draw();
  lower->cd();
  auto* ratioFrame = lower->DrawFrame(xMin, ratioMin, xMax, ratioMax);
  ratioFrame->GetXaxis()->SetTitle(xTitle);
  ratioFrame->GetXaxis()->SetLabelSize(0.09);
  ratioFrame->GetXaxis()->SetTitleSize(0.11);
  ratioFrame->GetYaxis()->SetTitle(bottomTitle);
  ratioFrame->GetYaxis()->SetLabelSize(0.08);
  ratioFrame->GetYaxis()->SetTitleSize(0.085);
  ratioFrame->GetYaxis()->SetTitleOffset(0.85);
  DrawUnityLine(xMin, xMax);
  for (const auto& series : bottom) series.graph->Draw("PZ SAME");
  canvas.cd();
  output.cd();
  return canvas.Write() > 0;
}

std::unique_ptr<TGraphErrors> HistogramPoints(
  const TH1& histogram, double xMin = -std::numeric_limits<double>::infinity(),
  double xMax = std::numeric_limits<double>::infinity())
{
  auto graph = std::make_unique<TGraphErrors>();
  graph->SetName(TString(histogram.GetName()) + "_points");
  for (int bin = 1; bin <= histogram.GetNbinsX(); ++bin) {
    const double center = histogram.GetBinCenter(bin);
    if (center < xMin || center > xMax) continue;
    const int point = graph->GetN();
    graph->SetPoint(point, center, histogram.GetBinContent(bin));
    graph->SetPointError(point, 0.5 * histogram.GetBinWidth(bin), histogram.GetBinError(bin));
  }
  return graph;
}

bool WriteWeightedStateComparison(TDirectory& output, const StateGraphs& spectra,
                                  const TString& title, const char* xTitle, const char* yTitle,
                                  const TTCAComparison& annotation, bool logY = false,
                                  const PlotXSelection* xSelection = nullptr,
                                  const std::array<Color_t, 3>& colors = kWeightedDataColors)
{
  StateGraphs ratios;
  std::vector<ComparisonSeries> top, bottom;
  output.cd();
  for (std::size_t i = 0; i < spectra.size(); ++i) {
    if (!spectra[i] || spectra[i]->GetN() == 0) return false;
    StyleGraph(spectra[i].get(), colors[i], kWeightedMarkers[i]);
    spectra[i]->Write();
    top.push_back({spectra[i].get(), TString("TTCA=") + kWeightedStates[i]});
    if (i == kWeightedBaseline) continue;
    ratios[i].reset(MakeRatioGraph(spectra[i].get(), spectra[kWeightedBaseline].get(),
                                  Form("ttca_%s_over_true_weight", kWeightedStates[i])));
    if (ratios[i]->GetN() == 0) return false;
    StyleGraph(ratios[i].get(), colors[i], kWeightedMarkers[i]);
    ratios[i]->Write();
    bottom.push_back({ratios[i].get(), ""});
  }
  return DrawCombinedTTCAComparison(output, title, xTitle, yTitle, "Ratio to true_weight",
                                    top, bottom, annotation, logY, false, xSelection);
}

bool WriteWeightedPtDoubleRatio(TDirectory& output, const StateGraphs& data,
                                const StateGraphs& mc, const TString& title,
                                const TTCAComparison& annotation)
{
  StateGraphs dataRatios, mcRatios, doubleRatios;
  std::vector<ComparisonSeries> top, bottom;
  output.cd();
  for (std::size_t i = 0; i < kWeightedStates.size(); ++i) {
    if (!data[i] || !mc[i]) return false;
    data[i]->Write();
    mc[i]->Write();
    if (i == kWeightedBaseline) continue;
    const TString suffix = Form("ttca_%s_over_true_weight", kWeightedStates[i]);
    dataRatios[i].reset(MakeRatioGraph(data[i].get(), data[kWeightedBaseline].get(),
                                     "data_" + suffix));
    mcRatios[i].reset(MakeRatioGraph(mc[i].get(), mc[kWeightedBaseline].get(), "mc_" + suffix));
    doubleRatios[i].reset(MakeRatioGraph(dataRatios[i].get(), mcRatios[i].get(),
                                       "data_over_mc_" + suffix));
    if (doubleRatios[i]->GetN() == 0) return false;
    StyleGraph(dataRatios[i].get(), kWeightedDataColors[i], kWeightedMarkers[i]);
    StyleGraph(mcRatios[i].get(), kWeightedMcColors[i], kWeightedMcMarkers[i]);
    StyleGraph(doubleRatios[i].get(), kWeightedDataColors[i], kWeightedMarkers[i]);
    dataRatios[i]->Write();
    mcRatios[i]->Write();
    doubleRatios[i]->Write();
    top.push_back({dataRatios[i].get(), TString("Data, TTCA=") + kWeightedStates[i]});
    top.push_back({mcRatios[i].get(), TString("MC, TTCA=") + kWeightedStates[i]});
    bottom.push_back({doubleRatios[i].get(), ""});
  }
  return DrawCombinedTTCAComparison(output, title, kPtTitle,
                                    "Yield / true_weight", "Data / MC",
                                    top, bottom, annotation, false, true);
}

bool DrawMassDiagnosticPanel(TVirtualPad& pad, const std::vector<ComparisonSeries>& series,
                             double xMin, double xMax, const char* xTitle, const char* yTitle,
                             const TTCAComparison& annotation, const TString& ptLabel,
                             bool zeroLine = false)
{
  std::vector<TGraphErrors*> graphs;
  for (const auto& item : series) graphs.push_back(item.graph);
  double ignoredXMin, ignoredXMax, yMin, yMax;
  GetGraphRange(graphs, ignoredXMin, ignoredXMax, yMin, yMax);
  if (!(yMax >= yMin)) return false;
  if (zeroLine) {
    yMin = std::min(0., yMin);
    yMax = std::max(0., yMax);
  }
  const double span = std::max(1.e-9, yMax - yMin);
  pad.cd();
  pad.SetTicks(1, 1);
  pad.SetLeftMargin(0.17);
  pad.SetBottomMargin(0.13);
  pad.SetTopMargin(0.05);
  auto* frame = pad.DrawFrame(xMin, yMin - 0.12 * span, xMax, yMax + 0.65 * span);
  frame->GetXaxis()->SetTitle(xTitle);
  frame->GetYaxis()->SetTitle(yTitle);
  for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
    axis->SetNdivisions(510);
    axis->SetTitleSize(0.045);
    axis->SetLabelSize(0.04);
  }
  frame->GetYaxis()->SetTitleOffset(1.65);
  if (zeroLine) {
    auto* line = new TLine(xMin, 0., xMax, 0.);
    line->SetLineColor(kGray + 2);
    line->SetLineStyle(2);
    line->Draw();
  }

  auto* legend = new TLegend(series.size() > 3 ? 0.47 : 0.56, 0.73, 0.94, 0.91);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.031);
  if (series.size() > 3) legend->SetNColumns(2);
  for (const auto& item : series) {
    if (item.graph->GetN() == 0) continue;
    item.graph->Draw("PZ SAME");
    legend->AddEntry(item.graph, item.label, "p");
  }
  legend->Draw();
  DrawProductionAnnotation(annotation, "", ptLabel.Data());
  return true;
}

double CountMcMassWindow(TH1& mass, double mean, double sigma)
{
  return mass.Integral(mass.FindBin(mean - kNominalPeakWindowSigmas * sigma),
                       mass.FindBin(mean + kNominalPeakWindowSigmas * sigma));
}

bool WriteWeightedMassDiagnostics(TDirectory& mesonOutput, TFile& peakFit, TFile& efficiency,
                                  TFile& mcMassFile, const std::array<TString, 3>& dataDirs,
                                  const std::array<TString, 3>& mcDirs, const TString& meson,
                                  const TTCAComparison& annotation)
{
  const bool omega = meson == "omega";
  const TString particle = omega ? "Omega" : "Phi";
  const TString particleLabel = omega ? "#omega" : "#phi";
  const double massMin = omega ? 0.65 : 0.925;
  const double massMax = omega ? 0.85 : 1.10;
  const auto& ptEdges = GetMaking1DPtEdges();
  auto* output = mesonOutput.mkdir("mass_fit_comparison");
  auto* distributions = output ? output->mkdir("mass_distributions") : nullptr;
  if (!distributions || ptEdges.size() < 2) return false;
  output->cd();
  TNamed("dataFitSelection",
         "Mean and sigma use valid simultaneous fits with status 0, covariance status 3 and positive NDF. Mass spectra retain failed fits for inspection.").Write();
  TNamed("massSpectrumDefinition",
         "Data shows the stored Like-Sign signal minus the fitted correlated background; MC shows the truth-matched reconstructed signal. Each panel keeps the original mass bins and counts.").Write();
  TNamed("windowVariation",
         "On the MC TTCA=false reconstructed spectrum, hold the fitted MC TTCA=false mean fixed and replace only sigma. Change (%) = 100 * (own count / reference count - 1), with inclusive FindBin(mean +/- 3*sigma) limits. Graphs show central variations.").Write();

  const char* parameterNames[] = {"mean_mass", "mass_width"};
  const char* mcKeys[] = {"MeanMass", "MassWidth"};
  const char* parameterTitles[] = {"Crystal Ball mean (MeV/#it{c}^{2})",
                                   "Crystal Ball #sigma (MeV/#it{c}^{2})"};
  std::array<StateGraphs, 2> dataParameters, mcParameters;
  std::array<std::array<TGraphErrors*, 3>, 2> mcInputs{};
  for (std::size_t q = 0; q < dataParameters.size(); ++q) {
    for (std::size_t i = 0; i < dataDirs.size(); ++i) {
      mcInputs[q][i] = dynamic_cast<TGraphErrors*>(efficiency.Get(
        Form("%s/CB/%s/%s_%s_Pt", mcDirs[i].Data(), particle.Data(), mcKeys[q], particle.Data())));
      if (!mcInputs[q][i]) return false;
      dataParameters[q][i] = std::make_unique<TGraphErrors>();
      mcParameters[q][i] = std::make_unique<TGraphErrors>();
      dataParameters[q][i]->SetName(Form("data_%s_ttca_%s", parameterNames[q], kWeightedStates[i]));
      mcParameters[q][i]->SetName(Form("mc_%s_ttca_%s", parameterNames[q], kWeightedStates[i]));
    }
  }

  constexpr std::size_t withoutTTCA = 1;
  constexpr double massToMeV = 1000.;
  TGraphErrors windowMc, windowData;
  windowMc.SetName("vs_mc_true_weight_sigma");
  windowData.SetName("vs_data_false_sigma");
  double ownMcSum = 0., refMcSum = 0., ownDataSum = 0., refDataSum = 0.;
  double commonPtMin = std::numeric_limits<double>::max();
  double commonPtMax = 0.;
  for (std::size_t pt = 0; pt + 1 < ptEdges.size(); ++pt) {
    const double lo = ptEdges[pt], hi = ptEdges[pt + 1];
    const double x = 0.5 * (lo + hi), ex = 0.5 * (hi - lo);
    const TString ptBin = Form("Pt_%.2fto%.2f", lo, hi);
    const TString ptLabel = Form("%.2f #leq #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}", lo, hi);
    std::array<GraphPoint, 3> mcMean{}, mcSigma{};
    bool hasMcParameters = true;
    for (std::size_t i = 0; i < mcDirs.size(); ++i) {
      hasMcParameters = FindPointAtX(mcInputs[0][i], x, mcMean[i]) &&
                        FindPointAtX(mcInputs[1][i], x, mcSigma[i]) &&
                        std::abs(mcMean[i].ex - ex) < 1.e-6 &&
                        std::abs(mcSigma[i].ex - ex) < 1.e-6 &&
                        std::isfinite(mcMean[i].y) && mcSigma[i].y > 0. &&
                        std::isfinite(mcSigma[i].y) && hasMcParameters;
    }
    if (!hasMcParameters) continue;
    commonPtMin = std::min(commonPtMin, lo);
    commonPtMax = std::max(commonPtMax, hi);
    auto* massDir = distributions->mkdir(ptBin);
    if (!massDir) return false;
    StateGraphs dataMassPoints, mcMassPoints;
    std::vector<ComparisonSeries> dataSeries, mcSeries;
    for (std::size_t i = 0; i < dataDirs.size(); ++i) {
      const TString dataPath = dataDirs[i] + "/" + ptBin;
      auto* result = dynamic_cast<TFitResult*>(peakFit.Get(dataPath + "/fitResult"));
      auto* fit = dynamic_cast<TF1*>(peakFit.Get(dataPath + "/totalfit"));
      auto* background = dynamic_cast<TParameter<int>*>(peakFit.Get(dataPath + "/backgroundModel"));
      auto* dataMass = dynamic_cast<TH1*>(peakFit.Get(dataPath + "/LikeSignSig_PeakOnly"));
      auto* mcMass = dynamic_cast<TH1*>(mcMassFile.Get(
        mcDirs[i] + "/Reconstructed/" + particle + "/" + ptBin + "/SEPM"));
      if (!dataMass || !mcMass) return false;
      const bool goodData = result && fit && background && result->IsValid() &&
                            result->Status() == 0 && result->CovMatrixStatus() == 3 &&
                            result->Ndf() > 0;
      const int offset = (background && background->GetVal() == 1 ? 3 : 2) + (omega ? 0 : 5);
      const std::array<GraphPoint, 2> mcShape = {mcMean[i], mcSigma[i]};
      for (std::size_t q = 0; q < mcShape.size(); ++q) {
        auto& mcGraph = *mcParameters[q][i];
        const int n = mcGraph.GetN();
        mcGraph.SetPoint(n, x, massToMeV * mcShape[q].y);
        mcGraph.SetPointError(n, ex, massToMeV * mcShape[q].ey);
        if (goodData) {
          auto& dataGraph = *dataParameters[q][i];
          const int par = offset + 1 + static_cast<int>(q);
          const int nData = dataGraph.GetN();
          dataGraph.SetPoint(nData, x, massToMeV * fit->GetParameter(par));
          dataGraph.SetPointError(nData, ex, massToMeV * fit->GetParError(par));
        }
      }
      massDir->cd();
      dataMass->Write(Form("data_ttca_%s", kWeightedStates[i]));
      mcMass->Write(Form("mc_ttca_%s", kWeightedStates[i]));
      dataMassPoints[i] = HistogramPoints(*dataMass, massMin, massMax);
      mcMassPoints[i] = HistogramPoints(*mcMass, massMin, massMax);
      StyleGraph(dataMassPoints[i].get(), kWeightedDataColors[i], kWeightedMarkers[i]);
      StyleGraph(mcMassPoints[i].get(), kWeightedMcColors[i], kWeightedMcMarkers[i]);
      const TString label = TString("TTCA=") + kWeightedStates[i];
      dataSeries.push_back({dataMassPoints[i].get(), goodData ? label : label + " (fit failed)"});
      mcSeries.push_back({mcMassPoints[i].get(), label});

      if (i != withoutTTCA) continue;
      const double mean = mcMean[i].y;
      const double own = CountMcMassWindow(*mcMass, mean, mcSigma[i].y);
      const double refMc = CountMcMassWindow(*mcMass, mean, mcSigma[kWeightedBaseline].y);
      if (refMc > 0.) {
        windowMc.SetPoint(windowMc.GetN(), x, 100. * (own / refMc - 1.));
        ownMcSum += own;
        refMcSum += refMc;
      }
      if (goodData) {
        const double refData = CountMcMassWindow(*mcMass, mean, fit->GetParameter(offset + 2));
        if (refData > 0.) {
          windowData.SetPoint(windowData.GetN(), x, 100. * (own / refData - 1.));
          ownDataSum += own;
          refDataSum += refData;
        }
      }
    }
    const TString canvasName = meson + "_" + ptBin + "_mass";
    TCanvas canvas(canvasName, particleLabel + " mass comparison", 1200, 550);
    canvas.Divide(2, 1, 0.003, 0.);
    auto* dataPad = canvas.cd(1);
    if (!dataPad || !DrawMassDiagnosticPanel(*dataPad, dataSeries, massMin, massMax, kMassTitle,
                                              "Data peak residual / mass bin", annotation, ptLabel)) return false;
    auto* mcPad = canvas.cd(2);
    if (!mcPad || !DrawMassDiagnosticPanel(*mcPad, mcSeries, massMin, massMax, kMassTitle,
                                            "Truth-matched MC / mass bin", annotation, ptLabel)) return false;
    massDir->cd();
    if (canvas.Write() <= 0) return false;
  }
  if (!(commonPtMax > commonPtMin) || !(refMcSum > 0.)) return false;

  const TString ptLabel = Form("%.2f #leq #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}", commonPtMin, commonPtMax);
  for (std::size_t q = 0; q < dataParameters.size(); ++q) {
    auto* directory = output->mkdir(parameterNames[q]);
    if (!directory) return false;
    directory->cd();
    std::vector<ComparisonSeries> series;
    for (std::size_t i = 0; i < dataDirs.size(); ++i) {
      StyleGraph(dataParameters[q][i].get(), kWeightedDataColors[i], kWeightedMarkers[i]);
      StyleGraph(mcParameters[q][i].get(), kWeightedMcColors[i], kWeightedMcMarkers[i]);
      dataParameters[q][i]->Write();
      mcParameters[q][i]->Write();
      series.push_back({dataParameters[q][i].get(), TString("Data, TTCA=") + kWeightedStates[i]});
      series.push_back({mcParameters[q][i].get(), TString("MC, TTCA=") + kWeightedStates[i]});
    }
    TCanvas canvas(meson + "_" + parameterNames[q], particleLabel + " fit comparison", 940, 650);
    if (!DrawMassDiagnosticPanel(canvas, series, commonPtMin, commonPtMax, kPtTitle,
                                 parameterTitles[q], annotation, ptLabel)) return false;
    directory->cd();
    if (canvas.Write() <= 0) return false;
  }

  auto* window = output->mkdir("mc_false_window_effect");
  if (!window) return false;
  window->cd();
  StyleGraph(&windowMc, kWeightedMcColors[kWeightedBaseline], kWeightedMcMarkers[kWeightedBaseline]);
  StyleGraph(&windowData, kWeightedDataColors[withoutTTCA], kWeightedMarkers[withoutTTCA]);
  windowMc.Write();
  windowData.Write();
  TParameter<int>("bins_vs_mc_true_weight", windowMc.GetN()).Write();
  TParameter<int>("bins_vs_data_false", windowData.GetN()).Write();
  TParameter<double>("change_percent_vs_mc_true_weight", 100. * (ownMcSum / refMcSum - 1.)).Write();
  if (refDataSum > 0.) {
    TParameter<double>("change_percent_vs_data_false", 100. * (ownDataSum / refDataSum - 1.)).Write();
  }
  const std::vector<ComparisonSeries> windowSeries = {
    {&windowMc, "MC, TTCA=true_weight #sigma"}, {&windowData, "Data, TTCA=false #sigma"}};
  TCanvas canvas(meson + "_mc_false_window_effect", particleLabel + " MC window effect", 940, 650);
  if (!DrawMassDiagnosticPanel(canvas, windowSeries, commonPtMin, commonPtMax, kPtTitle,
                               "MC false yield change (%)", annotation, ptLabel, true)) return false;
  window->cd();
  return canvas.Write() > 0;
}

bool WriteWeightedYieldWindow(TDirectory& output, TFile& dataYield, TFile& efficiency,
                              const std::array<TString, 3>& dataDirs, const std::array<TString, 3>& mcDirs,
                              const std::array<double, 3>& eventCounts, const TString& meson,
                              const TTCAComparison& annotation, int windowSigmas)
{
  const TString particle = meson == "omega" ? "#omega" : "#phi";
  const TString windowLabel = Form(" (#pm%d#sigma)", windowSigmas);
  auto* mesonDir = &output;
  output.cd();
  TParameter<int>("peakWindowSigmas", windowSigmas).Write();
  auto* efficiencyDir = mesonDir->mkdir("acceptance_efficiency");
  if (!efficiencyDir) return false;
  StateGraphs raw, mcYields, efficiencyPoints, corrected, density;
  for (std::size_t i = 0; i < raw.size(); ++i) {
    const TString name = Form("ttca_%s", kWeightedStates[i]);
    raw[i].reset(GetYieldGraph(dataYield, dataDirs[i], meson, "data_" + name + "_yield", windowSigmas));
    mcYields[i].reset(GetMcTruthMatchedYieldGraph(efficiency, mcDirs[i], meson, "mc_" + name + "_yield", windowSigmas));
    std::unique_ptr<TH1> acc(GetAcceptanceEfficiencyHistogram(efficiency, mcDirs[i], meson, "acceptance_efficiency_" + name, windowSigmas));
    if (!raw[i] || !mcYields[i] || !acc) return false;
    acc->GetXaxis()->SetTitle(kPtTitle);
    efficiencyDir->cd();
    acc->Write();
    efficiencyPoints[i] = HistogramPoints(*acc);
    corrected[i].reset(MakeCorrectedYieldGraph(raw[i].get(), acc.get(), eventCounts[i], false, "corrected_yield_per_bin_" + name));
    density[i].reset(MakeCorrectedYieldGraph(raw[i].get(), acc.get(), eventCounts[i], true, "corrected_yield_density_" + name));
  }
  auto* rawDir = mesonDir->mkdir("raw_yield");
  auto* correctedDir = mesonDir->mkdir("corrected_yield_per_bin");
  auto* densityDir = mesonDir->mkdir("corrected_yield_density");
  if (!rawDir || !correctedDir || !densityDir ||
      !WriteWeightedPtDoubleRatio(*mesonDir, raw, mcYields, particle + " yield double ratio" + windowLabel, annotation) ||
      !WriteWeightedStateComparison(*rawDir, raw, particle + " raw signal" + windowLabel, kPtTitle, "Raw yield", annotation) ||
      !WriteWeightedStateComparison(*efficiencyDir, efficiencyPoints, particle + " acceptance #times efficiency" + windowLabel,
                                    kPtTitle, "A #times #varepsilon", annotation,
                                    false, nullptr, kWeightedMcColors) ||
      !WriteWeightedStateComparison(*correctedDir, corrected, particle + " corrected yield per bin" + windowLabel,
                                    kPtTitle, "N_{raw}/(N_{event} A#varepsilon)", annotation,
                                    false, &kCorrectedYieldPtDisplay) ||
      !WriteWeightedStateComparison(*densityDir, density, particle + " corrected yield density" + windowLabel,
                                    kPtTitle, "1/N_{event} dN_{corr}/d#it{p}_{T}", annotation,
                                    false, &kCorrectedYieldPtDisplay)) {
    return false;
  }
  return true;
}

bool WriteWeightedPtResults(TFile& output, const SampleDefinition& data, const SampleDefinition& mc,
                            const TString& dataBaseline, const TString& mcBaseline,
                            const TTCAComparison& annotation)
{
  const std::array<TString, 3> dataDirs = {data.ttcaOnDirectory, data.ttcaOffDirectory, dataBaseline};
  const std::array<TString, 3> mcDirs = {mc.ttcaOnDirectory, mc.ttcaOffDirectory, mcBaseline};
  TFile dataInput(data.inputFile, "READ");
  TFile mcInput(mc.inputFile, "READ");
  TFile dataYield(data.outputDirectory + "/Yield_Results_CrystalBall.root", "READ");
  TFile efficiency(mc.outputDirectory + "/AcceptanceEfficiency_Both.root", "READ");
  TFile mcMassFile(mc.outputDirectory + "/Made1Dhist_mc.root", "READ");
  TFile made1D(data.outputDirectory + "/" + kDataMass1DFile, "READ");
  TFile likeSign(data.outputDirectory + "/LikeSignMethod.root", "READ");
  TFile peakFit(data.outputDirectory + "/PeakFit_CrystalBall_Results.root", "READ");
  if (dataInput.IsZombie() || mcInput.IsZombie() || dataYield.IsZombie() || efficiency.IsZombie() ||
      mcMassFile.IsZombie() || made1D.IsZombie() || likeSign.IsZombie() ||
      peakFit.IsZombie()) return false;

  auto* fits = output.mkdir("peak_fit");
  if (!fits) return false;
  std::array<double, 3> eventCounts{};
  for (std::size_t i = 0; i < kWeightedStates.size(); ++i) {
    eventCounts[i] = GetSelectedEventCount(dataInput, dataDirs[i]);
    const double mcEvents = GetSelectedEventCount(mcInput, mcDirs[i]);
    if (!(eventCounts[i] > 0.) || !(mcEvents > 0.)) return false;
    output.cd();
    TParameter<double>(Form("data_selected_events_ttca_%s", kWeightedStates[i]), eventCounts[i]).Write();
    TParameter<double>(Form("mc_selected_events_ttca_%s", kWeightedStates[i]), mcEvents).Write();
    TNamed(Form("data_ttca_%s_directory", kWeightedStates[i]), dataDirs[i].Data()).Write();
    TNamed(Form("mc_ttca_%s_directory", kWeightedStates[i]), mcDirs[i].Data()).Write();
    auto* source = peakFit.GetDirectory(dataDirs[i]);
    auto* destination = fits->mkdir(Form("ttca_%s", kWeightedStates[i]));
    if (!source || !destination || !CopyDirectoryContents(*source, *destination)) return false;
  }

  struct MassComparison {
    TFile& input;
    const char* object;
    const char* path;
    const char* title;
    const char* axis;
    bool perEvent;
    bool logY;
  };
  const MassComparison massComparisons[] = {
    {made1D, "SEPM", "mass/same_event_unlike_sign", "Same-event unlike-sign dimuon mass", "Pairs / event / mass bin", true, true},
    {likeSign, "LikeSignBG", "mass/like_sign_combinatorial_bg", "Like-Sign combinatorial background", "Pairs / event / mass bin", true, true},
    {likeSign, "LikeSignSig", "mass/cb_subtracted", "Background-subtracted dimuon mass", "Pairs / event / mass bin", true, false},
    {likeSign, "Rfactor", "mass/like_sign_r_factor", "Like-Sign mixed-event R factor", "R factor", false, false},
    {likeSign, "LikeSign_S_over_B", "mass/like_sign_s_over_b", "Like-Sign S/B", "S/B", false, false},
    {likeSign, "LikeSign_S_over_sqrtSplus2B", "mass/like_sign_significance", "Like-Sign significance", "S/#sqrt{S+2B}", false, false},
  };
  for (const auto& step : massComparisons) {
    auto* directory = output.mkdir(step.path, "", true);
    if (!directory) return false;
    StateGraphs spectra;
    for (std::size_t i = 0; i < spectra.size(); ++i) {
      const TString name = Form("ttca_%s", kWeightedStates[i]);
      std::unique_ptr<TH1> histogram(GetInclusiveMassHistogram(step.input, dataDirs[i], step.object, name));
      if (!histogram) return false;
      histogram->GetXaxis()->SetTitle(kMassTitle);
      directory->cd();
      if (step.perEvent) {
        histogram->Write("raw_counts_" + name);
        histogram->Scale(1. / eventCounts[i]);
        histogram->SetName("per_event_" + name);
      }
      histogram->Write();
      spectra[i] = HistogramPoints(*histogram);
    }
    if (!WriteWeightedStateComparison(*directory, spectra, step.title, kMassTitle, step.axis,
                                      annotation, step.logY)) return false;
  }

  for (const TString meson : {TString("omega"), TString("phi")}) {
    auto* mesonDir = output.mkdir(meson);
    if (!mesonDir) return false;
    if (!WriteWeightedYieldWindow(*mesonDir, dataYield, efficiency, dataDirs, mcDirs,
                                  eventCounts, meson, annotation, kNominalPeakWindowSigmas)) return false;
    for (const int windowSigmas : kAdditionalPeakWindowSigmas) {
      auto* windowDir = output.mkdir(PeakWindowDirectory(meson, windowSigmas), "", true);
      if (!windowDir ||
          !WriteWeightedYieldWindow(*windowDir, dataYield, efficiency, dataDirs, mcDirs,
                                    eventCounts, meson, annotation, windowSigmas)) return false;
    }
    if (!WriteWeightedMassDiagnostics(*mesonDir, peakFit, efficiency, mcMassFile,
                                      dataDirs, mcDirs, meson, annotation)) return false;
  }
  return true;
}

void ConfigureTTCAProduction(bool withoutMFT, bool useRapidity = true, double pol2PtMax = 0.5)
{
  gUseWithoutMFT = withoutMFT;
  gUseRapidity = useRapidity;
  SetMaking1DRapidityProjectionsEnabled(useRapidity);
  TH1::SetDefaultSumw2();
  SetMaking1DAllPtRange(0.3, 10.0);
  SetMaking1DPtEdges({0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5,
                       4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0,
                       8.5, 9.0, 9.5, 10.0});
  SetMaking1DDoubleDifferentialPtEdges({0.5, 1.0, 2.0, 3.0, 5.0, 10.0});
  SetMaking1DRapidityRange(-4.0, -2.5);
  const std::vector<double> rapidityEdges = {
    -4.00, -3.90, -3.80, -3.70, -3.60, -3.50,
    -3.40, -3.30, -3.20, -3.10, -3.00, -2.90,
    -2.80, -2.70, -2.60, -2.50};
  if (useRapidity) SetMaking1DRapidityEdges(rapidityEdges);
  SetAcceptanceEfficiencyRapidityEdges(useRapidity ? rapidityEdges : std::vector<double>{});
  SetMaking1DMassRebinFactor(kTTCAProductionMassRebinFactor);
  SetLikeSignImageOutputEnabled(false);
  SetPeakFitCrystalBallImageOutputEnabled(false);
  SetPeakFitCrystalBallPol2PtMax(pol2PtMax);
  const double sigmaSeed = gUseWithoutMFT ? 0.030 : 0.020;
  SetPeakFitCrystalBallSigmaSeeds(sigmaSeed, sigmaSeed);
}

bool RunWeightedYieldExtractions(char* executablePath,
                                 const SampleDefinition& data,
                                 const SampleDefinition& mc,
                                 const TString& dataBaseline,
                                 const TString& mcBaseline,
                                 const std::vector<double>* mcPtEdges)
{
  // The analysis stages change cwd and use ROOT global state. Run Data in a
  // fresh process while this process runs MC in its own output directory.
  pid_t dataProcess = 0;
  const int spawnStatus = SpawnWeightedWorker(executablePath, kWeightedDataWorkerArgument, dataProcess);
  if (spawnStatus != 0) {
    std::cerr << "Warning: could not start the Data worker ("
              << std::strerror(spawnStatus) << "); running Data and MC sequentially"
              << std::endl;
    return RunYieldExtraction(data, dataBaseline, nullptr, true) &&
           RunYieldExtraction(mc, mcBaseline, nullptr, true, mcPtEdges);
  }

  std::cout << "Running Data and MC yield extraction in parallel" << std::endl;
  const bool mcSuccess = RunYieldExtraction(mc, mcBaseline, nullptr, true, mcPtEdges);

  // Reap the Data worker even if MC extraction failed.
  return WaitForWeightedWorker(dataProcess, "Data worker") && mcSuccess;
}

int RunWeightedTTCAProduction(char* executablePath, bool dataWorker,
                             const DataProjectionJob* projectionJob, bool useLoosePtBinning,
                             bool fitPilot = false)
{
  const TString executableName = gSystem->BaseName(executablePath);
  const bool use2023Inputs = executableName == "run_ttca_yield_production_weighted_2023";
  const TString dataInput = "AnalysisResults_real.root";
  const TString mcInput = "AnalysisResults_mc.root";
  const TString outputDirectory = use2023Inputs
    ? "ttca_production_weighted_2023_rebinned" : "ttca_production_weighted";
  constexpr double pol2PtMax = 0.75;
  const std::vector<double> loosePtEdges = {0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0};
  const std::vector<double> ptEdges2023 = {0.3, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0};
  const TString outputFileName = "TTCA_YieldDoubleRatio.root";
  const TString baselineSuffix = use2023Inputs ? "_Norm_N_TTCA" : "_TTCAtrue_weight";
  const char* baselineLabel = "true_weight";
  const char* collisionLabel = "pp, #sqrt{#it{s}} = 13.6 TeV";
  const char* trackTypeLabel = "TrackType: MFT-MCH-MID";

  const SampleDefinition data = {
    "Data", dataInput, "dimuon",
    use2023Inputs ? "dimuon_falseTTCA" : "dimuon_TTCAfalse",
    outputDirectory + "/data", YieldExtractionMode::DataLikeSign};
  const SampleDefinition mc = {
    "MC", mcInput, "dimuon-mc",
    use2023Inputs ? "dimuon-mc_falseTTCA" : "dimuon-mc_TTCAfalse",
    outputDirectory + "/mc", YieldExtractionMode::McTruthMatched};
  const TString dataBaseline = data.ttcaOnDirectory + baselineSuffix;
  const TString mcBaseline = mc.ttcaOnDirectory + baselineSuffix;

  gROOT->SetBatch(true);
  SetFixedWindowBackgroundError(use2023Inputs);
  ConfigureTTCAProduction(false, false, pol2PtMax);
  if (use2023Inputs) SetMaking1DPtEdges(ptEdges2023);
  else if (useLoosePtBinning) SetMaking1DPtEdges(loosePtEdges);
  SetLikeSignCollisionLabel(collisionLabel);
  SetLikeSignKinematicLabel(trackTypeLabel);
  SetLikeSignRapidityLabel("");
  if (fitPilot) {
    const TString pilotDirectory = "ttca_weighted_centered_pilot";
    TFile likeSign(data.outputDirectory + "/LikeSignMethod.root", "READ");
    if (likeSign.IsZombie() || gSystem->mkdir(pilotDirectory, false) != 0) {
      std::cerr << "Error: pilot needs the saved weighted Data LikeSignMethod.root and a new "
                << pilotDirectory << " directory" << std::endl;
      return 1;
    }
    WorkingDirectoryGuard workingDirectory;
    if (!gSystem->ChangeDirectory(pilotDirectory)) return 1;
    PeakFit_CrystalBallWeightedPilot(&likeSign);
    TFile fits("PeakFit_CrystalBall_Results.root", "READ");
    if (fits.IsZombie() ||
        std::any_of(kWeightedFitPilotPtBins.begin(), kWeightedFitPilotPtBins.end(), [&](const char* bin) {
          return !fits.Get(Form("%s/%s/totalfit", dataBaseline.Data(), bin));
        })) {
      std::cerr << "Error: pilot could not fit all requested weighted baseline bins" << std::endl;
      return 1;
    }
    const bool success = YieldCalcuration_CrystalBall(&fits, true);
    std::cout << "Fit and toy diagnostics saved in " << pilotDirectory << std::endl;
    return success ? 0 : 1;
  }
  if (projectionJob) {
    const auto& job = *projectionJob;
    const int nRapidityBins = static_cast<int>(GetMaking1DRapidityEdges().size()) - 1;
    if ((job.directory != data.ttcaOnDirectory && job.directory != data.ttcaOffDirectory &&
         job.directory != dataBaseline) ||
        (gUseRapidity && (job.firstRapidityBin < 0 || job.firstRapidityBin >= job.endRapidityBin ||
                         job.endRapidityBin > nRapidityBins)) ||
        (!gUseRapidity && (job.firstRapidityBin != 0 || job.endRapidityBin != 0))) {
      std::cerr << "Error: invalid Data projection range or directory " << job.directory << std::endl;
      return 1;
    }
    return RunDataProjectionWorker(data, job) ? 0 : 1;
  }
  if (dataWorker) {
    return RunYieldExtraction(data, dataBaseline, executablePath, true) ? 0 : 1;
  }

  for (const auto& input : {dataInput, mcInput}) {
    if (gSystem->AccessPathName(input)) {
      std::cerr << "Error: input does not exist: " << input << std::endl;
      return 1;
    }
  }
  if (gSystem->mkdir(outputDirectory, false) != 0) {
    std::cerr << "Error: could not create a new output directory: "
              << outputDirectory << std::endl;
    return 1;
  }

  const auto* mcPtEdges = use2023Inputs ? &ptEdges2023 : (useLoosePtBinning ? &loosePtEdges : nullptr);
  if (!RunWeightedYieldExtractions(executablePath, data, mc, dataBaseline, mcBaseline, mcPtEdges)) {
    std::cerr << "Error: yield extraction failed. See " << outputDirectory << std::endl;
    return 1;
  }

  const TString outputPath = outputDirectory + "/" + outputFileName;
  TFile outputFile(outputPath, "CREATE");
  if (outputFile.IsZombie()) {
    std::cerr << "Error: could not create " << outputPath << std::endl;
    return 1;
  }
  outputFile.cd();
  TNamed("ttcaBaseline", baselineLabel).Write();
  TParameter<int>("massRebinFactor", kTTCAProductionMassRebinFactor).Write();
  TParameter<double>("dataPol2PtMax", pol2PtMax).Write();
  TNamed("dataBackgroundModel",
         Form("pol2 for pT bins ending at or below %.2f GeV/c; exponential for higher bins.",
              pol2PtMax)).Write();
  TNamed("weightTreatment", "Use the stored histogram contents and errors. No extra TTCA weight is applied.").Write();
  TNamed("weightedEfficiencyUncertainty",
         "The existing A*epsilon error calculation is used for all TTCA states. Its binomial branch is a count-based approximation for weighted inputs.").Write();

  TNamed("ratioDefinition", "Ratios use TTCA=true_weight. Double ratios divide the Data ratio by the matched MC ratio.").Write();
  TNamed("correctedYieldDefinition", "Nraw / (Nevent * Aepsilon); densities also divide by the pT bin width.").Write();
  TNamed("peakWindowDefinition",
         "Use the same nominal fits for all windows. For each n, Data and reconstructed MC count inclusive FindBin(mean +/- n*sigma) mass bins from their own fits. The MC generated denominator is shared.").Write();
  TNamed("dataRawYieldUncertainty", use2023Inputs
         ? "Fixed nominal mass window; LikeSignSig bin errors and residual-background fit covariance propagated independently. Signal-background and mass-bin covariance omitted."
         : "Gaussian LikeSignSig bin toys refit the peaks and continuum and repeat inclusive FindBin counting. See data/Yield_Results_CrystalBall.root for toy counts and seed. Mass-bin covariance is not included.").Write();
  TNamed("uncertaintyCaveat", "Statistical covariance between TTCA states is not included.").Write();
  const TTCAComparison annotation = {"true", baselineLabel, collisionLabel, trackTypeLabel};
  const bool success = WriteWeightedPtResults(outputFile, data, mc, dataBaseline, mcBaseline,
                                              annotation);
  if (!success) {
    std::cerr << "Error: incomplete combined TTCA comparison in " << outputPath << std::endl;
  }

  outputFile.Close();
  if (success) std::cout << "Wrote " << outputPath << std::endl;
  return success ? 0 : 1;
}
} // namespace

int main(int argc, char** argv)
{
  const TString executableName = argc > 0 && argv && argv[0] ? gSystem->BaseName(argv[0]) : "";
  const bool useLoosePtBinning = executableName == "run_ttca_yield_production_weighted_loosept";
  if (executableName == "run_ttca_yield_production_weighted" ||
      executableName == "run_ttca_yield_production_weighted_error" || useLoosePtBinning) {
    if (argc == 2 && std::strcmp(argv[1], "--weighted-fit-pilot") == 0) {
      return RunWeightedTTCAProduction(argv[0], false, nullptr, useLoosePtBinning, true);
    }
    const bool dataWorker = argc == 2 && std::strcmp(argv[1], kWeightedDataWorkerArgument) == 0;
    if (argc == 5 && std::strcmp(argv[1], kWeightedProjectionWorkerArgument) == 0) {
      const DataProjectionJob job = {argv[2], TString(argv[3]).Atoi(), TString(argv[4]).Atoi()};
      return RunWeightedTTCAProduction(argv[0], false, &job, useLoosePtBinning);
    }
    return RunWeightedTTCAProduction(argv[0], dataWorker, nullptr, useLoosePtBinning);
  }
  if (executableName == "run_ttca_yield_production_weighted_2023") {
    const bool dataWorker = argc == 2 && std::strcmp(argv[1], kWeightedDataWorkerArgument) == 0;
    if (argc == 5 && std::strcmp(argv[1], kWeightedProjectionWorkerArgument) == 0) {
      const DataProjectionJob job = {argv[2], TString(argv[3]).Atoi(), TString(argv[4]).Atoi()};
      return RunWeightedTTCAProduction(argv[0], false, &job, false);
    }
    return RunWeightedTTCAProduction(argv[0], dataWorker, nullptr, false);
  }
  ConfigureTTCAProduction(executableName.Contains("withoutMFT"));

  const TString dataInput = "AnalysisResults_real.root";
  const TString mcInput = "AnalysisResults_mc.root";
  const TString outputBaseDirectory = gSystem->WorkingDirectory();

  if (gSystem->AccessPathName(dataInput.Data())) {
    std::cerr << "Error: data input does not exist: " << dataInput << std::endl;
    return 1;
  }
  if (gSystem->AccessPathName(mcInput.Data())) {
    std::cerr << "Error: MC input does not exist: " << mcInput << std::endl;
    return 1;
  }

  for (const char* outputName : {"data", "mc", "TTCA_YieldDoubleRatio.root"}) {
    const TString outputPath = Form("%s/%s", outputBaseDirectory.Data(), outputName);
    if (!gSystem->AccessPathName(outputPath.Data())) {
      std::cerr << "Error: output already exists: " << outputPath << std::endl;
      return 1;
    }
  }

  const SampleDefinition data = {
    "Data",
    dataInput,
    "dimuon",
    "dimuon_falseTTCA",
    Form("%s/data", outputBaseDirectory.Data()),
    YieldExtractionMode::DataLikeSign};
  const SampleDefinition mc = {
    "MC",
    mcInput,
    "dimuon-mc",
    "dimuon-mc_falseTTCA",
    Form("%s/mc", outputBaseDirectory.Data()),
    YieldExtractionMode::McTruthMatched};

  std::cout << "TTCA mapping" << std::endl
            << "  Data default     : " << data.ttcaOnDirectory << std::endl
            << "  Data without TTCA: " << data.ttcaOffDirectory << std::endl
            << "  MC default       : " << mc.ttcaOnDirectory << std::endl
            << "  MC without TTCA  : " << mc.ttcaOffDirectory << std::endl;

  if (!RunYieldExtraction(data) || !RunYieldExtraction(mc)) {
    std::cerr << "Error: yield extraction failed. Inspect the intermediate files in "
              << outputBaseDirectory << std::endl;
    return 1;
  }
  TFile outputFile(Form("%s/TTCA_YieldDoubleRatio.root", outputBaseDirectory.Data()), "CREATE");
  const TTCAComparison comparison;
  if (outputFile.IsZombie() || !MakeDoubleRatios(outputFile, data, mc, comparison)) {
    std::cerr << "Error: double-ratio calculation failed" << std::endl;
    return 1;
  }
  if (!MakeAnalysisStepChecks(outputFile, data, mc, comparison)) {
    std::cerr << "Error: TTCA analysis-step checks failed" << std::endl;
    return 1;
  }

  std::cout << "Finished TTCA yield analysis and step-by-step checks." << std::endl
            << "Outputs:" << std::endl
            << "  " << outputBaseDirectory << "/TTCA_YieldDoubleRatio.root" << std::endl;
  return 0;
}
