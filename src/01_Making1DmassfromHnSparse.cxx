#include <TFile.h>
#include <TList.h>
#include <TKey.h>
#include <TCanvas.h>
#include <TTree.h>
#include <TH1.h>
#include <TH2.h>
#include <TObject.h>
#include <TStyle.h>
#include <TLegend.h>
#include <cmath>
#include "TMath.h"
#include <iostream>
#include <TStopwatch.h>
#include <sstream>
#include "myAnalysis.h"
#include <THashList.h>
#include <TParameter.h>
#include <THnSparse.h>
#include <TObjString.h>
#include <TNamed.h>
#include <algorithm>
#include <vector>

std::vector<double> gMaking1DPtEdges = {0, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5,
                                        4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5,
                                        8.0, 8.5, 9.0, 9.5, 10.0};
std::vector<double> gMaking1DDoubleDifferentialPtEdges = {0.5, 1.0, 2.0, 3.0, 5.0, 10.0};
bool gUseMaking1DAllPtRange = false;
double gMaking1DAllPtMin = 0.0;
double gMaking1DAllPtMax = 0.0;
bool gUseMaking1DRapidityRange = false;
double gMaking1DRapidityMin = 0.0;
double gMaking1DRapidityMax = 0.0;
std::vector<double> gMaking1DRapidityEdges;
bool gMaking1DEnableRapidityProjections = true;
int gMaking1DMassRebinFactor = 1;
TString gMaking1DOutput2DFileName = "Made2Dhist.root";
TString gMaking1DOutput1DFileName = "Made1Dhist.root";

void SetMaking1DPtEdges(const std::vector<double> &ptEdges)
{
    if (ptEdges.size() >= 2) gMaking1DPtEdges = ptEdges;
}

void SetMaking1DDoubleDifferentialPtEdges(const std::vector<double> &ptEdges)
{
    if (ptEdges.size() >= 2 && std::is_sorted(ptEdges.begin(), ptEdges.end())) {
        gMaking1DDoubleDifferentialPtEdges = ptEdges;
    }
}

const std::vector<double> &GetMaking1DPtEdges()
{
    return gMaking1DPtEdges;
}

const std::vector<double> &GetMaking1DDoubleDifferentialPtEdges()
{
    return gMaking1DDoubleDifferentialPtEdges;
}

const std::vector<double> &GetMaking1DRapidityEdges()
{
    return gMaking1DRapidityEdges;
}

void SetMaking1DRapidityProjectionsEnabled(bool enabled)
{
    gMaking1DEnableRapidityProjections = enabled;
}

void SetMaking1DAllPtRange(double ptMin, double ptMax)
{
    if (ptMin < ptMax) {
        gMaking1DAllPtMin = ptMin;
        gMaking1DAllPtMax = ptMax;
        gUseMaking1DAllPtRange = true;
    }
}

void SetMaking1DRapidityRange(double rapidityMin, double rapidityMax)
{
    if (rapidityMin < rapidityMax) {
        gMaking1DRapidityMin = rapidityMin;
        gMaking1DRapidityMax = rapidityMax;
        gUseMaking1DRapidityRange = true;
    }
}

void SetMaking1DRapidityEdges(const std::vector<double> &rapidityEdges)
{
    if (rapidityEdges.size() >= 2 &&
        std::is_sorted(rapidityEdges.begin(), rapidityEdges.end())) {
        gMaking1DRapidityEdges = rapidityEdges;
    }
}

void SetMaking1DMassRebinFactor(int factor)
{
    if (factor > 0) gMaking1DMassRebinFactor = factor;
}

void SetMaking1DOutputFileNames(const char *output2D, const char *output1D)
{
    if (output2D && output2D[0] != '\0') gMaking1DOutput2DFileName = output2D;
    if (output1D && output1D[0] != '\0') gMaking1DOutput1DFileName = output1D;
}

void Making2DmassfromHnSparse(TFile *inputROOT, TDirectory *outfileDir, TString dirName) {
    outfileDir->cd();
    std::vector<TString> signs = {"uls", "lspp", "lsmm"};

    for (int i = 0; i < signs.size(); ++i) {
        TString sign = signs[i];
        
        TString path_same = Form("%s/Pair/same/%s/hs", dirName.Data(), sign.Data());
        TString path_mix = Form("%s/Pair/mix/%s/hs", dirName.Data(), sign.Data());
        
        THnSparse* hn_same = (THnSparse*)inputROOT->Get(path_same);
        THnSparse* hn_mix = (THnSparse*)inputROOT->Get(path_mix);

        if (!hn_same || !hn_mix) {
            std::cout << "Warning: Could find HnSparse at " << dirName << " for sign " << sign << std::endl;
            continue;
        }
        
        // 誤差計算を明示的に有効化
        hn_same->CalculateErrors();
        hn_mix->CalculateErrors();

        int xAxisDim = 0; // mass
        int yAxisDim = 1; // pT
        
        TH2D* Mass_pt_same = (TH2D*)hn_same->Projection(yAxisDim, xAxisDim);
        TH2D* Mass_pt_mix = (TH2D*)hn_mix->Projection(yAxisDim, xAxisDim);
        
        Mass_pt_same->Sumw2();
        Mass_pt_mix->Sumw2();
        
        Mass_pt_same->SetName(Form("Mass_pt_same_%s", sign.Data()));
        Mass_pt_same->Write(Form("Mass_pt_same_%s",sign.Data()));
        Mass_pt_mix->SetName(Form("Mass_pt_mix_%s", sign.Data()));
        Mass_pt_mix->Write(Form("Mass_pt_mix_%s",sign.Data()));
        delete Mass_pt_same;
        delete Mass_pt_mix;
    }
}

void Projection(double Downpt, double Uppt, TH2 *SEPM2D, TH2 *SEPP2D, TH2 *SEMM2D, TH2 *MEPM2D, TH2 *MEPP2D, TH2 *MEMM2D)
{
    TAxis *yAxis = SEPM2D->GetYaxis();
    int Downbin = yAxis->FindBin(Downpt + 0.0001);
    int Upbin = yAxis->FindBin(Uppt - 0.0001);

    auto manualProjection = [&](TH2* h2, const char* name) -> TH1D* {
        if (!h2) return nullptr;
        // 構造をコピーするために一度ProjectionXを呼ぶが、中身は手動で詰め直す
        TH1D* h1 = h2->ProjectionX(Form("%s_temp", name), Downbin, Upbin);
        h1->SetName(name);
        h1->SetTitle(name);
        h1->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
        h1->Reset(); // 内容と誤差をリセット
        h1->Sumw2();

        for (int ix = 0; ix <= h2->GetNbinsX() + 1; ++ix) {
            double sumContent = 0;
            double sumError2 = 0;
            for (int iy = Downbin; iy <= Upbin; ++iy) {
                sumContent += h2->GetBinContent(ix, iy);
                double err = h2->GetBinError(ix, iy);
                sumError2 += err * err;
            }
            h1->SetBinContent(ix, sumContent);
            h1->SetBinError(ix, TMath::Sqrt(sumError2));
        }
        return h1;
    };

    TH1D *SEPM = manualProjection(SEPM2D, "SEPM");
    TH1D *SEPP = manualProjection(SEPP2D, "SEPP");
    TH1D *SEMM = manualProjection(SEMM2D, "SEMM");

    // Keep all same-event inputs on identical mass bins for the Like-Sign subtraction.
    if (gMaking1DMassRebinFactor > 1) {
        if (SEPM) SEPM->Rebin(gMaking1DMassRebinFactor);
        if (SEPP) SEPP->Rebin(gMaking1DMassRebinFactor);
        if (SEMM) SEMM->Rebin(gMaking1DMassRebinFactor);
    }
    (new TParameter<int>("massRebinFactor", gMaking1DMassRebinFactor))->Write();

    if (SEPM) SEPM->Write();
    if (SEPP) SEPP->Write();
    if (SEMM) SEMM->Write();

    if (MEPM2D != nullptr)
    {
        TH1D *MEPM = manualProjection(MEPM2D, "MEPM");
        TH1D *MEPP = manualProjection(MEPP2D, "MEPP");
        TH1D *MEMM = manualProjection(MEMM2D, "MEMM");
        if (gMaking1DMassRebinFactor > 1) {
            if (MEPM) MEPM->Rebin(gMaking1DMassRebinFactor);
            if (MEPP) MEPP->Rebin(gMaking1DMassRebinFactor);
            if (MEMM) MEMM->Rebin(gMaking1DMassRebinFactor);
        }
        if (MEPM) MEPM->Write();
        if (MEPP) MEPP->Write();
        if (MEMM) MEMM->Write();
        delete MEPM;
        delete MEPP;
        delete MEMM;
    }
    delete SEPM;
    delete SEPP;
    delete SEMM;
}

void make1Dfrom2Dhist(TDirectory *inputDir, TDirectory *outfile_projection, double nEvents = -1){
    TH2D* SEPM2D = (TH2D*)inputDir->Get("Mass_pt_same_uls");
    TH2D* SEPP2D = (TH2D*)inputDir->Get("Mass_pt_same_lspp");
    TH2D* SEMM2D = (TH2D*)inputDir->Get("Mass_pt_same_lsmm");
    TH2D* MEPM2D = (TH2D*)inputDir->Get("Mass_pt_mix_uls");
    TH2D* MEPP2D = (TH2D*)inputDir->Get("Mass_pt_mix_lspp");
    TH2D* MEMM2D = (TH2D*)inputDir->Get("Mass_pt_mix_lsmm");

    if (!SEPM2D) {
        std::cout << "Warning: SEPM2D (Mass_pt_same_uls) not found in directory " << inputDir->GetName() << std::endl;
        return;
    }

    TAxis *ptAxis = SEPM2D->GetYaxis();
    double ptMin_all = ptAxis->GetXmin();
    double ptMax_all = ptAxis->GetXmax();
    if (gUseMaking1DAllPtRange) {
        ptMin_all = gMaking1DAllPtMin;
        ptMax_all = gMaking1DAllPtMax;
    }

    // All pt
    TString allPtDirName = Form("Pt_%.1fto%.1f", ptMin_all, ptMax_all);
    TDirectory *allpt_Dir = outfile_projection->mkdir(allPtDirName);
    allpt_Dir->cd();
    (new TParameter<double>("ptrange", ptMax_all - ptMin_all))->Write();
    (new TParameter<double>("ptmin", ptMin_all))->Write();
    (new TParameter<double>("ptmax", ptMax_all))->Write();
    if (nEvents > 0) (new TParameter<double>("nEvents", nEvents))->Write();
    Projection(ptMin_all, ptMax_all, SEPM2D, SEPP2D, SEMM2D, MEPM2D, MEPP2D, MEMM2D);    

    for (size_t i = 0; i < gMaking1DPtEdges.size() - 1; ++i)
    {
        double pt_min = gMaking1DPtEdges[i];
        double pt_max = gMaking1DPtEdges[i+1];
        double ptrange = pt_max - pt_min;
        TString dirName = Form("Pt_%.2fto%.2f", pt_min, pt_max);
        TDirectory *newDir = outfile_projection->mkdir(dirName);
        newDir->cd();
        Projection(pt_min, pt_max, SEPM2D, SEPP2D, SEMM2D, MEPM2D, MEPP2D, MEMM2D);
        (new TParameter<double>("ptrange", ptrange))->Write();
        (new TParameter<double>("ptmin", pt_min))->Write();
        (new TParameter<double>("ptmax", pt_max))->Write();
        if (nEvents > 0) (new TParameter<double>("nEvents", nEvents))->Write();
    }

    delete SEPM2D;
    delete SEPP2D;
    delete SEMM2D;
    delete MEPM2D;
    delete MEPP2D;
    delete MEMM2D;
}

void makeRapiditySlicesFromHnSparse(TFile *inputROOT, TDirectory *outfile_projection,
                                    const TString &dirName, double nEvents, int firstRapidityBin, int endRapidityBin)
{
    const std::vector<TString> signs = {"uls", "lspp", "lsmm"};
    const std::vector<TString> sameNames = {"SEPM", "SEPP", "SEMM"};
    const std::vector<TString> mixedNames = {"MEPM", "MEPP", "MEMM"};
    const int massDim = 0;
    const int ptDim = 1;
    const int yDim = 3;

    std::vector<THnSparse *> sameHists;
    std::vector<THnSparse *> mixedHists;
    for (const auto &sign : signs) {
        auto *same = dynamic_cast<THnSparse *>(inputROOT->Get(Form("%s/Pair/same/%s/hs", dirName.Data(), sign.Data())));
        auto *mixed = dynamic_cast<THnSparse *>(inputROOT->Get(Form("%s/Pair/mix/%s/hs", dirName.Data(), sign.Data())));
        if (firstRapidityBin > 0 && same && mixed) {
            // The primary slice enables the same stored errors in Making2DmassfromHnSparse.
            same->CalculateErrors();
            mixed->CalculateErrors();
        }
        sameHists.push_back(same);
        mixedHists.push_back(mixed);
    }
    if (!sameHists[0] || !mixedHists[0] || sameHists[0]->GetNdimensions() <= yDim || mixedHists[0]->GetNdimensions() <= yDim) {
        return;
    }

    auto *rapiditySlicesDir = outfile_projection->mkdir("rapiditySlices");
    if (!rapiditySlicesDir) {
        std::cerr << "Failed to create rapiditySlices directory for " << dirName << std::endl;
        return;
    }
    auto *rapidityAxis = sameHists[0]->GetAxis(yDim);
    rapiditySlicesDir->cd();
    if (gUseMaking1DRapidityRange && firstRapidityBin == 0) {
        (new TParameter<double>("rapidityRangeMin", gMaking1DRapidityMin))->Write();
        (new TParameter<double>("rapidityRangeMax", gMaking1DRapidityMax))->Write();
    }
    std::vector<double> rapidityEdges = gMaking1DRapidityEdges;
    if (rapidityEdges.empty()) {
        rapidityEdges.reserve(rapidityAxis->GetNbins() + 1);
        for (int iY = 1; iY <= rapidityAxis->GetNbins(); ++iY) {
            rapidityEdges.push_back(rapidityAxis->GetBinLowEdge(iY));
        }
        rapidityEdges.push_back(rapidityAxis->GetBinUpEdge(rapidityAxis->GetNbins()));
    }
    const int nRapidityBins = static_cast<int>(rapidityEdges.size()) - 1;
    const int endBin = endRapidityBin < 0 ? nRapidityBins : std::min(endRapidityBin, nRapidityBins);
    for (int iY = firstRapidityBin; iY < endBin; ++iY) {
        const double yMin = rapidityEdges[iY];
        const double yMax = rapidityEdges[iY + 1];
        if (gUseMaking1DRapidityRange &&
            (yMax <= gMaking1DRapidityMin || yMin >= gMaking1DRapidityMax)) {
            continue;
        }
        auto *yDir = rapiditySlicesDir->mkdir(Form("Y_%.4fto%.4f", yMin, yMax));
        if (!yDir) {
            std::cerr << "Failed to create rapidity directory for " << dirName << std::endl;
            continue;
        }
        yDir->cd();
        (new TParameter<double>("ymin", yMin))->Write();
        (new TParameter<double>("ymax", yMax))->Write();
        (new TNamed("sourceDirectory", dirName.Data()))->Write();
        if (nEvents > 0) (new TParameter<double>("nEvents", nEvents))->Write();

        const double inclusivePtMin = gUseMaking1DAllPtRange ? gMaking1DAllPtMin : 0.0;
        const double inclusivePtMax = gUseMaking1DAllPtRange ? gMaking1DAllPtMax : 10.0;
        std::vector<std::pair<double, double>> ptIntervals = {
            {inclusivePtMin, inclusivePtMax}};
        const auto appendPtIntervals = [&](const std::vector<double> &edges) {
            for (size_t iPt = 0; iPt + 1 < edges.size(); ++iPt) {
                const std::pair<double, double> interval = {edges[iPt], edges[iPt + 1]};
                const bool alreadyPresent = std::any_of(
                    ptIntervals.begin(), ptIntervals.end(), [&](const auto &existing) {
                        return std::abs(existing.first - interval.first) < 1.e-9 &&
                               std::abs(existing.second - interval.second) < 1.e-9;
                    });
                if (!alreadyPresent) ptIntervals.push_back(interval);
            }
        };
        appendPtIntervals(gMaking1DPtEdges);
        appendPtIntervals(gMaking1DDoubleDifferentialPtEdges);

        for (const auto &ptInterval : ptIntervals) {
            const double ptMin = ptInterval.first;
            const double ptMax = ptInterval.second;
            auto *ptDir = yDir->mkdir(Form("Pt_%.2fto%.2f", ptMin, ptMax));
            ptDir->cd();
            (new TParameter<double>("ptrange", ptMax - ptMin))->Write();
            (new TParameter<double>("ptmin", ptMin))->Write();
            (new TParameter<double>("ptmax", ptMax))->Write();

            for (size_t iSign = 0; iSign < signs.size(); ++iSign) {
                if (!sameHists[iSign] || !mixedHists[iSign]) continue;
                auto *same = sameHists[iSign];
                auto *mixed = mixedHists[iSign];
                const int yFirst = same->GetAxis(yDim)->FindBin(yMin + 1.e-6);
                const int yLast = same->GetAxis(yDim)->FindBin(yMax - 1.e-6);
                const int ptFirst = same->GetAxis(ptDim)->FindBin(ptMin + 1.e-6);
                const int ptLast = same->GetAxis(ptDim)->FindBin(ptMax - 1.e-6);
                const int mixedYFirst = mixed->GetAxis(yDim)->FindBin(yMin + 1.e-6);
                const int mixedYLast = mixed->GetAxis(yDim)->FindBin(yMax - 1.e-6);
                const int mixedPtFirst = mixed->GetAxis(ptDim)->FindBin(ptMin + 1.e-6);
                const int mixedPtLast = mixed->GetAxis(ptDim)->FindBin(ptMax - 1.e-6);
                same->GetAxis(yDim)->SetRange(yFirst, yLast);
                same->GetAxis(ptDim)->SetRange(ptFirst, ptLast);
                mixed->GetAxis(yDim)->SetRange(mixedYFirst, mixedYLast);
                mixed->GetAxis(ptDim)->SetRange(mixedPtFirst, mixedPtLast);
                auto *sameMass = dynamic_cast<TH1D *>(same->Projection(massDim));
                auto *mixedMass = dynamic_cast<TH1D *>(mixed->Projection(massDim));
                if (sameMass) { sameMass->SetName(sameNames[iSign]); sameMass->Write(); delete sameMass; }
                if (mixedMass) { mixedMass->SetName(mixedNames[iSign]); mixedMass->Write(); delete mixedMass; }
                same->GetAxis(yDim)->SetRange(0, 0);
                same->GetAxis(ptDim)->SetRange(0, 0);
                mixed->GetAxis(yDim)->SetRange(0, 0);
                mixed->GetAxis(ptDim)->SetRange(0, 0);
            }
        }
    }
}

void Making1DfromHnSparse(TFile *inputAnalysisResult_EM, const char *directoryFilter,
                          int firstRapidityBin, int endRapidityBin) {
    TFile *outfile_2D = nullptr;
    if (firstRapidityBin == 0) {
        outfile_2D = new TFile(gMaking1DOutput2DFileName, "RECREATE");
    }
    TFile *outfile_1D = new TFile(gMaking1DOutput1DFileName, "RECREATE");
    
    // Extract event count (from dimuon/Event/after/hZVtx entries as requested)
    double nEvents = -1;
    TH1D *hZVtx = (TH1D *)inputAnalysisResult_EM->Get("dimuon/Event/after/hZvtx");
    if (hZVtx) {
        nEvents = hZVtx->GetEntries();
        std::cout << "Extracted nEvents (from hZVtx): " << nEvents << std::endl;
    } else {
        TH1D *hTVX = (TH1D *)inputAnalysisResult_EM->Get("dimuon/BC/hTVXCounter");
        if (hTVX) {
            nEvents = hTVX->GetBinContent(6);
            std::cout << "Extracted nEvents (from hTVX bin 6): " << nEvents << std::endl;
        } else {
            std::cerr << "Warning: Neither hZVtx nor hTVXCounter found. nEvents will not be saved." << std::endl;
        }
    }

    TIter next(inputAnalysisResult_EM->GetListOfKeys());
    TKey *key;
    while ((key = (TKey *)next())) {
        if (TString(key->GetClassName()) == "TDirectoryFile") {
            TString dirName = key->GetName();
            if (directoryFilter && dirName != directoryFilter) continue;
            TDirectory *dir = (TDirectory*)inputAnalysisResult_EM->Get(dirName);
            if (dir->Get("Pair")) {
                std::cout << "Processing directory: " << dirName << std::endl;
                TDirectory *dir1D = outfile_1D->mkdir(dirName);
                if (outfile_2D) {
                    TDirectory *dir2D = outfile_2D->mkdir(dirName);
                    Making2DmassfromHnSparse(inputAnalysisResult_EM, dir2D, dirName);
                    make1Dfrom2Dhist(dir2D, dir1D, nEvents);
                }
                if (gMaking1DEnableRapidityProjections) {
                    makeRapiditySlicesFromHnSparse(inputAnalysisResult_EM, dir1D, dirName, nEvents,
                                                   firstRapidityBin, endRapidityBin);
                }
            }
        }
    }
    
    if (outfile_2D) outfile_2D->Close();
    outfile_1D->Close();
    delete outfile_2D;
    delete outfile_1D;
}

void Making1DfromHnSparse(TFile *inputAnalysisResult_EM) {
    Making1DfromHnSparse(inputAnalysisResult_EM, nullptr);
}

void Making2DmassfromHnSparse_mc(TDirectory *inputROOT, TDirectory *outfileDir, TString dirName, TDirectory *outfile1DDir = nullptr) {
    outfileDir->cd();
    
    bool isGenerated = dirName.Contains("Generated");
    std::vector<TString> signs;
    if (isGenerated) {
        signs = {"uls"}; // Generatedの場合は1回だけ実行（名前は互換性のためにulsとする）
    } else {
        signs = {"uls", "lspp", "lsmm"};
    }

    for (int i = 0; i < signs.size(); ++i) {
        TString sign = signs[i];
        TString path;
        if (isGenerated) {
            path = dirName; // Generatedの場合は直下のディレクトリを見る
        } else {
            path = Form("%s/%s", dirName.Data(), sign.Data());
        }
        
        TObject* obj = inputROOT->Get(path);

        if (!obj) {
            std::cout << "Warning: Could not find object at " << path << std::endl;
            continue;
        }

        THnSparse* hn = nullptr;
        if (obj->InheritsFrom(THnSparse::Class())) {
            hn = (THnSparse*)obj;
        } else if (obj->InheritsFrom(TDirectory::Class())) {
            TDirectory* subdir = (TDirectory*)obj;
            // "hs" という名前のオブジェクトを直接探す
            TObject* hsObj = subdir->Get("hs");
            if (hsObj && hsObj->InheritsFrom(THnSparse::Class())) {
                hn = (THnSparse*)hsObj;
            } else {
                // 見つからない場合はリストから探す
                TIter next(subdir->GetListOfKeys());
                TKey* key;
                while ((key = (TKey*)next())) {
                    TObject* subobj = subdir->Get(key->GetName());
                    if (subobj && subobj->InheritsFrom(THnSparse::Class())) {
                        hn = (THnSparse*)subobj;
                        break;
                    }
                }
            }
        }

        if (!hn) {
            std::cout << "Warning: No THnSparse found at " << path << std::endl;
            continue;
        }

        hn->CalculateErrors(); // 誤差計算を有効化

        int xAxisDim = 0; // mass
        int yAxisDim = 1; // pT
        
        // 軸の数を確認してクラッシュを防止
        if (hn->GetNdimensions() < 2) {
            std::cout << "Error: THnSparse at " << path << " has less than 2 dimensions!" << std::endl;
            continue;
        }

        outfileDir->cd();
        TH2D* Mass_pt = (TH2D*)hn->Projection(yAxisDim, xAxisDim);
        if (!Mass_pt) {
            std::cout << "Error: Projection failed for " << path << std::endl;
            continue;
        }
        Mass_pt->Sumw2();
        
        Mass_pt->SetName(Form("Mass_pt_same_%s", sign.Data()));
        Mass_pt->Write();

        // SEPM (uls) の Pt と Y を追加で出力
        if (sign == "uls" && outfile1DDir) {
            outfile1DDir->cd();
            TH1D* hPt = (TH1D*)hn->Projection(1);
            hPt->SetName("Pt_uls");
            hPt->SetTitle("p_{T} distribution (uls)");
            hPt->Write();
            delete hPt;

            if (gMaking1DEnableRapidityProjections && hn->GetNdimensions() > 2) {
                TH1D* hY = (TH1D*)hn->Projection(2);
                hY->SetName("Y_uls");
                hY->SetTitle("y distribution (uls)");
                hY->Write();
                delete hY;

                // 2D Pt-Y projection
                TH2D* hPtY = (TH2D*)hn->Projection(2, 1); // yDim=2 (Y), xDim=1 (Pt)
                hPtY->SetName("PtY_uls");
                hPtY->SetTitle("p_{T} vs y (uls)");
                hPtY->Write();
                delete hPtY;
            }
        }

        delete Mass_pt;
    }
}

void WriteMcDoubleDifferentialMassSlices(TDirectory *outfileProjection,
                                         THnSparse *hn,
                                         double nEvents)
{
    if (!outfileProjection || !hn || hn->GetNdimensions() <= 2) return;

    const int massDim = 0;
    const int ptDim = 1;
    const int yDim = 2;
    auto *rapiditySlices = outfileProjection->mkdir("rapiditySlices");
    if (!rapiditySlices) return;

    std::vector<std::pair<double, double>> ptIntervals;
    const auto appendPtIntervals = [&](const std::vector<double> &edges) {
        for (size_t iPt = 0; iPt + 1 < edges.size(); ++iPt) {
            const std::pair<double, double> interval = {edges[iPt], edges[iPt + 1]};
            const bool alreadyPresent = std::any_of(
                ptIntervals.begin(), ptIntervals.end(), [&](const auto &existing) {
                    return std::abs(existing.first - interval.first) < 1.e-9 &&
                           std::abs(existing.second - interval.second) < 1.e-9;
                });
            if (!alreadyPresent) ptIntervals.push_back(interval);
        }
    };
    appendPtIntervals(gMaking1DPtEdges);
    appendPtIntervals(gMaking1DDoubleDifferentialPtEdges);

    TAxis *ptAxis = hn->GetAxis(ptDim);
    TAxis *yAxis = hn->GetAxis(yDim);
    for (size_t iY = 0; iY + 1 < gMaking1DRapidityEdges.size(); ++iY) {
        const double yMin = gMaking1DRapidityEdges[iY];
        const double yMax = gMaking1DRapidityEdges[iY + 1];
        auto *yDirectory = rapiditySlices->mkdir(Form("Y_%.4fto%.4f", yMin, yMax));
        if (!yDirectory) continue;
        yDirectory->cd();
        (new TParameter<double>("ymin", yMin))->Write();
        (new TParameter<double>("ymax", yMax))->Write();

        for (const auto &ptInterval : ptIntervals) {
            const double ptMin = ptInterval.first;
            const double ptMax = ptInterval.second;
            auto *ptDirectory = yDirectory->mkdir(Form("Pt_%.2fto%.2f", ptMin, ptMax));
            if (!ptDirectory) continue;
            ptDirectory->cd();
            (new TParameter<double>("ptrange", ptMax - ptMin))->Write();
            (new TParameter<double>("ptmin", ptMin))->Write();
            (new TParameter<double>("ptmax", ptMax))->Write();
            if (nEvents > 0.0) (new TParameter<double>("nEvents", nEvents))->Write();

            ptAxis->SetRange(ptAxis->FindBin(ptMin + 1.e-6),
                             ptAxis->FindBin(ptMax - 1.e-6));
            yAxis->SetRange(yAxis->FindBin(yMin + 1.e-6),
                            yAxis->FindBin(yMax - 1.e-6));
            auto *mass = dynamic_cast<TH1D *>(hn->Projection(massDim));
            if (mass) {
                mass->SetName("SEPM");
                mass->SetTitle(Form("Mass distribution (%.2f < p_{T} < %.2f, %.2f < y < %.2f)",
                                    ptMin, ptMax, yMin, yMax));
                mass->Write();
                delete mass;
            }
            ptAxis->SetRange(0, 0);
            yAxis->SetRange(0, 0);
        }
    }
}

void make1Dfrom2Dhist_mc(TDirectory *inputDir, TDirectory *outfile_projection, THnSparse *hn,
                        double nEvents = -1, int massRebinFactor = 1) {
    if (!hn) return;

    int ptDim = 1;
    int massDim = 0;
    int yDim = 2;
    const auto projectPtMass = [&]() {
        TH1D *mass = hn->Projection(massDim, massRebinFactor > 1 ? "E" : "");
        if (massRebinFactor > 1) mass->Rebin(massRebinFactor);
        return mass;
    };

    // Y bins
    std::vector<std::pair<double, double>> y_bins;
    std::vector<double> y_edges;
    if (gMaking1DEnableRapidityProjections) {
        y_edges = gMaking1DRapidityEdges;
        if (y_edges.empty()) {
            y_edges = {-3.6, -3.35, -3.10, -2.85, -2.60, -2.50};
        }
    }
    for (size_t i = 0; i + 1 < y_edges.size(); ++i) {
        y_bins.push_back({y_edges[i], y_edges[i + 1]});
    }

    TAxis *ptAxis = hn->GetAxis(ptDim);

    // All pt (0-10 GeV)
    {
        double pt_min = 0.0;
        double pt_max = 10.0;
        TString dirName = Form("Pt_%.2fto%.2f", pt_min, pt_max);
        TDirectory *newDir = outfile_projection->mkdir(dirName);
        newDir->cd();

        int binMin = ptAxis->FindBin(pt_min + 1e-6);
        int binMax = ptAxis->FindBin(pt_max - 1e-6);
        ptAxis->SetRange(binMin, binMax);

        TH1D *hMass = projectPtMass();
        hMass->SetName("SEPM");
        hMass->SetTitle(Form("Mass distribution (%.2f < p_{T} < %.2f)", pt_min, pt_max));
        hMass->Write();
        delete hMass;

        TH1D *hPt = (TH1D*)hn->Projection(ptDim);
        hPt->SetName("Pt");
        hPt->Write();
        delete hPt;

        (new TParameter<double>("ptmin", pt_min))->Write();
        (new TParameter<double>("ptmax", pt_max))->Write();
        if (massRebinFactor > 1) TParameter<int>("massRebinFactor", massRebinFactor).Write();
        if (nEvents > 0) (new TParameter<double>("nEvents", nEvents))->Write();
        
        ptAxis->SetRange(0, 0);
    }

    // Process Pt bins
    for (size_t i = 0; i < gMaking1DPtEdges.size() - 1; ++i) {
        double pt_min = gMaking1DPtEdges[i];
        double pt_max = gMaking1DPtEdges[i+1];
        TString dirName = Form("Pt_%.2fto%.2f", pt_min, pt_max);
        TDirectory *newDir = outfile_projection->mkdir(dirName);
        newDir->cd();

        int binMin = ptAxis->FindBin(pt_min + 1e-6);
        int binMax = ptAxis->FindBin(pt_max - 1e-6);
        ptAxis->SetRange(binMin, binMax);

        TH1D *hMass = projectPtMass();
        hMass->SetName("SEPM");
        hMass->SetTitle(Form("Mass distribution (%.2f < p_{T} < %.2f)", pt_min, pt_max));
        hMass->Write();
        delete hMass;

        TH1D *hPt = (TH1D*)hn->Projection(ptDim);
        hPt->SetName("Pt");
        hPt->Write();
        delete hPt;

        (new TParameter<double>("ptmin", pt_min))->Write();
        (new TParameter<double>("ptmax", pt_max))->Write();
        if (massRebinFactor > 1) TParameter<int>("massRebinFactor", massRebinFactor).Write();
        if (nEvents > 0) (new TParameter<double>("nEvents", nEvents))->Write();
        
        ptAxis->SetRange(0, 0);
    }

    // Process Y bins
    for (const auto& bin : y_bins) {
        double y_min = bin.first;
        double y_max = bin.second;
        TString dirName = Form("Y_%.2fto%.2f", y_min, y_max);
        TDirectory *newDir = outfile_projection->mkdir(dirName);
        newDir->cd();

        TAxis *yAxis = hn->GetAxis(yDim);
        int binMin = yAxis->FindBin(y_min + 1e-6);
        int binMax = yAxis->FindBin(y_max - 1e-6);
        yAxis->SetRange(binMin, binMax);
        const double rapidityPtMin = gUseMaking1DAllPtRange ? gMaking1DAllPtMin : 0.0;
        const double rapidityPtMax = gUseMaking1DAllPtRange ? gMaking1DAllPtMax : 10.0;
        const int ptBinMin = ptAxis->FindBin(rapidityPtMin + 1e-6);
        const int ptBinMax = ptAxis->FindBin(rapidityPtMax - 1e-6);
        ptAxis->SetRange(ptBinMin, ptBinMax);

        TH1D *hMass = (TH1D*)hn->Projection(massDim);
        hMass->SetName("SEPM");
        hMass->SetTitle(Form("Mass distribution (%.2f < y < %.2f)", y_min, y_max));
        hMass->Write();
        delete hMass;

        TH1D *hY = (TH1D*)hn->Projection(yDim);
        hY->SetName("Y");
        hY->Write();
        delete hY;

        (new TParameter<double>("ymin", y_min))->Write();
        (new TParameter<double>("ymax", y_max))->Write();
        (new TParameter<double>("ptmin", rapidityPtMin))->Write();
        (new TParameter<double>("ptmax", rapidityPtMax))->Write();
        if (nEvents > 0) (new TParameter<double>("nEvents", nEvents))->Write();

        yAxis->SetRange(0, 0);
        ptAxis->SetRange(0, 0);
    }

    if (gMaking1DEnableRapidityProjections) {
        WriteMcDoubleDifferentialMassSlices(outfile_projection, hn, nEvents);
    }
}

void Making1DfromHnSparse_mc(TFile *inputAnalysisResult_EM_mc, int massRebinFactor){
    TFile *outfile_2D = new TFile("Made2Dhist_mc.root","RECREATE");
    TFile *outfile_1D = new TFile("Made1Dhist_mc.root","RECREATE");
    
    TIter nextKey(inputAnalysisResult_EM_mc->GetListOfKeys());
    TKey *key;
    while ((key = (TKey*)nextKey())) {
        TString topDirName = key->GetName();
        if (!topDirName.BeginsWith("dimuon-mc")) continue;
        
        TDirectory *topDirInput = (TDirectory*)key->ReadObj();
        std::cout << "Processing MC Top Directory: " << topDirName << std::endl;

        // Extract event count from MC input (Event/after/hZVtx entries)
        double nEvents = -1;
        TH1D *hZVtx = (TH1D *)topDirInput->Get("Event/after/hZvtx");
        if (hZVtx) {
            nEvents = hZVtx->GetEntries();
            std::cout << "  Extracted nEvents (from hZVtx): " << nEvents << std::endl;
        } else {
            TH1D *hTVX = (TH1D *)topDirInput->Get("BC/hTVXCounter");
            if (hTVX) {
                nEvents = hTVX->GetBinContent(6);
                std::cout << "  Extracted nEvents (from hTVX bin 6): " << nEvents << std::endl;
            }
        }

        std::vector<TString> particles = {"Omega", "Phi"};
        std::vector<TString> categories = {"All", "Acc", "Reco"};

        for (const auto& part : particles) {
            for (const auto& cat : categories) {
                TString path;
                TString outNameBase;
                if (cat == "All") {
                    path = Form("Generated/sm/%s2ll/uls", part.Data());
                    outNameBase = Form("Generated_All/%s", part.Data());
                } else if (cat == "Acc") {
                    path = Form("Generated/VM/Acc/%s", part.Data());
                    outNameBase = Form("Generated_Acc/%s", part.Data());
                } else if (cat == "Reco") {
                    path = Form("Pair/sm/%s2ll", part.Data());
                    outNameBase = Form("Reconstructed/%s", part.Data());
                }

                TString outName = topDirName + "/" + outNameBase;
                TObject *sourceObject = topDirInput->Get(path);
                if (!sourceObject) continue;

                std::cout << "  Processing " << cat << " for " << part << " at " << path << std::endl;
                
                // Create recursive directories in output
                TString currentPath = "";
                TObjArray *parts = outName.Tokenize("/");
                TDirectory *current2DDir = outfile_2D;
                TDirectory *current1DDir = outfile_1D;
                for (int i = 0; i < parts->GetEntries(); i++) {
                    TString sub = ((TObjString*)parts->At(i))->GetString();
                    TDirectory *next2D = current2DDir->GetDirectory(sub);
                    if (!next2D) next2D = current2DDir->mkdir(sub);
                    current2DDir = next2D;

                    TDirectory *next1D = current1DDir->GetDirectory(sub);
                    if (!next1D) next1D = current1DDir->mkdir(sub);
                    current1DDir = next1D;
                }
                delete parts;

                THnSparse *hn = dynamic_cast<THnSparse*>(sourceObject);
                TString hsPath = (cat == "Reco") ? path + "/uls/hs" : path + "/hs";
                TObject *obj = topDirInput->Get(hsPath);
                
                if (!hn && (!obj || !obj->InheritsFrom(THnSparse::Class()))) {
                    TDirectory *searchDir = dynamic_cast<TDirectory*>(sourceObject);
                    if (searchDir) {
                        if (cat == "Reco") {
                            TDirectory *ulsDir = (TDirectory*)searchDir->Get("uls");
                            if (ulsDir) searchDir = ulsDir;
                        }
                        TIter next(searchDir->GetListOfKeys());
                        TKey *k;
                        while ((k = (TKey*)next())) {
                            TObject *tmp = searchDir->Get(k->GetName());
                            if (tmp && tmp->InheritsFrom(THnSparse::Class())) {
                                hn = (THnSparse*)tmp;
                                break;
                            }
                        }
                    }
                } else if (!hn) {
                    hn = (THnSparse*)obj;
                }

                Making2DmassfromHnSparse_mc(topDirInput, current2DDir, path, current1DDir);
                if (hn) {
                    make1Dfrom2Dhist_mc(current2DDir, current1DDir, hn, nEvents, massRebinFactor);
                }
            }
        }
    }
    
    outfile_2D->Close();
    outfile_1D->Close();
    delete outfile_2D;
    delete outfile_1D;
}

void Making1DfromHnSparse_mc(TFile *inputAnalysisResult_EM_mc)
{
    Making1DfromHnSparse_mc(inputAnalysisResult_EM_mc, 1);
}
