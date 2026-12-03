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
#include <TVectorF.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TSystem.h>
#include <TPad.h>
#include <TLine.h>
#include <vector>

#include "../include/myAnalysis.h"

TString gCorrectionOutputTag;
bool gCorrectionImageOutputEnabled = true;

void SetCorrectionOutputTag(const char *outputTag)
{
    gCorrectionOutputTag = outputTag ? outputTag : "";
}

void SetCorrectionImageOutputEnabled(bool enabled)
{
    gCorrectionImageOutputEnabled = enabled;
}

TString GetCorrectionOutputTag(const TString &fitType)
{
    return gCorrectionOutputTag.IsNull() ? fitType : gCorrectionOutputTag;
}

TDirectory* GetExplicitSelectionEfficiencyDir(TFile *inputEfficiency, const TString& selectionName) {
    if (!inputEfficiency) return nullptr;

    TString dirName;
    if (selectionName == "dimuon") {
        dirName = "dimuon-mc";
    } else if (selectionName == "dimuon_nodRcut") {
        dirName = "dimuon-mc_nodRcut";
    } else if (selectionName == "dimuon_noMatchingcut") {
        dirName = "dimuon-mc_noMatchingcut";
    } else {
        return nullptr;
    }

    TDirectory *dir = (TDirectory*)inputEfficiency->Get(dirName);
    if (!dir && selectionName == "dimuon_nodRcut") {
        dir = (TDirectory*)inputEfficiency->Get("dimuon-mc_nodRut");
    }
    return dir;
}

TGraphErrors* CloneGraphForOverlay(TDirectory *dir, const TString& path, const TString& name,
                                   int color, int markerStyle) {
    if (!dir) return nullptr;

    TGraphErrors *source = (TGraphErrors*)dir->Get(path);
    if (!source) return nullptr;

    TGraphErrors *graph = (TGraphErrors*)source->Clone(name);
    graph->SetMarkerStyle(markerStyle);
    graph->SetMarkerSize(0.9);
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetLineWidth(2);
    return graph;
}

TH1D* CloneHistForOverlay(TDirectory *dir, const TString& path, const TString& name,
                          int color, int markerStyle, double markerSize = 0.9) {
    if (!dir) return nullptr;

    TH1D *source = (TH1D*)dir->Get(path);
    if (!source) return nullptr;

    TH1D *hist = (TH1D*)source->Clone(name);
    hist->SetDirectory(nullptr);
    hist->SetStats(0);
    hist->SetLineColor(color);
    hist->SetMarkerColor(color);
    hist->SetMarkerStyle(markerStyle);
    hist->SetMarkerSize(markerSize);
    hist->SetLineWidth(2);
    return hist;
}

TGraphErrors* MakeGraphFromHist(TH1D *hist, const TString& name,
                                int color, int markerStyle,
                                double markerSize) {
    if (!hist) return nullptr;

    std::vector<double> x, y, ex, ey;
    for (int i = 1; i <= hist->GetNbinsX(); ++i) {
        const double val = hist->GetBinContent(i);
        const double err = hist->GetBinError(i);
        if (val <= 0.0 && err <= 0.0) continue;
        x.push_back(hist->GetXaxis()->GetBinCenter(i));
        y.push_back(val);
        ex.push_back(0.0);
        ey.push_back(err);
    }

    if (x.empty()) return nullptr;

    TGraphErrors *graph = new TGraphErrors(x.size(), x.data(), y.data(), ex.data(), ey.data());
    graph->SetName(name);
    graph->SetLineColor(color);
    graph->SetMarkerColor(color);
    graph->SetMarkerStyle(markerStyle);
    graph->SetMarkerSize(markerSize);
    graph->SetLineWidth(2);
    return graph;
}

bool GetGraphPointAtXCorrection(TGraphErrors *graph, double x, double &y, double tolerance = 1e-6) {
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

bool GetGraphPointAndErrorAtXCorrection(TGraphErrors *graph, double x, double &y, double &ey, double tolerance = 1e-6) {
    if (!graph) return false;

    for (int i = 0; i < graph->GetN(); ++i) {
        double xRef = 0.0;
        double yRef = 0.0;
        graph->GetPoint(i, xRef, yRef);
        if (std::abs(xRef - x) < tolerance) {
            y = yRef;
            ey = graph->GetErrorY(i);
            return true;
        }
    }

    return false;
}

void WriteOverlayCanvas(TDirectory *outDir,
                        TDirectory *yieldDir,
                        TDirectory *effDir,
                        const TString& fitType,
                        const TString& particle,
                        const TString& quantity,
                        const TString& yieldGraphName,
                        const TString& effGraphName,
                        const TString& yTitle,
                        double yMin,
                        double yMax) {
    if (!outDir || !yieldDir || !effDir) return;

    TString effGraphPath = Form("%s/%s/%s", fitType.Data(), particle.Data(), effGraphName.Data());
    TString canvasName = Form("c_%s_%s_overlay", particle.Data(), quantity.Data());

    TGraphErrors *gYield = CloneGraphForOverlay(yieldDir, yieldGraphName,
                                                Form("g_%s_%s_yield", particle.Data(), quantity.Data()),
                                                kBlack, 20);
    TGraphErrors *gEff = CloneGraphForOverlay(effDir, effGraphPath,
                                              Form("g_%s_%s_efficiencyMC", particle.Data(), quantity.Data()),
                                              kRed + 1, 24);

    if (!gYield || !gEff) {
        std::cerr << "  Warning: Missing graph for " << particle << " " << quantity
                  << " overlay. Yield=" << yieldGraphName
                  << ", Eff=" << effGraphPath << std::endl;
        delete gYield;
        delete gEff;
        return;
    }

    outDir->cd();

    TCanvas *canvas = new TCanvas(canvasName, canvasName, 900, 700);
    canvas->SetGrid();

    TMultiGraph *mg = new TMultiGraph(Form("mg_%s_%s_overlay", particle.Data(), quantity.Data()),
                                      Form("%s %s comparison;p_{T} (GeV/c);%s",
                                           particle.Data(), quantity.Data(), yTitle.Data()));
    mg->Add(gYield, "P");
    mg->Add(gEff, "P");
    mg->SetMinimum(yMin);
    mg->SetMaximum(yMax);
    mg->Draw("A");

    TLegend *leg = new TLegend(0.58, 0.72, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(gYield, "Yield fit", "lep");
    leg->AddEntry(gEff, "AccEff MC fit", "lep");
    leg->Draw();

    canvas->Modified();
    canvas->Update();
    canvas->Write();

    if (gCorrectionImageOutputEnabled) {
        TString pngDir = Form("efficiency_corrected_%s_png", GetCorrectionOutputTag(fitType).Data());
        gSystem->mkdir(pngDir, kTRUE);
        canvas->SaveAs(Form("%s/%s_%s_%s_overlay.png",
                            pngDir.Data(), outDir->GetName(),
                            particle.Data(), quantity.Data()));
    }

    delete canvas;
}

void WriteMassFitComparisonCanvases(TDirectory *outDir,
                                    TDirectory *yieldDir,
                                    TDirectory *effDir,
                                    const TString& fitType) {
    WriteOverlayCanvas(outDir, yieldDir, effDir, fitType,
                       "Omega", "mean_mass",
                       "omega_mean_ptspectrum", "MeanMass_Omega_Pt",
                       "Mean mass (GeV/c^{2})",
                       0.76, 0.84);
    WriteOverlayCanvas(outDir, yieldDir, effDir, fitType,
                       "Omega", "mass_width",
                       "omega_sigma_ptspectrum", "MassWidth_Omega_Pt",
                       "#sigma (GeV/c^{2})",
                       0.0, 0.1);
    WriteOverlayCanvas(outDir, yieldDir, effDir, fitType,
                       "Phi", "mean_mass",
                       "phi_mean_ptspectrum", "MeanMass_Phi_Pt",
                       "Mean mass (GeV/c^{2})",
                       1.0, 1.05);
    WriteOverlayCanvas(outDir, yieldDir, effDir, fitType,
                       "Phi", "mass_width",
                       "phi_sigma_ptspectrum", "MassWidth_Phi_Pt",
                       "#sigma (GeV/c^{2})",
                       0.0, 0.1);
}

void WriteAcceptanceEfficiencyCanvas(TDirectory *outDir,
                                     TDirectory *effDir,
                                     const TString& fitType,
                                     const TString& particle) {
    if (!outDir || !effDir) return;

    TString basePath = Form("%s/%s", fitType.Data(), particle.Data());
    TH1D *hAcceptance = CloneHistForOverlay(
        effDir,
        Form("%s/Acceptance_%s_Pt", basePath.Data(), particle.Data()),
        Form("hAcceptance_%s_Pt_overlay", particle.Data()),
        kBlue + 1, 20);
    TH1D *hEfficiency = CloneHistForOverlay(
        effDir,
        Form("%s/Efficiency_%s_Pt", basePath.Data(), particle.Data()),
        Form("hEfficiency_%s_Pt_overlay", particle.Data()),
        kRed + 1, 20);
    TH1D *hAccEff = CloneHistForOverlay(
        effDir,
        Form("%s/AccEff_%s_Pt", basePath.Data(), particle.Data()),
        Form("hAccEff_%s_Pt_overlay", particle.Data()),
        kBlack, 20);

    if (!hAcceptance || !hEfficiency || !hAccEff) {
        std::cerr << "  Warning: Missing acceptance/efficiency histograms for "
                  << particle << " in " << basePath << std::endl;
        delete hAcceptance;
        delete hEfficiency;
        delete hAccEff;
        return;
    }

    outDir->cd();

    TString canvasName = Form("c_%s_acceptance_efficiency", particle.Data());
    TCanvas *canvas = new TCanvas(canvasName, canvasName, 900, 700);
    canvas->SetGrid();
    canvas->SetLogy();

    hAcceptance->SetTitle(Form("%s Acceptance / Efficiency;p_{T} (GeV/c);Value", particle.Data()));
    hAcceptance->GetYaxis()->SetRangeUser(0.001, 1.0);
    hAcceptance->Draw("E1");
    hEfficiency->Draw("E1 SAME");
    hAccEff->Draw("E1 SAME");

    TLegend *leg = new TLegend(0.58, 0.72, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(hAcceptance, "Acceptance", "lep");
    leg->AddEntry(hEfficiency, "Efficiency", "lep");
    leg->AddEntry(hAccEff, "Acceptance #times Efficiency", "lep");
    leg->Draw();

    canvas->Modified();
    canvas->Update();
    canvas->Write();

    if (gCorrectionImageOutputEnabled) {
        TString pngDir = Form("efficiency_corrected_%s_png", GetCorrectionOutputTag(fitType).Data());
        gSystem->mkdir(pngDir, kTRUE);
        canvas->SaveAs(Form("%s/%s_%s_acceptance_efficiency.png",
                            pngDir.Data(), outDir->GetName(), particle.Data()));
    }

    delete leg;
    delete canvas;
    delete hAcceptance;
    delete hEfficiency;
    delete hAccEff;
}

void WriteAccEffSelectionComparisonCanvas(TFile *outputFile,
                                          TFile *inputEfficiency,
                                          const TString& fitType,
                                          const TString& particle) {
    if (!outputFile || !inputEfficiency) return;

    struct SelectionStyle {
        TString yieldDirName;
        TString label;
        int color;
        double markerSize;
    };

    std::vector<SelectionStyle> selections = {
        {"dimuon", "dR cut + matching", kBlack, 0.9},
        {"dimuon_nodRcut", "No dR cut", kBlue + 1, 1.2},
        {"dimuon_noMatchingcut", "No matching cut", kRed + 1, 1.05}
    };

    std::vector<TGraphErrors*> graphs;
    std::vector<TString> labels;
    TH1D *frameHist = nullptr;
    TGraphErrors *ratioRefGraph = nullptr;
    double xMax = 0.0;

    for (const auto& selection : selections) {
        TDirectory *effDir = GetExplicitSelectionEfficiencyDir(inputEfficiency, selection.yieldDirName);
        if (!effDir) {
            std::cerr << "Warning: Explicit efficiency directory for " << selection.yieldDirName
                      << " not found. Skipping comparison entry." << std::endl;
            continue;
        }

        TH1D *hist = CloneHistForOverlay(
            effDir,
            Form("%s/%s/AccEff_%s_Pt", fitType.Data(), particle.Data(), particle.Data()),
            Form("hAccEff_%s_%s_selection_overlay", particle.Data(), selection.yieldDirName.Data()),
            selection.color, 20, selection.markerSize);
        if (!hist) {
            std::cerr << "Warning: AccEff histogram missing for " << selection.yieldDirName
                      << " and particle " << particle << std::endl;
            continue;
        }

        if (!frameHist) {
            frameHist = (TH1D*)hist->Clone(Form("hFrame_%s_acceff_selection_comparison", particle.Data()));
            frameHist->SetDirectory(nullptr);
            frameHist->Reset();
        }

        TGraphErrors *graph = MakeGraphFromHist(
            hist,
            Form("gAccEff_%s_%s_selection_overlay", particle.Data(), selection.yieldDirName.Data()),
            selection.color, 20, selection.markerSize);
        delete hist;
        if (!graph) continue;

        graphs.push_back(graph);
        labels.push_back(selection.label);
        if (selection.yieldDirName == "dimuon_nodRcut") {
            ratioRefGraph = graph;
        }

        for (int i = 0; i < graph->GetN(); ++i) {
            double x = 0.0;
            double y = 0.0;
            graph->GetPoint(i, x, y);
            xMax = std::max(xMax, x + graph->GetErrorX(i));
        }
    }

    if (graphs.empty() || !frameHist || !ratioRefGraph) {
        delete frameHist;
        for (TGraphErrors *graph : graphs) delete graph;
        return;
    }

    outputFile->cd();
    TString canvasName = Form("c_%s_acceff_selection_comparison", particle.Data());
    TCanvas *canvas = new TCanvas(canvasName, canvasName, 900, 900);

    TPad *pad1 = new TPad(Form("%s_pad1", canvasName.Data()), "pad1", 0.0, 0.30, 1.0, 1.0);
    pad1->SetBottomMargin(0.02);
    pad1->SetGridx();
    pad1->SetGridy();
    pad1->SetLogy();
    pad1->Draw();
    pad1->cd();

    frameHist->SetTitle(Form("%s Acceptance #times Efficiency;p_{T} (GeV/c);Acceptance #times Efficiency",
                             particle.Data()));
    frameHist->SetMinimum(0.001);
    frameHist->SetMaximum(1.0);
    frameHist->GetXaxis()->SetLabelSize(0.0);
    frameHist->GetXaxis()->SetTitleSize(0.0);
    frameHist->GetYaxis()->SetTitleOffset(1.2);
    frameHist->Draw();
    for (TGraphErrors *graph : graphs) {
        graph->Draw("PE SAME");
    }

    TLegend *leg = new TLegend(0.55, 0.70, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    for (size_t i = 0; i < graphs.size(); ++i) {
        leg->AddEntry(graphs[i], labels[i], "lep");
    }
    leg->Draw();

    canvas->cd();
    TPad *pad2 = new TPad(Form("%s_pad2", canvasName.Data()), "pad2", 0.0, 0.05, 1.0, 0.30);
    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.30);
    pad2->SetGridx();
    pad2->SetGridy();
    pad2->Draw();
    pad2->cd();

    TH1F *ratioFrame = pad2->DrawFrame(0.0, 0.5, xMax > 0.0 ? xMax : 10.0, 1.5);
    ratioFrame->SetTitle(";p_{T} (GeV/c);other / No dR");
    ratioFrame->GetXaxis()->SetLabelSize(0.10);
    ratioFrame->GetYaxis()->SetLabelSize(0.10);
    ratioFrame->GetXaxis()->SetTitleSize(0.12);
    ratioFrame->GetYaxis()->SetTitleSize(0.10);
    ratioFrame->GetYaxis()->SetTitleOffset(0.55);
    ratioFrame->GetYaxis()->SetNdivisions(505);

    for (size_t i = 0; i < graphs.size(); ++i) {
        if (labels[i] == "No dR cut") continue;

        TGraphErrors *ratioGraph = new TGraphErrors();
        for (int p = 0; p < graphs[i]->GetN(); ++p) {
            double x = 0.0;
            double y = 0.0;
            graphs[i]->GetPoint(p, x, y);
            double yRef = 0.0;
            double yRefErr = 0.0;
            if (!GetGraphPointAndErrorAtXCorrection(ratioRefGraph, x, yRef, yRefErr) || yRef <= 0.0 || y <= 0.0) continue;

            double ex = graphs[i]->GetErrorX(p);
            double ey = graphs[i]->GetErrorY(p);
            double ratio = y / yRef;
            double relErr2 = 0.0;
            if (y > 0.0) relErr2 += (ey / y) * (ey / y);
            if (yRef > 0.0) relErr2 += (yRefErr / yRef) * (yRefErr / yRef);
            double ratioErr = ratio * std::sqrt(relErr2);

            int n = ratioGraph->GetN();
            ratioGraph->SetPoint(n, x, ratio);
            ratioGraph->SetPointError(n, ex, ratioErr);
        }

        ratioGraph->SetName(Form("gRatio_%s_%s_to_nodRcut", particle.Data(), labels[i].Data()));
        ratioGraph->SetMarkerStyle(graphs[i]->GetMarkerStyle());
        ratioGraph->SetMarkerSize(graphs[i]->GetMarkerSize());
        ratioGraph->SetMarkerColor(graphs[i]->GetMarkerColor());
        ratioGraph->SetLineColor(graphs[i]->GetLineColor());
        ratioGraph->SetLineWidth(2);
        ratioGraph->Draw("PE SAME");
        delete ratioGraph;
    }

    TLine *line = new TLine(0.0, 1.0, xMax > 0.0 ? xMax : 10.0, 1.0);
    line->SetLineStyle(2);
    line->SetLineColor(kGray + 2);
    line->Draw();

    canvas->Modified();
    canvas->Update();
    canvas->Write();

    if (gCorrectionImageOutputEnabled) {
        TString pngDir = Form("efficiency_corrected_%s_png", GetCorrectionOutputTag(fitType).Data());
        gSystem->mkdir(pngDir, kTRUE);
        canvas->SaveAs(Form("%s/%s_acceff_selection_comparison.png",
                            pngDir.Data(), particle.Data()));
    }

    delete leg;
    delete line;
    delete canvas;
    delete frameHist;
    for (TGraphErrors *graph : graphs) {
        delete graph;
    }
}

void correction(TFile *input_Lumi, TFile *input_Yield, TFile *input_efficiency, TString fitType) {
    if (!input_Lumi || !input_Yield || !input_efficiency) {
        std::cerr << "Error: One of the input files is null." << std::endl;
        return;
    }

    const TString outputTag = GetCorrectionOutputTag(fitType);
    TFile *output_file = new TFile(Form("efficiency_corrected_%s.root", outputTag.Data()), "RECREATE");

    // --- 1. Compute Shared Corrections (Luminosity, VtxZ, etc.) ---
    float BR_omega = 7.4e-5, BR_phi = 2.86e-4;
    
    // Integrated Luminosity calculation using TVX counter
    TH1D *hTVX = (TH1D *)input_Lumi->Get("dimuon/BC/hTVXCounter");
    if (!hTVX) { 
        std::cerr << "Error: hTVXCounter not found in dimuon/BC/." << std::endl; 
        return;
    }

    // --- TVX Efficiency Correction Calculation ---
    TFile *file_signal_loss = TFile::Open("Signal_loss.root");
    if (!file_signal_loss || file_signal_loss->IsZombie()) {
        std::cerr << "Error: Could not open Signal_loss.root" << std::endl;
        return;
    }
    TH1D *hEffPt_Omega_SL = (TH1D*)file_signal_loss->Get("Omega/hLossPt_Total_SignalLoss_Omega");
    TH1D *hEffPt_Phi_SL = (TH1D*)file_signal_loss->Get("Phi/hLossPt_Total_SignalLoss_Phi");
    if (!hEffPt_Omega_SL || !hEffPt_Phi_SL) {
        std::cerr << "Error: Omega/hLossPt_Total_SignalLoss_Omega or Phi/hLossPt_Total_SignalLoss_Phi not found in Signal_loss.root" << std::endl;
        return;
    }
    hEffPt_Omega_SL->SetDirectory(0);
    hEffPt_Phi_SL->SetDirectory(0);
    file_signal_loss->Close();

    TFile *file_vtx_eff = TFile::Open("vertexZ_efficiency.root");
    if (!file_vtx_eff || file_vtx_eff->IsZombie()) {
        std::cerr << "Error: Could not open vertexZ_efficiency.root" << std::endl;
        return;
    }
    TH1D *hVtxZEff = (TH1D*)file_vtx_eff->Get("hVertexZEfficiency");
    if (hVtxZEff) hVtxZEff->SetDirectory(0);
    file_vtx_eff->Close();

    TH1D *hZvtx = (TH1D*)input_Lumi->Get("dimuon/Event/norm/hZvtx");

    if (!hVtxZEff || !hZvtx) {
        std::cerr << "Error: hVertexZEfficiency or hZvtx not found." << std::endl;
        return;
    }

    double sum_num = 0;
    double sum_den = 0;
    TH1D *hZvtx_corrected = (TH1D*)hZvtx->Clone("hZvtx_corrected");
    hZvtx_corrected->Reset();
    hZvtx_corrected->SetTitle("VtxZ distribution before and after efficiency correction;VtxZ (cm);Counts");

    for (int i = 1; i <= hZvtx->GetNbinsX(); ++i) {
        double z = hZvtx->GetXaxis()->GetBinCenter(i);
        double val_vtx = hZvtx->GetBinContent(i);
        double err_vtx = hZvtx->GetBinError(i);
        double eff_z = hVtxZEff->GetBinContent(hVtxZEff->FindBin(z));
        
        if (eff_z > 1e-6) {
            double term = val_vtx / eff_z;
            double term_err = err_vtx / eff_z;
            sum_den += term;
            hZvtx_corrected->SetBinContent(i, term);
            hZvtx_corrected->SetBinError(i, term_err);
            if (z >= -10.0 && z <= 10.0) {
                sum_num += term;
            }
        }
    }
    double epsilon_tvx = (sum_den > 0) ? (sum_num / sum_den) : 0;
    std::cout << "TVX Efficiency (epsilon_tvx): " << epsilon_tvx << std::endl;

    double epsilon_evsel = 1.0;
    double nEvents = hTVX->GetBinContent(6);
    double sigma_tvx_mb = 54.0;
    double L_int_mb_inv = (nEvents / epsilon_evsel * epsilon_tvx) / sigma_tvx_mb; 
    
    std::cout << "L_int: " << L_int_mb_inv << " mb^-1" << std::endl;

    // --- 2. Loop over Top Directories in Yield File ---
    TIter nextTop(input_Yield->GetListOfKeys());
    TKey *keyTop;
    while ((keyTop = (TKey *)nextTop())) {
        if (TString(keyTop->GetClassName()) != "TDirectoryFile") continue;
        TString topDirName = keyTop->GetName();
        TDirectory *topDirYield = (TDirectory*)keyTop->ReadObj();
        
        std::cout << "Processing Yield Directory: " << topDirName << std::endl;

        // --- 3. Find Matching Efficiency Directory ---
        // Mapping: dimuon -> dimuon-mc, dimuon_xxx -> dimuon-mc_xxx
        TString topDirNameEff = GetEfficiencyDirectoryName(topDirName);

        TDirectory *topDirEff = (TDirectory*)input_efficiency->Get(topDirNameEff);

        // Handle specific typo: nodRcut -> nodRut
        if (!topDirEff && topDirNameEff.Contains("nodRcut")) {
            TString typoName = topDirNameEff;
            typoName.ReplaceAll("nodRcut", "nodRut");
            topDirEff = (TDirectory*)input_efficiency->Get(typoName);
            if (topDirEff) {
                std::cout << "  Warning: Found efficiency in typoed directory: " << typoName << std::endl;
                topDirNameEff = typoName;
            }
        }

        if (!topDirEff) {
            // Fallback: try to find any directory that contains topDirName as a prefix
            TIter nextEff(input_efficiency->GetListOfKeys());
            TKey *keyEff;
            while ((keyEff = (TKey*)nextEff())) {
                if (TString(keyEff->GetClassName()) == "TDirectoryFile" && TString(keyEff->GetName()).Contains(topDirName)) {
                    topDirEff = (TDirectory*)keyEff->ReadObj();
                    topDirNameEff = keyEff->GetName();
                    break;
                }
            }
        }

        if (!topDirEff) {
            std::cerr << "Warning: Matching efficiency directory for " << topDirName << " not found. Skipping." << std::endl;
            continue;
        }
        std::cout << "  Using efficiency from: " << topDirNameEff << std::endl;

        TDirectory *outTopDir = output_file->mkdir(topDirName);
        outTopDir->cd();

        // --- 4. Get Yields and Efficiencies ---
        TGraphErrors *g_omega_yield = (TGraphErrors*)topDirYield->Get("omega_yield_ptspectrum");
        TGraphErrors *g_phi_yield = (TGraphErrors*)topDirYield->Get("phi_yield_ptspectrum");
        
        TString pathOmegaEff = Form("%s/Omega/AccEff_Omega_Pt", fitType.Data());
        TString pathPhiEff = Form("%s/Phi/AccEff_Phi_Pt", fitType.Data());
        TH1D *Omega_eff_pt_orig = (TH1D*)topDirEff->Get(pathOmegaEff);
        TH1D *Phi_eff_pt_orig = (TH1D*)topDirEff->Get(pathPhiEff);

        if (!g_omega_yield || !g_phi_yield || !Omega_eff_pt_orig || !Phi_eff_pt_orig) {
            std::cerr << "  Warning: Missing yields or efficiency histograms in " << topDirName << ". Skipping." << std::endl;
            continue;
        }

        Omega_eff_pt_orig->Write("Omega_eff_pt_original");
        Phi_eff_pt_orig->Write("Phi_eff_pt_original");
        WriteMassFitComparisonCanvases(outTopDir, topDirYield, topDirEff, fitType);
        WriteAcceptanceEfficiencyCanvas(outTopDir, topDirEff, fitType, "Omega");
        WriteAcceptanceEfficiencyCanvas(outTopDir, topDirEff, fitType, "Phi");

        std::vector<float> o_xs, o_xs_err, p_xs, p_xs_err;
        std::vector<float> final_pt_vec, final_pt_err_vec;
        std::vector<float> o_eff_vec, p_eff_vec, o_eff_err_vec, p_eff_err_vec;

        int nPoints = g_omega_yield->GetN();
        for (int i = 0; i < nPoints; i++) {
            double pt, y_o, y_p;
            g_omega_yield->GetPoint(i, pt, y_o);
            g_phi_yield->GetPoint(i, pt, y_p);
            double y_o_err = g_omega_yield->GetErrorY(i);
            double y_p_err = g_phi_yield->GetErrorY(i);
            double pt_err = g_omega_yield->GetErrorX(i);

            double pt_width = pt_err * 2.0;
            double pt_min = pt - pt_err;
            double pt_max = pt + pt_err;

            // --- Calculate Average Efficiency over the Yield Bin Width ---
            auto get_avg_eff = [&](TH1D* hEff, double min, double max) {
                int bin_min = hEff->FindBin(min + 1e-6);
                int bin_max = hEff->FindBin(max - 1e-6);
                double sum_eff = 0;
                double sum_width = 0;
                for (int b = bin_min; b <= bin_max; b++) {
                    double b_min = hEff->GetXaxis()->GetBinLowEdge(b);
                    double b_max = hEff->GetXaxis()->GetBinUpEdge(b);
                    double overlap_min = std::max(min, b_min);
                    double overlap_max = std::min(max, b_max);
                    if (overlap_max > overlap_min) {
                        double width = overlap_max - overlap_min;
                        sum_eff += hEff->GetBinContent(b) * width;
                        sum_width += width;
                    }
                }
                return (sum_width > 0) ? (sum_eff / sum_width) : 0.0;
            };

            double eff_o = get_avg_eff(Omega_eff_pt_orig, pt_min, pt_max);
            double eff_p = get_avg_eff(Phi_eff_pt_orig, pt_min, pt_max);

            // For errors, we keep using the center bin or could average errors (here using center for simplicity/stability)
            double eff_o_err = Omega_eff_pt_orig->GetBinError(Omega_eff_pt_orig->FindBin(pt));
            double eff_p_err = Phi_eff_pt_orig->GetBinError(Phi_eff_pt_orig->FindBin(pt));

            double eff_sl_o = get_avg_eff(hEffPt_Omega_SL, pt_min, pt_max);
            double eff_sl_p = get_avg_eff(hEffPt_Phi_SL, pt_min, pt_max);

            o_eff_vec.push_back(eff_o * eff_sl_o);
            o_eff_err_vec.push_back(eff_o_err * eff_sl_o);
            p_eff_vec.push_back(eff_p * eff_sl_p);
            p_eff_err_vec.push_back(eff_p_err * eff_sl_p);

            if (eff_o > 0 && eff_sl_o > 0 && pt_width > 0) {
                o_xs.push_back(y_o / L_int_mb_inv / BR_omega / (eff_o * eff_sl_o) / pt_width);
                o_xs_err.push_back(y_o_err / L_int_mb_inv / BR_omega / (eff_o * eff_sl_o) / pt_width);
            } else { o_xs.push_back(0); o_xs_err.push_back(0); }

            if (eff_p > 0 && eff_sl_p > 0 && pt_width > 0) {
                p_xs.push_back(y_p / L_int_mb_inv / BR_phi / (eff_p * eff_sl_p) / pt_width);
                p_xs_err.push_back(y_p_err / L_int_mb_inv / BR_phi / (eff_p * eff_sl_p) / pt_width);
            } else { p_xs.push_back(0); p_xs_err.push_back(0); }
            
            final_pt_vec.push_back(pt);
            final_pt_err_vec.push_back(pt_err);
        }

        TGraphErrors *g_omega_eff = new TGraphErrors(final_pt_vec.size(), final_pt_vec.data(), o_eff_vec.data(), final_pt_err_vec.data(), o_eff_err_vec.data());
        TGraphErrors *g_phi_eff = new TGraphErrors(final_pt_vec.size(), final_pt_vec.data(), p_eff_vec.data(), final_pt_err_vec.data(), p_eff_err_vec.data());
        TGraphErrors *g_omega_xs = new TGraphErrors(final_pt_vec.size(), final_pt_vec.data(), o_xs.data(), final_pt_err_vec.data(), o_xs_err.data());
        TGraphErrors *g_phi_xs = new TGraphErrors(final_pt_vec.size(), final_pt_vec.data(), p_xs.data(), final_pt_err_vec.data(), p_xs_err.data());
        
        g_omega_eff->Write("Omega_efficiency_rebinned");
        g_phi_eff->Write("Phi_efficiency_rebinned");
        g_omega_xs->Write("Omega_cross_section");
        g_phi_xs->Write("Phi_cross_section");

        TCanvas *c_Omega_XS = new TCanvas("c_Omega_XS", "Omega Cross Section", 800, 600);
        gPad->SetLogy(); g_omega_xs->SetTitle("Omega Differential Cross Section;p_{T} (GeV/c);#frac{Yield}{L_{int} #cdot BR #cdot (Acc#timesEff)} (mb/GeV/c)");
        g_omega_xs->Draw("APE"); c_Omega_XS->Write();

        TCanvas *c_Phi_XS = new TCanvas("c_Phi_XS", "Phi Cross Section", 800, 600);
        gPad->SetLogy(); g_phi_xs->SetTitle("Phi Differential Cross Section;p_{T} (GeV/c);#frac{Yield}{L_{int} #cdot BR #cdot (Acc#timesEff)} (mb/GeV/c)");
        g_phi_xs->Draw("APE"); c_Phi_XS->Write();

        delete g_omega_eff; delete g_phi_eff; delete g_omega_xs; delete g_phi_xs;
        delete c_Omega_XS; delete c_Phi_XS;
    }

    output_file->cd();
    WriteAccEffSelectionComparisonCanvas(output_file, input_efficiency, fitType, "Omega");
    WriteAccEffSelectionComparisonCanvas(output_file, input_efficiency, fitType, "Phi");
    hZvtx_corrected->Write();
    output_file->Close();
    std::cout << "Correction and cross section calculation done. Results saved to 'efficiency_corrected_" << outputTag << ".root'" << std::endl;
}
