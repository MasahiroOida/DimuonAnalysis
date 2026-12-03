# Dimuon Analysis Framework

This framework is designed for analyzing low-mass dimuon spectra, focusing on the yield calculation of $\omega$ and $\phi$ mesons. It provides a structured pipeline from data preparation to background estimation, signal extraction, and efficiency correction.

## Directory Structure

- `src/`: Contains C++ source files (ROOT) for each step of the analysis.
- `include/`: Shared header files defining the analysis interface.
- `macros/`: Compiled binaries for different analysis configurations.

## Analysis Workflow

The analysis follows a sequential numbered pipeline:

1. **Step 00 (Main Macros)**: Entry points for various analysis types (Data, MC, and specific cut studies).
    - `00_dimuon_macro_forEM.cxx`: Standard EM analysis including correction.
    - `00_dimuon_macro_forEM_mc.cxx`: Monte Carlo analysis for efficiency/acceptance.
2. **Step 01 (Histogramming)**: 
    - `01_Making1DmassfromHnSparse.cxx`: Extracts 1D/2D distributions from `THnSparse`.
3. **Step 02 (Preprocessing & Background)**:
    - `02_LikeSignMethod.cxx`: Combinatorial background estimation.
    - `02_CalAcceptance_Efficiency.cxx`: Calculates Acceptance, Efficiency, and Acceptance $\times$ Efficiency (1D/2D).
4. **Step 03 (Signal Fitting)**:
    - `03_PeakFit_CrystalBall_pol4.cxx`: Crystal Ball with 4th-order polynomial background.
5. **Step 04 (Yield Calculation)**:
    - `04_YieldCalcuration_*.cxx`: Calculates raw yields.
6. **Step 05 (Correction & Cross Section)**:
    - `05_correction.cxx`: Applies Acceptance $\times$ Efficiency and Luminosity corrections to calculate the production cross section.

## Build Instructions

To compile the analysis framework, ensure that ROOT is installed.

### 1. Standard Analysis (Full Chain)
```bash
g++ src/00_dimuon_macro_forEM.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4.cxx \
    src/05_correction.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_analysis
```

### 2. MC Efficiency Analysis
Includes Acceptance, Efficiency, and Acc $\times$ Eff calculations.
```bash
g++ src/00_dimuon_macro_forEM_mc.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_Check_mc_mass.cxx \
    src/02_CalAcceptance_Efficiency.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_analysis_mc
```

### 2-1. TTCA corrected-yield comparison

This executable reads `AnalysisResults_real.root` and `AnalysisResults_mc.root`.
It calculates MC acceptance × efficiency using
`Generated/sm/{Omega2ll,Phi2ll}/uls/hs`, extracts the data yields, and writes the
TTCA=true/false corrected-yield comparisons to `TTCA_YieldDoubleRatio.root`.
The MC and data intermediate ROOT files are saved in `mc/` and `data/`.
Run from a directory that does not already contain those outputs.

```bash
g++ -std=c++17 src/08_TTCA_YieldDoubleRatio.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_CalAcceptance_Efficiency.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall.cxx \
    src/04_YieldCalcuration_CrystalBall.cxx \
    -Iinclude $(root-config --cflags --libs) -o macros/run_ttca_yield_comparison

./macros/run_ttca_yield_comparison
```

#### Weighted TTCA production

Build from the repository root with the same `src` files as above. Use the
executable name `run_ttca_yield_production_weighted` or
`run_ttca_yield_production_weighted_error` to select the weighted comparison.

```bash
g++ -std=c++17 src/08_TTCA_YieldDoubleRatio.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_CalAcceptance_Efficiency.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall.cxx \
    src/04_YieldCalcuration_CrystalBall.cxx \
    -Iinclude $(root-config --cflags --libs) -o macros/run_ttca_yield_production_weighted
```

Run without arguments from the directory containing both input ROOT files.
The three Data TTCA inputs are projected concurrently with MC. This mode
produces mass and pT comparisons integrated over the input rapidity selection.
The unsuffixed, `_TTCAfalse`, and `_TTCAtrue_weight` directories are labelled
`TTCA=true`, `TTCA=false`, and `TTCA=true_weight`. Comparison canvases
overlay the three states and show the two ratios to `TTCA=true_weight`.
The corrected omega and phi yields use the matching MC acceptance times
efficiency. The same mass fits are used for the 1, 2, and 3 sigma windows.
The 3 sigma result stays in `omega/` and `phi/`. The 1 and 2 sigma results
are under `<meson>/mass_windows/1sigma/` and `<meson>/mass_windows/2sigma/`.
The output is `ttca_production_weighted/TTCA_YieldDoubleRatio.root`.

For the 2023 production with `dimuon_falseTTCA` and `Norm_N_TTCA` directory
names, build a separate executable with the same analysis sources:

```bash
g++ -std=c++17 src/08_TTCA_YieldDoubleRatio.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_CalAcceptance_Efficiency.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall.cxx \
    src/04_YieldCalcuration_CrystalBall.cxx \
    -Iinclude $(root-config --cflags --libs) -o macros/run_ttca_yield_production_weighted_2023
```

Run `../DimuonAnalysis/macros/run_ttca_yield_production_weighted_2023` without
arguments from the directory containing the 2023 `AnalysisResults_real.root`
and `AnalysisResults_mc.root`. The `_Norm_N_TTCA` directories are used as the
baseline for both TTCA state ratios. Results are written to
`ttca_production_weighted_2023_rebinned/TTCA_YieldDoubleRatio.root`.
The differential pT edges are 0.3, 0.5, 1, 2, 3, 4, 5, 6, 8, and 10 GeV/c;
the separate inclusive range remains 0.3–10 GeV/c.

### 2-2. TTCA comparison by DCA cut

Build the standalone executable from the repository root, then run it from the
directory containing `AnalysisResults_real.root` and `AnalysisResults_mc.root`.

```bash
g++ -std=c++17 src/09_TTCA_DCA_Comparison.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_CalAcceptance_Efficiency.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall.cxx \
    src/04_YieldCalcuration_CrystalBall.cxx \
    -Iinclude $(root-config --cflags --libs) -o macros/run_ttca_dca_comparison

cd /Users/masahiro/alice/work/20261122_dimuon_dca
/Users/masahiro/alice/DimuonAnalysis/macros/run_ttca_dca_comparison
```

The inclusive dimuon pT range is [0, 10) GeV/c. Below 1 GeV/c the bin
edges are 0, 0.3, 0.5, 0.7, and 1.0 GeV/c. The executable pairs Real
`single_muon_dca_1` with MC `single_muon_dca_10` for each TTCA state.
Canvas annotations use the confirmed pp 13.6 TeV, MFT-MCH-MID production
selection, including the single-muon pT threshold of 0.3 GeV/c.

The output is `ttca_dca_comparison/TTCA_DCA_Comparison.root`. For every complete
cut match it contains Real SEPM, LikeSignSig, LikeSignBG and Rfactor overlays
for the inclusive range and every fitted pT bin, plus the raw and corrected
omega and phi pT spectra, MC counts, acceptance times efficiency, and Real fit
statuses. Each comparison canvas includes a TTCA=true / TTCA=false ratio
panel, and the ratio is stored as `ttca_true_over_false`. Ratios use common
bins with a nonzero denominator. Ratio errors are propagated as independent.
Real mass overlays except Rfactor are normalized by selected events.
Corrected spectra divide the fitted raw bin counts by selected events, bin
width, and the matching MC acceptance times efficiency. Intermediate projection,
like-sign, fit, and yield files are stored in the same output directory.
The executable requires a fresh output directory.

For each reconstructed MC spectrum, fit the truth-matched mass histogram
with a Crystal Ball function in each pT bin. Reconstructed counts are summed
over the mass bins containing the endpoints of the fitted mean +/- 3 sigma
and all bins between them. The generated counts use the full regular mass
range. The mc_peak_fit directories store mass histograms, fit results, and
canvases. Failed MC fits are omitted from the corrected spectrum; the
inclusive DCA point requires accepted MC fits in every pT bin.

For each cut and TTCA state, mc_acceptance_efficiency stores separate pT
canvases and graphs for acceptance, efficiency, and their product, with
omega and phi overlaid. These use Generated/VM/All and Generated/VM/Acc
for the generated and accepted samples. The corrected yields retain their
Generated/sm denominator.

The correlated_mass_dca and sepm_mass_dca directories overlay the
event-normalized LikeSignSig and SEPM mass spectra, respectively, for the
single-muon DCA cuts and the no-DCA-cut baseline. Canvases are grouped by
TTCA state and saved for the inclusive pT range and each individual pT bin.

The inclusive_pt_dca directory contains omega and phi comparisons of the
inclusive corrected yield per event versus the DCA cut, with TTCA=true /
TTCA=false below each overlay. The single-muon DCA upper limits are 0.05,
0.10, 0.20, 0.40, 0.60, 0.80, and 1.00 cm. The baseline is excluded.
The inclusive mass-fit yield is divided by selected events and the ratio of
the summed MC reconstructed and generated counts over [0, 10) GeV/c.
The inclusive fit uses the multiple tail-seed trials. The DCA scan includes
accepted, consistent fits and stores status, acceptance, and agreement
diagnostics for every cut and TTCA state.

### 3. Production Cross Section (Independent Compilation)
If you need to compile only the production cross section part, the MFT
analysis uses the same `0.3-10.0 GeV/c` inclusive range and differential pT
binning as the no-MFT analysis:
```bash
g++ src/00_dimuon_macro_forEM_production.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4.cxx \
    src/05_correction.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_production
```

### 3-1. Production analysis without MFT
This variant uses `0.030 GeV/c^2` as the initial Crystal Ball mass width for
both omega and phi. The dimuon transverse-momentum bins start at `0.3 GeV/c`,
and rapidity slices are restricted to `-4.0 < y < -2.5`. Rapidity slicing uses
the native input-histogram bin edges, which should therefore contain `-4.0`
and `-2.5`. Output files use the `_noMFT` suffix so that the standard results
are not overwritten. Standalone PNG/PDF export is disabled; plots and
numerical objects are stored only in the ROOT output files.

The no-MFT yield file keeps the raw-yield graphs used by the correction step
and additionally stores `omega_yield_per_event_ptspectrum`,
`phi_yield_per_event_ptspectrum`, `omega_yield_per_event_rapidity`, and
`phi_yield_per_event_rapidity`. These graphs contain `yield / N_events`; their
errors are the raw-yield statistical errors divided by the same event count.
They are not divided by the transverse-momentum or rapidity bin width, and no
event-count uncertainty is included. S/B and significance remain unchanged.
```bash
g++ src/00_dimuon_macro_forEM_production_noMFT.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4_noMFT.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4_noMFT.cxx \
    src/05_correction.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_production_noMFT
```

Run it with:
```bash
./macros/run_production_noMFT
```

### 3-1-1. Production analysis with 1 GeV/c pT bins
This variant uses the differential pT-bin edges
`[0.3, 1.0, 2.0, ..., 10.0] GeV/c` and the inclusive range
`0.3-10.0 GeV/c`. Mass spectra are rebinned to exactly `25 MeV/c^2`; the
program stops before producing outputs if that width is incompatible with the
input mass axis. ROOT output filenames use the `_pt1GeV` suffix so that the
standard production results are not overwritten. Standalone PNG/PDF export is
disabled; the canvases are retained in the ROOT output files.

```bash
g++ src/00_dimuon_macro_forEM_production_pt1GeV.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4.cxx \
    src/05_correction.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_production_pt1GeV
```

Run it with:

```bash
./macros/run_production_pt1GeV
```

### 3-2. Production Cross Section Gauss and exp(Independent Compilation)
If you need to compile only the production cross section part:
```bash
g++ src/00_dimuon_macro_forEM_production_gauss_exp.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_Gauss.cxx \
    src/04_YieldCalcuration_Gauss.cxx \
    src/05_correction.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_production_gauss_exp
```

### 3-3. Production Cross Section CrystalBall and exp(Independent Compilation)
If you need to compile only the production cross section part:
```bash
g++ src/00_dimuon_macro_forEM_production_CB_exp.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall.cxx \
    src/04_YieldCalcuration_CrystalBall.cxx \
    src/05_correction.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_production_cb_exp
```

### 3-3a. Per-event corrected yield from Crystal Ball integrals

Build from the repository root with the ROOT environment active.

```bash
g++ -std=c++17 -O2 \
    src/00_dimuon_macro_forEM_production_CB_integral.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx src/02_CalAcceptance_Efficiency.cxx \
    macros/PeakFit_CrystalBall_IntegralYield.C macros/PlotCorrectedYieldTTCA.C \
    -Iinclude $(root-config --cflags --libs) -o macros/run_production_cb_integral
```

Run the built `macros/run_production_cb_integral` or its shell wrapper
`macros/run_production_cb_integral.sh` using the repository path from the directory
containing `AnalysisResults_real.root` and `AnalysisResults_mc.root`.
The executable produces the TTCA comparison after saving the corrected yields.
The new output directory
`corrected_yield_cb_integral_native_mass_bins` contains
`CorrectedYield_CB_Integral.root` and
`CorrectedYield_CB_Integral_TTCA_PtBinWidth.root`.

The same sources support the 2026 selection names `dimuon_TTCAfalse` and
`dimuon_TTCAtrue_weight` and their matching `dimuon-mc_` directories. To keep a
separate 2026 executable, use `run_production_cb_integral_2026` as the build output
name and run it from the directory containing the 2026 inputs.

To compare with the tail exponent `n` fixed to reconstructed MC, add
`-DDIMUON_CB_FIX_N_FROM_MC` to the build command and use a separate binary name.
The executable fits each particle, pT bin and TTCA selection separately in MC,
then fixes only `n` in the data fit. Results go to
`corrected_yield_cb_integral_mc_fixed_n`. The peak-fit file contains MC fit
results and `n`, `nError` and `nAtLimit` under `mcTailFit/Omega` and
`mcTailFit/Phi` for accepted MC fits. Data yield errors are conditional on
fixed `n`.

Use `-DDIMUON_CB_FIX_N_ALPHA_FROM_MC` instead to fix both `n` and `alpha` to
that MC fit. This mode rebins the data and MC mass spectra by a factor of two
and writes to `corrected_yield_cb_integral_mc_fixed_n_alpha_rebin2`. The data
yield errors are conditional on both fixed tail parameters.

The pT bin edges are 0, 0.3, 0.5, 0.7, 1, 2, 3, 4, 6, 8, and 10 GeV/c.
The free-tail and fixed-`n` modes use the original mass binning in every pT bin.

The data fit uses a quadratic residual background for pT bins with an upper
edge at or below 0.75 GeV/c and an exponential above that boundary. Both
signals are integrated over 0.60–1.20 GeV/c². The MC efficiency numerator
counts truth-matched reconstructed pairs in the same mass interval, whose
endpoints must match the MC mass-bin edges. The denominator is the existing
`Generated_All` count. The final file contains `corrected_yield_per_bin` and
`corrected_yield_density` under each selection and particle. Both use the
selection's event count from `Event/after/hZvtx` entries. The density also
divides by the pT bin width. The error bars combine the data-fit and MC
acceptance-efficiency statistical uncertainties, with the event count fixed.

### 3-4. CrystalBall Fit with pol4 for pT < 0.5 and exp for pT >= 0.5
This command compiles the fit chain where the CrystalBall signal parameters, including `n`, are fitted with a `pol4` background for `pT < 0.5 GeV/c` and an exponential background for `pT >= 0.5 GeV/c`.
```bash
g++ src/00_dimuon_macro_forEM_ptlt05_pol4.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4_ptlt05.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4_ptlt05.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_analysis_lowpt_pol4_highpt_exp
```

### 3-5. CrystalBall Fit with `-4.0 < eta/y < -2.5` Plot Labels
This command compiles the same fit chain as section 3-4, while using `-4.0 < #eta_{#mu} < -2.5` and `-4.0 < y_{#mu#mu} < -2.5` in the plot labels.
```bash
g++ src/00_dimuon_macro_forEM_ptlt05_pol4_eta4.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4_ptlt05.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4_ptlt05.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_analysis_ptlt05_pol4_eta4
```

### 3-6. O-O Workflow with ptlt05 Fit Chain
This command compiles the O-O workflow with the same fit chain as `00_dimuon_macro_forEM_ptlt05_pol4.cxx`, while using the O-O collision label in the plots.
```bash
g++ src/00_dimuon_macro_forEM_ptlt05_pol4_OO.cxx \
    src/01_Making1DmassfromHnSparse.cxx \
    src/02_LikeSignMethod.cxx \
    src/03_PeakFit_CrystalBall_pol4_ptlt05.cxx \
    src/04_YieldCalcuration_CrystalBall_pol4_ptlt05.cxx \
    -Iinclude `root-config --cflags --libs` -o macros/run_analysis_ptlt05_pol4_OO
```


## How to Run

1. **Calculate Acceptance & Efficiency**:
   ```bash
   ./macros/run_analysis_mc
   ```
   This generates `AcceptanceEfficiency.root` containing `Omega/AccEff_Omega_Pt`, etc.

2. **Calculate Production Cross Section**:
   Ensure `AcceptanceEfficiency.root` is available (as `acceptance_weight.root` or updated in the code).
   ```bash
   ./macros/run_analysis
   ```

## Features
- **Acc x Eff Correction**: Separate calculation of Acceptance (Acc/Gen) and Efficiency (Reco/Acc).
- **Production Cross Section**: Automated calculation using corrected yields and luminosity.
- **2D Maps**: Support for 2D ($p_T, y$) acceptance and efficiency maps.

## Dependencies
- ROOT (CERN) 6.xx
- C++11 or higher
