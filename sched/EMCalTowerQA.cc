// ------------------------------------------------------------------------
//
// ROOT macro for determining bad runs/towers in a dataset
// This file takes an input data format from RCF computing analysis, see
//      https://github.com/rhamilton9/STAR_analysis_template/tree/main
// for details on the procedures for extracting relevant data.
// The resulting data is used to classify bad EMCal towers and runs in the dataset.
//
// Made by R. Hamilton Sep. 3rd, 2026.
// The methodology implemented here has been developed by a number of authors, including
//  -> Saehanseul Oh, https://rhig.physics.yale.edu/Theses/Oh_Thesis.pdf
//  -> Ondřej Lomický, https://drupal.star.bnl.gov/STAR/blog/lomicond/Bad-tower-map-AuAu200production2016
// EMCal QA analysis for the Isobar dataset was done in collaboration with
//  -> Ondřej Walz, https://indico.bnl.gov/event/35362/contributions/134072/attachments/74442/127119/BEMC%20Bad%20Tower%20QA%20%E2%80%93%20Isobars%202018.pdf
// No GenAI tools were used in the making of this file!
//
// Changelog:
//   - Sep. 03, 2026 : Created EMCalTowerQA
//
// ------------------------------------------------------------------------


#include "../utils/root_draw_tools.h"

// Global objects
//const ULong64_t ntotal = 6952734953; // All events
const ULong64_t ntotal = 5132856235; // Minbias
ULong64_t nevent_total;
TLine* setline[3];
TLegend* legend_siglevels;

// Options : P22ia, P20ic
// test sets : S20ic, T22ia (small samples)
char production[30] = "P20ic";


// Controls on output
bool print_run_information = false;
bool print_run_level_plots = false;
bool print_tower_level_plots = false;

// Controls on bad tower declaration
const bool use_transverse_energy_for_sigmaE_declaration = true;
const double threshold_dead_tower = 0.02; // 2% threshold to declare dead
const double threshold_hot_tower = 0.40; // 40% threshold to declare hot
const double threshold_badness_bad_tower = 0.2; // Badness above which to declare bad tower
const double upscale_edge_tower = 1./0.67; // Factor to raise edge eta towers to make them comparable
const int nbad_to_declare_bad = 2;

// Controls on bad run declaration
const int threshold_dead_towers = 260;
const int threshold_hot_towers = 3;
const int threshold_3sig_towers = 55;
const int threshold_Esig_towers = 40;


// Choose a mode for flagging bad runs/towers from rate/energy
// -> 3sigma will exclude towers outside a range +/- 3sigma
// -> quantiles will exclude the first and last 0.135%
#define badfiretowers_3sigma
//#define badfiretowers_percentiles

#ifdef badfiretowers_3sigma

#elifdef badfiretowers_percentiles

#endif


// Forward declare helper methods

inline void drawSummaryText(ULong64_t nevent);

inline void drawBadTowers(std::vector<int>& bad_towers_3sig,
                          std::vector<int>& bad_towers_hot,
                          double startpos_x = 0.55,
                          double startpos_y = 0.85,
                          double text_size = 0.034);

inline void drawSigmaLinesWithLegend(double x1, double y1,
                                     double x2, double y2,
                                     double rho, double sig,
                                     bool is_vertical = true);

// For event count histograms where final bin stores number of events
double getMeanExcludingLastBin(TH1D* hist);

double getStdDevExcludingLastBin(TH1D* hist, double mean = std::nan("0"));

void writeBadTowers(const char* outfile_name,
                    std::vector<int>& bad_towers_dead,
                    std::vector<int>& bad_towers_hot,
                    std::vector<int>& bad_towers_Esig,
                    std::vector<int>& bad_towers_sig,
                    int nsigma = 3,
                    bool soft_ID = false);

void writeBadRuns(const char* outfile_name,
                  std::vector<TString>& bad_energy_runs);







// Run EMCal tower QA analysis for a given firing threshold
void EMCalTowerQA(double threshold = 0.20, bool zvertex = true) {
  
  // *----------------------- Stat directories
  
  // Check if the output plot directory structure exists for this modifier, and create it if not
  char base_directory[50];
  char z_vertex_dirstring[2][20] = {"","_zvertex"};
  snprintf(base_directory, 50, "plots/%s_%.2fGeV%s", production, threshold, z_vertex_dirstring[zvertex]);
  
  const int n_subdirectories = 7;
  char list_subdirectories[n_subdirectories][30] = {
    "badness", "ByRun", "ByTower", "projection", "indexed", "histograms", "summary"
  };
  
  // stat main directory
  struct stat metadata;
  if (stat(base_directory, &metadata) != 0) { // no base directory for this modifier!
    std::filesystem::create_directory(base_directory);
    std::cout << "Created base directory \033[32m" << base_directory << "\033[39m." << std::endl;
  }
  
  // stat subdirectories
  for (int i_dir = 0; i_dir < n_subdirectories; ++i_dir) {
    char c_directory[100];
    snprintf(c_directory, 100, "%s/%s", base_directory, list_subdirectories[i_dir]);
    if (stat(c_directory, &metadata) != 0) std::filesystem::create_directory(c_directory);
  }// End of directory loop
  
  
  // *----------------------- Set up for drawing
  
  // Set up TCanvas
  TCanvas* canvas = new TCanvas();
  canvas->SetCanvasSize(600, 400);
  gStyle->SetOptStat(0);
  gPad->SetTicks(1,1);
  gPad->SetRightMargin(0.03);
  
  
  TCanvas* canvas2D = new TCanvas();
  canvas2D->SetCanvasSize(8000, 4000);
  gPad->SetTicks(1,1);
  canvas2D->SetRightMargin(0.17);
  
  
  TCanvas* canvas_quad = new TCanvas();
  canvas_quad->SetCanvasSize(600, 400);
  canvas_quad->Divide(2,2);
  for (int i = 0; i < 4; ++i) {
    canvas_quad->cd(i + 1);
    gPad->SetTicks(1,1);
  }
  
  // Set up TLine for average, +/- 3sigma, +/- 5sigma
  setline[0] = new TLine();
  setline[0]->SetLineColor(kBlack);
  setline[1] = new TLine();
  setline[1]->SetLineStyle(7);
  setline[1]->SetLineColor(kGray+2);
  setline[2] = new TLine();
  setline[2]->SetLineStyle(3);
  setline[2]->SetLineColor(kGray+1);
  
  // *----------------------- Set up file I/O
  
  
  // Get the index->position map from a separate file
  // This is because the map from the local file often behaves weridly
  // for large job submissions
  TH2D* index_map = new TH2D("hEMCalIndexMap_local", "Tower Index Map [not soft ID];#phi [Rad];#eta [Rad]",
                             120, -TMath::Pi(), TMath::Pi(),
                             40, -1.0, 1.0);
  TFile* mapfile = new TFile("data.nosync/map_file.root");
  TH2D* index_map_get = mapfile->Get<TH2D>("hEMCalIndexMap");
  for (int i_phi = 1; i_phi <= 120; ++i_phi)
    for (int i_eta = 1; i_eta <= 40; ++i_eta) {
      index_map->SetBinContent(i_phi, i_eta, index_map_get->GetBinContent(i_phi, i_eta));
  }mapfile->Close();
  
  // Print a copy to check the binning is correct
  canvas2D->cd();
  canvas2D->SetRightMargin(0.03);
  index_map->SetMarkerSize(0.3);
  index_map->SetMarkerColor(kRed);
  index_map->Draw("col text0");
  canvas2D->SaveAs("plots/index_map.pdf");
  canvas2D->SetRightMargin(0.17);
  
  
  
  // Open the data file
  char filename[100];
  char zvertex_mode[2][10] = {"","_zvertex"};
  snprintf(filename, 100, "data.nosync/EMCalTowerQA_%.2fThresh_%s%s.root",threshold, production, zvertex_mode[zvertex]);
  
  // Read in the file as a root file
  std::cout << "Attempting to open file \033[32m" << filename << "\033[39m..." << std::endl;
  TFile* infile = new TFile(filename, "READ");
  if (infile->IsZombie()) {
    std::cout << "\033[31mError\033[39m in <EMCalTowerQA>: Failed to open root file {";
    std::cout << "\033[31m" << filename << "\033[39m}." << std::endl;
    return;
  }std::cout << "File found. Proceeding to plot root files..." << std::endl;
  
  // Get the event count from the file
  // Bin contents:
  //   1 : All events read
  //   2 : Total minbias events
  //   3 : Events where one tower fires above the threshold
  nevent_total = infile->Get<TH1D>("hEventCount")->GetBinContent(2);
  int nevent_fire = infile->Get<TH1D>("hEventCount")->GetBinContent(3);
  
  
  // List of total fires for each tower
  TH1D* total_fires_per_tower = infile->Get<TH1D>("hTowerFireCount");
  
  
  
  // *----------------------- Initialize histograms
  
  // Indexed arrays to show all the towers in a row
  
  // Raw energy
  TH1D* indexed_energy_average[3];
  indexed_energy_average[0] = new TH1D("iEnergyAverage",
                                       ";Tower index;Avg. Raw Energy / Event [GeV]",
                                       4800, 0, 4800);
  indexed_energy_average[1] = new TH1D("iEnergyAverage3Sigma",
                                       ";Tower index;Avg. Raw Energy / Event [GeV]",
                                       4800, 0, 4800);
  indexed_energy_average[2] = new TH1D("iEnergyAverage5Sigma",
                                       ";Tower index;Avg. Raw Energy / Event [GeV]",
                                       4800, 0, 4800);
  // Fires only for hits above a threshold
  TH1D* indexed_frequency_total[3];
  indexed_frequency_total[0] = new TH1D("iFireTotal",
                                        Form(";Tower index;Frequency to Fire Above %.2fGeV in Any Event [%%]",threshold),
                                        4800, 0, 4800);
  indexed_frequency_total[1] = new TH1D("iFireTotal3Sigma",
                                        Form(";Tower index;Frequency to Fire Above %.2fGeV in Any Event [%%]",threshold),
                                        4800, 0, 4800);
  indexed_frequency_total[2] = new TH1D("iFireTotal5Sigma",
                                        Form(";Tower index;Frequency to Fire Above %.2fGeV in Any Event [%%]",threshold),
                                        4800, 0, 4800);
  
  // Energy in those fired hits
  TH1D* indexed_energy_whenfire[3];
  indexed_energy_whenfire[0] = new TH1D("iEnergyWhenfire",
                                        Form(";Tower index;Avg. Energy per Fire Above Threshold %.2fGeV [GeV]",threshold),
                                        4800, 0, 4800);
  indexed_energy_whenfire[1] = new TH1D("iEnergyWhenfire3Sigma",
                                        Form(";Tower index;Avg. Energy per Fire Above Threshold %.2fGeV [GeV]",threshold),
                                        4800, 0, 4800);
  indexed_energy_whenfire[2] = new TH1D("iEnergyWhenfire5Sigma",
                                        Form(";Tower index;Avg. Energy per Fire Above Threshold %.2fGeV [GeV]",threshold),
                                        4800, 0, 4800);
  
  // Set colors for indexed plots
  int colors[5] = {kBlack, kOrange + 2, kRed + 2, kAzure - 1, kGreen + 2};
  int markers[5] = {1, 33, 47, 7, 5};
  for (int i = 0; i < 3; ++i) {
    indexed_energy_average[i]->SetLineColor(colors[i]);
    indexed_energy_average[i]->SetMarkerColor(colors[i]);
    indexed_energy_average[i]->SetMarkerStyle(markers[i]);
    
    indexed_energy_whenfire[i]->SetLineColor(colors[i]);
    indexed_energy_whenfire[i]->SetMarkerColor(colors[i]);
    indexed_energy_whenfire[i]->SetMarkerStyle(markers[i]);
  }
  
  
  // Histograms to show projections onto the y-axis
  char energymode_tex[2][10] = {"","_{T}"};
  TH1D* hist_energy_average     = new TH1D("hEnergyAverage",
                                           ";Avg. Raw Energy / Event [GeV];Tower Count",
                                           100, -0.5, 2.4);
  TH1D* hist_energy_whenfire    = new TH1D("hEnergyWhenfire",
                                           Form(";Avg. Energy E%s Above Threshold %.2fGeV / Event [GeV];Tower Count",
                                                energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                threshold),
                                           300, 0, 5.0);
  TH1D* hist_energy_whenfire_byrun[2];
  hist_energy_whenfire_byrun[0]  = new TH1D("hEnergyWhenfire_ByRun",
                                               Form(";#Sigma E%s^{%.2f hit} / #LT N^{hits} #GT;Tower*Run Counts",
                                                    energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                    threshold),
                                               300, 0, 5.0);
  hist_energy_whenfire_byrun[1]  = new TH1D("hEnergyWhenfire_ByGoodRun",
                                               Form(";#Sigma E%s^{%.2f hit} / #LT N^{hits} #GT;Tower*(Good Run) Counts",
                                                    energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                    threshold),
                                               300, 0, 5.0);
  TH1D* hist_energy_badtower_byrun[2];
  hist_energy_badtower_byrun[0]  = new TH1D("hEnergyHotTower_ByRun",
                                               Form(";#Sigma E%s^{%.2f hit} / #LT N^{hits} #GT;Tower*Run Counts",
                                                    energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                    threshold),
                                               300, 0, 5.0);
  hist_energy_badtower_byrun[1]  = new TH1D("hEnergyHotTower_ByGoodRun",
                                               Form(";#Sigma E%s^{%.2f hit} / #LT N^{hits} #GT;Tower*(Good Run) Counts",
                                                    energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                    threshold),
                                               300, 0, 5.0);
  TH1D* hist_energy_goodtower_byrun[2];
  hist_energy_goodtower_byrun[0]  = new TH1D("hEnergyGoodTower_ByRun",
                                                Form(";#Sigma E%s^{%.2f hit} / #LT N^{hits} #GT;Tower*Run Counts",
                                                     energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                     threshold),
                                                300, 0, 5.0);
  hist_energy_goodtower_byrun[1]  = new TH1D("hEnergyGoodTower_ByGoodRun",
                                                Form(";#Sigma E%s^{%.2f hit} / #LT N^{hits} #GT;Tower*(Good Run) Counts",
                                                     energymode_tex[use_transverse_energy_for_sigmaE_declaration],
                                                     threshold),
                                                300, 0, 5.0);
  hist_energy_badtower_byrun[0]->SetLineColor(kRed + 2);
  hist_energy_badtower_byrun[0]->SetMarkerColor(kRed + 2);
  hist_energy_goodtower_byrun[0]->SetLineColor(kGreen + 2);
  hist_energy_goodtower_byrun[0]->SetMarkerColor(kGreen + 2);
  hist_energy_badtower_byrun[1]->SetLineColor(kRed + 2);
  hist_energy_badtower_byrun[1]->SetMarkerColor(kRed + 2);
  hist_energy_goodtower_byrun[1]->SetLineColor(kGreen + 2);
  hist_energy_goodtower_byrun[1]->SetMarkerColor(kGreen + 2);
  
  
  
  // *----------------------- Draw some event level distributions, if they exist in the file
  
  canvas->cd();
  TH1D* hist_nevent = infile->Get<TH1D>("hEventCount");
  hist_nevent->Draw("hist");
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/summary/histEventLevelsCut.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  TH1D* hist_z_vertex = infile->Get<TH1D>("hVertexZHist");
  if (hist_z_vertex) {
    canvas->cd();
    hist_z_vertex->Draw("hist");
    
    canvas->SaveAs(Form("plots/%s_%.2fGeV%s/summary/histEventVz.pdf",production,threshold,zvertex_mode[zvertex]));
  }
  
  
  // *----------------------- Raw Energy ::  Tabulate the total energy and firing frequency among all runs processed
  
  // Raw EMCal tower energy
  TH2D* map_energy_raw = infile->Get<TH2D>("hEMCalRawEnergy");
  TH1D* map_energy_raw_rapidity = new TH1D("hEMCalRawEnergyEta",
                                           ";Pseudorapidity #eta [rad];Avg. Raw Energy per Tower in Row",
                                           40, -1, 1);
  
  // Rescale edge towers due to reduced rapidity extent
  // These towers are physically shorter than necessary to reach 0.05 units of rapidity,
  // which is the main reason these towers have much lower overall firing rate/energy
  for (int f = 1; f <= 120; ++f) {
    map_energy_raw->SetBinContent(f,  1, upscale_edge_tower * map_energy_raw->GetBinContent(f,  1));
    map_energy_raw->SetBinContent(f, 40, upscale_edge_tower * map_energy_raw->GetBinContent(f, 40));
  }
  
  // Tabulate histograms of towers to get mean, sigma
  for (int binX = 1; binX <= map_energy_raw->GetXaxis()->GetNbins(); ++binX) {
    for (int binY = 1; binY <= map_energy_raw->GetYaxis()->GetNbins(); ++binY) {
      // indexed arrays
      int tower_index = index_map->GetBinContent(binX, binY);
      indexed_energy_average[0]->SetBinContent(tower_index + 1,
                                               map_energy_raw->GetBinContent(binX, binY) / nevent_total);
      indexed_energy_average[1]->SetBinContent(tower_index + 1, -999);
      indexed_energy_average[2]->SetBinContent(tower_index + 1, -999);
      
      // Rapidity projection
      map_energy_raw_rapidity->Fill(map_energy_raw->GetYaxis()->GetBinCenter(binY),
                                    map_energy_raw->GetBinContent(binX, binY) / (nevent_total * 120));
      
      // Histograms for mean/sigma calculation and display
      hist_energy_average->Fill(map_energy_raw->GetBinContent(binX, binY) / nevent_total);
    }
  }// End of energy hist fill
  
  // Get statsitical info
  double rho_raw = hist_energy_average->GetMean();
  double sig_raw = hist_energy_average->GetStdDev();
  
  // Mark bad towers to 3, 5 sigma
  std::vector<int> bad_towers_3sig_raw;
  std::vector<int> bad_towers_5sig_raw;
  for (int i_tow = 0; i_tow < 4800; ++i_tow) {
    double deviation = std::abs(rho_raw - indexed_energy_average[0]->GetBinContent(i_tow + 1));
    if (deviation > 3*sig_raw) {
      bad_towers_3sig_raw.push_back(i_tow);
      if (deviation <= 5*sig_raw) {
        indexed_energy_average[1]->SetBinContent(i_tow + 1, indexed_energy_average[0]->GetBinContent(i_tow + 1));
      }
    } if (deviation > 5*sig_raw) {
      bad_towers_5sig_raw.push_back(i_tow);
      indexed_energy_average[2]->SetBinContent(i_tow + 1, indexed_energy_average[0]->GetBinContent(i_tow + 1));
    }
  }// End of bad tower marking
  
  
  // *----------------------- Data sortage format to display plots per tower over all runs
  
  std::vector<double>* mean_energy_pertower[4800];
  for (int t = 0; t < 4800; ++t) {
    mean_energy_pertower[t] = new std::vector<double>();
  }
  
  
  // *----------------------- Firing frequency :: Gather information from each run
  
  // Vector of frequency histograms for each run
  int crun = -1;
  std::vector<int>     run_nevent;
  std::vector<TString> run_IDs;
  
  std::vector<TH1D*>  run_freq_indexed;
  std::vector<TH1D*>  run_freq_hists;
  std::vector<double> run_freq_rho;
  std::vector<double> run_freq_sig;
  
  std::vector<TH1D*>  run_energy_indexed;
  std::vector<TH1D*>  run_energy_hists;
  std::vector<double> run_energy_rho;
  std::vector<double> run_energy_sig;
  
  std::vector<int> bad_towers_3sig;
  std::vector<int> bad_towers_Esig;
  std::vector<int> bad_towers_dead;
  std::vector<int> bad_towers_hot;
  std::vector<int> bad_towers_any;
  
  char switch_energy_mode[2][10] = {"Full","Trnv"};
  TH1D* temphist_classify[4];
  
  // Get list of keys from file
  TDirectoryFile* rundir = infile->Get<TDirectoryFile>("ByRun");
  TList* filekeys = rundir->GetListOfKeys();
  filekeys->Sort();
  TIter iter(filekeys);
  while (TKey* itemkey = (TKey*) iter.Next()) {
    // *--------- File IO
    
    // TDirectories are labeled by run ID
    if (std::strcmp(itemkey->GetClassName(), "TDirectoryFile") != 0) continue;
    
    run_IDs.push_back(itemkey->GetName());
    
    // Get the histograms for this run
    char histname[100];
    snprintf(histname, 100, "hTowerFireFreqRun%s",itemkey->GetName());
    run_freq_indexed.push_back(rundir->Get<TDirectoryFile>(itemkey->GetName())->Get<TH1D>(histname));
    
    snprintf(histname, 100, "hTowerFireEnergy%sRun%s",switch_energy_mode[use_transverse_energy_for_sigmaE_declaration], itemkey->GetName());
    run_energy_indexed.push_back(rundir->Get<TDirectoryFile>(itemkey->GetName())->Get<TH1D>(histname));
    
    // *--------- Rescale histograms by nHits, and also account for rapidity edge effects
    
    // Find the total number of events recorded for this run, stored in an extra bin of the histogram
    run_nevent.push_back(run_freq_indexed.back()->GetBinContent(4801));
    run_freq_indexed.back()->Scale(1./run_nevent.back());
    run_energy_indexed.back()->Scale(1./run_nevent.back());
    
    // Rescale edge towers due to reduced rapidity extent
    for (int f = 0; f < 120; ++f) {
      run_freq_indexed.back()->SetBinContent(40*f + 19 + 1, upscale_edge_tower * run_freq_indexed.back()->GetBinContent(40*f + 19 + 1));
      run_freq_indexed.back()->SetBinContent(40*f + 39 + 1, upscale_edge_tower * run_freq_indexed.back()->GetBinContent(40*f + 39 + 1));
      run_energy_indexed.back()->SetBinContent(40*f + 19 + 1, upscale_edge_tower * run_energy_indexed.back()->GetBinContent(40*f + 19 + 1));
      run_energy_indexed.back()->SetBinContent(40*f + 39 + 1, upscale_edge_tower * run_energy_indexed.back()->GetBinContent(40*f + 39 + 1));
    }
    
    
    // *--------- Set up local histograms
    
    // Set up histograms for displaying bad towers
    for (int i_hist = 0; i_hist < 4; ++i_hist) {
      temphist_classify[i_hist] = static_cast<TH1D*>(run_freq_indexed.back()->Clone());
      temphist_classify[i_hist]->Reset();
      temphist_classify[i_hist]->SetMarkerColor(colors[i_hist + 1]);
      temphist_classify[i_hist]->SetMarkerStyle(markers[i_hist + 1]);
      for (int i = 1; i <= temphist_classify[i_hist]->GetXaxis()->GetNbins(); ++i)
        temphist_classify[i_hist]->SetBinContent(i, -2);
    }// End of local hist setup
    
    
    // *--------- Get statistical information (mean, sigma)
    
    // Convert to histogram, enables excluding the event count bin #4801
    run_freq_hists.push_back(new TH1D(Form("hTowerFireFreqRun%sHist",itemkey->GetName()),
                                      ";Total Fires;Count of Towers",
                                      100, run_freq_indexed.back()->GetMinimum(), run_freq_indexed.back()->GetMaximum() + 0.01));
    for (int t = 0; t < 4800; ++t) run_freq_hists.back()->Fill(run_freq_indexed.back()->GetBinContent(t + 1));
    run_freq_rho.push_back(run_freq_hists.back()->GetMean());
    run_freq_sig.push_back(run_freq_hists.back()->GetStdDev());
    
    // Convert to histogram, enables excluding the event count bin #4801
    run_energy_hists.push_back(new TH1D(Form("hTowerFireEnergyRun%sHist",itemkey->GetName()),
                                        ";Total Fires;Count of Towers",
                                        100, -0.5, 10));
    for (int t = 0; t < 4800; ++t) {
      if (run_freq_indexed.back()->GetBinContent(t + 1) == 0) {
        mean_energy_pertower[t]->push_back(0);
        continue;
      }
      
      // Compute mean energy
      double mean_energy = (run_energy_indexed.back()->GetBinContent(t + 1) /
                            run_freq_indexed.back()->GetBinContent(t + 1) );
      
      // Fill relevant data structures
      run_energy_hists.back()->Fill(mean_energy);      // Histogram for this run
      hist_energy_whenfire_byrun[0]->Fill(mean_energy);   // Fill global histograms, too
      mean_energy_pertower[t]->push_back(mean_energy); // vector for later by-tower plotting
    }// End of tower loop
    run_energy_rho.push_back(run_energy_hists.back()->GetMean());
    run_energy_sig.push_back(run_energy_hists.back()->GetStdDev());
    
    if (print_run_information)
      std::cout << "E stat mean :: " << run_energy_rho.back() << ", sig :: " << run_energy_sig.back() << std::endl;
    
    
    // *--------- Label bad towers from firing rate (3sigma, hot, dead towers)
    
    // Mark bad towers to 3, 5 sigma
    std::vector<int> bad_towers_3sig_thisrun;
    std::vector<int> bad_towers_Esig_thisrun;
    std::vector<int> bad_towers_dead_thisrun;
    std::vector<int> bad_towers_hot_thisrun;
    std::vector<int> bad_towers_any_thisrun;
    for (int i_tow = 0; i_tow < 4800; ++i_tow) {
      bool bad = false;
      
      // Dead towers
      if (run_freq_indexed.back()->GetBinContent(i_tow + 1) < threshold_dead_tower) {
        bad_towers_dead_thisrun.push_back(i_tow);
        temphist_classify[2]->SetBinContent(i_tow + 1, run_freq_indexed.back()->GetBinContent(i_tow + 1));
        bad = true;
      }
      
      // Hot towers
      if (run_freq_indexed.back()->GetBinContent(i_tow + 1) > threshold_hot_tower) {
        bad_towers_hot_thisrun.push_back(i_tow);
        temphist_classify[1]->SetBinContent(i_tow + 1, run_freq_indexed.back()->GetBinContent(i_tow + 1));
        bad = true;
      }
      
      // 3sigma energy towers
      double deviation_energy = (run_energy_indexed.back()->GetBinContent(i_tow + 1) /
                                 run_freq_indexed.back()->GetBinContent(i_tow + 1)) - run_energy_rho.back();
      if (deviation_energy > 3*run_energy_sig.back()) {
        bad_towers_Esig_thisrun.push_back(i_tow);
        temphist_classify[3]->SetBinContent(i_tow + 1, run_freq_indexed.back()->GetBinContent(i_tow + 1));
        bad = true;
      }
      
      // 3sigma towers
      double deviation = run_freq_indexed.back()->GetBinContent(i_tow + 1) - run_freq_rho.back();
      if (deviation > 3*run_freq_sig.back()) {
        bad_towers_3sig_thisrun.push_back(i_tow);
        temphist_classify[0]->SetBinContent(i_tow + 1, run_freq_indexed.back()->GetBinContent(i_tow + 1));
        bad = true;
      }
      
      if (!bad) continue;
      bad_towers_any_thisrun.push_back(i_tow);
    }// End of bad tower marking
    
    
    // Record total bad towers for later plotting
    bad_towers_3sig.push_back(bad_towers_3sig_thisrun.size());
    bad_towers_Esig.push_back(bad_towers_Esig_thisrun.size());
    bad_towers_dead.push_back(bad_towers_dead_thisrun.size());
    bad_towers_hot.push_back(bad_towers_hot_thisrun.size());
    bad_towers_any.push_back(bad_towers_any_thisrun.size());
    
    
    // *--------- Plot the results visually for this run
    
    if (print_run_information) {
      std::cout << "Information for Run #\033[31m" << itemkey->GetName() << "\033[39m" << std::endl;
      std::cout << " -> \033[33m3 sigma rate\033[39m ::  \t" << bad_towers_3sig_thisrun.size() << std::endl;
      std::cout << " -> \033[32m3 sigma E";
      if (use_transverse_energy_for_sigmaE_declaration) std::cout << "_T";
      else                                              std::cout << "_tot";
      std::cout << "\033[39m ::  \t" << bad_towers_Esig_thisrun.size() << std::endl;
      std::cout << " -> \033[34mDead\033[39m (to " << 100*threshold_dead_tower << "%) ::  \t" << bad_towers_dead_thisrun.size() << std::endl;
      std::cout << " -> \033[31mHot\033[39m (to " << 100*threshold_hot_tower << "%) ::  \t" << bad_towers_hot_thisrun.size() << std::endl;
      std::cout << " -> Any criteria ::  \t" << bad_towers_any_thisrun.size() << std::endl;
    }
    
    if (print_run_level_plots) {
      // Plot this run's results
      canvas->cd();
      run_freq_indexed.back()->GetYaxis()->SetRangeUser(-0.2, 1.2);
      run_freq_indexed.back()->SetMarkerStyle(1);
      run_freq_indexed.back()->Draw("hist p");
      temphist_classify[0]->Draw("hist p same");
      temphist_classify[1]->Draw("hist p same");
      temphist_classify[2]->Draw("hist p same");
      temphist_classify[3]->Draw("hist p same");
      drawText(Form("Run #bf{%s}", itemkey->GetName()), 0.13, 0.60);
      drawText(Form("Threshold %.2f GeV", threshold), 0.13, 0.55);
      drawText(Form("Edge towers scaled by %.2f", upscale_edge_tower), 0.13, 0.50);
      drawSummaryText(run_nevent.back());
      drawSigmaLinesWithLegend(0.15, 0.65, 0.4, 0.85, run_freq_rho.back(),  run_freq_sig.back(), false);
      drawBadTowers(bad_towers_3sig_thisrun, bad_towers_hot_thisrun, 0.4, 0.93 - gPad->GetTopMargin());
      canvas->SaveAs(Form("plots/%s_%.2fGeV%s/ByRun/histFiringFreq%s_thresh%.2f.pdf",
                          production,threshold,zvertex_mode[zvertex],itemkey->GetName(),threshold));
    }
    
    // Clear memory
    for (int i_temphist = 0; i_temphist < sizeof(temphist_classify) / sizeof(TH1D*); ++i_temphist) delete temphist_classify[i_temphist];
  }// End of loop gathering run hists
  
  
  // Set up 2D hist to view all at once
  int nruns = 150;
  if (run_freq_indexed.size() < nruns) nruns = run_freq_indexed.size();
  double range_nsigma[2] = {100, 0};
  TH2D* run_freq_indexed_merged = new TH2D("iTowerFireFreqRunAll",
                                           Form(";Tower index;Run index;Deviation from Average Firing Rate (thresh %.2f) in Run [n#sigma]",threshold),
                                           4800, 0, 4800,
                                           nruns, 0, nruns);
  for (int i_hist = 0; i_hist < run_freq_indexed.size(); ++i_hist) {
    for (int i_tow = 0; i_tow < 4800; ++i_tow) {
      double dev = (run_freq_indexed[i_hist]->GetBinContent(i_tow + 1) - run_freq_rho[i_hist]) / run_freq_sig[i_hist];
      
      if (dev < range_nsigma[0]) range_nsigma[0] = dev;
      if (dev > range_nsigma[1]) range_nsigma[1] = dev;
      
      
      if (i_hist >= nruns) continue;
      
      run_freq_indexed_merged->SetBinContent(i_tow + 1, i_hist + 1, dev);
    }
  }// End of tower map
  
  
  
  // *----------------------- Add overall fire frequency data to 2D histograms
  
  // This was partly for a check on the rapidity dependence when we first saw something odd.
  // Not really necessary for QA.
  
  // Convert to a histogram since it is impractical to display the run information all at once
  TH2D* run_freq_hist_merged = new TH2D("hTowerFireFreqRunAll",
                                        Form(";Tower index;Deviation from Average Firing Rate (thresh %.2f) in Run [n#sigma];Tower-Run Counts",threshold),
                                        4800, 0, 4800,
                                        100, range_nsigma[0] - 0.2, range_nsigma[1] + 0.2);
  TH2D* run_freq_hist_merged_rap = new TH2D("hTowerFireFreqRunAllRap",
                                            Form(";Tower Pseudorapidity;Deviation from Average Firing Rate (thresh %.2f) in Run [n#sigma];Tower-Run Counts",threshold),
                                            40, -1, 1,
                                            100, range_nsigma[0] - 0.2, range_nsigma[1] + 0.2);
  for (int i_hist = 0; i_hist < run_freq_indexed.size(); ++i_hist) {
    for (int binX = 1; binX <= map_energy_raw->GetXaxis()->GetNbins(); ++binX) {
      for (int binY = 1; binY <= map_energy_raw->GetYaxis()->GetNbins(); ++binY) {
        int i_tow = index_map->GetBinContent(binX, binY);
        double dev = (run_freq_indexed[i_hist]->GetBinContent(i_tow + 1) - run_freq_rho[i_hist]) / run_freq_sig[i_hist];
        
        run_freq_hist_merged->Fill(i_tow, dev);
        
        // rapidity projection
        run_freq_hist_merged_rap->Fill(index_map->GetYaxis()->GetBinCenter(binY), dev);
      }
    }
  }// End of tower map
  
  // Tabulate rho, sigma of the overall distribution
  double rho_run = run_freq_hist_merged->GetMean(2);
  double sig_run = run_freq_hist_merged->GetStdDev(2);
  
  
  
  // *----------------------- Pass Energy :: Tabulate the total energy and firing frequency among only hits above the input threshold
  
  
  TH2D* map_energy_pass;
  if (use_transverse_energy_for_sigmaE_declaration) map_energy_pass = infile->Get<TH2D>("hEMCalPassEnergyT");
  else                                              map_energy_pass = infile->Get<TH2D>("hEMCalPassEnergyF");
  TH1D* map_energy_pass_rapidity = new TH1D("hEMCalPassEnergyEta",
                                            Form(";Pseudorapidity #eta [rad];Avg. Energy per Fire Above Threshold %.2f",threshold),
                                            40, -1, 1);
  // Count live towers in each rapidity bin
  int n_live_per_rapidity[40] = { 0 };
  for (int binX = 1; binX <= map_energy_raw->GetXaxis()->GetNbins(); ++binX) {
    for (int binY = 1; binY <= map_energy_raw->GetYaxis()->GetNbins(); ++binY) {
      if (map_energy_pass->GetBinContent(binX, binY) == 0) continue;
      ++n_live_per_rapidity[binY - 1];
    }
  }
  
  
  
  for (int binX = 1; binX <= map_energy_raw->GetXaxis()->GetNbins(); ++binX) {
    for (int binY = 1; binY <= map_energy_raw->GetYaxis()->GetNbins(); ++binY) {
      int i_tow = index_map->GetBinContent(binX, binY);
      
      double total_fires = total_fires_per_tower->GetBinContent(i_tow + 1);
      double total_pass_energy = map_energy_pass->GetBinContent(binX, binY);
      
      // indexed arrays
      if (total_fires != 0) {
        indexed_energy_whenfire[0]->SetBinContent(i_tow + 1, total_pass_energy / total_fires);
        
        // Rapidity projection
        map_energy_pass_rapidity->Fill(map_energy_pass->GetYaxis()->GetBinCenter(binY),
                                       total_pass_energy / (total_fires * n_live_per_rapidity[binY - 1]));
        
        // Histograms for key statistics
        hist_energy_whenfire->Fill(total_pass_energy / total_fires);
      }
      
      // Fill the 3sigma, 5sigma hists with flag values
      indexed_energy_whenfire[1]->SetBinContent(i_tow, -999);
      indexed_energy_whenfire[2]->SetBinContent(i_tow, -999);
    }
  }// End of energy hist fill
  
  // Get statsitical info
  double rho_pass = hist_energy_whenfire->GetMean();
  double sig_pass = hist_energy_whenfire->GetStdDev();
  
  // Mark bad towers to 3, 5 sigma
  std::vector<int> bad_towers_3sig_pass;
  std::vector<int> bad_towers_5sig_pass;
  for (int i_tow = 0; i_tow < 4800; ++i_tow) {
    int total_fires = total_fires_per_tower->GetBinContent(i_tow + 1);
    if (total_fires == 0) continue;
    
    double deviation = std::abs(rho_pass - indexed_energy_whenfire[0]->GetBinContent(i_tow + 1));
    
    // Check for number of sigmas
    if (deviation > 3*sig_pass) {
      bad_towers_3sig_pass.push_back(i_tow);
      if (deviation <= 5*sig_pass) {
        indexed_energy_whenfire[1]->SetBinContent(i_tow + 1, indexed_energy_whenfire[0]->GetBinContent(i_tow + 1));
      }
    } if (deviation > 5*sig_pass) {
      bad_towers_5sig_pass.push_back(i_tow);
      indexed_energy_whenfire[2]->SetBinContent(i_tow + 1, indexed_energy_whenfire[0]->GetBinContent(i_tow + 1));
    }
  }// End of bad tower marking
  
  
  // *----------------------- Bad run evaluation
  
  int ntotal_runs = bad_towers_3sig.size();
  double fill_alpha = 0.5;
  TH1D* count_towers_3sig_byrun = new TH1D("hCountTowers3sigmaNRun",
                                           ";Run index (not Run ID);Total 3#sigma_{rate} Towers",
                                           bad_towers_3sig.size(), 0, bad_towers_3sig.size());
  TH1D* count_towers_Esig_byrun = new TH1D("hCountTowers3sigmaERun",
                                           ";Run index (not Run ID);Total 3#sigma_{energy} Towers",
                                           bad_towers_Esig.size(), 0, bad_towers_Esig.size());
  TH1D* count_towers_dead_byrun = new TH1D("hCountTowersDeadRun",
                                           Form(";Run index (not Run ID);Total Dead (<%.1f%%) Towers", threshold_dead_tower*100),
                                           bad_towers_dead.size(), 0, bad_towers_dead.size());
  TH1D* count_towers_hot_byrun  = new TH1D("hCountTowersHotRun",
                                           Form(";Run index (not Run ID);Total Hot (>%.1f%%) Towers", threshold_hot_tower*100),
                                           bad_towers_hot.size(), 0, bad_towers_hot.size());
  
  // Histograms for visually displaying bad runs
  TH1D* count_towers_3sig_badrun = new TH1D("hCountTowers3sigmaBadNRun",
                                            ";Run index (not Run ID);Total 3#sigma_{rate} Towers",
                                            bad_towers_3sig.size(), 0, bad_towers_3sig.size());
  count_towers_3sig_badrun->SetLineColor(kRed+2);
  count_towers_3sig_badrun->SetFillColorAlpha(kRed+2, fill_alpha);
  TH1D* count_towers_Esig_badrun = new TH1D("hCountTowers3sigmaBadERun",
                                            ";Run index (not Run ID);Total 3#sigma_{energy} Towers",
                                            bad_towers_Esig.size(), 0, bad_towers_Esig.size());
  count_towers_Esig_badrun->SetLineColor(kRed+2);
  count_towers_Esig_badrun->SetFillColorAlpha(kRed+2, fill_alpha);
  TH1D* count_towers_dead_badrun = new TH1D("hCountTowersDeadBadRun",
                                            Form(";Run index (not Run ID);Total Dead (<%.1f%%) Towers", threshold_dead_tower*100),
                                            bad_towers_dead.size(), 0, bad_towers_dead.size());
  count_towers_dead_badrun->SetLineColor(kRed+2);
  count_towers_dead_badrun->SetFillColorAlpha(kRed+2, fill_alpha);
  TH1D* count_towers_hot_badrun  = new TH1D("hCountTowersHotBadRun",
                                            Form(";Run index (not Run ID);Total Hot (>%.1f%%) Towers", threshold_hot_tower*100),
                                            bad_towers_hot.size(), 0, bad_towers_hot.size());
  count_towers_hot_badrun->SetLineColor(kRed+2);
  count_towers_hot_badrun->SetFillColorAlpha(kRed+2, fill_alpha);
  
  std::vector<TString> bad_runs;
  std::vector<bool> is_bad_run;
  for (int i_run = 0; i_run < ntotal_runs; ++i_run) {
    
    count_towers_3sig_byrun->SetBinContent(i_run + 1, bad_towers_3sig[i_run]);
    count_towers_Esig_byrun->SetBinContent(i_run + 1, bad_towers_Esig[i_run]);
    count_towers_dead_byrun->SetBinContent(i_run + 1, bad_towers_dead[i_run]);
    count_towers_hot_byrun->SetBinContent(i_run + 1, bad_towers_hot[i_run]);
    
    bool bad_run = false;
    if (bad_towers_3sig[i_run] > threshold_3sig_towers) {
      count_towers_3sig_badrun->SetBinContent(i_run + 1, bad_towers_3sig[i_run]);
      bad_run = true;
    } if (bad_towers_Esig[i_run] > threshold_Esig_towers) {
      count_towers_Esig_badrun->SetBinContent(i_run + 1, bad_towers_Esig[i_run]);
      bad_run = true;
    } if (bad_towers_dead[i_run] > threshold_dead_towers) {
      count_towers_dead_badrun->SetBinContent(i_run + 1, bad_towers_dead[i_run]);
      bad_run = true;
    } if (bad_towers_hot[i_run] > threshold_hot_towers) {
      count_towers_hot_badrun->SetBinContent(i_run + 1, bad_towers_hot[i_run]);
      bad_run = true;
    }
    
    is_bad_run.push_back(bad_run);
    if (bad_run) bad_runs.push_back(run_IDs[i_run]);
    
  }// End of run assignment
  
  std::cout << "\n\033[31mBad runs\033[39m [" << bad_runs.size() << "] :: {";
  for (int r = 0; r < bad_runs.size(); ++r) {
    std::cout << bad_runs[r];
    if (r != bad_runs.size() - 1) std::cout << ", ";
  }std::cout << "}\n" << std::endl;
  
  
  
  // Draw plot of bad runs
  TLine* threshold_line = new TLine();
  Int_t color_thresh_lines = kRed - 2;
  threshold_line->SetLineColor(color_thresh_lines);
  threshold_line->SetLineStyle(2);
  
  canvas_quad->cd(1);
  count_towers_3sig_byrun->GetYaxis()->SetRangeUser(0, 120);
  count_towers_3sig_byrun->Draw("hist");
  count_towers_3sig_badrun->Draw("hist same");
  threshold_line->DrawLine(0, threshold_3sig_towers, ntotal_runs, threshold_3sig_towers);
  gPad->Update();
  double pos_line = gPad->GetBottomMargin() + ( 1 - gPad->GetTopMargin() - gPad->GetBottomMargin() ) / (gPad->GetUymax() - gPad->GetUymin()) * threshold_3sig_towers;
  drawText(Form("%.i", threshold_3sig_towers), 0.93, pos_line - 0.02, false, color_thresh_lines, 0.07);
  drawText("Bad runs by 3#sigma_{nhits} Towers", gPad->GetLeftMargin(), 1.04 - gPad->GetTopMargin(), false, kBlack, 0.05);
  
  canvas_quad->cd(2);
  count_towers_Esig_byrun->GetYaxis()->SetRangeUser(0, 100);
  count_towers_Esig_byrun->Draw("hist");
  count_towers_Esig_badrun->Draw("hist same");
  threshold_line->DrawLine(0, threshold_Esig_towers, ntotal_runs, threshold_Esig_towers);
  gPad->Update();
  pos_line = gPad->GetBottomMargin() + ( 1 - gPad->GetTopMargin() - gPad->GetBottomMargin() ) / (gPad->GetUymax() - gPad->GetUymin()) * threshold_Esig_towers;
  drawText(Form("%.i", threshold_Esig_towers), 0.93, pos_line - 0.02, false, color_thresh_lines, 0.07);
  drawText("Bad runs by 3#sigma_{E} Towers", gPad->GetLeftMargin(), 1.04 - gPad->GetTopMargin(), false, kBlack, 0.05);
  char energy_mode_string_tex[2][25] = {"Full E_{tot}", "Transverse E_{T}"};
  drawText(Form("Energy used is %s", energy_mode_string_tex[use_transverse_energy_for_sigmaE_declaration]), 1 - gPad->GetRightMargin(), 1.04 - gPad->GetTopMargin(), true, kBlack, 0.05);
  drawText(Form("Edge towers scaled by %.2f", upscale_edge_tower), 0.13, 0.80);
  
  canvas_quad->cd(3);
  count_towers_dead_byrun->GetYaxis()->SetRangeUser(0, 600);
  count_towers_dead_byrun->Draw("hist");
  count_towers_dead_badrun->Draw("hist same");
  threshold_line->DrawLine(0, threshold_dead_towers, ntotal_runs, threshold_dead_towers);
  gPad->Update();
  pos_line = gPad->GetBottomMargin() + ( 1 - gPad->GetTopMargin() - gPad->GetBottomMargin() ) / (gPad->GetUymax() - gPad->GetUymin()) * threshold_dead_towers;
  drawText(Form("%.i", threshold_dead_towers), 0.93, pos_line - 0.02, false, color_thresh_lines, 0.07);
  drawText("Bad runs by dead Towers", gPad->GetLeftMargin(), 1.04 - gPad->GetTopMargin(), false, kBlack, 0.05);
  
  
  canvas_quad->cd(4);
  count_towers_hot_byrun->GetYaxis()->SetRangeUser(0, 10);
  count_towers_hot_byrun->Draw("hist");
  count_towers_hot_badrun->Draw("hist same");
  threshold_line->DrawLine(0, threshold_hot_towers, ntotal_runs, threshold_hot_towers);
  gPad->Update();
  pos_line = gPad->GetBottomMargin() + ( 1 - gPad->GetTopMargin() - gPad->GetBottomMargin() ) / (gPad->GetUymax() - gPad->GetUymin()) * threshold_hot_towers;
  drawText(Form("%.i", threshold_hot_towers), 0.93, pos_line - 0.02, false, color_thresh_lines, 0.07);
  drawText("Bad runs by hot Towers", gPad->GetLeftMargin(), 1.04 - gPad->GetTopMargin(), false, kBlack, 0.05);
  
  canvas_quad->SaveAs(Form("plots/%s_%.2fGeV%s/summary/histCountBadTowers.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  // *----------------------- Overall bad run/tower map
  
  // Initialize histograms for storing run/tower badness information
  TH2D* map_bad_runs_towers = new TH2D("hMapBadRunsTowers",
                                       ";Run index (not Run ID);Tower ID;Is Bad?",
                                       ntotal_runs, 0, ntotal_runs,
                                       4800, 0, 4800);
  TH2D* map_badness_runs_towers = new TH2D("hMapBadnessRunsTowers",
                                           ";Run index (not Run ID);Tower ID;Badness (#events * #bad classifications) per run",
                                           ntotal_runs, 0, ntotal_runs,
                                           4800, 0, 4800);
  
  // Arrays to keep track of how the tower is bad
  int tower_nbad_dead[4800] = { 0 };
  int tower_nbad_hot[4800] = { 0 };
  int tower_nbad_3sig[4800] = { 0 };
  int tower_nbad_Esig[4800] = { 0 };
  
  
  
  // Array to keep track of total badness per good event
  double badness_per_good_event[4800] = { 0 };
  double total_good_events = 0;
  
  // Begin loop over runs
  for (int i_run = 0; i_run < ntotal_runs; ++i_run) {
    
    
    // Assign a full bad run
    if (is_bad_run[i_run]) {
      for (int i_tow = 0; i_tow < 4800; ++i_tow)
        map_bad_runs_towers->SetBinContent(i_run + 1, i_tow + 1, -1);
    } else total_good_events += run_nevent[i_run];
    
    
    // Check if the tower is bad
    for (int i_tow = 0; i_tow < 4800; ++i_tow) {
        
      // Check if the tower is bad
      int nbad = 0;
      
      // Dead towers
      if (run_freq_indexed[i_run]->GetBinContent(i_tow + 1) < threshold_dead_tower) {
        ++nbad;
        if (!is_bad_run[i_run]) ++tower_nbad_dead[i_tow];
      }
      
      // Hot towers
      if (run_freq_indexed[i_run]->GetBinContent(i_tow + 1) > threshold_hot_tower) {
        ++nbad;
        if (!is_bad_run[i_run]) ++tower_nbad_hot[i_tow];
      }
      
      // 3sigma energy towers
      double deviation_energy = run_energy_indexed[i_run]->GetBinContent(i_tow + 1) - run_energy_rho[i_run];
      if (deviation_energy > 3*run_energy_sig[i_run]) {
        ++nbad;
        if (!is_bad_run[i_run]) ++tower_nbad_Esig[i_tow];
      }
      
      // 3sigma towers
      double deviation = run_freq_indexed[i_run]->GetBinContent(i_tow + 1) - run_freq_rho[i_run];
      if (deviation > 3*run_freq_sig[i_run]) {
        ++nbad;
        if (!is_bad_run[i_run]) ++tower_nbad_3sig[i_tow];
      }
      
      // Assign badness
      map_badness_runs_towers->Fill(i_run, i_tow, run_nevent[i_run] * nbad);
      
      // Assign as a bad tower if it is bad
      if (is_bad_run[i_run]) continue;
      
      if (nbad > 0) map_bad_runs_towers->SetBinContent(i_run + 1, i_tow + 1, -1);
      else          map_bad_runs_towers->SetBinContent(i_run + 1, i_tow + 1, 1);
      
      // Assign badness / good event
      badness_per_good_event[i_tow] += run_nevent[i_run] * nbad;
      
      
    }// End of tower loop
  }// End of run loop
  
  
  // Write the bad towers to a file
  int tower_bad_type[4800];
  std::vector<int> overall_bad_towers_dead;
  std::vector<int> overall_bad_towers_hot;
  std::vector<int> overall_bad_towers_Esig;
  std::vector<int> overall_bad_towers_3sig;
  for (int i_tower = 0; i_tower < 4800; ++i_tower) {
    tower_bad_type[i_tower] = 1;
    if (tower_nbad_dead[i_tower] >= nbad_to_declare_bad) {
      overall_bad_towers_dead.push_back(i_tower);
      tower_bad_type[i_tower] *= 2;
    }if (tower_nbad_hot[i_tower] >= nbad_to_declare_bad) {
      overall_bad_towers_hot.push_back(i_tower);
      tower_bad_type[i_tower] *= 3;
    }if (tower_nbad_Esig[i_tower] >= nbad_to_declare_bad) {
      overall_bad_towers_Esig.push_back(i_tower);
      tower_bad_type[i_tower] *= 5;
    }if (tower_nbad_3sig[i_tower] >= nbad_to_declare_bad) {
      overall_bad_towers_3sig.push_back(i_tower);
      tower_bad_type[i_tower] *= 7;
    }
    
    // a crazy tower not excluded, pointed out by Ondřej Walz
    if (i_tower == 3406) tower_bad_type[i_tower] *= 35;
    
    if (tower_bad_type[i_tower] == 1) {
      for (int r = 0; r < mean_energy_pertower[i_tower]->size(); ++r) {
        hist_energy_goodtower_byrun[0]->Fill(mean_energy_pertower[i_tower]->at(r));
        if (!is_bad_run[r]) {
          hist_energy_whenfire_byrun[1]->Fill(mean_energy_pertower[i_tower]->at(r));
          hist_energy_goodtower_byrun[1]->Fill(mean_energy_pertower[i_tower]->at(r));
        }
      }
    } else {
      for (int r = 0; r < mean_energy_pertower[i_tower]->size(); ++r) {
        hist_energy_badtower_byrun[0]->Fill(mean_energy_pertower[i_tower]->at(r));
        if (!is_bad_run[r]) {
          hist_energy_whenfire_byrun[1]->Fill(mean_energy_pertower[i_tower]->at(r));
          hist_energy_badtower_byrun[1]->Fill(mean_energy_pertower[i_tower]->at(r));
        }
      }
    }
    
    
  }// End of gathering final bad towers by type
  
  // Send to file : Bad towers
  char filename_bad_towers[100];
  snprintf(filename_bad_towers, 100, "plots/%s_%.2fGeV%s/Isobar_%s_%.2fGeV%s_badtowers.txt",
           production,threshold,zvertex_mode[zvertex],
           production,threshold,zvertex_mode[zvertex]);
  writeBadTowers(filename_bad_towers,
                 overall_bad_towers_dead,
                 overall_bad_towers_hot,
                 overall_bad_towers_Esig,
                 overall_bad_towers_3sig,
                 3, true);
  
  
  
  
  // Send to file : Bad runs
  char filename_bad_runs[100];
  snprintf(filename_bad_runs, 100, "plots/%s_%.2fGeV%s/Isobar_%s_%.2fGeV%s_badruns.txt",
           production,threshold,zvertex_mode[zvertex],
           production,threshold,zvertex_mode[zvertex]);
  writeBadRuns(filename_bad_runs,
               bad_runs);
  
  
  
  // *-------------------- Save plots ByTower to check for odd behaviors
  if (print_tower_level_plots) {
    std::vector<double> run_count_array;
    for (int r = 0; r < mean_energy_pertower[0]->size(); ++r) run_count_array.push_back(r);
    
    char string_goodbad_color[2][20] = {"#color[46]{Bad}","#color[8]{Good}"};
    char string_goodbad_plain[2][10] = {"Bad","Good"};
    for (int t = 0; t < 4800; ++t) {
      TGraph* graph_ctower = new TGraph(mean_energy_pertower[t]->size(),
                                        run_count_array.data(),
                                        mean_energy_pertower[t]->data());
      graph_ctower->SetTitle(Form(";Run ID [sorted];#LT E%s #GT [GeV]",energymode_tex[use_transverse_energy_for_sigmaE_declaration]));
      
      if (tower_bad_type[t] == 1) graph_ctower->SetMarkerColor(kGreen + 2);
      else                        graph_ctower->SetMarkerColor(kRed + 2);
      
      canvas->cd();
      graph_ctower->Draw("ap");
//      if (tower_bad_type[t] % 3 != 0) graph_ctower->GetYaxis()->SetRangeUser(0, 1);
      drawSummaryText(nevent_total);
      
      
      drawText(Form("Tower %i (SoftID). This tower is %s", t + 1, string_goodbad_color[tower_bad_type[t] == 1]), 0.15, 0.6);
      int nbad = 1;
      if (tower_bad_type[t] % 2 == 0) {drawText("->Dead tower", 0.15, 0.6 - 0.05 * nbad); ++nbad;}
      if (tower_bad_type[t] % 3 == 0) {drawText("->Hot tower", 0.15, 0.6 - 0.05 * nbad); ++nbad;}
      if (tower_bad_type[t] % 5 == 0) {drawText(Form("->3#sigma E%s tower",
                                                     energymode_tex[use_transverse_energy_for_sigmaE_declaration]),
                                                0.15, 0.6 - 0.05 * nbad); ++nbad;}
      if (tower_bad_type[t] % 7 == 0) {drawText("->3#sigma rate tower",0.15, 0.6 - 0.05 * nbad); ++nbad;}
      
      
      // save formatted with soft ID
      canvas->SaveAs(Form("plots/%s_%.2fGeV%s/ByTower/indexedEnergyTower%s%i.pdf",
                          production,threshold,zvertex_mode[zvertex],string_goodbad_plain[tower_bad_type[t] == 1],t + 1));
      
      delete graph_ctower;
    }// End of tower loop/per tower run
  }// End of tower-level plot toggle
  
  
  
  
  // Report on bad towers/runs in terminal print
  
  std::cout << "\nTotal \033[32mgood events\033[39m :: " << total_good_events << std::endl << std::endl;
  
  // Assign badness per good event to position
  TH2D* map_badness_position = static_cast<TH2D*>(index_map->Clone());
  map_badness_position->Reset();
  map_badness_position->SetName("hMapBadnessPosition");
  map_badness_position->SetTitle(";#phi [Rad.];#eta [Rad.];Avg. Badness / Good Event");
  TH2D* map_badtowers_position = static_cast<TH2D*>(index_map->Clone());
  map_badtowers_position->Reset();
  map_badtowers_position->SetName("hMapBadTowersPosition");
  map_badtowers_position->SetTitle(";#phi [Rad.];#eta [Rad.];");
  for (int i_phi = 1; i_phi <= index_map->GetXaxis()->GetNbins(); ++i_phi) {
    for (int i_eta = 1; i_eta <= index_map->GetYaxis()->GetNbins(); ++i_eta) {
      int i_tow = index_map->GetBinContent(i_phi, i_eta);
      map_badness_position->SetBinContent(i_phi, i_eta, badness_per_good_event[i_tow] / total_good_events);
      
      if (tower_bad_type[i_tow] == 1) map_badtowers_position->SetBinContent(i_phi, i_eta, 1);
      else                            map_badtowers_position->SetBinContent(i_phi, i_eta, -1);
      
    }
  }// End of tower badness position assignment
  
  // Save the map plots
  Int_t goodbad_palette[2];
  goodbad_palette[0] = getTColorFromHex("#c91f16");
//  goodbad_palette[1] = getTColorFromHex("#9c9ca1");
  goodbad_palette[1] = getTColorFromHex("#86c8dd");
  gStyle->SetPalette(2,goodbad_palette);
  
  // good/bad with runs and towers
  canvas2D->cd();
  map_bad_runs_towers->GetZaxis()->SetTitleOffset(5);
  map_bad_runs_towers->GetZaxis()->SetLabelOffset(5);
  map_bad_runs_towers->GetZaxis()->SetRangeUser(-1, 1);
  map_bad_runs_towers->GetZaxis()->SetNdivisions(3);
  map_bad_runs_towers->Draw("colz");
  drawText("Good", 0.89, 0.75);
  drawText("Bad", 0.89, 0.20);
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/badness/mapBadRunsTowers.png",production,threshold,zvertex_mode[zvertex]));
  
  
  gStyle->SetPalette(kBird);
  map_badness_runs_towers->Draw("colz");
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/badness/mapBadnessRunsTowers.png",production,threshold,zvertex_mode[zvertex]));
  
  // good/bad towers across eta/phi
  canvas2D->SetCanvasSize(800, 400);
  gStyle->SetPalette(2,goodbad_palette);
  map_badtowers_position->GetZaxis()->SetTitleOffset(5);
  map_badtowers_position->GetZaxis()->SetLabelOffset(5);
  map_badtowers_position->GetZaxis()->SetRangeUser(-1, 1);
  map_badtowers_position->GetZaxis()->SetNdivisions(3);
  map_badtowers_position->Draw("colz");
  drawText("Good", 0.89, 0.75);
  drawText("Bad", 0.89, 0.20);
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/badness/mapBadTowerPositions.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  gStyle->SetPalette(kBird);
  map_badness_position->Draw("colz");
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/badness/mapBadnessPosition.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  // Create a histogram for number of bad towers as a function of badness / good event cut
  int nbin_badness_threshold = 35;
  std::vector<int> bad_towers;
  TH1D* hist_bad_towers_over_threshold = new TH1D("hBadTowersBadnessThreshold",
                                                  ";Badness/Good Event cut (bin low edge);Total bad Towers",
                                                  nbin_badness_threshold, 0, 1.2);
  for (int i_badness = 1; i_badness <= nbin_badness_threshold; ++i_badness) {
    int n_bad_towers = 0;
    for (int i_tow = 0; i_tow < 4800; ++i_tow) {
      if (badness_per_good_event[i_tow] / total_good_events >
          hist_bad_towers_over_threshold->GetXaxis()->GetBinLowEdge(i_badness)) 
        ++n_bad_towers;
      
      if (i_badness == 1 &&
          badness_per_good_event[i_tow] / total_good_events >
          threshold_badness_bad_tower)
        bad_towers.push_back(i_tow);
    }// End of tower loop
    
    hist_bad_towers_over_threshold->SetBinContent(i_badness, n_bad_towers);
  }// End of badness hist loop
  
  std::cout << "\n\033[31mBad towers (zero-indexed, threshold " << threshold_badness_bad_tower << ") \033[39m [" << bad_towers.size() << "] :: {";
  for (int t = 0; t < bad_towers.size(); ++t) {
    std::cout << bad_towers[t];
    if (t != bad_towers.size() - 1) std::cout << ", ";
  }std::cout << "}\n" << std::endl;
  
  
  hist_bad_towers_over_threshold->Draw("hist");
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/badness/histBadTowersBadnessThreshold.pdf",production,threshold,zvertex_mode[zvertex]));
  
  // *----------------------- Draw various 2D histograms
  
  canvas2D->cd();
  
  // Run tower map
  // Not really helpful and file is much too large
//  run_freq_indexed_merged->Draw("colz");
//  drawSummaryText(nevent_total);
//  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/mapTowerFireDeviationByRun.pdf",production,threshold,zvertex_mode[zvertex]));
  
  // Run tower deviation histogram
  gPad->SetLogz();
  run_freq_hist_merged_rap->Draw("colz");
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/projection/histTowerFireDeviationByRun_RapidityProj.pdf",production,threshold,zvertex_mode[zvertex]));
  
  gPad->SetLogz(0);
  run_freq_hist_merged->Draw("colz");
  drawSummaryText(nevent_total);
  canvas2D->SaveAs(Form("plots/%s_%.2fGeV%s/indexed/histTowerFireDeviationByRun.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  
  
  // *----------------------- Draw various 1D histograms
  
  canvas->cd();
  
  
  // *---- Raw energy
  
  // Raw energy
  gPad->SetLogy();
  hist_energy_average->Draw("hist p e1");
  drawSummaryText(nevent_total);
  drawSigmaLinesWithLegend(0.38, 0.65, 0.6, 0.85, rho_raw, sig_raw);
  drawBadTowers(bad_towers_3sig_raw, bad_towers_5sig_raw, 0.55, 0.93 - gPad->GetTopMargin());
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/histograms/histAverageRawEnergy.pdf",production,threshold,zvertex_mode[zvertex]));
  
  // Raw energy rapidity projection
  gPad->SetLogy(0);
  map_energy_raw_rapidity->GetYaxis()->SetRangeUser(1e-2, map_energy_raw_rapidity->GetMaximum() * 1.8);
  map_energy_raw_rapidity->Draw("hist e1");
  drawSummaryText(nevent_total);
  drawText(Form("Edge towers scaled by %.2f", upscale_edge_tower), 0.13, 0.80);
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/projection/histAverageRawEnergy_etaProj.pdf",production,threshold,zvertex_mode[zvertex]));
  
  // Bad tower indexing plot
  indexed_energy_average[0]->Draw("hist p");
  indexed_energy_average[1]->Draw("hist p same");
  indexed_energy_average[2]->Draw("hist p same");
  drawSummaryText(nevent_total);
  drawSigmaLinesWithLegend(0.15, 0.65, 0.4, 0.85, rho_raw, sig_raw, false);
  drawBadTowers(bad_towers_3sig_raw, bad_towers_5sig_raw, 0.4, 0.93 - gPad->GetTopMargin());
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/indexed/indexedAverageEnergy.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  // *---- Threshold Pass (transverse) Energy
  
  // Pass (hit) energy, average among all runs
  gPad->SetLogy();
  hist_energy_whenfire->Draw("hist p e1");
  drawSummaryText(nevent_total);
  drawSigmaLinesWithLegend(0.38, 0.65, 0.6, 0.85, rho_pass, sig_pass);
//  drawBadTowers(bad_towers_3sig_pass, bad_towers_5sig_pass, 0.55, 0.93 - gPad->GetTopMargin());
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/histograms/histAveragePassEnergy.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  // Pass (hit) energy, including each run separately
  gPad->SetLogy();
  hist_energy_whenfire_byrun[0]->Draw("hist");
  hist_energy_badtower_byrun[0]->Draw("hist same");
  hist_energy_goodtower_byrun[0]->Draw("hist same");
  
  TLegend* leg_goodbad = new TLegend(0.65, 0.6, 0.85, 0.85);
  leg_goodbad->SetLineWidth(0);
  leg_goodbad->AddEntry(hist_energy_whenfire_byrun[0], "All towers, all runs", "pl");
  leg_goodbad->AddEntry(hist_energy_goodtower_byrun[0], "Good towers, all runs", "pl");
  leg_goodbad->AddEntry(hist_energy_badtower_byrun[0], "Bad towers, all runs", "pl");
  leg_goodbad->Draw();
  
  drawSummaryText(nevent_total);
  drawSigmaLinesWithLegend(0.38, 0.65, 0.6, 0.85, rho_pass, sig_pass);
  //  drawBadTowers(bad_towers_3sig_pass, bad_towers_5sig_pass, 0.55, 0.93 - gPad->GetTopMargin());
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/histograms/histAveragePassEnergy_ByRun.pdf",production,threshold,zvertex_mode[zvertex]));
  
  // Pass (hit) energy, including good runs only
  gPad->SetLogy();
  hist_energy_whenfire_byrun[1]->Draw("hist");
  hist_energy_badtower_byrun[1]->Draw("hist same");
  hist_energy_goodtower_byrun[1]->Draw("hist same");
  leg_goodbad->Draw();
  
  drawSummaryText(nevent_total);
  drawSigmaLinesWithLegend(0.38, 0.65, 0.6, 0.85, rho_pass, sig_pass);
  //  drawBadTowers(bad_towers_3sig_pass, bad_towers_5sig_pass, 0.55, 0.93 - gPad->GetTopMargin());
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/histograms/histAveragePassEnergy_ByGoodRun.pdf",production,threshold,zvertex_mode[zvertex]));
  
  // Pass (hit) energy rapidity projection
  gPad->SetLogy(0);
  map_energy_pass_rapidity->GetYaxis()->SetRangeUser(2e-1, 1.0);
  map_energy_pass_rapidity->Draw("hist e1");
  drawSummaryText(nevent_total);
  drawText(Form("Edge towers scaled by %.2f", upscale_edge_tower), 0.13, 0.80);
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/projection/histAveragePassEnergy_etaProj.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  // *----------------------- Draw rapidity projections of 2D histograms
  
  // Bad tower indexing plot
  gPad->SetLogy(0);
  indexed_energy_whenfire[0]->Draw("hist p");
  indexed_energy_whenfire[1]->Draw("hist p same");
  indexed_energy_whenfire[2]->Draw("hist p same");
  drawSummaryText(nevent_total);
  drawSigmaLinesWithLegend(0.15, 0.65, 0.4, 0.85, rho_pass, sig_pass, false);
  drawBadTowers(bad_towers_3sig_pass, bad_towers_5sig_pass, 0.4, 0.93 - gPad->GetTopMargin());
  canvas->SaveAs(Form("plots/%s_%.2fGeV%s/indexed/indexedFireEnergy.pdf",production,threshold,zvertex_mode[zvertex]));
  
  
  
  // clear memory
  for (int t = 0; t < 4800; ++t) {
    mean_energy_pertower[t]->clear();
    delete mean_energy_pertower[t];
  }
  
  
  // close the file and return
  infile->Close();
  return;
}// End of EMCalTowerQA::EMCalTowerQA






// *---------------------------------------- Plotting Helper methods

// Draw some key summary text on each plot window
inline void drawSummaryText(ULong64_t nevent) {
  drawText(Form("#bf{STAR} Isobar #sqrt{s_{NN}} = 200 GeV #it{%s}",production), gPad->GetLeftMargin(), 1.065 - gPad->GetTopMargin(), false, kBlack, 0.035);
  drawText(Form("N^{event}/N^{tot.} = %llu / 5132856235 = #color[2]{%.2f}%%",
                nevent, 100.*static_cast<double>(nevent)/ntotal),
           gPad->GetLeftMargin(), 1.015 - gPad->GetTopMargin(), false, kBlack, 0.035);
  drawText("EMCal Tower QA", 1.0 - gPad->GetRightMargin(), 1.065 - gPad->GetTopMargin(), true, kBlack, 0.04);
  if (use_transverse_energy_for_sigmaE_declaration)
    drawText("Bad Energy determined with #bf{E_{T}}", 1.0 - gPad->GetRightMargin(), 1.015 - gPad->GetTopMargin(), true, kBlack, 0.04);
  else
    drawText("Bad Energy determined with #bf{Total E}", 1.0 - gPad->GetRightMargin(), 1.015 - gPad->GetTopMargin(), true, kBlack, 0.04);
  return;
}// End of EMCalTowerQA::drawSummaryText



// Enumerate the towers that fail by the current measure
inline void drawBadTowers(std::vector<int>& bad_towers_3sig,
                          std::vector<int>& bad_towers_hot,
                          double startpos_x, 
                          double startpos_y,
                          double text_size) {
  
  // Display all bad towers to 3 sigma
  int ncols = 3;
  drawText("Hot towers to 3#sigma:", startpos_x, startpos_y, false, kBlack, 0.034);
  for (int i_tow3 = 0; i_tow3 < bad_towers_3sig.size(); ++i_tow3) {
    drawText(Form("%i", bad_towers_3sig.at(i_tow3)), startpos_x + 0.06*(i_tow3 % ncols), startpos_y - text_size*(i_tow3/ncols + 1), false, kBlack, text_size);
  }// End of tray drawing for 3 sigma
  
  startpos_x += 0.2;
  
  // Display all bad towers to 3 sigma
  drawText(Form("Hot towers to %.f%% firing rate:",100*threshold_hot_tower), startpos_x, startpos_y, false, kBlack, 0.034);
  for (int i_tow5 = 1; i_tow5 <= bad_towers_hot.size(); ++i_tow5) {
    drawText(Form("%i", bad_towers_hot.at(i_tow5-1)), startpos_x + 0.03, startpos_y - text_size*i_tow5, false, kBlack, text_size);
  }// End of tray drawing for 3 sigma
  return;
}// End of EMCalTowerQA::drawBadTowers



// Draw lines for mean, +/- 3 and 5 sigma
inline void drawSigmaLinesWithLegend(double x1, double y1,
                                     double x2, double y2,
                                     double rho, double sig,
                                     bool is_vertical) {
  gPad->Update();
  if (is_vertical) {
    bool log = gPad->GetLogy();
    if (log) {
      // Draw lines for mean, 3sig, 5sig
      setline[0]->DrawLine(rho, TMath::Exp(TMath::Log(10)*gPad->GetUymin()),
                           rho, TMath::Exp(TMath::Log(10)*gPad->GetUymax()));
      setline[1]->DrawLine(rho - 3*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymin()),
                           rho - 3*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymax()));
      setline[1]->DrawLine(rho + 3*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymin()),
                           rho + 3*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymax()));
      setline[2]->DrawLine(rho - 5*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymin()),
                           rho - 5*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymax()));
      setline[2]->DrawLine(rho + 5*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymin()),
                           rho + 5*sig, TMath::Exp(TMath::Log(10)*gPad->GetUymax()));
    } else {
      // Draw lines for mean, 3sig, 5sig
      setline[0]->DrawLine(rho, gPad->GetUymin(), rho, gPad->GetUymax());
      if (rho - 3*sig > gPad->GetUxmin()) setline[1]->DrawLine(rho - 3*sig, gPad->GetUymin(), rho - 3*sig, gPad->GetUymax());
      if (rho + 3*sig < gPad->GetUxmax()) setline[1]->DrawLine(rho + 3*sig, gPad->GetUymin(), rho + 3*sig, gPad->GetUymax());
      if (rho - 5*sig > gPad->GetUxmin()) setline[2]->DrawLine(rho - 5*sig, gPad->GetUymin(), rho - 5*sig, gPad->GetUymax());
      if (rho + 5*sig < gPad->GetUxmax()) setline[2]->DrawLine(rho + 5*sig, gPad->GetUymin(), rho + 5*sig, gPad->GetUymax());
    }
  } else {
    bool log = gPad->GetLogx();
    if (log) {
      // Draw lines for mean, 3sig, 5sig
      setline[0]->DrawLine(TMath::Exp(TMath::Log(10)*gPad->GetUxmin()), rho,
                           TMath::Exp(TMath::Log(10)*gPad->GetUxmax()), rho);
      setline[1]->DrawLine(TMath::Exp(TMath::Log(10)*gPad->GetUxmin()), rho - 3*sig,
                           TMath::Exp(TMath::Log(10)*gPad->GetUxmax()), rho - 3*sig);
      setline[1]->DrawLine(TMath::Exp(TMath::Log(10)*gPad->GetUxmin()), rho + 3*sig,
                           TMath::Exp(TMath::Log(10)*gPad->GetUxmax()), rho + 3*sig);
      setline[2]->DrawLine(TMath::Exp(TMath::Log(10)*gPad->GetUxmin()), rho - 5*sig,
                           TMath::Exp(TMath::Log(10)*gPad->GetUxmax()), rho - 5*sig);
      setline[2]->DrawLine(TMath::Exp(TMath::Log(10)*gPad->GetUxmin()), rho + 5*sig,
                           TMath::Exp(TMath::Log(10)*gPad->GetUxmax()), rho + 5*sig);
    } else {
      // Draw lines for mean, 3sig, 5sig
      setline[0]->DrawLine(gPad->GetUxmin(), rho, gPad->GetUxmax(), rho);
      if (rho - 3*sig > gPad->GetUymin()) setline[1]->DrawLine(gPad->GetUxmin(), rho - 3*sig, gPad->GetUxmax(), rho - 3*sig);
      if (rho + 3*sig < gPad->GetUymax()) setline[1]->DrawLine(gPad->GetUxmin(), rho + 3*sig, gPad->GetUxmax(), rho + 3*sig);
      if (rho - 5*sig > gPad->GetUymin()) setline[2]->DrawLine(gPad->GetUxmin(), rho - 5*sig, gPad->GetUxmax(), rho - 5*sig);
      if (rho + 5*sig < gPad->GetUymax()) setline[2]->DrawLine(gPad->GetUxmin(), rho + 5*sig, gPad->GetUxmax(), rho + 5*sig);
    }
  }
  
  // Duplicate line style but with wider lines
  TLine* repline[3];
  repline[0] = static_cast<TLine*>(setline[0]->Clone());
  repline[0]->SetLineWidth(2);
  repline[1] = static_cast<TLine*>(setline[1]->Clone());
  repline[1]->SetLineWidth(2);
  repline[2] = static_cast<TLine*>(setline[2]->Clone());
  repline[2]->SetLineWidth(2);
  
  // Draw legend
  legend_siglevels = new TLegend(x1, y1, x2, y2);
  legend_siglevels->SetLineWidth(0);
  legend_siglevels->AddEntry(repline[0], Form("Mean = %.4f", rho), "l");
  legend_siglevels->AddEntry(repline[1], "#pm3#sigma", "l");
  legend_siglevels->AddEntry(repline[2], "#pm5#sigma", "l");
  legend_siglevels->Draw();
  return;
}// End of EMCalTowerQA::drawSigmaLinesWithLegend




// *---------------------------------------- Functional Helper methods


//
double getMeanExcludingLastBin(TH1D* hist) {
  double nbins = hist->GetXaxis()->GetNbins();
  double mean = 0;
  for (int i_bin = 1; i_bin < nbins; ++i_bin) mean += hist->GetBinContent(i_bin);
  return mean / nbins;
}// End of EMCalTowerQA::getMeanExcludingLastBin


double getStdDevExcludingLastBin(TH1D* hist, double mean) {
  if (std::isnan(mean)) mean = getMeanExcludingLastBin(hist);
  
  double stdev = 0;
  double nbins = hist->GetXaxis()->GetNbins();
  for (int i_bin = 1; i_bin < nbins; ++i_bin) {
    double dev = hist->GetBinContent(i_bin) - mean;
    stdev += dev * dev;
  }return std::sqrt(stdev / nbins);
}// End of EMCalTowerQA::getMeanExcludingLastBin


// Write a text file of all the bad towers, for formal use
void writeBadTowers(const char* outfile_name,
                    std::vector<int>& bad_towers_dead,
                    std::vector<int>& bad_towers_hot,
                    std::vector<int>& bad_towers_Esig,
                    std::vector<int>& bad_towers_sig,
                    int nsigma,
                    bool soft_ID) {
  std::ofstream outfile(outfile_name);
  
  // Output information on the badness cuts
  outfile << "# Isobar " << production << " EMCal QA bad towers list" << std::endl;
  outfile << "# A total of " << nevent_total << '/' << ntotal << " MinBias events were processed to make this file (";
  outfile << 100 * static_cast<double>(nevent_total) / ntotal << "% of data)." << std::endl;
  outfile << "# Towers are declared bad if they are bad in " << nbad_to_declare_bad << " good runs or more." << std::endl;
  outfile << "# Rapidity edge towers (near eta +/-1) are upscaled by a factor " << upscale_edge_tower << " to account for reduced eta extent.\n";
  if (soft_ID) outfile << "# NOTE that all towers in this file are indexed from one 1-4800 (i.e. soft ID).\n#" << std::endl;
  else         outfile << "# NOTE that all towers in this file are indexed from zero 0-4799 (i.e. NOT soft ID).\n#" << std::endl;
  
  outfile << "# Bad runs are those with " << std::endl;
  outfile << "#   -> " << threshold_dead_towers << " or more dead towers." << std::endl;
  outfile << "#   -> " << threshold_hot_towers << " or more hot towers." << std::endl;
  outfile << "#   -> " << threshold_Esig_towers << " or more " << nsigma << "-sigma rate towers." << std::endl;
  outfile << "#   -> " << threshold_3sig_towers << " or more 3-sigma energy towers.\n#" << std::endl;
  
  outfile << "# Dead towers (firing rate below " << threshold_dead_tower * 100 << "%) :: " << std::endl;
  for (std::vector<int>::iterator it = bad_towers_dead.begin();
       it != bad_towers_dead.end(); ++it) {
    if (soft_ID) outfile << *it + 1 << ", ";
    else         outfile << *it << ", ";
  }outfile << std::endl;
  
  outfile << "# Hot towers (firing rate above " << threshold_hot_tower * 100 << "%) :: " << std::endl;
  for (std::vector<int>::iterator it = bad_towers_hot.begin();
       it != bad_towers_hot.end(); ++it) {
    if (soft_ID) outfile << *it + 1 << ", ";
    else         outfile << *it << ", ";
  }outfile << std::endl;
  
  outfile << "# 3-sigma ";
  if (use_transverse_energy_for_sigmaE_declaration) outfile << "Transverse ";
  outfile << "Energy towers :: " << std::endl;
  for (std::vector<int>::iterator it = bad_towers_sig.begin();
       it != bad_towers_sig.end(); ++it) {
    if (soft_ID) outfile << *it + 1 << ", ";
    else         outfile << *it << ", ";
  }outfile << std::endl;
  
  outfile << "# " << nsigma << "-sigma rate towers :: " << std::endl;
  for (std::vector<int>::iterator it = bad_towers_sig.begin();
       it != bad_towers_sig.end(); ++it) {
    if (soft_ID) outfile << *it + 1 << ", ";
    else         outfile << *it << ", ";
  }outfile << std::endl;
  
  outfile.close();
  return;
}// End of EMCalTowerQA::writeBadTowers



// Write bad run list to file
void writeBadRuns(const char* outfile_name,
                  std::vector<TString>& bad_energy_runs) {
  
  std::ofstream runfile(outfile_name);
  runfile << "# Add comments with character \'#\'" << std::endl;
  runfile << "# A total of " << nevent_total << '/' << ntotal << " MinBias events were processed to make this file (";
  runfile << 100 * static_cast<double>(nevent_total) / ntotal << "% of data)." << std::endl;
  runfile << "# This is a bad run list for the 2018 Isobar (RuRu and ZrZr) dataset" << std::endl;
  runfile << "# The following runs are declared bad due to EMCal behaviors" << std::endl;
  runfile << "# For details on this procedure, see Refs." << std::endl;
  runfile << "#   - https://www.overleaf.com/read/mpftbjwsckwh#bb7ecd" << std::endl;
  runfile << "#   - https://indico.bnl.gov/event/35362/contributions/134072/attachments/74442/127119/BEMC%20Bad%20Tower%20QA%20%E2%80%93%20Isobars%202018.pdf" << std::endl;
  runfile << "#   - https://drupal.star.bnl.gov/STAR/blog/lomicond/Bad-tower-map-AuAu200production2016" << std::endl;
  runfile << "# Bad runs are those with " << std::endl;
  runfile << "#   -> " << threshold_dead_towers << " or more dead towers." << std::endl;
  runfile << "#   -> " << threshold_hot_towers << " or more hot towers." << std::endl;
  runfile << "#   -> " << threshold_Esig_towers << " or more bad-rate towers." << std::endl;
  runfile << "#   -> " << threshold_3sig_towers << " or more 3-sigma energy towers.\n#" << std::endl;
  
  for (int i = 0; i < bad_energy_runs.size(); ++i) {
    runfile << bad_energy_runs[i] << std::endl;
  }// End of bad run loop
  
  runfile.close();
  return;
}// End of EMCalTowerQA::writeBadRuns
