// ------------------------------------------------------------------------
//
// Template Star StMaker class 
// Made by R. Hamilton Jul. 27, 2026 by studing other codes including:
//   * StKFParticleMaker by Yuri Fisyak, Maksym Zyzak, (others?)
//   * https://github.com/joelmazer/star-jetframework/blob/master/StJet.cxx
// No GenAI tools were used in the making of this file!
//
// Changelog: 
//   - Aug. 04, 2026 : Template maker class completed
//   - Aug. 28, 2026 : Make StTemplateQAMaker from StTemplateQAMaker
// 
// ------------------------------------------------------------------------
// 
// To create a new class using this template it is easiest to use
// terminal commands to replace all instances of StTemplateQAMaker with 
// the desired new class name. For convenience this is implemented in the 
// local bash script in the base directory for the template analysis,
//
// 	../../changeTemplateName.sh
// 
// ------------------------------------------------------------------------


// Header/base class
#include "StTemplateQAMaker.h"

// Root classes
#include "TDirectory.h"
#include "TNtuple.h"
#include "TFile.h"
#include "TChain.h"
#include "TNtuple.h"
#include "TTree.h"
#include "TSystem.h"
#include "TH1D.h"
#include "TH2D.h"

// TMVA classes (ROOT machine learning package)
#include "TMVA/GeneticAlgorithm.h"
#include "TMVA/GeneticFitter.h"
#include "TMVA/IFitterTarget.h"
#include "TMVA/Factory.h"

// PicoDST classes 
#include "StPicoDstMaker/StPicoDstMaker.h"
#include "StPicoEvent/StPicoDst.h"
#include "StPicoEvent/StPicoEvent.h"
#include "StPicoEvent/StPicoTrack.h"
#include "StPicoEvent/StPicoBTofPidTraits.h"
#include "StPicoEvent/StPicoBEmcPidTraits.h"
#include "StPicoEvent/StPicoBTowHit.h"

// MuDST classes
#include "StMuDSTMaker/COMMON/StMuDst.h"
#include "StMuDSTMaker/COMMON/StMuTrack.h"

// StRefMult classes
#include "StRefMultCorr/StRefMultCorr.h"
#include "StRefMultCorr/CentralityMaker.h"

// Misc STAR classes
#include "StDetectorDbMaker/St_bemcMapC.h"
#include "StEmcUtil/projection/StEmcPosition.h"

// FastJet classes
#include "fastjet/PseudoJet.hh"
#include "fastjet/ClusterSequence.hh"

// Misc C utility
#include <sys/types.h>
#include <sys/stat.h>

// One can include local classes from other packages, so long as they are in the StRoot directory
// Any code or external packages not implemented in StRoot (https://github.com/star-bnl/star-sw/tree/main/StRoot)
// should be stored in the local StRoot directory, like this class which lives in [analysis_dir]/StRoot/StTemplateQAMaker

// Declare ROOT class impelentation
// This labels all contents of this file as body for the class.
//
// Must correspond to ClassDef in header class
ClassImp(StTemplateQAMaker);


//----------------------------------------------------------------------------------------------------- Constructor
StTemplateQAMaker::StTemplateQAMaker(const char *name) : StMaker(name), // Inheritance
// *--- Default initializations for class variables, defined in the header file StTemplateQAMaker.h
//      These variables can be changed only by interacting with class setters, defined in the header file.
//      Defining these variables here declares them available as external objects to other methods in this file
//      that live outside the class body
	fIsPicoAnalysis(true),                        // Flag for input data format (PicoDST, MuDST) 
	fCollectTrackHistograms(true),                // Switch for collecting track data histograms
	fCollectPIDHistograms(true),                  // Switch for collecting PID data histograms
	fCollectJetHistograms(true),                  // Switch for collecting Jet data histograms
	fCollectPVHistograms(true),                   // Switch for collecting primary vertex histograms
        fVertexZcutMin(-200),                         // Z vertex cut minimum (in cm)
        fVertexZcutMax(200),                          // Z vertex cut maximum (in cm)
        fEMCalMinEnergyThreshold(0.20),               // Threshold to consider EMCal towers for clustering into jets (in GeV)
	fOutputFileName("output.root"),               // Name of output file where histograms are written
	fOutputFile(nullptr) {                        // TFile pointer to output file
  
  // Write zeros to the location of this object in memory,
  // so that it is not initialized with random data that could cause 
  // issues if random data were accessed on accident. 
  // In principle this is in std namespace but current rcf has GNU implementation instead
  memset(memory_zero_begin, 0, memory_zero_end - memory_zero_begin + 1);
  

  // Set file names as defaults
  fOutputFile = NULL;
  fBadRunListFileName = TString("");
}// End StTemplateQAMaker::Constructor

//----------------------------------------------------------------------------------------------------- Deconstructor

// SafeDelete() all pointers initialized with "new" keyword
// because the memory is not erased outside of the relevant scope
//
// SafeDeleta() checks that the given pointer is not NULL before deleting it.
StTemplateQAMaker::~StTemplateQAMaker() {
  // Files
  SafeDelete(fOutputFile);
  
  // ROOT objects
  SafeDelete(fEventHist);
  SafeDelete(fEventCountTree);
  SafeDelete(fEMCalRawEnergy);
  SafeDelete(fEMCalPassEnergyF);
  SafeDelete(fEMCalPassEnergyT);
  
  // Arrays
  for (size_t i = 0; i < fArrayTowerFireFrequency->size(); ++i) {
    SafeDelete(fArrayTowerFireFrequency->at(i));
    SafeDelete(fArrayTowerFireEnergyF->at(i));
    SafeDelete(fArrayTowerFireEnergyT->at(i));
  }

  fArrayTowerFireFrequency->clear();
  fArrayTowerFireEnergyF->clear();
  fArrayTowerFireEnergyT->clear();
  
  SafeDelete(fArrayTowerFireFrequency);
  SafeDelete(fArrayTowerFireEnergyF);
  SafeDelete(fArrayTowerFireEnergyT);
  SafeDelete(fEMCalRunHistMap);
  SafeDelete(fRunEventCount);
}// End of StTemplateQAMaker::~StTemplateQAMaker



//----------------------------------------------------------------------------------------------------- Init()

// This method is called by StRoot when BFChain is created.
// This is where output files/TObjects (hists, trees) should be initialized
Int_t StTemplateQAMaker::Init() {
  
  // restore to gFile after booking the plots here
  TFile* curFile = gFile;
  TDirectory* curDirectory = gDirectory;
  
  fOutputFile = new TFile(fOutputFileName, "RECREATE"); 
  
  // Set up Jet plots in this directory
  fWriteList = new TObjArray();
  
  // Set up quality control histograms
  fOutputFile->cd();
  char buffer_name[100];
  char buffer_title[150];
  
  // Histogram for recording event counts
  std::snprintf(buffer_name, 100, "hEventCount");
  std::snprintf(buffer_title,150, ";Cut Level;Events");
  fEventHist = new TH1D(buffer_name,buffer_title,5,0,5);
  fWriteList->AddLast(fEventHist);
  
  fEventHist->GetXaxis()->SetBinLabel(1, "All events");
  fEventHist->GetXaxis()->SetBinLabel(2, "VPDMB");
  fEventHist->GetXaxis()->SetBinLabel(3, ">1 Tower Fire");
  
  // Histogram for keeping record of the number of fires in each tower
  std::snprintf(buffer_name, 100, "hTowerFireCount");
  std::snprintf(buffer_title,150, ";Tower Index;Fires over Threshold");
  fTowerFireCount = new TH1D(buffer_name,buffer_title,4800,0,4800);
  fWriteList->AddLast(fTowerFireCount);
  
  
  // Histogram of PV z position
  std::snprintf(buffer_name, 100, "hVertexZHist");
  std::snprintf(buffer_title,150, ";PV V_{z} [cm];Event count");
  fVertexZHist   = new TH1D(buffer_name,buffer_title,200,-50,50);
  fWriteList->AddLast(fVertexZHist);

  // Histogram for keeping record of the tower index/position map
  std::snprintf(buffer_name, 100, "hEMCalIndexMap");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Tower Index");
  fEMCalIndexMap            = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalIndexMap);
  
  // Total energy in each EMCal tower before hadronic correction at any energy
  std::snprintf(buffer_name, 100, "hEMCalRawEnergy");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total Raw EMCal Energy");
  fEMCalRawEnergy           = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalRawEnergy);
  
  // Total energy in each EMCal tower before hadronic correction but above the energy threhsold
  std::snprintf(buffer_name, 100, "hEMCalPassEnergyF");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total EMCal Energy above Threshold [GeV");
  fEMCalPassEnergyF      = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalPassEnergyF);
  
  // Total transverse energy in each EMCal tower before hadronic correction but above the energy threhsold
  std::snprintf(buffer_name, 100, "hEMCalPassEnergyT");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total EMCal E_{T} above Threshold [GeV]");
  fEMCalPassEnergyT      = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalPassEnergyT);
  
  // Total energy in each EMCal tower after hadronic correction
  std::snprintf(buffer_name, 100, "hEMCalHadCorrEnergy");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total Hadronic Corrected EMCal energy");
  fEMCalHadCorrEnergy     = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalHadCorrEnergy);
  
  // 2D histogram of energy deposition in each EMCal tower
  double binedge_energy[15] = {
    0, 0.2, 0.4, 0.6, 0.8, 1.0, 
    2.0, 3.5, 5.0, 8.0, 12.0, 
    17.0, 24.0, 35.0, 100.0
  };
  std::snprintf(buffer_name, 100, "hEMCalTowerEnergyFHist");
  std::snprintf(buffer_title,150, ";Tower index;Energy Deposited;EMCal Tower Hits");
  fEMCalTowerEnergyFHist = new TH2D(buffer_name, buffer_title, 4800, 0, 4800, 14, binedge_energy);
  fWriteList->AddLast(fEMCalTowerEnergyFHist);

  // 2D histogram of transverse energy deposition in each EMCal tower
  std::snprintf(buffer_name, 100, "hEMCalTowerEnergyTHist");
  std::snprintf(buffer_title,150, ";Tower index;E_{T} Deposited;EMCal Tower Hits");
  fEMCalTowerEnergyTHist = new TH2D(buffer_name, buffer_title, 4800, 0, 4800, 14, binedge_energy);
  fWriteList->AddLast(fEMCalTowerEnergyTHist);

  
  // *-- Arrays of histograms for subdividing information per run
  
  // Array of frequencies for EMCal tower firing in each run
  fArrayTowerFireFrequency = new std::vector<TH1D*>();
  
  // Array of EMCal tower energy divided by run
  fArrayTowerFireEnergyF = new std::vector<TH1D*>();
  
  // Array of EMCal tower transverse energy divided by run
  fArrayTowerFireEnergyT = new std::vector<TH1D*>();
  
  // Map to keep track of run #/histogram indexing
  fEMCalRunHistMap = new std::vector<int>();
  fRunEventCount = new std::vector<int>();
  
  
  
  // EMCal geometry interface
  fEmcPosition = new StEmcPosition();


  // Set up TTree for run/event information
  // Can be easily modified to include other desired information
  // TTrees must be created after the TFile to store them in the correct directory.
  fEventCountTree = new TTree("sample_tree","sample_tree");
  // Overall run/event info (may be repetitions if events have multiple D0 candidates)
  //                 TREE BRANCH NAME           LOCAL ADDRESS           TREE BRANCH TYPE
  fEventCountTree->Branch("bRun_id",                &bRun_id,               "bRun_id/I");	                // Run : ID
  fEventCountTree->Branch("bRun_eventcount",        &bRun_eventcount,       "bRun_eventcount/I");         // Run : Total events processed
  std::cout << "StTemplateQAMaker:INFO  - Event count TTree initialized." << std::endl;
  
  // Initialize TObjects that should always be initialized
  
  std::cout << "StTemplateQAMaker:INFO  - Data Histograms initialized." << std::endl;

  
  
  std::cout << "StTemplateQAMaker:INFO  - Initialization successful. " << endl;
  std::cout << "==============================End of StTemplateQAMaker::Init()=============================" << std::endl;

  // Add together all the unused physical constants in 
  //    StRoot/StarClassLibrary/PhysicalConstants.h
  // so that Helen doesn't laugh at me for having warnings in my compilation
  double appeaseHelen = halfpi + pi2 + hbarc_squared + electron_charge + Bohr_radius + alpha_rcl2 + twopi_mc2_rcl2;
  appeaseHelen = appeaseHelen / 2; // So that appeaseHelen is not itself unused
  
  // Pass global file pointers back to what they were before
  gFile = curFile;
  gDirectory = curDirectory;
  return kStOK;
}// End of StTemplateQAMaker::Init



// Initializer for an individual run (called for any new run)
// This is different from Init which runs only once at the start of data processing
// This is where the code checks for bad runs in a relevant bad run list.
// Other functionality could be added as desired.
Int_t StTemplateQAMaker::InitRun(Int_t runnumber) {
  
  // Check for bad runs in bad run list
  if (fBadRunListFileName.CompareTo("") == 0) {
    std::cout << "\033[33mWarning\033[39m in <StTemplateQAMaker::InitRun>: Bad run list has not been set!" << std::endl;
  } else {
    fIsBadRun = false;
    std::ifstream badrunfile(fBadRunListFileName.Data());
    std::string line;
    while (std::getline(badrunfile, line)) {
      if (line.size() < 5 || line[0] == '#') continue;
      
      // Handle both comma deliniated and '\n' delineated lists
      std::stringstream linestream(line);
      std::string entry;
      while (std::getline(linestream,entry,',')) {
        if (runnumber == std::stoi(line)) {
          fIsBadRun = true;
          std::cout << "Skipping bad run :: \033[35m" << runnumber << "\033[39m" << std::endl;
          break;
        }

	if (fIsBadRun) break;
      }
    }
  }// End of check for bad run list
  
  
  // Pass onto StMaker for remaining checks
  return StMaker::InitRun(runnumber);
}// End StTemplateQAMaker::InitRun



// Set bad run list file and check that the file exists
// Note that input should be an absolute directory!
void StTemplateQAMaker::SetBadRunListFileName(TString name) { 
  // Stat file (check that it exists)
  struct stat metadata;
  if (stat(name.Data(), &metadata) != 0) {
    std::cout << "\033[31mError\033[39m in <StTemplateQAMaker::SetBadRunListFileName>: File does not exist!" << std::endl;
    return;
  }
  
  // Check that the file is an absolute directory
  if (name[0] != '/') {
    std::cout << "\033[33mWarning\033[39m in <StTemplateQAMaker::SetBadRunListFileName>: Input file is not an absolute path!";
    std::cout << "This file will not work for submitted jobs. Please set an absolute path /[dirs]/[badrunfile]" << std::endl;
  }
  
  // The file exists and can be set
  fBadRunListFileName = name; 
}// End of StTemplateQAMaker::SetBadRunListFileName()



// Create and store histograms for Primary Vertex reconstruction/quality
void StTemplateQAMaker::BookVertexHistograms() {
  std::cout << "StTemplateQAMaker:INFO  - Booking PV plots in subdirectory \033[31mPrimaryVertexPlots\033[39m of output TFile. " << endl;
  
  // Set up TDirectory within the output file
  TDirectory *dirs[2] = {0};
  dirs[0] = TDirectory::CurrentDirectory(); assert(dirs[0]);
  dirs[0]->cd();
  
  // Make subdirectory "PrimaryVertexPlots" within the parent directory
  if ( !dirs[0]->GetDirectory("PrimaryVertexPlots") ) dirs[0]->mkdir("PrimaryVertexPlots");
  dirs[1] = dirs[0]->GetDirectory("PrimaryVertexPlots"); assert(dirs[1]);
  dirs[1]->cd();
  PrintMem(dirs[1]->GetPath());
  
  // Set up vertex plots in this directory
  
  // End of vertex plot construction
  


  // Report on total used memory in parent directory
  dirs[0]->cd();
  PrintMem(dirs[1]->GetPath());
}// End of StTemplateQAMaker::BookVertexHistograms



// Create and store histograms for reconstructed track information
void StTemplateQAMaker::BookTrackHistograms() {
  std::cout << "StTemplateQAMaker:INFO  - Booking Track info plots in subdirectory \033[31mTrackInfoPlots\033[39m of output TFile. " << endl;
  
  // Set up TDirectory within the output file
  TDirectory *dirs[2] = {0};
  dirs[0] = TDirectory::CurrentDirectory(); assert(dirs[0]);
  dirs[0]->cd();

  // Make subdirectory "TrackInfoPlots" within the parent directory
  if ( !dirs[0]->GetDirectory("TrackInfoPlots") ) dirs[0]->mkdir("TrackInfoPlots");
  dirs[1] = dirs[0]->GetDirectory("TrackInfoPlots"); assert(dirs[1]);
  dirs[1]->cd();
  PrintMem(dirs[1]->GetPath());
  
  // Set up track plots in this directory
  
  // End of track plot construction
  
  
  
  // Report on total used memory in parent directory
  dirs[0]->cd();
  PrintMem(dirs[1]->GetPath());
}// End of StTemplateQAMaker::BookTrackHistograms






// Print information about memory usage
void StTemplateQAMaker::PrintMem(const Char_t *opt) {
  // Get ROOT memory structure
  MemInfo_t info;
  gSystem->GetMemInfo(&info);

  // Report on used memory
  std::cout << opt 
            << "\tMemory : Total = " << info.fMemTotal 
            << "\tUsed = " << info.fMemUsed
            << "\tFree = " << info.fMemFree
            << "\tSwap Total = " << info.fSwapTotal
            << "\tUsed = " << info.fSwapUsed
            << "\tFree = " << info.fSwapFree << std::endl;
}// End StTemplateQAMaker::PrintMem



//----------------------------------------------------------------------------------------------------- Make() 

// The main analysis loop
// This runs for every event
Int_t StTemplateQAMaker::Make() {  
  
  // Skip bad runs set in InitRun
  if (fIsBadRun) return kStOk;

  // Set up pointers to current event in the DSTs
  if (fIsPicoAnalysis) {// PicoDST
    fPicoDst = StPicoDst::instance();
    if (!fPicoDst) return kStOK;
  } else {// MuDST 
    fMuDst = StMuDst::instance();
    if (!fMuDst) return kStOK;
  }// End of pointer set

  //================================================================================= Add QA functionality below
  
  // Event level 0 :: All events
  int cutLevel = 0;
  fEventHist->Fill(cutLevel);
  
  
  if (fIsPicoAnalysis) { //PicoDST
    StPicoEvent* pico_event = fPicoDst->event();  
  
    // Check if the event passes the Vz cut
    double event_Vz = pico_event->vzVpd();
    if (event_Vz < fVertexZcutMin || event_Vz > fVertexZcutMax) return kStOk;


    
    // Isobar dataset
    // See https://online.star.bnl.gov/RunLogRun18/ for trigger IDs
    if (pico_event->isTrigger(600003)) goto run;
    if (pico_event->isTrigger(600001)) goto run;
    if (pico_event->isTrigger(600011)) goto run;
    if (pico_event->isTrigger(600021)) goto run;
    if (pico_event->isTrigger(600031)) goto run;
    return kStOk;
  run:
    
    
    // Event level 1 :: Minbias
    fVertexZHist->Fill(event_Vz);
    fEventHist->Fill(++cutLevel);
 
    // Find the relevant frequency plot for this run
    size_t local_index_run_number = fEMCalRunHistMap->size();
    for (size_t i = 0; i < fEMCalRunHistMap->size(); ++i) {
      if (fEMCalRunHistMap->at(i) == pico_event->runId()) {
        local_index_run_number = i;
        ++fRunEventCount->at(i);
      }
    }// End of run number finding
    
    // Append new histogram if this run does not currently exist
    if (local_index_run_number == fEMCalRunHistMap->size()) {
      fEMCalRunHistMap->push_back(pico_event->runId());
      fRunEventCount->push_back(1);
    
      char buffer_name[100];
      char buffer_title[150];
      std::snprintf(buffer_name, 100, "hTowerFireFreqRun%i",pico_event->runId());
      std::snprintf(buffer_title,150, ";Tower index [1-4800];Fire frequency (threshold %.3f)",fEMCalMinEnergyThreshold);
      fArrayTowerFireFrequency->push_back(new TH1D(buffer_name,buffer_title,4801,0,4801)); // Additional bin to record number of events
    
      std::snprintf(buffer_name, 100, "hTowerFireEnergyFullRun%i",pico_event->runId());
      std::snprintf(buffer_title,150, ";Tower index [1-4800];Tower E [GeV] (threshold %.3f)",fEMCalMinEnergyThreshold);
      fArrayTowerFireEnergyF->push_back(new TH1D(buffer_name,buffer_title,4801,0,4801)); // Additional bin to record number of events
    
      std::snprintf(buffer_name, 100, "hTowerFireEnergyTrnvRun%i",pico_event->runId());
      std::snprintf(buffer_title,150, ";Tower index [1-4800];Tower E_{T} [GeV] (threshold %.3f)",fEMCalMinEnergyThreshold);
      fArrayTowerFireEnergyT->push_back(new TH1D(buffer_name,buffer_title,4801,0,4801)); // Additional bin to record number of events
    }// End of new histogram construction
    
    // Set up class for BEMC mapping
    // The structure of the mapping is very complicated
    // See :: https://drupal.star.bnl.gov/STAR/subsys/bemc/mapping
    St_bemcMapC* btowMap = St_bemcMapC::instance();
    TVector3 pos_PV = pico_event->primaryVertex();
    StThreeVectorF pos_PV_stformat = StThreeVectorF(pos_PV[0],pos_PV[1],pos_PV[2]);

    // Gather data on EMCal tower hits to find hot towers
    bool tower_fire = false;
    fArrayTowerFireFrequency->at(local_index_run_number)->Fill(4800); // bin for keeping track of all events
   // double mapBEMC_index_energy[4800] = { 0 }; // array of tower energies 
    if (fPicoDst->numberOfBTowHits() > 0) for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower) {
      StPicoBTowHit* cTower = fPicoDst->btowHit(i_tower);
      if (!cTower) continue; // Skip if the object does not exist

      // Skip bad towers
      if (cTower->isBad()) continue;  
      
      // Mark raw tower energy for QA plots
      double phi = btowMap->phi(i_tower);
      double eta = btowMap->eta(i_tower); 
      fEMCalRawEnergy->Fill(phi, eta, cTower->energy());
      
      // Compute transverse energy E_T = E / cosh(eta)
      double energy_transverse = cTower->energy() / TMath::CosH(fEmcPosition->getEtaFromVertex(pos_PV_stformat, i_tower + 1)); 
      
      // Record the tower/position map if this hasn't been done already
      if (fEMCalIndexMap->GetEntries() < 4800) fEMCalIndexMap->Fill(phi, eta, i_tower);
      
      
      // Skip towers that fail to meet the energy threshold
      if (energy_transverse < fEMCalMinEnergyThreshold) continue;
      
      // Mark as a fire for this tower
      tower_fire = true;
    // mapBEMC_index_energy[i_tower] = cTower->energy();
      fTowerFireCount->Fill(i_tower);
      
      fEMCalPassEnergyF->Fill(phi, eta, cTower->energy());
      fEMCalPassEnergyT->Fill(phi, eta, energy_transverse);
      fEMCalTowerEnergyFHist->Fill(i_tower, cTower->energy());
      fEMCalTowerEnergyTHist->Fill(i_tower, energy_transverse);
      
      fArrayTowerFireFrequency->at(local_index_run_number)->Fill(i_tower);
      fArrayTowerFireEnergyF->at(local_index_run_number)->Fill(i_tower, cTower->energy());
      fArrayTowerFireEnergyT->at(local_index_run_number)->Fill(i_tower, energy_transverse);
    }// End of bTow selection
    

    // Event level 2 :: Any tower fire
    if (tower_fire) fEventHist->Fill(++cutLevel);
    
    // Perform hadronic correction to check if this removes the rapidity dependence
    // UPDATE : This was not determined to be the effect, 
    // the transverse energy distribution is just nearly flat for |eta| < 1. 
    //
    // This causes the total energy distribution to have a minimum at midrapidity
    // due to convolution with cosh(eta). Hence this is now toggled off.
#if 0
    uint32_t nTracks_global = pico_event->numberOfGlobalTracks();
    for (uint32_t i_track = 0; i_track < nTracks_global; ++i_track) {
      StPicoTrack* pTrack = fPicoDst->track(i_track);
      
      if (!pTrack) continue;
      
      if (!pTrack->isBemcMatchedTrack()) continue;
      	
      int matched_tow_index = pTrack->bemcTowerIndex();
      // Include towers if they are exact/close matches as specified in the class
      // See https://www.star.bnl.gov/webdata/dox/html/classStPicoTrack.html#a89b5a7297850a04b8bdd1cc0620790f8
      //if (!fHadCorrExactTowMatch && matched_tow_index > 0) continue;
      //if (!fHadCorrCloseTowMatch && matched_tow_index < 0) continue;

      // Subtract the momentum of the hadronic track from the matched tower
      mapBEMC_index_energy[std::abs(matched_tow_index) - 1] -= pTrack->gMom().Mag();

      // Check for matched tracks
    }// End of track loop

    // Plot energy of corrected EMCal towers
    for (uint32_t i_tow = 0; i_tow < 4800; ++i_tow) {
      
      if (mapBEMC_index_energy[i_tow] < fEMCalMinEnergyThreshold) continue;
      
      double phi = btowMap->phi(i_tow);
      double eta = btowMap->eta(i_tow);
      fEMCalHadCorrEnergy->Fill(phi, eta, mapBEMC_index_energy[i_tow]);
    }// End of corrected EMCal tower loop
#endif
  }// End PicoDST check
  else { // MuDST
    
  }// End MuDST check
  
  
  //================================================================================= Add QA functionality above
  return kStOK;
}// End of StTemplateQAMaker::Make()



//----------------------------------------------------------------------------------------------------- Finish()

// This macro is called by BFChain when the analysis is finished
// This is where TObjects should be written and files closed
Int_t StTemplateQAMaker::Finish() {
  // change to output file main directory
  fOutputFile->cd();
  
  // Write any objects defined in the analysis scope
  TObjArrayIter it(fWriteList);
  while (TNamed* data_obj = (TNamed*)it.Next()) {
    data_obj->Write(data_obj->GetName(), TObject::kOverwrite);
  }
  
  // Write tree with data from arrays
  fEventCountTree->Write();
  
  // Make directory for run differential data
  if ( !fOutputFile->GetDirectory("ByRun") ) fOutputFile->mkdir("ByRun");
  TDirectory* outdir = fOutputFile->GetDirectory("ByRun"); 
  assert(outdir);
  outdir->cd();

  // Loop over run ids processed in this dataset
  for (size_t i = 0; i < fEMCalRunHistMap->size(); ++i) {
    // Write each data frequency plot to its own directory
    char run_id_str[20];
    snprintf(run_id_str,20,"%i",fEMCalRunHistMap->at(i));
    outdir->mkdir(run_id_str);
    TDirectory* rundiff_dir = outdir->GetDirectory(run_id_str);
    rundiff_dir->cd();

    fArrayTowerFireFrequency->at(i)->Write();
    fArrayTowerFireEnergyF->at(i)->Write();
    fArrayTowerFireEnergyT->at(i)->Write();
    outdir->cd();
    
    // Record data from trees
    bRun_id = fEMCalRunHistMap->at(i);
    bRun_eventcount = fRunEventCount->at(i);
    fEventCountTree->Fill();
  }// End of run ID loop
  
  // Close the file and return
  fOutputFile->Close();

  std::cout << "Test debug (StTemplateQAMaker::Finish)" << std::endl;
  return kStOK;
}// End of StTemplateQAMaker::Finish



//----------------------------------------------------------------------------------------------------- Class Helper Methods
// Note that the methods here should be definitions of the virtual/forward declared methods
// which are included in the class definition StTemplateQAMaker.h. They can be public or
// private methods; Public methods are accessible to other files while private ones 
// can be passed only between methods internal to the class (i.e. other methods in this file)

// A sample helper method
// Note that the method should be declared virtually in the
// header file, where the class implementation is defined!
// 
// This method is "private"
void StTemplateQAMaker::TemplateHelper(/* inputs to the helper function */) {
  // Insert functionality here
  return;
}// End of StTemplateQAMaker::TemplateHelper



//----------------------------------------------------------------------------------------------------- End of StTemplateQAMaker.cxx 
