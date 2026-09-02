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
  SafeDelete(fSampleHist);
  SafeDelete(fEventCountTree);
  SafeDelete(fEMCalRawEnergy);
  SafeDelete(fEMCalPassEnergy);
  
  // Arrays
  for (size_t i = 0; i < fArrayTowerFireFrequency->size(); ++i) {
    SafeDelete(fArrayTowerFireFrequency->at(i));
  }
  fArrayTowerFireFrequency->clear();
  
  SafeDelete(fArrayTowerFireFrequency);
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
  
  // Sample histogram
  std::snprintf(buffer_name, 100, "hSample");
  std::snprintf(buffer_title,150, "SampleHist;x;Counts");
  fSampleHist = new TH1D(buffer_name,buffer_title,50,-5.0,5.0);
  fWriteList->AddLast(fSampleHist);

  // Total energy in each EMCal tower before hadronic correction
  std::snprintf(buffer_name, 100, "hEMCalRawEnergy");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total Raw EMCal energy");
  fEMCalRawEnergy           = new TH2D(buffer_name, buffer_title, 240, 0, TMath::TwoPi(), 20, -1.0, 1.0);
  fWriteList->AddLast(fEMCalRawEnergy);
  
  // Total energy in each EMCal tower after hadronic correction
  std::snprintf(buffer_name, 100, "hEMCalPassEnergy");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total Hadronic Corrected EMCal energy");
  fEMCalPassEnergy       = new TH2D(buffer_name, buffer_title, 240, 0, TMath::TwoPi(), 20, -1.0, 1.0);
  fWriteList->AddLast(fEMCalPassEnergy);
  
  // Array of frequencies for EMCal tower firing in each run
  fArrayTowerFireFrequency = new std::vector<TH1D*>();
  
  // Map to keep track of run #/histogram indexingi
  fEMCalRunHistMap = new std::vector<int>();
  fRunEventCount = new std::vector<int>();
  
  std::cout << "\033[37mInitialized vectors!!\033[39m" << std::endl;
  
  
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
  
  // Sample histograms
  if (fSampleHist->GetEntries() == 0) std::cout << "Hello world!" << std::endl;
  fSampleHist->FillRandom("gaus", 1);
  
  
  if (fIsPicoAnalysis) { //PicoDST
    StPicoEvent* pico_event = fPicoDst->event();  
    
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
      fArrayTowerFireFrequency->push_back(new TH1D(buffer_name,buffer_title,4800,1,4801));
    }
    
    // Gather data on EMCal tower hits to find hot towers
    for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower) {
      StPicoBTowHit* cTower = fPicoDst->btowHit(i_tower);
      
      // Skip bad/hot towers
      if (cTower->isBad()) continue;
      
      // Mark raw tower energy for QA plots
      double x = fEMCalRawEnergy->GetXaxis()->GetBinCenter(i_tower / 20 + 1);
      double y = fEMCalRawEnergy->GetYaxis()->GetBinCenter(i_tower % 20 + 1);
      fEMCalRawEnergy->Fill(x, y, cTower->energy());
      
      // Skip towers that fail to meet the energy threshold
      if (cTower->energy() < fEMCalMinEnergyThreshold) continue;
      
      // Mark as a fire for this tower
      fEMCalPassEnergy->Fill(x, y, cTower->energy());
      fArrayTowerFireFrequency->at(local_index_run_number)->Fill(i_tower);
    }// End of bTow selection
    
    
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
    outdir->cd();
    
    // Record dat afrom trees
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
