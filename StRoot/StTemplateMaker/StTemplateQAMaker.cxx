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
	fWriteDataTree(true),                         // Switch for collecting data to TTree
        fEMCalMinEnergyThreshold(0.20),               // Threshold to consider EMCal towers for clustering into jets (in GeV)
	fOutputFileName("output.root"),               // Name of output file where histograms are written
	fOutputFile(nullptr) {                        // TFile pointer to output file
  
  // Write zeros to the location of this object in memory,
  // so that it is not initialized with random data that could cause 
  // issues if random data were accessed on accident. 
  // In principle this is in std namespace but current rcf has GNU implementation instead
  memset(memory_zero_begin, 0, memory_zero_end - memory_zero_begin + 1);
  
  std::cout << "attempting to initialize PID interface..." << std::endl;

  // Set remaining pointers as NULL
  fOutputFile = NULL;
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
  SafeDelete(fSampleTree);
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
  
  // Map to keep track of run #/histogram indexing
  fEMCalRunHistMap = new std::map<Int_t,Int_t>();
  
  
  
  // Set up TTree for run/event information
  // Can be easily modified to include other desired information
  if (fWriteDataTree) { 
    // TTrees must be created after the TFile to store them in the correct directory.
    fSampleTree = new TTree("sample_tree","sample_tree");
    // Overall run/event info (may be repetitions if events have multiple D0 candidates)
    //                 TREE BRANCH NAME           LOCAL ADDRESS           TREE BRANCH TYPE
    fSampleTree->Branch("bRun_id",                &bRun_id,               "bRun_id/I");	                // Run : ID
    fSampleTree->Branch("bEvent_id",              &bEvent_id,             "bEvent_id/I");               // Event : ID
    fSampleTree->Branch("bEvent_Vz",              &bEvent_Vz,             "bEvent_Vz/F");               // Event : vertex z position
    fSampleTree->Branch("bEvent_vertexrank",      &bEvent_vertexrank,     "bEvent_vertexrank/I");       // Event : vertex ranking (more positive is a better PV)
    fSampleTree->Branch("bEvent_refmult",         &bEvent_refmult,        "bEvent_refmult/I");          // Event : Reference Multiplicity in eta [-0.5,0.5]
    fSampleTree->Branch("bEvent_tofmult",         &bEvent_tofmult,        "bEvent_tofmult/I");          // Event : ToF Multiplicity
    std::cout << "StTemplateQAMaker:INFO  - Data TTree initialized." << std::endl;

  }
  
  // Initialize TObjects that should always be initialized
  
  std::cout << "StTemplateQAMaker:INFO  - Data Histograms initialized." << std::endl;

  
  
  std::cout << "StTemplateQAMaker:INFO  - Initialization successful. " << endl;
  std::cout << "==============================End of StTemplateQAMaker::Init()=============================" << std::endl;

  // Pass global file pointers back to what they were before
  gFile = curFile;
  gDirectory = curDirectory;
  return kStOK;
}// End of StTemplateQAMaker::Init



// Initializer for an individual run
// This is different from Init which runs only once at the start of running
// This method runs at the start of each new run, and could be used to check for bad runs (TODO check that this works!)
Int_t StTemplateQAMaker::InitRun(Int_t runumber) {
  // Just pass onto StMaker, 
  // could in principle add other functionality
  return StMaker::InitRun(runumber);
}// End StTemplateQAMaker::InitRun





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
  
  
  // Find the relevant frequency plot for this run
  
  
  
  if (fIsPicoAnalysis) { //PicoDST
    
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
      // TDOD 1d hist of frequency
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
  
  // Write tree if specified
  if(fWriteDataTree) fSampleTree->Write();
  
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
