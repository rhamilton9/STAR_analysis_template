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
// 
// ------------------------------------------------------------------------
// 
// To create a new class using this template it is easiest to use
// terminal commands to replace all instances of StTemplateMaker with 
// the desired new class name. For convenience this is implemented in the 
// local bash script in the base directory for the template analysis,
//
// 	../../changeTemplateName.sh
// 
// ------------------------------------------------------------------------


// Header/base class
#include "StTemplateMaker.h"

// Root classes
#include "TDirectory.h"
#include "TNtuple.h"
#include "TFile.h"
#include "TChain.h"
#include "TNtuple.h"
#include "TTree.h"
#include "TSystem.h"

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

// MuDST classes
#include "StMuDSTMaker/COMMON/StMuDst.h"
#include "StMuDSTMaker/COMMON/StMuTrack.h"

// StRefMult classes
#include "StRefMultCorr/StRefMultCorr.h"
#include "StRefMultCorr/CentralityMaker.h"

// FastJet classes
#include "fastjet/PseudoJet.hh"
#include "fastjet/ClusterSequence.hh"

// StHelperInterface classes
#include "StHelperInterface/StHelperInterface.h"

// Misc C utility
#include <sys/types.h>
#include <sys/stat.h>

// One can include local classes from other packages, so long as they are in the StRoot directory
// Any code or external packages not implemented in StRoot (https://github.com/star-bnl/star-sw/tree/main/StRoot)
// should be stored in the local StRoot directory, like this class which lives in [analysis_dir]/StRoot/StTemplateMaker



// Preprocessor flags to turn on certain features of the template
//#define JET_CLUSTER
#define RECO_DZERO


// Declare ROOT class impelentation
// This labels all contents of this file as body for the class.
//
// Must correspond to ClassDef in header class
ClassImp(StTemplateMaker);


//----------------------------------------------------------------------------------------------------- Constructor
StTemplateMaker::StTemplateMaker(const char *name) : StMaker(name), // Inheritance
// *--- Default initializations for class variables, defined in the header file StTemplateMaker.h
//      These variables can be changed only by interacting with class setters, defined in the header file.
//      Defining these variables here declares them available as external objects to other methods in this file
//      that live outside the class body
	fIsPicoAnalysis(true),                        // Flag for input data format (PicoDST, MuDST) 
        fIsBadRun(false),                             // Flag to skip bad runs
	fCollectTrackHistograms(true),                // Switch for collecting track data histograms
	fCollectPIDHistograms(true),                  // Switch for collecting PID data histograms
	fCollectJetHistograms(true),                  // Switch for collecting Jet data histograms
	fCollectPVHistograms(true),                   // Switch for collecting primary vertex histograms
	fWriteDataTree(false),                         // Switch for collecting data to TTree
        fHasBadTowerList(false),                      // Switch for bad tower list when one is added
        fBadTowerListIsSoftID(false),                 // Flag to denote a bad tower list that is soft ID indexed (i.e. from 1, not 0).
	fOutputFileName("output.root"),               // Name of output file where histograms are written
	fOutputFile(nullptr) {                        // TFile pointer to output file
  
  // Write zeros to the location of this object in memory,
  // so that it is not initialized with random data that could cause 
  // issues if random data were accessed on accident. 
  // In principle this is in std namespace but current rcf has GNU implementation instead
  memset(memory_zero_begin, 0, memory_zero_end - memory_zero_begin + 1);
  
  std::cout << "attempting to initialize PID interface..." << std::endl;

  // Add any initializers that should be run on object creation (i.e. as a constructor)
  fPIDInterface = new StPIDInterface();
  fJetInterface = new StJetInterface();
  
  // Set remaining pointers as NULL
  fOutputFile = NULL;
  fBadRunListFileName = TString("");
}// End StTemplateMaker::Constructor

//----------------------------------------------------------------------------------------------------- Deconstructor

// SafeDelete() all pointers initialized with "new" keyword
// because the memory is not erased outside of the relevant scope
//
// SafeDeleta() checks that the given pointer is not NULL before deleting it.
StTemplateMaker::~StTemplateMaker() {
  // Custom classes
  SafeDelete(fPIDInterface);
  SafeDelete(fJetInterface);

  // Files
  SafeDelete(fOutputFile);
  
  // ROOT objects
  SafeDelete(fSampleHist);
  SafeDelete(fSampleTree);
}// End of StTemplateMaker::~StTemplateMaker



//----------------------------------------------------------------------------------------------------- Init()

// This method is called by StRoot when BFChain is created.
// This is where output files/TObjects (hists, trees) should be initialized
Int_t StTemplateMaker::Init() {
  
  // restore to gFile after booking the plots here
  TFile* curFile = gFile;
  TDirectory* curDirectory = gDirectory;
  
  fOutputFile = new TFile(fOutputFileName, "RECREATE"); 

  // Set jet settings through StJetInterface
  if (fHasBadTowerList) fJetInterface->SetBadTowerList(fBadTowerListFileName, fBadTowerListIsSoftID);
  fJetInterface->SetFullJets();
  fJetInterface->SetJetMinPt(10);
  fJetInterface->SetGhostArea(0.01);
  
  // Set PID settings through StPIDInterface
  if (fHasBadTowerList) fPIDInterface->SetBadTowerList(fBadTowerListFileName, fBadTowerListIsSoftID);
  
  // Set up quality control histograms
  fOutputFile->cd();
  if (fCollectPVHistograms)     BookVertexHistograms();
  if (fCollectTrackHistograms)  BookTrackHistograms();
  if (fCollectPIDHistograms)    BookPIDHistograms();
  if (fCollectJetHistograms)    BookJetHistograms();
  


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
    std::cout << "StTemplateMaker:INFO  - Data TTree initialized." << std::endl;

#ifdef JET_CLUSTER
    fSampleTree->Branch("bJet_nconstituents",     &bJet_nconstituents,    "bJet_nconstituents/I");      // Jet : Number of constituents
    fSampleTree->Branch("bJet_pt",                &bJet_pt,               "bJet_pt/F");                 // Jet : Transverse momentum
    fSampleTree->Branch("bJet_phi",               &bJet_phi,              "bJet_phi/F");                // Jet : Azimuthal angle
    fSampleTree->Branch("bJet_eta",               &bJet_eta,              "bJet_eta/F");                // Jet : Pseudorapidity
    fSampleTree->Branch("bJet_area",              &bJet_area,             "bJet_area/F");               // Jet : Area in phi/eta solid angle space
#endif
  }
  
  // Initialize TObjects that should always be initialized
  fSampleHist = new TH1D("sample_histogram","Sample Hist;x;Counts;",50,-3.0,3.0);
  
  std::cout << "StTemplateMaker:INFO  - Data Histograms initialized." << std::endl;

  
  
  std::cout << "StTemplateMaker:INFO  - Initialization successful. " << endl;
  std::cout << "==============================End of StTemplateMaker::Init()=============================" << std::endl;

  // Pass global file pointers back to what they were before
  gFile = curFile;
  gDirectory = curDirectory;

  // Add together all the unused physical constants in 
  //    StRoot/StarClassLibrary/PhysicalConstants.h
  // so that Helen doesn't laugh at me for having warnings in my compilation
  double appeaseHelen = halfpi + pi2 + hbarc_squared + electron_charge + Bohr_radius + alpha_rcl2 + twopi_mc2_rcl2;
  appeaseHelen = appeaseHelen / 2; // So that appeaseHelen is not itself unused
  
  return kStOK;
}// End of StTemplateMaker::Init



// Initializer for an individual run (called for any new run)
// This is different from Init which runs only once at the start of data processing
// This is where the code checks for bad runs in a relevant bad run list.
// Other functionality could be added as desired.
Int_t StTemplateMaker::InitRun(Int_t runnumber) {
  
  // Check for bad runs in bad run list
  if (fBadRunListFileName.CompareTo("") == 0) {
    std::cout << "\033[33mWarning\033[39m in <StTemplateMaker::InitRun>: Bad run list has not been set!" << std::endl;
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
}// End StTemplateMaker::InitRun



// Set bad run list file and check that the file exists
// Note that input should be an absolute directory!
void StTemplateMaker::SetBadRunListFileName(TString name) { 
  // Stat file (check that it exists)
  struct stat metadata;
  if (stat(name.Data(), &metadata) != 0) {
    std::cout << "\033[31mError\033[39m in <StTemplateMaker::SetBadRunListFileName>: File does not exist!" << std::endl;
    return;
  }
  
  // Check that the file is an absolute directory
  if (name[0] != '/') {
    std::cout << "\033[33mWarning\033[39m in <StTemplateMaker::SetBadRunListFileName>: Input file is not an absolute path!";
    std::cout << "This file will not work for submitted jobs. Please set an absolute path /[dirs]/[badrunfile]" << std::endl;
  }
  
  // The file exists and can be set
  std::cout << "StTemplateMaker:INFO  - Bad run list successfully initialized as \033[31m";
  std::cout << name << "\033[39m." << std::endl;
  fBadRunListFileName = name; 
}// End of StTemplateMaker::SetBadRunListFileName()



// Set bad tower list file and check that the file exists
// Note that input should be an absolute directory!
void StTemplateMaker::SetBadTowerListFileName(TString name,
                                              bool is_SoftID = false) { 
  // Stat file (check that it exists)
  struct stat metadata;
  if (stat(name.Data(), &metadata) != 0) {
    std::cout << "\033[31mError\033[39m in <StTemplateMaker::SetBadTowerListFileName>: File does not exist!" << std::endl;
    return;
  }
  
  // Check that the file is an absolute directory
  if (name[0] != '/') {
    std::cout << "\033[33mWarning\033[39m in <StTemplateMaker::SetBadTowerListFileName>: Input file is not an absolute path!";
    std::cout << "This file will not work for submitted jobs. Please set an absolute path /[dirs]/[badrunfile]" << std::endl;
  }
  
  // The file exists and can be set
  std::cout << "StTemplateMaker:INFO  - Bad EMCal tower list successfully initialized as \033[31m";
  std::cout << name << "\033[39m." << std::endl;
  fHasBadTowerList = true;
  fBadTowerListIsSoftID = is_SoftID;
  fBadTowerListFileName = name; 
}// End of StTemplateMaker::SetBadTowerListFileName()



// Plot bookers
void StTemplateMaker::BookPIDHistograms() { fPIDInterface->BookPIDHistograms();   return;}
void StTemplateMaker::BookJetHistograms() { fJetInterface->BookJetHistograms();   return;}



// Create and store histograms for Primary Vertex reconstruction/quality
void StTemplateMaker::BookVertexHistograms() {
  std::cout << "StTemplateMaker:INFO  - Booking PV plots in subdirectory \033[31mPrimaryVertexPlots\033[39m of output TFile. " << endl;
  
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
}// End of StTemplateMaker::BookVertexHistograms



// Create and store histograms for reconstructed track information
void StTemplateMaker::BookTrackHistograms() {
  std::cout << "StTemplateMaker:INFO  - Booking Track info plots in subdirectory \033[31mTrackInfoPlots\033[39m of output TFile. " << endl;
  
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
}// End of StTemplateMaker::BookTrackHistograms






// Print information about memory usage
void StTemplateMaker::PrintMem(const Char_t *opt) {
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
}// End StTemplateMaker::PrintMem



//----------------------------------------------------------------------------------------------------- Make() 

// The main analysis loop
// This runs for every event
Int_t StTemplateMaker::Make() {  
  
  // Skip bad runs set in InitRun
  if (fIsBadRun) return kStOk;

  // Set up pointers to current event in the DSTs
  if (fIsPicoAnalysis) {// PicoDST
    fPicoDst = StPicoDst::instance();
    if (!fPicoDst) return kStOK;
    return MakePicoDst();
  }
  
  // Otherwise, MuDST 
  fMuDst = StMuDst::instance();
  if (!fMuDst) return kStOK;
  return MakeMuDst();
}// End of StTemplateMaker::Make()



// The main analysis loop for PicoDST
// PicoDST and MuDST must be separated since
// they have slightly different information and 
// method names (do not inherit some larger class)
//
// Assumes the member fPicoDst points to a valid picoDst
Int_t StTemplateMaker::MakePicoDst() {  
  StPicoEvent* pico_event = fPicoDst->event();
  if (!pico_event) return kStOk;
  
  //================================================================================= Add analysis functionality below (PicoDst)
  
  if (fSampleHist->GetEntries() == 0) std::cout << "Hello world!" << std::endl;
  fSampleHist->FillRandom("gaus", 1);
  
  // Perform some vertex quality cuts
  // TODO interface
  TVector3 pos_PV = pico_event->primaryVertex();
  if (bEvent_Vz <= -35.0 || bEvent_Vz >= 25.0 ||
      TMath::Hypot(pos_PV[0], pos_PV[1]) >= 2.0) return kStOk;
    
  // Isobar dataset triggers
  // See https://online.star.bnl.gov/RunLogRun18/ for trigger IDs
  // MinBias
  if (pico_event->isTrigger(600003)) goto runPico;
  if (pico_event->isTrigger(600001)) goto runPico; 
  if (pico_event->isTrigger(600011)) goto runPico;
  if (pico_event->isTrigger(600021)) goto runPico;
  if (pico_event->isTrigger(600031)) goto runPico;
  return kStOk;
runPico:
  

  // Sample functionality :: Jet reconstruction
#ifdef JET_CLUSTER
  // Pass into jet interface to perform jet clustering
  fJetInterface->ClusterPicoJets(fPicoDst);
#endif
  
  // Sample functionality :: D0 meson reconstruction
#ifdef RECO_DZERO
  fPIDInterface->ReconstructDzeroPico(fPicoDst);
#endif
  
  // Write relevant parameters from PicoDST to TTree for EBE analysis
  if (fWriteDataTree) {
    StPicoEvent* pico_event = fPicoDst->event();

    bRun_id = pico_event->runId();
    bEvent_id = pico_event->eventId();
    bEvent_Vz = pico_event->vzVpd();
    bEvent_vertexrank = pico_event->ranking(); // PV rank, for pileup identification
    bEvent_refmult = pico_event->refMult();
    bEvent_tofmult = pico_event->btofTrayMultiplicity();

    fSampleTree->Fill();
  }// End of tree write

  //================================================================================= Add analysis functionality above (PicoDst) 

  return kStOK;
}// End of StTemplateMaker::MakePicoDst



// The main analysis loop for MuDST
// PicoDST and MuDST must be separated since
// they have slightly different information and 
// method names (do not inherit some larger class)
//
// Assumes the member fMuDst points to a valid picoDst
Int_t StTemplateMaker::MakeMuDst() {  
  StMuEvent* mu_event = fMuDst->event();
  
  //================================================================================= Add analysis functionality below (MuDst)
  if (fSampleHist->GetEntries() == 0) std::cout << "Hello world!" << std::endl;
  fSampleHist->FillRandom("gaus", 1);
    
  // Write relevant parameters from MuDST to TTree for EBE analysis
  if (fWriteDataTree) {
    // Loop over all candidate primary vertices
    for(uint32_t i_PV = 0; i_PV < fMuDst->numberOfPrimaryVertices(); i_PV++) {
      StMuPrimaryVertex* vertex = fMuDst->primaryVertex(i_PV);
      if(!vertex) continue;
      
      bRun_id = mu_event->runId();
      bEvent_id = mu_event->eventId();
      bEvent_Vz = mu_event->vpdVz();
      bEvent_vertexrank = vertex->ranking(); // PV rank, for pileup identification
      bEvent_refmult = mu_event->refMult(i_PV);
      bEvent_tofmult = mu_event->btofTrayMultiplicity();
    }// End of PV loop
    
    fSampleTree->Fill();
  }// End of tree write

  //================================================================================= Add analysis functionality above (MuDst) 

  return kStOK;
}// End of StTemplateMaker::MakeMuDst



//----------------------------------------------------------------------------------------------------- Finish()

// This macro is called by BFChain when the analysis is finished
// This is where TObjects should be written and files closed
Int_t StTemplateMaker::Finish() {
  // change to output file main directory
  fOutputFile->cd();
  
  // Write objects from helper interface
  if (fCollectPIDHistograms) fPIDInterface->WritePIDHistograms();
  if (fCollectJetHistograms) fJetInterface->WriteJetHistograms();
  
  // Write any objects defined in the analysis scope
  fSampleHist->Write();

  if(fWriteDataTree) fSampleTree->Write();
  
  // Close the file and return
  fOutputFile->Close();

  std::cout << "Test debug (StTemplateMaker::Finish)" << std::endl;
  return kStOK;
}// End of StTemplateMaker::Finish



//----------------------------------------------------------------------------------------------------- Class Helper Methods
// Note that the methods here should be definitions of the virtual/forward declared methods
// which are included in the class definition StTemplateMaker.h. They can be public or
// private methods; Public methods are accessible to other files while private ones 
// can be passed only between methods internal to the class (i.e. other methods in this file)

// A sample helper method
// Note that the method should be declared virtually in the
// header file, where the class implementation is defined!
// 
// This method is "private"
void StTemplateMaker::TemplateHelper(/* inputs to the helper function */) {
  // Insert functionality here
  return;
}// End of StTemplateMaker::TemplateHelper



//----------------------------------------------------------------------------------------------------- End of StTemplateMaker.cxx 
