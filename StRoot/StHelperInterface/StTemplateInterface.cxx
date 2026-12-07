// ------------------------------------------------------------------------
//
// STAR Interfacing helper class template
// Made by R. Hamilton Dec. 6th, 2026 by studing other codes including:
//   * StKFParticleInterface by Yuri Fisyak, Maksym Zyzak, (others?)
// No GenAI tools were used in the making of this file!
//
// Changelog: 
//   - Dec. 6th, 2026 : Created StTemplateInterface class as a base file to make new interfaces
// 
// ------------------------------------------------------------------------

// Compiler flags to avoid recompiling/redefining the classes
#ifndef STAR_StTemplateInterface
#define STAR_StTemplateInterface

// Header/base class
#include "StTemplateInterface.h"

// Root classes
#include "TClass.h"
#include "TDirectory.h"
#include "TNtuple.h"
#include "TFile.h"
#include "TChain.h"
#include "TNtuple.h"
#include "TTree.h"
#include "TSystem.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TRandom.h"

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

// Misc STAR classes
#include "StDetectorDbMaker/St_bemcMapC.h"
#include "StEmcUtil/projection/StEmcPosition.h"
#include "StRefMultCorr/StRefMultCorr.h"
#include "StRefMultCorr/CentralityMaker.h"

// One can include local classes from other packages, so long as they are in the StRoot directory
// Any code or external packages not implemented in StRoot (https://github.com/star-bnl/star-sw/tree/main/StRoot)
// should be stored in the local StRoot directory, like this class which lives in [analysis_dir]/StRoot/StTemplateInterface



// Declare ROOT class impelentation
// This labels all contents of this file as body for the class.
//
// Must correspond to ClassDef in header class
ClassImp(StTemplateInterface);

// Global pointer to current StTemplateInterface
StTemplateInterface* gStTemplateInterface;

//----------------------------------------------------------------------------------------------------- Constructor
StTemplateInterface::StTemplateInterface() :
// *--- Default initializations for class variables, defined in the header file StTemplateInterface.h
//      These variables can be changed only by interacting with class setters, defined in the header file.
//      Defining these variables here declares them available as external objects to other methods in this file
//      that live outside the class body
        fMaxRapidity(1.0),                            // Maximum (pseudo)rapidity range to accept tracks
	fCollectHistograms(true),                     // Switch for collecting data histograms
	fOutputFile(nullptr) {                        // TFile pointer to output file
  // Set global pointer to &this on construction
  gStTemplateInterface = this;
  
  std::cout << "StTemplateInterface:INFO  - Initializing [Template] helper for [helper purpose]." << endl;

  // Write zeros to the location of this object in memory,
  // so that it is not initialized with random data that could cause 
  // issues if random data were accessed on accident. 
  // In principle this is in std namespace but current rcf has GNU implementation instead
  memset(memory_zero_begin, 0, memory_zero_end - memory_zero_begin + 1);
  
  // *--------- Any initializers with good default definitions

  // Add any initializers that should be run on object creation (i.e. as a constructor)
  fOutputFile = gFile;

  
  // *--------- Misc Initializers
  
  // Add together all the unused physical constants in 
  //    StRoot/StarClassLibrary/PhysicalConstants.h
  // so that Helen doesn't laugh at me for having warnings in my compilation
  double appeaseHelen = halfpi + pi2 + hbarc_squared + electron_charge + Bohr_radius + alpha_rcl2 + twopi_mc2_rcl2;
  appeaseHelen = appeaseHelen / 2; // So that appeaseHelen is not itself unused
  
  
  // *--------- Info print and end of constructor

}// End StTemplateInterface::Constructor



//----------------------------------------------------------------------------------------------------- Deconstructor



// SafeDelete() all pointers initialized with "new" keyword
// because the memory is not erased outside of the relevant scope
//
// SafeDelete() checks that the given pointer is not NULL before deleting it.
StTemplateInterface::~StTemplateInterface() {
  SafeDelete(fOutputFile);

}// End of StTemplateInterface::~StTemplateInterface



//----------------------------------------------------------------------------------------------------- Plot Setup

// Create and store histograms for Primary Vertex reconstruction/quality
void StTemplateInterface::BookHistograms() {
  std::cout << "StTemplateInterface:INFO  - Booking plots in subdirectory \033[31mTemplatePlots\033[39m of output TFile. " << endl;
  
  // Set up TDirectory within the output file
  TDirectory *dirs[2] = {0};
  dirs[0] = TDirectory::CurrentDirectory(); 
  assert(dirs[0]);
  dirs[0]->cd();
  
  // Make subdirectory "TemplatePlots" within the parent directory
  if ( !dirs[0]->GetDirectory("TemplatePlots") ) dirs[0]->mkdir("TemplatePlots");
  dirs[1] = dirs[0]->GetDirectory("TemplatePlots"); 
  assert(dirs[1]);
  dirs[1]->cd();
  
  // Set up plots in this directory
  fWriteList = new TObjArray();

  // Histogram name/title buffers
  char buffer_name[100];
  char buffer_title[150];
  
  // Distribution of rho (underlying event median pt / solid angle Area)
  std::snprintf(buffer_name, 100, "hTemplate");
  std::snprintf(buffer_title,150, "Template Histogram;x;Count");
  fSampleHistogram      = new TH1D(buffer_name,buffer_title, 100, -10, 10);
  fWriteList->AddLast(fSampleHistogram);
  
  // duplicate the above code block and add THNX as class member object in header file
  // the histograms can then be filled in the other methods of the class, 
  // and will automatically be written to the desired subdirectory of the output TFile.
  // -R

  // Return to parent directory
  dirs[0]->cd();
  return;
}// End of StTemplateInterface::BookHistograms



// Write jet plots to output TDirectory
void StTemplateInterface::WriteHistograms() {
  TDirectory* holddir = TDirectory::CurrentDirectory();
  
  // Check that the directory exists
  TDirectory* outdir = holddir->GetDirectory("TemplatePlots"); 
  assert(outdir);
  outdir->cd();

  // Write TObjects to TemplatePlots directory
  TObjArrayIter it(fWriteList);
  while (TNamed* data_obj = (TNamed*)it.Next()) {
    data_obj->Write(data_obj->GetName(), TObject::kOverwrite);
  }
  
  // return to base directory
  holddir->cd();
  return;
}// End of StTemplateInterface::WriteHistograms


//----------------------------------------------------------------------------------------------------- User methods here




// Add methods here, with virtual definitions in header class
// Here is an example :: 
// -R
void StTemplateInterface::TemplateRoutine() {
  
  if (fCollectHistograms) fSampleHistogram->Fill(gRandom->Gaus());
  
  return;
}// End of StTemplateInterface::TemplateRoutine


//----------------------------------------------------------------------------------------------------- End of StTemplateInterface.cxx 

#endif // STAR_StTemplateInterface
