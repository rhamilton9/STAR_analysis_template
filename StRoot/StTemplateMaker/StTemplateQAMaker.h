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
// terminal commands to replace all instances of StTemplateQAMaker with 
// the desired new class name. For convenience this is implemented in the 
// local bash script in the base directory for the template analysis,
//
// 	../../changeTemplateName.sh
// 
// ------------------------------------------------------------------------

// Compiler flags to avoid recompiling/redefining the classes
#ifndef STAR_StTemplateQAMaker
#define STAR_StTemplateQAMaker

// Inclusions necessary for the header file
#ifndef StMaker_H
#include "StMaker.h" // STAR base maker header
#endif

// Additional classes
#include "TMVA/Reader.h"

// Other compiler, debug flags



// Classes that should also be recognized in the
// class implentation, but don't need to be included here
// (Part of the weirdness for ROOT ClassDef/ClassImp?)

// ROOT classes
class TNtuple;
class TFile;
class TChain;
class TTree;
class TH1D;
class TH2D;
class TString;

// STAR classes
class StPicoDst;
class StMuDst;
class StRefMultCorr;


// Static variables used elsewhere in the class 
class StPIDInterface;
class StJetInterface;


// ----------------------------------------------------------- Class definition
class StTemplateQAMaker : public StMaker {
private:
  
  // *----------- BEGIN class variables with bitwise overwrite
  // The pointer to this array points to the location in memory where 
  // the local class variables of this object will be stored. This
  // will be used in the constructor to overwrite these initial values
  // as zero when the object is initialized, in a bitwise manner rather
  // than by iterating over each object which would be tedious.
  //
  // All variables which don't have sensible default definitions should
  // be instantiated within this overwrite window. 
  Char_t memory_zero_begin[1];
  
  // Add class variables here that should be written as zero under the 
  // default constructor, e.g. pointers to objects that may not be used
  // or where it is dangerous to have random data on initialization. 
  // Input data files
  StMuDst*                         	fMuDst; 					// Pointer to MuDST file to read
  StPicoDst*                        	fPicoDst;                          		// Pointer to PicoDST file to read
  
  // TObject pointers array for efficient writing
  TObjArray* fWriteList;
  
  // Sample pointers
  TH1D*					fSampleHist;                                    // Sample histogram
  TTree*                                fSampleTree;					// Sample tree
  
  // Histograms for Hot Tower QA
  TH1D*                                 fRunEventCount;                                 // Keep track of the number of events in each run
  TH2D*                                 fEMCalRawEnergy;                                // Total energy in each EMCal tower with no cuts
  TH2D*                                 fEMCalPassEnergy;                               // Total energy in each EMCal tower after cuts
  std::vector<TH1D*>*                   fArrayTowerFireFrequency;                       // Array of frequencies for EMCal tower firing in each run
  std::map<Int_t,Int_t>*                fEMCalRunHistMap;                               // Map to keep track of run #/histogram indexing
  
  // *--------------- TTree Hooks ::
  
  // *-- Run level
  
  int bRun_id;                     	// Tree branch hook : run ID
  
  // *-- Event level
  
  int 		bEvent_id;              // Tree branch hook : Event ID
  float 	bEvent_Vx;		// Tree branch hook : Event primary vertex x-coordinate
  float 	bEvent_Vy; 		// Tree branch hook : Event primary vertex y-coordinate
  float 	bEvent_Vr;		// Tree branch hook : Event primary vertex radial coordinate
  float 	bEvent_Vz;		// Tree branch hook : Event primary vertex z-coordinate
  float 	bEvent_Vxerr;		// Tree branch hook : Event primary vertex x error
  float 	bEvent_Vyerr;		// Tree branch hook : Event primary vertex y error
  float 	bEvent_Vrerr;		// Tree branch hook : Event primary vertex radial error
  float 	bEvent_Vzerr;		// Tree branch hook : Event primary vertex z error
  int           bEvent_vertexrank;      // Tree branch hook : Primary vertex rank
  int 		bEvent_refmult;		// Tree branch hook : Event refmult     
  int 		bEvent_tofmult;         // Tree branch hook : Event tofmult
  
  // Tes jet clustering
  int bJet_nconstituents;
  float bJet_pt;
  float bJet_phi;
  float bJet_eta;
  float bJet_area;

  // *----------- END class variables with bitwise overwrite
  Char_t memory_zero_end[1];
  

  // *----------- BEGIN class variables with default initializers
  // Variables which are initialized in the constructor with a default value should be defined here,
  // so that they are not overwritten by zeros in the memory
  
  // Class behavior flags
  Bool_t fIsPicoAnalysis;
  Bool_t fCollectTrackHistograms;
  Bool_t fCollectPIDHistograms;
  Bool_t fCollectJetHistograms;
  Bool_t fCollectPVHistograms;
  Bool_t fWriteDataTree;
  
  // Values for cuts and other operations
  double   fEMCalMinEnergyThreshold; // Threshold to consider EMCal towers for clustering into jets (in GeV)

  // Output data files/formatting
  TString fOutputFileName;
  TFile* fOutputFile;
  
  
  // Private class methods -- must be defined and can only be accessed within StTemplateQAMaker.cxx
  void TemplateHelper();
  

public: 
  // Public class variables
  

  // Public class methods -- functions available outside of StTempalteMaker.cxx
  
  // Constructor
  StTemplateQAMaker(const char *name="TemplateQA"); // Name inherited from StMaker, hook for finding in BFC
  // Destructor
  virtual       ~StTemplateQAMaker();
  // StMaker key hooks
  virtual Int_t Init();
  virtual Int_t InitRun(Int_t runumber);
  virtual Int_t Make();
  virtual Int_t Finish();
  Bool_t        Check();
  // Plotting, QA, debug, memory, etc. utility
  void           BookVertexHistograms();
  void           BookTrackHistograms();
  static void    PrintMem(const Char_t *opt = "");
  // Setters
  void SetAnalysePicoDst() 			{ fIsPicoAnalysis = true;  }
  void SetAnalyseMuDst()   			{ fIsPicoAnalysis = false; } 
  void SetCollectTrackHistograms() 		{ fCollectTrackHistograms = true; }
  void SetCollectPIDHistograms() 		{ fCollectPIDHistograms = true; }
  void SetCollectJetHistograms() 		{ fCollectJetHistograms = true; }
  void SetCollectPVHistograms() 		{ fCollectPVHistograms = true; }
  void SetMECalMinEnergyThreshold(double min)   { fEMCalMinEnergyThreshold = min; } 
  void SetOutputFileName(TString name)          { fOutputFileName = name; }

  // Getters
  TFile* GetOutputFile() 			{ return fOutputFile; }
  
  // Declare ROOT class definition
  ClassDef(StTemplateQAMaker,0)
};

#endif // STAR_StTemplateQAMaker
