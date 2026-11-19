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
class StEmcPosition;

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
  StEmcPosition*                        fEmcPosition;                                   // Class for getting certain BEMC info
  
  // TObject pointers array for efficient writing
  TObjArray* fWriteList;
  
  // Misc histograms
  TH1D*                                 fVertexZHist;                                   // Histogram of PV z position

  // Histograms for Hot Tower QA
  TH1D*                                 fEventHist;                                     // Histogram for recording events at various levels
  TH1D*                                 fTowerFireCount;                                // Histogram for keeping record of the number of fires in each tower
  TH2D*                                 fEMCalIndexMap;                                 // Histogram for keeping track of eta/phi mapping of tower index
  TH2D*                                 fEMCalRawEnergy;                                // Total energy in each EMCal tower with no cuts
  TH2D*                                 fEMCalPassEnergyF;                              // Total energy in each EMCal tower after cuts
  TH2D*                                 fEMCalPassEnergyT;                              // Total transverse energy in each EMCal tower after cuts
  TH2D*                                 fEMCalHadCorrEnergy;                            // Total energy in each EMCal tower after hadronic correction
  TH2D*                                 fEMCalTowerEnergyFHist;                         // 2D histogram of energy deposition in each EMCal tower
  TH2D*                                 fEMCalTowerEnergyTHist;                         // 2D histogram of transverse energy deposition in each EMCal tower

  
  std::vector<TH1D*>*                   fArrayTowerFireFrequency;                       // Array of frequencies for EMCal tower firing divided by run
  std::vector<TH1D*>*                   fArrayTowerFireEnergyF;                         // Array of EMCal tower energy divided by run
  std::vector<TH1D*>*                   fArrayTowerFireEnergyT;                         // Array of EMCal tower transverse energy divided by run
  std::vector<int>*                     fEMCalRunHistMap;                               // Map to keep track of run number/histogram indexing
  std::vector<int>*                     fRunEventCount;                                 // Keep track of the number of events in each run
  TTree*                                fEventCountTree;                                // Sample tree
  
  // *--------------- TTree Hooks ::
  
  // *-- Run level
  
  int bRun_id;                          // Tree branch hook : run ID
  int bRun_eventcount;                  // Tree branch hook : run event count

  // *----------- END class variables with bitwise overwrite
  Char_t memory_zero_end[1];
  

  // *----------- BEGIN class variables with default initializers
  // Variables which are initialized in the constructor with a default value should be defined here,
  // so that they are not overwritten by zeros in the memory
  
  // Class behavior flags
  Bool_t fIsPicoAnalysis;
  Bool_t fIsBadRun;
  Bool_t fCollectTrackHistograms;
  Bool_t fCollectPIDHistograms;
  Bool_t fCollectJetHistograms;
  Bool_t fCollectPVHistograms;
  
  // Values for cuts and other operations
  double   fVertexZcutMin;
  double   fVertexZcutMax;
  double   fEMCalMinEnergyThreshold; // Threshold to consider EMCal towers for clustering into jets (in GeV)

  // Output data files/formatting
  TString fBadRunListFileName;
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
  void SetVertexZcutMin(double min)             { fVertexZcutMin = min; }
  void SetVertexZcutMax(double max)             { fVertexZcutMax = max; }
  void SetMECalMinEnergyThreshold(double min)   { fEMCalMinEnergyThreshold = min; } 
  void SetOutputFileName(TString name)          { fOutputFileName = name; }
  virtual void SetBadRunListFileName(TString name);

  // Getters
  TFile* GetOutputFile() 			{ return fOutputFile; }
  
  // Declare ROOT class definition
  ClassDef(StTemplateQAMaker,0)
};

#endif // STAR_StTemplateQAMaker
