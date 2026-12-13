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
// terminal commands to replace all instances of StPIDInterface with 
// the desired new class name. For convenience this is implemented in the 
// local bash script in the base directory for the template analysis,
//
// 	../../changeTemplateName.sh
// 
// ------------------------------------------------------------------------

// Compiler flags to avoid recompiling/redefining the classes
#ifndef STAR_StPIDInterface
#define STAR_StPIDInterface

#ifdef HLTCA_STANDALONE
#include "RootTypesDef.h"
#else
#include "TObject.h"
#endif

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

// Other classes
class StEmcPosition;


// Static variables used elsewhere in the class 




// ----------------------------------------------------------- Class definition
class StPIDInterface : public TObject {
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
  
  // Bad tower trackers
  Bool_t fIsBadTower[4800];
  
  // TObject pointers
  TObjArray* fWriteList;
  
  // TObject pointers
  
  TH2D*					fHistTPCdEdX[9];                                // TPC energy loss PID
  TH2D*					fHistTOFBeta[9];                                // TOF 1/beta PID
  TH2D*					fHistTOFMass[9];                                // TOF mass PID
  TH1D*					fHistMassPiNeutral;                             // Recostructed Pi0 invariant mass
  TH1D*					fHistMassRhoCharged;                            // Recostructed Rho+ invariant mass
  TH2D*					fHistMassRhoChargedComposite;                   // Recostructed Pi0, Rho+ 2D histogram
  TH1D*					fHistMassDNeutral;                              // Recostructed D0 invariant mass
  
  // *----------- END class variables with bitwise overwrite
  Char_t memory_zero_end[1];
  

  // *----------- BEGIN class variables with default initializers
  // Variables which are initialized in the constructor with a default value should be defined here,
  // so that they are not overwritten by zeros in the memory
  
  // PID settings that take numerical values
  double   fMaxRapidity;             // Maximum (pseudo)rapidity range to accept tracks
  double   fEMCalMinEnergyThreshold; // Threshold to consider EMCal towers for clustering into jets (in GeV)
  double   fHadCorrCoeff;            // Fraction of charged track energy to subtract from EMCal towers
  
  // Class behavior flags
  Bool_t fCollectPIDHistograms;
  Int_t  fdEdXMode;                  // Control using regular (1) or corrected (2) dEdX

  // Output data files/formatting
  TFile* fOutputFile;
  
  
  // Private class methods -- must be defined and can only be accessed within StPIDInterface.cxx
  

public: 
  // Public class variables
  

  // Public class methods -- functions available outside of StPIDInterface.cxx
  virtual void WritePIDHistograms();
  
  // PID definitions and setup
  virtual void SetBadTowerList(TString file, bool is_SoftID);
  
  // Key functionality
  virtual int ReconstructDzeroPico(StPicoDst* picoDst);

  // Constructor
  StPIDInterface();
  // Destructor
  virtual       ~StPIDInterface();
  // Plotting, QA, debug, memory, etc. utility
  void           BookPIDHistograms();
//  static void    PrintMem(const Char_t *opt = "");
  // Setters
  void SetUncorrecteddEdX()                     { fdEdXMode = 1; }
  void SetCorrecteddEdX()                       { fdEdXMode = 2; }
  void SetCollectPIDHistograms() 		{ fCollectPIDHistograms = true; }
  void SetMaxRapidity(double max_rap)           { fMaxRapidity = max_rap; }
  void SetMECalMinEnergyThreshold(double min)   { fEMCalMinEnergyThreshold = min; } 
  void SetHadronicCorrectionCoeff(double c)     { fHadCorrCoeff = c; }
  void SetOutputFile(TFile* newfile)            { fOutputFile = newfile; }

  // Getters
  TFile* GetOutputFile() 			{ return fOutputFile; }
  
  // Declare ROOT class definition
  ClassDef(StPIDInterface,1)
};

#endif // STAR_StPIDInterface
