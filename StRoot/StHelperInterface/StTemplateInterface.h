// ------------------------------------------------------------------------
//
// STAR Jet clustering helper class 
// Made by R. Hamilton Aug. 19, 2026 by studing other codes including:
//   * StKFParticleInterface by Yuri Fisyak, Maksym Zyzak, (others?)
//   * This code uses FastJet extensively: https://www.fastjet.fr
// No GenAI tools were used in the making of this file!
//
// Changelog: 
//   - Aug. 20, 2026 : Created StTemplateInterface class for jet reco handling
//   - Aug. 21, 2026 : Added rho*A subtraction
//   - Aug. 28, 2026 : Added hadronic correction
// 
// ------------------------------------------------------------------------

// Compiler flags to avoid recompiling/redefining the classes
#ifndef STAR_StTemplateInterface_h
#define STAR_StTemplateInterface_h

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
class StEmcPosition;
class StRefMultCorr;

// Static variables used elsewhere in the class 



// ----------------------------------------------------------- Class definition
class StTemplateInterface : public TObject {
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
  // -R
  Char_t memory_zero_begin[1];
  
  // Add class variables here that should be written as zero under the 
  // default constructor, e.g. pointers to objects that may not be used
  // or where it is dangerous to have random data on initialization. 
  // Input data files
  StMuDst*                         	fMuDst; 					// Pointer to MuDST file to read
  StPicoDst*                        	fPicoDst;                          		// Pointer to PicoDST file to read
  
  // TObject pointers
  TObjArray*                            fWriteList;                                     // TList for automatically handling plot writing
  
  // Background hists
  TH1D*                                 fSampleHistogram;                               // Histograms for [add purpose here]

  // *----------- END class variables with bitwise overwrite
  Char_t memory_zero_end[1];
  

  // *----------- BEGIN class variables with default initializers
  // Variables which are initialized in the constructor with a default value should be defined here,
  // so that they are not overwritten by zeros in the memory
  // -R
  
  // Settings that take numerical values
  double   fMaxRapidity;             // Maximum (pseudo)rapidity range to accept tracks

  // Class behavior flags
  Bool_t   fCollectHistograms;    // Control whether the code writes summary histograms

  // In/Output data files/formatting
  TFile*   fOutputFile;
  
public: 
  // Public class variables
  

  // Public class methods
  virtual void TemplateRoutine();

  // Constructor
  StTemplateInterface();
  // Destructor
  virtual       ~StTemplateInterface();
  // Plotting, QA, debug, memory, etc. utility
  void           BookHistograms();
  void           WriteHistograms();
  // Simple Setters
  void SetMaxRapidity(double max_rap)           { fMaxRapidity = max_rap; }
  void SetCollectHistograms(bool fHist)         { fCollectHistograms = fHist; }
  void SetOutputFile(TFile* newfile)            { fOutputFile = newfile; }

  // Getters
  TFile* GetOutputFile() 			{ return fOutputFile; }
  
  // Declare ROOT class definition
  ClassDef(StTemplateInterface,1)
};

#endif // STAR_StTemplateInterface
