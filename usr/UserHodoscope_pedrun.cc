// -*- C++ -*-

#include "VEvent.hh"

#include "ConfMan.hh"
#include "DetectorID.hh"
#include "RMAnalyzer.hh"
#include "HodoParamMan.hh"
#include "HodoPHCMan.hh"
#include "HodoRawHit.hh"
#include "RawData.hh"
#include "RootHelper.hh"
#include "UserParamMan.hh"
#include "DCGeomMan.hh"
#include "TAGPLMatch.hh"
#include "TemplateFitMan.hh"

namespace
{
using namespace root;
auto& gRM = RMAnalyzer::GetInstance();
}

//_____________________________________________________________________________
namespace root
{
TH1* h[MaxHist];
enum eDetHid {
  T0Hid = 50000,
};
}

//_____________________________________________________________________________
Bool_t
ProcessingBegin()
{
  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessingNormal()
{
  RawData rawData;

  gRM.Decode();

  ///// T0 (ADC only)
  rawData.DecodeHits("T0");
  {
    const auto& cont = rawData.GetHodoRawHC("T0");
    for(const auto& hit: cont){
      Int_t seg = hit->SegmentId();
      HF1(T0Hid+100*(seg+1)+1, hit->GetAdcLeft());
      HF1(T0Hid+100*(seg+1)+2, hit->GetAdcRight());
    }
  }

  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessingEnd()
{
  return true;
}

//_____________________________________________________________________________
namespace
{
const Int_t    NbinAdc = 4096;
const Double_t MinAdc  =    0.;
const Double_t MaxAdc  = 4096.;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeHistograms()
{
  // T0 (ADC only)
  for(Int_t i=0; i<NumOfSegT0; ++i){
    TString title1 = Form("T0-%d LeftAdc", i);
    TString title2 = Form("T0-%d RightAdc", i);
    HB1(T0Hid +100*(i+1) +1, title1, NbinAdc, MinAdc, MaxAdc);
    HB1(T0Hid +100*(i+1) +2, title2, NbinAdc, MinAdc, MaxAdc);
  }

  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeParameterFiles()
{
  return
    (InitializeParameter<DCGeomMan>("DCGEO") &&
     InitializeParameter<HodoParamMan>("HDPRM") &&
     InitializeParameter<HodoPHCMan>("HDPHC")   &&
     InitializeParameter<TAGPLMatch>("TAGPLMTH") &&
     InitializeParameter<TemplateFitMan>("BGOTEMP")  &&
     InitializeParameter<UserParamMan>("USER"));
}

//_____________________________________________________________________________
Bool_t
ConfMan::FinalizeProcess()
{
  return true;
}
