// -*- C++ -*-

#include "VEvent.hh"

#include <iostream>
#include <sstream>
#include <cmath>
#include <string>
#include <iomanip>
#include <vector>

#include <TMath.h>
#include <TVector3.h>
#include <Math/Vector3D.h>

#include "BGOCalibMan.hh"
#include "BH2Hit.hh"
#include "CATCHPidMan.hh"
#include "CFTFiberHit.hh"
#include "CFTFiberCluster.hh"
#include "CFTLocalTrack.hh"
#include "CFTParticle.hh"
#include "CFTPedCorMan.hh"
#include "CFTPosParamMan.hh"
#include "ConfMan.hh"
#include "DatabasePDG.hh"
#include "DCRawHit.hh"
#include "DebugTimer.hh"
#include "DetectorID.hh"
#include "FiberCluster.hh"
#include "FiberHit.hh"
#include "HodoAnalyzer.hh"
#include "HodoHit.hh"
#include "HodoParamMan.hh"
#include "HodoCluster.hh"
#include "HodoPHCMan.hh"
#include "HodoRawHit.hh"
#include "HodoWaveformHit.hh"
#include "MathTools.hh"
#include "RMAnalyzer.hh"
#include "HypsLib.hh"
#include "MathTools.hh"
#include "RawData.hh"
#include "RootHelper.hh"
#include "TAGPLMatch.hh"
#include "TemplateFitMan.hh"
#include "UnpackerManager.hh"

#define HodoCut 0
#define UseTOF  1
#define UseRF 1
#define TAG_PL_FADC 1

// #define TimeCut    1 // in cluster analysis
#define FHitBranch 0 // make FiberHit branches (becomes heavy)
#define HodoHitPos 0

namespace
{
using namespace root;
using hddaq::unpacker::GUnpacker;
const auto qnan = TMath::QuietNaN();
const auto& gUnpacker = GUnpacker::get_instance();
const auto& gGeom = DCGeomMan::GetInstance();
const auto& gUser = UserParamMan::GetInstance();
const auto& zTOF = gGeom.LocalZ("TOF-X");
const auto& gPHC  = HodoPHCMan::GetInstance();
auto& gTAGPLMth = TAGPLMatch::GetInstance();
auto& gRM       = RMAnalyzer::GetInstance();
  Bool_t fillflag=true;
const Double_t KaonMass = pdg::KaonMass();
const Double_t PionMass = pdg::PionMass();
const Double_t ProtonMass = pdg::ProtonMass();
const Double_t LambdaMass = pdg::LambdaMass();
const double MinOfDeltaU_CFT = -0.1;
const double MaxOfDeltaU_CFT = 0.1;
const double MinOfDeltaV_CFT = -0.1;
const double MaxOfDeltaV_CFT = 0.1;
}

//_____________________________________________________________________________
struct Event
{
  Int_t evnum;
  Int_t trigpat[NumOfSegTrig];
  Int_t trigflag[NumOfSegTrig];
  std::vector<Int_t> trigflag_unknown; // unexpected trigflag

  Double_t time0;

  Double_t RF1st;
  Double_t CRF1st;
  Double_t EGamma;

  Int_t nhT0;
  Double_t tT0[MaxHits];
  Double_t dtT0[MaxHits];
  Double_t deT0[MaxHits];

  Int_t nhTof;
  Double_t TofSeg[MaxHits];
  Double_t tTof[MaxHits];
  Double_t dtTof[MaxHits];
  Double_t deTof[MaxHits];

  Double_t udeT0[MaxHits];
  Double_t ddeT0[MaxHits];

  Int_t ntSdcIn;
  Int_t ntSdcOut;
  Int_t ntHyps;
  std::vector<ROOT::Math::XYZVector> pHyps;
  std::vector<ROOT::Math::XYZVector> pos0Hyps;
  std::vector<Double_t> chisqrHyps;
  std::vector<Double_t> qHyps;
  std::vector<Double_t> path;
  std::vector<Double_t> m2;
  //std::vector<Double_t> cm2;
  std::vector<Double_t> xtofHyps;
  std::vector<Double_t> ytofHyps;
  std::vector<Double_t> utofHyps;
  std::vector<Double_t> vtofHyps;
  std::vector<Double_t> tofsegHyps;

  int    ntCFT;
  std::vector<ROOT::Math::XYZVector> dirCFT;
  std::vector<ROOT::Math::XYZVector> pos0CFT;
  std::vector<int> nhit_phi;
  std::vector<int> nhit_uv;
  std::vector<double> Total_dE;
  std::vector<double> Total_dE_max;
  std::vector<double> Total_dEphi_max;
  std::vector<double> Total_dEuv_max;
  std::vector<double> dE_norm;
  std::vector<double> phi_cft;
  std::vector<int> segBGOt;
  std::vector<double> energyBGOt;
  std::vector<int> segPiIDt;
  std::vector<int> pid_CATCH;
  
  Int_t nP_CFT;
  Int_t nPi_CFT;
  Int_t nBGOP_CFT;
  Int_t nHYPS_CFT;
  std::vector<Int_t> trnoCFT_proton;
  std::vector<Int_t> trnoCFT_pion;
  std::vector<Int_t> trnoCFT_bgop;
  std::vector<Int_t> trnoCFT_hyps;
  std::vector<Int_t> trnohyps_CFTmatch;

  Double_t energyBGO[NumOfSegBGO];

  

  //for temporary store
  Double_t x0[MaxDepth], y0[MaxDepth];
  Double_t u0[MaxDepth], v0[MaxDepth];

  // number{ Pion, Proton, others };
  Int_t pid[MaxDepth];
  Int_t ihMatchedHyps[MaxDepth];
  

  void clear();
};

//_____________________________________________________________________________
void
Event::clear()
{
  ntSdcIn  = 0;
  ntSdcOut = 0;
  ntHyps = 0;
  nhT0    = 0;
  nhTof    = 0;
  ntCFT = 0;

  time0 = qnan;
  RF1st = qnan;
  CRF1st = qnan;

  EGamma = qnan;

  for(Int_t it=0; it<NumOfSegTrig; it++){
    trigpat[it] = -1;
    trigflag[it] = -1;
  }
  trigflag_unknown.clear();

  for(Int_t it=0; it<MaxHits; it++){
    tT0[it] = qnan;
    dtT0[it] = qnan;
    deT0[it] = qnan;
    udeT0[it] = qnan;
    ddeT0[it] = qnan;
    TofSeg[it] = -1;
    tTof[it] = qnan;
    deTof[it] = qnan;
  }

  pHyps.clear();
  pos0Hyps.clear();
  chisqrHyps.clear();
  qHyps.clear();
  path.clear();
  tofsegHyps.clear();
  xtofHyps.clear();
  ytofHyps.clear();
  utofHyps.clear();
  vtofHyps.clear();
  m2.clear();
  //cm2.clear();

  nhit_phi.clear();
  nhit_uv.clear();
  Total_dE.clear();
  Total_dE_max.clear();
  Total_dEphi_max.clear();
  Total_dEuv_max.clear();
  dirCFT.clear();
  pos0CFT.clear();
  phi_cft.clear();

  segBGOt.clear();
  energyBGOt.clear();
  segPiIDt.clear();

  dE_norm.clear();
  pid_CATCH.clear();


  for(Int_t m=0; m<MaxDepth; ++m){
    x0[m]  = qnan;
    y0[m]  = qnan;
    u0[m]  = qnan;
    v0[m]  = qnan;
    
    pid[m]   = qnan;
    ihMatchedHyps[m] = -1;
  }

  for(Int_t i=0; i<NumOfSegBGO;++i){
    energyBGO[i]=qnan;
  }


  // Combination
  nP_CFT    = 0;
  nPi_CFT   = 0;
  nBGOP_CFT = 0;
  nHYPS_CFT = 0;
  trnoCFT_proton.clear();
  trnoCFT_pion.clear();
  trnoCFT_bgop.clear();
  trnoCFT_hyps.clear();
  trnohyps_CFTmatch.clear();


}

//_____________________________________________________________________________
namespace root
{
Event  event;
TH1   *h[MaxHist];
TTree *tree;
}


//_____________________________________________________________________________
Bool_t
ProcessingBegin()
{
  event.clear();
  fillflag=true;
  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessingNormal()
{
#if HodoCut
  static const auto MinDeBH2   = gUser.GetParameter("DeT02", 0);
  static const auto MaxDeBH2   = gUser.GetParameter("DeT0", 1);
  static const auto MinBeamToF = gUser.GetParameter("BTOF", 1);
  static const auto MaxBeamToF = gUser.GetParameter("BTOF", 1);
  static const auto MinDeTOF   = gUser.GetParameter("DeTOF", 0);
  static const auto MaxDeTOF   = gUser.GetParameter("DeTOF", 1);
  static const auto MinTimeTOF = gUser.GetParameter("TimeTOF", 0);
  static const auto MaxTimeTOF = gUser.GetParameter("TimeTOF", 1);
#endif

#if UseRF
  static const auto BunchInterval =gUser.GetParameter("BunchInterval",0);
  static const auto bunchp0 =gUser.GetParameter("Bunchpol2",0);
  static const auto bunchp1 =gUser.GetParameter("Bunchpol2",1);
  static const auto bunchp2 =gUser.GetParameter("Bunchpol2",2);
#endif

  static const auto MinTdcCFT = gUser.GetParameter("TdcCFT", 0);
  static const auto MaxTdcCFT = gUser.GetParameter("TdcCFT", 1);
  static const auto MinTimeCFT = gUser.GetParameter("TimeCFT", 0);
  static const auto MaxTimeCFT = gUser.GetParameter("TimeCFT", 1);
  static const auto MinAdcCFT = gUser.GetParameter("AdcCFT", 0);
  static const auto MaxAdcCFT = gUser.GetParameter("AdcCFT", 1);

  static const auto MinStopTimingSdcOut = gUser.GetParameter("StopTimingSdcOut", 0);
  static const auto MaxStopTimingSdcOut = gUser.GetParameter("StopTimingSdcOut", 1);
  // static const auto StopTimeDiffSdcOut = gUser.GetParameter("StopTimeDiffSdcOut");
  static const auto MinTotSDC0 = gUser.GetParameter("MinTotSDC0");
  static const auto MinTotSDC1 = gUser.GetParameter("MinTotSDC1");
  static const auto MinTotSDC2 = gUser.GetParameter("MinTotSDC2");
  static const auto MinTotSDC3 = gUser.GetParameter("MinTotSDC3");
  static const auto MinTotSDC4 = gUser.GetParameter("MinTotSDC4");
  static const auto MinTotSDC5 = gUser.GetParameter("MinTotSDC5");

  static const auto MaxMultiHitSdcIn  = gUser.GetParameter("MaxMultiHitSdcIn");
  static const auto MaxMultiHitSdcOut = gUser.GetParameter("MaxMultiHitSdcOut");

  static const auto eparf0 = gUser.GetParameter("TAGSFF_epar", 0);
  static const auto eparf1 = gUser.GetParameter("TAGSFF_epar", 1);
  static const auto eparf2 = gUser.GetParameter("TAGSFF_epar", 2);
  static const auto eparb0 = gUser.GetParameter("TAGSFB_epar", 0);
  static const auto eparb1 = gUser.GetParameter("TAGSFB_epar", 1);
  static const auto eparb2 = gUser.GetParameter("TAGSFB_epar", 2);
  const double eparf[3] = {eparf0, eparf1, eparf2};
  const double eparb[3] = {eparb0, eparb1, eparb2};
  static const double offset_b =0.0;

  RawData rawData;
  rawData.DecodeHits("TFlag");
  rawData.DecodeHits("RF");
  rawData.DecodeHits("T0");
  rawData.DecodeHits("TOF");
  for(const auto& name: DCNameList.at("SdcIn")) rawData.DecodeHits(name);
  for(const auto& name: DCNameList.at("SdcOut")) rawData.DecodeHits(name);

  HodoAnalyzer hodoAna(rawData);
  DCAnalyzer   DCAna(rawData);

  event.evnum = gUnpacker.get_event_number();

  Double_t common_stop_tdc = qnan;

  // Trigger Flag
  std::bitset<NumOfSegTrig> trigger_flag;
  for(const auto& hit: rawData.GetHodoRawHitContainer("TFlag")){
    Int_t seg = hit->SegmentId();
    Int_t tdc = hit->GetTdc();
    if (tdc > 0) {
      if (seg >= NumOfSegTrig) {
	event.trigflag_unknown.push_back(seg);
	continue;
      }
      event.trigpat[trigger_flag.count()] = seg;
      event.trigflag[seg] = tdc;
      trigger_flag.set(seg);
    }
  }

  HF1(1, 0.);

  // if(trigger_flag[trigger::kSpillOnEnd] || trigger_flag[trigger::kSpillOffEnd])
  //   return true;

  HF1(1, 1.);

  /////////Tag-Hodoana
  std::vector<int> PLCand;
  {
    rawData.DecodeHits("TAG-PL");
    const auto& U= HodoRawHit::kUp;
#if TAG_PL_FADC
    hodoAna.DecodeHits<HodoWaveformHit>("TAG-PL");
#else
    hodoAna.DecodeHits("TAG-PL");
#endif    
    Int_t nh=hodoAna.GetNHits("TAG-PL");
    Int_t nseg_goodtime=0;
    for(Int_t i=0;i<nh;++i){
#if TAG_PL_FADC
      const auto& hit = hodoAna.GetHit<HodoWaveformHit>("TAG-PL", i);
#else
      const auto& hit = hodoAna.GetHit("TAG-PL",i);
#endif
      if(!hit) continue;
      Int_t seg =hit->SegmentId();
      bool is_hit_time =false;
      Int_t n_mhit =hit->GetEntries();
      for(Int_t m=0;m<n_mhit;++m){
        Double_t t=hit->GetTUp(m);
        if(fabs(t)<10.0) is_hit_time=true;
      }

#if TAG_PL_FADC
      Int_t Npulse = hit->GetNPulse(U);
      for(Int_t m = 0; m<Npulse; ++m){
	Double_t pulse_height = hit->GetPulseHeight(m);
	Double_t pulse_time   = hit->GetPulseTime(m);
	if(fabs(pulse_time)<0.05 /*us*/) is_hit_time=true;
      }
#endif

      if(is_hit_time){
        nseg_goodtime++;
        PLCand.push_back(seg);
      }
    }
  }

  std::vector<double> SFFhit;
  std::vector<double> SFBhit;
  std::vector<double> SFFCand;
  std::vector<double> SFBCand;
  {
    rawData.DecodeHits("TAG-SF");
    hodoAna.DecodeHits("TAG-SF");
    Int_t nh=hodoAna.GetNHits("TAG-SF");
    Int_t nseg_goodtime=0;
    for(Int_t i=0;i<nh;++i){
      const auto& hit =hodoAna.GetHit("TAG-SF",i);
      if(!hit) continue;
      Int_t seg =hit->SegmentId();
      Int_t plane =hit->PlaneId();
      TString planename=hit->PlaneName();
      bool is_hit_time =false;
      Int_t n_mhit =hit->GetEntries();
      for(Int_t m=0;m<n_mhit;++m){
        Double_t t=hit->GetTUp(m);
        if(fabs(t)<5) is_hit_time=true;
      }
      /*
      if(is_hit_time){
        if(plane==0) SFFhit.push_back(seg);
        if(plane==1) SFBhit.push_back(seg);
      }
      */
    }
    hodoAna.TimeCut("TAG-SF",-10,10);
    Int_t nc=hodoAna.GetNClusters("TAG-SF");
    Int_t ncl1=0, ncl2=0;
    for(Int_t i=0;i<nc;++i){
      const auto& cl =hodoAna.GetCluster("TAG-SF",i);
      if(!cl) continue;
      Int_t plane=cl->PlaneId();
      if(plane==0) ncl1++;
      if(plane==1) ncl2++;
      Double_t ms =cl->MeanSeg();
      Double_t mt =cl->MeanTime();
      if(plane==0 && cl->ClusterSize()<4) SFFhit.push_back(ms);
      if(plane==1 && cl->ClusterSize()<4) SFBhit.push_back(ms);
      bool is_plmth=false;
      if(PLCand.size()==0) is_plmth=true;
      for(Int_t j=0;j<PLCand.size();j++){
        if(gTAGPLMth.Judge(ms,PLCand[j])) is_plmth=true;
      }
      if(is_plmth && cl->ClusterSize()<4){
        if(plane==0) SFFCand.push_back(ms);
        if(plane==1) SFBCand.push_back(ms);
      }
    }
  }

  std::vector<double> SFFCand_final;
  std::vector<double> SFBCand_final;

  double egamf=qnan;
  double egamb=qnan;
  double egam=qnan;

  if(SFFCand.size()>0 && SFBCand.size()>0){
    for(int i=0;i<SFFCand.size();i++){
      for(int j=0;j<SFBCand.size();j++){
        if(fabs(SFFCand[i]-SFBCand[j])<3){
          SFFCand_final.push_back(SFFCand[i]);
          SFBCand_final.push_back(SFBCand[j]);
        }
      }
    }
  }else if(SFFCand.size()==1 && PLCand.size()>0){
    egamf=eparf[0]+eparf[1]*SFFCand[0]+eparf[2]*SFFCand[0]*SFFCand[0];
    egam=egamf;
  }else if(SFBCand.size()==1 && PLCand.size()>0){
    double SFBpos=SFBCand[0]+offset_b;
    egamb=eparb[0]+eparb[1]*SFBpos+eparb[2]*SFBpos*SFBpos;
    egam=egamb;
  }
  if(SFFCand_final.size()==1){
    egamf=eparf[0]+eparf[1]*SFFCand_final[0]+eparf[2]*SFFCand_final[0]*SFFCand_final[0];
    double SFBpos=SFBCand_final[0]+offset_b;
    egamb=eparb[0]+eparb[1]*SFBpos+eparb[2]*SFBpos*SFBpos;
    egam = (egamf+egamb)/2;
  }
  event.EGamma = egam;
  if(std::isnan(egam)){
    fillflag=false;
    return true;
  }
  

  //////////////T0 Analysis
  hodoAna.DecodeHits("T0");
  hodoAna.TimeCut("T0",-2,2);
  Int_t nhT0 = hodoAna.GetNHits("T0");
  event.nhT0 = nhT0;
#if HodoCut
  if(nhT0==0) return true;
#endif
  Double_t time_t0 = -999.;
  //////////////T0 Analysis
  Double_t min_time = -999.;
  for(Int_t i=0; i<nhT0; ++i){
    const auto& hit = hodoAna.GetHit("T0", i);
    if(!hit) continue;
    Double_t seg = hit->SegmentId()+1;
    Double_t mt  = hit->MeanTime();
    Double_t cmt = hit->CMeanTime();
    Double_t dt =hit->TimeDiff();
    //Double_t ct0 = hit->CTime0();
    Double_t de  = hit->DeltaE();
    Double_t ude = hit->UDeltaE();
    Double_t dde = hit->DDeltaE();
    #if HodoCut
        if(de<MinDeT0 || MaxDeT0<de) continue;
    #endif
    event.tT0[i]   = cmt;
    //event.t0Bh2[i]  = ct0;
    event.deT0[i]  = de;
    event.dtT0[i]  =dt;
    event.udeT0[i]  = ude;
    event.ddeT0[i]  = dde;
    if(std::abs(mt)<std::abs(min_time)){
      min_time = mt;
    }
  }


#if UseRF
  //RF analysis
  hodoAna.DecodeHits("RF");
  hodoAna.TimeCut("RF",-5,170);
  Int_t nhRF =hodoAna.GetNHits("RF");
  Double_t RFmin_time =999;
  Double_t tempCRFmin_time;
  Double_t CRFmin_time =999;
  Int_t RFindex=0;

  for(Int_t i=0;i<nhRF;i++){
    const auto& hit = hodoAna.GetHit("RF", i);
    if(!hit) continue;
    Double_t time =hit->GetTUp();
    if(time<RFmin_time) RFmin_time=time;
  }
  gPHC.DoCorrection(1,1,0,0,RFmin_time,event.udeT0[0],tempCRFmin_time);
  gPHC.DoCorrection(1,1,0,1,tempCRFmin_time,event.ddeT0[0],CRFmin_time);

  event.RF1st=RFmin_time;
  event.CRF1st=CRFmin_time;

  while(CRFmin_time>BunchInterval*0.5+bunchp0+bunchp1*event.deT0[0]+bunchp2*pow(event.deT0[0],2)){
    CRFmin_time-=BunchInterval;
    RFindex-=1;
  }
  while(CRFmin_time<-BunchInterval*0.5+bunchp0+bunchp1*event.deT0[0]+bunchp2*pow(event.deT0[0],2)){
    CRFmin_time+=BunchInterval;
    RFindex+=1;
  }

#endif



#if UseRF
  Double_t time0=RFmin_time+BunchInterval*RFindex;
  event.time0 =time0;
#else
  event.time0 = min_time;
  Double_t time0=min_time;
#endif

  HF1(1, 3.);

  //////////////Tof Analysis
  hodoAna.DecodeHits("TOF");
  //hodoAna.TimeCut("TOF",10, 30);
  const auto& TOFCont = hodoAna.GetClusterContainer("TOF");
  Int_t nhTof = hodoAna.GetNClusters("TOF");
  event.nhTof = nhTof;
  {
#if HodoCut
    Int_t nhOk = 0;
#endif
    for(Int_t i=0; i<nhTof; ++i){
      const auto& hit = hodoAna.GetCluster("TOF", i);
      Double_t seg = hit->MeanSeg()+1;
      Double_t cmt = hit->CMeanTime();
      Double_t dt  = hit->TimeDiff();
      Double_t de   = hit->DeltaE();
      event.TofSeg[i] = seg;
      event.tTof[i]   = cmt;//stof;
      event.dtTof[i]  = dt;
      event.deTof[i]  = de;
#if HodoCut
      if(MinDeTOF<de  && de<MaxDeTOF  &&
         MinTimeTOF<stof && stof<MaxTimeTOF){
	++nhOk;
      }
#endif
    }

#if HodoCut
    if(nhOk<1) return true;
#endif
  }

  HF1(1, 4.);

  // Common stop timing
  /*
  Bool_t common_stop_is_tof = (common_stop_tdc < MinStopTimingSdcOut
                               || MaxStopTimingSdcOut < common_stop_tdc);
  if(!common_stop_is_tof) return true;
  */

  HF1(1, 6.);

  HF1(1, 10.);

  rawData.TdcCutSDCIn();
  DCAna.DecodeSdcInHits();
  DCAna.TotCutSDC0(MinTotSDC0);
  DCAna.TotCutSDC1(MinTotSDC1);

  // Double_t offset = common_stop_is_tof ? 0 : StopTimeDiffSdcOut;
  rawData.TdcCutSDCOut();
  DCAna.DecodeSdcOutHits();
  DCAna.TotCutSDC2(MinTotSDC2);
  DCAna.TotCutSDC3(MinTotSDC3);

  HF1(1, 11.);


  // std::cout << "==========TrackSearch SdcIn============" << std::endl;
  DCAna.TrackSearchSdcIn();
  // DCAna.ChiSqrCutSdcIn(50.);
  Int_t ntSdcIn = DCAna.GetNtracksSdcIn();
  if(MaxHits<ntSdcIn){
    std::cout << "#W too many ntSdcIn " << ntSdcIn << "/" << MaxHits << std::endl;
    ntSdcIn = MaxHits;
  }
  event.ntSdcIn = ntSdcIn;
  for(Int_t it=0; it<ntSdcIn; ++it){
    const auto& track = DCAna.GetTrackSdcIn(it);
    Int_t nh=track->GetNHit();
    Double_t chisqr=track->GetChiSquare();
    Double_t x0=track->GetX0(), y0=track->GetY0();
    Double_t u0=track->GetU0(), v0=track->GetV0();
    TVector3 xkp(x0,y0,0);
    TVector3 dkp(u0,v0,1);
    TVector3 xG(0,0,0);//beam axis is assumed to be center
    TVector3 dG(0,0,1);
    Double_t cdistSdcIn;
    TVector3 vertex_SdcIn=Kinematics::VertexPoint(xG,xkp,dG,dkp,cdistSdcIn);
  }
  if(ntSdcIn<1){
    fillflag=false;
    return true;
  }
  //  if(!(ntSdcIn==1)) return true;

  HF1(1, 12.);

  HF1(1, 13.);

  //////////////SdcOut tracking
  //std::cout << "==========TrackSearch SdcOut============" << std::endl;

#if UseTOF
  DCAna.TrackSearchSdcOut(TOFCont);
#else
  DCAna.TrackSearchSdcOut();
#endif

  //DCAna.ChiSqrCutSdcOut(50.);
  Int_t ntSdcOut = DCAna.GetNtracksSdcOut();
  if(MaxHits<ntSdcOut){
    std::cout << "#W too many ntSdcOut " << ntSdcOut << "/" << MaxHits << std::endl;
    ntSdcOut = MaxHits;
  }
  event.ntSdcOut=ntSdcOut;
  for(Int_t it=0; it<ntSdcOut; ++it){
    const auto& track = DCAna.GetTrackSdcOut(it);
    Int_t nh=track->GetNHit();
    Double_t chisqr=track->GetChiSquare();
    Double_t u0=track->GetU0(), v0=track->GetV0();
    Double_t x0=track->GetX0(), y0=track->GetY0();
    Double_t xtof=track->GetX(zTOF), ytof=track->GetY(zTOF);
    //if(fabs(xtof)>1000) track->GoodForTracking(false);
    for(Int_t ih=0; ih<nh; ++ih){
      const auto& hit = track->GetHit(ih);
      Int_t layerId = hit->GetLayer();
      //if(layerId>50) layerId-=10;
      Double_t wire=hit->GetWire();
      Double_t dt=hit->GetDriftTime(), dl=hit->GetDriftLength();
      Double_t xcal=hit->GetXcal(), ycal=hit->GetYcal();
      Double_t pos=hit->GetLocalHitPos(), res=hit->GetResidual();
    }
  }

  if(ntSdcOut<1){
    fillflag=false;
    return true;
  }

  HF1(1, 14.);


 HF1(1, 20.);

  // if(ntSdcIn*ntSdcOut > 4) return true;

  HF1(1, 21.);

  ///// BTOF BH2-Target
#if UseRF
  static const auto StofOffset =0;
#else
  static const auto StofOffset = gUser.GetParameter("StofOffset");
#endif

  //return true;

  //////////////HYPS Tracking
  bool Flag_ntHyps = false;
  bool Flag_Lambda = false;
  DCAna.TrackSearchHyps();
  Int_t ntHyps = DCAna.GetNTracksHyps();
  if(MaxHits < ntHyps){
    std::cout << "#W too many ntHyps " << ntHyps << "/" << MaxHits << std::endl;
    ntHyps = MaxHits;
  }
  event.ntHyps = ntHyps;
  
  if(ntHyps>0) Flag_ntHyps = true;
  if(!Flag_ntHyps){
    fillflag=false;
    return true;
  }

  std::vector<TVector3> HypsMom;
  std::vector<Double_t> HypsCM2;
  std::vector<Double_t> HypsPol;
  std::vector<Int_t> good;

  for(Int_t i=0; i<ntHyps; ++i){
    auto track = DCAna.GetHypsTrack(i);
    if(!track) continue;
    // track->Print();
    bool ok = true;
    Int_t nh = track->GetNHits();
    Double_t chisqr = track->ChiSquare();
    const auto& Pos = track->PrimaryPosition();
    const auto& Mom = track->PrimaryMomentum();
    // hddaq::cout << std::fixed
    // 		<< "Pos = " << Pos << std::endl
    // 		<< "Mom = " << Mom << std::endl;
    Double_t path = track->PathLengthToTOF();
    Double_t xt = Pos.x(), yt = Pos.y();
    Double_t p = Mom.Mag();
    Double_t q = track->Polarity();
    Double_t ut = Mom.x()/Mom.z(), vt = Mom.y()/Mom.z();
    TVector3 xkp(xt,yt,0);
    TVector3 dkp(ut,vt,1);
    TVector3 xG(0,0,0);//beam axis is assumed to be center
    TVector3 dG(0,0,1);
    Double_t cdistHyps;
    TVector3 vertex_Hyps=Kinematics::VertexPoint(xG,xkp,dG,dkp,cdistHyps);
    Double_t cost = 1./TMath::Sqrt(1.+ut*ut+vt*vt);
    Double_t theta = TMath::ACos(cost)*TMath::RadToDeg();
    Double_t phi = TMath::ATan2(ut, vt);
    Double_t initial_momentum = track->GetInitialMomentum();
    Double_t pt = p/std::sqrt(1+ut*ut+vt*vt);
    TVector3 pKaon(pt*ut, pt*vt, pt);
    ROOT::Math::XYZVector tempmom;
    tempmom.SetXYZ(Mom.x(),Mom.y(),Mom.z());
    ROOT::Math::XYZVector temppos;
    temppos.SetXYZ(Pos.x(),Pos.y(),Pos.z());
    
    event.pHyps.push_back(tempmom);
    event.qHyps.push_back(q);
    event.pos0Hyps.push_back(temppos);
    event.chisqrHyps.push_back(chisqr);
    event.path.push_back(path);

    Double_t tof_seg = track->TofSeg()+1; // 1-origin
    if( tof_seg > 0 ){
      event.tofsegHyps.push_back(tof_seg);
      const auto& posTof = track->TofPos();
      const auto& momTof = track->TofMom();
      event.xtofHyps.push_back(posTof.x());
      event.ytofHyps.push_back(posTof.y());
      event.utofHyps.push_back(momTof.x()/momTof.z());
      event.vtofHyps.push_back(momTof.y()/momTof.z());
    }
# if 0
    std::cout << "posTof " << posTof << std::endl;
    std::cout << "momTof " << momTof << std::endl;
    std::cout << std::setw(10) << vecTof.X()
	      << std::setw(10) << vecTof.Y()
	      << std::setw(10) << sign*vecTof.Mod()
	      << std::setw(10) << TofSegHyps << std::endl;
# endif
    Double_t time = qnan;
    Double_t ctime = qnan;
    for(const auto& hit: hodoAna.GetHitContainer("TOF")){
      if(!hit) continue;
      Int_t seg = hit->SegmentId()+1;
      if(tof_seg == seg){
	Int_t mh = hit->GetEntries();
	Double_t diff = 999.;
	for(Int_t m=0; m<mh; m++){
	  Double_t mt = hit->MeanTime(m);
	  if(std::abs(mt-15.5)<std::abs(diff)){
	    time = hit->MeanTime(m) - time0 + StofOffset;
	    ctime = hit->CMeanTime(m) - time0 + StofOffset;
	    diff = mt-15.5;
	  }
	}
      }
    }
    if (!(time > 0.)) ok = false;
    if(time > 0.){
      Double_t m2 = Kinematics::MassSquare(p, path, time);
      Double_t cm2 = Kinematics::MassSquare(p, path, ctime);
      HypsCM2.push_back(cm2);
      event.m2.push_back(cm2);
      //event.cm2.push_back(cm2);
# if 0
      std::ios::fmtflags pre_flags     = std::cout.flags();
      std::size_t        pre_precision = std::cout.precision();
      std::cout.setf(std::ios::fixed);
      std::cout.precision(5);
      std::cout << FUNC_NAME << std::endl
		<< "   Mom  = " << p     << std::endl
		<< "   Path = " << path << std::endl
		<< "   Time = " << time  << std::endl
		<< "   m2   = " << m2    << std::endl;
      std::cout.flags(pre_flags);
      std::cout.precision(pre_precision);
# endif
    }
  } // for in ntHyps

  HF1(1, 22.);

  //////////////CATCH Analysis
  rawData.DecodeHits("CFT");
  rawData.DecodeHits("PiID");
  hodoAna.DecodeHits<CFTFiberHit>("CFT");
  hodoAna.DecodeHits<CFTFiberHit>("PiID");

  hodoAna.TimeCut("CFT", MinTimeCFT, MaxTimeCFT);
  hodoAna.AdcCut("CFT",  MinAdcCFT,  MaxAdcCFT);
  const auto& CFTClCont = hodoAna.GetClusterContainer("CFT");
  DCAna.DecodeCFTHits(CFTClCont);
  DCAna.TrackSearchCFT();

  Int_t ntCFT=DCAna.GetNtracksCFT();
  event.ntCFT = ntCFT;


  rawData.DecodeHits("BGO");
  hodoAna.DecodeHits<HodoWaveformHit>("BGO");
    //BGO
  {
    const auto& U = HodoRawHit::kUp;
    Int_t nh=hodoAna.GetNHits("BGO");
    for(Int_t i=0; i<nh; ++i){
      const auto& hit = hodoAna.GetHit<HodoWaveformHit>("BGO", i);
      if(!hit) continue;
      Int_t seg   = hit->SegmentId();
      Int_t plane = hit->PlaneId();
      Int_t NhitT = hit->GetEntries(U);
      bool flagTime = false;
      for(Int_t m = 0; m<NhitT; ++m){
	Double_t time = hit->GetTUp(m);
	if (std::abs(time)<100 && !flagTime){
	  flagTime = true;
	  }
      }

      if(!flagTime) continue;

      Int_t Npulse = hit->GetNPulse(U);
      Int_t mintime=999.;
      for(Int_t m = 0; m<Npulse; ++m){
	Double_t pulse_time   = hit->GetPulseTime(m);
	Double_t de           = hit->DeltaE(m);
	if(fabs(pulse_time)<mintime){
	  mintime=pulse_time;
	  event.energyBGO[seg]=de;
	}

      }


    }
  }

  

  if(ntCFT<1) return true;
  std::vector <CFTParticle*> CFTPartCont;
  for( Int_t i=0; i<ntCFT; ++i ){
    const CFTLocalTrack *tp=DCAna.GetTrackCFT(i);
    CFTParticle * CFTPart = new CFTParticle(tp, &hodoAna);
    CFTPartCont.push_back(CFTPart);
  }

  ThreeVector track_Dir[MaxDepth];
  ThreeVector track_Pos[MaxDepth];

  for( Int_t i=0; i<ntCFT; ++i ){
    CFTParticle *CFTPart  = CFTPartCont[i];
    CFTPart->Calculate();

    const CFTLocalTrack *tp=CFTPart->GetTrack();

    Int_t nh   = tp->GetNHit();
    Int_t nhUV = tp->GetNHitUV();
    Double_t chisqrXY=tp->GetChiSquareXY();
    Double_t chisqrXYZ=tp->GetChiSquareZ();
    //Double_t vtx_z =tp->GetVtxZ();
    Double_t theta =tp->GetThetaCFT();
    Int_t xyFlag = tp->GetCFTxyFlag();
    Int_t zFlag  = tp->GetCFTzFlag() ;

    ThreeVector Pos0 = tp->GetPos0();
    ThreeVector Dir = tp->GetDir();
    Double_t A=(Dir.x()*Dir.x()+Dir.y()*Dir.y());

    // aka
    Double_t D=(Dir.x()*Dir.x()+Dir.y()*Dir.y()+Dir.z()*Dir.z());

    Double_t phi = -999.;
    if(Dir.x()>=0 && Dir.y()>=0){
      phi = acos(Dir.x()/sqrt(A))*TMath::RadToDeg();
    }//0~90
    else if (Dir.x()<0 && Dir.y()>=0){
      phi = acos(Dir.x()/sqrt(A))*TMath::RadToDeg();
    }//90~180
    else if (Dir.x()<0 && Dir.y()<0){
      phi = 360. - acos(Dir.x()/sqrt(A))*TMath::RadToDeg();
    }//180~270
    else if (Dir.x()>=0 && Dir.y()<0){
      phi = 360. - acos(Dir.x()/sqrt(A))*TMath::RadToDeg(); ;
    }//270~360
    else{}

    // vertex
    ThreeVector  bPos(0., 0., 0.);
    ThreeVector  bdir(0., 0., 1.);
    Double_t dist = 1000.;
    if(Pos0.x()>-500.){
      ThreeVector vtx = Kinematics::VertexPoint3D(bPos, Pos0, bdir, Dir, dist);
      //event.vtx_x[i] = vtx.x();
      //event.vtx_y[i] = vtx.y();
      //event.vtx_z[i] = vtx.z();
    }

    Double_t x0 = tp->GetX0(), u0 = tp->GetU0();
    Double_t y0 = tp->GetY0(), v0 = tp->GetV0();

    event.x0[i] = x0;
    event.y0[i] = y0;
    event.u0[i] = u0;
    event.v0[i] = v0;
    track_Dir[i] = tp->GetDir();
    track_Pos[i] = tp->GetPos0();

    event.nhit_phi.push_back(nh);
    event.nhit_uv.push_back(nhUV);
    event.phi_cft.push_back(phi);
    event.Total_dE.push_back(tp->GetTotalSumdE())   ;
    event.Total_dE_max.push_back(tp->GetTotalMaxdE())   ;
    event.Total_dEphi_max.push_back(tp->GetTotalMaxdEphi());
    event.Total_dEuv_max.push_back(tp->GetTotalMaxdEuv());

    ROOT::Math::XYZVector tempdir;
    tempdir.SetXYZ(Dir.x(),Dir.y(),Dir.z());
    event.dirCFT.push_back(tempdir);
    ROOT::Math::XYZVector temppos;
    temppos.SetXYZ(Pos0.x(),Pos0.y(),Pos0.z());
    event.pos0CFT.push_back(temppos);

    Int_t segBGOt  = CFTPart->GetTrackBGOSeg(); // BGO  track segment
    event.segBGOt.push_back(segBGOt);
    Double_t bgo_energy = CFTPart->GetBGOEnergy();
    if (segBGOt>=0 && segBGOt < NumOfSegBGO){
      event.energyBGOt.push_back(bgo_energy);
    }else{
      event.energyBGOt.push_back(0.0);
    }

    Int_t segPiIDt = CFTPart->GetTrackPiIDSeg();// PiID track segment
    event.segPiIDt.push_back(segPiIDt);

    double dE = tp->GetTotalMaxdEphi()*sin(theta*TMath::DegToRad())/(double)(nh)
      + tp->GetTotalMaxdEuv()/(double)(nhUV);
    event.dE_norm.push_back(dE);

    event.pid[i] = CFTPart->GetPID();
    if(event.pid[i]==-1){
      event.pid[i] = CFTParticle::kOthers;
    }
    
  }

  Int_t npi   = 0;
  Int_t np    = 0;
  Int_t nbgop = 0;
  Int_t nhyps = 0;
  for (int ic=0; ic<event.ntCFT; ic++) {
    double u0 = event.u0[ic];
    double v0 = event.v0[ic];

    for (int ih=0; ih<event.ntHyps; ih++) {
      ThreeVector HypsMom_check(event.pHyps.at(ih).x(), event.pHyps.at(ih).y(), event.pHyps.at(ih).z());
      ThreeVector HypsPos_check(event.pos0Hyps.at(ih).x(), event.pos0Hyps.at(ih).y(), 0);

      ThreeVector Dir(event.dirCFT.at(ic).x(), event.dirCFT.at(ic).y(), event.dirCFT.at(ic).z());
      ThreeVector Pos0(event.pos0CFT.at(ic).x(), event.pos0CFT.at(ic).y(), event.pos0CFT.at(ic).z());
      // CATCH z origin --> target center origin???
      double x0 = Pos0.x() + (-Pos0.z())*Dir.x()/Dir.z();
      double y0 = Pos0.y() + (-Pos0.z())*Dir.y()/Dir.z();
      ThreeVector PosT0(x0, y0, 0);

      double cdist_cft;
      ThreeVector vertexCft = Kinematics::VertexPoint3D( HypsPos_check, Pos0, HypsMom_check, Dir, cdist_cft );

      Bool_t IsHitBGO = false;
      double x = vertexCft.x();
      double y = vertexCft.y();
      double z = vertexCft.z();

      if(y>=-150 && y<=150 && x>=-150 && x<=150){
	double b00 = -210;
	double b01 = 210;

	double y00 = x + b00;
	double y01 = -x + b00;
	double y02 = x + b01;
	double y03 = -x + b01;

	if(y >= y00 && y >= y01 && y<= y02 && y <= y03){
	  double b10 = -130;
	  double b11 = 130;

	  double y10 = x + b10;
	  double y11 = -x + b10;
	  double y12 = x + b11;
	  double y13 = -x + b11;

	  if(cdist_cft <= 15 && z >= -200 && z <= 300){
	    if(y <= y10)
	      IsHitBGO = true;
	    else if(y <= y11)
	      IsHitBGO = true;
	    else if(y >= y12)
	      IsHitBGO = true;
	    else if(y >= y13)
	      IsHitBGO = true;
	    else if(y <= -90)
	      IsHitBGO = true;
	    else if(y >= 90)
	      IsHitBGO = true;
	    else if(x <= -90)
	      IsHitBGO = true;
	    else if(x >= 90)
	      IsHitBGO = true;
	  }
	}
      }

      if (IsHitBGO) {
	event.pid[ic] = CFTParticle::kBGOP;
      }

    }


    for (int ih=0; ih<event.ntHyps; ih++) {
      ThreeVector HypsMom_check(event.pHyps.at(ih).x(), event.pHyps.at(ih).y(), event.pHyps.at(ih).z());
      double ut = HypsMom_check.x()/HypsMom_check.z(), vt = HypsMom_check.y()/HypsMom_check.z();

      double delta_u = ut - u0;
      double delta_v = vt - v0;

      if (delta_u > MinOfDeltaU_CFT && delta_u < MaxOfDeltaU_CFT
	  && delta_v > MinOfDeltaV_CFT && delta_v < MaxOfDeltaV_CFT) {
	event.pid[ic] = CFTParticle::kHYPS;
	event.ihMatchedHyps[ic] = ih;
	break;
      }
    }


    if (event.pid[ic]==CFTParticle::kProton) {
      event.trnoCFT_proton.push_back(ic);
      np++;
    } else if (event.pid[ic]==CFTParticle::kPion) {
      event.trnoCFT_pion.push_back(ic);
      npi++;
    } else if (event.pid[ic]==CFTParticle::kBGOP) {
      event.trnoCFT_bgop.push_back(ic);
      nbgop++;
    } else if (event.pid[ic]==CFTParticle::kHYPS) {
      event.trnoCFT_hyps.push_back(ic);
      event.trnohyps_CFTmatch.push_back(ih);
      nhyps++;
    }
    event.pid_CATCH.push_back(event.pid[ic]);
  }

  event.nPi_CFT    = npi;
  event.nP_CFT     = np;
  event.nBGOP_CFT  = nbgop;
  event.nHYPS_CFT  = nhyps;


  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessingEnd()
{
  if(fillflag)tree->Fill();
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeHistograms()
{


  HB1(1, "Status", 30, 0., 30.);

  /////////////////////

  ////////////////////////////////////////////
  //Tree
  HBTree("hyps","tree of HypsTracking");
  tree->Branch("evnum",     &event.evnum,    "evnum/I");
  tree->Branch("trigpat",    event.trigpat,  Form("trigpat[%d]/I", NumOfSegTrig));
  tree->Branch("trigflag",   event.trigflag, Form("trigflag[%d]/I", NumOfSegTrig));
  tree->Branch("trigflag_unknown", &event.trigflag_unknown);

  //Hodoscope
  tree->Branch("nhT0",   &event.nhT0,   "nhT0/I");
  tree->Branch("tT0",     event.tT0,    "tT0[nhT0]/D");
  tree->Branch("dtT0",     event.dtT0,    "dtT0[nhT0]/D");
  tree->Branch("deT0",    event.deT0,   "deT0[nhT0]/D");
  tree->Branch("RF1st", &event.RF1st, "RF1st/D");
  tree->Branch("CRF1st", &event.CRF1st, "CRF1st/D");
  tree->Branch("time0",   &event.time0,   "time0/D");

  tree->Branch("EGamma",   &event.EGamma,   "EGamma/D");

  tree->Branch("nhTof",   &event.nhTof,   "nhTof/I");
  tree->Branch("TofSeg",   event.TofSeg,  "TofSeg[nhTof]/D");
  tree->Branch("tTof",     event.tTof,    "tTof[nhTof]/D");
  tree->Branch("dtTof",    event.dtTof,   "dtTof[nhTof]/D");
  tree->Branch("deTof",    event.deTof,   "deTof[nhTof]/D");

  //Tracking
  tree->Branch("ntSdcIn",    &event.ntSdcIn,     "ntSdcIn/I");
  tree->Branch("ntSdcOut",   &event.ntSdcOut,     "ntSdcOut/I");

  // HYPS Tracking
  tree->Branch("ntHyps",    &event.ntHyps,     "ntHyps/I");
  tree->Branch("chisqrHyps", &event.chisqrHyps);
  tree->Branch("path",         &event.path);
  tree->Branch("pHyps",      &event.pHyps);
  tree->Branch("qHyps",      &event.qHyps);
  tree->Branch("pos0Hyps",      &event.pos0Hyps);
  tree->Branch("m2",           &event.m2);
  //tree->Branch("cm2",           &event.cm2);

  tree->Branch("xtofHyps",   &event.xtofHyps);
  tree->Branch("ytofHyps",   &event.ytofHyps);
  tree->Branch("utofHyps",   &event.utofHyps);
  tree->Branch("vtofHyps",   &event.vtofHyps);
  tree->Branch("tofsegHyps", &event.tofsegHyps);

  //CATCH
  tree->Branch("ntCFT",     &event.ntCFT,    "ntCFT/I");
  tree->Branch("dirCFT",  &event.dirCFT);
  tree->Branch("pos0CFT",  &event.pos0CFT);
  tree->Branch("phi_cft",    &event.phi_cft);
  tree->Branch("nhit_phi",   &event.nhit_phi);
  tree->Branch("nhit_uv",    &event.nhit_uv);
  tree->Branch("Total_dE",   &event.Total_dE);
  tree->Branch("Total_dE_max",    &event.Total_dE_max);
  tree->Branch("Total_dEphi_max", &event.Total_dEphi_max);
  tree->Branch("Total_dEuv_max",  &event.Total_dEuv_max);
  tree->Branch("dE_norm",   &event.dE_norm);

  // BGO
  tree->Branch("segBGOt",   &event.segBGOt);
  tree->Branch("energyBGOt", &event.energyBGOt);

  tree->Branch("energyBGO", event.energyBGO, "energyBGO[24]/D");

  // PiID
  tree->Branch("segPiIDt",   &event.segPiIDt);
  tree->Branch("pid_CATCH",   &event.pid_CATCH);
  

  tree->Branch("nP_CFT",           &event.nP_CFT,            "nP_CFT/I");
  tree->Branch("trnoCFT_proton",     &event.trnoCFT_proton);

  tree->Branch("nPi_CFT",           &event.nPi_CFT,            "nPi_CFT/I");
  tree->Branch("trnoCFT_pion",      &event.trnoCFT_pion);

  tree->Branch("nBGOP_CFT",           &event.nBGOP_CFT,            "nBGOP_CFT/I");
  tree->Branch("trnoCFT_bgop",        &event.trnoCFT_bgop);

  tree->Branch("nHYPS_CFT",           &event.nHYPS_CFT,            "nHYPS_CFT/I");
  tree->Branch("trnoCFT_hyps",        &event.trnoCFT_hyps);
  tree->Branch("trnohyps_CFTmatch",        &event.trnohyps_CFTmatch);

  // HPrint();
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeParameterFiles()
{
  return
    (InitializeParameter<DCGeomMan>("DCGEO")        &&
     InitializeParameter<DCDriftParamMan>("DCDRFT") &&
     InitializeParameter<DCTdcCalibMan>("DCTDC")    &&
     InitializeParameter<HodoParamMan>("HDPRM")     &&
     InitializeParameter<HodoPHCMan>("HDPHC")       &&
     InitializeParameter<TAGPLMatch>("TAGPLMTH") &&
     InitializeParameter<FieldMan>("FLDMAP") &&
     InitializeParameter<CFTPedCorMan>("CFTPED") &&
     InitializeParameter<CFTPosParamMan>("CFTPOS") &&
     InitializeParameter<TemplateFitMan>("BGOTEMP") &&
     InitializeParameter<BGOCalibMan>("BGOCALIB")   &&
     InitializeParameter<CATCHPidMan>("CATCHPID") &&
     InitializeParameter<UserParamMan>("USER"));
}

//_____________________________________________________________________________
Bool_t
ConfMan::FinalizeProcess()
{
  return true;
}
