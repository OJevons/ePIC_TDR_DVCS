using namespace std;

#include <TSystem.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

// Ragged Q2/xB/|t| binning reader - the SAME one used by the analysis.
#include "../include/DVCSBinning.hh"

#include "../plotting/ePIC_style.C"

bool kSAVE = true;

double calcScalingDVCS(TString energy, TString hel, float lumi){
  // Holding variables - No. of events generated, integrated cross-section
  // These vary by beam settings
  Double_t fXSint{0}, NEv{0};

  if(energy == "9x130"){
    NEv = 1e6;
    if(hel.Contains("T")){
      if(hel == "emhTm") fXSint = 6.91502943051105e-9;
      else if(hel == "emhTp") fXSint = 7.00501745732437e-9;
      else if(hel == "ephTm") fXSint = 6.92070657974331e-9;
      else if(hel == "ephTp") fXSint = 7.00302210771398e-9;
    }
    else if(hel.Contains("L")){
      if(hel == "emhTm") fXSint = 6.94645727655662e-9;
      else if(hel == "emhTp") fXSint = 6.97831632951577e-9;
      else if(hel == "ephTm") fXSint = 6.97649277129601e-9;
      else if(hel == "ephTp") fXSint = 6.95324310420876e-9;
    }
    else fXSint = 1;
  }
  else if(energy == "9x275"){
    NEv = 2.5e6;
    if(hel.Contains("T")){
      if(hel == "emhTm") fXSint = 7.65782690151261e-9;
      else if(hel == "emhTp") fXSint = 7.73125664480267e-9;
      else if(hel == "ephTm") fXSint = 7.65495841373398e-9;
      else if(hel == "ephTp") fXSint = 7.73434664504977e-9;
    }
    else if(hel.Contains("L")){
      if(hel == "emhTm") fXSint = 7.6845279388898e-9;
      else if(hel == "emhTp") fXSint = 7.70176410396224e-9;
      else if(hel == "ephTm") fXSint = 7.70861721413337e-9;
      else if(hel == "ephTp") fXSint = 7.68892983520446e-9;
    }
    else fXSint = 1;
  }

  Double_t genlumi = NEv/fXSint;
  Double_t scale = lumi/genlumi;

  return scale;
}

double calcScalingDVMP(TString energy, int n_gen, float lumi){
  // Holding variables - No. of events generated, integrated cross-section
  // These vary by beam settings
  Double_t fXSint{0};

  // Cross-sections taken from pythia8 samples
  if(energy == "9x130") fXSint = 0.020108813259333e-09;
  else if(energy == "9x275") fXSint = 0.00630446036114606e-09;
  else fXSint = 1;

  Double_t genlumi = (float)n_gen/fXSint;
  Double_t scale = lumi/genlumi;

  return scale;
}

//---------------------------------------------------------------------
// MAIN
// 
// DIS physics background plots to DVCS analysis
//---------------------------------------------------------------------
void PlotsDiff_Pi0Bkg(TString campaign = "26.07.1", TString energy = "9x130", TString hel = "emhTm"){
  // Print plot settings
  cout<<"\n--------------------------------------"<<endl;
  cout<<"Processing DIS background plots"<<endl;
  cout<<"\tCampaign: "<<campaign<<endl;
  cout<<"\tBeam energy combination: "<<energy<<endl;
  cout<<"\tPolarization state: "<<hel<<endl;
  cout<<"--------------------------------------\n"<<endl;

  // Set beam energies
  Float_t fEBeam{0}, fPBeam{0};
  if(energy != "9x130" && energy != "9x275"){
    cout<<"Invalid beam energy for early science!"<<endl;
    return;
  }
  else{
    fEBeam = 9.0;

    if(energy == "9x130") fPBeam = 130.;
    else if(energy == "9x275") fPBeam = 275.;
  }
  
  //--------------------------------------------------------------------
  // Load input files
  //--------------------------------------------------------------------
  TString sDVCS = "../rootfiles/ePIC_DVCS_"+campaign+"_"+energy+"_"+hel+"_diff.root";
  TFile* fDVCS = TFile::Open(sDVCS);
  TString sDVMP = "../rootfiles/ePIC_DVCS_"+campaign+"_"+energy+"_DVpi0P_diff.root";
  TFile* fDVMP = TFile::Open(sDVMP);

  TString sDVMP_simple = "../rootfiles/ePIC_DVCS_"+campaign+"_"+energy+"_DVpi0P_simple.root";
  TFile* fDVMP_simple = TFile::Open(sDVMP_simple);
  
  
  //---------------------------------------------------------------------
  // Calculations on histograms
  // Scaling to EIC early science lumi
  //---------------------------------------------------------------------
  // 1. Scaling factor to EIC lumi
  // -> SET LUMINOSITY TO SCALE TO
  double EIClumi{1.};
  if(energy == "9x130") EIClumi = 1e15;
  else if(energy == "9x275") EIClumi = 2.5e15;
  else EIClumi = 2.5e15;
  
  // Calculations - SCALING FACTOR TO EIC luminosities
  // -> DIS: NEED TO KNOW NO. OF GENERATED EVENTS
  float scale_DVCS = calcScalingDVCS(energy, hel, EIClumi);
  TH1I* count_dvmp = (TH1I*)fDVMP_simple->Get("mult_rec_neu");
  int n_gen_dvmp = count_dvmp->GetEntries();
  float scale_DVMP = calcScalingDVMP(energy, n_gen_dvmp, EIClumi);
  
  cout<<"DVCS data represents "<<1./scale_DVCS<<" fb-1\nDVMP = "<<1./scale_DVMP<<" fb-1"<<endl;

  //---------------------------------------------------------------------
  // Ragged binning (same file the analysis used to book the histograms)
  //---------------------------------------------------------------------
  DVCSBinning binning;
  TString sBinFile = "../binning/bins_"+energy+".txt";
  if(!binning.load(sBinFile.Data())){
    cout<<"[DVCSAsymPlots] FATAL: could not load bins.txt"<<endl;
    return;
  }


  //---------------------------------------------------------------------
  // Define histograms for displaying background
  //---------------------------------------------------------------------
  const int nQ2bins = binning.nQ2();
  TH2D* hBkg_Q2[nQ2bins];

  // Set binning - run over Q2/x/t bins
  for(int q=0; q<binning.nQ2(); q++){

    // Recount x/t bins for each Q2
    int nxbins{0}, ntbins{0};
    
    for(int region=DVCSBinning::kB0; region<=DVCSBinning::kRP; region++){
      // Ignore B0 bin
      //if(region==DVCSBinning::kB0) continue;
      //else{
      if(region==DVCSBinning::kRP){
	if(binning.nXB(region,q) > nxbins) nxbins = binning.nXB(region,q);
	  
	for(int x=0; x<binning.nXB(region,q); x++){
	  if(binning.nT(region,q,x) > ntbins) ntbins = binning.nT(region,q,x);
	} // rof (x bins)
      }   // region - RP
    }     // rof (detector regions)

    hBkg_Q2[q] = new TH2D(Form("hbkg_%i",q),";x_{B} bin no.;|t| bin no.",nxbins,0.5,nxbins+0.5,ntbins,0.5,ntbins+0.5);      
  }       // rof (Q2 bins)


  //---------------------------------------------------------------------
  // Run over bins
  //---------------------------------------------------------------------
  for(int q=0; q<binning.nQ2(); q++){
    //----------------------------------------------------------
    // Canvases for A_LU parameters - 1 per Q2 bin
    //----------------------------------------------------------
    TCanvas* c = new TCanvas(Form("c_q%d",q),"",800,800);
    
    for(int region=DVCSBinning::kB0; region<=DVCSBinning::kRP; region++){

      const char* preg  = (region==DVCSBinning::kB0) ? "b0" : "rp";
      const char* rname = (region==DVCSBinning::kB0) ? "B0" : "RP";
      
      // Ignore B0 bin
      if(region==DVCSBinning::kRP){
	for(int x=0; x<binning.nXB(region,q); x++){
	  for(int t=0; t<binning.nT(region,q,x); t++){
	    
	    // Load histograms
	    TH1D* hrec_dvcs = (TH1D*)fDVCS->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("rec_dvcs");
	    hrec_dvcs->Scale(scale_DVCS);
	    TH1D* hrec_dvmp = (TH1D*)fDVMP->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("rec_dvmp");
	    hrec_dvmp->Scale(scale_DVMP);
 
	    hBkg_Q2[q]->Fill(x+1,t+1,100*hrec_dvmp->Integral()/hrec_dvcs->Integral());

	    //cout<<"q2 bin "<<q<<", x bin "<<x<<", t bin "<<t<<"\t DVMP/DVCS = "<<hrec_dvmp->Integral()<<" / "<<hrec_dvcs->Integral()<<" = "<<hrec_dvmp->Integral()/hrec_dvcs->Integral()<<endl;

	    // Histogram options to keep palettes the same
	    hBkg_Q2[q]->SetMaximum(10);
	    hBkg_Q2[q]->SetMinimum(1e-5);
	    hBkg_Q2[q]->SetContour(50);

	    // Set title of histogram
	    hBkg_Q2[q]->SetTitle(Form("DV#pi^{0}P bkg: %.2f<Q^{2}<%.2f GeV^{2}",binning.q2Low(q), binning.q2High(q)));
	    
	    gPad->SetRightMargin(0.13);
	    hBkg_Q2[q]->GetZaxis()->SetTitle("DV#pi^{0}P/DVCS [%]");
	      
	  } // rof (t bins)
	}   // rof (x bins)
      }     // region - RP
    }       // rof (detector regions)

    // Draw histogram
    c->cd();
    gStyle->SetOptStat(00000000);
    if(q == 0) TColor::InvertPalette();
    hBkg_Q2[q]->GetXaxis()->SetNdivisions(505);
    hBkg_Q2[q]->GetYaxis()->SetNdivisions(505);
    hBkg_Q2[q]->Draw("colz");

    // Rerun over x/t bins for text
    for(int region=DVCSBinning::kB0; region<=DVCSBinning::kRP; region++){

      const char* preg  = (region==DVCSBinning::kB0) ? "b0" : "rp";
      const char* rname = (region==DVCSBinning::kB0) ? "B0" : "RP";
      
      // Ignore B0 bin
      if(region==DVCSBinning::kRP){
	for(int x=0; x<binning.nXB(region,q); x++){
	  for(int t=0; t<binning.nT(region,q,x); t++){
	    
	    // Load histograms
	    TH1D* hq2diff = (TH1D*)fDVCS->Get(Form("q2diff_%s[%d][%d][%d]",preg,q,x,t));
	    float q2mean = hq2diff->GetMean();
	    TH1D* hxbdiff = (TH1D*)fDVCS->Get(Form("xbdiff_%s[%d][%d][%d]",preg,q,x,t));
	    float xbmean = hxbdiff->GetMean();
	    TH1D* htdiff = (TH1D*)fDVCS->Get(Form("tdiff_%s[%d][%d][%d]",preg,q,x,t));
	    float tmean = htdiff->GetMean();

	    TLatex* tx = new TLatex(x+0.60,t+1.2,Form("<x_{B}> = %.3e",xbmean));
	    TLatex* tt = new TLatex(x+0.70,t+0.97,Form("<|t|> = %.2f",tmean));

	    TH1D* hrec_dvcs = (TH1D*)fDVCS->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("rec_dvcs");
	    hrec_dvcs->Scale(scale_DVCS);
	    TH1D* hrec_dvmp = (TH1D*)fDVMP->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("rec_dvmp");
	    hrec_dvmp->Scale(scale_DVMP);
	    float content = 100*hrec_dvmp->Integral()/hrec_dvcs->Integral();
	    TLatex* tc = new TLatex(x+0.73,t+0.73,Form("%.2e%%",content));

	    tx->SetTextSize(0.03);
	    tx->Draw("same");
	    tt->SetTextSize(0.03);
	    tt->Draw("same");
	    tc->SetTextSize(0.03);
	    tc->Draw("same");
	  } // rof (t bins)
	}   // rof (x bins)
      }     // region - RP
    }       // rof (detector regions)

    if(kSAVE) c->SaveAs(Form("../figs/DVpi0PComp_diff_%i.png",q));
    c->Close();
  }         // rof (Q2 bins)
  
  return;
}
