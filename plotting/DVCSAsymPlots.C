using namespace std;

#include <TSystem.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

// Ragged Q2/xB/|t| binning reader - the SAME one used by the analysis.
#include "../include/DVCSBinning.hh"
// ePIC plotting style
#include "./ePIC_style.C"

// DECIDE ON OUTPUT BEHAVIOUR
Bool_t kPRINT{kFALSE};
Bool_t kFIGS{kFALSE};
Bool_t kDEBUG{kFALSE};

// Calculate histogram scaling factors to get to desired luminosity
// Give luminosity in full scientific (expect 1e15 for 1fb-1)
double calcScaling(TString energy, TString hel, float lumi){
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


//---------------------------------------------------------------------
// Helper functions for printing strings
//---------------------------------------------------------------------
Double_t ALU_Func(Double_t *x, Double_t *par){
  Float_t xx = x[0];
  Float_t A = par[0];
  Float_t B = par[1];

  Float_t num = A*TMath::Sin(xx*TMath::DegToRad());
  Float_t den = 1 + B*TMath::Cos(xx*TMath::DegToRad());

  return num/den;
}

//---------------------------------------------------------------------
// Helper functions for printing strings
//---------------------------------------------------------------------

// 1. Decompose a double into scientific notation (mantissa, exponent)
void frexp10(double x, double &mantissa, int &exp10){
  if(x == 0.){
    mantissa = 0.;
    exp10 = 0;
    return;
  }
  
  exp10 = static_cast<int>(std::floor(std::log10(std::fabs(x))));
  mantissa = x / std::pow(10., exp10);
}

// 2. Print (a +/- b) such that both terms have the same exponent
TString combineScientific(double val, double err){
  double val_m, err_m;
  int val_e, err_e;
  
  // Decompose value and error
  frexp10(val, val_m, val_e);
  frexp10(err, err_m, err_e);
  
  // Use exponent of value as the common exponent
  int exp_common = val_e;
  
  // Rescale error to common exponent
  double scaled_val = val_m;
  double scaled_err = err_m * std::pow(10., err_e-exp_common);
  
  double rounded_val = std::round(scaled_val * 100.)/100.;
  double rounded_err = std::round(scaled_err * 100.)/100.;

  TString outstring = Form("(%.2f #pm %.2f)x10^{%i}",scaled_val,scaled_err,exp_common);
  
  return outstring;
}


//---------------------------------------------------------------------
// Function to calculate y from Q2 and x
//---------------------------------------------------------------------
double calcY(double Q2, double x, double Ee, double Ep){
  double s = 4*Ee*Ep;
  double den = s*x;
  
  return Q2/den;
}

//---------------------------------------------------------------------
// Function to calculate Q2 from x and y
//---------------------------------------------------------------------
double calcQ2(double x, double y, double Ee, double Ep){
  double s = 4*Ee*Ep;
  
  return s*x*y;
}

//---------------------------------------------------------------------
// Function to calculate x from Q2 and y
//---------------------------------------------------------------------
double calcX(double Q2, double y, double Ee, double Ep){
  double s = 4*Ee*Ep;
  double den = s*y;
  
  return Q2/den;
}

const Color_t ROOTColours[10]{
  kP10Blue, kP10Yellow, kP10Red, kP10Gray, kP10Violet, kP10Brown, kP10Orange, kP10Green, kP10Ash, kP10Cyan
};

//---------------------------------------------------------------------
// MAIN
// 
// Trento Phi and Asymmetries - 26.07.1 campaign and onwards
//---------------------------------------------------------------------

void DVCSAsymPlots(TString campaign = "26.07.1", TString energy = "9x130", TString haddir = "T"){
  if(haddir != "T" && haddir != "L"){
    cout<<"Invalid hadron polarisation direction \""<<haddir<<"\" (valid - L/T)"<<endl;
    return;
  }

  // Print plot settings
  cout<<"---------------------------------------------"<<endl;
  cout<<"Processing TDR plots - Asymmetries (";
  if(haddir == "T") cout<<"transverse hadron)"<<endl;
  if(haddir == "L") cout<<"longitudinal hadron)"<<endl;
  cout<<"\tCampaign: "<<campaign<<endl;
  cout<<"\tEnergy: "<<energy<<endl;
  if(energy == "9x130") cout<<"\tAsymmetries for 1 fb-1 total ep"<<endl;
  else if(energy == "9x275") cout<<"\tAsymmetries for 2.5 fb-1 total ep"<<endl;
  cout<<"---------------------------------------------"<<endl;
  
  // Using ePIC global style
  //gROOT->ProcessLine("set_ePIC_style()");
  //gStyle->SetCanvasPreferGL(kTRUE);

  // Set beam energies
  Float_t fEBeam{0}, fPBeam{0};
  fEBeam = 9.;
  
  if(energy == "9x130") fPBeam = 130.;
  else if(energy == "9x275") fPBeam = 275;
  else{
    cout<<"Invalid beam energy."<<endl;
    return;
  }

  TString path = "../rootfiles/";
  //path = "/scratch/oliver/";
  TString sInMM = path + "ePIC_DVCS_"+campaign+"_"+energy+"_emh"+haddir+"m_diff.root";
  gSystem->ExpandPathName(sInMM);
  TString sInMP = path + "ePIC_DVCS_"+campaign+"_"+energy+"_emh"+haddir+"p_diff.root";
  gSystem->ExpandPathName(sInMP);
  TString sInPM = path + "ePIC_DVCS_"+campaign+"_"+energy+"_eph"+haddir+"m_diff.root";
  gSystem->ExpandPathName(sInPM);
  TString sInPP = path + "ePIC_DVCS_"+campaign+"_"+energy+"_eph"+haddir+"p_diff.root";
  gSystem->ExpandPathName(sInPP);

  // Check files exist  
  TFile* fInMM;
  TFile* fInMP;
  TFile* fInPM;
  TFile* fInPP;
  bool kFileCheck{true};
  if(gSystem->AccessPathName(sInMM)){
    cout<<"ERROR: File "+sInMM+" does not exist"<<endl;
    kFileCheck = false;
  }
  if(gSystem->AccessPathName(sInMP)){
    cout<<"File "+sInMP+" does not exist"<<endl;
    kFileCheck = false;
  }
  if(gSystem->AccessPathName(sInPM)){
    cout<<"File "+sInPM+" does not exist"<<endl;
    kFileCheck = false;
  }
  if(gSystem->AccessPathName(sInPP)){
    cout<<"File "+sInPP+" does not exist"<<endl;
    kFileCheck = false;
  }
  
  if(!kFileCheck) return;
  else{
    fInMM = TFile::Open(sInMM);
    fInMP = TFile::Open(sInMP);
    fInPM = TFile::Open(sInPM);
    fInPP = TFile::Open(sInPP);
  }
  
  //---------------------------------------------------------------------
  // Ragged binning (same file the analysis used to book the histograms)
  //---------------------------------------------------------------------
  // NOTE: keep bins.txt reachable from the run directory, exactly like the
  //       analysis. Change the name here if it is configuration-specific.
  DVCSBinning binning;
  TString sBinFile = "../binning/bins_"+energy+".txt";
  if(!binning.load(sBinFile.Data())){
    cout<<"[DVCSAsymPlots] FATAL: could not load bins.txt"<<endl;
    return;
  }
  //binning.print();

  gStyle->SetOptStat(00000000);

  int page = 0; // global page counter -> zero-padded temp PDFs stay ordered

  // Small helper: colour a histogram and return it (nullptr-safe).
  auto style = [](TH1D* h, int col)->TH1D*{
    if(!h) return nullptr;
    h->SetLineColor(col);
    h->SetLineWidth(2);
    return h;
  };

  // Calculate scaling factors for EIC luminosities
  double EIClumi{1.};
  if(energy == "9x130") EIClumi = 1e15;
  else if(energy == "9x275") EIClumi = 2.5e15;

  // Scaling/division based on expected polarisation of beams
  EIClumi /= 2;

  double scaleMM = calcScaling(energy, "emhTm", EIClumi/8);
  double scaleMP = calcScaling(energy, "emhTp", EIClumi/8);
  double scalePM = calcScaling(energy, "ephTm", EIClumi/8);
  double scalePP = calcScaling(energy, "ephTp", EIClumi/8);

  // Print phi_h/Q2/x/t binning
  // Load single histo for printing
  TH1D* hPhiBins = (TH1D*)fInPP->Get("tphi_b0mc[0][0][0]")->Clone("tphibins");
  // Check if phi bins in degrees or rad (want to print in rad)
  bool kPhiRad{true};
  if(hPhiBins->GetBinLowEdge(hPhiBins->GetNbinsX()+1) == 360) kPhiRad = false;
    
  cout<<"\n---------------------------------------------------------------------------------------------------"<<endl;
  cout<<"Printing binning:"<<endl;
  
  cout<<"Bin centres (phi_h): [";
  for(int phibin{0}; phibin < hPhiBins->GetNbinsX(); phibin++){
    if(!kPhiRad) cout<<hPhiBins->GetBinCenter(phibin+1)*TMath::DegToRad();
    else cout<<hPhiBins->GetBinCenter(phibin+1);
    if(phibin < hPhiBins->GetNbinsX()-1) cout<<",";
  }
  cout<<"]"<<endl;
  cout<<"---------------------------------------------------------------------------------------------------"<<endl;

  // Arrays for holding Q2/xB/t for plotting later
  vector<float> vec_q2, vec_xB, vec_t;
  
  for(int q=0; q<binning.nQ2(); q++){

    //----------------------------------------------------------
    // Canvases for A_LU parameters - 1 per Q2 bin
    TCanvas* cALU = new TCanvas(Form("cALU_q%d",q),"",800,800);
    // Histogram for axis
    TH1D* hAx = new TH1D("hAx",";-t [GeV^{2}];A_{LU}^{sin#phi}",1,0.,1.);
    hAx->SetMinimum(-1.);
    hAx->SetMaximum(1.);
    hAx->GetYaxis()->SetTitleOffset(1.2);
    hAx->Draw("");

    // Add text and create legend before looping
    TLatex* tePICLabel_ALU = new TLatex(0.14, 0.83, 
					Form("#splitline{#bf{ePIC} Performance %s, %s GeV}{ep #rightarrow e'p'#gamma, L_{proj} = %.1f fb^{-1}}", campaign.Data(), energy.Data(), EIClumi/1e15));
    tePICLabel_ALU->SetNDC();
    tePICLabel_ALU->SetTextSize(0.03);
    tePICLabel_ALU->Draw();
    
    // Create legend
    TLegend* leg_ALU = new TLegend(0.15,0.15,0.87,0.43);
    leg_ALU->SetLineWidth(0);
    leg_ALU->SetFillStyle(0);
    leg_ALU->SetHeader(Form("%.2f < Q^{2} < %.2f GeV^{2}",binning.q2Low(q), binning.q2High(q)));
    leg_ALU->SetNColumns(2);
    leg_ALU->AddEntry((TObject*)0,"","");
    leg_ALU->AddEntry((TObject*)0,"","");
    //----------------------------------------------------------
    
    for(int region=DVCSBinning::kB0; region<=DVCSBinning::kRP; region++){

      const char* preg  = (region==DVCSBinning::kB0) ? "b0" : "rp";
      const char* rname = (region==DVCSBinning::kB0) ? "B0" : "RP";

      for(int x=0; x<binning.nXB(region,q); x++){
        const int nt = binning.nT(region,q,x);

	//----------------------------------------------------------
	// Arrays for ALU
	vector<float> ALU;
	vector<float> ALU_err;
	vector<float> avt;

	// Mean xB - pull out of loop
	float xbmean_plot{0};
	//----------------------------------------------------------
    
	for(int t=0; t<nt; t++){
	  // Set up canvas
	  TCanvas* c = new TCanvas(Form("cDiff_q%d_%s_x%d_t%d",q,preg,x,t),"",1200,800);
	  c->cd();
	  c->Divide(2,2);
	  
	  // Extract and scale histograms
	  // Gen.
	  TH1D* hmc_mm = style((TH1D*)fInMM->Get(Form("tphi_%smc[%d][%d][%d]",preg,q,x,t))->Clone("tphi_mcmm"), kBlack);
	  TH1D* hmc_mp = style((TH1D*)fInMP->Get(Form("tphi_%smc[%d][%d][%d]",preg,q,x,t))->Clone("tphi_mcmp"), kP6Blue);
	  TH1D* hmc_pm = style((TH1D*)fInPM->Get(Form("tphi_%smc[%d][%d][%d]",preg,q,x,t))->Clone("tphi_mcpm"), kP6Yellow);
	  TH1D* hmc_pp = style((TH1D*)fInPP->Get(Form("tphi_%smc[%d][%d][%d]",preg,q,x,t))->Clone("tphi_mcpp"), kP6Red);
	  hmc_mm->Scale(scaleMM);
	  hmc_mp->Scale(scaleMP);
	  hmc_pm->Scale(scalePM);
	  hmc_pp->Scale(scalePP);
	  // Reco.
	  TH1D* hrec_mm = style((TH1D*)fInMM->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("tphi_recmm"), kBlack);
	  TH1D* hrec_mp = style((TH1D*)fInMP->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("tphi_recmp"), kP6Blue);
	  TH1D* hrec_pm = style((TH1D*)fInPM->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("tphi_recpm"), kP6Yellow);
	  TH1D* hrec_pp = style((TH1D*)fInPP->Get(Form("tphi_%sreco[%d][%d][%d]",preg,q,x,t))->Clone("tphi_recpp"), kP6Red);
	  hrec_mm->Scale(scaleMM);
	  hrec_mp->Scale(scaleMP);
	  hrec_pm->Scale(scalePM);
	  hrec_pp->Scale(scalePP);

	  float Pe = 0.7; // electron beam polarisation - 70%
	  float Ph = 0.7; // hadron beam polarisation - 70%

	  // Create subhistograms for asymmetries
	  // 0) Full data sum - needed for all asymmatries
	  TH1D* hsum = (TH1D*)hrec_pp->Clone("phi_sum");
	  hsum->Add(hrec_pm);
	  hsum->Add(hrec_mp);
	  hsum->Add(hrec_mm);

	  // 1) Beam Spin Asymmetry - sum over hadron helicity states
	  TH1D* hbsa_plus = (TH1D*)hrec_pp->Clone("bsa_plus");
	  hbsa_plus->Add(hrec_pm);
	  TH1D* hbsa_minus = (TH1D*)hrec_mm->Clone("bsa_minus");
	  hbsa_minus->Add(hrec_mp);	  
	  // Scale to beam polarisations; NEED TO OVERWRITE ERRORS
	  hbsa_plus->Scale(Pe);
	  hbsa_minus->Scale(Pe);
	  for(int bin{1}; bin<hbsa_plus->GetNbinsX()+1;bin++){
	    hbsa_plus->SetBinError(bin,TMath::Sqrt(hbsa_plus->GetBinContent(bin)));
	    hbsa_minus->SetBinError(bin,TMath::Sqrt(hbsa_minus->GetBinContent(bin)));
	  }
	  
	  TH1D* hbsa_diff = (TH1D*)hbsa_plus->Clone("bsa_diff");
	  hbsa_diff->Add(hbsa_minus,-1);
	  TH1D* hbsa_sum = (TH1D*)hbsa_plus->Clone("bsa_sum");
	  hbsa_sum->Add(hbsa_minus);
	  TH1D* hbsa = (TH1D*)hbsa_diff->Clone("hbsa");
	  hbsa->Divide(hbsa_sum);

	  TH1D* hbsamc_plus = (TH1D*)hmc_pp->Clone("bsamc_plus");
	  hbsamc_plus->Add(hmc_pm);
	  TH1D* hbsamc_minus = (TH1D*)hmc_mm->Clone("bsamc_minus");
	  hbsamc_minus->Add(hmc_mp);
	  TH1D* hbsamc = (TH1D*)hbsamc_plus->GetAsymmetry(hbsamc_minus);

	  // 2) Target Spin Asymmetry - sum over electron helicity states
	  TH1D* htsa_plus = (TH1D*)hrec_pp->Clone("tsa_plus");
	  htsa_plus->Add(hrec_mp);
	  TH1D* htsa_minus = (TH1D*)hrec_mm->Clone("tsa_minus");
	  htsa_minus->Add(hrec_pm);
	  // Scale to beam polarisations; NEED TO OVERWRITE ERRORS
	  htsa_plus->Scale(Ph);
	  htsa_minus->Scale(Ph);
	  for(int bin{1}; bin<htsa_plus->GetNbinsX()+1;bin++){
	    htsa_plus->SetBinError(bin,TMath::Sqrt(htsa_plus->GetBinContent(bin)));
	    htsa_minus->SetBinError(bin,TMath::Sqrt(htsa_minus->GetBinContent(bin)));
	  }
	  
	  TH1D* htsa_diff = (TH1D*)htsa_plus->Clone("tsa_diff");
	  htsa_diff->Add(htsa_minus,-1);
	  TH1D* htsa_sum = (TH1D*)htsa_plus->Clone("tsa_sum");
	  htsa_sum->Add(htsa_minus);
	  TH1D* htsa = (TH1D*)htsa_diff->Clone("htsa");
	  htsa->Divide(htsa_sum);
	  
	  TH1D* htsamc_plus = (TH1D*)hmc_pp->Clone("tsamc_plus");
	  htsamc_plus->Add(hmc_mp);
	  TH1D* htsamc_minus = (TH1D*)hmc_mm->Clone("tsamc_minus");
	  htsamc_minus->Add(hmc_pm);
	  TH1D* htsamc = (TH1D*)htsamc_plus->GetAsymmetry(htsamc_minus);
	  
	  // 3) Double Spin Asymmetry - same spin minus different spin
	  TH1D* hdsa_plus = (TH1D*)hrec_pp->Clone("dsa_plus");
	  hdsa_plus->Add(hrec_mm);
	  TH1D* hdsa_minus = (TH1D*)hrec_mp->Clone("dsa_minus");
	  hdsa_minus->Add(hrec_pm);
	  // Scale to beam polarisations; NEED TO OVERWRITE ERRORS
	  hdsa_plus->Scale(Pe);
	  hdsa_plus->Scale(Ph);
	  hdsa_minus->Scale(Pe);
	  hdsa_minus->Scale(Ph);
	  for(int bin{1}; bin<hdsa_plus->GetNbinsX()+1;bin++){
	    hdsa_plus->SetBinError(bin,TMath::Sqrt(hdsa_plus->GetBinContent(bin)));
	    hdsa_minus->SetBinError(bin,TMath::Sqrt(hdsa_minus->GetBinContent(bin)));
	  }
	  
	  TH1D* hdsa_diff = (TH1D*)hdsa_plus->Clone("dsa_diff");
	  hdsa_diff->Add(hdsa_minus,-1);
	  hdsa_diff->Scale(Pe);
	  hdsa_diff->Scale(Ph);
	  TH1D* hdsa_sum = (TH1D*)hdsa_plus->Clone("dsa_sum");
	  hdsa_sum->Add(hdsa_minus);
	  TH1D* hdsa = (TH1D*)hdsa_diff->Clone("hdsa");
	  hdsa->Divide(hdsa_sum);

	  TH1D* hdsamc_plus = (TH1D*)hmc_pp->Clone("dsamc_plus");
	  hdsamc_plus->Add(hmc_mm);
	  TH1D* hdsamc_minus = (TH1D*)hmc_mp->Clone("dsamc_minus");
	  hdsamc_minus->Add(hmc_pm);
	  TH1D* hdsamc = (TH1D*)hdsamc_plus->GetAsymmetry(hdsamc_minus);

	  // Scale asymmetries for polarisations
	  hbsa->Scale(1./Pe);
	  htsa->Scale(1./Ph);
	  hdsa->Scale(1./(Pe*Ph));
	  /*hbsamc->Scale(1./Pe);
	  htsamc->Scale(1./Ph);
	  hdsamc->Scale(1./(Pe*Ph));*/

	  // Pad 4 - reconstructed phi
	  c->cd(4);
	  // Histogram with maximum bin defines the frame; scale y to fit all.
          double ymax=0.;
	  for(TH1D* h : {hrec_mm,hrec_mp,hrec_pm,hrec_pp}) if(h){ if(h->GetMaximum()>ymax) ymax=std::max(ymax,h->GetMaximum()); }
	  
	  // Start from first polarisation state
	  hrec_mm->SetTitle(Form(";#phi_{h} [deg];Counts / %.3g deg",hrec_mm->GetBinLowEdge(hrec_mm->GetNbinsX()+1)/hrec_mm->GetNbinsX()));
          hrec_mm->SetMinimum(0.);
          hrec_mm->SetMaximum(1.3*ymax + 1.);
	  hrec_mm->GetYaxis()->SetTitleSize(0.05);
	  hrec_mm->GetYaxis()->SetTitleOffset(1.);
          hrec_mm->GetYaxis()->SetLabelSize(0.05);
	  hrec_mm->GetXaxis()->SetTitleSize(0.05);
	  hrec_mm->GetXaxis()->SetTitleOffset(0.90);
          hrec_mm->GetXaxis()->SetLabelSize(0.05);
	  hrec_mm->Draw("hist");
          for(TH1D* h : {hrec_mp,hrec_pm,hrec_pp}) if(h) h->Draw("hist same");
	  TLegend* leg = new TLegend(0.30,0.65,0.75,0.89);
	  leg->SetLineWidth(0);
	  leg->SetFillStyle(1);	 
	  leg->SetNColumns(2);
	  leg->AddEntry(hrec_mm,"e-, p-","l");
	  leg->AddEntry(hrec_mp,"e-, p+","l");
	  leg->AddEntry(hrec_pm,"e+, p-","l");
	  leg->AddEntry(hrec_pp,"e+, p+","l");
	  leg->Draw();
	  
	  // Pad 1 - BSA
	  c->cd(1);
	  ymax = 0;
	  for(TH1D* h : {hbsa,hbsamc}) if(h){ if(h->GetMaximum()>ymax) ymax=std::max(ymax,h->GetMaximum()); }
	  style(hbsa, kBlue);
	  hbsa->SetMarkerStyle(kFullDiamond);
	  hbsa->SetMarkerColor(kBlue);
	  hbsa->SetMarkerSize(2);
	  style(hbsamc, kBlack);
	  hbsamc->SetMarkerStyle(kOpenCircle);
	  hbsamc->SetMarkerColor(kBlack);
	  hbsamc->SetMarkerSize(2);
	  if(rname == "B0"){
	    hbsa->SetTitle(Form("%s: Q^{2}[%.2f,%.2f]  x_{B}[%.4g,%.4g]  |t|[%.3g,%.3g];#phi_{h} [deg];A_{LU}",
				rname,
				binning.q2Low(q), binning.q2High(q),
				binning.xBLow(region,q,x), binning.xBHigh(region,q,x),
				binning.tLow(region,q,x,t), binning.tHigh(region,q,x,t)));
	  }
	  else hbsa->SetTitle("");
	  hbsa->GetYaxis()->SetTitleSize(0.05);
	  hbsa->GetYaxis()->SetTitleOffset(1.);
          hbsa->GetYaxis()->SetLabelSize(0.05);
	  hbsa->GetXaxis()->SetTitleSize(0.05);
	  hbsa->GetXaxis()->SetTitleOffset(0.90);
          hbsa->GetXaxis()->SetLabelSize(0.05);
	  hbsa->SetMinimum(-1.);
          hbsa->SetMaximum(1.);
	  hbsa->Draw();
	  hbsamc->Draw("same");
	  // ePIC text label
	  TLatex* tePICLabel = new TLatex(0.14, 0.21, 
					  Form("#splitline{ePIC #bf{Performance %s, %s GeV}}{#bf{ep #rightarrow e'p'#gamma, L_{proj} = %.1f fb^{-1}}}", campaign.Data(), energy.Data(), EIClumi/1e15));
	  tePICLabel->SetNDC();
	  tePICLabel->SetTextSize(0.05);
	  tePICLabel->Draw("same");

	  //----------------------------------------------------------------
	  // Fit A_LU
	  //----------------------------------------------------------------
	  // Define ALU fit function and initialise parameters
	  TF1* fit_ALU = new TF1("fit_ALU",ALU_Func,0.,360.,2);
	  fit_ALU->SetParNames("A","B");
	  fit_ALU->SetParameters(0.5,0.05);
	  // Fit
	  hbsa->Fit("fit_ALU","","",0,360);

	  // Pad 2 - TSA
	  c->cd(2);
	  ymax = 0;
	  for(TH1D* h : {htsa,htsamc}) if(h){ if(h->GetMaximum()>ymax) ymax=std::max(ymax,h->GetMaximum()); }
	  style(htsa, kBlue);
	  htsa->SetMarkerStyle(kFullDiamond);
	  htsa->SetMarkerColor(kBlue);
	  htsa->SetMarkerSize(2);
	  style(htsamc, kBlack);
	  htsamc->SetMarkerStyle(kOpenCircle);
	  htsamc->SetMarkerColor(kBlack);
	  htsamc->SetMarkerSize(1.5);
	  if(haddir == "T") htsa->SetTitle(";#phi_{h} [deg];A_{UT}");
	  else htsa->SetTitle(";#phi_{h} [deg];A_{UL}");
	  htsa->GetYaxis()->SetTitleSize(0.05);
	  htsa->GetYaxis()->SetTitleOffset(1.);
          htsa->GetYaxis()->SetLabelSize(0.05);
	  htsa->GetXaxis()->SetTitleSize(0.05);
	  htsa->GetXaxis()->SetTitleOffset(0.90);
          htsa->GetXaxis()->SetLabelSize(0.05);
	  htsa->SetMinimum(-1.);
          htsa->SetMaximum(1.);
	  htsa->Draw();
	  htsamc->Draw("same");
	  TLegend* leg2 = new TLegend(0.14,0.15,0.53,0.35);
	  leg2->SetLineWidth(0);
	  leg2->SetFillStyle(1);
	  leg2->AddEntry(htsamc,"MC gen.","lp");
	  leg2->AddEntry(htsa,"Raw reco.","lp");
	  leg2->Draw();
	  
	  // Pad 3 - DSA
	  c->cd(3);
	  ymax = 0;
	  for(TH1D* h : {hdsa,hdsamc}) if(h){ if(h->GetMaximum()>ymax) ymax=std::max(ymax,h->GetMaximum()); }
	  style(hdsa, kBlue);
	  hdsa->SetMarkerStyle(kFullDiamond);
	  hdsa->SetMarkerColor(kBlue);
	  hdsa->SetMarkerSize(2);
	  style(hdsamc, kBlack);
	  hdsamc->SetMarkerStyle(kOpenCircle);
	  hdsamc->SetMarkerColor(kBlack);
	  hdsamc->SetMarkerSize(2);
	  if(haddir == "T") hdsa->SetTitle(";#phi_{h} [deg];A_{LT}");
	  else hdsa->SetTitle(";#phi_{h} [deg];A_{LL}");
	  hdsa->GetYaxis()->SetTitleSize(0.05);
	  hdsa->GetYaxis()->SetTitleOffset(1.);
          hdsa->GetYaxis()->SetLabelSize(0.05);
	  hdsa->GetXaxis()->SetTitleSize(0.05);
	  hdsa->GetXaxis()->SetTitleOffset(0.90);
          hdsa->GetXaxis()->SetLabelSize(0.05);
	  hdsa->SetMinimum(-1.);
          hdsa->SetMaximum(1.);
	  hdsa->Draw();
	  hdsamc->Draw("same");

	 

	  // Print Asymmetry values
	  float counts =  hrec_mm->Integral()+hrec_mp->Integral()+hrec_pm->Integral()+hrec_pp->Integral();
	  TH1D* h_Q2Diff_Tot = (TH1D*)fInMM->Get(Form("q2diff_%s[%d][%d][%d]",preg,q,x,t))->Clone("q2tot");
	  h_Q2Diff_Tot->Add((TH1D*)fInMP->Get(Form("q2diff_%s[%d][%d][%d]",preg,q,x,t)));
	  h_Q2Diff_Tot->Add((TH1D*)fInPM->Get(Form("q2diff_%s[%d][%d][%d]",preg,q,x,t)));
	  h_Q2Diff_Tot->Add((TH1D*)fInPP->Get(Form("q2diff_%s[%d][%d][%d]",preg,q,x,t)));
	  float q2mean = h_Q2Diff_Tot->GetMean();
	  TH1D* h_XBDiff_Tot = (TH1D*)fInMM->Get(Form("xbdiff_%s[%d][%d][%d]",preg,q,x,t))->Clone("xbtot");
	  h_XBDiff_Tot->Add((TH1D*)fInMP->Get(Form("xbdiff_%s[%d][%d][%d]",preg,q,x,t)));
	  h_XBDiff_Tot->Add((TH1D*)fInPM->Get(Form("xbdiff_%s[%d][%d][%d]",preg,q,x,t)));
	  h_XBDiff_Tot->Add((TH1D*)fInPP->Get(Form("xbdiff_%s[%d][%d][%d]",preg,q,x,t)));
	  float xbmean = h_XBDiff_Tot->GetMean();
	  TH1D* h_TDiff_Tot = (TH1D*)fInMM->Get(Form("tdiff_%s[%d][%d][%d]",preg,q,x,t))->Clone("ttot");
	  h_TDiff_Tot->Add((TH1D*)fInMP->Get(Form("tdiff_%s[%d][%d][%d]",preg,q,x,t)));
	  h_TDiff_Tot->Add((TH1D*)fInPM->Get(Form("tdiff_%s[%d][%d][%d]",preg,q,x,t)));
	  h_TDiff_Tot->Add((TH1D*)fInPP->Get(Form("tdiff_%s[%d][%d][%d]",preg,q,x,t)));
	  float tmean = h_TDiff_Tot->GetMean();

	  TH1D* h_Q2Rec_Tot = (TH1D*)fInMM->Get(Form("q2rec_%s[%d][%d][%d]",preg,q,x,t))->Clone("q2tot");
	  h_Q2Rec_Tot->Add((TH1D*)fInMP->Get(Form("q2rec_%s[%d][%d][%d]",preg,q,x,t)));
	  h_Q2Rec_Tot->Add((TH1D*)fInPM->Get(Form("q2rec_%s[%d][%d][%d]",preg,q,x,t)));
	  h_Q2Rec_Tot->Add((TH1D*)fInPP->Get(Form("q2rec_%s[%d][%d][%d]",preg,q,x,t)));
	  float q2recmean = h_Q2Rec_Tot->GetMean();
	  TH1D* h_XBRec_Tot = (TH1D*)fInMM->Get(Form("xbrec_%s[%d][%d][%d]",preg,q,x,t))->Clone("xbtot");
	  h_XBRec_Tot->Add((TH1D*)fInMP->Get(Form("xbrec_%s[%d][%d][%d]",preg,q,x,t)));
	  h_XBRec_Tot->Add((TH1D*)fInPM->Get(Form("xbrec_%s[%d][%d][%d]",preg,q,x,t)));
	  h_XBRec_Tot->Add((TH1D*)fInPP->Get(Form("xbrec_%s[%d][%d][%d]",preg,q,x,t)));
	  float xbrecmean = h_XBRec_Tot->GetMean();
	  TH1D* h_TRec_Tot = (TH1D*)fInMM->Get(Form("trec_%s[%d][%d][%d]",preg,q,x,t))->Clone("ttot");
	  h_TRec_Tot->Add((TH1D*)fInMP->Get(Form("trec_%s[%d][%d][%d]",preg,q,x,t)));
	  h_TRec_Tot->Add((TH1D*)fInPM->Get(Form("trec_%s[%d][%d][%d]",preg,q,x,t)));
	  h_TRec_Tot->Add((TH1D*)fInPP->Get(Form("trec_%s[%d][%d][%d]",preg,q,x,t)));
	  float trecmean = h_TRec_Tot->GetMean();

	  vec_q2.push_back(q2mean);
	  vec_xB.push_back(xbmean);
	  vec_t.push_back(tmean);
	     
	  if(region == DVCSBinning::kB0) cout<<"\nHigh-t: ["<<q<<"]["<<x<<"]["<<t<<"] = ["<<q2mean<<"]["<<xbmean<<"]["<<tmean<<"] (accepted) \n\t\t["
					     <<q2recmean<<"]["<<xbrecmean<<"]["<<trecmean<<"] (reconstructed)"<<endl;
	  else cout<<"\nLow-t: ["<<q<<"]["<<x<<"]["<<t<<"] = ["<<q2mean<<"]["<<xbmean<<"]["<<tmean<<"] (accepted) \n\t\t["
		   <<q2recmean<<"]["<<xbrecmean<<"]["<<trecmean<<"] (reconstructed)"<<endl;
	  cout<<"  - Total raw events (scaled to "<<EIClumi/1e15<<" fb-1) = "<<counts<<endl;
	  
	  cout<<"  - A_LU (raw rec.): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    cout<<hbsa->GetBinContent(phi+1);
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;
	  
	  cout<<"  - dA_LU (raw rec.): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    cout<<hbsa->GetBinError(phi+1);
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;

	  if(haddir == "T") cout<<"  - A_UT (raw rec.): [";
	  else if(haddir == "L") cout<<"  - A_UL (raw rec.): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    cout<<htsa->GetBinContent(phi+1);
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;
	  
	  if(haddir == "T") cout<<"  - dA_UT (raw rec.): [";
	  else if(haddir == "L") cout<<"  - dA_UL (raw rec.): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    cout<<htsa->GetBinError(phi+1);
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;

	  if(haddir == "T") cout<<"  - A_LT (raw rec.): [";
	  else if(haddir == "L") cout<<"  - A_LL (raw rec.): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    cout<<hdsa->GetBinContent(phi+1);
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;
	  
	  if(haddir == "T") cout<<"  - dA_LT (raw rec.): [";
	  else if(haddir == "L") cout<<"  - dA_LL (raw rec.): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    cout<<hdsa->GetBinError(phi+1);
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;

	  cout<<"  - Sigma(N) (raw scaled): [";
	  for(int phi{0}; phi < hPhiBins->GetNbinsX(); phi++){
	    float Sigma = hrec_mm->GetBinContent(phi+1) + hrec_mp->GetBinContent(phi+1) + hrec_pm->GetBinContent(phi+1) + hrec_pp->GetBinContent(phi+1);
	    cout<<Sigma;
	    if(phi < hPhiBins->GetNbinsX()-1) cout<<",";
	  }
	  cout<<"]"<<endl;

	  // Last minute changes to plots
	  // Print mean kinematics on plot rather than in title
	  c->cd(1);
	  TLatex* tLabelQ2 = new TLatex(0.64, 0.82, Form("<Q^{2}> = %.2f GeV^{2}",q2mean));
	  TLatex* tLabelxB = new TLatex(0.64, 0.75, Form("<x_{B}> = %.4g",xbmean));
	  TLatex* tLabelt  = new TLatex(0.64, 0.68, Form("<-t> = %.2f GeV^{2}",tmean));
	  for(TLatex* t : {tLabelQ2,tLabelxB,tLabelt}){
	    t->SetNDC();
	    t->SetTextSize(0.05);
	    t->Draw("same");
	  }
	  
	  // Finally, print
	  // If lowest x/t bin, print out as png for analysis note
	  if(page == 1) c->Print(Form("../figs/TDRAsym_%s_%i_%i.png",energy.Data(),x,t));
	  c->Print(Form("DVCSasym_temp%03d.pdf", ++page));
	  c->Close();
	  
	  // Pull mean xB and ALU fit parameters out of loop
	  if(region==DVCSBinning::kRP){
	    ALU.push_back(fit_ALU->GetParameter(0));
	    ALU_err.push_back(fit_ALU->GetParError(0));
	    avt.push_back(tmean);
	  }
	  xbmean_plot = xbmean;


	  //----------------------------------------------------------------
	  // Plot single ALU  - lowest Q2/xB/t from RP
	  //----------------------------------------------------------------
	  if(region==DVCSBinning::kRP && q==0 && x==0 && t==0){
	    auto csing = new TCanvas("c_single","",800,800);
	    csing->cd();
	    
	    // Plot BSA
	    // Modify axis labels
	    hbsa->GetXaxis()->SetTitle("#phi_{h} [deg]");
	    hbsa->GetXaxis()->SetTitleSize(0.04);
	    hbsa->GetXaxis()->SetTitleOffset(1.1);
	    hbsa->GetXaxis()->SetLabelSize(0.04);
	    hbsa->GetYaxis()->SetTitle("A_{LU}");
	    hbsa->GetYaxis()->SetTitleSize(0.04);
	    hbsa->GetYaxis()->SetTitleOffset(1.1);
	    hbsa->GetYaxis()->SetLabelSize(0.04);
	    // Draw
	    hbsa->Draw();
	    hbsamc->Draw("same");
	    // Draw fit
	    
	    // ePIC text label
	    TLatex* tePICLabel_mini = new TLatex(0.13, 0.83, 
						 Form("#splitline{ePIC #bf{Performance %s, %s GeV}}{#bf{ep #rightarrow e'p'#gamma, L_{proj} = %.1f fb^{-1}}}", campaign.Data(), energy.Data(), EIClumi/1e15));
	    tePICLabel_mini->SetNDC();
	    tePICLabel_mini->SetTextSize(0.04);
	    tePICLabel_mini->Draw("same");

	    TLatex* tLabelQ2_mini = new TLatex(0.15, 0.29, Form("<Q^{2}> = %.2f GeV^{2}",q2mean));
	    TLatex* tLabelxB_mini = new TLatex(0.15, 0.22, Form("<x_{B}> = %.4g",xbmean));
	    TLatex* tLabelt_mini  = new TLatex(0.15, 0.15, Form("<-t> = %.2f GeV^{2}",tmean));
	    for(TLatex* t : {tLabelQ2_mini,tLabelxB_mini,tLabelt_mini}){
	      t->SetNDC();
	      t->SetTextSize(0.04);
	      t->Draw("same");
	    }

	    // Add legend
	    auto l = new TLegend(0.6,0.62,0.88,0.78);
	    l->SetLineWidth(0);
	    l->SetFillStyle(0);
	    l->AddEntry(hbsamc,"#bf{EpIC} MC","lp");
	    l->AddEntry(hbsa,"Raw reco.","lp");
	    l->Draw();
	    
	    csing->Print(Form("../figs/DVCS_ALUsingle_%s.png",energy.Data()));
	    csing->Close();
	  }
	  //----------------------------------------------------------------
	  //----------------------------------------------------------------
	  //----------------------------------------------------------------
	  
	} // rof (t bins)

	if(region==DVCSBinning::kRP){
	  //----------------------------------------------------------------
	  // Extract vectors into arrays for plotting ALU
	  //----------------------------------------------------------------
	  const int tbins = ALU.size();
	  float y[tbins], y_err[tbins], t_cent[tbins], t_err[tbins];
	  for(int i{0}; i<tbins; i++){
	    y[i]=ALU[i];
	    y_err[i]=ALU_err[i];
	    t_cent[i]=avt[i];
	    t_err[i]=0;
	  }

	  //----------------------------------------------------------------
	  // Plot ALU amplitude
	  //----------------------------------------------------------------
	  cALU->cd();
	  auto gr = new TGraphErrors(tbins,t_cent,y,t_err,y_err);
	  gr->SetLineColor(ROOTColours[x]);
	  gr->SetLineWidth(2);
	  gr->SetMarkerColor(ROOTColours[x]);
	  gr->SetMarkerStyle(20+x);
	  gr->SetMarkerSize(1.5);
	  gr->Draw("P same");

	  leg_ALU->AddEntry(gr,Form("<x_{B}> = %.2e",xbmean_plot),"lp");
	}
	
      } // rof (xB bins)          
    } // rof (detector regions)

    //----------------------------------------------------------------
    // Add legend to ALU plot
    //----------------------------------------------------------------
    cALU->cd();
    leg_ALU->Draw();
    cALU->Print(Form("DVCS_ALU_temp%i.pdf", q));
    cALU->Close();
    
  } // rof (Q2 bins)


  //----------------------------------------------------------------
  // Create and plot x:Q2, x:|t|/Q2
  //----------------------------------------------------------------

  // Turn vectors into arrays
  const int npoints = vec_t.size();
  float minq2{1}, minx{1};
  float maxq2{0}, maxx{0};
  float allq2[npoints], allx[npoints], alltdivq2[npoints];
  for(int i{0}; i<npoints; i++){
    allq2[i] = vec_q2[i];
    allx[i] = vec_xB[i];
    alltdivq2[i] = vec_t[i]/vec_q2[i];

    if(vec_q2[i] < minq2 && vec_q2[i] > 0) minq2 = vec_q2[i];
    if(vec_q2[i] > maxq2) maxq2 = vec_q2[i];
    if(vec_xB[i] < minx && vec_xB[i] > 0) minx = vec_xB[i];
    if(vec_xB[i] > maxx) maxx = vec_xB[i];
  }

  // Create histograms for axes
  TH2D* hAxes_xq2 = new TH2D("axes_xq2","",1,1e-4,1e-1,1,0.9*minq2,1.5*maxq2);
  hAxes_xq2->SetTitle("");
  hAxes_xq2->GetXaxis()->SetTitle("x_{B}");
  hAxes_xq2->GetXaxis()->SetTitleOffset(1.2);
  hAxes_xq2->GetYaxis()->SetTitle("Q^{2} [GeV^{2}]");

  TH2D* hAxes_xtoverq2 = new TH2D("axes_xtoverq2","",1,1e-4,1e-1,1,1e-3,3);
  hAxes_xtoverq2->SetTitle("");
  hAxes_xtoverq2->GetXaxis()->SetTitle("x_{B}");
  hAxes_xtoverq2->GetXaxis()->SetTitleOffset(1.2);
  hAxes_xtoverq2->GetYaxis()->SetTitle("|t|/Q^{2}");
  hAxes_xtoverq2->GetYaxis()->SetTitleOffset(1.);

  // Create canvases and plot for axes
  // 1) x vs Q2
  TCanvas* c_xq2 = new TCanvas("xvq2","",800,800);
  c_xq2->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hAxes_xq2->Draw("");
  TGraph* g_xvq2 = new TGraph(npoints,allx,allq2);
  g_xvq2->SetMarkerStyle(20);
  g_xvq2->SetMarkerColor(kGray+2);
  g_xvq2->SetMarkerSize(1.5);
  g_xvq2->Draw("P same");
  // Add lines for y-limits (0.01, 0.9)
  TLine* l_ylo = new TLine(calcX(hAxes_xq2->GetYaxis()->GetXmin(), 0.01, fEBeam, fPBeam),hAxes_xq2->GetYaxis()->GetXmin(),hAxes_xq2->GetXaxis()->GetXmax(),calcQ2(hAxes_xq2->GetXaxis()->GetXmax(), 0.01, fEBeam, fPBeam));
  l_ylo->SetLineWidth(2);
  l_ylo->SetLineColor(kP6Blue);
  l_ylo->Draw("same");
  TLine* l_yhi = new TLine(calcX(hAxes_xq2->GetYaxis()->GetXmin(), 0.9, fEBeam, fPBeam),hAxes_xq2->GetYaxis()->GetXmin(),calcX(hAxes_xq2->GetYaxis()->GetXmax(), 0.9, fEBeam, fPBeam),hAxes_xq2->GetYaxis()->GetXmax());
  l_yhi->SetLineWidth(2);
  l_yhi->SetLineColor(kP6Red);
  l_yhi->Draw("same");
  // Add text label
  TLatex* tePICLabel_binplot = new TLatex(0.13, 0.83, 
					  Form("#splitline{ePIC #bf{Performance}}{#bf{%s, %s GeV}}", campaign.Data(), energy.Data()));
  tePICLabel_binplot->SetNDC();
  tePICLabel_binplot->SetTextSize(0.04);
  tePICLabel_binplot->Draw("same");
  // Add legend
  TLegend* leg_xq2 = new TLegend(0.14,0.6,0.43,0.76);
  leg_xq2->SetLineWidth(0);
  leg_xq2->SetFillStyle(0);
  leg_xq2->AddEntry(g_xvq2,"Kinematic bins","p");
  leg_xq2->AddEntry(l_ylo,"y = 0.01","l");
  leg_xq2->AddEntry(l_yhi,"y = 0.9","l");
  leg_xq2->Draw();
  // Save
  c_xq2->Print(Form("../figs/DVCS_binnedxq2_%s.png",energy.Data()));
  //c_xq2->Close();

  // 1) x vs Q2
  TCanvas* c_xtoverq2 = new TCanvas("xvtoverq2","",800,800);
  c_xtoverq2->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hAxes_xtoverq2->Draw("");
  TGraph* g_xvtoverq2 = new TGraph(npoints,allx,alltdivq2);
  g_xvtoverq2->SetMarkerStyle(20);
  g_xvtoverq2->SetMarkerColor(kGray+2);
  g_xvtoverq2->SetMarkerSize(1.5);
  g_xvtoverq2->Draw("P same");
  // Add text label
  tePICLabel_binplot->Draw("same");
  // Add legend
  TLegend* leg_xtoverq2 = new TLegend(0.11,0.12,0.48,0.21);
  leg_xtoverq2->SetLineWidth(0);
  leg_xtoverq2->SetFillStyle(0);
  leg_xtoverq2->AddEntry(g_xvq2,"Kinematic bins","p");
  leg_xtoverq2->Draw();
  // Save
  c_xtoverq2->Print(Form("../figs/DVCS_binnedxtoverq2_%s.png",energy.Data()));
  c_xtoverq2->Close();
	    
  //std::cout<<"...Cleaning up files..."<<std::endl;
  TString filePlots = "../figs/DVCSAsymPlots_" + campaign + "_" + energy + "_" + haddir + ".pdf";
  //std::cout<<"Moving plots to "<<filePlots<<std::endl;
  gSystem->Exec("pdfunite DVCSasym_temp*.pdf " + filePlots);
  gSystem->Exec("rm DVCSasym_temp*.pdf");
  
  TString ALUPlots = "../figs/DVCSALUPlots_" + campaign + "_" + energy + "_" + haddir + ".pdf";
  gSystem->Exec("pdfunite DVCS_ALU_temp*.pdf " + ALUPlots);
  gSystem->Exec("rm DVCS_ALU_temp*.pdf");

  return;
}
