#include <Riostream.h>
#include <iostream>
#include "TH3.h"
#include "TH2.h"
#include "TH1.h"
#include "TCanvas.h"
#include "TProfile3D.h"
#include "TMath.h"
#include "TGraph.h"
#include "TAxis.h"
#include "TFitResultPtr.h"
//#ifndef ROOT_Fit_FitResult
#define ROOT_Fit_FitResult
#include "Math/IFunctionfwd.h"
#include "Math/IParamFunctionfwd.h"
#include <vector>
#include <map>
#include <string>
#include <cmath>
#include <memory>

using namespace std;


Double_t fitB1(double_t *x, Double_t *par)
{
  // Double_t Gaus(Double_t *x, Double_t *par, Bool_t norm = kFALSE)
  Double_t arg = 0;
  if (par[2] != 0)
    arg = (x[0] - par[1]) / par[2];
  {
    Double_t fitval = par[0] * TMath::Gaus(x[0], par[1], par[2]) + par[3] * x[0] * x[0] + par[4] * x[0] + par[5];
    return fitval;
  }
}

Double_t gaus(double_t *x, Double_t *par)
{
  // Double_t Gaus(Double_t *x, Double_t *par, Bool_t norm = kFALSE)
  Double_t arg = 0;
  if (par[2] != 0)
    arg = (x[0] - par[1]) / par[2];
  {
    Double_t fitval = par[0] * TMath::Gaus(x[0], par[1], par[2]);
    return fitval;
  }
}
Double_t pol(double_t *x, Double_t *par)
{
  Double_t p = par[0] * x[0] + par[1];
  return p;
}

Double_t pol2(double_t *x, Double_t *par)
{
  Double_t p = par[0] * x[0] * x[0] + par[1] * x[0] + par[2];
  return p;
}

Double_t pol3(double_t *x, Double_t *par)
{
  Double_t p = par[0] * x[0] * x[0] * x[0] + par[1] * x[0] * x[0] + par[2] * x[0] + par[3];
  return p;
}
Double_t polpowerl(double_t *x, Double_t *par)

{
  if (par[8] < x[0])
  {
    Double_t fitval = par[0] * x[0] + par[1] + par[2] * TMath::Power((par[3] - x[0]), par[4]);
    return fitval;
  }

  else
  {
    Double_t fitval = par[0] * x[0] + par[1] + par[2] - par[2] + par[3] - par[3] + par[4] - par[4];
    return fitval;
  }
}

void step1_h_mass_storage_2018()
{
  TFile *fin = TFile::Open("2018.root", "read");
  TDirectoryFile *dir = (TDirectoryFile *)fin->Get("PWGLF_StrVsMult");
  THashList *list1 = (THashList *)dir->Get("chists_K0S_variations");
  THashList *list2 = (THashList *)dir->Get("chists_eve_variations");

  Double_t va[7] = {10, 16., 22., 28., 34, 40., 46}; // binning for K0s ProperLifetime

  // TH1D *variation = new TH1D("variation", "", 10, va);

  TF1 *g = new TF1("g", gaus, 0.41, 0.59, 3);
  TF1 *func3 = new TF1("func3", fitB1, 0.41, 0.59, 6);
  TF1 *fSignal0 = new TF1("fSignal0", gaus, 0.41, 0.59, 3);
  TF1 *fBkg = new TF1("fBkg", pol2, 0.41, 0.59, 3);

  Double_t xa[38] = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5, 6.5, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0};
  //Double_t xa[27] = {0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.1, 2.3, 2.5, 2.7, 2.9, 3.1, 3.3, 3.6, 3.8, 4.0, 4.5, 5., 5.5, 6.5, 8.0, 10.0, 12.0, 16.0};

 
   TFile *outputFile = TFile::Open("2018_Raw_sw_2030.root", "recreate");
  if (!outputFile || !outputFile->IsOpen())
  {
    Printf("Cannot Open OUTPUT file");
    return;
  }
for (Int_t c =2; c<3; c++) {

  Int_t cent_le = 10*c;
  Int_t cent_he = cent_le + 10;
 
  TH1D *ptspectrum = new TH1D("ptspectrum", " ", 37, xa);
  TH1D *lowedge = new TH1D("lowedge", " ", 37, xa);
  TH1D *highedge = new TH1D("highedge", " ", 37, xa);
  TH1D *lowbin = new TH1D("lowbin", " ", 37, xa);
  TH1D *highbin = new TH1D("highbin", " ", 37, xa);
  TH3D *h3 = (TH3D *)list1->FindObject("h3_ptmasscent_def");
  TH1D *hevents = (TH1D *)list2->FindObject("hcent");

  Int_t Nevents = hevents->Integral(hevents->GetXaxis()->FindBin(cent_le + 0.001), hevents->GetXaxis()->FindBin(cent_he - 0.001));

  Double_t mean[37] = {0.};
  Double_t sigma[37] = {0.};

  for (Int_t j = 0; j < 37; j++)
  {

    TH1D *h1d = (TH1D *)h3->ProjectionY(Form("p_{T} : %3.1f-%3.1f GeV/c, cent : %d-%d", xa[j], xa[j + 1], cent_le, cent_he),
                                        h3->GetXaxis()->FindBin(xa[j] + 0.001), h3->GetXaxis()->FindBin(xa[j + 1] - 0.001), h3->GetZaxis()->FindBin(cent_le + 0.001), h3->GetZaxis()->FindBin(cent_he - 0.001), "e");

    func3->SetParLimits(1, 0.4856, 0.52);

    func3->SetParLimits(2, 0.001, 0.04);
   
    h1d->Fit("func3", "S", "", 0.46, 0.54); 

    if (j>28) h1d->Fit("func3", "S", "", 0.41, 0.59);

    mean[j] = func3->GetParameter(1);
    sigma[j] = func3->GetParameter(2); 
    
    Double_t lowlim = mean[j] -  10. * sigma[j];
    Double_t highlim = mean[j] + 10. * sigma[j];

    lowbin->SetBinContent(j+1, lowlim);
    highbin->SetBinContent(j+1, highlim); 
    
    
    }

 for (Int_t j = 0; j < 37; j++)
  {

    TH1D *h1d = (TH1D *)h3->ProjectionY(Form("p_{T} : %3.1f-%3.1f GeV/c, cent : %d-%d", xa[j], xa[j + 1], cent_le, cent_he),
                                        h3->GetXaxis()->FindBin(xa[j] + 0.001), h3->GetXaxis()->FindBin(xa[j + 1] - 0.001), h3->GetZaxis()->FindBin(cent_le + 0.001), h3->GetZaxis()->FindBin(cent_he - 0.001), "e");

    func3->SetParLimits(1, 0.4856, 0.52);

    func3->SetParLimits(2, 0.001, 0.04);
   
    TCanvas *c4 = new TCanvas("c4", "", 800, 800);
    c4->cd();
    TFitResultPtr fFitResultPtr = h1d->Fit("func3", "S", "", 0.46, 0.54); // lb 46-53 //16
     
    Double_t lowlim = mean[j] - 10. * sigma[j];
    Double_t highlim = mean[j] + 10. * sigma[j];
   if (j>28) fFitResultPtr = h1d->Fit("func3", "S", "", lowlim, highlim);
   //if (j>30) fFitResultPtr = h1d->Fit("func3", "S", "", lowlim, highlim);

    h1d->SetTitle(Form("K_{0}^{s} Inv.Mass, p_{T} = %f - %f, Centrality = %d - %d  %d", xa[j], xa[j + 1], cent_le, cent_he));

    gStyle->SetOptFit(1111);

    // Store fitting parameters in a covariant matrix

    TMatrixDSym fCovMatrix = fFitResultPtr->GetCovarianceMatrix();
    double *fCovMatArray_total = fCovMatrix.GetMatrixArray();
    double fCovMatArray_bkg[9] = {1., 1., 1., 1., 1., 1., 1., 1., 1.}; 

    // fCovMatArray_total = fCovMatrix.GetMatrixArray();
    Int_t sizeofCovMatArray_total = sizeof(fCovMatArray_total);
    Printf("Length of fCovMatArray_total = %d", sizeofCovMatArray_total);

    // print Covariant Matrix values
    for (Int_t ipar = 0; ipar < sizeofCovMatArray_total; ipar++)
    {
      Printf("parameter.No= %d, fCovMatArray_total[%d]=%f", ipar, ipar, fCovMatArray_total[ipar]);
    }

    Int_t kNBkgParam = 3;
    Int_t kNSignalParam = 3;
    Int_t kNTotalParam = 6;
    Double_t parBkg[3] = {0., 0., 0.}; //, 0., 0., 0.};
    Double_t parSignal[3] = {0., 0., 0.};

    // Get Background fitting parameters
    for (int iPar = 0; iPar < kNBkgParam; iPar++)
    {

      for (int jPar = 0; jPar < kNBkgParam; jPar++)
      {

        fCovMatArray_bkg[(kNBkgParam)*iPar + jPar] = fCovMatArray_total[(kNSignalParam) * (kNTotalParam + 1) + iPar * (kNTotalParam) + jPar];
      }

      parBkg[iPar] = h1d->GetFunction("func3")->GetParameter(iPar + kNSignalParam);
    }

    // Bkg
    fBkg->SetParameter(0, parBkg[0]);
    fBkg->SetParameter(1, parBkg[1]);
    fBkg->SetParameter(2, parBkg[2]);
   
    fBkg->Draw("same");
    fBkg->SetLineColor(kBlue);

    // Get signal fitting parameters
    for (Int_t par = 0; par < kNSignalParam; par++)
    {

      parSignal[par] = h1d->GetFunction("func3")->GetParameter(par);
    }

    fSignal0->SetParameter(0, parSignal[0]);
    fSignal0->SetParameter(1, parSignal[1]);
    fSignal0->SetParameter(2, parSignal[2]);

  
    Int_t kMean = 1;

    Int_t kSigma = 2;

    TH1D *h_mass = (TH1D *)h1d;

    // Integration

    Double_t fIntegralBkg = fBkg->Integral(h_mass->GetXaxis()->GetBinLowEdge(h_mass->GetXaxis()->FindBin(fSignal0->GetParameter(kMean) - 3.0 * fSignal0->GetParameter(kSigma))), h_mass->GetXaxis()->GetBinUpEdge(h_mass->GetXaxis()->FindBin(fSignal0->GetParameter(kMean) + 3.0 * fSignal0->GetParameter(kSigma)))) / h_mass->GetBinWidth(1);

    Double_t fIntegralErrBkg = fBkg->IntegralError(h_mass->GetXaxis()->GetBinLowEdge(h_mass->GetXaxis()->FindBin(fSignal0->GetParameter(kMean) - 3.0 * fSignal0->GetParameter(kSigma))), h_mass->GetXaxis()->GetBinUpEdge(h_mass->GetXaxis()->FindBin(fSignal0->GetParameter(kMean) + 3.0 * fSignal0->GetParameter(kSigma))), parBkg, fCovMatArray_bkg) / h_mass->GetBinWidth(1);

    Double_t fIntegralTotal = h_mass->Integral(h_mass->GetXaxis()->FindBin(fSignal0->GetParameter(kMean) - 3.0 * fSignal0->GetParameter(kSigma)), h_mass->GetXaxis()->FindBin(fSignal0->GetParameter(kMean) + 3.0 * fSignal0->GetParameter(kSigma)));

    Double_t fIntegralErrTotal = TMath::Sqrt(fIntegralTotal);

    Double_t fRawSignal = fIntegralTotal - fIntegralBkg;

    Double_t fRawSignalErr = TMath::Sqrt(fIntegralErrBkg * fIntegralErrBkg + fIntegralErrTotal * fIntegralErrTotal);


    ptspectrum->SetBinContent(j + 1, fRawSignal / (xa[j + 1] - xa[j]) / Nevents);

    ptspectrum->SetBinError(j + 1, fRawSignalErr / (xa[j + 1] - xa[j]) / Nevents);

    Double_t low_edge=(fSignal0->GetParameter(kMean))-3.0*(fSignal0->GetParameter(kSigma));
    Double_t high_edge=(fSignal0->GetParameter(kMean))+3.0*(fSignal0->GetParameter(kSigma));

    lowedge->SetBinContent(j+1, low_edge);
    highedge->SetBinContent(j+1, high_edge);

    outputFile->cd();
    c4->Write(Form("c_mass_ptbin%d_cent%d%d", j+1, cent_le, cent_he));
    h1d->Write(Form("h_mass_ptbin%d_cent%d%d", j+1, cent_le, cent_he));
    
  }
  TCanvas *c78 = new TCanvas("c78", "", 800, 800);
  ptspectrum->SetTitle(Form("K0s Default p_{T} Spectrum centrality: [%3.1f-%3.1f] %;p_{T} (GeV/c);1/N_{events}dN/dydp_{T}", 0.00, 10.00));
  c78->SetLogy();
  ptspectrum->Draw();
  Printf("Nevents = %d", Nevents);

  outputFile->cd();
  ptspectrum->SetName(Form("ptspectrum_raw_%d%d", cent_le, cent_he));
  lowbin->Write(Form("low%d%d", cent_le, cent_he));
  highbin->Write(Form("high%d%d", cent_le, cent_he));
  lowedge->Write(Form("lowedge%d%d", cent_le, cent_he));
  highedge->Write(Form("highedge%d%d", cent_le, cent_he));

  ptspectrum->Write();
  
  }
outputFile->Close();
}
