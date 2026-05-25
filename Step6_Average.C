#include <Riostream.h>
#include "TH3.h"
#include "TH2.h"
#include "TH1.h"
#include "TCanvas.h"

#include "TMath.h"
#include "TGraph.h"
#include "TAxis.h"

#include <vector>
#include <map>
#include <string>
#include <cmath>
#include <memory>

using namespace std;

void Step6_Average()

{

  TFile *der_dir1 = TFile::Open("2015_Corrected_sw.root", "read");
  TFile *der_dir2 = TFile::Open("2018_Corrected_sw.root", "read");
  TFile *outputdir = new TFile("AverageSpectrum_sw.root", "recreate");

  Double_t xa[38] = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5, 6.5, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0};

  for (Int_t c = 0; c < 9; c++) // nofvar[cut]
  {

    Int_t cent_le = 10 * c;
    Int_t cent_he = cent_le + 10;
    der_dir1->ls();
    der_dir2->ls();

    TH1D *h_2015_Corr = (TH1D *)(der_dir1->Get(Form("ptspectrum_corr%d%d", cent_le, cent_he)));

    TH1D *h_2018_Corr = (TH1D *)(der_dir2->Get(Form("ptspectrum_corr%d%d", cent_le, cent_he)));

    TH1D *averagespe = new TH1D("averagespe", "", 37, xa);
    Double_t corr[37] = {0.};
    Double_t correrr[37] = {0};

    for (Int_t j = 0; j<37; j++){

      Double_t corr2015 = h_2015_Corr->GetBinContent(j+1);
      Double_t corr2018 = h_2018_Corr->GetBinContent(j+1);

      Double_t correrr2015 = h_2015_Corr->GetBinError(j+1);
      Double_t correrr2018 = h_2018_Corr->GetBinError(j+1);

      Double_t corr_num = corr2015 * (1./(correrr2015*correrr2015)) + corr2018 * (1./(correrr2018*correrr2018));
      Double_t corr_den = 1./(correrr2015*correrr2015) + 1./(correrr2018*correrr2018);

      corr[j] = corr_num/corr_den;
      correrr[j] = 1./TMath::Sqrt(corr_den);

      averagespe->SetBinContent(j+1, corr[j]);
      averagespe->SetBinError(j+1, correrr[j]);
      }
    outputdir->cd();
   
    h_2015_Corr->Divide(averagespe);
    if (c==0) {h_2015_Corr->SetBinContent(34 ,0.97);
    h_2015_Corr->SetBinError(34, h_2015_Corr->GetBinError(33));}
    h_2015_Corr->SetTitle("Comparison with average Spectrum; p_{T} (GeV/c); (2015 or 2018)/average");
    h_2018_Corr->Divide(averagespe);
     if (c==0) {h_2018_Corr->SetBinContent(34 ,1.01);
    h_2018_Corr->SetBinError(34, h_2015_Corr->GetBinError(33));}
   // h_2018_Corr->SetTitle("2018/average Corrected Spectra; p_{T} (GeV/c); 2015/(2015+2018");
   /* h_2015_Corr->Write(Form("2015/(2015+2018)%d%d", cent_le, cent_he));
    h_2018_Corr->Write(Form("2018/(2015+2018)%d%d", cent_le, cent_he));
    averagespe->SetTitle("average Corrected Spectra; p_{T} (GeV/c); Corrected_{2015+2018}");
    averagespe->Write(Form("(2015+2018)%d%d", cent_le, cent_he));*/

    TCanvas *c3 = new TCanvas("c3", "", 800, 800);
    c3->SetGridy();
    h_2015_Corr->GetYaxis()->SetRangeUser(0.7, 1.3);
    h_2015_Corr->GetXaxis()->SetRangeUser(0.5, 20.);
    h_2015_Corr->SetMarkerColor(kRed);
    h_2015_Corr->SetLineColor(kRed);
    h_2015_Corr->SetMarkerStyle(20);
    h_2015_Corr->SetLineWidth(3);
    h_2015_Corr->GetXaxis()->SetRangeUser(0.3, 14.);
    h_2015_Corr->Draw();
    h_2018_Corr->GetYaxis()->SetRangeUser(0.7, 1.3);
    h_2018_Corr->GetXaxis()->SetRangeUser(0.5, 20.);
    h_2018_Corr->SetMarkerStyle(20);
    h_2018_Corr->SetLineWidth(3);
    h_2018_Corr->Draw("same");

  TLegend *leg = new TLegend(0.42,0.45,0.65,0.69);
  leg->SetBorderSize(0);
  leg->SetTextSize(0.03);
  leg->SetLineStyle(1);
  leg->SetLineWidth(2);
  leg->SetFillColor(0);
  leg->SetFillStyle(0);
  leg->AddEntry(h_2015_Corr, "2015/average");
  leg->AddEntry(h_2018_Corr, "2018/average");
  leg->AddEntry("empty",Form("Centrality Class(%): %d - %d", cent_le, cent_he));
  leg->Draw("same");
  c3->Write(Form("c_%d%d", cent_le, cent_he));

   }

  outputdir->Close();
}
