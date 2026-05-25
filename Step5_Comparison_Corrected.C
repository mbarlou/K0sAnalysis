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

void Step5_Comparison_Corrected()

{

  TFile *der_dir1 = TFile::Open("2015_Corrected_151_old_train.root", "read");
  TFile *der_dir2 = TFile::Open("2018_Corrected_151_old_train.root", "read");
  
  TFile *outputdir = new TFile("Ratios_Corrected_151.root", "recreate");

  for (Int_t c = 1; c < 9; c++) // nofvar[cut]
  {

    Int_t cent_le = 10 * c;
    Int_t cent_he = cent_le + 10;
    der_dir1->ls();
    der_dir2->ls();

    TH1D *h_2015_Corr = (TH1D *)(der_dir1->Get(Form("ptspectrum_corr%d%d", cent_le, cent_he)));

    TH1D *h_2018_Corr = (TH1D *)(der_dir2->Get(Form("ptspectrum_corr%d%d", cent_le, cent_he)));


    outputdir->cd();
   
    h_2015_Corr->Divide(h_2018_Corr);

   // h_2015_Corr->GetXaxis()->SetRangeUser(0.3,14.);
    h_2015_Corr->SetTitle("2015/2018  Corrected Spectra; p_{T} (GeV/c); 2015/2018");
    h_2015_Corr->SetMarkerStyle(20);

    h_2015_Corr->Write(Form("%d%d", cent_le, cent_he));
    }

  outputdir->Close();
}
