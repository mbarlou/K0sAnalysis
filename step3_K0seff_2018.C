#include <Riostream.h>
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

    if (par[2] != 0)
    {

        Double_t fitval = par[0] * TMath::Gaus(x[0], par[1], par[2]) + par[3] * x[0] * x[0] + par[4] * x[0] + par[5]; //*TMath::Power((par[7]-x[0]),par[8]);
        return fitval;
    }
}

Double_t pol2(double_t *x, Double_t *par)
{
    Double_t p = par[0] * x[0] * x[0] + par[1] * x[0] + par[2];
    return p;
}

Double_t gausl(double_t *x, Double_t *par)
{

    if (par[2] != 0)
    {
        Double_t fitval = par[0] * TMath::Gaus(x[0], par[1], par[2]); // 0.100000001;
        return fitval;
    }
}

void step3_K0seff_2018()

{
    TFile *fin = TFile::Open("2018_MC_Inc_new.root", "read");
    TDirectoryFile *dir3 = (TDirectoryFile *)fin->Get("PWGLF_StrVsMult");
    THashList *list3 = (THashList *)dir3->Get("chists_K0S_variations");

    TF1 *func3 = new TF1("func3", fitB1, 0.41, 0.59, 6);
    TF1 *fSignal0 = new TF1("fSignal0", gausl, 0.41, 0.59, 3);
    TF1 *fBkg = new TF1("fBkg", pol2, 0.41, 0.59, 3);

    Double_t xa[38] = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5, 6.5, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0};

    TCanvas *c3 = new TCanvas("c3", "", 800, 800);
    c3->Divide(4, 9);
    TCanvas *c = new TCanvas("c", "", 800, 800);
    c->Divide(4, 9);

    Int_t nofvar[16] = {10, 11, 11, 11, 11, 5, 0, 0, 11, 11, 4, 0, 6, 11, 0, 3}; // here
    TH3D *h3 = (TH3D *)list3->FindObject("h3_ptmasscent_def");

    TH2D *h2_gen3 = (TH2D *)list3->FindObject("h2_gen");
    TFile *fweight2 = TFile::Open("2018_Raw_sw_2030.root", "read");
    TFile *outputdir = new TFile("2018_Corrected_sw_2030.root", "recreate");

    for (Int_t c = 2; c < 3; c++)
    {

        TH1D *ptspectrum = new TH1D("ptspectrum", " ", 37, xa);
        TH1D *ptspectrumgen = new TH1D("ptspectrumgen", " ", 37, xa);

        Int_t cent_le = 10 * c;
        Int_t cent_he = 10 + cent_le;

       
        fweight2->ls();
        TH1D *ptspectrum_raw = (TH1D *)fweight2->Get(Form("ptspectrum_raw_%d%d", cent_le, cent_he));

        TH1D *h_low_edge = (TH1D *)fweight2->Get(Form("lowedge%d%d", cent_le, cent_he));

        TH1D *h_high_edge = (TH1D *)fweight2->Get(Form("highedge%d%d", cent_le, cent_he));

        TDirectoryFile *dirfile = new TDirectoryFile(Form("%d%d", cent_le, cent_he), "recreate");

        for (Int_t j = 0; j < 37; j++)

        {

            TH1D *h1d = (TH1D *)h3->ProjectionY(Form("p_{T} : %3.1f-%3.1f GeV/c", xa[j], xa[j + 1]),
                                                h3->GetXaxis()->FindBin(xa[j] + 0.001),
                                                h3->GetXaxis()->FindBin(xa[j + 1] - 0.001), h3->GetZaxis()->FindBin(cent_le + 0.001), h3->GetZaxis()->FindBin(cent_he - 0.001), "e");

            //c3->cd(j + 1);
            TCanvas *c90 = new TCanvas(Form("%d%d_2015", c, j), "", 800, 800);

            func3->SetParLimits(1, 0.4856, 0.52);
            func3->SetParLimits(2, 0.0033, 0.04);

            h1d->SetTitle("K_{0}^{s} Inv.Mass, Cent: 0-5%");
           // h1d->Draw();

            TH1D *h_mass = (TH1D *)h1d;
            Double_t lowbinedge = h_low_edge->GetBinContent(j+1);
            Double_t highbinedge = h_high_edge->GetBinContent(j+1);

           Double_t fIntegralTotal = h_mass->Integral(h_mass->GetXaxis()->FindBin(lowbinedge), h_mass->GetXaxis()->FindBin(highbinedge));

          // Double_t fIntegralTotal = h_mass->Integral(h_mass->GetXaxis()->FindBin(0.48), h_mass->GetXaxis()->FindBin(0.52));

            Double_t fIntegralErrTotal = TMath::Sqrt(fIntegralTotal);
            ptspectrum->SetBinContent(j + 1, fIntegralTotal);   //(xa[j+1]-xa[j]));//Nevnts);
            ptspectrum->SetBinError(j + 1, fIntegralErrTotal); //(xa[j+1]-xa[j]));//Nevnts);
            dirfile->cd();
            c90->Write(Form("2018_Inv_Mass_pt_%f%f_cent_%i%i", xa[j], xa[j+1], cent_le, cent_he));
        }
       
        Int_t minbin3 = h2_gen3->GetYaxis()->FindBin(cent_le + 0.001);
        Int_t maxbin3 = h2_gen3->GetYaxis()->FindBin(cent_he - 0.001);

        TH1D *gen3 = (TH1D *)h2_gen3->ProjectionX("K0s pt", minbin3, maxbin3);
        TH1D *heff3 = new TH1D("heff3", "", 37, xa);
        TH1D *hK0s = new TH1D(*ptspectrum);

        TCanvas *d = new TCanvas("d", "", 800, 800);

        for (Int_t j = 0; j < 37; j++)
        {
            Int_t imin3 = hK0s->GetXaxis()->FindBin(xa[j] + 0.001);
            Int_t imax3 = hK0s->GetXaxis()->FindBin(xa[j + 1] - 0.001);
            Int_t imin4 = gen3->GetXaxis()->FindBin(xa[j] + 0.001);
            Int_t imax4 = gen3->GetXaxis()->FindBin(xa[j + 1] - 0.001);
            Double_t ngen3, ngene3;
            ngen3 = gen3->IntegralAndError(imin4, imax4, ngene3);
            Double_t nrec3, nrece3;
            nrec3 = hK0s->IntegralAndError(imin3, imax3, nrece3);
            Double_t eff3, effe3;
            eff3 = nrec3 / ngen3;

            effe3 = TMath::Sqrt(nrec3 * (1. - eff3))/ ngen3;
            heff3->SetBinContent(j + 1, eff3);
            heff3->SetBinError(j + 1, effe3);

        }

        heff3->SetTitle(Form("K0s efficiency centrality: [%d-%d] %;p_{T} (GeV/c);1/N_{events}dN/dydp_{T}", cent_le, cent_he));
        ptspectrum_raw->Sumw2();
        ptspectrum_raw->Divide(heff3);

        outputdir->cd();
        dirfile->Write();
        ptspectrum_raw->SetName(Form("ptspectrum_corr%d%d", cent_le, cent_he));
        ptspectrum_raw->Write();
        heff3->SetName(Form("heff%d%d", cent_le, cent_he));
        heff3->Write();
        // df->Close();
    }
    outputdir->Close();
}
