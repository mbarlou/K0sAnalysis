#include "src/Common.h"

#if YEAR==2010
  #include "src/Common_2010.h"
#elif YEAR==2015
  #include "src/Common_2015.h"
#elif YEAR==2018
  #include "src/Common_2018.h"
#endif

#include "src/BWUtils.h"

#include <TFile.h>
#include <TH2F.h>
#include <TH1F.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <Riostream.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TMath.h>
#include "src/YieldMean.C"
#include "AliPWGFunc.h"
#include "AdditionalFunctions.h"

#include <cstdio>

constexpr int kNfitFunctions = 1;
const string kFitFunctionNames[kNfitFunctions] = {"BG_Blast-Wave"};

//BGBW
enum e_param_BGBW {BG_mass, BG_beta, BG_T, BG_n, BG_norm, BG_chi2, BG_nparam};

void Denormalize(TH1 * h) {
  for (int i = 1; i <= h->GetNbinsX(); ++i) {
    h->SetBinContent(i,h->GetBinContent(i) * TMath::TwoPi() * h->GetBinCenter(i));
    h->SetBinError(i,h->GetBinError(i) * TMath::TwoPi() * h->GetBinCenter(i));
  }
}

void BWFits(int part = 0) {
  if (part<0 || part>5) {
    printf("Choose between 0 = Xi-, 1 = Xi+, 2 = Om-, 3 = Om+, 4 = Xi, 5 = Om");
  }
  int specie = (part<4) ? part/2 : part-4;
  gStyle->SetOptFit(1);
  gStyle->SetOptStat(0);
  gStyle->SetTitleXOffset(1.3);
  gStyle->SetTitleYOffset(1.);
  TFile *mineF = TFile::Open(kSpectraOutput.data());
  TH1D *mysyst[kNCentBins+1], *spe[kNCentBins+1];

  remove(Form("%s/%slog.root",kBaseOutputDir.data(),kShortParticleLabels[part]));

  AliPWGFunc pwgfunc;
  pwgfunc.SetVarType(AliPWGFunc::kdNdpt);
  TF1* fit_functions[kNfitFunctions] = {
    BGBlastWave(kFitFunctionNames[1].data(), kSignalParam[1][specie][1])
  };
  //Boltzmann-Gibbs parameters
  double BG_param_val[kNCentBins+1][BG_nparam];
  double BG_param_err[kNCentBins+1][BG_nparam];
  const char* BG_param_name[BG_nparam] = {"...", "...", "...", "...", "\\chi^2/ndf"};
  //
  TFile bwfile(Form(kBWOutput.data(), kShortParticleLabels[part]),"recreate");
  TDirectory* datadir = bwfile.mkdir("data");
  TDirectory* function_dir[kNfitFunctions]{nullptr};
  for (int iF = 0; iF < kNfitFunctions; ++iF)
    function_dir[iF] = bwfile.mkdir(kFitFunctionNames[iF].data());
  for (int iC = 0; iC < kNCentBins+1; ++iC) {
    if (part<4) {
      spe[iC] = (TH1D*)mineF->Get(Form("chists_%s_/Default/Yield_stat_%i", kShortParticleLabels[part], iC));
      mysyst[iC] = (TH1D*)mineF->Get(Form("chists_%s_/Default/Yield_stat_%i", kShortParticleLabels[part], iC));
    } else {
      spe[iC] = (TH1D*)mineF->Get(Form("Total/%s/Yield_sum_stat_%i", kShortParticleLabels[part], iC));
      mysyst[iC] = (TH1D*)mineF->Get(Form("Total/%s/Yield_sum_stat_%i", kShortParticleLabels[part], iC));
    }
    if (!spe[iC] || !mysyst[iC]) return;
    TH1D *m = new TH1D(Form("m%d",iC),";#it{p}_{T} (GeV / #it{c}); 1/#it{N}_{ev} d^{2}#it{N}/d#it{p}_{T}d#it{y} (GeV/#it{c})^{-1}",spe[iC]->GetNbinsX(), spe[iC]->GetXaxis()->GetXbins()->GetArray());
    TH1D *sm = new TH1D(Form("sm%d",iC),";#it{p}_{T} (GeV/#it{c});1/(2#pi#it{p}_{T}) 1/#it{N}_{ev} d^{2}#it{N}/d#it{p}_{T}d#it{y} (GeV/#it{c})^{-2}",spe[iC]->GetNbinsX(), spe[iC]->GetXaxis()->GetXbins()->GetArray());

    for (int j = 1; j <= spe[iC]->GetNbinsX(); ++j) {
      double x = spe[iC]->GetBinCenter(j);
      if (x < kPtBins[specie][0] || x > kPtLimit[specie][iC]) continue;
      float stat = spe[iC]->GetBinError(spe[iC]->FindBin(m->GetBinCenter(j)));
      float syst = mysyst[iC]->GetBinError(spe[iC]->FindBin(m->GetBinCenter(j)));
      m->SetBinContent(j,spe[iC]->GetBinContent(spe[iC]->FindBin(m->GetBinCenter(j))));
      m->SetBinError(j,stat);
      sm->SetBinContent(j,spe[iC]->GetBinContent(spe[iC]->FindBin(m->GetBinCenter(j))));
      sm->SetBinError(j,syst);
    }

    for (int iF = 0; iF < kNfitFunctions; ++iF) {
      TH1* h = YieldMean(m,sm,fit_functions[iF],0,20.,0.,5.,0.01,0.1,"0QI",Form("%s/%slog.root",kBaseOutputDir.data(),kShortParticleLabels[part]),iC);
      cout << "\n*****************************" << endl;
      printf("Function: %s\n", kFitFunctionNames[iF].data());
      printf("iC: %d\n", iC);
      for (int iP = 0; iP < fit_functions[iF]->GetNpar(); ++iP) {
        cout << fit_functions[iF]->GetParName(iP) << ": " << fit_functions[iF]->GetParameter(iP);
        cout << " +/- " << fit_functions[iF]->GetParError(iP) << endl;
      }
      cout << "*****************************" << endl << endl;
      function_dir[iF]->mkdir(Form("%d",iC));
      function_dir[iF]->cd(Form("%d",iC));
      fit_functions[iF]->Write(Form("%s%d",kFitFunctionNames[iF].data(),iC));
      h->Write(Form("result%d",iC));
    }
    datadir->mkdir(Form("%d",iC));
    datadir->cd(Form("%d",iC));
    m->Write(Form("stat%d",iC));
    sm->Write(Form("syst%d",iC));
  }
  bwfile.Close();
}
