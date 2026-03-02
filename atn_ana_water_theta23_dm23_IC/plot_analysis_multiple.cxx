#include "TCanvas.h"
#include "TFile.h"
#include "TGaxis.h"
#include "TH2.h"
#include "TLegend.h"
#include "TMarker.h"
#include "TPad.h"

#include <iostream>
#include <vector>

auto plot_analysis_multiple(TString order) -> void
{
    const auto ll1{TFile::Open("/home/xiaoyan/Program/atn_ana/atn_ana_water_theta23_dm23_IC/analysis-0.020000-0.020000.root")->Get<TH2>("log_likelihood")};
    const auto ll2{TFile::Open("/home/xiaoyan/Program/atn_ana/atn_ana_water_theta23_dm23_IC/analysis-0.100000-0.020000.root")->Get<TH2>("log_likelihood")};
    const auto ll3{TFile::Open("/home/xiaoyan/Program/atn_ana/atn_ana_water_theta23_dm23_IC/analysis-0.100000-0.150000.root")->Get<TH2>("log_likelihood")};

    const auto c(new TCanvas{"atn_ana", "atn_ana", static_cast<int>(800 / 0.95), 800});
    c->SetLeftMargin(0.15);

    std::vector color_list{kBlue, kViolet, kRed};
    auto color{color_list.crbegin()};

    for (const auto ll : {ll3, ll2, ll1})
    {
        int i, j, k;
        ll->GetBinXYZ(ll->GetMaximumBin(), i, j, k);
        const auto theta_hat{ll->GetXaxis()->GetBinCenter(i)};
        const auto delta_m2_hat{ll->GetYaxis()->GetBinCenter(j)};
        std::cout << theta_hat << '\n'
                  << delta_m2_hat << '\n';

        ll->SetTitle("Atmospheric neutrino mixing parameters;#theta_{23} (deg);#Deltam^{2}_{23} (eV^{2})");
        ll->SetStats(false);
        TGaxis::SetMaxDigits(3);

        const double CL = 0.6827; // e.g. 68.27%
        const int dof = 2;        // number of parameters
        const double deltaChi2 = ROOT::Math::chisquared_quantile(CL, dof);
        // const double countourLevel = -0.5 * deltaChi2;
        const double countourLevel = -deltaChi2; // since the fraction 1/2 is already included in the calculation of log-likelihood

        ll->SetContour(1);
        ll->SetLineColor(*color);
        ll->SetContourLevel(0, countourLevel);
        ll->Draw("CONT2 SAME");

        const auto best_fit(new TMarker{theta_hat, delta_m2_hat, kFullStar});
        best_fit->SetMarkerColor(*color);
        best_fit->Draw("SAME");

        ++color;
    }

    const auto legend(new TLegend{0.4, 0.8, 0.9, 0.9});
    legend->AddEntry(ll1, "1#sigma CR, without model uncertainty", "L");
    legend->AddEntry(ll2, "1#sigma CR, with 10% model uncertainty", "L");
    legend->AddEntry(ll3, "1#sigma CR, with 100% model uncertainty", "L");
    legend->Draw();

    (new TText{32, 5.35, order != "_io" ? "NO" : "IO"})->Draw();

    c->SaveAs(("plot_analysis_multiple_water" + order + ".pdf"));
}
