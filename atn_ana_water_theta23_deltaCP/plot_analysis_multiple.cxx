#include "TCanvas.h"
#include "TFile.h"
#include "TGaxis.h"
#include "TH2.h"
#include "TLegend.h"
#include "TMarker.h"
#include "TPad.h"

#include <iostream>
#include <vector>

auto plot_analysis_multiple() -> void {
    const auto ll1{TFile::Open("baiwan/atnu_mu_all_analysis_0_sys_err.root")->Get<TH2>("log_likelihood")};
    const auto ll2{TFile::Open("baiwan/atnu_mu_all_analysis_10_sys_err.root")->Get<TH2>("log_likelihood")};
    const auto ll3{TFile::Open("baiwan/atnu_mu_all_analysis_100_sys_err.root")->Get<TH2>("log_likelihood")};

    const auto c(new TCanvas{"atn_ana", "atn_ana", static_cast<int>(800 / 0.95), 800});
    c->SetLeftMargin(0.15);

    std::vector color_list{kBlue, kViolet, kRed};
    auto color{color_list.crbegin()};

    for (const auto ll : {ll3, ll2, ll1}) {
        int i, j, k;
        ll->GetBinXYZ(ll->GetMaximumBin(), i, j, k);
        const auto theta_hat{ll->GetXaxis()->GetBinCenter(i)};
        const auto delta_m2_hat{ll->GetYaxis()->GetBinCenter(j)};
        std::cout << theta_hat << '\n'
                  << delta_m2_hat << '\n';

        ll->SetTitle("Atmospheric neutrino mixing parameters;#theta_{23} (deg);#delta_{CP} (deg)");
        ll->SetStats(false);
        TGaxis::SetMaxDigits(3);

        ll->SetContour(1);
        ll->SetLineColor(*color);
        ll->SetContourLevel(0, -0.5);

        ll->Draw("CONT2 SAME");

        const auto best_fit(new TMarker{theta_hat, delta_m2_hat, kFullStar});
        best_fit->SetMarkerColor(*color);
        best_fit->Draw("SAME");

        ++color;
    }

    const auto legend(new TLegend{0.45, 0.82, 0.9, 0.9});
    legend->AddEntry(ll1, "1#sigma CR, without model uncertainty", "L");
    legend->AddEntry(ll2, "1#sigma CR, with 10% model uncertainty", "L");
    legend->AddEntry(ll3, "1#sigma CR, with 100% model uncertainty", "L");
    legend->Draw();
}
