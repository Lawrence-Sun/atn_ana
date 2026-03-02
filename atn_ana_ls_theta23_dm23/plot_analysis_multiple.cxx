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
    const auto ll1{TFile::Open("analysis-0.020000-0.020000.root")->Get<TH2>("log_likelihood")};
    const auto ll2{TFile::Open("analysis-0.100000-0.020000.root")->Get<TH2>("log_likelihood")};
    const auto ll3{TFile::Open("analysis-0.100000-0.150000.root")->Get<TH2>("log_likelihood")};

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

        ll->SetTitle("Atmospheric neutrino mixing parameters;#theta_{23} (deg);#Deltam^{2}_{23} (eV^{2})");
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

    const auto legend(new TLegend{0.3, 0.8, 0.9, 0.9});
    legend->AddEntry(ll1, "68.3% CR, w/ 2% flux unc. & 2% xsec unc.", "L");
    legend->AddEntry(ll2, "68.3% CR, w/ 10% flux unc. & 2% xsec unc.", "L");
    legend->AddEntry(ll3, "68.3% CR, w/ 10% flux unc. & 15% xsec unc.", "L");
    legend->Draw();
}
