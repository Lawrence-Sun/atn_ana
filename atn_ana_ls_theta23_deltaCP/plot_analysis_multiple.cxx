#include "TCanvas.h"
#include "TFile.h"
#include "TGaxis.h"
#include "TH2.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TMarker.h"
#include "TPad.h"
#include "TText.h"

#include <iostream>
#include <vector>

auto plot_analysis_multiple(TString order) -> void
{
    const auto ll1{TFile::Open("analysis-0.020000-0.020000.root")->Get<TH2>("log_likelihood")};
    const auto ll2{TFile::Open("analysis-0.100000-0.020000.root")->Get<TH2>("log_likelihood")};
    const auto ll3{TFile::Open("analysis-0.100000-0.150000.root")->Get<TH2>("log_likelihood")};

    const auto c(new TCanvas{"atn_ana", "atn_ana", static_cast<int>(800 / 0.98), 800});
    c->SetLeftMargin(0.12);

    std::vector color_list{kBlue, kViolet, kRed};
    auto color{color_list.crbegin()};

    TMarker *best_fit;
    for (const auto ll : {ll3, ll2, ll1})
    {
        int i, j, k;
        ll->GetBinXYZ(ll->GetMaximumBin(), i, j, k);
        const auto theta_hat{ll->GetXaxis()->GetBinCenter(i)};
        const auto delta_cp_hat{ll->GetYaxis()->GetBinCenter(j)};
        std::cout << theta_hat << '\n'
                  << delta_cp_hat << '\n';

        // ll->SetTitle("Atmospheric neutrino mixing parameters;#theta_{23} (deg);#delta_{CP} (deg)");
        ll->SetTitle("#theta_{23}-#delta_{CP} from atmospheric neutrino (LS, 4000 kt.yr);#theta_{23} (deg);#delta_{CP} (deg)");
        ll->SetStats(false);
        TGaxis::SetMaxDigits(3);

        ll->SetContour(1);
        ll->SetLineColor(*color);
        ll->SetLineWidth(2);
        ll->SetContourLevel(0, -0.5);

        ll->Draw("CONT3 SAME");

        best_fit = new TMarker{theta_hat, delta_cp_hat, kFullStar};
        best_fit->SetMarkerColor(*color);
        best_fit->Draw("SAME");

        ++color;
    }

    const auto legend(new TLegend{0.12, 0.76, 0.76, 0.9});
    legend->AddEntry(best_fit, "Best fit", "P");
    legend->AddEntry(ll1, "68.3% CR, w/ 2% flux unc. & 2% xsec unc.", "L");
    legend->AddEntry(ll2, "68.3% CR, w/ 10% flux unc. & 2% xsec unc.", "L");
    legend->AddEntry(ll3, "68.3% CR, w/ 10% flux unc. & 15% xsec unc.", "L");
    legend->Draw();
    (new TText{36, 250, order != "_io" ? "NO" : "IO"})->Draw();
    const auto cpv_text(new TLatex{36, 230, order != "_io" ? "Assuming no CPV" : "Assuming max CPV"});
    cpv_text->SetTextSize(0.024);
    cpv_text->Draw();

    c->SaveAs("atn_ana_ls_theta23_deltaCP" + order + ".pdf");
    // const auto legend(new TLegend{0.15, 0.15, 0.79, 0.29});
    // legend->AddEntry(best_fit, "Best fit", "P");
    // legend->AddEntry(ll1, "68.3% CR, w/ 2% flux unc. & 2% xsec unc.", "L");
    // legend->AddEntry(ll2, "68.3% CR, w/ 10% flux unc. & 2% xsec unc.", "L");
    // legend->AddEntry(ll3, "68.3% CR, w/ 10% flux unc. & 15% xsec unc.", "L");
    // legend->Draw();
    // (new TText{32, 330, "IO"})->Draw();
    // const auto cpv_text(new TLatex{32, 310, "Assuming max CPV"});
    // cpv_text->SetTextSize(0.024);
    // cpv_text->Draw();
}
