#include "TF2.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2.h"

#include <cmath>
#include <memory>

auto model_multiply_xsec() -> void
{
    const int nTheta{100};   // define the number of theta23 bins
    const int nDeltaCP{100}; // define the number of deltaCP bins

    TFile xsec_file{"water_nu_xsec.root"};
    TFile model_file{"../../atn_model_theta23_deltaCP/atnu_mu_bar_model.root"};
    TFile output_file{"atnu_mu_bar_model_water_xsec.root", "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    TF2 xsec{"xsec",
             [xsec_graph = xsec_file.Get<TGraph>("anti_nu_mu")](
                 const double *x, const double *)
             {
                 const auto energy{std::pow(10, x[0])};
                 return std::max(0., xsec_graph->Eval(energy));
             },
             -1, 2,
             -1, 1,
             0};

    for (auto i{1}; i <= nTheta; i++)
    {
        std::cout << i << ": " << std::flush;
        for (auto j{1}; j <= nDeltaCP; j++)
        {
            std::unique_ptr<TH2> model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
            model->Multiply(&xsec);
            model->Write();
            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }
}
