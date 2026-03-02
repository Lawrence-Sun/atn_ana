#include "TF2.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2.h"

#include <cmath>
#include <memory>

auto model_multiply_xsec(TString flavor, TString xsec_name) -> void
{
    const int nTheta{100};   // define number of theta23 bins
    const int nDeltaM2{100}; // define number of deltaM2 bins

    TFile xsec_file{"water_nu_xsec.root"};                                                                                                    // input the cross section file
    TFile model_file{"../../atn_model_theta23_dm23/atnu_" + flavor + "_model.root"};                                                          // input the flux model file
    TFile output_file{"atnu_" + flavor + "_model_water_xsec.root", "RECREATE", "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose}; // define the output file

    TF2 xsec{"xsec",
             [xsec_graph = xsec_file.Get<TGraph>(xsec_name)](
                 const double *x, const double *)
             {
                 const auto energy{std::pow(10, x[0])};         // convert log10(E) back to E
                 return std::max(0., xsec_graph->Eval(energy)); // evaluate the cross section graph at energy E
             },
             -1, 2,
             -1, 1,
             0};

    for (auto i{1}; i <= nTheta; i++)
    {
        std::cout << i << ": " << std::flush;
        for (auto j{1}; j <= nDeltaM2; j++)
        {
            std::unique_ptr<TH2> model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
            model->Multiply(&xsec);
            model->Write();
            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }
}
