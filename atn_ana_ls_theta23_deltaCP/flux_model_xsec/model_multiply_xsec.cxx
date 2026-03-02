#include "TF1.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"

#include <cmath>
#include <memory>

auto model_multiply_xsec(TString flavor, TString xsec_name) -> void
{
    const int nTheta{100};
    const int nDeltaM2{100};

    TFile xsec_file{"xsec_LAB.root"};
    TFile model_file{
        "../../atn_model_theta23_deltaCP/atnu_" + flavor + "_model.root"};
    TFile output_file{"atnu_" + flavor + "_model_xsec.root", "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    TF1 xsec{"xsec",
             [xsec = xsec_file.Get<TH1>(xsec_name)](
                 const double *x, const double *)
             {
                 const auto energy{std::pow(10, x[0])};
                 return std::max(0., xsec->Interpolate(energy));
             },
             -1, 2, 0};

    for (auto i{1}; i <= nTheta; i++)
    {
        std::cout << i << ": " << std::flush;
        for (auto j{1}; j <= nDeltaM2; j++)
        {
            std::unique_ptr<TH2> raw_model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
            std::unique_ptr<TH1> model{raw_model->ProjectionX(raw_model->GetName())};
            model->Multiply(&xsec);
            model->Write();
            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }
}
