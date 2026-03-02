#include "TFile.h"
#include "TH2.h"

constexpr auto pi{3.14159265358979323846};
constexpr auto deg{pi / 180};

auto generate_asimov_dataset() -> void {
    const double sin2_theta{0.558};
    const double delta_cp{4.2726};
    const double n_event{1000000};

    const double theta_min{40 * deg};
    const double theta_max{52 * deg};
    const int n_theta{100};
    const double delta_cp_min{0 * deg};
    const double delta_cp_max{360 * deg};
    const int n_delta_cp{100};
    TH2D param_space{"param_space", "param_space",
                     n_theta, theta_min, theta_max,
                     n_delta_cp, delta_cp_min, delta_cp_max};
    const auto i{param_space.GetXaxis()->FindBin(std::asin(std::sqrt(sin2_theta)))};
    const auto j{param_space.GetYaxis()->FindBin(delta_cp)};

    TFile model_file{"flux_model_water_xsec_res/atnu_mu_all_model_water_xsec_res.root"};
    TFile output_file{"asimov_dataset.root", "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    std::unique_ptr<TH2> model{static_cast<TH2*>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
    model->SetName("data");
    model->Scale(n_event / model->Integral());
    for (int k{1}; k <= model->GetNcells(); ++k) {
        model->SetBinError(k, std::sqrt(model->GetBinContent(k)));
    }
    model->Write();
}
