#include "TFile.h"
#include "TH2D.h"

constexpr auto pi{3.14159265358979323846};
constexpr auto deg{pi / 180};

auto generate_dataset() -> void
{
    const double sin2_theta{0.558};
    const double delta_m2{2.455e-3};
    const double n_event{10000};

    // percise phase spase
    // const double theta_min{40 * deg};
    // const double theta_max{52 * deg};
    // const int n_theta{100};
    // const double delta_m2_min{0.002354};
    // const double delta_m2_max{0.002552};
    // const int n_delta_m2{100};

    // normal phase spase
    const double theta_min{30};
    const double theta_max{60};
    const int n_theta{100};
    const double delta_m2_min{no ? 0.002 : -0.003};
    const double delta_m2_max{no ? 0.003 : -0.002};
    const int n_delta_m2{100};

    TH2D param_space{"param_space", "param_space",
                     n_theta, theta_min, theta_max,
                     n_delta_m2, delta_m2_min, delta_m2_max};
    const auto i{param_space.GetXaxis()->FindBin(std::asin(std::sqrt(sin2_theta)))};
    const auto j{param_space.GetYaxis()->FindBin(delta_m2)};

    TFile model_file{"flux_model_water_xsec_res/atnu_mu_all_model_water_xsec_res.root"};
    TFile output_file{"dataset.root", "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    std::unique_ptr<TH2> model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
    const auto n_lgE{model->GetNbinsX()};
    const auto lgE_min{model->GetXaxis()->GetBinLowEdge(1)};
    const auto lgE_max{model->GetXaxis()->GetBinUpEdge(model->GetNbinsX())};
    const auto n_x{model->GetNbinsY()};
    const auto x_min{model->GetYaxis()->GetBinLowEdge(1)};
    const auto x_max{model->GetYaxis()->GetBinUpEdge(model->GetNbinsY())};

    TH2D data{"data", "data", n_lgE, lgE_min, lgE_max, n_x, x_min, x_max};
    data.FillRandom(model.get(), n_event);
    data.Write();
}
