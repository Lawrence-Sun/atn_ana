#include "TFile.h"
#include "TH2.h"

constexpr auto pi{3.14159265358979323846};
constexpr auto deg{pi / 180};

auto generate_asimov_dataset(double n_event, TString order) -> void
{
    const auto no{order != "_io"};

    const double sin2_theta{no ? 0.558 : 0.553};
    const double delta_m2{no ? 2.455e-3 : -2.529e-3};

    // // percise phase spase
    // const double theta_min{47 * deg};
    // const double theta_max{50 * deg};
    // const int n_theta{100};
    // const double delta_m2_min{no ? 0.002399 : -0.002587};
    // const double delta_m2_max{no ? 0.00252 : -0.00246};
    // const int n_delta_m2{100};

    // normal phase spase
    const double theta_min{30 * deg};
    const double theta_max{60 * deg};
    const int n_theta{100};
    const double delta_m2_min{no ? 0.002 : -0.003};
    const double delta_m2_max{no ? 0.003 : -0.002};
    const int n_delta_m2{100};

    TH2D param_space{"param_space", "param_space",
                     n_theta, theta_min, theta_max,
                     n_delta_m2, delta_m2_min, delta_m2_max};
    const auto i{param_space.GetXaxis()->FindBin(std::asin(std::sqrt(sin2_theta)))};
    const auto j{param_space.GetYaxis()->FindBin(delta_m2)};

    TFile model_file{"flux_model_water_xsec_res/atnu_mu_all" + order + "_model_water_xsec_res.root"};
    TFile output_file{"asimov_dataset.root", "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    std::unique_ptr<TH2> model{model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j))};
    // --- 添加这个检查 ---
    if (!model)
    {
        std::cerr << "Error: Failed to load histogram 'atn_" << i << "_" << j
                  << "' from file: " << model_file.GetName() << std::endl;
        std::cerr << "Check if the file exists and contains this histogram." << std::endl;
        return; // 或者 exit(1);
    }

    model->SetName("data");
    model->Scale(n_event / model->Integral());
    for (int k{1}; k <= model->GetNcells(); ++k)
    {
        model->SetBinError(k, std::sqrt(model->GetBinContent(k)));
    }
    model->Write();
}
