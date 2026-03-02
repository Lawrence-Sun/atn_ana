#include "TFile.h"
#include "TH2D.h"
#include "TMath.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>

constexpr auto pi{3.14159265358979323846};
constexpr auto deg{pi / 180};

auto analysis(double model_unc, double xsec_unc, TString order) -> void
{
    const auto no{order != "_io"};

    // percise phase spase
    // const double theta_min{47};
    // const double theta_max{50};
    // const int n_theta{100};
    // const double delta_m2_min{no ? 0.002399 : -0.002587};
    // const double delta_m2_max{no ? 0.00252 : -0.00246};
    // const int n_delta_m2{100};

    // normal phase spase
    const double theta_min{30};
    const double theta_max{60};
    const int n_theta{100};
    const double delta_m2_min{no ? 0.002 : -0.003};
    const double delta_m2_max{no ? 0.003 : -0.002};
    const int n_delta_m2{100};

    TString modelFileName = TString{"flux_model_water_xsec_res/atnu_mu_all"} + order + "_model_water_xsec_res.root";
    TFile model_file{modelFileName.Data()};

    TFile data_file{"asimov_dataset.root"};
    TFile output_file{Form("analysis-%lf-%lf.root", model_unc, xsec_unc), "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    std::unique_ptr<TH2> data{data_file.Get<TH2>("data")};
    const auto Cut{[&](int bin)
                   {
                       // int i, _, __;
                       // data->GetBinXYZ(bin, i, _, __);
                       // return data->GetXaxis()->GetBinLowEdge(i) > std::log10(0.25);
                       return true;
                   }};

    const auto n_event{data->Integral()};
    double n_event_used{};
    for (int k{1}; k <= data->GetNcells(); ++k)
    {
        if (Cut(k))
        {
            n_event_used += data->GetBinContent(k);
        }
    }

    TH2D log_likelihood{"log_likelihood", "log_likelihood",
                        n_theta, theta_min, theta_max,
                        n_delta_m2, delta_m2_min, delta_m2_max};
    for (auto i{1}; i <= n_theta; i++)
    {
        std::cout << i << ": " << std::flush;
        for (auto j{1}; j <= n_delta_m2; j++)
        {
            // get and normalize model
            std::unique_ptr<TH2> model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
            if (model->GetNcells() != data->GetNcells())
            {
                std::cerr << "model->GetNcells() != data->GetNcells()" << std::endl;
                return;
            }
            const auto flux_integral{model->Integral()};
            model->Scale(n_event / flux_integral);
            const auto flux_mean{model->Integral("width")};

            // calculate binned log likelihood (asymptotically -1/2*chi2)
            double ll{};
            for (int k{1}; k <= data->GetNcells(); ++k)
            {
                // cut here
                if (not Cut(k))
                {
                    continue;
                }
                // chi2 here
                const auto n{data->GetBinContent(k)};
                const auto mu{model->GetBinContent(k)};

                // safeguard: enforce small floor on mu
                const auto mu_safe{std::max(mu, std::numeric_limits<double>::epsilon())};
                const auto sigma_n{data->GetBinError(k)};
                const auto sigma_mu{mu_safe * TMath::Hypot(xsec_unc, model_unc)};
                const auto nominator{TMath::Sq(n - mu_safe)};
                const auto denominator{TMath::Sq(sigma_n) + TMath::Sq(sigma_mu)};
                if (denominator == 0)
                {
                    continue;
                }
                ll -= (nominator / denominator) / 2;
                // cout << nominator << ' ' << denominator;
                // std::getchar();
                /* const auto n{data->GetBinContent(k)};
                const auto mu0{model->GetBinContent(k)};
                if (n == 0 or mu0 == 0) { continue; }
                const auto mu{mu0 * (1 + TMath::Hypot(xsec_unc, model_unc))};
                ll += 2 * (mu - n + n * std::log(n / mu)); */
            }
            const auto paramIndex{log_likelihood.GetBin(i, j)};
            log_likelihood.SetBinContent(paramIndex, ll);
            log_likelihood.SetBinError(paramIndex, 0);

            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }

    const auto max_nll{log_likelihood.GetMaximum()};
    for (int k{1}; k <= log_likelihood.GetNcells(); ++k)
    {
        log_likelihood.SetBinContent(k, log_likelihood.GetBinContent(k) - max_nll);
    }

    log_likelihood.Write();

    std::cout << "N event of interest: " << n_event_used << std::endl;
}
