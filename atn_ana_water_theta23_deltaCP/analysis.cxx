#include "TFile.h"
#include "TH2D.h"
#include "TMath.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>

auto analysis() -> void {
    const double theta_min{40};
    const double theta_max{52};
    const int n_theta{100};
    const double delta_cp_min{0};
    const double delta_cp_max{360};
    const int n_delta_cp{100};

    constexpr double flux_syst_err{1};

    TFile model_file{"flux_model_water_xsec_res/atnu_mu_all_model_water_xsec_res.root"};
    TFile data_file{"asimov_dataset.root"};
    TFile output_file{"analysis.root", "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    std::unique_ptr<TH2> data{data_file.Get<TH2>("data")};
    const auto Cut{[&](int bin) {
        int i, _, __;
        data->GetBinXYZ(bin, i, _, __);
        return data->GetXaxis()->GetBinLowEdge(i) > std::log10(0.25);
        // return true;
    }};

    const auto n_event{data->Integral()};
    double n_event_used{};
    for (int k{1}; k <= data->GetNcells(); ++k) {
        if (Cut(k)) {
            n_event_used += data->GetBinContent(k);
        }
    }

    TH2D log_likelihood{"log_likelihood", "log_likelihood",
                        n_theta, theta_min, theta_max,
                        n_delta_cp, delta_cp_min, delta_cp_max};
    for (auto i{1}; i <= n_theta; i++) {
        std::cout << i << ": " << std::flush;
        for (auto j{1}; j <= n_delta_cp; j++) {
            // get and normalize model
            std::unique_ptr<TH2> model{model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j))};
            if (model->GetNcells() != data->GetNcells()) {
                std::cerr << "model->GetNcells() != data->GetNcells()" << std::endl;
                return;
            }
            model->Scale(n_event / model->Integral());

            // calculate binned log likelihood (asymptotically -1/2*chi2)
            double ll{};
            for (int k{1}; k <= data->GetNcells(); ++k) {
                // cut here
                if (not Cut(k)) { continue; }
                // chi2 here
                const auto n{data->GetBinContent(k)};
                const auto mu{model->GetBinContent(k)};
                const auto sigma_n{data->GetBinError(k)};
                const auto sigma_mu{mu * flux_syst_err};
                const auto nominator{TMath::Sq(n - mu)};
                const auto denominator{TMath::Sq(sigma_n) + TMath::Sq(sigma_mu)};
                if (denominator == 0) {
                    ll -= 0.5;
                    continue;
                }
                ll -= (nominator / denominator) / 2;
            }
            const auto paramIndex{log_likelihood.GetBin(i, j)};
            log_likelihood.SetBinContent(paramIndex, ll);
            log_likelihood.SetBinError(paramIndex, 0);

            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }

    const auto max_nll{log_likelihood.GetMaximum()};
    for (int k{1}; k <= log_likelihood.GetNcells(); ++k) {
        log_likelihood.SetBinContent(k, log_likelihood.GetBinContent(k) - max_nll);
    }

    log_likelihood.Write();

    std::cout << "N event of interest: " << n_event_used << std::endl;
}
