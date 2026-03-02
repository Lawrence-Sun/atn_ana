#include "TFile.h"
#include "TH2D.h"

#include <algorithm>
#include <iostream>
#include <unordered_set>

auto smear_model(int i, TString name, std::string flavor) -> void
{
    const int nDeltaM2{100};

    TString model_path = TString("../flux_model_water_xsec/") + name + ".root";
    TFile model_file{model_path.Data()};

    TString resolutionFilePath = TString{"resolution_model_nu_"} + flavor + ".root";
    TFile resolution_file{resolutionFilePath.Data()};

    TFile output_file{TString::Format(name + "_res/%d.root", i), "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    const auto model_template{model_file.Get<TH2>(TString::Format("atn_%d_1", i))};
    const auto n_lgE{model_template->GetNbinsX()};
    const auto lgE_min{model_template->GetXaxis()->GetBinLowEdge(1)};
    const auto lgE_max{model_template->GetXaxis()->GetBinUpEdge(model_template->GetNbinsX())};
    const auto n_x{model_template->GetNbinsY()};
    const auto x_min{model_template->GetYaxis()->GetBinLowEdge(1)};
    const auto x_max{model_template->GetYaxis()->GetBinUpEdge(model_template->GetNbinsY())};
    // calculate bin range where free of marginal effect
    std::unordered_set<int> underflowed_lgE_bin;
    std::unordered_set<int> overflowed_lgE_bin;
    std::unordered_set<int> underflowed_x_bin;
    std::unordered_set<int> overflowed_x_bin;
    for (auto k{1}; k <= n_lgE; ++k)
    {
        for (auto l{1}; l <= n_x; ++l)
        {
            std::unique_ptr<TH2> res_ker{static_cast<TH2 *>(resolution_file.Get<TH2>(TString::Format("res_ker_%d_%d", k, l)))};
            const auto n_ker_lgE{res_ker->GetNbinsX()};
            const auto n_ker_x{res_ker->GetNbinsY()};
            const auto m_c{res_ker->GetXaxis()->FindBin(0.)};
            const auto n_c{res_ker->GetYaxis()->FindBin(0.)};
            for (auto m{1}; m <= n_ker_lgE; ++m)
            {
                const auto k_prime{k + (m - m_c)};
                if (k_prime < 1)
                {
                    underflowed_lgE_bin.emplace(k);
                }
                if (k_prime > n_lgE)
                {
                    overflowed_lgE_bin.emplace(k);
                }
            }
            for (auto n{1}; n <= n_ker_x; ++n)
            {
                const auto l_prime{l + (n - n_c)};
                if (l_prime < 1)
                {
                    underflowed_x_bin.emplace(l);
                }
                if (l_prime > n_x)
                {
                    overflowed_x_bin.emplace(l);
                }
            }
        }
    }
    const auto last_underflowed_lgE_bin{*std::ranges::max_element(underflowed_lgE_bin)};
    const auto first_overflowed_lgE_bin{*std::ranges::min_element(overflowed_lgE_bin)};
    const auto last_underflowed_x_bin{*std::ranges::max_element(underflowed_x_bin)};
    const auto first_overflowed_x_bin{*std::ranges::min_element(overflowed_x_bin)};
    const auto new_n_lgE{first_overflowed_lgE_bin - last_underflowed_lgE_bin - 1};
    const auto new_lgE_min{model_template->GetXaxis()->GetBinUpEdge(last_underflowed_lgE_bin)};
    const auto new_lgE_max{model_template->GetXaxis()->GetBinLowEdge(first_overflowed_lgE_bin)};
    const auto new_n_x{first_overflowed_x_bin - last_underflowed_x_bin - 1};
    const auto new_x_min{model_template->GetYaxis()->GetBinUpEdge(last_underflowed_x_bin)};
    const auto new_x_max{model_template->GetYaxis()->GetBinLowEdge(first_overflowed_x_bin)};
    delete model_template;

    std::cout << i << ": " << std::flush;
    for (auto j{1}; j <= nDeltaM2; j++)
    {
        std::unique_ptr<TH2> original_model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
        TH2D smeard_model{"htemp", "htemp", n_lgE, lgE_min, lgE_max, n_x, x_min, x_max};
        for (auto k{1}; k <= n_lgE; ++k)
        {
            for (auto l{1}; l <= n_x; ++l)
            {
                const auto original_flux{original_model->GetBinContent(k, l)};
                std::unique_ptr<TH2> res_ker{static_cast<TH2 *>(resolution_file.Get<TH2>(TString::Format("res_ker_%d_%d", k, l)))};
                const auto n_ker_lgE{res_ker->GetNbinsX()};
                const auto n_ker_x{res_ker->GetNbinsY()};
                const auto m_c{res_ker->GetXaxis()->FindBin(0.)};
                const auto n_c{res_ker->GetYaxis()->FindBin(0.)};
                for (auto m{1}; m <= n_ker_lgE; ++m)
                {
                    for (auto n{1}; n <= n_ker_x; ++n)
                    {
                        const auto bin{smeard_model.GetBin(k + (m - m_c), l + (n - n_c))};
                        const auto updated_flux{smeard_model.GetBinContent(bin) + original_flux * res_ker->GetBinContent(m, n)};
                        smeard_model.SetBinContent(bin, updated_flux);
                    }
                }
            }
        }
        TH2D truncated_smeard_model{original_model->GetName(), original_model->GetTitle(),
                                    new_n_lgE, new_lgE_min, new_lgE_max, new_n_x, new_x_min, new_x_max};
        for (auto k{1}; k <= new_n_lgE; ++k)
        {
            for (auto l{1}; l <= new_n_x; ++l)
            {
                const auto flux{smeard_model.GetBinContent(last_underflowed_lgE_bin + k, last_underflowed_x_bin + l)};
                truncated_smeard_model.SetBinContent(k, l, flux);
            }
        }
        truncated_smeard_model.Write();
        std::cout << j << ' ' << std::flush;
    }
    std::cout << std::endl;
}

#ifndef __CLING__
int main(int argc, char *argv[])
{
    if (argc < 4)
    {
        std::cerr << "Usage: smear_model <i> <name> <flavor>\n";
        return EXIT_FAILURE;
    }
    int i = std::stoi(argv[1]);
    TString name = argv[2];
    std::string flavor = argv[3];
    smear_model(i, name, flavor);
    return EXIT_SUCCESS;
}
#endif
