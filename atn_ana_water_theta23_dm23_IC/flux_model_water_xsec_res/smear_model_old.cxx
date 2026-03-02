#include "TFile.h"
#include "TH2D.h"

#include <algorithm>
#include <iostream>
#include <unordered_set>
// key iteration via GetListOfKeys()->Print() instead of explicit TKey/TIter includes

// 使用 fmod 实现的三角波函数
double cosThetaResponds(double x)
{
    double t = x + 1.0;                                 // translate to make the respond start from 0 and x = -1 map to
    t = std::fmod(std::fmod(t, 4.0) + 4.0, 4.0);        // modulo operation to keep t in [0, 4)
    double result = (t <= 2.0) ? (t - 1.0) : (3.0 - t); // the respond function

    return result;
}

auto smear_model(int i, TString name, std::string flavor) -> void
{
    const int nDeltaM2{100};

    TString model_path = TString("../flux_model_water_xsec/") + name + ".root"; // open the flux model file
    TFile model_file{model_path.Data()};                                        // load flux

    TString resolutionFilePath = TString{"resolution_model_nu_"} + flavor + ".root"; // open the resolution kernel file
    TFile resolution_file{resolutionFilePath.Data()};                                // load resolution kernels

    TFile output_file{TString::Format(name + "_res/%d.root", i), "RECREATE",
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};                // output flux after smearing
    const auto model_template{dynamic_cast<TH2 *>(model_file.Get(TString::Format("atn_%d_1", i)))}; // get template to extract binning

    const auto n_lgE{model_template->GetNbinsX()};                                             // numbe of bins in log10(E) (X axis)
    const auto lgE_min{model_template->GetXaxis()->GetBinLowEdge(1)};                          // minimum log10(E)
    const auto lgE_max{model_template->GetXaxis()->GetBinUpEdge(model_template->GetNbinsX())}; // maximum log10(E)
    const auto n_x{model_template->GetNbinsY()};                                               // number of bins in cosine theta (Y axis)
    const auto x_min{model_template->GetYaxis()->GetBinLowEdge(1)};                            // minimum cosine theta
    const auto x_max{model_template->GetYaxis()->GetBinUpEdge(model_template->GetNbinsY())};   // maximum cosine theta
    const double width_lgE = model_template->GetXaxis()->GetBinWidth(1);                       // width of log10(E) bins
    const double width_x = model_template->GetYaxis()->GetBinWidth(1);                         // width of cosine theta bins

    // calculate bin range where free of marginal effect
    std::unordered_set<int> underflowed_lgE_bin; // tracks which lgE bins have underflow contributions
    std::unordered_set<int> overflowed_lgE_bin;  // tracks which lgE bins have overflow contributions
    std::unordered_set<int> underflowed_x_bin;   // tracks which x bins have underflow contributions
    std::unordered_set<int> overflowed_x_bin;    // tracks which x bins have overflow contributions
    int max_left_lgE = 0, max_right_lgE = 0, max_left_x = 0, max_right_x = 0;
    for (auto k{1}; k <= n_lgE; ++k)
    {
        for (auto l{1}; l <= n_x; ++l)
        {
            // read the resolution kernel
            std::unique_ptr<TH2> res_ker{static_cast<TH2 *>(resolution_file.Get<TH2>(TString::Format("res_ker_%d_%d", k, l)))};
            if (!res_ker)
                continue;

            // get the bin number in each dimension
            const auto n_ker_lgE{res_ker->GetNbinsX()};
            const auto n_ker_x{res_ker->GetNbinsY()};
            // const auto m_c{res_ker->GetXaxis()->FindBin(0.)};
            // const auto n_c{res_ker->GetYaxis()->FindBin(0.)};

            // compute center by argmax of marginals (robust to non-zero-centered kernels)
            int m_c = (n_ker_lgE + 1) / 2;
            int n_c = (n_ker_x + 1) / 2;
            double total = 0.0;
            for (int mx = 1; mx <= n_ker_lgE; ++mx)
                for (int ny = 1; ny <= n_ker_x; ++ny)
                    total += res_ker->GetBinContent(mx, ny);
            if (total > 0.0)
            {
                // argmax along X (sum over Y)
                double best_marg = -1.0;
                for (int mx = 1; mx <= n_ker_lgE; ++mx)
                {
                    double marg = 0.0;
                    for (int ny = 1; ny <= n_ker_x; ++ny)
                        marg += res_ker->GetBinContent(mx, ny);
                    if (marg > best_marg)
                    {
                        best_marg = marg;
                        m_c = mx;
                    }
                }
                // argmax along Y (sum over X)
                best_marg = -1.0;
                for (int ny = 1; ny <= n_ker_x; ++ny)
                {
                    double marg = 0.0;
                    for (int mx = 1; mx <= n_ker_lgE; ++mx)
                        marg += res_ker->GetBinContent(mx, ny);
                    if (marg > best_marg)
                    {
                        best_marg = marg;
                        n_c = ny;
                    }
                }
            }

            // record extents (half-widths in bins) for padded histogram sizing
            const int left_lgE = m_c - 1;
            const int right_lgE = static_cast<int>(n_ker_lgE) - m_c;
            const int left_x = n_c - 1;
            const int right_x = static_cast<int>(n_ker_x) - n_c;
            max_left_lgE = std::max(max_left_lgE, left_lgE);
            max_right_lgE = std::max(max_right_lgE, right_lgE);
            max_left_x = std::max(max_left_x, left_x);
            max_right_x = std::max(max_right_x, right_x);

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

    // Safely handle possibly-empty underflow/overflow sets
    const auto last_underflowed_lgE_bin{underflowed_lgE_bin.empty() ? 0 : *std::ranges::max_element(underflowed_lgE_bin)};
    const auto first_overflowed_lgE_bin{overflowed_lgE_bin.empty() ? static_cast<int>(n_lgE) + 1 : *std::ranges::min_element(overflowed_lgE_bin)};
    const auto last_underflowed_x_bin{underflowed_x_bin.empty() ? 0 : *std::ranges::max_element(underflowed_x_bin)};
    const auto first_overflowed_x_bin{overflowed_x_bin.empty() ? static_cast<int>(n_x) + 1 : *std::ranges::min_element(overflowed_x_bin)};
    auto new_n_lgE{first_overflowed_lgE_bin - last_underflowed_lgE_bin - 1};
    auto new_lgE_min{model_template->GetXaxis()->GetBinUpEdge(last_underflowed_lgE_bin)};
    auto new_lgE_max{model_template->GetXaxis()->GetBinLowEdge(first_overflowed_lgE_bin)};
    auto new_n_x{first_overflowed_x_bin - last_underflowed_x_bin - 1};
    auto new_x_min{model_template->GetYaxis()->GetBinUpEdge(last_underflowed_x_bin)};
    auto new_x_max{model_template->GetYaxis()->GetBinLowEdge(first_overflowed_x_bin)};

    // compute padded histogram dimensions using max extents discovered
    const int pad_left_lgE = max_left_lgE;
    const int pad_right_lgE = max_right_lgE;
    const int pad_left_x = max_left_x;
    const int pad_right_x = max_right_x;
    const int padded_n_lgE = static_cast<int>(n_lgE) + pad_left_lgE + pad_right_lgE;
    const int padded_n_x = static_cast<int>(n_x) + pad_left_x + pad_right_x;
    const double padded_lgE_min = lgE_min - pad_left_lgE * width_lgE;
    const double padded_lgE_max = lgE_max + pad_right_lgE * width_lgE;
    const double padded_x_min = x_min - pad_left_x * width_x;
    const double padded_x_max = x_max + pad_right_x * width_x;

    // Guard against non-positive new bin counts (TH2 prints a warning and forces 1)
    if (new_n_lgE <= 0)
    {
        std::cerr << "smear_model: computed new_n_lgE <= 0 (" << new_n_lgE << "), forcing 1\n";
        new_n_lgE = 1;
        // fall back to full range if edges are degenerate
        new_lgE_min = lgE_min;
        new_lgE_max = lgE_max;
    }
    if (new_n_x <= 0)
    {
        std::cerr << "smear_model: computed new_n_x <= 0 (" << new_n_x << "), forcing 1\n";
        std::cerr << "first_overflowed_x_bin: " << first_overflowed_x_bin << ", last_underflowed_x_bin: " << last_underflowed_x_bin << "\n";
        new_n_x = 1;
        new_x_min = x_min;
        new_x_max = x_max;
    }
    delete model_template;

    std::cout << i << ": " << std::flush;
    for (auto j{1}; j <= nDeltaM2; j++)
    {
        std::unique_ptr<TH2> original_model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))};
        // create padded temp histogram to hold full convolution result
        TH2D smeard_padded{"htemp_padded", "htemp_padded", padded_n_lgE, padded_lgE_min, padded_lgE_max, padded_n_x, padded_x_min, padded_x_max};
        for (auto k{1}; k <= n_lgE; ++k)
        {
            for (auto l{1}; l <= n_x; ++l)
            {
                const auto original_flux{original_model->GetBinContent(k, l)};
                std::unique_ptr<TH2> res_ker{static_cast<TH2 *>(resolution_file.Get<TH2>(TString::Format("res_ker_%d_%d", k, l)))};
                if (!res_ker)
                    continue;
                const auto n_ker_lgE{res_ker->GetNbinsX()};
                const auto n_ker_x{res_ker->GetNbinsY()};
                // compute center by argmax of marginals (robust to non-zero-centered kernels)
                int m_c = (n_ker_lgE + 1) / 2;
                int n_c = (n_ker_x + 1) / 2;
                double total = 0.0;
                for (int mx = 1; mx <= n_ker_lgE; ++mx)
                    for (int ny = 1; ny <= n_ker_x; ++ny)
                        total += res_ker->GetBinContent(mx, ny);
                if (total > 0.0)
                {
                    double best_marg = -1.0;
                    for (int mx = 1; mx <= n_ker_lgE; ++mx)
                    {
                        double marg = 0.0;
                        for (int ny = 1; ny <= n_ker_x; ++ny)
                            marg += res_ker->GetBinContent(mx, ny);
                        if (marg > best_marg)
                        {
                            best_marg = marg;
                            m_c = mx;
                        }
                    }
                    best_marg = -1.0;
                    for (int ny = 1; ny <= n_ker_x; ++ny)
                    {
                        double marg = 0.0;
                        for (int mx = 1; mx <= n_ker_lgE; ++mx)
                            marg += res_ker->GetBinContent(mx, ny);
                        if (marg > best_marg)
                        {
                            best_marg = marg;
                            n_c = ny;
                        }
                    }
                }
                for (auto m{1}; m <= n_ker_lgE; ++m)
                {
                    for (auto n{1}; n <= n_ker_x; ++n)
                    {
                        const int ik = (k + (m - m_c)) + pad_left_lgE;
                        const int il = (l + (n - n_c)) + pad_left_x;
                        if (ik < 1 || ik > padded_n_lgE || il < 1 || il > padded_n_x)
                            continue;
                        const auto bin{smeard_padded.GetBin(ik, il)};
                        const auto updated_flux{smeard_padded.GetBinContent(bin) + original_flux * res_ker->GetBinContent(m, n)};
                        smeard_padded.SetBinContent(bin, updated_flux);
                    }
                }
            }
        }
        // cut back to model range and write full-size output histogram
        TH2D truncated_smeard_model{original_model->GetName(), original_model->GetTitle(), static_cast<int>(n_lgE), lgE_min, lgE_max, static_cast<int>(n_x), x_min, x_max};
        for (auto kk{1}; kk <= n_lgE; ++kk)
        {
            for (auto ll{1}; ll <= n_x; ++ll)
            {
                const int src_k = kk + pad_left_lgE;
                const int src_l = ll + pad_left_x;
                const auto flux{smeard_padded.GetBinContent(smeard_padded.GetBin(src_k, src_l))};
                truncated_smeard_model.SetBinContent(kk, ll, flux);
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
