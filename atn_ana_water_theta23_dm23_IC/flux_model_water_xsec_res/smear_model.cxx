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

struct KernelInfo
{
    int m_c = -1;
    int n_c = -1;
};

auto smear_model(int i, TString name, std::string flavor) -> void
{
    const int nDeltaM2{100};

    TString model_path = TString("../flux_model_water_xsec/") + name + ".root";                                                             // open the flux model file
    TFile model_file{model_path.Data()};                                                                                                    // load flux
    TString resolutionFilePath = TString{"resolution_model_nu_"} + flavor + ".root";                                                        // open the resolution kernel file
    TFile resolution_file{resolutionFilePath.Data()};                                                                                       // load resolution kernels
    TFile output_file{TString::Format(name + "_res/%d.root", i), "RECREATE", "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose}; // output flux after smearing

    const auto model_template{dynamic_cast<TH2 *>(model_file.Get(TString::Format("atn_%d_1", i)))}; // get template to extract binning
    const auto n_lgE{model_template->GetNbinsX()};                                                  // numbe of bins in log10(E) (X axis)
    const auto lgE_min{model_template->GetXaxis()->GetBinLowEdge(1)};                               // minimum log10(E)
    const auto lgE_max{model_template->GetXaxis()->GetBinUpEdge(model_template->GetNbinsX())};      // maximum log10(E)
    const auto n_x{model_template->GetNbinsY()};                                                    // number of bins in cosine theta (Y axis)
    const auto x_min{model_template->GetYaxis()->GetBinLowEdge(1)};                                 // minimum cosine theta
    const auto x_max{model_template->GetYaxis()->GetBinUpEdge(model_template->GetNbinsY())};        // maximum cosine theta
    const double width_lgE = model_template->GetXaxis()->GetBinWidth(1);                            // width of log10(E) bins
    const double width_x = model_template->GetYaxis()->GetBinWidth(1);                              // width of cosine theta bins

    delete model_template;

    // ===================================================================================
    // I: pre-scan all kernels to determine padding requirements
    // ===================================================================================
    std::cout << i << ": " << std::flush;
    std::vector<KernelInfo> kernel_indices(n_lgE * n_x); // store the center indices of all kernels
    int max_left_lgE = 0, max_right_lgE = 0;

    for (int k{1}; k <= n_lgE; ++k)
    {
        for (int l{1}; l <= n_x; ++l)
        {
            std::unique_ptr<TH2> res_ker(static_cast<TH2 *>(resolution_file.Get<TH2>(TString::Format("res_ker_%d_%d", k, 1))));
            if (!res_ker)
                continue;
            const auto n_ker_lgE{res_ker->GetNbinsX()};
            const auto n_ker_x{res_ker->GetNbinsY()};

            // compute center by argmax of marginals (robust to non-zero-centered kernels)
            int m_c = (n_ker_lgE + 1) / 2;
            int n_c = (n_ker_x + 1) / 2;
            double total = 0.0;
            // check if kernel is non-trivial
            for (int mx = 1; mx <= n_ker_lgE; ++mx)
                for (int ny = 1; ny <= n_ker_x; ++ny)
                    total += res_ker->GetBinContent(mx, ny);
            // compute argmax if non-trivial (robust to non-zero-centered and asymmetric kernels)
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

            int index = (k - 1) * n_x + (l - 1);
            kernel_indices[index].m_c = m_c;

            max_left_lgE = std::max(max_left_lgE, m_c - 1);
            max_right_lgE = std::max(max_right_lgE, static_cast<int>(n_ker_lgE) - m_c);
        }
    }

    // record padding sizes
    const int padded_n_lgE = n_lgE + max_left_lgE + max_right_lgE;
    const double padded_lgE_max = n_lgE + max_left_lgE + max_right_lgE;
    const double padded_lgE_min = lgE_min - max_left_lgE * width_lgE;

    // ===================================================================================
    // II: perform smearing into padded histogram
    // ===================================================================================

    std::cout << i << ": " << std::flush;

    for (auto j{1}; j <= nDeltaM2; j++)
    {
        std::unique_ptr<TH2> original_model{static_cast<TH2 *>(model_file.Get<TH2>(TString::Format("atn_%d_%d", i, j)))}; // open the original flux histogram
        if (!original_model)
            continue;

        TH2D smear_padded{"htemp_padded", "htemp_padded", padded_n_lgE, padded_lgE_min, padded_lgE_max, n_x, x_min, x_max}; // create padded temp histogram to hold full convolution result

        for (auto k{1}; k <= n_lgE; ++k)
        {
            for (auto l{1}; l <= n_x; ++l)
            {
                const auto original_flux{original_model->GetBinContent(k, l)};
                if (original_flux == 0.0)
                    continue;

                int index = (k - 1) * n_x + (l - 1);
                const auto &info = kernel_indices[index];
                if (info.m_c == -1)
                    continue;

                std::unique_ptr<TH2> res_ker{static_cast<TH2 *>(resolution_file.Get<TH2>(TString::Format("res_ker_%d_%d", k, l)))};
                if (!res_ker)
                    continue;

                for (auto m{1}; m <= res_ker->GetNbinsX(); ++m)
                {
                    for (auto n{1}; n <= res_ker->GetNbinsY(); ++n)
                    {
                        const int ik_padded = (k + (m - info.m_c)) + max_left_lgE;

                        // // 1. 计算临时的 cos(theta) 物理坐标
                        // const double temp_cos_theta = original_model->GetYaxis()->GetBinCenter(l) + res_ker->GetYaxis()->GetBinCenter(n) - res_ker->GetYaxis()->GetBinCenter(info.n_c);
                        // // 2. 应用您的响应函数
                        // const double final_cos_theta = cosThetaResponds(temp_cos_theta);
                        // // 3. 在最终的（无填充的）直方图上找到对应的仓位
                        // const int il_padded = smear_padded.GetYaxis()->FindBin(final_cos_theta);
                        // const int il_padded = (l + (n - info.n_c)) + max_left_x;

                        const int il_padded = smear_padded.GetYaxis()->FindBin(cosThetaResponds(smear_padded.GetYaxis()->GetBinCenter(l + (n - info.n_c))));

                        const auto bin{smear_padded.GetBin(ik_padded, il_padded)};
                        const auto updated_flux{smear_padded.GetBinContent(bin) + original_flux * res_ker->GetBinContent(m, n)};
                        smear_padded.SetBinContent(bin, updated_flux);
                    }
                }
            }
        }

        TH2D final_smeared_model{original_model->GetName(), original_model->GetTitle(), n_lgE, lgE_min, lgE_max, n_x, x_min, x_max};
        for (auto kk{1}; kk <= n_lgE; ++kk)
        {
            for (auto ll{1}; ll <= n_x; ++ll)
            {
                const int src_k = kk + max_left_lgE;
                const int src_l = ll;

                const auto flux{smear_padded.GetBinContent(smear_padded.GetBin(src_k, src_l))};
                final_smeared_model.SetBinContent(kk, ll, flux);
            }
        }

        final_smeared_model.Write();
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
