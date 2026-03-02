#include "Math/PdfFunc.h"
#include "TAxis.h"
#include "TF2.h"
#include "TFile.h"
#include "TH2.h"
#include "TSpline.h"

#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <cmath>
#include <iostream>

constexpr auto pi{3.14159265358979323846};   // define the value of pi
constexpr auto deg{pi / 180};                // degree to radian conversion factor
constexpr auto ln10{2.30258509299404568402}; // define the value of ln(10)

auto sigma_E(double E, std::string flavor) -> double
{
    if (flavor == "mu")
    {
        // return 0.043 * std::sqrt(E) + 0.011; // nu_mu resolution
        return 0.1 * E; // nu_mu resolution
    }
    if (flavor == "mu_bar")
    {
        // return 0.049 * std::sqrt(E) + 0.006; // nu_mu_bar resolution
        return 0.1 * E; // nu_mu_bar resolution
    }
    throw std::invalid_argument("Invalid flavor: " + flavor);
    // return 0.025 * E;
}

auto sigma_theta(double, std::string flavor) -> double
{
    if (flavor == "mu")
    {
        // return 1.0 * deg; // nu_mu
        return 10 * deg; // nu_mu
    }
    if (flavor == "mu_bar")
    {
        // return 1.0 * deg; // nu_mu_bar
        return 10 * deg; // nu_mu_bar
    }
    throw std::invalid_argument("Invalid flavor: " + flavor);
    // return 1 * deg;
}

auto resolution_kernel_pdf_mu(const double var[2], const double param[2]) -> double
{
    const auto delta_lgE{var[0]};
    const auto delta_x{var[1]};
    const auto lgE0{param[0]};
    const auto x0{param[1]};
    const auto x{x0 + delta_x};

    if (std::abs(x0) > 1 or
        std::abs(x) >= 1)
    {
        return 0;
    }

    const auto E0{std::pow(10, lgE0)};
    const auto E{E0 * std::pow(10, delta_lgE)};
    const auto lgE_pdf{ln10 * E * ROOT::Math::gaussian_pdf(E - E0, sigma_E(E0, "mu"))};

    const auto theta{std::acos(x)};
    const auto theta0{std::acos(x0)};
    const auto x_pdf{ROOT::Math::gaussian_pdf(theta - theta0, sigma_theta(theta0, "mu")) / std::sqrt(1 - x * x)};

    return lgE_pdf * x_pdf;
}

auto resolution_kernel_pdf_mu_bar(const double var[2], const double param[2]) -> double
{
    const auto delta_lgE{var[0]};
    const auto delta_x{var[1]};
    const auto lgE0{param[0]};
    const auto x0{param[1]};
    const auto x{x0 + delta_x};

    if (std::abs(x0) > 1 or
        std::abs(x) >= 1)
    {
        return 0;
    }

    const auto E0{std::pow(10, lgE0)};
    const auto E{E0 * std::pow(10, delta_lgE)};
    const auto lgE_pdf{ln10 * E * ROOT::Math::gaussian_pdf(E - E0, sigma_E(E0, "mu_bar"))};

    const auto theta{std::acos(x)};
    const auto theta0{std::acos(x0)};
    const auto x_pdf{ROOT::Math::gaussian_pdf(theta - theta0, sigma_theta(theta0, "mu_bar")) / std::sqrt(1 - x * x)};

    return lgE_pdf * x_pdf;
}

auto build_resolution_model(std::string flavor) -> void
{
    // TFile model_file{"../flux_model_water_xsec/atnu_mu_model_water_xsec.root"};
    TFile model_file{(std::string{"/home/xiaoyan/Program/atn_ana/atn_ana_water_theta23_dm23/flux_model_water_xsec/atnu_"} + flavor + "_model_water_xsec.root").c_str()}; // automatic flux
    std::unique_ptr<TH2> model{model_file.Get<TH2>("atn_1_1")};
    const auto n_lgE{model->GetNbinsX()};
    const auto lgE_axis{model->GetXaxis()};
    const auto lgE_min{lgE_axis->GetBinLowEdge(1)};
    const auto lgE_max{lgE_axis->GetBinUpEdge(model->GetNbinsX())};
    const auto width_lgE{lgE_axis->GetBinWidth(1)};
    const auto n_x{model->GetNbinsY()};
    const auto x_axis{model->GetYaxis()};
    const auto x_min{x_axis->GetBinLowEdge(1)};
    const auto x_max{x_axis->GetBinUpEdge(model->GetNbinsY())};
    const auto width_x{x_axis->GetBinWidth(1)};

    TFile output_file{(std::string{"resolution_model_nu_"} + flavor + ".root").c_str(), "RECREATE", // automatic flux
                      "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose};

    const auto delta_lgE_bound{std::max(std::abs(lgE_min), std::abs(lgE_max))};
    const auto delta_x_bound{std::max(std::abs(x_min), std::abs(x_max))};
    TF2 res_ker_pdf{"resolution_kernel_pdf", resolution_kernel_pdf_mu,
                    -delta_lgE_bound, delta_lgE_bound, -delta_x_bound, delta_x_bound, 2};
    if (flavor == "mu_bar")
    {
        res_ker_pdf = TF2{"resolution_kernel_pdf", resolution_kernel_pdf_mu_bar,
                          -delta_lgE_bound, delta_lgE_bound, -delta_x_bound, delta_x_bound, 2};
    }

    constexpr auto kernel_range_factor{4}; // n sigma range

    for (auto i{1}; i <= n_lgE; ++i)
    {
        std::cout << i << ": " << std::flush;

        // bin center
        const auto lgE0{lgE_axis->GetBinCenter(i)};
        res_ker_pdf.SetParameter(0, lgE0);
        // calculate lgE kernel range
        const auto E0{std::pow(10, lgE0)};
        const auto sigma_lgE0{sigma_E(E0, flavor) / (E0 * ln10)};
        const auto ker_lgE_index_range{std::max(2, static_cast<int>(kernel_range_factor * sigma_lgE0 / width_lgE) + 1)};
        const auto n_ker_lgE{2 * ker_lgE_index_range + 1};
        const auto ker_lgE_range{(ker_lgE_index_range + 0.5) * width_lgE};

        for (auto j{1}; j <= n_x; ++j)
        {
            // bin center
            const auto x0{x_axis->GetBinCenter(j)};
            res_ker_pdf.SetParameter(1, x0);
            // calculate x kernel range
            const auto theta0{std::acos(x0)};
            const auto sigma_x0{std::sqrt(1 - x0 * x0) * sigma_theta(theta0, flavor)};
            const auto ker_x_index_range{std::max(2, static_cast<int>(kernel_range_factor * sigma_x0 / width_x) + 1)};
            const auto n_ker_x{2 * ker_x_index_range + 1};
            const auto ker_x_range{(ker_x_index_range + 0.5) * width_x};

            TH2D kernel{TString::Format("res_ker_%d_%d", i, j),
                        "Resolution kernel;#Delta log_{10}(E);#Delta cos(#theta)",
                        n_ker_lgE, -ker_lgE_range, ker_lgE_range,
                        n_ker_x, -ker_x_range, ker_x_range};
            for (auto k{1}; k <= n_ker_lgE; ++k)
            {
                const auto delta_lgE_low{kernel.GetXaxis()->GetBinLowEdge(k)};
                const auto delta_lgE_up{kernel.GetXaxis()->GetBinUpEdge(k)};
                for (auto l{1}; l <= n_ker_x; ++l)
                {
                    const auto delta_x_low{kernel.GetYaxis()->GetBinLowEdge(l)};
                    const auto delta_x_up{kernel.GetYaxis()->GetBinUpEdge(l)};
                    const auto p{res_ker_pdf.Integral(delta_lgE_low, delta_lgE_up, delta_x_low, delta_x_up)};
                    const auto bin{kernel.GetBin(k, l)};
                    kernel.SetBinContent(bin, p);
                    kernel.SetBinError(bin, 0);
                }
            }
            kernel.Scale(1 / kernel.Integral());
            kernel.Write();

            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }
}
