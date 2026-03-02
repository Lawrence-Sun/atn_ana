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
#include <memory>
#include <cmath>
#include <iostream>
#include <algorithm>

constexpr auto pi{3.14159265358979323846};   // define the value of pi
constexpr auto deg{pi / 180};                // degree to radian conversion factor
constexpr auto ln10{2.30258509299404568402}; // define the value of ln(10)

auto mean_E(double E, std::string flavor) -> double
{
    static std::unique_ptr<TSpline3> energyMeanSpline;
    static double spline_xmin = 0., spline_xmax = 0.;
    static bool warned_out_of_range = false;

    // Lazy init without std::call_once (works in ROOT/cling)
    if (!energyMeanSpline)
    {
        // Try multiple candidate paths (relative first, then known absolute in workspace)
        std::vector<std::string> candidates{
            "IceCube_resolution_model/relativeE_mean.csv",
            "/home/xiaoyan/Program/atn_ana/atn_ana_water_theta23_dm23_IC/flux_model_water_xsec_res/IceCube_resolution_model/relativeE_mean.csv"};
        std::ifstream file;
        std::string chosen_path;
        for (const auto &p : candidates)
        {
            file.open(p);
            if (file.is_open())
            {
                chosen_path = p;
                break;
            }
            file.clear();
        }
        if (!file.is_open())
        {
            std::cerr << "mean_E: Failed to open any candidate files:\n";
            for (const auto &p : candidates)
                std::cerr << "  " << p << "\n";
        }
        else
        {
            std::vector<double> energies;
            std::vector<double> deviations;
            std::string line;
            while (std::getline(file, line))
            {
                // allow comma-separated values
                std::replace(line.begin(), line.end(), ',', ' ');
                std::istringstream ss(line);
                double energy, deviation;
                if (ss >> energy >> deviation)
                {
                    energies.push_back(energy);
                    deviations.push_back(deviation);
                }
            }
            if (!energies.empty())
            {
                energyMeanSpline.reset(new TSpline3("mean_E_spline", energies.data(), deviations.data(), static_cast<int>(energies.size())));
                spline_xmin = energyMeanSpline->GetXmin();
                spline_xmax = energyMeanSpline->GetXmax();
            }
            else
            {
                std::cerr << "mean_E: relativeE_mean.csv is empty or invalid\n";
            }
        }
    }

    if (!energyMeanSpline)
    {
        std::cerr << "mean_E: spline not initialized, returning input E\n";
        return E;
    }

    double EvalE = E;
    if (E < spline_xmin)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "mean_E: E below spline range (" << E << " < " << spline_xmin << "), clamped to lower bound\n";
            warned_out_of_range = true;
        }
        EvalE = spline_xmin;
    }
    else if (E > spline_xmax)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "mean_E: E above spline range (" << E << " > " << spline_xmax << "), clamped to upper bound\n";
            warned_out_of_range = true;
        }
        EvalE = spline_xmax;
    }

    const double rel = energyMeanSpline->Eval(EvalE);
    if (flavor == "mu" || flavor == "mu_bar")
    {
        return E * (1 + rel);
    }
    throw std::invalid_argument("Invalid flavor: " + flavor);
}

auto sigma_E(double E, std::string flavor) -> double
{
    static std::unique_ptr<TSpline3> energyUpSigmaSpline;
    static std::unique_ptr<TSpline3> energyDownSigmaSpline;
    static double spline_xmin = 0., spline_xmax = 0.;
    static bool warned_out_of_range = false;

    if (!energyUpSigmaSpline || !energyDownSigmaSpline)
    {
        // initialize up spline
        {
            std::ifstream file("IceCube_resolution_model/relativeE_up_sigma.csv");
            if (file.is_open())
            {
                std::vector<double> energies;
                std::vector<double> deviations;
                std::string line;
                while (std::getline(file, line))
                {
                    std::replace(line.begin(), line.end(), ',', ' ');
                    std::istringstream ss(line);
                    double energy, deviation;
                    if (ss >> energy >> deviation)
                    {
                        energies.push_back(energy);
                        deviations.push_back(deviation);
                    }
                }
                if (!energies.empty())
                {
                    energyUpSigmaSpline.reset(new TSpline3("up_sigma_E_spline", energies.data(), deviations.data(), static_cast<int>(energies.size())));
                    spline_xmin = energyUpSigmaSpline->GetXmin();
                    spline_xmax = energyUpSigmaSpline->GetXmax();
                }
            }
            else
            {
                std::cerr << "sigma_E: Failed to open relativeE_up_sigma.csv\n";
            }
        }
        // initialize down spline
        {
            std::ifstream file("IceCube_resolution_model/relativeE_down_sigma.csv");
            if (file.is_open())
            {
                std::vector<double> energies;
                std::vector<double> deviations;
                std::string line;
                while (std::getline(file, line))
                {
                    std::replace(line.begin(), line.end(), ',', ' ');
                    std::istringstream ss(line);
                    double energy, deviation;
                    if (ss >> energy >> deviation)
                    {
                        energies.push_back(energy);
                        deviations.push_back(deviation);
                    }
                }
                if (!energies.empty())
                {
                    energyDownSigmaSpline.reset(new TSpline3("down_sigma_E_spline", energies.data(), deviations.data(), static_cast<int>(energies.size())));
                    spline_xmin = std::min(spline_xmin, energyDownSigmaSpline->GetXmin());
                    spline_xmax = std::max(spline_xmax, energyDownSigmaSpline->GetXmax());
                }
            }
            else
            {
                std::cerr << "sigma_E: Failed to open relativeE_down_sigma.csv\n";
            }
        }
    }

    // If down spline missing but up spline exists, clone up as fallback
    if (!energyDownSigmaSpline && energyUpSigmaSpline)
    {
        energyDownSigmaSpline.reset(dynamic_cast<TSpline3 *>(energyUpSigmaSpline->Clone("down_sigma_E_spline")));
    }

    if (!energyUpSigmaSpline || !energyDownSigmaSpline)
    {
        std::cerr << "sigma_E: spline(s) not initialized, returning default sigma = 0\n";
        return 0.0;
    }

    double EvalE = E;
    if (E < spline_xmin)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "sigma_E: E below spline range (" << E << " < " << spline_xmin << "), clamped to lower bound\n";
            warned_out_of_range = true;
        }
        EvalE = spline_xmin;
    }
    else if (E > spline_xmax)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "sigma_E: E above spline range (" << E << " > " << spline_xmax << "), clamped to upper bound\n";
            warned_out_of_range = true;
        }
        EvalE = spline_xmax;
    }

    const double up = energyUpSigmaSpline->Eval(EvalE);
    const double down = energyDownSigmaSpline->Eval(EvalE);
    const double rel = (up - down) / 2.0; // average of up and down sigma (1 sigma situation)

    if (flavor == "mu" || flavor == "mu_bar")
    {
        return rel * E;
    }
    throw std::invalid_argument("Invalid flavor: " + flavor);
}

auto mean_cos_theta(double theta, std::string flavor) -> double
{
    static std::unique_ptr<TSpline3> cosThetaMeanSpline;
    static double spline_xmin = 0., spline_xmax = 0.;
    static bool warned_out_of_range = false;

    if (!cosThetaMeanSpline)
    {
        const std::string fpath = "IceCube_resolution_model/coszenith_mean.csv";
        std::ifstream file(fpath);
        if (!file.is_open())
        {
            std::cerr << "mean_cos_theta: Failed to open " << fpath << std::endl;
        }
        else
        {
            std::vector<double> thetas;
            std::vector<double> deviations;
            std::string line;
            while (std::getline(file, line))
            {
                std::replace(line.begin(), line.end(), ',', ' ');
                std::istringstream ss(line);
                double theta_val, deviation;
                if (ss >> theta_val >> deviation)
                {
                    thetas.push_back(theta_val);
                    deviations.push_back(deviation);
                }
            }
            if (thetas.empty() || deviations.empty())
            {
                std::cerr << "mean_cos_theta: coszenith_mean.csv is empty or invalid\n";
            }
            else
            {
                cosThetaMeanSpline.reset(new TSpline3("mean_cosTheta_spline", thetas.data(), deviations.data(), static_cast<int>(thetas.size())));
                spline_xmin = cosThetaMeanSpline->GetXmin();
                spline_xmax = cosThetaMeanSpline->GetXmax();
            }
        }
    }

    if (!cosThetaMeanSpline)
    {
        std::cerr << "mean_cos_theta: spline not initialized, returning input\n";
        return theta;
    }

    double EvalT = theta;
    if (theta < spline_xmin)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "mean_cos_theta: input below spline range, clamped\n";
            warned_out_of_range = true;
        }
        EvalT = spline_xmin;
    }
    else if (theta > spline_xmax)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "mean_cos_theta: input above spline range, clamped\n";
            warned_out_of_range = true;
        }
        EvalT = spline_xmax;
    }

    if (flavor == "mu" || flavor == "mu_bar")
    {
        return cosThetaMeanSpline->Eval(EvalT); // nu_mu
    }
    throw std::invalid_argument("Invalid flavor: " + flavor);
}

auto sigma_cos_theta(double theta, std::string flavor) -> double
{
    static std::unique_ptr<TSpline3> cosThetaUpSigmaSpline;
    static std::unique_ptr<TSpline3> cosThetaDownSigmaSpline;
    static double spline_xmin = 0., spline_xmax = 0.;
    static bool warned_out_of_range = false;

    if (!cosThetaUpSigmaSpline || !cosThetaDownSigmaSpline)
    {
        // up spline
        {
            std::ifstream file("IceCube_resolution_model/coszenith_up_sigma.csv");
            if (file.is_open())
            {
                std::vector<double> thetas;
                std::vector<double> deviations;
                std::string line;
                while (std::getline(file, line))
                {
                    std::replace(line.begin(), line.end(), ',', ' ');
                    std::istringstream ss(line);
                    double theta_val, deviation;
                    if (ss >> theta_val >> deviation)
                    {
                        thetas.push_back(theta_val);
                        deviations.push_back(deviation);
                    }
                }
                if (!thetas.empty())
                {
                    cosThetaUpSigmaSpline.reset(new TSpline3("up_sigma_cosTheta_spline", thetas.data(), deviations.data(), static_cast<int>(thetas.size())));
                    spline_xmin = cosThetaUpSigmaSpline->GetXmin();
                    spline_xmax = cosThetaUpSigmaSpline->GetXmax();
                }
            }
            else
            {
                std::cerr << "sigma_cos_theta: Failed to open coszenith_up_sigma.csv\n";
            }
        }
        // down spline
        {
            std::ifstream file("IceCube_resolution_model/coszenith_down_sigma.csv");
            if (file.is_open())
            {
                std::vector<double> thetas;
                std::vector<double> deviations;
                std::string line;
                while (std::getline(file, line))
                {
                    std::replace(line.begin(), line.end(), ',', ' ');
                    std::istringstream ss(line);
                    double theta_val, deviation;
                    if (ss >> theta_val >> deviation)
                    {
                        thetas.push_back(theta_val);
                        deviations.push_back(deviation);
                    }
                }
                if (!thetas.empty())
                {
                    cosThetaDownSigmaSpline.reset(new TSpline3("down_sigma_cosTheta_spline", thetas.data(), deviations.data(), static_cast<int>(thetas.size())));
                    spline_xmin = std::min(spline_xmin, cosThetaDownSigmaSpline->GetXmin());
                    spline_xmax = std::max(spline_xmax, cosThetaDownSigmaSpline->GetXmax());
                }
            }
            else
            {
                std::cerr << "sigma_cos_theta: Failed to open coszenith_down_sigma.csv\n";
            }
        }

        // If down spline missing but up spline exists, clone up as fallback
        if (!cosThetaDownSigmaSpline && cosThetaUpSigmaSpline)
        {
            cosThetaDownSigmaSpline.reset(dynamic_cast<TSpline3 *>(cosThetaUpSigmaSpline->Clone("down_sigma_cosTheta_spline")));
        }
    }

    if (!cosThetaUpSigmaSpline || !cosThetaDownSigmaSpline)
    {
        std::cerr << "sigma_cos_theta: spline(s) not initialized, returning 0\n";
        return 0.0;
    }

    double EvalT = theta;
    if (theta < spline_xmin)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "sigma_cos_theta: input below spline range, clamped\n";
            warned_out_of_range = true;
        }
        EvalT = spline_xmin;
    }
    else if (theta > spline_xmax)
    {
        if (!warned_out_of_range)
        {
            std::cerr << "sigma_cos_theta: input above spline range, clamped\n";
            warned_out_of_range = true;
        }
        EvalT = spline_xmax;
    }

    const double up = cosThetaUpSigmaSpline->Eval(EvalT);
    const double down = cosThetaDownSigmaSpline->Eval(EvalT);

    if (flavor == "mu" || flavor == "mu_bar")
    {
        return (up - down) / 2.0; // average of up and down sigma
    }
    throw std::invalid_argument("Invalid flavor: " + flavor);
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

    // const auto E0{std::pow(10, lgE0)};
    // const auto E{E0 * std::pow(10, delta_lgE)};
    // const auto lgE_pdf{ln10 * E * ROOT::Math::gaussian_pdf(E - E0, sigma_E(E0, "mu"))};

    // const auto theta{std::acos(x)};
    // const auto theta0{std::acos(x0)};
    // const auto x_pdf{ROOT::Math::gaussian_pdf(theta - theta0, sigma_theta(theta0, "mu")) / std::sqrt(1 - x * x)};

    // energy part: use mean_E and sigma_E (absolute sigma in E)
    const auto E0 = std::pow(10.0, lgE0);
    const auto E = E0 * std::pow(10.0, delta_lgE);
    const auto meanE0 = mean_E(E0, "mu");
    const auto sigmaE0 = sigma_E(E0, "mu");
    if (!(sigmaE0 > 0.0))
        return 0.0;
    const auto lgE_pdf = ln10 * E * ROOT::Math::gaussian_pdf(E - meanE0, sigmaE0);

    // angle part: work directly in cos(theta) space (x)
    const auto mean_x0 = mean_cos_theta(x0, "mu");   // mean in cosθ space
    const auto sigma_x0 = sigma_cos_theta(x0, "mu"); // sigma in cosθ space
    if (!(sigma_x0 > 0.0))
        return 0.0;
    const auto x_pdf = ROOT::Math::gaussian_pdf(x - mean_x0, sigma_x0);
    // const auto x_pdf = ROOT::Math::gaussian_pdf(x, sigma_x0);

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

    // const auto E0{std::pow(10, lgE0)};
    // const auto E{E0 * std::pow(10, delta_lgE)};
    // const auto lgE_pdf{ln10 * E * ROOT::Math::gaussian_pdf(E - E0, sigma_E(E0, "mu_bar"))};

    // const auto theta{std::acos(x)};
    // const auto theta0{std::acos(x0)};
    // const auto x_pdf{ROOT::Math::gaussian_pdf(theta - theta0, sigma_theta(theta0, "mu_bar")) / std::sqrt(1 - x * x)};

    const auto E0 = std::pow(10.0, lgE0);
    const auto E = E0 * std::pow(10.0, delta_lgE);
    const auto meanE0 = mean_E(E0, "mu_bar");
    const auto sigmaE0 = sigma_E(E0, "mu_bar");
    if (!(sigmaE0 > 0.0))
        return 0.0;
    const auto lgE_pdf = ln10 * E * ROOT::Math::gaussian_pdf(E - meanE0, sigmaE0);

    const auto mean_x0 = mean_cos_theta(x0, "mu_bar");
    const auto sigma_x0 = sigma_cos_theta(x0, "mu_bar");
    if (!(sigma_x0 > 0.0))
        return 0.0;
    const auto x_pdf = ROOT::Math::gaussian_pdf(x - mean_x0, sigma_x0);
    // const auto x_pdf = ROOT::Math::gaussian_pdf(x, sigma_x0);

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
        // calculate lgE kernel range (with protections)
        const auto E0{std::pow(10, lgE0)};
        const double sigma_lgE0{sigma_E(E0, flavor) / (E0 * ln10)};
        double local_width_lgE = width_lgE;
        if (!(local_width_lgE > 0.0))
        {
            std::cerr << "build_resolution_model: width_lgE <= 0, forcing small positive width\n";
            local_width_lgE = 1e-6;
        }
        int ker_lgE_index_range = 2;
        if (sigma_lgE0 > 0.0)
        {
            ker_lgE_index_range = std::max(2, static_cast<int>(kernel_range_factor * sigma_lgE0 / local_width_lgE) + 1);
        }
        int n_ker_lgE = 2 * ker_lgE_index_range + 1;
        if (n_ker_lgE <= 0)
        {
            std::cerr << "build_resolution_model: computed n_ker_lgE <= 0, forcing 1\n";
            n_ker_lgE = 1;
        }
        const double ker_lgE_range{(ker_lgE_index_range + 0.5) * local_width_lgE};

        for (auto j{1}; j <= n_x; ++j)
        {
            // bin center
            const auto x0{x_axis->GetBinCenter(j)};
            res_ker_pdf.SetParameter(1, x0);
            // calculate x kernel range (with protections)
            const auto theta0{std::acos(x0)};
            const double sigma_x0{sigma_cos_theta(x0, flavor)};
            double local_width_x = width_x;
            if (!(local_width_x > 0.0))
            {
                std::cerr << "build_resolution_model: width_x <= 0, forcing small positive width\n";
                local_width_x = 1e-6;
            }
            int ker_x_index_range = 2;
            if (sigma_x0 > 0.0)
            {
                ker_x_index_range = std::max(2, static_cast<int>(kernel_range_factor * sigma_x0 / local_width_x) + 1);
            }
            int n_ker_x = 2 * ker_x_index_range + 1;
            if (n_ker_x <= 0)
            {
                std::cerr << "build_resolution_model: computed n_ker_x <= 0, forcing 1\n";
                n_ker_x = 1;
            }
            const double ker_x_range{(ker_x_index_range + 0.5) * local_width_x};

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
                    double p = res_ker_pdf.Integral(delta_lgE_low, delta_lgE_up, delta_x_low, delta_x_up);
                    if (!std::isfinite(p))
                    {
                        std::cerr << "build_resolution_model: Integral returned non-finite p at i=" << i << " j=" << j
                                  << " k=" << k << " l=" << l << " lgE0=" << lgE0 << " x0=" << x0
                                  << " delta_lgE_low=" << delta_lgE_low << " delta_lgE_up=" << delta_lgE_up
                                  << " delta_x_low=" << delta_x_low << " delta_x_up=" << delta_x_up << "\n";
                        // sample PDF at cell center for more info
                        const double samp_lgE = 0.5 * (delta_lgE_low + delta_lgE_up);
                        const double samp_x = 0.5 * (delta_x_low + delta_x_up);
                        const double samp_pdf = res_ker_pdf.Eval(samp_lgE, samp_x);
                        std::cerr << " build_resolution_model: sample PDF(" << samp_lgE << "," << samp_x << ") = " << samp_pdf << "\n";
                        p = 0.0;
                    }
                    const int bin = kernel.GetBin(k, l);
                    kernel.SetBinContent(bin, p);
                    kernel.SetBinError(bin, 0);
                }
            }
            const double kint = kernel.Integral();
            if (!(kint > 0.0) || !std::isfinite(kint))
            {
                std::cerr << "build_resolution_model: kernel integral non-positive or non-finite at i=" << i << " j=" << j
                          << " integral=" << kint << ", skipping normalization\n";
                // leave kernel as-is (likely zero) to avoid divide-by-zero producing Inf/NaN
            }
            else
            {
                kernel.Scale(1.0 / kint);
            }
            kernel.Write();

            std::cout << j << ' ' << std::flush;
        }
        std::cout << std::endl;
    }
}
