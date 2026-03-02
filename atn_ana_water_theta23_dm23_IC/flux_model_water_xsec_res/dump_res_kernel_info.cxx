#include "TFile.h"
#include "TH2.h"
#include "TString.h"

#include <iostream>
#include <iomanip>
#include <vector>

int main(int argc, char **argv)
{
    if (argc < 4)
    {
        std::cerr << "Usage: dump_res_kernel_info <i> <model_name> <flavor>\n";
        std::cerr << "Example: ./dump_res_kernel_info 1 atnu_mu_model_water_xsec mu\n";
        return EXIT_FAILURE;
    }
    const int i = std::stoi(argv[1]);
    TString model_name = argv[2];
    TString flavor = argv[3];

    TString model_path = TString("../flux_model_water_xsec/") + model_name + TString(".root");
    TFile model_file{model_path.Data()};
    if (!model_file.IsOpen())
    {
        std::cerr << "Failed to open model file: " << model_path << "\n";
        return EXIT_FAILURE;
    }
    TH2 *model_template = dynamic_cast<TH2 *>(model_file.Get(TString::Format("atn_%d_1", i)));
    if (!model_template)
    {
        std::cerr << "Model template atn_" << i << "_1 not found in " << model_path << "\n";
        return EXIT_FAILURE;
    }
    const int n_lgE = model_template->GetNbinsX();
    const int n_x = model_template->GetNbinsY();

    TString res_path = TString::Format("resolution_model_nu_%s.root", flavor.Data());
    TFile res_file{res_path.Data()};
    if (!res_file.IsOpen())
    {
        std::cerr << "Failed to open resolution file: " << res_path << "\n";
        return EXIT_FAILURE;
    }

    size_t total = 0, missing = 0;
    size_t y_out_of_range = 0, x_out_of_range = 0;
    struct ProblemEntry
    {
        int k, l;
        int n_ker_x, n_ker_y;
        int m_c, n_c;
        double y_low, y_up;
        double x_low, x_up;
    };
    std::vector<ProblemEntry> samples;

    // extent statistics
    int max_left_x = 0, max_right_x = 0, max_left_y = 0, max_right_y = 0;
    long long sum_left_x = 0, sum_right_x = 0, sum_left_y = 0, sum_right_y = 0;
    size_t count_extents = 0;
    auto record_extent = [&](int n_ker_x, int n_ker_y, int m_c, int n_c)
    {
        int left_x = m_c - 1;
        int right_x = n_ker_x - m_c;
        int left_y = n_c - 1;
        int right_y = n_ker_y - n_c;
        max_left_x = std::max(max_left_x, left_x);
        max_right_x = std::max(max_right_x, right_x);
        max_left_y = std::max(max_left_y, left_y);
        max_right_y = std::max(max_right_y, right_y);
        sum_left_x += left_x;
        sum_right_x += right_x;
        sum_left_y += left_y;
        sum_right_y += right_y;
        ++count_extents;
    };

    for (int k = 1; k <= n_lgE; ++k)
    {
        for (int l = 1; l <= n_x; ++l)
        {
            TH2 *res = dynamic_cast<TH2 *>(res_file.Get(TString::Format("res_ker_%d_%d", k, l)));
            if (!res)
            {
                ++missing;
                continue;
            }
            ++total;
            const int n_ker_x = res->GetNbinsX();
            const int n_ker_y = res->GetNbinsY();
            const double x_low = res->GetXaxis()->GetBinLowEdge(1);
            const double x_up = res->GetXaxis()->GetBinUpEdge(n_ker_x);
            const double y_low = res->GetYaxis()->GetBinLowEdge(1);
            const double y_up = res->GetYaxis()->GetBinUpEdge(n_ker_y);
            const int m_c = res->GetXaxis()->FindBin(0.0);
            const int n_c = res->GetYaxis()->FindBin(0.0);

            bool x_ok = (m_c >= 1 && m_c <= n_ker_x);
            bool y_ok = (n_c >= 1 && n_c <= n_ker_y);

            if (!y_ok)
            {
                ++y_out_of_range;
                if (samples.size() < 50)
                {
                    samples.push_back({k, l, n_ker_x, n_ker_y, m_c, n_c, y_low, y_up, x_low, x_up});
                }
            }
            if (!x_ok)
            {
                ++x_out_of_range;
                if (samples.size() < 50 && y_ok) // try to collect distinct examples
                {
                    samples.push_back({k, l, n_ker_x, n_ker_y, m_c, n_c, y_low, y_up, x_low, x_up});
                }
            }
            record_extent(n_ker_x, n_ker_y, m_c, n_c);
        }
    }

    std::cout << "Resolution kernel diagnostic:\n";
    std::cout << " model: " << model_path << "\n";
    std::cout << " resolution file: " << res_path << "\n";
    std::cout << " template bins: n_lgE=" << n_lgE << " n_x=" << n_x << "\n";
    std::cout << " total kernels found=" << total << " missing=" << missing << "\n";
    std::cout << " kernels with x FindBin(0) out of range=" << x_out_of_range << "\n";
    std::cout << " kernels with y FindBin(0) out of range=" << y_out_of_range << "\n";

    if (count_extents > 0)
    {
        std::cout << "\nKernel extent summary (in bins):\n";
        std::cout << " max_left_x=" << max_left_x << " max_right_x=" << max_right_x << "\n";
        std::cout << " max_left_y=" << max_left_y << " max_right_y=" << max_right_y << "\n";
        std::cout << " mean_left_x=" << (double)sum_left_x / count_extents << " mean_right_x=" << (double)sum_right_x / count_extents << "\n";
        std::cout << " mean_left_y=" << (double)sum_left_y / count_extents << " mean_right_y=" << (double)sum_right_y / count_extents << "\n";

        std::cout << "\nInterpretation tips:\n";
        std::cout << " - If max_left_x or max_right_x >= template n_lgE, kernels can map entirely outside in lgE direction.\n";
        std::cout << " - If max_left_y or max_right_y >= template n_x, kernels can map entirely outside in x direction.\n";
    }

    if (!samples.empty())
    {
        std::cout << "\nSample problematic kernels (up to 50):\n";
        std::cout << std::left << std::setw(6) << "k" << std::setw(6) << "l" << std::setw(8) << "nX" << std::setw(8) << "nY" << std::setw(8) << "m_c" << std::setw(8) << "n_c" << std::setw(12) << "x_low..x_up" << std::setw(12) << "y_low..y_up" << "\n";
        for (auto &e : samples)
        {
            std::cout << std::setw(6) << e.k << std::setw(6) << e.l << std::setw(8) << e.n_ker_x << std::setw(8) << e.n_ker_y
                      << std::setw(8) << e.m_c << std::setw(8) << e.n_c << std::setw(12) << (std::to_string(e.x_low) + ".." + std::to_string(e.x_up))
                      << std::setw(12) << (std::to_string(e.y_low) + ".." + std::to_string(e.y_up)) << "\n";
        }
    }

    return EXIT_SUCCESS;
}
