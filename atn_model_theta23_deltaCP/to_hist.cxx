#include "TFile.h"
#include "TH2D.h"

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

using namespace std::string_literals;

void create_2D_histogram(int i, int j,
                         int nBinsX, double xMin, double xMax,
                         int nBinsY, double yMin, double yMax,
                         std::string file_path, std::string flavor)
{
    const auto xW = (xMax - xMin) / nBinsX;
    const auto yW = (yMax - yMin) / nBinsY;

    // 创建直方图，bin误差初始为0
    TH2D hist(TString::Format("atn_%d_%d", i + 1, j + 1), "Flux model;log_{10}(E);cos(#theta)",
              nBinsX, xMin, xMax, nBinsY, yMin, yMax);

    // 打开数据文件
    // std::ifstream file("atn_theta23_30_60deg_dm23_3_2meV2_io/" + TString::Format("atn_%d_%d", i, j) + ".txt");
    std::ifstream file(file_path + TString::Format("atn_%d_%d", i, j) + ".txt"); //
    // std::cout << "filename: " << file_path + TString::Format("atn_%d_%d", i, j) + ".txt" << std::endl;
    if (!file.is_open())
    {
        std::cerr << "Error: Could not open txt file: " << file_path + TString::Format("atn_%d_%d", i, j) + ".txt" << std::endl;
        return;
    }

    std::string line;
    while (std::getline(file, line))
    {
        // 跳过注释行和空行
        if (line.empty() || line[0] == '#')
            continue;

        std::istringstream iss(line);
        double lgE, cosTheta, flux, _;
        // nu_mu
        if (flavor == "atnu_mu")
        {
            if (!(iss >> lgE >> cosTheta >> _ >> _ >> flux))
            {
                // // nu_mu_bar
                // if (!(iss >> lgE >> cosTheta >> _ >> _ >> _ >> _ >> _ >> flux))
                // {
                std::cerr << "Warning: Failed to parse line: " << line << std::endl;
                continue;
            }
        }

        // nu_mu_bar
        if (flavor == "atnu_mu_bar")
        {
            if (!(iss >> lgE >> cosTheta >> _ >> _ >> _ >> _ >> _ >> flux))
            {
                std::cerr << "Warning: Failed to parse line: " << line << std::endl;
                continue;
            }
        }

        // 计算对应的bin索引
        int xBin = hist.GetXaxis()->FindBin(lgE + xW / 2);
        int yBin = hist.GetYaxis()->FindBin(cosTheta + yW / 2);
        int globalBin = hist.GetBin(xBin, yBin);

        // 填充内容并设置误差为0
        hist.SetBinContent(globalBin, std::max(0., flux));
        hist.SetBinError(globalBin, 0.0);
    }

    file.close();

    hist.Write();
}

void to_hist(int i, std::string file_path, std::string flavor)
{
    TFile file(("model_grid_" + flavor + "/" + std::to_string(i) + ".root").c_str(), "RECREATE",
               "", ROOT::RCompressionSetting::EDefaults::kUseGeneralPurpose);
    std::cout << i << ": " << std::flush;
    for (int j = 0; j < 100; j++)
    {
        create_2D_histogram(i, j,
                            100, -1, 2,
                            100, -1, 1,
                            file_path, flavor);
        std::cout << j << ' ' << std::flush;
    }
    std::cout << std::endl;
}

#ifndef __CLING__
int main(int argc, char *argv[])
{
    if (argc != 4)
    {
        std::cerr << "Usage: " << argv[0] << " <i> <file_path> <flavor>" << std::endl;
        return EXIT_FAILURE;
    }
    to_hist(std::stoi(argv[1]), argv[2], argv[3]);
    // return EXIT_SUCCESS;
}
#endif
