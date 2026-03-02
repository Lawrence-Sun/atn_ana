#!/bin/bash

# 定义变量
NUSQUIDS_PATH="/home/xiaoyan/Program/nusquids/dev"
ROOT_FLAGS=`root-config --cflags --libs`
ROOT_EVELIBS=`root-config --evelibs`

# 函数：处理直方图
process_histograms() {
    local input_path=$1
    local suffix=$2
    mkdir -p model_grid_atnu_${suffix}
    g++ to_hist.cxx -o to_hist.exe -Ofast -DNDEBUG -march=native `root-config --cflags` `root-config --libs` -I`root-config --evelibs`
    for i in {0..99}; do
        ./to_hist.exe $i $input_path atnu_${suffix} &
    done
    wait
    hadd -ff atnu_${suffix}_model.root model_grid_atnu_${suffix}/*.root
}

# 函数：运行ROOT脚本并检查错误
run_root_script() {
    local script=$1
    root -l -b -q "$script"
    if [ $? -ne 0 ]; then
        echo "Error: ROOT script $script failed"
        exit 1
    fi
}

# 函数：分析流程
run_analysis() {
    local order=$1
    local flux_path=$2

    # 转换txt文件为ROOT直方图
    cd atn_model_theta23_dm23
    process_histograms $flux_path "mu"
    process_histograms $flux_path "mu_bar"
    cd ..

    # 乘以截面
    cd atn_ana_ls_theta23_dm23/flux_model_xsec
    run_root_script "model_multiply_xsec.cxx(\"mu\", \"nu_14\")"
    run_root_script "model_multiply_xsec.cxx(\"mu_bar\", \"antinu_14\")"
    cd ..

    # 构建分辨率模型
    cd flux_model_xsec_res
    run_root_script "build_resolution_model.cxx(\"mu\")"
    run_root_script "build_resolution_model.cxx(\"mu_bar\")"

    # 应用分辨率模型
    run_root_script "smear_model.cxx(\"mu\", \"\")"
    run_root_script "smear_model.cxx(\"mu_bar\", \"\")"

    # 合并mu和mu_bar直方图
    hadd -ff atnu_mu_all_${order}_model_xsec_res.root atnu_mu_model_xsec_res.root atnu_mu_bar_model_xsec_res.root
    cd ..

    # 生成Asimov数据集
    # run_root_script "generate_asimov_dataset.cxx(1390000, \"_${order}\")" # 40000 kt yr
    run_root_script "generate_asimov_dataset.cxx(348000, \"_${order}\")" # 40000 kt yr
    # run_root_script "generate_asimov_dataset.cxx(139000, \"_${order}\")" # 4000 kt yr
    # run_root_script "generate_asimov_dataset.cxx(121625, \"_${order}\")" # 3500 kt yr
    # run_root_script "generate_asimov_dataset.cxx(104250, \"_${order}\")" # 3000 kt yr
    # run_root_script "generate_asimov_dataset.cxx(86875, \"_${order}\")" # 2500 kt yr
    # run_root_script "generate_asimov_dataset.cxx(69500, \"_${order}\")" # 2000 kt yr
    # run_root_script "generate_asimov_dataset.cxx(52125, \"_${order}\")" # 1500 kt yr
    # run_root_script "generate_asimov_dataset.cxx(34750, \"_${order}\")" # 1000 kt yr

    # 运行分析
    run_root_script "analysis.cxx(0.02, 0.02, \"_${order}\")"
    run_root_script "analysis.cxx(0.1, 0.02, \"_${order}\")"
    run_root_script "analysis.cxx(0.1, 0.15, \"_${order}\")"

    # 绘制结果
    run_root_script "plot_analysis_multiple_fixed_dm23.cxx(\"_${order}\")"
    cd ..

    echo "${order} analysis done"
}

# 主流程
run_analysis "io" "$NUSQUIDS_PATH/atn_theta23_dm23_io/"
run_analysis "no" "$NUSQUIDS_PATH/atn_theta23_dm23_no/"
