#!/bin/bash

mkdir -p atnu_mu_model_water_xsec_res
g++ smear_model.cxx -o smear_model -Ofast -DNDEBUG -march=native `root-config --cflags` `root-config --libs` -I`root-config --evelibs`
for i in {1..100}; do
    ./smear_model $i atnu_mu_model_water_xsec "mu" &
done
wait
hadd -ff atnu_mu_model_water_xsec_res.root atnu_mu_model_water_xsec_res/*

mkdir -p atnu_mu_bar_model_water_xsec_res
g++ smear_model.cxx -o smear_model -Ofast -DNDEBUG -march=native `root-config --cflags` `root-config --libs` -I`root-config --evelibs`
for i in {1..100}; do
    ./smear_model $i atnu_mu_bar_model_water_xsec "mu_bar" &
done
wait
hadd -ff atnu_mu_bar_model_water_xsec_res.root atnu_mu_bar_model_water_xsec_res/*

# hadd -ff atnu_mu_all_model_water_xsec_res.root atnu_mu_model_water_xsec_res.root atnu_mu_bar_model_water_xsec_res.root
