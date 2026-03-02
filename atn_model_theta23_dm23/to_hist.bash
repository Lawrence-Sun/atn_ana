#!/bin/bash

mkdir model_grid
g++ to_hist.cxx -o to_hist.exe -Ofast -DNDEBUG -march=native `root-config --cflags` `root-config --libs` -I`root-config --evelibs`
for i in {0..99}; do
    ./to_hist.exe $i &
done
wait
hadd -ff atn_model.root model_grid/*
