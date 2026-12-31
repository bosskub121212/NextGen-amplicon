#!/bin/bash
# k2sub from its source (needs g++ and zlib's headers). The k2sub beside this file was made by this line.
cd "$(dirname "$0")" && g++ -std=c++14 -O3 -Wall -march=x86-64-v2 -static -pthread -DLINEAR_PROBING -o k2sub k2sub.cc mmscanner.cc -lz
