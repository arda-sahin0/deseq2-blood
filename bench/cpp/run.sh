#!/bin/sh
# Times the dispersion stages in Blood and in C++ (dispersion.cpp) on one thread, and compares their answers.
#
# Usage, in Linux: run.sh FOLDER ROUNDS STUDY...; FOLDER holds STUDY.tsv and STUDY_samples.tsv from make_input.py, and is
# where programs are built. The versions take turns. Needs Blood 0.0.28, clang++, g++ and a processor with AVX2.
# Prints, for each version, the median milliseconds of each stage over all rounds, 3 runs each.
here="$(cd "$(dirname "$0")" && pwd)"
cd "$1" || exit 1
rounds=$2
shift 2
flags="-std=c++17 -O3 -march=x86-64-v3 -Wall -Wextra"
rm -rf package && mkdir package && cp "$here"/../../*.blood "$here/../../BLOOD-NOTICES.txt" package/ && cp "$here/timer.blood.txt" package/timer.blood
(cd package && BLOOD_CPU=x86-64-v3 "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.timer.main --opt 3 -o ../blood) || exit 1
# Blood never joins a multiplication and an addition into one step; by default C++ compilers do, which is faster.
clang++ $flags -ffp-contract=off -o clang_like_blood "$here/dispersion.cpp" || exit 1
clang++ $flags -o clang "$here/dispersion.cpp" || exit 1
g++ $flags -o gcc "$here/dispersion.cpp" || exit 1
for study in "$@"; do
    echo "== $study"
    : > times.txt
    ./blood "$study.tsv" "${study}_samples.tsv" 1 > answers.txt 2> /dev/null || exit 1
    for round in $(seq "$rounds"); do
        ./blood "$study.tsv" "${study}_samples.tsv" 3 2>&1 > /dev/null | sed "s/^[^\t]*/blood/" >> times.txt
        for version in clang_like_blood clang gcc; do
            ./$version "$study.tsv" answers.txt 3 2> one.txt > $version.txt || { cat one.txt; exit 1; }
            sed "s/^[^\t]*/$version/" one.txt >> times.txt
        done
    done
    for version in clang_like_blood clang gcc; do sed "s/^/$version, /" $version.txt; done
    for version in blood clang_like_blood clang gcc; do
        for column in 2 3; do grep "^$version	" times.txt | cut -f$column | sort -n | awk '{v[NR] = $1} END {print v[int((NR + 1) / 2)]}'; done |
            paste - - | awk -v name=$version '{printf "%-17s gene by gene %8.1f ms, with the trend %8.1f ms, together %8.1f ms\n", name, $1, $2, $1 + $2}'
    done
done
