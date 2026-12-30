#!/bin/sh
# Compiles the Blood code for the R package. Run it in Linux or WSL, with Blood 0.0.28 and Clang.
# BLOOD_CPU=generic keeps it from using instructions that only this computer's processor has.
cd "$(dirname "$0")/.." || exit 1
BLOOD_CPU="${BLOOD_CPU:-generic}" "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.library --emit staticlib --opt 3 \
    -o r/src/libdeseq2_blood.a
