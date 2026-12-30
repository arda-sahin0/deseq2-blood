#!/bin/sh
# Compiles the library inside the Python package. Run it in Linux or WSL, with Blood 0.0.28 and Clang.
# BLOOD_CPU=generic keeps it from using instructions that only this computer's processor has.
cd "$(dirname "$0")/.." || exit 1
BLOOD_CPU="${BLOOD_CPU:-generic}" "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.library --emit cdylib --opt 3 \
    -o "${1:-python/src/deseq2_blood/libdeseq2_blood.so}"
