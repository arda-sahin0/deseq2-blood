#!/bin/sh
# Compiles the library inside the Python package, for the system it runs on: Linux, a Mac with Apple
# silicon, or Windows (in Git Bash). Needs Blood 0.0.28 and Clang; BLOOD says where Blood is.
# Intel and AMD get two libraries: one for any processor and a faster one, named v3, for those with AVX2. The package
# picks one when it loads. Their answers are identical.
cd "$(dirname "$0")/.." || exit 1
folder=python/src/deseq2_blood
case "$(uname -s)" in
    Darwin) name=libdeseq2_blood; ending=dylib ;;
    MINGW* | MSYS*) name=deseq2_blood; ending=dll ;;
    *) name=libdeseq2_blood; ending=so ;;
esac
make() { BLOOD_CPU=$1 "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.library --emit cdylib --opt 3 -o "$folder/$2.$ending"; }
make generic $name || exit 1
case "$(uname -m)" in
    x86_64) make x86-64-v3 ${name}_v3 ;;
esac
