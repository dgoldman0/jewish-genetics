#!/usr/bin/env bash
# Build inside a disposable copy. The public checkout under work/source stays pristine.
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
bio=${PUBLIC_CACHE:-$HOME/jewish-genetics}/tools/mamba_bio
boost=$root/work/deps/usr
rocm=/opt/rocm/lib
if [[ ! -e work/build ]]; then
    cp -a work/source work/build
fi
if [[ -f integrate.py ]]; then
    python3 integrate.py
fi
make -j4 -C work/build/phase system COMMIT_VERS=698e2b0 COMMIT_DATE=2026-11-30 \
    SYS_HTSLIB_INC="$bio/include" SYS_HTSLIB_LIB= SYS_BOOST_INC="$boost/include" \
    SYS_BOOST_LIB="$boost/lib/x86_64-linux-gnu" \
    SYS_DYN_LIBS="-L$bio/lib -Wl,-rpath,$bio/lib -lhts -lbz2 -lz -lpthread -L$rocm -Wl,-rpath,$rocm -lamdhip64"
