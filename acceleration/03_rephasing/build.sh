#!/usr/bin/env bash
# Reuse the previous, isolated instrumented build. Do not edit its source or objects.
set -euo pipefail
cd "$(dirname "$0")"
base=$(realpath ../02_glimpse)
root=$PWD
test -f "$base/work/blocks.hsaco"
mkdir -p work outputs
export TMPDIR="$root/work"
if [[ ! -e work/build ]]; then
    cp -a "$base/work/build" work/build
fi
python3 instrument.py
python3 work/compile_boundary.py
# The source tree, compiler options and link dependencies come from the control.
# The only additional translation unit to (re)compile is phasing_hmm.cpp.
bio=${PUBLIC_CACHE:-$HOME/jewish-genetics}/tools/mamba_bio
boost=$base/work/deps/usr
rocm=/opt/rocm/lib
make -j2 -C work/build/phase system COMMIT_VERS=698e2b0 COMMIT_DATE=2026-11-30 \
    SYS_HTSLIB_INC="$bio/include" SYS_HTSLIB_LIB= SYS_BOOST_INC="$boost/include" \
    SYS_BOOST_LIB="$boost/lib/x86_64-linux-gnu" \
    SYS_DYN_LIBS="-L$bio/lib -Wl,-rpath,$bio/lib -lhts -lbz2 -lz -lpthread -L$rocm -Wl,-rpath,$rocm -lamdhip64"
