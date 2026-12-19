"""Insert the opt-in path in an isolated source copy, never in the input tree."""
from pathlib import Path
import hashlib

here = Path(__file__).resolve().parent
target = "phase/src/models/imputation_hmm.cpp"
source = (here/"work/source"/target).read_bytes()
if hashlib.sha256(source).hexdigest() != "b0a01f1836907df97a3b09d2d342b80b58998e5141db1c2437206694bd5faa31":
    raise ValueError("Different GLIMPSE2 source")
body = r"""
    using namespace experiment;
    const std::string mode = getenv("PILOT_MODE") ? getenv("PILOT_MODE") : "cpu";
    bool paired = getenv("PILOT_CHECK") && std::string(getenv("PILOT_CHECK")) == "1";
    if (mode != "cpu" && mode != "mixed" && mode != "paired" && mode != "direct" && mode != "gpu")
        throw std::runtime_error("unknown mode");
    Times times;
    auto start = Clock::now();
    resize();
    init(HL);
    double cpu = 0;
    if (mode == "cpu" || paired) {
        forward(flat);
        backward(HL, flat, HP);
        cpu = elapsed(start);
    }
    int bad = 0, diff = 0, fixed = 0;
    float error = 0;
    double candidate = 0;
    if (mode != "cpu") {
        static thread_local Workspace ws;
        std::vector<float> test;
        if (paired) {
            test.resize(HP.size(), NAN);
            start = Clock::now();
            resize();
            init(HL);
        }
        auto &out = paired ? test : HP;
        ws.calculate(C, Emissions.data(), flat, mode != "gpu", mode == "paired" || mode == "direct", mode == "direct", times);
        finish(C, HL, flat, out, ws);
        candidate = elapsed(start);
        if (paired) {
            for (size_t j = 0; j < 2*C->n_tot_sites; ++j) {
                bad += !std::isfinite(test[j]) || !std::isfinite(HP[j]);
                diff += std::memcmp(&HP[j], &test[j], sizeof(float)) != 0;
                error = std::max(error, std::abs(HP[j]-test[j]));
            }
            for (auto i : C->monomorphic_sites)
                fixed += (test[2*i] != HP[2*i]) + (test[2*i+1] != HP[2*i+1]);
        }
    }
    std::fprintf(stderr,
        "\nMEASURE %u %zu %u %.9f %.9f %.9f %.9f %.9f %.9f %.9f %d %d %d %.9g\n",
        C->n_states, C->polymorphic_sites.size(), C->n_tot_sites,
        cpu, candidate, times.setup, times.cpu_scan, times.io, times.scan, times.blocks,
        diff, fixed, bad, error);
"""
orig = source.decode()
i = orig.index("void imputation_hmm::computePosteriors(")
j = orig.index("{", i) + 1
k = orig.index("\n}", j)
adapter = (here/"adapter.inc").read_text().replace("struct Workspace {", (here/"paired.inc").read_text() + "\nstruct Workspace {")
data = orig[:i] + adapter + "\n" + orig[i:j] + body + orig[k:]
dest = here/"work/build"/target
if dest.read_text() != data:
    dest.write_text(data)

# Attribute the encompassing per-person timer to comparable operations.
target = "phase/src/caller/caller_algorithm.cpp"
src = (here/"work/source"/target).read_bytes()
if hashlib.sha256(src).hexdigest() != "803ffda473d4d1cc04e5851becfc6b04dba609a43f79832b157e855dc380524a":
    raise ValueError("Different caller")
code = "#include <chrono>\n#include <cstdio>\n" + src.decode()
code = code.replace("\tCOND[id_worker]->select(id_job, current_stage);", """
    using Timer = std::chrono::steady_clock;
    auto start = Timer::now();
    COND[id_worker]->select(id_job, current_stage);
    auto selected = Timer::now();
    double rephase = 0;
""")
key = "\t\tDMM[id_worker]->rephaseHaplotypes"
code = code.replace(key, "        auto before = Timer::now();\n" + key)
code = code.replace("G.vecG[id_job]->H1, G.vecG[id_job]->flat);",
                    """G.vecG[id_job]->H1, G.vecG[id_job]->flat);
        rephase = std::chrono::duration<double>(Timer::now()-before).count();""")
key = "\tstatH.push("
code = code.replace(key, r"""
    std::fprintf(stderr, "\nPERSON %.9f %.9f %.9f\n",
                 std::chrono::duration<double>(Timer::now()-start).count(),
                 std::chrono::duration<double>(selected-start).count(), rephase);
""" + key)
dest = here/"work/build"/target
if dest.read_text() != code:
    dest.write_text(code)

target = "phase/src/containers/conditioning_set.cpp"
src = (here/"work/source"/target).read_bytes()
if hashlib.sha256(src).hexdigest() != "7b730f0407f52265da8dbec9b7e1233d4652f1c6f0cea81d5c54dd26d5705c2a":
    raise ValueError("Different reference selection")
text = src.decode()
start = text.index("\tfor (int labs = 0, lrel = 0, lcom = 0")
a = text.index("\t\t\t//The 8 bits", start)
b = text.index("\t\t\tlrel++;", a)
end = text.index("\t//We just rebuilt", b)
packing = r"""
    const bool fast = getenv("PILOT_PACK") && std::string(getenv("PILOT_PACK")) == "1";
    const bool verify = fast && getenv("PILOT_CHECK") && std::string(getenv("PILOT_CHECK")) == "1";
    if (fast && !__builtin_cpu_supports("bmi2")) throw std::runtime_error("BMI2 required");
    ColumnPlan plan(states, fast ? n_states : 0, H.HvarRef.n_cols/8);
    std::vector<unsigned char> expected(verify ? plan.width() : 0);
    unsigned tested = 0;
"""
branch = r"""
            if (verify) {
                std::memcpy(expected.data(), hvar_row, plan.width());
                plan.extract(ref_row, expected.data());
            }
            if (fast && !verify) {
                plan.extract(ref_row, hvar_row);
            } else {
"""
audit = r"""
            }
            if (verify) {
                if (std::memcmp(hvar_row, expected.data(), plan.width()))
                    throw std::runtime_error("reference packing mismatch");
                ++tested;
            }
"""
log = r"""
    if (verify) std::fprintf(stderr, "\nPACKED %u %u\n", tested, plan.width());
"""
patch = (text[:start] + packing + text[start:a] + branch + text[a:b] + audit +
         text[b:end] + log + text[end:])
dest = here/"work/build"/target
patch = (here/"pack.hpp").read_text().replace("#pragma once", "") + patch
if dest.read_text() != patch:
    dest.write_text(patch)
