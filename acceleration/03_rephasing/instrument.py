"""Generate a trial translation unit from checked originals in the separate build."""
from pathlib import Path
import hashlib

here = Path(__file__).resolve().parent
base = here.parent/"02_glimpse"
src = base/"work/source/phase/src/models"
build = here/"work/build/phase/src/models"


def checked(p, expected):
    data = p.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"unrecognized source {p.name}")
    return data.decode()


old = checked(src/"phasing_hmm.cpp", "bbd97cef971c7975d9be7cc7f14658969e66a37e725af83c200e2d5ae224f4df")
checked(build/"phasing_hmm.h", "150534124cca74847b043b012d289066e784ad846cf92bd25b0e581a24efab2b")
adapter = checked(base/"adapter.inc", "6aec9ee1e5b866506f85330b42354dfeebce4737c8c35e6b470fa16a9a038c6c")
runtime = adapter[adapter.index("using Clock"):adapter.index("constexpr int B")]
prelude = (here/"rephase.inc").read_text().replace("@RUNTIME@", runtime)
compile_code = checked(base/"compile.py", "ad3d4aef8b2c4f16732a7f4b5ce7bc7644f5cf4c2b74e935f6963c276d23d684")
compile_code = compile_code.replace("resolve().parent", "resolve().parent.parent").replace("blocks.", "boundary.")
(here/"work/compile_boundary.py").write_text(compile_code)

# Only the forward function changes. Neither of these functions makes a random
# draw in the reference code. SAMPLE_DIP is the only draw inside forward().
a = old.index("void phasing_hmm::forward()")
b = old.index("void phasing_hmm::backward()", a)
body = old[a:b].replace("curr_segment_index = 0;", """using namespace recheck;
    Trial trial(C->n_states, n_segs, n_miss);
    curr_segment_index = 0;""")
i = body.index("const bool ret1 = TRANS_HAP();")
j = body.index("\n\t\t}", i)
body = body[:i]+r"""
            const int s = curr_segment_index;
            const auto start = Clock::now();
            if (s != trial.seen++ || s >= trial.boundaries) throw std::runtime_error("boundary order");
            if (trial.fast) {
                float params[9];
                const float t = C->getTransition(VAR_ABS[curr_idx_locus],VAR_ABS[curr_idx_locus+1]);
                for (int h=0; h<8; ++h) params[h] = (probSumH[h]/probSumT)*t/C->n_states;
                params[8] = (1.f-t)/probSumT;
                const float *r = phasingProb.data()+size_t(s+1)*8*trial.n;
                if (trial.gpu) trial.capture(s,prob.data(),r,params);
                else {
                    float candidate[64];
                    matrix(prob.data(),r,trial.n,params,candidate);
                    float sum = total(candidate);
                    if (trial.audit) {
                        if (TRANS_HAP()) throw std::runtime_error("invalid control transition");
                        trial.compare(candidate,HProbs.data(),64);
                        trial.compare(&sum,&sumHProbs,1);
                    } else {
                        std::copy_n(candidate,64,HProbs.data());
                        sumHProbs = sum;
                    }
                }
            }
            if (!trial.fast || (trial.gpu && trial.audit)) {
                if (TRANS_HAP()) throw std::runtime_error("invalid control transition");
                if (trial.audit) {
                    std::copy_n(HProbs.data(),64,trial.baseline.data()+s*65);
                    trial.baseline[s*65+64] = sumHProbs;
                }
            }
            trial.matrix_time += elapsed(start);
            if ((!trial.gpu || trial.audit) && SAMPLE_DIP()) throw std::runtime_error("invalid draw");
""" + body[j:]
body = body.replace("IMPUTE_FLAT_HET();", r"""
            const auto start = Clock::now();
            const int idx = curr_missing_locus;
            if (idx != trial.flats++ || idx >= trial.missing) throw std::runtime_error("site order");
            if (trial.fast) {
                float test[8];
                flat_site(prob.data(),imputeProb.data()+size_t(idx)*trial.n*8,trial.n,
                          C->Hvar.rowBytes(curr_rel_locus),probSumH.data(),imputeProbSum.data()+idx*8,test);
                float *out = imputeProbOf1s.data()+idx*8;
                if (trial.audit) {
                    IMPUTE_FLAT_HET();
                    trial.compare(test,out,8);
                } else std::copy_n(test,8,out);
            } else IMPUTE_FLAT_HET();
            trial.flat_time += elapsed(start);
""")
# Draw only after the queued matrices are available, in exactly the original
# segment order. Forward state updates never use dip_sampled or HProbs.
body = body[:body.rindex("}")]+r"""
    if (trial.gpu && trial.boundaries) {
        const auto start = Clock::now();
        device().run(trial.boundaries,trial.n,trial.factors.data(),trial.gpu_out.data());
        trial.device_time = elapsed(start);
        for (int s=0; s<trial.boundaries; ++s) {
            float *p = trial.gpu_out.data()+64*s;
            float sum = total(p);
            if (trial.audit) {
                trial.compare(p,trial.baseline.data()+65*s,64);
                trial.compare(&sum,trial.baseline.data()+65*s+64,1);
            } else {
                curr_segment_index = s;
                std::copy_n(p,64,HProbs.data());
                sumHProbs = sum;
                if (!std::isfinite(sum) || sum < std::numeric_limits<float>::min() || SAMPLE_DIP())
                    throw std::runtime_error("invalid delayed draw");
            }
        }
        curr_segment_index = trial.boundaries+1;
    }
    trial.report();
}

"""
dest = build/"phasing_hmm.cpp"
updated = old[:a]+prelude+"\n"+body+old[b:]

# The twin audit computes the experimental rows first. The unchanged loops
# then overwrite scratch space, drive all draws, and check the paired rows.
code = updated
code = code.replace("void phasing_hmm::forward()", (here/"twin.inc").read_text()+"\nvoid phasing_hmm::forward()")
code = code.replace('gpu = mode == "radeon";', """if (mode == "twin") { mode = "control"; audit = false; }
        gpu = mode == "radeon";""")
code = code.replace("trial.report();", "if (!twin.enabled) trial.report();")
code = code.replace("//PHASE COMMON HETS", """if (twin.checking) twin.row(curr_idx_locus,false,probSumH.data(),probSumT);
        //PHASE COMMON HETS""")
code = code.replace("if (trial.audit) {\n                    std::copy_n(HProbs", """
                if (twin.checking) {
                    const float *p = twin.transitions.data()+s*65;
                    twin.compare(p,HProbs.data(),64);
                    twin.compare(p+64,&sumHProbs,1);
                }
                if (trial.audit) {
                    std::copy_n(HProbs""")
code = code.replace("trial.flat_time += elapsed(start);", """
            if (twin.checking) twin.compare(twin.values.data()+8*idx,imputeProbOf1s.data()+8*idx,8);
            trial.flat_time += elapsed(start);""")
code = code.replace("//STORE PROBS FOR PHASING RARE HETS", """
        if (recheck::twin.checking) recheck::twin.row(curr_idx_locus,true,probSumH.data(),probSumT);
        //STORE PROBS FOR PHASING RARE HETS""")
code = code.replace("\tbackward();", r"""
    auto &pairscan = recheck::twin;
    pairscan.enabled = getenv("REPHASE") && std::string(getenv("REPHASE")) == "twin";
    pairscan.checking = pairscan.enabled && getenv("REPHASE_CHECK") && std::string(getenv("REPHASE_CHECK")) == "1";
    if (pairscan.enabled) {
        if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512dq") ||
            !__builtin_cpu_supports("avx512vl")) throw std::runtime_error("paired vector support unavailable");
        pairscan.run(C,VAR_TYP,VAR_ALT,VAR_ABS,VAR_REL,segments,EMIT0,EMIT1,imputeProb.data(),phasingProb.data());
        if (pairscan.nf != n_miss) throw std::runtime_error("missing count");
    }
    if (!pairscan.enabled || pairscan.checking) backward();
    else {
        std::copy_n(pairscan.right[0].h,8,phasingProbSum.data());
        phasingProbSumSum[0] = pairscan.right[0].total;
        std::copy(pairscan.values.begin(),pairscan.values.end(),imputeProbOf1s.begin());
    }""")
code = code.replace("\tforward();", r"""
    if (!pairscan.enabled || pairscan.checking) forward();
    else {
        for (int s=0; s<pairscan.nb; ++s) {
            curr_segment_index = s;
            const float *p = pairscan.transitions.data()+s*65;
            std::copy_n(p,64,HProbs.data());
            sumHProbs = p[64];
            if (!std::isfinite(sumHProbs) || sumHProbs < std::numeric_limits<float>::min() || SAMPLE_DIP())
                throw std::runtime_error("invalid paired draw");
        }
    }
    if (pairscan.enabled) pairscan.report();""")
if "twin.compare(p,HProbs" not in code or "pairscan.report()" not in code:
    raise ValueError("expected audit hooks")
if dest.read_text() != code:
    dest.write_text(code)
