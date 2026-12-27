"""Sensitivity to tract ascertainment using the survey and standard crossover distributions."""
from math import exp, log, sqrt
from scipy.optimize import brentq
from scipy.stats import gamma
from study import old, np, table, read, save, PRIOR, FIRST, LAST, WINDOWS, MAP, R, T, E

TARREGA = 1348
YEARS = (-999, -499, 1, 300, 600)
METHODS = ((1, "tract"), (2, "locus"))
CUTS = (0, 4, 5)


def original():
    """Use both historical comparisons only to reproduce the survey's pooled numbers."""
    samples = {r["sample"]: r for r in read(PRIOR/"outputs/samples.tsv")}
    assert samples[R]["full_date"].startswith("680-827 calCE")
    assert samples[T]["full_date"].startswith("1348 CE")
    cluster, = table("stage1_multicarrier_clusters")
    assert (cluster["n_hc_mj_ge4"], cluster["mj_carriers_ge4"]) == ("1", T)
    s, = [r for r in table("stage1_levant_mj35_segments")
          if r["levant_id"] == R and r["mj_id"] == T and r["chrom"] == "6"
          and int(r["start_bp"]) == FIRST and int(r["end_bp"]) == LAST]
    assert s["euchromatic_clean"] == "1" and int(s["levant_mean_ce"]) == 741
    length = float(s["length_cm"])
    bp, cm = np.loadtxt(MAP, skiprows=1, usecols=(0, 2), unpack=True)
    center = np.interp(.5*(FIRST+LAST), bp, cm)
    arms, long_arms = [], []
    for row in table("stage1_cluster_carriers"):
        assert row["levant_anchor"] == R and row["carrier_id"] in (T, E)
        left = (center-float(row["ancibd_start_cm"]))/100
        right = (float(row["ancibd_end_cm"])-center)/100
        assert min(left, right) > 0
        assert abs((left+right)*100-float(row["ancibd_len_cm"])) < .0011
        arms.extend([left, right])
        if left+right >= .04:
            assert row["carrier_id"] == T and abs((left+right)*100-length) < .001
            long_arms.extend([left, right])
    assert len(arms) == 4 and len(long_arms) == 2
    earlier = old.gamma_method_bounds(arms, 741, 1300)
    ref, = [r for r in table("stage2_gamma_recombination_bounds") if r["arm_set"] == "Levant_to_MJ"]
    assert all(str(v) == ref[k] for k, v in earlier.items())
    dated = old.gamma_method_bounds(long_arms, 741, TARREGA)
    assert earlier["g_trunc4"] == dated["g_trunc4"]
    save("replay", [dict(pair="pooled", medieval_ce=1300, **earlier),
                    dict(pair="R3359_ROQ4", medieval_ce=TARREGA, **dated)])
    # Use a difference on the survey's map to perturb its reported length.
    spans = []
    for name, (start, end) in WINDOWS.items():
        lo, hi = np.interp([start, end], bp, cm)
        spans.append(dict(window=name, first=start, last=end, start_cm=round(lo, 6),
                          end_cm=round(hi, 6), map_span=round(hi-lo, 6),
                          cm_trim_left=round(lo-np.interp(FIRST, bp, cm), 6)))
    save("windows", spans)
    return length, {r["window"]: r["cm_trim_left"] for r in spans}


def profile(length, k, shape, syria, gen):
    """Rate per centimorgan. Restrict both the optimum and interval to feasible sample times."""
    excess = length-k
    assert excess > 0
    floor = (TARREGA-syria)/(100*gen)
    mid = (TARREGA+syria)/2

    def year(rate):
        return mid-50*gen*rate

    def tail(rate):
        return exp(-rate*excess)*((1+rate*length)/(1+rate*k))**(shape-1)

    def logpdf(rate):
        return shape*log(rate)-rate*excess+(shape-1)*(log(length)-log(1+rate*k))

    # The score is 1/r - excess for a tract. For a specified locus add
    # 1/r - k/(1+r*k), and solve the resulting quadratic for its positive root.
    fit = 1/excess if shape == 1 else 4/((excess-k)+sqrt((excess-k)**2+8*k*excess))
    rate = max(floor, fit)
    lo = max(floor, brentq(lambda z: tail(z)-.975, 0, 200))
    hi = brentq(lambda z: tail(z)-.025, 0, 200)
    assert hi > lo and abs(logpdf(rate) - (gamma.logpdf(length, shape, scale=1/rate)
                                           -gamma.logsf(k, shape, scale=1/rate))) < 1e-9
    assert logpdf(rate) > logpdf(rate*1.001)
    if rate > floor:
        assert logpdf(rate) > logpdf(rate*.999)
    details = []
    for y in YEARS:
        r = (TARREGA+syria-2*y)/(100*gen)
        prob = exp(-r*k)*(1+r*k)**(shape-1)
        relative = exp(logpdf(r)-logpdf(rate))
        assert 0 < relative <= 1+1e-12
        details.append(dict(year=y, path_meioses=round(100*r, 5), pass_prob=round(prob, 9),
                            tail=round(tail(r), 9), relative=round(relative, 9),
                            inside95=int(lo <= r <= hi)))
    return dict(ml_path=round(100*rate, 6), at_limit=int(rate == floor),
                peak_year=round(year(rate), 3), early95=round(year(hi), 3),
                late95=round(year(lo), 3)), details


def simulate(measured):
    """Check survival, conditional tails, and 95% inversion coverage at each test date."""
    n = 1_000_000
    tests = []
    for y in YEARS:
        rate = (TARREGA+741-2*y)/2800
        rng = np.random.default_rng(912743+y)
        x = np.zeros(n)
        for shape, model in METHODS:
            x += rng.exponential(1/rate, n)
            dist = gamma(shape, scale=1/rate)
            for k in CUTS:
                p = dist.sf(k)
                survival = dist.sf(measured)/p
                passed = x[x >= k]
                tail = (passed >= measured).mean()
                lower, upper = dist.isf([.975*p, .025*p])
                coverage = ((passed >= lower) & (passed <= upper)).mean()
                for truth, observed, size in ((p, len(passed)/n, n),
                                              (survival, tail, len(passed)), (.95, coverage, len(passed))):
                    assert abs(truth-observed) <= 6*sqrt(truth*(1-truth)/size)+1/size
                tests.append(dict(year=y, model=model, cutoff=k, draws=n, passed=len(passed),
                                  expected_pass=round(p, 9), expected_tail=round(survival, 9),
                                  actual_tail=round(tail, 9), coverage95=round(coverage, 9)))
    save("calibration", tests)


def main():
    length, trim = original()
    spans = {"measured": length, "after_six": length-trim["after_six"],
             "trim250k": length-trim["trim250k"], "minus_half": length-.5, "plus_half": length+.5}
    results, dates = [], []
    for span, lcm in spans.items():
        for syria in (741, 680, 827):
            for gen in (28, 25, 30):
                for shape, model in METHODS:
                    for k in CUTS:
                        common = dict(span=span, length_cm=round(lcm, 6), syria_ce=syria,
                                      gen_years=gen, model=model, cutoff=k)
                        estimate, compare = profile(lcm, k, shape, syria, gen)
                        results.append(dict(**common, **estimate))
                        if span == "measured" and syria == 741 and gen == 28:
                            print(model, k, estimate)
                            dates.extend(dict(**common, **row) for row in compare)
    save("lengths", results)
    save("dates", dates)
    simulate(length)


if __name__ == "__main__":
    main()
