"""Independent cross-check of the Hull-White 1F prices in report section 9 with QuantLib.

Same curve nodes, same (a, sigma), same strike and the same 5y Bermudan payer swaption
(annual fixed leg, quarterly float, exercisable at 1.25, 2.25, 3.25 and 4.25 years into the
remaining swap). Dates use 30/360 from the 15th of a month, so every date falls exactly on the
quarterly time grid used by rateslmm.

    Rscript validation/quantlib_inputs.R
    pip install QuantLib            # tested with QuantLib 1.44
    python validation/quantlib_crosscheck.py
writes validation/results/quantlib_crosscheck.csv
"""
import csv
import os

import QuantLib as ql

HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "results", "quantlib_inputs.csv"))))
get = lambda k: [r for r in rows if r["key"] == k]
num = lambda s: float(s)

dc = ql.Thirty360(ql.Thirty360.BondBasis)
today = ql.Date(15, ql.January, 2025)
ql.Settings.instance().evaluationDate = today
date_at = lambda t: today + ql.Period(int(round(12 * t)), ql.Months)

nodes = get("node")
for r in nodes:                                   # the date grid must reproduce rateslmm's times exactly
    assert abs(dc.yearFraction(today, date_at(num(r["t"]))) - num(r["t"])) < 1e-12
curve = ql.DiscountCurve([date_at(num(r["t"])) for r in nodes], [num(r["value"]) for r in nodes], dc)
h = ql.YieldTermStructureHandle(curve)

a, sigma, K = (num(get(k)[0]["value"]) for k in ("a", "sigma", "strike"))
model = ql.HullWhite(h, a, sigma)
index = ql.IborIndex("Q3M", ql.Period(3, ql.Months), 0, ql.EURCurrency(), ql.NullCalendar(),
                     ql.Unadjusted, False, dc, h)

def swap(start, end):
    fixed = ql.Schedule(date_at(start), date_at(end), ql.Period(1, ql.Years), ql.NullCalendar(),
                        ql.Unadjusted, ql.Unadjusted, ql.DateGeneration.Forward, False)
    flt = ql.Schedule(date_at(start), date_at(end), ql.Period(3, ql.Months), ql.NullCalendar(),
                      ql.Unadjusted, ql.Unadjusted, ql.DateGeneration.Forward, False)
    return ql.VanillaSwap(ql.Swap.Payer, 1.0, fixed, K, dc, flt, index, 0.0, dc)

expiries = [1.25, 2.25, 3.25, 4.25]
end = 5.25
out = []

jam = ql.JamshidianSwaptionEngine(model)
tree = ql.TreeSwaptionEngine(model, 2000)
fd = ql.FdHullWhiteSwaptionEngine(model, 2000, 400)
ours_jam = {num(r["t"]): num(r["value"]) for r in get("rateslmm_euro_jamshidian")}
ours_tree = {num(r["t"]): num(r["value"]) for r in get("rateslmm_euro_tree")}
for T in expiries:
    sw = ql.Swaption(swap(T, end), ql.EuropeanExercise(date_at(T)))
    sw.setPricingEngine(jam)
    out.append(("european", T, "jamshidian", ours_jam[T], 1e4 * sw.NPV()))
    sw.setPricingEngine(tree)
    out.append(("european", T, "tree", ours_tree[T], 1e4 * sw.NPV()))

berm = ql.Swaption(swap(expiries[0], end), ql.BermudanExercise([date_at(T) for T in expiries]))
ours_berm = num(get("rateslmm_bermudan_tree")[0]["value"])            # report tree, 32 steps a quarter
ours_fine = num(get("rateslmm_bermudan_tree_256")[0]["value"])      # same tree, 256 steps a quarter
for name, eng in (("tree", tree), ("finite_difference", fd)):
    berm.setPricingEngine(eng)
    npv = 1e4 * berm.NPV()
    out.append(("bermudan", expiries[0], name, ours_berm, npv))
    out.append(("bermudan_fine_tree", expiries[0], name, ours_fine, npv))

path = os.path.join(HERE, "results", "quantlib_crosscheck.csv")
with open(path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["product", "expiry", "quantlib_engine", "rateslmm_bp", "quantlib_bp", "diff_bp"])
    for p, T, e, ours, theirs in out:
        w.writerow([p, T, e, f"{ours:.4f}", f"{theirs:.4f}", f"{ours - theirs:+.4f}"])
print(f"QuantLib {ql.__version__}")
for p, T, e, ours, theirs in out:
    print(f"{p:9s} {T:5.2f} {e:18s} rateslmm {ours:9.4f}  QuantLib {theirs:9.4f}  diff {ours - theirs:+.4f} bp")
