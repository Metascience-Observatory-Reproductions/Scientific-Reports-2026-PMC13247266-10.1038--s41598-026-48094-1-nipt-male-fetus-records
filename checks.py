"""Consistency checks on the male-fetus sheet that need no generator output, plus the searches
that support the "Not explained" section. Prints numbered observations; read-only.

    python checks.py
"""

import re
from pathlib import Path

import numpy as np

import replay                     # R's RNG in NumPy (replay.py does nothing on import)

HERE = Path(__file__).resolve().parent
rows = replay.read_sheet()
H, T = slice(0, 682), slice(682, 1082)             # rows 1-682 ("head"), rows 683-1082 ("tail")


def col(name, sl=slice(None)):
    return np.array([float(r[name]) for r in rows[sl]])


def decimals(text):
    return len(text.split(".")[1]) if "." in text and "e" not in text.lower() else 0


def week(s):
    m = re.match(r"(\d+)w(?:\+(\d+))?$", s.strip(), re.I)
    return int(m.group(1)) + (int(m.group(2)) / 7 if m.group(2) else 0)


print(f"rows in the sheet: {len(rows)}; 序号 {rows[0]['序号']}..{rows[-1]['序号']}")

# 1 ---------------------------------------------------------------------------------------
print("\n1. A seam at row 683 (the first matched row)")
ids = [r["孕妇代码"] for r in rows]
print(f"   women: rows 1-682 = {len(set(ids[H]))} women ({ids[0]}..{ids[681]}), rows 683-1082 = "
      f"{len(set(ids[T]))} women ({ids[682]}..{ids[-1]}); shared codes: {len(set(ids[H]) & set(ids[T]))}")
for name in ["体重", "孕妇BMI", "GC含量", "Y染色体浓度", "13号染色体的GC含量", "被过滤掉读段数的比例", "原始读段数"]:
    dh = max(decimals(r[name]) for r in rows[H])
    dt = max(decimals(r[name]) for r in rows[T])
    mh = np.median([decimals(r[name]) for r in rows[H]])
    mt = np.median([decimals(r[name]) for r in rows[T]])
    print(f"   {name}: median printed decimals {mh:.0f} (rows 1-682, max {dh}) vs {mt:.0f} (rows 683-1082, max {dt})")
fmt_lmp = lambda s: "ISO-date text" if re.match(r"\d{4}-\d\d-\d\d$", s) and False else ("date" if re.match(r"\d{4}-\d\d-\d\d$", s) else "other")
# 末次月经 / 检测日期: the csv holds dates as YYYY-MM-DD and integers as YYYYMMDD
n_int_dates_head = sum(bool(re.match(r"\d{8}$", r["检测日期"])) for r in rows[H])
n_int_dates_tail = sum(bool(re.match(r"\d{8}$", r["检测日期"])) for r in rows[T])
print(f"   检测日期 stored as an 8-digit integer: {n_int_dates_head} of 682 rows in rows 1-682, "
      f"{n_int_dates_tail} of 400 in rows 683-1082 (the rest are date cells)")
first_swap = next(int(r["序号"]) for r in rows if not re.match(r"\d{8}$", r["检测日期"]))
print(f"   first row whose 检测日期 is a date cell: 序号 {first_swap}")

# 2 ---------------------------------------------------------------------------------------
print("\n2. BMI against weight / height^2")
for nm, sl in (("rows 1-682", H), ("rows 683-1082", T)):
    w, h, b = col("体重", sl), col("身高", sl), col("孕妇BMI", sl)
    calc = w / (h / 100) ** 2
    bound = 0.005 / (h / 100) ** 2          # weight printed to 2 decimals
    print(f"   {nm}: max |BMI - weight/height^2| = {np.abs(calc - b).max():.2e}; "
          f"all within the rounding of the weight (0.005 kg / height^2): {bool((np.abs(calc - b) <= bound + 1e-9).all())}")

# 3 ---------------------------------------------------------------------------------------
print("\n3. Relations between columns, rows 1-682 vs rows 683-1082")
pairs = [("原始读段数", "唯一比对的读段数"), ("Y染色体的Z值", "Y染色体浓度"), ("X染色体的Z值", "X染色体浓度"),
         ("13号染色体的Z值", "13号染色体的GC含量"), ("在参考基因组上比对的比例", "被过滤掉读段数的比例")]
for a, b in pairs:
    print(f"   corr({a}, {b}): {np.corrcoef(col(a, H), col(b, H))[0, 1]:+.3f} vs {np.corrcoef(col(a, T), col(b, T))[0, 1]:+.3f}")
for nm, sl in (("rows 1-682", H), ("rows 683-1082", T)):
    raw, uni = col("原始读段数", sl), col("唯一比对的读段数", sl)
    ratio = uni / raw
    print(f"   {nm}: unique/raw reads mean {ratio.mean():.3f}, SD {ratio.std():.3f}, range {ratio.min():.3f}-{ratio.max():.3f}; "
          f"rows with more uniquely aligned reads than raw reads: {int((uni > raw).sum())}")
    al, du = col("在参考基因组上比对的比例", sl), col("重复读段的比例", sl)
    print(f"   {nm}: aligned fraction {al.min():.3f}-{al.max():.3f}, duplicate fraction {du.min():.4f}-{du.max():.4f}")
for nm, sl in (("rows 1-682", H), ("rows 683-1082", T)):
    b = col("孕妇BMI", sl)
    g = np.array([week(r["检测孕周"]) for r in rows[sl]])
    y = col("Y染色体浓度", sl)
    print(f"   {nm}: BMI {b.min():.2f}-{b.max():.2f} (SD {b.std(ddof=1):.2f}); gestational week {g.min():.1f}-{g.max():.1f}; "
          f"Y concentration {y.min():.3f}-{y.max():.3f}; corr(Y conc, week) {np.corrcoef(y, g)[0, 1]:+.2f}")

# 4 ---------------------------------------------------------------------------------------
print("\n4. Table 1 of the paper recomputed from all 1,082 rows of the sheet (min, max, mean, SD, Pearson r with Y concentration)")
y = col("Y染色体浓度")
g = np.array([week(r["检测孕周"]) for r in rows])
b = col("孕妇BMI")
for nm, v in (("Y-Chromosome Concentration", y), ("Gestational Age (weeks)", g), ("Maternal BMI (kg/m2)", b)):
    print(f"   {nm}: {v.min():.2f} {v.max():.2f} {v.mean():.2f} {v.std(ddof=1):.2f}  r = {np.corrcoef(y, v)[0, 1]:+.2f}")
print("   paper: Y 0.01 0.23 0.08 0.03 1 | gestational age 11.00 29.00 16.85 4.08 0.13 | BMI 20.70 45.88 32.15 2.97 -0.15")
print(f"   rows 1-682 only: Y mean {y[H].mean():.3f} SD {y[H].std(ddof=1):.3f}; rows 683-1082 only: {y[T].mean():.3f} SD {y[T].std(ddof=1):.3f}")

# 5 ---------------------------------------------------------------------------------------
print("\n5. Is any other column an affine image of R's normal or uniform stream (seed 123, first 60,000 draws)?")
words = replay.np.random.RandomState()
words.set_state(("MT19937", replay.r_state(123), 624, 0, 0.0))
uni_stream = words.randint(0, 2**32, size=60000, dtype=np.uint32).astype(float) * 2.3283064365386963e-10
norm_stream = replay.r_rnorm(123, 60000)


def best_corr(v, s):
    n = len(v)
    v = (v - v.mean()) / v.std()
    cs, cs2 = np.cumsum(np.r_[0, s]), np.cumsum(np.r_[0, s * s])
    m = (cs[n:] - cs[:-n]) / n
    sd = np.sqrt((cs2[n:] - cs2[:-n]) / n - m * m)
    size = 1 << int(np.ceil(np.log2(len(s) + n)))
    cc = np.fft.irfft(np.fft.rfft(s, size) * np.conj(np.fft.rfft(v, size)), size)[: len(s) - n + 1] / n
    r = cc / sd
    i = int(np.argmax(np.abs(r)))
    return i, r[i]


skip = {name for name, *_ in replay.COLUMNS}
for nm, sl in (("rows 1-682", H), ("rows 683-1082", T)):
    out = []
    for name in rows[0]:
        if name in skip or name in ("序号",):
            continue
        try:
            v = col(name, sl)
        except ValueError:
            continue
        if v.std() == 0:
            continue
        r = max(abs(best_corr(v, norm_stream)[1]), abs(best_corr(v, uni_stream)[1]))
        out.append((name, r))
    top = max(out, key=lambda x: x[1])
    print(f"   {nm}: {len(out)} numeric columns; highest |r| against any window of the normal or uniform stream: "
          f"{top[1]:.2f} ({top[0]})  [a true match gives 1.00]")
print("   the nine matched columns, rows 683-1082, window start in the normal stream (should be 3600, 4000, ..., 6800):")
starts = []
for name, *_ in replay.COLUMNS:
    i, r = best_corr(col(name, T), norm_stream)
    starts.append((i, round(abs(r), 4)))
print("   ", starts)
print("   rows 1-682 of the nine columns, whole column and 100-row pieces: highest |r| over the first 60,000 normals")
mx = 0
for name, *_ in replay.COLUMNS:
    v = col(name, H)
    for s in range(0, 600, 100):
        mx = max(mx, abs(best_corr(v[s:s + 100], norm_stream)[1]))
print(f"   {mx:.2f}")

# 6 ---------------------------------------------------------------------------------------
print("\n6. A cell stored with fewer digits than its column")
for name in ("21号染色体的Z值",):
    for r in rows[T]:
        if "e" in r[name].lower():
            gen = replay.r_rnorm(123, 7200)[3600 + 400 * 6: 3600 + 400 * 7][int(r["序号"]) - 683]
            print(f"   序号 {r['序号']} {name}: stored as {r[name]}; the draw is {gen!r} "
                  f"(to 3 significant digits: {gen:.2e})")
# 7 ---------------------------------------------------------------------------------------
print("\n7. The four 唯一比对的读段数 cells that the head mean and SD do not reproduce")
h = col("唯一比对的读段数", H)
t = col("唯一比对的读段数", T)
z = replay.r_rnorm(123, 7200)[3600 + 1200: 3600 + 1600]
m, s = h.mean(), h.std(ddof=1)
bad = np.where(np.floor(m + s * z) != t)[0]
for i in bad:
    print(f"   序号 {683 + i}: published {t[i]:.0f}, draw scaled by head mean/SD = {m + s * z[i]:.4f}, floor = {np.floor(m + s * z[i]):.0f}")
print(f"   cells reproduced by floor(): {400 - len(bad)} of 400; by round(): {int(np.sum(np.round(m + s * z) == t))} of 400")
for dm, sd in ((0.0, s), (0.01, 724978.854), (0.005, 724978.855)):
    print(f"   mean {m + dm:.4f}, SD {sd:.4f}: floor() reproduces {int(np.sum(np.floor(m + dm + sd * z) == t))} of 400")

# 8 ---------------------------------------------------------------------------------------
print("\n8. The recipe: draws scaled by the mean and SD of rows 1-682 of the same column")
for name, scale, dec, rule in replay.COLUMNS:
    h = col(name, H)
    print(f"   {name}: mean {h.mean():.10g}, SD (n-1) {h.std(ddof=1):.10g}" + ("" if scale == "head" else "   (used: 0 and 1)"))

