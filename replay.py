"""Regenerate nine columns of the male-fetus sheet with R's default generator, in plain NumPy.

Recipe (R):
    set.seed(123)
    z <- rnorm(7200)                    # draws 3601-7200 are used: nine blocks of 400
    # sheet rows 683-1082, column k (k = 0..8) = z[3600 + 400*k + 1:400]
    #   raw reads, aligned fraction, duplicate fraction, unique reads:
    #       mean(head) + sd(head) * z    (head = the same column in rows 1-682)
    #   Z-values of chromosomes 13, 18, 21, X, Y:  z itself
    # printed value = round(.., 0 or 9 decimals); unique reads = floor(..)

R's set.seed scrambling, Mersenne-Twister output and inversion normal (qnorm, AS 241) are
re-implemented below, so no R and no rngdetect is needed. It writes compare.csv and exits
non-zero unless every claimed cell is reproduced at its printed precision.
"""

import csv
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = next(HERE.glob("*-nipt-male-fetus-records.csv"))
SEED = 123
FIRST_TAIL_ROW = 683          # 序号 of the first matched row (rows 1-682 are the "head")
N = 400                       # rows per block
BLOCK0 = 3600                 # stream position (in normals) of the first block

# (column, how the draw is scaled, decimals printed, how the printed value follows the draw)
COLUMNS = [
    ("原始读段数", "head", 0, "round"),
    ("在参考基因组上比对的比例", "head", 9, "round"),
    ("重复读段的比例", "head", 9, "round"),
    ("唯一比对的读段数", "head", 0, "floor"),
    ("13号染色体的Z值", "z", 9, "round"),
    ("18号染色体的Z值", "z", 9, "round"),
    ("21号染色体的Z值", "z", 9, "round"),
    ("X染色体的Z值", "z", 9, "round"),
    ("Y染色体的Z值", "z", 9, "round"),
]

# Cells that the recipe above does not reproduce (see README, "Not explained"): 序号 of the row.
# They are listed and counted, but not claimed.
NOT_CLAIMED = {("唯一比对的读段数", 717), ("唯一比对的读段数", 901),
               ("唯一比对的读段数", 923), ("唯一比对的读段数", 1054)}


# --- R's RNG in NumPy --------------------------------------------------------------------
def r_state(seed):
    """Initial Mersenne-Twister key after R's set.seed(seed)."""
    s = int(seed) & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    key = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        key.append(s)
    return np.array(key[1:], dtype=np.uint32)      # key[0] is R's position counter (set to 624)


def qnorm(p):
    """Wichura's AS 241 (R's qnorm5) for 0 < p < 1."""
    p = np.asarray(p, dtype=float)
    q = p - 0.5
    out = np.empty_like(p)
    m = np.abs(q) <= 0.425
    r = 0.180625 - q[m] * q[m]
    out[m] = q[m] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                          + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    nm = ~m
    r = np.sqrt(-np.log(np.where(q[nm] < 0, p[nm], 1 - p[nm])))
    big = r > 5
    t = np.where(big, r - 5.0, r - 1.6)
    v1 = (((((((t * 7.7454501427834140764e-4 + 0.0227238449892691845833) * t + 0.24178072517745061177) * t
              + 1.27045825245236838258) * t + 3.64784832476320460504) * t + 5.7694972214606914055) * t
           + 4.6303378461565452959) * t + 1.42343711074968357734) / (
        ((((((t * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * t + 0.0151986665636164571966) * t
            + 0.14810397642748007459) * t + 0.68976733498510000455) * t + 1.6763848301838038494) * t
          + 2.05319162663775882187) * t + 1.0)
    v2 = (((((((t * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * t + 0.0012426609473880784386) * t
              + 0.026532189526576123093) * t + 0.29656057182850489123) * t + 1.7848265399172913358) * t
           + 5.4637849111641143699) * t + 6.6579046435011037772) / (
        ((((((t * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * t + 1.8463183175100546818e-8) * t
            + 7.868691311456132591e-4) * t + 0.0148753612908506148525) * t + 0.13692988092273580531) * t
          + 0.59983220655588793769) * t + 1.0)
    v = np.where(big, v2, v1)
    out[nm] = np.where(q[nm] < 0, -v, v)
    return out


def r_rnorm(seed, n):
    """The first n values of R's set.seed(seed); rnorm(n): two 32-bit words per normal (inversion)."""
    rs = np.random.RandomState()
    rs.set_state(("MT19937", r_state(seed), 624, 0, 0.0))
    w = rs.randint(0, 2**32, size=2 * n, dtype=np.uint32).astype(np.float64) * 2.3283064365386963e-10
    big = 134217728.0
    return qnorm((np.floor(big * w[0::2]) + w[1::2]) / big)


# --- the sheet ---------------------------------------------------------------------------
def read_sheet():
    with open(DATA, encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f)
        return list(rd)


def unit_of(text, default_decimals):
    """Rounding step of a printed cell. Cells stored in scientific notation carry only their
    own digits (e.g. -3.85e-05 is a step of 1e-7); all others use the column's step."""
    if "e" in text.lower():
        return float(10 ** Decimal(text).as_tuple().exponent)
    return 10.0 ** -default_decimals


def main():
    rows = read_sheet()
    head = rows[:FIRST_TAIL_ROW - 1]
    tail = rows[FIRST_TAIL_ROW - 1:]
    assert len(tail) == N and int(tail[0]["序号"]) == FIRST_TAIL_ROW and int(tail[-1]["序号"]) == FIRST_TAIL_ROW + N - 1
    stream = r_rnorm(SEED, BLOCK0 + N * len(COLUMNS))

    out = [{"序号": r["序号"], "孕妇代码": r["孕妇代码"]} for r in tail]
    ok = claimed = bad = 0
    per_col = []
    for k, (name, scale, dec, rule) in enumerate(COLUMNS):
        z = stream[BLOCK0 + N * k: BLOCK0 + N * (k + 1)]
        if scale == "head":
            h = np.array([float(r[name]) for r in head])
            gen = h.mean() + h.std(ddof=1) * z
        else:
            gen = z
        c_ok = c_n = 0
        failures = []
        for i, r in enumerate(tail):
            text = r[name]
            pub = float(text)
            g = float(gen[i])
            u = unit_of(text, dec)
            d = pub - g
            # round(): published within half a step of the draw; floor(): published in (g - one step, g]
            lo, hi = (-u / 2, u / 2) if rule == "round" else (-u, 0.0)
            hit = lo - 1e-9 * u < d <= hi + 1e-9 * u
            row_id = int(r["序号"])
            is_claimed = (name, row_id) not in NOT_CLAIMED
            if is_claimed:
                c_n += 1
                c_ok += hit
            elif hit:
                raise SystemExit(f"{name} row {row_id} is listed as not reproduced but matches")
            if not hit:
                failures.append(row_id)
            out[i][f"{name}_published"] = text
            out[i][f"{name}_generated"] = repr(g)
            out[i][f"{name}_diff"] = "0" if d == 0 else f"{d:.2e}"
        per_col.append((name, c_ok, c_n, [x for x in failures if (name, x) in NOT_CLAIMED]))
        ok += c_ok
        claimed += c_n
        bad += c_n - c_ok

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    for name, c_ok, c_n, nc in per_col:
        extra = f"; not claimed (see README): rows {nc}" if nc else ""
        print(f"{name}: {c_ok} of {c_n} claimed cells reproduced{extra}")
    print(f"\n{ok} of {claimed} claimed cells reproduced "
          f"({sum(len(nc) for *_, nc in per_col)} further cells listed under 'Not explained' do not match).")
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
