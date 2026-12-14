"""Edge-case tests for scripts/bl_dec_fix_v2.py (plain asserts, no pytest needed).
Run from the repository root:
    python tests/test_bl_dec_fix_v2.py
The script is found in ../scripts relative to this file."""
import os, sys, math, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import bl_dec_fix_v2 as v2
from bl_dec_fix_v2 import (decode, raw_status, repair_raw, fix_src_dej_raw, fix_deg, fix_any, dms, encode_bug,
                           buggy_from_true, cand_a1, cand_a2, cand_a3)

ARCSEC = 1 / 3600.0
N = 0


def ok(cond, msg):
    global N
    assert cond, msg
    N += 1


def r4(x):
    return round(x, 4)   # the archive often stores decl with 4 decimals


def test_import_line():
    import re
    names = re.findall(r'from bl_dec_fix_v2 import ([\w, ]+)', v2.__doc__)[0].split(',')
    ok(all(hasattr(v2, n.strip()) for n in names), 'v2 docstring import line is valid')


def test_seconds_zero():
    true = -1.5                                   # -1:30:00
    raw = encode_bug(true)
    ok(raw == -7000, f'raw for -1:30:00 is -7000, got {raw}')
    ok(abs(decode(raw) - (-1.1666667)) < 1e-6, 'decodes to -1.166667')
    ok(raw_status(raw) == 'illegal', 'minutes field 70 -> illegal')
    ok(abs(decode(repair_raw(raw)) - true) < 1e-9, 'raw repair exact for S=0')
    c = [t for t, _ in cand_a1(decode(raw))]
    ok(any(abs(t - true) < 1e-6 for t in c), 'v2 candidates contain the K=2/3 answer')
    val, st = fix_deg(decode(raw), 'a1')
    ok(st == 'ambiguous', 'without catalogue S=0 vs S=40" cannot be decided -> ambiguous')
    val, st = fix_deg(decode(raw), 'a1', catalog_dec=true + 3 * ARCSEC)
    ok(st == 'fixed' and abs(val - true) < 1e-6, 'with catalogue -> exact')
    # several S=0 values, incl. decl rounded to 4 decimals
    for d, m in ((5, 7), (23, 41), (45, 59), (70, 1)):
        t = -(d + m / 60)
        s = r4(decode(encode_bug(t)))
        val, st = fix_deg(s, 'a1', catalog_dec=t)
        ok(st == 'fixed' and abs(val - t) < 1e-4, f'S=0 {d}:{m}:00 -> {val}')


def test_minutes_seconds_zero():
    for d in (1, 15, 62, 89):
        t = -float(d)
        raw = encode_bug(t)
        ok(raw == -d * 10000 and decode(raw) == t, f'-{d}:00:00 is stored unchanged')
        ok(raw_status(raw) == 'legal' and repair_raw(raw) == raw, 'raw: legal, repair is identity')
        val, st = fix_deg(t, 'a1')
        ok(st == 'ambiguous', 'v2 without catalogue: ambiguous (-D, -D:40:00, -D:40:40 all map to -D)')
        val, st = fix_deg(t, 'a1', catalog_dec=t)
        ok(st == 'unchanged' and val == t, 'v2 with catalogue: unchanged')
    # the three pre-images of -15.0
    for t in (-15.0, -(15 + 40 / 60), -(15 + 40 / 60 + 40 / 3600)):
        ok(abs(decode(encode_bug(t)) - (-15.0)) < 1e-9, f'{t} -> -15.0')


def test_near_integer_degrees():
    # a1: true -15.00001 -> decoded -15.677768 -> archive -15.6778
    t = -15.00001
    s = r4(buggy_from_true(t))
    ok(s == -15.6778, f'archive value {s}')
    c = sorted(x for x, _ in cand_a1(s))
    ok(any(abs(x - t) < 1e-4 for x in c) and any(abs(x - (-17.0)) < 1e-3 for x in c), f'v2 candidates {c}')
    ok(fix_deg(s, 'a1')[1] == 'ambiguous', 'v2 without catalogue: ambiguous')
    val, st = fix_deg(s, 'a1', catalog_dec=t)
    ok(st == 'fixed' and abs(val - t) < 1e-4, 'v2 with catalogue picks D, not D+1')
    # just below the integer on the other side
    t = -15.99999
    s = r4(buggy_from_true(t))
    val, st = fix_deg(s, 'a1', catalog_dec=t)
    ok(st == 'fixed' and abs(val - t) < 1.5e-4, f'-15.99999 -> {val}')
    # a2: true -1.99999 -> -0.00001 -> archive 0.0
    t = -1.99999
    s = r4(buggy_from_true(t, 'a2'))
    ok(s == 0.0, f'a2 archive value {s}')
    val, st = fix_deg(s, 'a2', catalog_dec=t)
    ok(st == 'fixed' and abs(val - (-2.0)) < 1e-4, f'v2 -> {val}')
    t = -14.99999
    s = r4(buggy_from_true(t, 'a2'))                  # -13.00001 -> -13.0
    val, st = fix_deg(s, 'a2', catalog_dec=t)
    ok(st == 'fixed' and abs(val - t) < 1e-4, f'v2 a2 -> {val}')


def test_between_minus1_and_0():
    for t in (-0.5, -0.93086, -0.001, -0.9999):
        raw = encode_bug(t)
        ok(raw > 0 and abs(decode(raw) + t) < 1e-9, f'a1 loses the sign for {t}')
        v, st = fix_src_dej_raw(raw, catalog_dec=t)
        ok(st == 'fixed' and abs(decode(v) - t) < 1e-9, 'raw repaired with catalogue')
        ok(fix_deg(decode(raw), 'a1')[0] == -decode(raw), 'a1 D=0 -> sign flip, unique')
        ok(abs(fix_deg(buggy_from_true(t, 'a2'), 'a2')[0] - t) < 1e-9, 'a2 D=0 -> sign flip')
    # a3 for -2 < dec < 0 gives |value| < 90
    for t in (-0.5, -1.5, -1.95):
        a3 = buggy_from_true(t, 'a3')
        ok(abs(a3) < 90, f'a3 of {t} = {a3} (< 90)')
        val, var = fix_any(a3, t)
        ok(var == 'a3_ddmm' and abs(val - t) < 1e-4, f'v2 fix_any finds a3 for {t}: {val} {var}')


def test_near_minus_90():
    for t in (-89.99, -89.9999, -89.5, -90.0, -88.00001):
        for var in ('a1', 'a2'):
            s = r4(buggy_from_true(t, var))
            c = [x for x, _ in (cand_a1(s) if var == 'a1' else cand_a2(s))]
            ok(all(x >= -90.0 for x in c), f'no candidate below -90 for {t} {var}: {c}')
            val, st = fix_deg(s, var, catalog_dec=t)
            ok(st in ('fixed', 'unchanged') and abs(val - t) < 1.5e-4, f'{t} {var} -> {val} {st}')


def test_random_rounding():
    random.seed(12345)
    worst = {'a1': 0, 'a2': 0}
    for i in range(20000):
        t = -random.uniform(1.0, 89.9)
        sd = random.choice((2, 4))
        s, D, M, S = dms(t, sd)
        t = s * (D + M / 60 + S / 3600)              # true value representable with sd decimals
        for var in ('a1', 'a2'):
            stored = r4(buggy_from_true(t, var, sd))
            cat = t + random.uniform(-0.3, 0.3) / 60   # catalogue within 0.3 arcmin
            val, st = fix_deg(stored, var, catalog_dec=cat)
            if abs(stored - t) < 0.6 / 60:
                # shift K - 2f (a1) or 2f - 1... is below the catalogue noise: the error is harmless and
                # cannot be told from a correct value; v2 leaves it alone ('no_match') or fixes it
                ok(st in ('fixed', 'unchanged', 'no_match'), 'tiny shift')
                continue
            ok(st in ('fixed', 'unchanged'), f'{t} {var} {stored} {st}')
            worst[var] = max(worst[var], abs(val - t))
    ok(worst['a1'] < 1e-4 and worst['a2'] < 1e-4, f'v2 worst error {worst} deg (<0.36")')
def test_seconds_59_995():
    t = -(10 + 20 / 60 + 59.995 / 3600)
    ok(dms(t, 2) == (-1, 10, 21, 0.0), f'carry 59.995 -> 21:00.00, got {dms(t, 2)}')
    raw = encode_bug(t, 2)
    ok(raw == -97900 and raw_status(raw) == 'illegal', f'raw {raw}')
    ok(abs(decode(repair_raw(raw)) - (-(10 + 21 / 60))) < 1e-9, 'repair -> -10:21:00')
    ok(abs(v2.buggy_from_true(-1.5) - decode(-7000)) < 1e-12, 'v2 buggy_from_true(-1:30:00) == decode(-7000)')
    t2 = -(5 + 59 / 60 + 59.996 / 3600)
    ok(dms(t2, 2) == (-1, 6, 0, 0.0), 'double carry 05:59:59.996 -> 06:00:00.00')
    ok(encode_bug(t2, 2) == -60000, 'M=S=0 after carry: unchanged by the bug')


def test_raw_status():
    ok(raw_status(-154510.0) == 'legal', 'm=45,x=10: a1 inverse would need S=90 -> cannot be affected')
    ok(raw_status(-615953.84) == 'ambiguous', 'Proxima a1 value (computed, -62:40:46.16) is truly ambiguous')
    ok(raw_status(-488650.26) == 'illegal', 'PKS 1421-490 minutes 86')
    ok(raw_status(-145960.0) == 'illegal', 'seconds field 60')
    ok(raw_status(-154100.0) == 'ambiguous', 'x=0, m=41 -> true could be -15:59:00')
    ok(raw_status(-154000.0) == 'legal', 'x=0, m=40 -> a1 inverse needs M=60')
    ok(raw_status(3000.0) == 'legal', 'positive: legal (variant c needs a catalogue)')
    # exhaustive: every legal true value -> its a1 raw is either illegal or ambiguous, and repair is exact
    for D in (1, 7, 45, 89):
        for M in range(60):
            for S in (0, 0.01, 17.5, 40.0, 40.01, 59.99):
                t = -(D + M / 60 + S / 3600)
                raw = encode_bug(t)
                st = raw_status(raw)
                if M == 0 and S == 0:
                    ok(st == 'legal' and raw == -D * 10000, 'identity')
                    continue
                ok(st in ('illegal', 'ambiguous'), f'{D}:{M}:{S} -> {raw} {st}')
                ok(abs(decode(repair_raw(raw)) - t) < 1e-9, f'repair {D}:{M}:{S}')


def test_fix_any_guards():
    # real archive examples of false positives on Parkes multibeam beams
    # G288.28-5.86 .fil: raw legal; beam offset 29' in Dec looked like a1 (residual 1.38')
    ok(fix_any(-64.086, -64.56879148506471, raw=-640509.6)[1] is None, 'v2: legal raw -> no a1')
    # G14.70-4.85: dRA = 2.6' -> pointing is elsewhere
    ok(fix_any(-17.5763, -18.421229274582444, ra=278.7704, cat_ra=278.81577790437547)[1] is None, 'v2: RA guard')
    # 0407-658_B7: pure-Dec beam offset (50.4') that mimics a1 to 0.75'. Neither guard catches it
    # (raw -645446.08 is genuinely ambiguous, dRA 0.2'); only a tight tolerance or excluding beam files does.
    ok(fix_any(-64.9128, -65.75252238888889, raw=-645446.08, ra=62.0828, cat_ra=62.08491183333334)[1] == 'a1_sigproc',
       'documented limitation: 0407-658_B7 still matches with tol 3\'')
    ok(fix_any(-64.9128, -65.75252238888889, raw=-645446.08, tol_deg=0.5 / 60)[1] is None, 'tol 0.5\' rejects it')
    # genuine a1 with illegal raw still fixed
    val, var = fix_any(decode(-488650.26), -49.2304861, raw=-488650.26)
    ok(var == 'a1_sigproc' and abs(val - (-49.2304861)) < 1e-4, 'PKS 1421-490 still fixed')


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_') and callable(f):
            f()
            print('ok', name)
    print(f'all {N} assertions passed')
