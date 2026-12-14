"""bl_dec_fix_v2.py - repair the declination-sign error in Breakthrough Listen open-data metadata, on read.
Pure python, no dependencies, never modifies files.

THE ERROR. For a true declination -(D deg M min S sec) the minus sign was applied to the degrees only.
  a1 'sigproc' : raw SIGPROC ddmmss.s  v = -D*1e4 + M*100 + S   (correct: -(D*1e4 + M*100 + S)), stored or decoded.
                 Decoded:  S > 0        -> -(D + 61/90 - f)      (f = M/60 + S/3600)
                           S = 0, M > 0 -> -(D + 2/3  - f)
                           M = S = 0    -> -D                    (no error at all)
                           D = 0        -> +f                    ('-00' -> sign lost, same as variant c)
  a2 'decimal' : -D + M/60 + S/3600 = -D + f              (D = 0 -> +f, sign lost)
  a3 'ddmm'    : the a2 value re-expressed as sign*(dd*100 + mm + ss/3600)   (|value| > 90 only if |a2| >= 1)
  b            : +|dec| (sign lost entirely)               c : -1 < dec < 0, '-00' sign lost (= a1/a2 with D = 0)

WHY CANDIDATES. From a decoded value alone the inverse is not unique:
  * K = 61/90 vs 2/3 (seconds exactly 0) differ by 40 arcsec;
  * near whole degrees the archive rounds decl to 4-5 decimals, which can move ceil() by one -> an error of ~2 deg;
  * decoded -D (integer) can be a true -D (M=S=0), -D deg 40' 00" (K=2/3) or -D deg 40' 40" (K=61/90).
So every inverse returns all admissible candidates; resolve() picks the one nearest to a catalogue position and
reports 'ambiguous' when there is no catalogue and the candidates disagree by more than 1 arcsec.

Usage
    from bl_dec_fix_v2 import raw_status, fix_src_dej_raw, fix_deg, fix_any
    v_fixed, status = fix_src_dej_raw(hdr['src_dej'])                       # raw SIGPROC .fil value, a1 only
    # NOTE: a2 values written as SIGPROC (Parkes .fil 2021, e.g. -611913.84; GBT spliced .fil) are legal
    # SIGPROC numbers and are NOT detected by fix_src_dej_raw (status 'not_affected'). For them use
    # fix_deg(decode(v), 'a2', catalog_dec=...).
    dec, status = fix_deg(dec_deg, 'a1', catalog_dec=-62.68)                 # decoded degrees, known variant
    dec, variant = fix_any(dec_deg, catalog_dec, raw=hdr_raw, ra=ra, cat_ra=cat_ra)   # unknown variant
"""
import math

K61 = 61.0 / 90.0      # S > 0
K23 = 2.0 / 3.0        # S == 0 (M > 0)
EPS = 1.5e-4           # deg; covers archive rounding of decl to 4 decimals (0.5e-4) plus float noise
AGREE = 1.0 / 3600.0   # candidates closer than 1 arcsec are treated as the same answer


# ------------------------------------------------------------------ raw SIGPROC ddmmss.s
def decode(v):
    """Standard SIGPROC ddmmss.s -> degrees (what every reader does)."""
    s = -1.0 if v < 0 else 1.0
    a = abs(v)
    d = int(a // 10000)
    m = int((a - d * 10000) // 100)
    x = a - d * 10000 - m * 100
    return s * (d + m / 60.0 + x / 3600.0)


def _fields(v):
    a = abs(v)
    d = int(a // 10000)
    m = int((a - d * 10000) // 100)
    x = a - d * 10000 - m * 100
    return d, m, x


def raw_status(v):
    """Classify a raw SIGPROC src_dej value.
    'illegal'   : minutes or seconds field >= 60. For v < 0 this can only come from the a1 error.
    'ambiguous' : v < 0, legal, AND the a1 inverse of it is also legal, i.e. the stored fields (m, x) satisfy
                  x > 40 and m >= 40 (true M = 99-m, S = 100-x)  or  x == 0 and m > 40 (true M = 100-m, S = 0).
                  Such a value may be correct or affected; decide with a catalogue position.
    'legal'     : cannot have been produced by the a1 error (v >= 0 needs a separate check for -1 < dec < 0,
                  variant c, and for variant b)."""
    d, m, x = _fields(v)
    if m >= 60 or x >= 60:
        return 'illegal'
    if v < 0:
        if m == 0 and x == 0:
            return 'legal'                       # -D 00 00: a1 leaves it unchanged
        if (x > 40 and m >= 40) or (x == 0 and m > 40):
            return 'ambiguous'
    return 'legal'


def repair_raw(v):
    """Exact a1 inverse for an a1-affected raw SIGPROC value v < 0 (works for S > 0, S = 0 and M = S = 0).
    Applied to an unaffected value it corrupts it; to decide whether a value is affected use fix_src_dej_raw."""
    if v >= 0:
        return v
    a = -v
    D = math.ceil(a / 10000.0)
    if D * 10000 == a:
        return v
    return -(2 * D * 10000 - a)


def fix_src_dej_raw(v, catalog_dec=None, tol_deg=0.05):
    """Return (corrected raw value, status) for a raw SIGPROC src_dej.
    status: 'fixed' (illegal value repaired, or ambiguous/positive value resolved by catalogue),
            'unchanged', 'ambiguous' (needs a catalogue), 'not_affected' (legal value that a1 cannot produce;
            it may still carry the a2 error, see Usage)."""
    st = raw_status(v)
    if v < 0 and st == 'illegal':
        return repair_raw(v), 'fixed'
    if v < 0 and st == 'ambiguous':
        if catalog_dec is None:
            return v, 'ambiguous'
        cand = repair_raw(v)
        if abs(decode(cand) - catalog_dec) <= tol_deg and abs(decode(cand) - catalog_dec) < abs(decode(v) - catalog_dec):
            return cand, 'fixed'
        return v, 'unchanged'
    if 0 < v < 10000 and catalog_dec is not None:        # possible '-00' sign loss (variant c)
        if catalog_dec < 0 and abs(-decode(v) - catalog_dec) <= tol_deg and abs(-decode(v) - catalog_dec) < abs(decode(v) - catalog_dec):
            return -v, 'fixed'
        return v, 'unchanged'
    return v, ('not_affected' if st == 'legal' and v < 0 else 'unchanged')


# ------------------------------------------------------------------ forward model (for tests / prediction)
def dms(dec, sec_decimals=6):
    """(sign, D, M, S) with S rounded to sec_decimals and carried (59.995 -> 60.00 -> next minute) exactly.
    Integer arithmetic, so S == 0 stays exactly 0 (no '+1e-9' trick)."""
    s = -1 if dec < 0 else 1
    q = 10 ** sec_decimals
    units = int(round(abs(dec) * 3600 * q))
    d, rem = divmod(units, 3600 * q)
    m, xs = divmod(rem, 60 * q)
    return s, d, m, xs / q


def encode_bug(dec, sec_decimals=6):
    """Raw SIGPROC value written by the a1 error for true dec (sign on degrees only; '-00' loses the sign)."""
    s, d, m, x = dms(dec, sec_decimals)
    if s < 0 and d > 0:
        return -d * 10000 + m * 100 + x
    return s * (d * 10000 + m * 100 + x) if s > 0 else (m * 100 + x)


def encode_ok(dec, sec_decimals=6):
    s, d, m, x = dms(dec, sec_decimals)
    return s * (d * 10000 + m * 100 + x)


def buggy_from_true(dec, variant='a1', sec_decimals=6):
    """What an affected product holds (degrees) for a true dec, per variant."""
    if dec >= 0:
        return dec
    s, d, m, x = dms(dec, sec_decimals)
    if variant == 'a1':
        return decode(encode_bug(dec, sec_decimals))
    a2 = -d + m / 60.0 + x / 3600.0
    if variant == 'a2':
        return a2
    if variant == 'a3':
        s2, d2, m2, x2 = dms(a2, sec_decimals)
        return s2 * (d2 * 100 + m2 + x2 / 3600.0)
    if variant in ('b', 'c'):
        return -dec
    raise ValueError(variant)


# ------------------------------------------------------------------ inverses on decoded degrees: all candidates
def _dedupe(c):
    out = []
    for t, tag in sorted(c, key=lambda z: z[0]):
        if not out or abs(t - out[-1][0]) > 1e-7:
            out.append((t, tag))
    return out


def cand_a1(s, eps=EPS):
    """All true declinations whose a1-affected decoded value equals s (within eps). [(dec, tag)]"""
    out = []
    if s >= -eps:                                   # D = 0: '-00' sign lost
        if s < 1 + eps:
            out.append((-abs(s), 'a1_D0_sign_lost'))
        return _dedupe(out)
    if abs(s - round(s)) <= eps:                    # M = S = 0: stored unchanged
        out.append((float(round(s)), 'a1_MS0_unchanged'))
    for K, tag in ((K61, 'a1_K61'), (K23, 'a1_K23')):
        D0 = math.ceil(-s - K)
        for D in (D0 - 1, D0, D0 + 1):
            if D < 1:
                continue
            f = D + K + s
            if not (-eps <= f <= 1 + eps):
                continue
            f = min(max(f, 0.0), 1.0)
            if K == K23:                            # needs S == 0 and M >= 1: whole minutes
                mins = f * 60
                if abs(mins - round(mins)) > eps * 60 or round(mins) < 1:
                    continue
            t = -(D + f)
            if t < -90 - eps:
                continue
            out.append((max(t, -90.0), tag))
    return _dedupe(out)


def cand_a2(s, eps=EPS):
    """All true declinations whose a2 (decimal) value equals s (within eps)."""
    out = []
    if -eps <= s < 1 + eps:                         # D = 0: sign lost
        out.append((-abs(s), 'a2_D0_sign_lost'))
    if s < eps:
        D0 = math.ceil(-s)
        for D in (D0 - 1, D0, D0 + 1):
            if D < 1:
                continue
            f = s + D
            if not (-eps <= f <= 1 + eps):
                continue
            f = min(max(f, 0.0), 1.0)
            t = -(D + f)
            if t >= -90 - eps:
                out.append((max(t, -90.0), 'a2'))
    return _dedupe(out)


def decode_ddmm(v):
    """a3 storage sign*(dd*100 + mm + ss/3600) -> degrees, or None if the fields are not legal."""
    sg = -1.0 if v < 0 else 1.0
    a = abs(v)
    dd = int(a // 100)
    mm = int(a - dd * 100)
    ss = (a - dd * 100 - mm) * 3600
    if mm >= 60 or ss >= 60 + 1e-6:
        return None
    return sg * (dd + mm / 60.0 + ss / 3600.0)


def cand_a3(v, eps=EPS):
    """Candidates for an a3 value. Tried for ANY magnitude (|v| < 90 happens for true -2 < dec < 0)."""
    x = decode_ddmm(v)
    if x is None:
        return []
    return [(t, 'a3_' + tag) for t, tag in cand_a2(x, eps=eps) if abs(t) <= 90]


def cand_b(s):
    return [(-s, 'b_sign_lost')] if s > 0 else []


def resolve(cands, stored, catalog_dec=None, tol_deg=0.05):
    """Pick a candidate. With a catalogue: nearest within tol that is also nearer than the stored value.
    Without: unique (all candidates within 1 arcsec) -> it; else None ('ambiguous')."""
    if not cands:
        return None, 'no_candidate'
    if catalog_dec is not None:
        best = min(cands, key=lambda c: abs(c[0] - catalog_dec))
        r = abs(best[0] - catalog_dec)
        if abs(best[0] - stored) <= 1e-7 and r <= tol_deg:
            return best, 'unchanged'            # e.g. a1 with M = S = 0: the stored value is already right
        if r <= tol_deg and r < abs(stored - catalog_dec):
            return best, 'fixed'
        return None, 'no_match'
    if max(c[0] for c in cands) - min(c[0] for c in cands) <= AGREE:
        return cands[0], 'fixed'
    return None, 'ambiguous'


def fix_deg(s, variant, catalog_dec=None, tol_deg=0.05):
    """Repair decoded degrees for a file whose variant is known (e.g. listed in the audit CSV).
    Returns (value or None, status). status 'ambiguous' -> pass catalog_dec."""
    if variant == 'a1':
        c = cand_a1(s)
    elif variant == 'a2':
        c = cand_a2(s)
    elif variant == 'a3':
        c = cand_a3(s)
    elif variant in ('b', 'c'):
        c = cand_b(s)
    else:
        raise ValueError(variant)
    best, st = resolve(c, s, catalog_dec, tol_deg)
    return (best[0] if best else None), st


def fix_any(s, catalog_dec, tol_deg=0.05, raw=None, ra=None, cat_ra=None, tol_ra_arcmin=1.5):
    """Try every known variant; return (corrected_dec, variant) for the candidate nearest catalog_dec within tol,
    else (s, None).
    Guards against false positives:
      * raw    : the raw SIGPROC src_dej of a .fil. If raw_status(raw) == 'legal' (a1 cannot produce it),
                 a1 candidates are not considered.
      * ra/cat_ra : if |dRA*cos(dec)| > tol_ra_arcmin the pointing is not at the target (beam / OFF / mosaic
                 offset); a sign error moves Dec only, so nothing is repaired and (s, None) is returned."""
    if ra is not None and cat_ra is not None:
        dra = (((ra - cat_ra) + 180.0) % 360.0 - 180.0) * math.cos(math.radians(catalog_dec)) * 60.0
        if abs(dra) > tol_ra_arcmin:
            return s, None
    cands = []
    if abs(s) <= 90:
        if raw is None or raw_status(raw) != 'legal' or raw >= 0:
            cands += [(t, 'a1_sigproc') for t, _ in cand_a1(s)]
        cands += [(t, 'a2_decimal') for t, _ in cand_a2(s)]
        cands += [(t, 'b/c_sign_lost') for t, _ in cand_b(s)]
    cands += [(t, 'a3_ddmm') for t, _ in cand_a3(s)]
    best, st = resolve(cands, s, catalog_dec, tol_deg)
    return (best[0], best[1]) if best and st == 'fixed' else (s, None)


def load_corrections(csv_path, levels=('high', 'medium')):
    """{archive file name: corrected_dec} from the correction table (bl_corrections_v2.csv)."""
    import csv
    out = {}
    with open(csv_path, newline='', encoding='utf-8') as f:
        for r in csv.DictReader(f):
            if r['corrected_dec'] and r['confidence'] in levels:
                out[r['file']] = float(r['corrected_dec'])
    return out


if __name__ == '__main__':
    # self-test. PKS 1421-490 value read from a public header; Proxima value computed from -62:40:46.16
    assert fix_src_dej_raw(-615953.84)[1] == 'ambiguous'                                    # Proxima, Parkes .fil
    assert abs(decode(fix_src_dej_raw(-615953.84, catalog_dec=-62.6795)[0]) - (-62.67949)) < 1e-4
    assert abs(decode(fix_src_dej_raw(-488650.26)[0]) - (-49.23048)) < 1e-4                 # PKS 1421-490
    assert abs(fix_deg(-14.68057, 'a1')[0] - (-15.99721)) < 1e-4                              # alpha1 Lib, GBT
    assert abs(fix_deg(-4.4563875, 'a1')[0] - (-4.22139)) < 1e-4                              # HIP 54155
    assert abs(fix_deg(-61.3205111, 'a2')[0] - (-62.6794889)) < 1e-6                           # Proxima a2
    assert abs(fix_deg(-6119.0038444, 'a3')[0] - (-62.67949)) < 1e-4                           # Proxima a3
    assert fix_any(10.781118, -10.7811)[1] == 'b/c_sign_lost'                                 # HIP98564
    print('self-test ok (see tests/test_bl_dec_fix_v2.py for edge cases)')
