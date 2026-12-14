# Breakthrough Listen open-data archive: declination sign error

An audit of the position metadata of the Breakthrough Listen open-data archive. The minus sign of the declination of southern targets was applied to the degrees only, so −62°40′46″ is stored as −62 + 40′ + 46″. This repository contains a correction table, a dependency-free repair script with tests, and detailed notes.

The error was found by chance. The analysis was done with AI assistants (Claude wrote and ran the code, Gemini reviewed the results) and went through many checks and re-checks; the main numbers were broadly reproduced by an independent recount with separate code. Exact counts depend on the definitions below; the main finding does not.

## Contents

- `scripts/bl_dec_fix_v2.py`: repair functions; pure Python, no dependencies, never modifies files.
- `tests/test_bl_dec_fix_v2.py`: edge-case tests. Run from the repository root: `python tests/test_bl_dec_fix_v2.py`.
- `bl_corrections_v2.csv`: correction table (63,199 rows).

License: code under MIT (`LICENSE`); the correction table and this README under CC0 1.0, public domain (`LICENSE-DATA`).

## Variants

True declination −D°M′S″, f = M/60 + S/3600.

| Variant | Stored value | Where it was found |
|---|---|---|
| a1 | SIGPROC `-D*1e4 + M*100 + S`; decoded: −(D + 61/90 − f), −(D + 2/3 − f) when S = 0, unchanged when M = S = 0 | GBT spliced HDF5 2016–2020, GBT rawspec HDF5 (mainly 2021), Parkes UWL `.fil` 2019 |
| a2 | −D + f | APF; Parkes HDF5 (`*_fine`, `*_mid`, `*_time.h5`) 2017–18; Parkes `.fil` 2021; GBT `.fil`: 96 gpuspec files of 3C161 (archive only) and the 3 spliced files of one scan |
| a3 | a2 written as dd·100 + mm + ss/3600; also seen with the dd·100 + mm part multiplied by 1000 (e.g. −5121000.0158) | Parkes HDF5, January 2017 |
| b | +\|dec\| | 195 GBT HDF5 files of 53 targets, April–May 2016 (other targets in the same sessions show a1) |
| c | −1° < dec < 0, sign lost | GBT HDF5 2016–2021 (the `.fil` products of such targets are correct); 67 Parkes multibeam `.fil` files of 2018–19 |

## Scale

Definition. Denominator: archive files (RAW excluded) of on-source scans (no `_OFF`, `_R`, `_Bnn` suffix) of targets identified in SIMBAD with catalogue dec < 0 and valid archive coordinates, excluding files whose position is legitimately not the target (Parkes multibeam beam offsets, M31 mosaic, APF zenith, GBT not tracking). Numerator: files whose archive dec matches one of the variants (1′ tolerance; 10′ for extended sources). Archive listing of 2026-12-10, 859,127 files.

| Telescope | Affected files | Share | Targets |
|---|---|---|---|
| GBT | 11,870 | 62 % (of 19,068) | 1,233 |
| Parkes | 31,939 | 76 % (of 41,842) | 302 |
| APF | 992 | 100 % (of 992) | 183 |
| Total | 44,801 | 72 % (of 61,902) | 1,543 names |

Independent recount (separate code, own SIMBAD identifications, ambiguous cases excluded): 39,149 / 43,680 / 40,331 affected files at 1′ / 2′ / 5′ tolerance.

Reference and OFF scans are not in the table above:
- Parkes `_R` reference scans (target + 30′ in Dec): 22,977 affected files in the first count, 20,171–22,440 in the recount.
- GBT `_OFF` scans: 529 files with a1 in the first count, 451–511 in the recount.
- Parkes multibeam beam files cannot be checked from archive positions.

## Is the error in the files?

- In 1,186 sampled headers of affected GBT spliced/rawspec products and Parkes products, the header holds the same wrong value as the archive. The sample was not random.
- For 96 GBT gpuspec `.fil` files (3C161, one session) the 2 sampled headers are correct and only the archive is wrong: header −5.8848°, archive −4.1152°.
- APF FITS headers were not read.
- In two Parkes GUPPI RAW headers of August 2017 the `DEC` card is correct and `DEC_STR` has a2.
- For the three OFF scans of one GBT cadence (HIP116936_OFF, MJD 57451) the sign is already lost in the RAW headers (read for two of the three scans; the archive shows the same for the third), so they appear to have been observed at the mirrored position.

## Repair

- For raw SIGPROC values affected by a1 the inverse is exact when a minutes or seconds field is 60 or more; otherwise a catalogue position must decide. `fix_src_dej_raw` handles a1 only: a2 values written as SIGPROC (e.g. −611913.84, Parkes `.fil` 2021) are legal SIGPROC numbers and are not detected; use `fix_deg(decode(v), 'a2', catalog_dec=...)`.
- From decoded degrees the inverse is not unique (K = 61/90 or 2/3; archive rounding near whole degrees), so the script returns all candidates and lets a catalogue position choose.
- Archive positions appear to be J2000 without proper motion, so high-proper-motion stars (e.g. Proxima Cen) stay off on the sky after repair.

## Correction table

`bl_corrections_v2.csv` has one row per file flagged by the audit (63,199 rows, including non-sign anomalies). Confidence `high` (44,330 rows): on-source, and the repaired value matches the catalogue declination within 0.5′. Rows with `medium` confidence may carry the catalogue position instead of a decoded value. The 22,977 affected Parkes `_R` files are not in the table yet.

## Other findings

- Parkes multibeam collate products of MJD 58178–58235 (March–April 2018): the header tstart is earlier than the file-name time. In 410 headers sampled from 20 sessions it follows tstart_true = tstart_header + N × 0.217886 s, where N is the six-digit counter in the file name.
- 647 files have ra = dec = 0.
