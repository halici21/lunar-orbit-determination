# Source metadata of scientific functions

Twenty-three functions carry a machine-readable link to the source they implement (state of 2026-12-18).
The decorators come from [YKN](https://github.com/ayberkdt/YKN) and only attach metadata. They
return the same function object, so signatures and results do not change.

## Mark a function

```python
from ._scimeta import scientific_method, source


@scientific_method("lunar_od.units.deg_to_rad", operation="units.angle.convert")
@source("REF-NIST-SP811-2008", where="sec. 5.1.1, Table 6", review="equation_read")
def deg_to_rad(angle_deg: float) -> float: ...
```

1. Add the source to `docs/references.bib`, the only bibliography. The identifier follows from the key:
   `nist_sp811_2008` gives `REF-NIST-SP811-2008`.
2. Open the source and compare the equation with the code.
3. Write the equation, table or section in `where`. If you did not open the source, write `where=None`
   and leave `review` out: the link is then `pending`.
4. Choose `relation`: `implements` (default), `adapts`, `approximates`, `uses_constants` or `background`.
5. Keep the citation in the docstring. The decorator does not replace it.
6. Add the file that you opened to `docs/source-files.json`: address, date, size, SHA-256 and the part that
   you read. Do not add the file itself to the repository.

| `review` | Meaning in this repository |
|---|---|
| `pending` | The source was not opened for this link |
| `locator_checked` | The equation or table number exists in the source |
| `equation_read` | The equation was read and compared with the code, by the author of the change or a coding assistant |
| `mapping_reviewed` | A person other than the author of the link confirmed the comparison |

A link is a statement about a source. It is not evidence that the code is correct: the tests and the
[verification matrix](../assurance/verification-matrix.csv) are.

## Marked functions

| Function | Source | Place in the source |
|---|---|---|
| `solid_tide.solid_tide_displacement_ecef` | `iers2010tn36` | Chapter 7, eqs. (5), (6), (8)–(13), Tables 7.3a and 7.3b |
| `tnf_doppler.CountInterval.doppler_hz` | `moyer2000descanso2` | Eqs. (13-33), (13-34) |
| `tnf_doppler.CountInterval.range_rate_mps` | `moyer2000descanso2` | The same equations, scaled to m/s (`adapts`) |
| `tnf_doppler.form_count_intervals` | `dsn820013trk234` | Appendix A, notes 33 and 36 |
| `trk234.read_tnf` | `dsn820013trk234` | Tables 3-12, 3-16, 3-23; Appendix A, note 8 |
| `arc_handoff.map_fit` | `more1978` | Eqs. (3.1), (3.2) (`adapts`) |
| `units.deg_to_rad` | `nist_sp811_2008` | Section 5.1.1, Table 6 |
| `units.km_to_m` | `nist_sp811_2008` | Section 4.3, Table 5 |
| `media.zhd_iers` | `iers2010tn36` | Chapter 9, eqs. (9.4), (9.11) |
| `media.single_layer_mapping` | `iers2010tn36` | Chapter 9, eq. (9.42) |
| `media.iono_delay_m` | `iers2010tn36` | Chapter 9, eqs. (9.21), (9.41), constant 40.3 instead of 40.308 (`adapts`) |
| `media.niell_mapping` | `orekit_13_1_9` | `NiellMappingFunctionModel`, `TroposphericModelUtils` |
| `media.refraction_coefficients` | `erfa_2_0_1` | `refco.c` |
| `station_frames.helmert_parameters` | `proj_9_5_0` | `data/ITRF2020`, entry ITRF93 |
| `station_frames.itrf2020_to_itrf93` | `proj_9_5_0` | Helmert transform page, 3D Helmert (`adapts`) |
| `station_time.dtdb` | `erfa_2_0_1` | `dtdb.c` |
| `station_time.tai_minus_utc` | `naif_time_required_reading` | Computing UTC from TDB, eq. (6); `DELTET/DELTA_AT` |
| `station_time.utc_to_tdb_seconds` | `naif_time_required_reading`, `erfa_2_0_1` | Eq. (6); `cal2jd.c`, `dtdb.c` |
| `station_time.spice_utc_chain_tdb_seconds` | `naif_time_required_reading` | Eqs. (1)–(3), (6); M at TT, not TDB (`adapts`) |
| `odf.read_odf` | `dsn820013trk218` | Section 3, Tables 3-3a/b, 3-4a/b, 3-8; Section 2, notes (5), (7), (8) |
| `lunar_tide.tide_degree_acceleration` | `iers2010tn36` | Chapter 6, eq. (6.6) (`adapts`) |
| `orbit_frame.orbit_frame_state_jacobian` | `sola_2018` | Eq. (145) |
| `tail_probability.chi2_log_sf` | `dlmf` | Eq. 8.9.2 (`adapts`) |

Files under a freeze gate are not marked: a decorator changes their hash, so they need the owner's
approval and the re-freeze procedure first.

## Check the links

`tests/test_source_metadata.py` runs in continuous integration and needs no YKN installation. It fails
when a link names a source that is not in the bibliography, when two functions use one method
identifier, or when an entry of the bibliography cannot be read.

The test also fails when a linked source has no file in `docs/source-files.json`. Two commands use that record:

```powershell
python tools/source_files.py check FOLDER
python tools/source_files.py links
```

`check` compares the files of a local folder with the recorded digests. A web page of NIST, DLMF or NAIF
can change without a change of its equations, so a new download can differ from the copy that was read.
`links` lists the links without a second reader. On 2026-12-22 this is all 24 of them: every link is
`equation_read` and none is `mapping_reviewed`.

YKN itself is an optional developer tool, not a dependency. It needs Python 3.11 or newer. The checks were
last run on 2026-12-22 with commit `b19c44a47b2f1d49196a88f35f77980b3e53ba6d`: 23 methods and no errors. The
decorator file of YKN did not change between `85d2929`, the origin of our copy, and that commit. From a
checkout of the commit on `PYTHONPATH`:

```powershell
python tools/export_references.py
python -m ykn check --offline
python -m ykn catalog build
```

With the `development` policy YKN reports an unknown source (`SE2001`) in `catalog build` but still ends
with exit code 0, and `check --offline` does not report it. The test above is therefore the gate.

The first command writes `.science/references.json` from the bibliography; the last one writes
`.science/catalog.json`. Neither file is tracked. `python -m ykn doctor` reports
`src/lunar_od/_scimeta.py` as `modified`. This is expected: the copy has one repair for Python 3.10.
