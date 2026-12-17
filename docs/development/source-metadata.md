# Source metadata of scientific functions

Pilot of 2026-12-17: eight functions carry a machine-readable link to the source they implement.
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

Files under a freeze gate are not marked: a decorator changes their hash, so they need the owner's
approval and the re-freeze procedure first.

## Check the links

`tests/test_source_metadata.py` runs in continuous integration and needs no YKN installation. It fails
when a link names a source that is not in the bibliography, when two functions use one method
identifier, or when an entry of the bibliography cannot be read.

YKN itself is an optional developer tool, not a dependency. It needs Python 3.11 or newer. The pilot
used commit `85d2929b82451bea52e33f2a277083c8a0fdc247`. From a checkout of that commit on `PYTHONPATH`:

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
