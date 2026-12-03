# MOC bump: comparison and crossing limit

The two small scripts below use a straight upper wall and make the validity
limit explicit.

`case_bump_marching.py` is a smooth lower-wall depression.  At inlet Mach 2,
it is an expansion and has no same-family crossing over `0 <= x <= 2`.  It
solves the same case with `VerticalFront` and `CharacNet`, then compares Mach
numbers interpolated onto common vertical sections.  The natural net has a
different, staggered geometry, so comparing array indices would be incorrect.

`case_bump_crossing.py` uses a returned Gaussian bump.  Its C+ rays fold.  It
finds the first adjacent-ray intersection, verifies that a strict simple-wave
query beyond it raises `SimpleWaveIntersectionError`, and marks the stop point.
The continuous solution must not be continued past that point; a shock or an
interaction model is required.

Run both from the repository root:

```bash
python examples/aero/moc/case_bump_marching.py
python examples/aero/moc/case_bump_crossing.py
```
