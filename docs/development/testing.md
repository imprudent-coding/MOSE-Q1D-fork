# Testing

```bash
ctest --test-dir build --output-on-failure -j 4
ctest --test-dir build -L light            # the tier of the pre-push hook
```

| Test | Kind | What it checks |
|---|---|---|
| `Verification.Sod79` | exact | Sod shock tube, L1 errors and order |
| `Verification.Ein91` | exact | Einfeldt 1-2-0-3 problem |
| `Verification.Nozzle` | order | supersonic, shocked and subsonic nozzle flow, second order; section shapes and grid direction |
| `Verification.Fer14` | reference | finite-rate reactive shock tube against published profiles |
| `BoundaryConditions` | exact | every boundary type on uniform flows, conservation, periodic advection |
| `Chemistry.Reactor` | invariant | finite-rate chemistry reaches the equilibrium state |
| `Implementation.ManySpecies` | exact | an inlet with the mass fractions of 249 species fills the duct with its composition |
| `Implementation.Restart` | identity | restart gives the bytes of the uninterrupted run |
| `Implementation.OpenMP` | identity | results independent of the thread count |
| `Implementation.Inputs` | contract | wrong set-ups stop with a message |

## Writing a test

A test is a Python script that needs only numpy. `test/common/python/mose_q1d_test.py` writes the input files, runs the
solver in a fresh folder, reads Tecplot solutions and records checks; `finish()` sets the exit status. Register the
script in `test/CMakeLists.txt` with `mose_q1d_test()`.

A script can also be run by hand, with `bin/MOSE-Q1D` or the program named by `MOSE_Q1D_BIN`:

```bash
python3 test/1D/nozzle/verify.py
python3 test/1D/Fer14/verify.py --plot     # needs matplotlib
```
