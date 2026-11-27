# bubbleplume-euler

Case generator for Eulerian two-fluid (Euler-Euler) CFD simulations of a gas bubble
plume with OpenFOAM `twoPhaseEulerFoam`: 2D axisymmetric wedge, water column with an
air layer above, gas injected through a disc at the bottom, graded mesh, mixture or
Lahey bubble-induced turbulence. Includes a small reader for OpenFOAM ASCII fields.

```sh
python3 make_case.py case_q10 --mdot 10 --H 100     # then run with OpenFOAM
```

Status: early development; code and comments are being translated to English.
Validation cases against published data will be added.

## License

MIT
