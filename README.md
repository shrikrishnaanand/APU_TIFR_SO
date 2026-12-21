# APU_TIFR_SO

Fourier-domain phase for eccentric binaries with spin effects, to 3PN and e0^4.

- **`spin_orbit/`**: the spin-orbit calculation (spin terms linear in `SO`), with its match tests (`match_test/`), the input expressions (`henry/`, `save_exprs/`, `verify_henry/`, `michael_exprs/`) and its own [README](spin_orbit/README.md). Unchanged from before the split; all paths inside it are relative, so the notebooks run from there as before.
- **`spin_spin/`**: the same chain with spin-spin terms added (`SO^2` kept, only `SO^3` dropped). Same folder layout and notebooks as `spin_orbit/`; see its [README](spin_spin/README.md).
- **`paper_draft/`**: the paper.
- `quasi-Keplerian.dat.m` (not in git): Henry & Khalil's quasi-Keplerian supplementary file, read by `spin_spin/phase/k_xe.ipynb`.

Spin-order counting (Henry & Khalil): `SO` multiplies each spin, so `SO` = spin-orbit, `SO^2` = spin-spin (incl. spin-quadrupole `kappaS`, `kappaA`, which vanish for black holes) and spin-orbit squared, `SO^3` = cubic in spin (2.5PN horizon flux).
