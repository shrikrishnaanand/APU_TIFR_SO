# APU_TIFR_SO

Fourier-domain phase for eccentric binaries with spin-orbit terms, to 3PN and e0^4.

References used throughout:

- **[Henry & Khalil 2023]** Henry & Khalil, Phys. Rev. D 108, 104016, [arXiv:2308.13606](https://arxiv.org/pdf/2308.13606)
- **[Tiwari 2019]** Tiwari et al., "Ready-to-use Fourier domain templates for compact binaries inspiraling along moderately eccentric orbits", [arXiv:1905.07956](https://arxiv.org/pdf/1905.07956)
- **[Michael 2019]** [arXiv:1906.06263](https://arxiv.org/pdf/1906.06263) (non-spinning 3PN fluxes)

## Folders

**`henry/`**: The starting expressions from [Henry & Khalil 2023]: dx/dt, de/dt (including horizon flux terms) and x(e). The missing non-spinning terms from [Michael 2019] are stored in `*_nonspinning_final.txt`.

**`save_exprs/`**: Notebooks that write the expressions into `henry/*.txt` in a form Sage can load with the right symbols. `henry_expr.ipynb` handles the Henry & Khalil expressions, and `missing_non_spinning.ipynb` handles the non-spinning terms from [Michael 2019] (Eqs. B2e onwards).

**`verify_henry/`**: Shows that the non-spinning 2PN dx/dt in [Henry & Khalil 2023] is the wrong one to use: it does not match [Michael 2019], even though they claim agreement. de/dt and the other orders do match. The references compared against (Michael 2019, Arun 2009, Tiwari 2019, Tanay 2016) are linked inside the notebook.

**`2_15_1_contributions/`**: Intermediate computations (the 1PN, 1.5PN and 2PN contributions to dx/de, saved in `x_e_files/slow/`) used for calculating x_3PN, as in Eq. (3.23) of [Henry & Khalil 2023].

**`x_e_notebook/`**: Calculates x(e_t) up to 3PN, Eq. (3.23) of [Henry & Khalil 2023], using the intermediate results from `2_15_1_contributions/`. The outputs are in `x_e_files/`.

**`x_e_files/`**: The x(e_t) results at 2PN, 2.5PN and 3PN (`x_3PN.txt` is the one used downstream), plus the intermediate dx/de contributions in `slow/`.

**`et_e0/`**: Inverts x(e_t) to get e_t(e0, chi) to 3PN, the generalisation of Eqs. (63)-(64) of [Tiwari 2019] with spin-orbit terms. It works by iterating in powers of e0:
- `et_e0_1` gives e0^1, saved in `LO_e0/`.
- `et_e0_3` gives e0^3, saved in `NLO_e0/`.
- `et_e0_5_faster` gives e0^5, saved in `NNLO_e0_faster/` (use these; `NNLO_e0/` only keeps the N, 1PN and 1.5PN pieces of the original slow run).

Each PN order keeps only its own Xi^k coefficient. The `_faster` notebooks speed up the computation with exact truncated power series, and their results are in `*_faster/`.

**`phase/`**: Everything needed for the stationary-phase phase Psi_j^n, as in the ready-to-use paper [Tiwari 2019]:
- **`tau_3PN_faster.ipynb`** produces `tau_files_faster/`. It computes tau = F/Fdot = (2/3) x/(dx/dt) as a function of e0 and chi, using e_t(e0) from `et_e0/`. This is the integrand that gives phi(F) and t(F) in Eqs. (38)-(39) of [Tiwari 2019].
- **`K_files.ipynb`** produces `K_files/`. It computes the periastron-advance term k/(1+k) to 3PN with e_t(e0, chi) substituted, Eq. (42) of [Tiwari 2019] plus the spin-orbit part from [Henry & Khalil 2023]. This term enters the factor (j - (j+n) k) of the n-shifted harmonics in Eq. (44).
- **`phase_3PN.ipynb`** produces `psi/`. It integrates tau and k to get Psi_j^n, Eq. (44) of [Tiwari 2019], and saves the coefficients P_m of Eq. (67), with Psi_j^n = ... - 3j/(256 eta x^(5/2)) sum_m P_m x^(m/2). P0, P2 and P3 reproduce Eq. (68) of [Tiwari 2019] exactly in the non-spinning limit. From 2PN on we use a different dx/dt (see `verify_henry/`), so P4-P6 are not expected to match the paper.

The `submit_*.sh` scripts in each folder run the notebooks on the cluster (`sbatch submit_<name>.sh` from inside that folder).
