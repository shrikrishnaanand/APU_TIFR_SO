# spin_spin

The `spin_orbit/` chain with spin-spin terms. Same layout and notebooks; each notebook starts with a cell saying what differs from its `spin_orbit/` original.

**The only change:** `spin_orbit/` sets `SO^2 -> 0` (and `SO^3 -> 0`) when loading `e_t(e0)`, `x(e_t)`, `dx/dt`, `tau` and `k`, from `et_e0` on. Here only `SO^3` (cubic in spin, 2.5PN horizon flux) is dropped, so the results contain
- the spin-spin terms of Henry & Khalil 2023 in `dx/dt`, `de/dt` and `K`: leading order at 2PN, next-to-leading at 3PN, with the spin-quadrupole constants `kappaS`, `kappaA` (Henry's definition, `kappaS = ((kappa1-1) chi1^2 + (kappa2-1) chi2^2)/2`: zero for black holes);
- all spin-orbit x spin-orbit products at 3PN (e.g. 1.5PN x 1.5PN). In `spin_orbit/` some of these survived (the `k_1.5PN * tau_1.5PN` piece of P6 for `n != -j`) and others were dropped; here they are all kept.

## Chain (run in this order, each from its own folder)

| step | notebook | output | change vs `spin_orbit/` |
|---|---|---|---|
| inputs | `henry/*.txt` | | copies of `spin_orbit/henry/` (already contain `SO^2`) |
| | `x_e_files/x_2PN.txt` | | copy of `spin_orbit/x_e_files/x_2PN.txt` (already contains `SO^2`) |
| 1 | `2_15_1_contributions/2_15_faster.ipynb` | `x_e_files/slow/` | none (never dropped `SO^2`) |
| 2 | `x_e_notebook/x_3PN_faster.ipynb` | `x_e_files/x_25PN.txt`, `x_3PN.txt` | none |
| 3 | `et_e0/et_e0_1.ipynb` | `et_e0/LO_e0/` | keep `SO^2` |
| 4 | `et_e0/et_e0_3_faster.ipynb` | `et_e0/NLO_e0/` | keep `SO^2` |
| 5 | `et_e0/et_e0_5_faster.ipynb` | `et_e0/NNLO_e0_faster/` (and `NNLO_e0/`, N-2PN of the slow cells) | keep `SO^2` |
| 6 | `phase/tau_3PN_faster.ipynb` | `phase/tau_files_faster/tau_3PN.txt` | keep `SO^2` |
| 7 | `phase/k_xe.ipynb` (**new**) | `phase/K_files/k_xe.txt` | `k/(1+k) = 1 - 1/K` from Henry & Khalil's `K(x, e_t)` (`../quasi-Keplerian.dat.m`) incl. `SO^2`, plus the MGS nonspinning 3PN term. Checks that the `SO^0`, `SO^1` parts equal `spin_orbit/phase/K_files/k_xe.txt` |
| 8 | `phase/K_files.ipynb` | `phase/K_files/k_term.txt` | keep `SO^2` |
| 9 | `phase/phase_3PN.ipynb` | `phase/psi/P0..P6.txt` | keep `SO^2` |

Steps 1-2 reproduce `spin_orbit/x_e_files/` exactly (x(e) never dropped spin-spin). The `SO^2` part of `x_2PN`/`x_3PN` agrees with Henry & Khalil's own x(e) (`henry/xe.txt`) through 2.5PN.

The slow notebooks of `spin_orbit/` (`2_15`, `x_2PN`, `x_3PN`, `et_e0_3`, `tau_3PN`) are not copied: their `_faster` versions give identical results.

## Checks (2026-12-21)

- **Spin-orbit limit:** with the `SO^2` terms removed, every output (`et_e0` LO/NLO/NNLO, `tau_3PN`, `k_term`, `P0`-`P6`) equals the `spin_orbit/` result exactly (`SO^0` and `SO^1` coefficients identical). No `SO^3` or higher terms remain.
- **x(e):** the 2PN `SO^2` part of `x_e_files/x_3PN.txt` agrees with Henry & Khalil's `henry/xe.txt` (which stops at 2.5PN).
- **k:** `phase/k_xe.ipynb` checks that its `SO^0`, `SO^1` parts equal `spin_orbit/phase/K_files/k_xe.txt`.
- **tau:** the Maxima cross-check in `tau_3PN_faster.ipynb` (now including spin-spin) gives `DIFF = 0`.
- **Circular limit:** at `e0 = 0`, `(j, n) = (2, -2)`, the `SO^2` parts of `P4` and `P6` equal the spin-even part of LALSuite's TaylorF2 coefficients (`SimInspiralTaylorF2AlignedPhasing`, `[pfa(chi) + pfa(-chi)]/2 - pfa(0)`, divided by `pfa_0`) to 1e-14 relative or better. Tested for four binaries: black holes with aligned and anti-aligned spins up to 0.7, and a neutron-star-like case with spin-quadrupole constants kappa = (6.5, 4.2). This checks the 2PN and 3PN spin-spin terms, the kappa terms and the spin-orbit-squared products in the circular limit. The eccentric `SO^2` terms have no independent reference.

Runtime of the whole chain: about 7 minutes (`tau_3PN_faster` about 4 of them).

## match_test/ (figures)

Same figures as `spin_orbit/match_test/figures.ipynb`, with every spinning quantity split into **SO** (terms linear in the spins, `SO^1`), **SS** (quadratic, `SO^2`: spin-spin incl. spin-quadrupole, and spin-orbit x spin-orbit) and **SO+SS**. Black-hole spin-quadrupole (`kappaS = kappaA = 0`, LAL's default) throughout. LAL is split the same way by parity in the spins (odd = SO, even = SS).

- `prepare_P_cache.ipynb` (Sage kernel): as in `spin_orbit/`, plus the kappa symbols; run first whenever `../phase/psi/` changes.
- `src/our_phase.py`: as in `spin_orbit/`, plus `terms=("SO",)`, `("SS",)` or `("SO", "SS")` and `split_spin()`.
- `figures.ipynb` (its own uv env: `uv sync`, then `uv run jupyter lab`; about 7 min): writes `figures/fig1-5*.png` and `results/*.npz`.

| figure | what | result (GW170817-like unless stated) |
|---|---|---|
| sanity | circular limit vs TaylorF2, each part | NS, SO, SS, SO+SS all at round-off |
| 1 | ours ($e_0^2$) vs TaylorF2Ecc vs $e_0$: only our eccentric spin terms differ | SO 7.2e-5 / SS 9.7e-10 / SO+SS 7.2e-5 at $e_0=0.1$ ($\chi=0.05$) |
| 2 | circular limit vs total mass | all round-off; SO-only model vs full TaylorF2 (the effect of SS) 2.5e-5 to 2.3e-4 |
| 3 | periastron advance in the spin part of $j=2,n=-3$ | SO 0.147, SS 6e-7, SO+SS 0.146 |
| 4 | spin share per PN order ($\chi_1=0.5$, $\chi_2=0.3$) | BNS: SO 1.5/2.5/3PN 0.21/0.40/0.47, SS 2/3PN 0.16/0.03, SO+SS 3PN 0.48 |
| 5 | LISA, which PN truncation is faithful enough | SO and SO+SS need 1.5PN (SO+SS: 2.2 at 1.5PN); SS alone like non-spinning |
| extra | non-spinning PN-order and $c_{jk}$ checks vs TaylorF2Ecc | unchanged from `spin_orbit/` |

The SO rows reproduce `spin_orbit/` exactly, except Fig. 3: there the spin-orbit "spin part" also held the `SO^2` piece $k_{1.5}\tau_{1.5}$ of $P_6$ (0.147 → 0.1469 without it).
