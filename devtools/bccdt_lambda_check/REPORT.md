# BCCD(T)_Λ and BCCD(T)_Λ2: canonical vs. DLPNO

| | Canonical | DLPNO |
|---|---|---|
| Source | `TiborGY/psi4` @ `claude/epic-bohr-tc5rbb`, `b7bf19e90` | before: `andyj10224/psi4` @ `brueckner_lambda`, `558f19470`; now: this branch |
| Method | `energy('a-bccd(t)')` | `energy('dlpno-bccd(t)_l')` |
| Λ1 switch (default) | `CCLAMBDA BCCD_LAMBDA_SINGLES` (true) | `DLPNO_BRUECKNER_LAMBDA1` (true) |

## Result

1. **BCCD(T)_Λ2 was consistent from the start.** The Λ2 equations agree term by term, and the triples energy expressions
   are equivalent.
2. **BCCD(T)_Λ was not consistent, and now is.** `558f19470` solves the ordinary CCSD Λ1 equation with Brueckner orbitals.
   The canonical code also has the orbital-response terms that arise because orbital rotations, not T1, are the wave
   function parameters of BCCD. This branch adds them to the DLPNO code.
3. Without truncation, the triples corrections of both compiled codes now agree with a common reference solver to 1e-9 Eh,
   for both variants. No implementation error was found in the equations that either code solved before.

The added terms change the triples correction by 0.04-0.06 kcal/mol for stretched H2O, HF and HOOH, and by 0.5 kcal/mol for
N2 at 1.5 Å. They also change the DLPNO-BCCD dipole moments, because the density contains Λ1.

## How it was checked

* `check_equations.py`: both sets of equations, transcribed from the source code, against operator algebra in the full
  space of determinants, for random Hamiltonians with f_ov ≠ 0. The largest deviation is 2e-14.
* `check_codes.py`: the compiled codes against a NumPy reference solver that uses the verified equations. The solver can
  use conventional integrals, like the canonical code, or density fitting, like the DLPNO code, so that the
  density-fitting error cannot hide or imitate a discrepancy.
* Everything that should not change is bit-identical to `558f19470`: `dlpno-bccd(t)`, `dlpno-bccd(t)_l` without Λ1,
  `dlpno-ccsd(t)_l` and the DLPNO-CCSD density, for a water dimer with default cutoffs.
* `LOW_MEMORY_OVERLAP` does not change the energies. Neither does the number of threads, apart from 2e-9 Eh in the iterative
  (T) step, which was there before.
* The new test `dlpnobcc-2` covers both variants and the DLPNO-BCCD dipole moment. It fails with `558f19470`.

Amplitudes are related by λ1 = 2 L1 and λ2 = 4 L2 − 2 L2ᵀ (λ: DLPNO, L: cclambda, ᵀ: exchange of the virtual indices).
`triples.cc:1648-1656` inverts this before the triples step.

## Λ2 equations: consistent

"T" numbers are equations of Toth et al., JCTC 22, 7667. Lines refer to `cclambda/L2.cc` and to `ccsd_lambda.cc`. Each row
is also compared separately by `check_equations.py`, with deviations below 2e-15; the same holds for the Λ1 table below.
Line numbers of the DLPNO code are those of this branch.

| Contribution | Canonical | DLPNO |
|---|---|---|
| ⟨ij\|ab⟩ | `DL2` :67 | :1516 |
| W_mnij Λ2 | `WijmnL2` :74 | T87 :1557 |
| W_abef Λ2 | `WefabL2` :80 | T86a, T86b :1536, :1539 |
| F_ae Λ2 and G_ae ⟨ij\|ab⟩ | `FaeL2` :118, `GaeL2` :98 | T90 :1564-1581 |
| F_mi Λ2 and G_mi ⟨ij\|ab⟩ | `FmiL2` :123, `GmiL2` :103 | T91 :1686, :1690 |
| W_mbej Λ2 | `WmbejL2` :129 | T88a,b, T89a,b :1632, :1638, :1664, :1674 |
| Λ1 W_amef (absent in Λ2-only) | `WejabL2` :86 | T73 :1591 |
| Λ1 W_mnie (absent in Λ2-only) | `WijmbL2` :92 | T74 :1602 |
| Λ1 F_me (absent in Λ2-only) | `L1FL2` :135 | T75 :1614 |

The triples energies agree as well: `cctriples/EaT_RHF.cc:360-389, 727-775, 814` and `triples.cc:883, 916, 1027, 1081`.
Both contain the non-Brillouin term f_ia Λ2.

## Λ1 equations: consistent with the added terms

| Contribution | Canonical, `cclambda/L1.cc` | DLPNO, `ccsd_lambda.cc` |
|---|---|---|
| F_ia | :71 | :1199 |
| Λ1 F_ae, Λ1 F_mi | :156, :161 | T58c, T58b :1201, :1220 |
| Λ1 W_mbej | :166 | T58a :1215 |
| Λ2 W_abei | :254 | T67a, T70, T71 :1226, :1369, :1397 |
| Λ2 W_mbij | :346 | T67b, T69, T72 :1273, :1344, :1427 |
| G_ef W_amef | :403 | T68a :1298 |
| G_mn W_mnie | :516 | T68b :1313 |
| Orbital response (this branch only) | :622, `brueckner_L1.cc` | :1065, :1128, :1187, :1248, :1288, :1314 |

Both codes now solve ⟨0| (1+Λ) e^(−T2) ( [H, a†i] + [i†a, H] ) e^(T2) |0⟩ = 0. The first commutator gives the CCSD part, the
second the orbital response. In the DLPNO convention, the latter equals 2 M_ia of the canonical code. The equations are given
at `compute_brueckner_gamma()`. The implementation has three parts:

* `compute_brueckner_gamma()` forms the densities that the CCSD part does not need.
* `compute_L_ia()` contracts them, and the transposed densities of T68-T72, with the stored integral intermediates.
* `add_brueckner_delta_imae()` adds everything that is linear in λ1 to the intermediate of T57, once per calculation. These
  terms contain the linear terms of the T2 equations. Because the T2 equations are converged, their quadratic terms can be used
  instead, and `compute_brueckner_gamma()` provides them if 2 L_ij takes the place of λ_ij.

The terms are used only for converged Brueckner orbitals with `DLPNO_BRUECKNER_LAMBDA1 true`, so the initial
Hartree-Fock-orbital step of a Brueckner calculation still gives the ordinary DLPNO-CCSD(T)_Λ energy.

## Which Λ1 belongs to BCCD?

A Lagrange multiplier must reproduce derivatives of the energy. Dipole moment of HF (1.3 Å, cc-pVDZ, all electrons, a.u.):

| | μ_z |
|---|---|
| Finite-field derivative of E(BCCD) | −0.857887 |
| Λ1 from orbital rotations (canonical) | −0.857887 |
| CCSD Λ1 equation | −0.854608 |
| `properties('dlpno-bccd')`, `558f19470` | −0.854608 |
| `properties('dlpno-bccd')`, this branch | −0.857887 |

* The orbital-rotation Λ1 is the multiplier of the BCCD Lagrangian. This is the variant that Taube derives and calls
  BΛCCSD(T) (dissertation, Eq. 3-70a). Setting Λ1 = 0 is his ΛBCCD(T), i.e. BCCD(T)_Λ2.
* The Λ1 equation of `558f19470` defines a third method, CCSD(T)_Λ evaluated with Brueckner orbitals, but it is neither of
  the variants that Taube derives. The canonical code reproduces it with `a-ccsd(t)` on top of a BCCD `ref_wfn`. In the
  DLPNO code, it can no longer be selected.
* arXiv:2611.06600 presents only the Λ2 variant and leaves Λ1 to a future version, with reference to Taube. The change
  therefore does not affect the results that the paper describes.

## Numbers

E(T)_Λ in Eh, without truncation. In parentheses: deviation from the reference solver with the same kind of integrals. The
remaining difference between the two codes is the density-fitting error.

| Molecule | Code | Λ2 only | With Λ1 (default) |
|---|---|---|---|
| H2O, r = 1.6 Å, 6-31G** (`cc59`) | canonical | −0.0101851008 (3e-11) | −0.0103354517 (1e-10) |
| | DLPNO, this branch | −0.0101906397 (7e-11) | −0.0103408121 (1e-10) |
| | DLPNO, `558f19470` | the same | −0.0102839270 |
| HF, 1.8 Å, 6-31G** | canonical | −0.0073946310 (3e-12) | −0.0075775335 (5e-11) |
| | DLPNO, this branch | −0.0074238347 (5e-12) | −0.0076109862 (3e-11) |
| | DLPNO, `558f19470` | the same | −0.0075125182 |
| N2, 1.5 Å, 6-31G, all electrons | canonical | −0.0248998766 (2e-10) | −0.0267536320 (1e-9) |
| | DLPNO, this branch | −0.0249027601 (1e-10) | −0.0267572124 (3e-10) |
| | DLPNO, `558f19470` | the same | −0.0259503706 |
| HOOH, distorted, C1, 6-31G | canonical | −0.0086872502 (8e-12) | −0.0088220778 (1e-11) |
| | DLPNO, this branch | −0.0086893909 (3e-11) | −0.0088241820 (3e-11) |
| | DLPNO, `558f19470` | the same | −0.0087623654 |

What the two Λ1 equations change relative to Λ2 only, from the reference solver with density-fitted integrals:

| | CCSD-type Λ1 (Eh) | Orbital-rotation Λ1 (Eh) | Difference (kcal/mol) |
|---|---|---|---|
| H2O | −0.000093 | −0.000150 | 0.036 |
| HF | −0.000089 | −0.000187 | 0.062 |
| N2 | −0.001048 | −0.001854 | 0.506 |
| HOOH | −0.000073 | −0.000135 | 0.039 |

The CCSD-type equation recovers only 47-62 % of the Λ1 effect in these cases. Near equilibrium the difference is small: 0.006
(H2O), 0.013 (HF), 0.058 (N2) and 0.001 kcal/mol (O3), all in cc-pVDZ and from the reference solver.

### Truncated PNO spaces

Errors in Eh relative to the untruncated reference solver, 6-31G. "Λ1 part" is E(T)_Λ − E(T)_Λ2.

| System | Cutoffs | BCCD | B(T) | (T)_Λ2 | Λ1 part | Λ1 part, `558f19470` |
|---|---|---|---|---|---|---|
| Two water molecules, 4 Å apart (Λ1 part: −6.4e-5) | NORMAL | 9.9e-7 | 5.7e-6 | 5.6e-6 | −4.7e-7 (0.74 %) | −2.2e-7 (0.66 %) |
| | GLACIER | 1.7e-7 | 4.2e-6 | 4.2e-6 | 1.6e-7 (0.25 %) | |
| | GLACIER, triples cutoffs zero | 1.7e-7 | 1.6e-8 | 1.1e-8 | 2.3e-7 (0.36 %) | 1.1e-7 (0.32 %) |
| | the same, `T_CUT_PNO` = 1e-14 | 9.1e-8 | −1.9e-10 | 2.2e-10 | −4.9e-8 (0.08 %) | −9.4e-9 (0.03 %) |
| N2 (1.5 Å) next to a water molecule (Λ1 part: −1.92e-3) | NORMAL | 1.1e-5 | 5.8e-6 | 5.3e-6 | 3.3e-6 (0.17 %) | 2.1e-6 (0.19 %) |
| | GLACIER, triples cutoffs zero, `T_CUT_PNO` = 1e-14 | 6.1e-9 | −1.9e-8 | −1.7e-8 | −3.6e-9 (< 0.01 %) | −2.1e-9 (< 0.01 %) |

Percentages refer to the Λ1 part itself, in the last column to that of the CCSD-type equation. The added terms are thus about as
insensitive to truncation as the existing ones, and they converge to the untruncated limit.

Dropped pairs were tested with a chain of four water molecules (6-31G, 86 of 256 pairs dropped at NORMAL). Dipole component along
the chain in a.u., with the BCCD orbitals converged to 1e-4:

| | Orbital-rotation Λ1 | CCSD-type Λ1 |
|---|---|---|
| Untruncated reference solver | 3.12291 | 3.12916 |
| DLPNO, NORMAL | 3.12200 (this branch) | 3.12844 (`558f19470`) |
| DLPNO, VERY_TIGHT | 3.12259 (this branch) | |

### Cost

Six water molecules, cc-pVDZ, NORMAL, 4 threads: the added terms take about 0.6 s per Λ iteration, compared with 1.5 s for the
existing equations. This adds less than 10 % to the time of `properties('dlpno-bccd')`. The number of Λ iterations stays the
same to within one in all tests.

## Other observations

* **Same label, different quantities.** Both codes publish `A-BCCD(T) TOTAL ENERGY` for both variants, so the variable alone does
  not identify the method. The DLPNO output now states which Λ1 equation was solved.
* **`dlpno-bccd(t)_l` has had three meanings.** Until 2026-11-25 it was BCCD(T)_Λ2. Commit `a0b74d991` made the CCSD-type Λ1 the
  default, and with this branch it is BCCD(T)_Λ. Energies computed in between with the default options should be recomputed.
  DLPNO-BCCD dipole moments from any earlier build are affected, because the density had either no Λ1 or the CCSD-type one.
  arXiv:2611.06600v1 (4 November) is older than `a0b74d991`, v2 (15 December) is newer.
* **DLPNO Λ calculations abort if PNO integrals are on disk.** This happens with `WRITE_QIA_PNO` or `WRITE_QAB_PNO`, which are also
  switched on automatically when memory is short. `ccsd.cc:3067-3069` deletes the files before the Λ equations read them. It
  affects `dlpno-ccsd(t)_l` and DLPNO-CCSD properties too, was already present in `558f19470`, and is not fixed on this branch.
* **Correlation energies have different zeros.** `dlpno.cc:754` overwrites `SCF TOTAL ENERGY` with the energy of the Brueckner
  determinant, while the canonical code keeps the Hartree-Fock energy. For stretched H2O these differ by 8.3 mEh. Total
  energies are comparable, `... CORRELATION ENERGY` variables are not.
* **`PNO_CONVERGENCE` does not tighten the triples domains** (`T_CUT_DO_TRIPLES`, `T_CUT_MKN_TRIPLES`, ...). They dominate the
  remaining triples error at the tighter levels in the test above.
* **Naming in arXiv:2611.06600.** The text attributes the name "ΛBCCSD" to Taube; the dissertation uses BΛCCSD(T).

## Limits

* The absolute checks use closed-shell molecules with 2 to 12 atoms and double-zeta basis sets.
* The canonical branch also states that Taube's curve for hydrogen fluoride (Fig. 3-17) matches the CCSD-type Λ1 rather than
  Eq. 3-70a. That claim was not checked here.

## Reproducing

```
python check_equations.py     # NumPy only, about 1 s
python check_codes.py h2o     # also hf, n2, hooh, dipole, equilibrium (0.1 to 2 min each), pno, pno-n2 (several min)
```

`check_codes.py` needs a Psi4 build with both implementations: `b7bf19e90` cherry-picked onto this branch. The only conflicts
are in `bibliography.rst` and `proc_data.py`, where both sides are kept. The build used Libint 2.8.1, Libxc 7.0.0,
gau2grid 2.0.7 and Eigen 3.4. The clone needs Psi4's git tags, otherwise Psi4 refuses to start.
