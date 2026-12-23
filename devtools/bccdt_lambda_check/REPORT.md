# BCCD(T)_Λ and BCCD(T)_Λ2: canonical vs. DLPNO

| | Canonical | DLPNO |
|---|---|---|
| Source | `TiborGY/psi4` @ `claude/epic-bohr-tc5rbb`, `b7bf19e90` | `andyj10224/psi4` @ `brueckner_lambda`, `558f19470` |
| Method | `energy('a-bccd(t)')` | `energy('dlpno-bccd(t)_l')` |
| Λ1 switch (default) | `CCLAMBDA BCCD_LAMBDA_SINGLES` (true) | `DLPNO_BRUECKNER_LAMBDA1` (true) |

## Result

1. **BCCD(T)_Λ2 is consistent.** The Λ2 equations agree term by term, the triples energy expressions are equivalent, and
   the triples corrections of the compiled codes agree with a common reference solver to 3e-10 Eh.
2. **BCCD(T)_Λ is not consistent.** The two codes solve different Λ1 equations. The DLPNO code solves the ordinary CCSD
   Λ1 equation with Brueckner orbitals. The canonical code adds the orbital-response terms that arise because orbital
   rotations, not T1, are the wave function parameters of BCCD. The DLPNO code has no counterpart of these terms.
3. No implementation error was found in either code. In every test, each one solves its own equations correctly, to 1e-9 Eh.

With the default options, the triples corrections therefore differ by 0.04-0.06 kcal/mol for stretched H2O, HF and HOOH,
and by 0.5 kcal/mol for N2 at 1.5 Å.

## How it was checked

* `check_equations.py`: both sets of equations, transcribed from the source code, against operator algebra in the full
  space of determinants, for random Hamiltonians with f_ov ≠ 0. The largest deviation is 2e-14.
* `check_codes.py`: the compiled codes against a NumPy reference solver that uses the verified equations. The solver can
  use conventional integrals, like the canonical code, or density fitting, like the DLPNO code, so that the
  density-fitting error cannot hide or imitate a discrepancy.
* Before that, `cc59` (canonical branch) and `dlpnobcc-1` (DLPNO branch) passed in the build that was used.

Amplitudes are related by λ1 = 2 L1 and λ2 = 4 L2 − 2 L2ᵀ (λ: DLPNO, L: cclambda, ᵀ: exchange of the virtual indices).
`triples.cc:1648-1656` inverts this before the triples step.

## Λ2 equations: consistent

"T" numbers are equations of Toth et al., JCTC 22, 7667. Lines refer to `cclambda/L2.cc` and to `ccsd_lambda.cc`. Each row
is also compared separately by `check_equations.py`, with deviations below 2e-15; the same holds for the Λ1 table below.

| Contribution | Canonical | DLPNO |
|---|---|---|
| ⟨ij\|ab⟩ | `DL2` :67 | :1369 |
| W_mnij Λ2 | `WijmnL2` :74 | T87 :1410 |
| W_abef Λ2 | `WefabL2` :80 | T86a, T86b :1389, :1392 |
| F_ae Λ2 and G_ae ⟨ij\|ab⟩ | `FaeL2` :118, `GaeL2` :98 | T90 :1417-1434 |
| F_mi Λ2 and G_mi ⟨ij\|ab⟩ | `FmiL2` :123, `GmiL2` :103 | T91 :1539, :1543 |
| W_mbej Λ2 | `WmbejL2` :129 | T88a,b, T89a,b :1485, :1491, :1517, :1527 |
| Λ1 W_amef (absent in Λ2-only) | `WejabL2` :86 | T73 :1444 |
| Λ1 W_mnie (absent in Λ2-only) | `WijmbL2` :92 | T74 :1455 |
| Λ1 F_me (absent in Λ2-only) | `L1FL2` :135 | T75 :1467 |

The triples energies agree as well: `cctriples/EaT_RHF.cc:360-389, 727-775, 814` and `triples.cc:883, 916, 1027, 1081`.
Both contain the non-Brillouin term f_ia Λ2.

## Λ1 equations: the CCSD part agrees, the orbital response is missing in DLPNO

| Contribution | Canonical, `cclambda/L1.cc` | DLPNO, `ccsd_lambda.cc` |
|---|---|---|
| F_ia | :71 | :1078 |
| Λ1 F_ae, Λ1 F_mi | :156, :161 | T58c, T58b :1080, :1099 |
| Λ1 W_mbej | :166 | T58a :1094 |
| Λ2 W_abei | :254 | T67a, T70, T71 :1105, :1222, :1250 |
| Λ2 W_mbij | :346 | T67b, T69, T72 :1131, :1197, :1280 |
| G_ef W_amef | :403 | T68a :1152 |
| G_mn W_mnie | :516 | T68b :1167 |
| **Orbital response, M_ia** | **:622, `brueckner_L1.cc`** | **none** |

The canonical code solves ⟨0| (1+Λ) e^(−T2) ( [H, a†i] + [i†a, H] ) e^(T2) |0⟩ = 0, and the DLPNO code only the first
commutator.

### The missing terms in DLPNO variables

To solve the same equation, `compute_L_ia()` would have to add m_ia = 2 M_ia. Written with chemists' integrals,
u = 2t − tᵀ, λ̄ = ½λ + λᵀ (T55), ρᴼᴼ (T53) and ρⱽⱽ (T54, summed over pairs), and summed over repeated indices:

```
m_ia = 2 f_ia - ρOO_mi f_ma - f_ie ρVV_ea
     + Γ_im^fe (me|fa) - Σ_im^ef (ma|fe) - Γ_mn^ae (mi|ne) + Σ_mn^ae (mn|ie)
     + ρVV_gf [ 2(ia|fg) - (ig|fa) ] - ρOO_nm [ 2(nm|ia) - (im|na) ]
     - λ_mn^ef (ie|gf) t_mn^ag + t_im^ef λ_kl^ef (ml|ka)
     + { 2P_im^ae - P_im^ea + [ 2(ia|nf) - (in|af) ] u_nm^fe - X_ie,ma - X_ma,ie } λ_m^e
     + ζ_ie f_ea - f_im ζ_ma

Γ_ij^ab = 2u_ij^ab + t_ij^ef λ_mn^ef t_mn^ab + w_ij^ab - 1/2 w_ij^ba + v_ij^ab + t_ik^cb λbar_kl^cd t_jl^da
          - P(ia,jb) [ u_ij^ae ρVV_eb + ρOO_mi u_mj^ab ]
v_ij^ab = u_ik^ac λ_jk^bc                    w_ij^ab = v_ik^ac u_jk^bc
Σ_ij^ab = t_ik^ac λ_jk^bc + t_ik^ca λ_jk^cb   ζ_ia    = u_im^ae λ_m^e
P_im^ae = (ia|me) + (ac|ed) t_im^cd + (ik|ml) t_kl^ae
X_ie,ma = u_in^ef (ma|nf) + u_in^fe (mn|af)
```

This holds for T1 = 0 and complete domains. `missing_lambda1_terms()` in `check_equations.py` contains it as code and
verifies it against the determinants (1e-15). The `orbital-lambda1` energies below are target values for an implementation.

## Which Λ1 belongs to BCCD?

A Lagrange multiplier must reproduce derivatives of the energy. Dipole moment of HF (1.3 Å, cc-pVDZ, all electrons, a.u.):

| | μ_z |
|---|---|
| Finite-field derivative of E(BCCD) | −0.857887 |
| Λ1 from orbital rotations (canonical) | −0.857887 |
| CCSD Λ1 equation | −0.854608 |
| `properties('dlpno-bccd')` | −0.854608 |

* The orbital-rotation Λ1 is the multiplier of the BCCD Lagrangian. This is the variant that Taube derives and calls
  BΛCCSD(T) (dissertation, Eq. 3-70a). Setting Λ1 = 0 is his ΛBCCD(T), i.e. BCCD(T)_Λ2.
* The DLPNO equation with Λ1 is a well-defined third method, CCSD(T)_Λ evaluated with Brueckner orbitals, but it is neither
  of Taube's variants. The canonical code reproduces it with `a-ccsd(t)` on top of a BCCD `ref_wfn`.
* arXiv:2611.06600 presents only the Λ2 variant and leaves Λ1 to a future version, with reference to Taube. The mismatch
  therefore does not affect the results that the paper describes.

## Numbers

E(T)_Λ in Eh. In parentheses: deviation from the reference solver with the same kind of integrals.

| Molecule | Code | Λ2 only | With Λ1, default options |
|---|---|---|---|
| H2O, r = 1.6 Å, 6-31G** (`cc59`) | canonical | −0.0101851008 (3e-11) | −0.0103354517 (1e-10) |
| | DLPNO | −0.0101906397 (7e-11) | −0.0102839270 (8e-11 from CCSD-type Λ1) |
| HF, 1.8 Å, 6-31G** | canonical | −0.0073946310 (3e-12) | −0.0075775335 (5e-11) |
| | DLPNO | −0.0074238347 (5e-12) | −0.0075125182 (4e-12 from CCSD-type Λ1) |
| N2, 1.5 Å, 6-31G, all electrons | canonical | −0.0248998766 (2e-10) | −0.0267536320 (1e-9) |
| | DLPNO | −0.0249027601 (1e-10) | −0.0259503706 (2e-10 from CCSD-type Λ1) |
| HOOH, distorted, C1, 6-31G | canonical | −0.0086872502 (8e-12) | −0.0088220778 (1e-11) |
| | DLPNO | −0.0086893909 (3e-11) | −0.0087623654 (4e-11 from CCSD-type Λ1) |

What the two Λ1 equations change relative to Λ2 only, from the reference solver with density-fitted integrals:

| | CCSD-type Λ1 (Eh) | Orbital-rotation Λ1 (Eh) | Difference (kcal/mol) |
|---|---|---|---|
| H2O | −0.000093 | −0.000150 | 0.036 |
| HF | −0.000089 | −0.000187 | 0.062 |
| N2 | −0.001048 | −0.001854 | 0.506 |
| HOOH | −0.000073 | −0.000135 | 0.039 |

The CCSD-type equation thus recovers 47-62 % of the Λ1 effect in these cases. Near equilibrium the difference is small: 0.006
(H2O), 0.013 (HF), 0.058 (N2) and 0.001 kcal/mol (O3), all in cc-pVDZ and from the reference solver.

**Truncated domains** (Λ2 only, two water molecules 4 Å apart, 6-31G; errors in Eh):

| `PNO_CONVERGENCE` | BCCD | B(T) | (T)_Λ2 |
|---|---|---|---|
| NORMAL | 1.0e-6 | 5.7e-6 | 5.6e-6 |
| GLACIER | 1.7e-7 | 4.2e-6 | 4.2e-6 |
| GLACIER, triples cutoffs zero | 1.7e-7 | 1.6e-8 | 1.1e-8 |
| the same, `T_CUT_PNO` = 1e-14 | 9.1e-8 | −1.9e-10 | 2.2e-10 |

The Λ2 energy converges to the untruncated limit, with the same error as the ordinary B(T).

## Other observations

* **Same label, different quantities.** Both codes publish `A-BCCD(T) TOTAL ENERGY` for every variant, so the same variable
  can hold any of three methods.
* **The meaning of `dlpno-bccd(t)_l` changed on 2026-11-25.** Until then it was always BCCD(T)_Λ2. Commit `a0b74d991` added Λ1
  and made it the default, so newer builds need `DLPNO_BRUECKNER_LAMBDA1 false` to give BCCD(T)_Λ2. arXiv:2611.06600v1 (4
  November) is older than this commit, v2 (15 December) is newer. Calculations added for v2 should be checked for this option.
* **DLPNO comments contradict the default.** `ccsd_lambda.cc:1599` and `triples.cc:1860` say that Λ1 is omitted for converged
  Brueckner orbitals, but `DLPNO_BRUECKNER_LAMBDA1` is true by default (`read_options.cc:2714`).
* **Correlation energies have different zeros.** `dlpno.cc:754` overwrites `SCF TOTAL ENERGY` with the energy of the Brueckner
  determinant, while the canonical code keeps the Hartree-Fock energy. For stretched H2O these differ by 8.3 mEh. Total
  energies are comparable, `... CORRELATION ENERGY` variables are not.
* **`PNO_CONVERGENCE` does not tighten the triples domains** (`T_CUT_DO_TRIPLES`, `T_CUT_MKN_TRIPLES`, ...). They dominate the
  remaining triples error at the tighter levels in the test above.
* **Naming in arXiv:2611.06600.** The text attributes the name "ΛBCCSD" to Taube; the dissertation uses BΛCCSD(T).

## Limits

* Closed-shell molecules with two to six atoms, in double-zeta basis sets.
* The disk-based and low-memory code paths of the DLPNO module were not exercised.
* The canonical branch also states that Taube's curve for hydrogen fluoride (Fig. 3-17) matches the CCSD-type Λ1 rather than Eq. 3-70a. That claim
  was not checked here.

## Reproducing

```
python check_equations.py     # NumPy only, about 1 s
python check_codes.py h2o     # also hf, n2, hooh, pno, dipole, equilibrium; 0.1 to 2 min each
```

`check_codes.py` needs a Psi4 build with both implementations: `b7bf19e90` cherry-picked onto `brueckner_lambda`. The only
conflicts are in `bibliography.rst` and `proc_data.py`, where both sides are kept. The build used Libint 2.8.1, Libxc 7.0.0,
gau2grid 2.0.7 and Eigen 3.4. The clone needs Psi4's git tags, otherwise Psi4 refuses to start.
