import pytest
import psi4


pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

def test_dft_grid_threaded_raise():
    dimer = psi4.geometry("""
      1 1
      K -4.067042 -1.894214 0.002270
    """)
    
    psi4.set_options({
        "dft_grid_name": "SG1",
        "dft_vv10_radial_points": 50,
        "dft_vv10_spherical_points": 194,
        "dft_nuclear_scheme": "treutler",
        "dft_radial_scheme": "EM",
        "basis": "def2-TZVPPD",
    })
    
    with pytest.raises(RuntimeError) as e:
        ene = psi4.energy("wB97M-V")

    assert "There is no SG-1 grid defined for the requested atomic number" in str(e.value)

def test_cc_uhf_raise1():
    psi4.geometry("""
    0 1
    O
    H 1 1.0
    H 1 1.0 2 104.5
    """)

    psi4.set_options({"reference": "uhf"})
    wfn = psi4.energy("scf/sto-3g", return_wfn=True)[1]
    psi4.set_options({"reference": "rhf"})
    with pytest.raises(psi4.ValidationError) as e:
        psi4.properties("ccsd/sto-3g", properties=['polarizability'], ref_wfn=wfn)

    assert "Non-RHF CC response properties are not implemented." in str(e.value)

def test_cc_uhf_raise2():
    psi4.geometry("""
    0 1
    O
    H 1 1.0
    H 1 1.0 2 104.5
    """)

    psi4.set_options({"reference": "uhf"})
    with pytest.raises(psi4.ValidationError) as e:
        psi4.properties("ccsd/sto-3g", properties=['polarizability'])

    assert "Non-RHF CC response properties are not implemented." in str(e.value)



@pytest.mark.parametrize("opts,method,snippet", [
    pytest.param({"incfock": True}, "scf", "Requires full Fock builds", id="incfock"),
    pytest.param({"scf_type": "dfdirj+cosx"}, "scf", "non-symmetric density matrices", id="seminumerical_k"),
    pytest.param({"reference": "cuhf", "charge": 1, "multiplicity": 2}, "scf",
                 "no orbital Hessian is implemented for a CUHF reference", id="cuhf"),
    pytest.param({}, "tpss", "meta-GGA exchange-correlation kernel", id="meta_gga"),
    pytest.param({}, "wb97x-v", "VV10 exchange-correlation kernel", id="vv10"),
    pytest.param({"reference": "uhf", "frac_start": 3, "frac_occ": [5], "frac_val": [0.5]},
                 "scf", "fractional occupation varies the occupation", id="frac"),
])
def test_soscf_raise(opts, method, snippet):
    """Second-order SCF needs an orbital Hessian and J/K for trial densities off the SCF's own
    density sequence. Where it cannot have them, refuse up front rather than die mid-run."""
    charge = opts.pop("charge", 0)
    multiplicity = opts.pop("multiplicity", 1)
    psi4.geometry(f"""
      {charge} {multiplicity}
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)
    psi4.set_options({"basis": "cc-pvdz", "soscf": True, **opts})

    with pytest.raises(psi4.ValidationError) as e:
        psi4.energy(method)
    assert snippet in str(e.value)

    # without the second-order request the same computation is fine
    psi4.set_options({"soscf": False})
    psi4.energy(method)


@pytest.mark.dct
@pytest.mark.parametrize("driver,opts", [
    pytest.param(psi4.energy, {"freeze_core": "true"}, id="str"),
    pytest.param(psi4.energy, {"freeze_core": True}, id="bool"),
    pytest.param(psi4.energy, {"freeze_core": -1}, id="shell"),
    pytest.param(psi4.energy, {"freeze_core": "policy", "freeze_core_policy": [0, 0, 0, 0, 1, 1, 1, 1]}, id="policy"),
    pytest.param(psi4.energy, {"num_frozen_docc": 1}, id="num"),
    pytest.param(psi4.energy, {"frozen_docc": [1, 0, 0, 0]}, id="irrep"),
    pytest.param(psi4.energy, {"freeze_core": True, "dct_type": "df"}, id="bool-df"),
    pytest.param(psi4.gradient, {"freeze_core": True}, id="bool-gradient"),
])
def test_dct_frozen_core_raise(driver, opts):
    """DCT has no frozen core. However one is requested, refuse rather than crash."""
    psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)
    psi4.set_options({"basis": "cc-pvdz", **opts})

    with pytest.raises(psi4.ValidationError) as e:
        driver("dct")
    assert "Frozen core is not available for DCT" in str(e.value)


@pytest.mark.dct
def test_dct_frozen_core_ref_wfn_raise():
    """The reference can bring a frozen core that the current options don't ask for."""
    psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)
    psi4.set_options({"basis": "cc-pvdz", "freeze_core": "true"})
    wfn = psi4.energy("scf", return_wfn=True)[1]
    psi4.set_options({"freeze_core": "false"})

    with pytest.raises(psi4.ValidationError) as e:
        psi4.energy("dct", ref_wfn=wfn)
    assert "Frozen core is not available for DCT" in str(e.value)


@pytest.mark.dct
def test_dct_no_core_to_freeze():
    """Helium has no core, so asking to freeze it leaves nothing for DCT to refuse."""
    psi4.geometry("""
      He
      He 1 3.2
    """)
    psi4.set_options({"basis": "6-31G**", "freeze_core": True})

    # ODC-12 reference from ctest dct1
    assert psi4.compare_values(-5.7749813965, psi4.energy("dct"), 6, "ODC-12 total energy")


def _water_wfn(method, **options):
    """The wavefunction of a method for water, to be passed on as `ref_wfn`. Doesn't leave options behind."""
    psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
      symmetry c1
    """)
    psi4.set_options({"basis": "6-31g", **options})
    wfn = psi4.energy(method, return_wfn=True)[1]
    psi4.core.clean_options()
    psi4.set_options({"basis": "6-31g"})
    return wfn


# Methods that take the energy and orbital energies of `ref_wfn` for those of HF, by function in proc.py
_needs_hf_ref_wfn = [
    pytest.param("mp2", {"qc_module": "dfmp2"}, id="dfmp2", marks=pytest.mark.dfmp2),
    pytest.param("mp3", {"mp_type": "df"}, id="dfocc-mp3", marks=pytest.mark.dfocc),
    pytest.param("ccsd(t)", {"cc_type": "df", "qc_module": "occ"}, id="dfocc-ccsd_t_", marks=pytest.mark.dfocc),
    pytest.param("mp3", {"mp_type": "conv", "scf_type": "pk"}, id="occ-mp3", marks=pytest.mark.occ),
    pytest.param("scs-mp2", {"scf_type": "pk"}, id="occ-scs-mp2", marks=pytest.mark.occ),
    pytest.param("mp4", {"scf_type": "pk"}, id="fnocc-mp4", marks=pytest.mark.fnocc),
    pytest.param("cepa(1)", {"scf_type": "pk"}, id="fnocc-cepa_1_", marks=pytest.mark.fnocc),
    pytest.param("ccsd", {"cc_type": "df", "scf_type": "disk_df", "df_ints_io": "save"}, id="fnocc-dfccsd",
                 marks=pytest.mark.fnocc),
    pytest.param("dlpno-mp2", {}, id="dlpno-mp2", marks=pytest.mark.dlpno),
    pytest.param("dlpno-ccsd", {}, id="dlpno-ccsd", marks=pytest.mark.dlpno),
    pytest.param("dlpno-ccsd(t)", {}, id="dlpno-ccsd_t_", marks=pytest.mark.dlpno),
]  # yapf: disable


@pytest.mark.parametrize("source,source_options", [
    pytest.param("mp2", {}, id="mp2"),
    pytest.param("omp2", {}, id="omp2"),
    pytest.param("pbe0", {"reference": "rks"}, id="pbe0"),
])
@pytest.mark.parametrize("method,options", _needs_hf_ref_wfn)
def test_ref_wfn_raise(method, options, source, source_options):
    """These would count correlation twice, or use KS orbital energies as if they were those of HF."""
    from psi4.driver.p4util import prepare_options_for_set_options

    wfn = _water_wfn(source, **source_options)
    # Without convergence criteria, energy() sets some and leaves them behind after any error
    psi4.set_options({"e_convergence": 1.0e-6, "d_convergence": 1.0e-6, **options})
    before = prepare_options_for_set_options()
    with pytest.raises(psi4.ValidationError, match="Hartree-Fock"):
        psi4.energy(method, ref_wfn=wfn)
    assert prepare_options_for_set_options() == before


@pytest.mark.parametrize("method,options", _needs_hf_ref_wfn)
def test_ref_wfn_hf(method, options):
    """A HF wavefunction only saves the SCF."""
    wfn = _water_wfn("scf", **{k: v for k, v in options.items() if k in ["scf_type", "df_ints_io"]})
    psi4.set_options({"e_convergence": 1.0e-8, **options})
    energy = psi4.energy(method, ref_wfn=wfn)
    assert psi4.compare_values(psi4.energy(method), energy, 6, method)


@pytest.mark.parametrize("driver,method,options", [
    pytest.param(psi4.gradient, "mp2", {}, id="dfmp2-gradient", marks=pytest.mark.dfmp2),
    pytest.param(psi4.gradient, "mp3", {"mp_type": "df"}, id="dfocc-gradient", marks=pytest.mark.dfocc),
    pytest.param(psi4.gradient, "mp3", {"mp_type": "conv", "scf_type": "pk"}, id="occ-gradient", marks=pytest.mark.occ),
    pytest.param(psi4.properties, "mp2", {}, id="dfmp2-properties", marks=pytest.mark.dfmp2),
])  # yapf: disable
def test_ref_wfn_derivative_raise(driver, method, options):
    wfn = _water_wfn("mp2")
    psi4.set_options(options)
    with pytest.raises(psi4.ValidationError, match="Hartree-Fock"):
        driver(method, ref_wfn=wfn)


@pytest.mark.cc
def test_ref_wfn_cc():
    """This module recomputes the reference energy, so any wavefunction with HF orbitals will do."""
    wfn = _water_wfn("mp2", scf_type="pk")
    psi4.set_options({"scf_type": "pk"})
    energy = psi4.energy("ccsd", ref_wfn=wfn)
    assert psi4.compare_values(psi4.energy("ccsd"), energy, 6, "CCSD with an MP2 wavefunction")
    with pytest.raises(psi4.ValidationError, match="DFT"):
        psi4.energy("ccsd", ref_wfn=_water_wfn("pbe0", reference="rks"))


@pytest.mark.dfmp2
def test_ref_wfn_mp2_dft_orbitals():
    """With a KS reference, MP2 is supposed to use KS orbitals. The message has to say so."""
    wfn = _water_wfn("pbe0", reference="rks")
    with pytest.raises(psi4.ValidationError, match="set reference to RKS"):
        psi4.energy("mp2", ref_wfn=wfn)

    psi4.set_options({"reference": "rks"})
    energy = psi4.energy("mp2", ref_wfn=wfn)
    assert psi4.compare_values(psi4.energy("mp2", dft_functional="pbe0"), energy, 6, "MP2 with PBE0 orbitals")


@pytest.mark.dfocc
def test_ref_wfn_orbital_optimization():
    """Any orbitals are fine as a starting point."""
    wfn = _water_wfn("mp3", mp_type="df", scf_type="pk")
    psi4.set_options({"scf_type": "pk"})
    energy = psi4.energy("omp2", ref_wfn=wfn)
    assert psi4.compare_values(psi4.energy("omp2"), energy, 6, "OMP2 from an MP3 wavefunction")


@pytest.mark.dfmp2
@pytest.mark.sapt
def test_ref_wfn_sapt():
    """SAPT returns the HF wavefunction of the dimer."""
    psi4.geometry("""
      He 0 0 0
      --
      He 0 0 3
      symmetry c1
    """)
    psi4.set_options({"basis": "6-31g"})
    energy = psi4.energy("mp2", ref_wfn=psi4.energy("sapt0", return_wfn=True)[1])
    assert psi4.compare_values(psi4.energy("mp2"), energy, 6, "MP2 with a SAPT wavefunction")


def test_ref_wfn_file_or_handmade():
    """A file keeps the origin of a wavefunction. Without an origin, there's nothing to object to."""
    from psi4.driver.procrouting.proc_util import check_hf_ref_wfn as check

    check("mp3", psi4.core.Wavefunction.from_file(_water_wfn("scf").to_file()))
    check("mp3", psi4.core.Wavefunction.build(psi4.core.get_active_molecule(), "6-31g"))
    for method, options in [("mp2", {}), ("pbe0", {"reference": "rks"})]:
        with pytest.raises(psi4.ValidationError, match="Hartree-Fock"):
            check("mp3", psi4.core.Wavefunction.from_file(_water_wfn(method, **options).to_file()))
