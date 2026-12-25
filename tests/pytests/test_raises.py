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
