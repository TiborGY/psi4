"""
At the start, dfocc compares the memory that a calculation needs with the memory setting. If the setting is too small,
it must stop and name the right amount. With this amount, the calculation must run.
"""

import re

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dfocc, pytest.mark.df]

_molecules = {
    "Ne6": "Ne 0 0 0\nNe 0 0 3\nNe 0 0 6\nNe 0 0 9\nNe 0 0 12\nNe 0 0 15",
    "Ne4": "Ne 0 0 0\nNe 0 0 3\nNe 0 0 6\nNe 0 0 9",
    "Ne2": "Ne 0 0 0\nNe 0 0 3",
    "H2O": "O\nH 1 0.958\nH 1 0.958 2 104.4776",
    "NH2": "0 2\nN\nH 1 1.02\nH 1 1.02 2 103.0",
}
_dz = {"basis": "cc-pvdz", "freeze_core": False}  # the amplitudes need most
_cd = {**_dz, "scf_type": "cd", "mp2_type": "cd", "mp_type": "cd", "cc_type": "cd"}
_tz = {"basis": "cc-pvtz", "freeze_core": True}  # the integrals need most
_ne2 = {"basis": "cc-pvtz", "freeze_core": False}  # the term with (ab|cd) needs most
_no_diis = {**_dz, "do_diis": False}
_high_mem = {"ppl_type": "high_mem"}
_ekt = {**_dz, "ekt_ip": True}  # like a gradient, but without its last step


def _scf(molecule, reference, options):
    psi4.geometry(_molecules[molecule] + "\nsymmetry c1")
    psi4.set_options({
        "reference": reference,
        "scf_type": "disk_df",
        "df_ints_io": "save",
        "mp2_type": "df",
        "mp_type": "df",
        "cc_type": "df",
        "qc_module": "occ",
        **options
    })
    return psi4.energy("scf", return_wfn=True)[1]


def _needed(method, ref_wfn, driver=psi4.energy):
    """Memory (MiB) that the calculation names when it stops"""
    psi4.core.set_memory_bytes(1_000_000)  # has no lower limit, unlike psi4.set_memory
    with pytest.raises(RuntimeError, match="NOT enough memory") as error:
        driver(method, ref_wfn=ref_wfn)
    return int(re.search(r"Set the memory to at least (\d+) MiB", str(error.value))[1])


# The reference values are the largest amounts of memory in use (MiB), measured by counting all allocations except for
# the buffers of the integral library
@pytest.mark.parametrize("molecule, reference, method, options, measured", [
    pytest.param("Ne6", "rhf", "mp2", _dz, 60.9, id="rhf-mp2"),
    pytest.param("Ne4", "rhf", "mp3", _dz, 20.4, id="rhf-mp3"),
    pytest.param("Ne4", "rhf", "remp2", _dz, 24.4, id="rhf-remp2"),
    pytest.param("Ne4", "rhf", "ccd", _dz, 16.9, id="rhf-ccd"),
    pytest.param("Ne4", "rhf", "ccsd", _dz, 18.1, id="rhf-ccsd"),
    pytest.param("Ne4", "rhf", "a-ccsd(t)", _dz, 22.7, id="rhf-a-ccsd_t"),
    pytest.param("Ne4", "rhf", "omp2", _dz, 16.6, id="rhf-omp2"),
    pytest.param("Ne4", "rhf", "omp2.5", _dz, 22.5, id="rhf-omp2.5"),
    pytest.param("Ne4", "rhf", "omp3", _dz, 22.5, id="rhf-omp3"),
    pytest.param("Ne4", "rhf", "olccd", _dz, 20.8, id="rhf-olccd"),
    pytest.param("Ne4", "rhf", "oremp2", _dz, 24.7, id="rhf-oremp2"),
    pytest.param("Ne4", "rhf", "occd", _dz, 23.9, id="rhf-occd"),
    pytest.param("Ne6", "uhf", "mp2", _dz, 41.4, id="uhf-mp2"),
    pytest.param("Ne6", "uhf", "ccd", _dz, 138.0, id="uhf-ccd"),
    pytest.param("Ne4", "uhf", "mp3", _dz, 24.8, id="uhf-mp3"),
    pytest.param("Ne4", "uhf", "lccd", _dz, 30.3, id="uhf-lccd"),
    pytest.param("Ne4", "uhf", "remp2", _dz, 30.3, id="uhf-remp2"),
    pytest.param("Ne4", "uhf", "ccsd", _dz, 30.3, id="uhf-ccsd"),
    pytest.param("Ne4", "uhf", "ccsd(t)", _dz, 39.6, id="uhf-ccsd_t"),
    pytest.param("Ne4", "uhf", "a-ccsd(t)", _dz, 52.7, id="uhf-a-ccsd_t"),
    pytest.param("Ne4", "uhf", "omp2", _dz, 18.6, id="uhf-omp2"),
    pytest.param("Ne4", "uhf", "omp2.5", _dz, 30.3, id="uhf-omp2.5"),
    pytest.param("Ne4", "uhf", "omp3", _dz, 30.3, id="uhf-omp3"),
    pytest.param("Ne4", "uhf", "olccd", _dz, 25.5, id="uhf-olccd"),
    pytest.param("Ne4", "uhf", "oremp2", _dz, 29.5, id="uhf-oremp2"),
    pytest.param("Ne4", "uhf", "occd", _dz, 30.3, id="uhf-occd"),
    pytest.param("Ne4", "uhf", "lccd", _no_diis, 26.6, id="uhf-lccd-no-diis"),
    pytest.param("Ne4", "uhf", "ccsd", _no_diis, 28.9, id="uhf-ccsd-no-diis"),
    pytest.param("Ne4", "uhf", "occd", _no_diis, 29.5, id="uhf-occd-no-diis"),
    pytest.param("Ne4", "rhf", "mp2", _cd, 13.6, id="cd-rhf-mp2"),
    pytest.param("Ne4", "rhf", "ccsd", _cd, 18.7, id="cd-rhf-ccsd"),
    pytest.param("Ne4", "rhf", "omp2", _cd, 16.6, id="cd-rhf-omp2"),
    pytest.param("Ne4", "rhf", "omp2.5", _cd, 22.5, id="cd-rhf-omp2.5"),
    pytest.param("Ne4", "rhf", "omp3", _cd, 22.5, id="cd-rhf-omp3"),
    pytest.param("Ne4", "rhf", "olccd", _cd, 21.7, id="cd-rhf-olccd"),
    pytest.param("Ne4", "rhf", "oremp2", _cd, 25.7, id="cd-rhf-oremp2"),
    pytest.param("NH2", "uhf", "ccsd", {**_cd, **_tz}, 31.3, id="cd-uhf-ccsd-ladder"),
    pytest.param("H2O", "rhf", "mp2", _tz, 8.2, id="rhf-mp2-integrals"),
    pytest.param("H2O", "rhf", "ccsd", _tz, 10.4, id="rhf-ccsd-integrals"),
    pytest.param("H2O", "rhf", "omp2", _tz, 10.8, id="rhf-omp2-integrals"),
    pytest.param("H2O", "rhf", "a-ccsd(t)", _tz, 14.8, id="rhf-a-ccsd_t-ladder"),
    pytest.param("Ne2", "rhf", "mp3", _ne2, 13.4, id="rhf-mp3-ladder"),
    pytest.param("Ne2", "rhf", "remp2", _ne2, 15.3, id="rhf-remp2-ladder"),
    pytest.param("H2O", "rhf", "ccd", {**_tz, **_high_mem}, 18.3, id="rhf-ccd-high-mem"),
    pytest.param("H2O", "rhf", "ccsd", {**_tz, **_high_mem}, 18.6, id="rhf-ccsd-high-mem"),
    pytest.param("Ne4", "rhf", "ccsd", {**_dz, **_high_mem}, 24.1, id="rhf-ccsd-high-mem-small-basis"),
    pytest.param("NH2", "uhf", "mp3", _tz, 12.5, id="uhf-mp3-ladder"),
    pytest.param("NH2", "uhf", "ccsd", _tz, 17.1, id="uhf-ccsd-ladder"),
    pytest.param("NH2", "uhf", "omp3", _tz, 13.2, id="uhf-omp3-ladder"),
    pytest.param("NH2", "uhf", "a-ccsd(t)", _tz, 21.2, id="uhf-a-ccsd_t-tz"),
    pytest.param("NH2", "uhf", "occd(t)", _tz, 16.8, id="uhf-occd_t"),
    pytest.param("Ne4", "rhf", "mp2", _ekt, 16.6, id="rhf-mp2-ekt"),
    pytest.param("Ne4", "uhf", "ccsd(t)", _ekt, 68.5, id="uhf-ccsd_t-ekt"),
])  # yapf: disable
def test_dfocc_memory(molecule, reference, method, options, measured):
    needed = _needed(method, _scf(molecule, reference, options))
    assert 0.97 * measured < needed < 1.1 * measured + 1


@pytest.mark.parametrize("molecule, reference, method, options, measured", [
    pytest.param("Ne4", "rhf", "mp2", _dz, 21.5, id="rhf-mp2"),
    pytest.param("Ne4", "rhf", "ccd", _dz, 23.9, id="rhf-ccd"),
    pytest.param("Ne4", "rhf", "ccsd", _dz, 24.9, id="rhf-ccsd"),
    pytest.param("Ne4", "rhf", "ccsd(t)", _dz, 27.2, id="rhf-ccsd_t"),
    pytest.param("Ne4", "rhf", "omp2", _dz, 21.5, id="rhf-omp2"),
    pytest.param("NH2", "uhf", "ccsd", _tz, 20.7, id="uhf-ccsd"),
    pytest.param("Ne4", "uhf", "ccsd(t)", _dz, 68.5, id="uhf-ccsd_t"),
])  # yapf: disable
def test_dfocc_memory_gradient(molecule, reference, method, options, measured):
    needed = _needed(method, _scf(molecule, reference, options), psi4.gradient)
    assert 0.97 * measured < needed < 1.1 * measured + 1


@pytest.mark.parametrize("molecule, reference, method, options, driver", [
    pytest.param("H2O", "rhf", "omp2", _tz, psi4.energy, id="rhf-omp2"),
    pytest.param("H2O", "rhf", "occd", _tz, psi4.energy, id="rhf-occd"),
    pytest.param("NH2", "uhf", "omp3", _tz, psi4.energy, id="uhf-omp3"),
    pytest.param("NH2", "uhf", "occd(t)", _tz, psi4.energy, id="uhf-occd_t"),
    pytest.param("H2O", "rhf", "ccsd(t)", _tz, psi4.energy, id="rhf-ccsd_t"),
    pytest.param("NH2", "uhf", "ccsd", _tz, psi4.energy, id="uhf-ccsd"),
    pytest.param("H2O", "rhf", "ccd", _tz, psi4.gradient, id="rhf-ccd-gradient"),
    pytest.param("NH2", "uhf", "mp2", _tz, psi4.gradient, id="uhf-mp2-gradient"),
])
def test_dfocc_memory_exact(molecule, reference, method, options, driver):
    ref_wfn = _scf(molecule, reference, {**options, "e_convergence": 8, "r_convergence": 6})
    ample = driver(method, ref_wfn=ref_wfn)
    needed = _needed(method, ref_wfn, driver)

    psi4.core.set_memory_bytes((needed - 1) * 1024**2)
    with pytest.raises(RuntimeError, match=f"at least {needed} MiB"):
        driver(method, ref_wfn=ref_wfn)

    psi4.core.set_memory_bytes(needed * 1024**2)
    assert compare_values(ample, driver(method, ref_wfn=ref_wfn), 8, f"{method} with exactly the named memory")


@pytest.mark.parametrize("molecule, method, options, measured", [
    pytest.param("Ne4", "ccd", _dz, 21.0, id="ccd"),
    pytest.param("Ne4", "ccsd", _dz, 22.3, id="ccsd"),
    pytest.param("Ne2", "ccd", _ne2, 13.5, id="ccd-ladder"),
    pytest.param("Ne2", "ccsd", _ne2, 18.0, id="ccsd-ladder"),
])  # yapf: disable
def test_dfocc_memory_t2_on_disk(molecule, method, options, measured, tmp_path):
    """T2 stays in memory if the memory suffices, otherwise it is stored on disk"""

    def run(memory):
        psi4.core.set_memory_bytes(memory * 1024**2)
        psi4.core.set_output_file(str(tmp_path / f"{memory}.out"), False)
        energy = psi4.energy(method, ref_wfn=ref_wfn)
        psi4.core.set_output_file(str(tmp_path / "other.out"), False)
        output = (tmp_path / f"{memory}.out").read_text()
        in_core = re.search(r"Memory to keep T2 amplitudes in core +: +([\d.]+) MiB", output)
        assert bool(in_core) == ("T2 amplitudes will be stored on the disk" in output)
        return energy, in_core and float(in_core[1])

    ref_wfn = _scf(molecule, "rhf", {**options, "ppl_type": "low_mem", "e_convergence": 8, "r_convergence": 6})
    on_disk, in_core = run(_needed(method, ref_wfn))
    assert 0.97 * measured < in_core < 1.1 * measured + 1
    assert run(int(in_core))[1] == in_core
    kept, none = run(int(in_core) + 1)
    assert none is None
    assert compare_values(kept, on_disk, 7, f"{method} with T2 on disk")
