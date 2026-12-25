import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dfocc]


def test_dfocc_large_arrays():
    """Run the C++ self-tests for arrays with more than 2^31 elements. They need only a few MB of memory."""
    psi4.core.test_dfocc_large_arrays()
