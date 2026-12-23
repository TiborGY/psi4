# C++ unit test for the DPD cache setup of the cc modules.
#
# The executable is built inside the psi4-core ExternalProject, so registration
# has to happen here, in the superbuild. See tests/libpsio/CMakeLists.txt for
# this and for why the test is labeled both "smoketests" and "quicktests".
ExternalProject_Get_Property(psi4-core BINARY_DIR)

add_test(NAME cc-cachelist
         COMMAND ${BINARY_DIR}/src/psi4/cc/test/cachelist_test.x${CMAKE_EXECUTABLE_SUFFIX}
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(cc-cachelist PROPERTIES LABELS "psi;quicktests;smoketests;cc")
