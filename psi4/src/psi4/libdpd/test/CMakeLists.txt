# Standalone regression test for the four-index sorts in libdpd. Links the libdpd/
# libiwl/libpsio/libpsi4util/liboptions/libciomr static archives plus a stubs TU
# (test/stubs.cc) that supplies the runtime globals normally provided by core.cc
# and stands in for the functions that the rest of libdpd takes from libqt and
# libmints. This keeps the test self-contained without pulling the full
# libmints/Libint closure.
#
# Only the executable is defined here. See ctest registration in `tests/libdpd/`
# (an add_test() in this scope would not register at all: psi4-core is a separate
# ExternalProject that never calls enable_testing()).
add_executable(buf4_sort_test.x buf4_sort_test.cc stubs.cc)
target_link_libraries(buf4_sort_test.x PRIVATE dpd iwl psio psi4util options ciomr)
