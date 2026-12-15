# Absolute path of the directory holding this Makefile (with trailing slash).
# Must be evaluated before any include, so it does not depend on where the
# code is installed.
ROOT_DIR := $(dir $(realpath $(lastword $(MAKEFILE_LIST))))

include $(ROOT_DIR)eemmg-lib/Makefile.inc
CC=gcc
F77=gfortran
FC=gfortran
test_SOURCES = virtualpions.f fpi_rmcl2.f momenta_quad.f virt_pions/prog.f virt_pions/dotprod_QUAD.f virt_pions/tensor_redux_Bij_new_Re_Com_QUAD.f virt_pions/tensor_redux_Cij_new_Re_Com_G_QUAD.f virt_pions/tensor_redux_Dij_new_Re_Com_G_QUAD.f virt_pions/tensor_redux_Eij_new_Re_Com_G_QUAD_Pentabox.f virt_pions/QUADE0FunctionsG.f virt_pions/Pentabox_full_isrHelSum_temp.f virt_pions/cross_ISRHelSum_temp.f virt_pions/Pentabox_PIFSRHelSum_temp.f virt_pions/cross_FSRHelSum_temp.f  hard_soft_part/one_photon.f hard_soft_part/soft_integrals.f virt_pions/test_vFSR.f virt_pions/dotprod.f virt_pions/tensor_redux_Bij_new_Re_Com.f virt_pions/tensor_redux_Cij_new_Re_Com_G.f virt_pions/tensor_redux_Dij_new_Re_Com_G.f virt_pions/test_vFSRcr.f  hard_soft_part/ISRcurrent_no_mass_terms.f
test_OBJECTS := $(test_SOURCES:%.f=%.o)

# All libraries are looked up relative to ROOT_DIR, so the code compiles
# wherever it is cloned. Override on the command line if needed,
# e.g. make phokhara LIBDIR=/other/eemmg-lib

# Path to libqcdloop1.so and libpjfry.so
LIBDIR=$(ROOT_DIR)eemmg-lib
# Path to libeemmg5.so
LIBDIR1=$(LIBDIR)
# Path to libeemmgisr.so
LIBDIR2=$(LIBDIR)
# Path to lqcdloop1
LIBDIR3=$(LIBDIR)
LIBDIR4=$(LIBDIR)
# Path to fort 11 libraries
LIBDIR5=$(LIBDIR)

# Link eemmg
LINK=-L$(LIBDIR1) -L$(LIBDIR2) -L$(LIBDIR) -L$(LIBDIR3) -L$(LIBDIR4) -L$(LIBDIR5) -leemmg5 -leemmgisr -lpjfry -lqcdloop1 -leemmgisrfsr -leemmgmix
# Embed the library paths in the executable, so LD_LIBRARY_PATH is not needed
RPATH=-Wl,-rpath,$(LIBDIR1) -Wl,-rpath,$(LIBDIR2) -Wl,-rpath,$(LIBDIR) -Wl,-rpath,$(LIBDIR3) -Wl,-rpath,$(LIBDIR4) -Wl,-rpath,$(LIBDIR5)

#
# Linking cernlib (static archives shipped in eemmg-lib/cernlib).
# PHOKHARA uses DGAMMF from mathlib, which needs packlib and kernlib;
# static libraries must be listed in this order.
CERNDIR=$(LIBDIR)/cernlib
LINKCERN=-L$(CERNDIR) -lmathlib -lpacklib -lkernlib

all: $(if $(RMCL2),phokhara_$(RMCL2),phokhara)

# GNU make has no built-in rule for .for files
%.o: %.for
	$(F77) -c $< -o $@

# make test: random number generator check, then the PHOKHARA test suite
# make testrng: only the random number generator check
# make testsuite: only the test suite (test/testscript on this build)
# Declared phony, because the directory test/ would otherwise make the
# target "test" look up to date.
.PHONY: all test testrng testsuite clean rmcl2
test: testrng testsuite
testrng: testlxf
	./testlxf
# The library directories go first in LD_LIBRARY_PATH: the paths embedded in
# the executable (RUNPATH) come after LD_LIBRARY_PATH, so another copy of the
# eemmg libraries listed there would otherwise be tested instead of these.
testsuite: phokhara
	LD_LIBRARY_PATH=$(LIBDIR1):$(LIBDIR2):$(LIBDIR):$(LIBDIR3):$(LIBDIR4):$(LIBDIR5)$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH} \
	$(ROOT_DIR)test/testscript $(ROOT_DIR)phokhara
run:
	gcc -c ranlxd.c
	gcc -c ranlux_fort.c
	$(F77) -c testlxf.for
	$(F77) -c seed_prod.for

# RadioMonteCarLow 2 (Strong2020) cuts, rmcl2_cuts.F. The scenario is chosen
# at compile time; every scenario gets its own object and executable:
#   make                   phokhara           (no RMCL2 cut: plain PHOKHARA)
#   make RMCL2=KLOE-SA     phokhara_KLOE-SA   (one of RMCL2_SCENARIOS)
#   make rmcl2             all five
RMCL2_SCENARIOS = CMD KLOE-SA KLOE-LA B BES3
rmcl2_id_none    = 0
rmcl2_id_CMD     = 1
rmcl2_id_KLOE-SA = 2
rmcl2_id_KLOE-LA = 3
rmcl2_id_B       = 4
rmcl2_id_BES3    = 5
ifneq ($(RMCL2),)
ifeq ($(filter $(RMCL2),$(RMCL2_SCENARIOS)),)
$(error unknown RMCL2 scenario '$(RMCL2)': use one of $(RMCL2_SCENARIOS))
endif
endif

RMCL2_OBJECTS = $(patsubst %,rmcl2_cuts_%.o,none $(RMCL2_SCENARIOS))
RMCL2_EXES    = $(addprefix phokhara_,$(RMCL2_SCENARIOS))

$(RMCL2_OBJECTS): rmcl2_cuts_%.o: rmcl2_cuts.F phokhara_10.0.inc
	$(F77) $(FFLAGS) -DRMCL2_SCENARIO=$(rmcl2_id_$*) -c $< -o $@

PHOKHARA_OBJECTS = ranlux_fort.o ranlxd.o phokhara_10.0.o $(OBJ) $(test_OBJECTS)

phokhara: $(PHOKHARA_OBJECTS) rmcl2_cuts_none.o $(LIBDIR)/libqcdloop1.so
	$(F77) -o $@ $^ $(RPATH) $(LINKCERN) $(LINK)

$(RMCL2_EXES): phokhara_%: $(PHOKHARA_OBJECTS) rmcl2_cuts_%.o $(LIBDIR)/libqcdloop1.so
	$(F77) -o $@ $^ $(RPATH) $(LINKCERN) $(LINK)

rmcl2: $(RMCL2_EXES)

testlxf: testlxf.o ranlux_fort.o ranlxd.o
	$(F77) -o $@ $^

seed_prod: seed_prod.o ranlux_fort.o ranlxd.o
	$(F77) -o $@ $^

clean:
	rm -f *.o phokhara $(RMCL2_EXES) seed_prod testlxf

