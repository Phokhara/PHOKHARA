# Absolute path of the directory holding this Makefile (with trailing slash).
# Must be evaluated before any include, so it does not depend on where the
# code is installed.
ROOT_DIR := $(dir $(realpath $(lastword $(MAKEFILE_LIST))))

include $(ROOT_DIR)eemmg-lib/Makefile.inc
CC=gcc
F77=gfortran
FC=gfortran
test_SOURCES = virtualpions.f momenta_quad.f virt_pions/prog.f virt_pions/dotprod_QUAD.f virt_pions/tensor_redux_Bij_new_Re_Com_QUAD.f virt_pions/tensor_redux_Cij_new_Re_Com_G_QUAD.f virt_pions/tensor_redux_Dij_new_Re_Com_G_QUAD.f virt_pions/tensor_redux_Eij_new_Re_Com_G_QUAD_Pentabox.f virt_pions/QUADE0FunctionsG.f virt_pions/Pentabox_full_isrHelSum_temp.f virt_pions/cross_ISRHelSum_temp.f virt_pions/Pentabox_PIFSRHelSum_temp.f virt_pions/cross_FSRHelSum_temp.f  hard_soft_part/one_photon.f hard_soft_part/soft_integrals.f virt_pions/test_vFSR.f virt_pions/dotprod.f virt_pions/tensor_redux_Bij_new_Re_Com.f virt_pions/tensor_redux_Cij_new_Re_Com_G.f virt_pions/tensor_redux_Dij_new_Re_Com_G.f virt_pions/test_vFSRcr.f  hard_soft_part/ISRcurrent_no_mass_terms.f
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

all: phokhara

# GNU make has no built-in rule for .for files
%.o: %.for
	$(F77) -c $< -o $@

test: testlxf
	./testlxf
run: 
	gcc -c ranlxd.c
	gcc -c ranlux_fort.c
	$(F77) -c testlxf.for
	$(F77) -c seed_prod.for

phokhara: ranlux_fort.o ranlxd.o phokhara_10.0.o $(OBJ) $(test_OBJECTS) $(LIBDIR)/libqcdloop1.so    
	$(F77) -o $@ $^ $(RPATH) $(LINKCERN) $(LINK)

testlxf: testlxf.o ranlux_fort.o ranlxd.o
	$(F77) -o $@ $^

seed_prod: seed_prod.o ranlux_fort.o ranlxd.o
	$(F77) -o $@ $^

clean:
	rm -f *.o phokhara seed_prod testlxf

