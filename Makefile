include eemmg-lib/Makefile.inc
CC=gcc
F77=gfortran
FC=gfortran
test_SOURCES = virtualpions.f momenta_quad.f virt_pions/prog.f virt_pions/dotprod_QUAD.f virt_pions/tensor_redux_Bij_new_Re_Com_QUAD.f virt_pions/tensor_redux_Cij_new_Re_Com_G_QUAD.f virt_pions/tensor_redux_Dij_new_Re_Com_G_QUAD.f virt_pions/tensor_redux_Eij_new_Re_Com_G_QUAD_Pentabox.f virt_pions/QUADE0FunctionsG.f virt_pions/Pentabox_full_isrHelSum_temp.f virt_pions/cross_ISRHelSum_temp.f virt_pions/Pentabox_PIFSRHelSum_temp.f virt_pions/cross_FSRHelSum_temp.f  hard_soft_part/one_photon.f hard_soft_part/soft_integrals.f virt_pions/test_vFSR.f virt_pions/dotprod.f virt_pions/tensor_redux_Bij_new_Re_Com.f virt_pions/tensor_redux_Cij_new_Re_Com_G.f virt_pions/tensor_redux_Dij_new_Re_Com_G.f virt_pions/test_vFSRcr.f  hard_soft_part/ISRcurrent_no_mass_terms.f
test_OBJECTS := $(test_SOURCES:%.f=%.o)

# Change path to compile to $HOME/new_path

# Path to libqcdloop1.so and libpjfry.so
LIBDIR=/home/czyz/Current_workspace/Phokhara9.0/PH9.0/eemmg-lib
# Path to libeemmg5.so
LIBDIR1=/home/czyz/Current_workspace/Phokhara9.0/PH9.0/eemmg-lib
# Path to libeemmgisr.so
LIBDIR2=/home/czyz/Current_workspace/Phokhara9.0/PH9.0/eemmg-lib
# Path to lqcdloop1
LIBDIR3=/home/czyz/Current_workspace/Phokhara9.0/PH9.0/eemmg-lib
LIBDIR4=/home/czyz/Current_workspace/Phokhara9.0/PH9.0/eemmg-lib
# Path to fort 11 libraries
LIBDIR5=/home/czyz/Current_workspace/Phokhara9.0/PH9.0/eemmg-lib

# Link eemmg
LINK=-L$(LIBDIR1) -L$(LIBDIR2) -L$(LIBDIR) -L$(LIBDIR3) -L$(LIBDIR4) -L$(LIBDIR5) -leemmg5 -leemmgisr -lpjfry -lqcdloop1 -leemmgisrfsr -leemmgmix


# 
# Linking cernlib
LINKCERN=-L/usr/bin/cernlib -lkernlib -lmathlib -lpacklib

all: phokhara

test: testlxf
	./testlxf
run: 
	gcc -c ranlxd.c
	gcc -c ranlux_fort.c
	$(F77) -c testlxf.for
	$(F77) -c seed_prod.for

phokhara: ranlux_fort.o ranlxd.o phokhara_10.0.o $(OBJ) $(test_OBJECTS) $(LIBDIR)/libqcdloop1.so    
	LD_LIBRARY_PATH=$(LIBDIR) $(F77)  -o $@ $^ $(LINKCERN) $(LINK) 

testlxf: testlxf.o ranlux_fort.o ranlxd.o
	$(F77) -o $@ $^

seed_prod: seed_prod.o ranlux_fort.o ranlxd.o
	$(F77) -o $@ $^

clean:
	rm -f *.o phokhara seed_prod testlxf

