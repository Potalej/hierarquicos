FC = gfortran
FFLAGS = -O3 -march=native -fopenmp
# FFLAGS = -O0 -march=native -fopenmp -fsanitize=address

ROOT_DIR = ../..
FORTRAN_DIR = $(ROOT_DIR)/fortran

# libs
FILES_IV := $(shell cat $(ROOT_DIR)/initial_values/module.txt)
SOURCES_IV := $(addprefix $(ROOT_DIR)/initial_values/, $(FILES_IV))
FORCES_LIB = $(FORTRAN_DIR)/direct_forces.f90
SRC = ${FORTRAN_DIR}/octree_default.f90 ../test_forces.f90 ${FORCES_LIB} $(SOURCES_IV)

only_time_new:
	mkdir -p build
	$(FC) -Jbuild $(FFLAGS) $(SRC) brucutuvi_forces_only_time_new.f90 -o brucutuvi_forces_only_time_new

only_time_old:
	mkdir -p build
	$(FC) -Jbuild $(FFLAGS) $(SRC) forces_only_time.f90 -o forces_only_time