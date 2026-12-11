.SUFFIXES:
FC          = mpif90
OPT        ?= -O3
GIT_VERSION := $(shell git describe --abbrev=8 --dirty --always)
FFLAGS      = $(OPT) -ffree-line-length-none -I$(PETSC_DIR)/include
LDFLAGS     = -L$(PETSC_DIR)/$(PETSC_ARCH)/lib -Wl,-rpath,$(PETSC_DIR)/$(PETSC_ARCH)/lib -lpetsc -L/usr/lib64

OBJ    = double.o variables.o read_write.o auxillary_conditions.o fdm.o solve.o main.o
TARGET = exe

$(TARGET): $(OBJ)
	$(FC) -o $@ $(OBJ) $(LDFLAGS)

# one compile per file: produces both the .o and the .mod
%.o: %.F90
	$(FC) $(FFLAGS) -c $<

# only main.F90 needs the version string
main.o: FFLAGS += -DVERSION=\"$(GIT_VERSION)\"

# module dependencies (an object depends on the objects of the modules it uses)
variables.o:            double.o
read_write.o:           double.o variables.o
auxillary_conditions.o: double.o variables.o
fdm.o:                  double.o variables.o
solve.o:                double.o variables.o fdm.o read_write.o auxillary_conditions.o
main.o:                 double.o variables.o auxillary_conditions.o read_write.o solve.o fdm.o

clean:
	rm -f *.mod *.o $(TARGET) *.dat

.PHONY: clean
