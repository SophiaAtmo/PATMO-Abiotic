FC = gfortran
FFLAGS = -O2 -ffree-line-length-none -fbacktrace
LEGACY_FLAGS = -O2 -std=legacy -fallow-argument-mismatch
MODULE_OBJECTS = patmo_commons.o patmo_parameters.o patmo_utils.o patmo_rates.o \
                 patmo_photo.o patmo_ode.o patmo.o
OBJECTS = opkda1.o opkda2.o opkdmain.o $(MODULE_OBJECTS) test.o
.NOTPARALLEL:
.PHONY: all check clean
all: modern_mars test
modern_mars: $(OBJECTS)
	$(FC) $(FFLAGS) $(OBJECTS) -o $@
test: modern_mars
	ln -sf modern_mars $@
%.o: %.f
	$(FC) $(LEGACY_FLAGS) -c $< -o $@
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@
patmo_parameters.o: patmo_commons.o case_parameters.inc
patmo_utils.o: patmo_commons.o
patmo_rates.o: patmo_parameters.o
patmo_photo.o: patmo_parameters.o
patmo_ode.o: patmo_parameters.o patmo_rates.o patmo_utils.o
patmo.o: patmo_ode.o patmo_photo.o
test.o: patmo.o
check: modern_mars
	./modern_mars --check-inputs

clean:
	$(RM) $(OBJECTS) $(MODULE_OBJECTS:.o=.mod) modern_mars test
