ifeq ($(MESA_DIR),)
ifeq ($($MESA_DIR_INTENTIONALLY_EMPTY),)
  $(error MESA_DIR environment variable is not set)
endif
endif

STAR = star

# HDF5 history/profile writer (src/hdf5_logs.f90), used by run_star_extras
RUN_STAR_EXTRA_OBJS = hdf5_logs.o

include $(MESA_DIR)/star/work_standard_makefile

run_star_extras.o: hdf5_logs.o
