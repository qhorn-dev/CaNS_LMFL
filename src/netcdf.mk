# NetCDF-Fortran must use the same compiler ABI as CaNS.
NF_CONFIG ?= nf-config
NETCDF_FFLAGS := $(shell $(NF_CONFIG) --fflags)
NETCDF_LIBS := $(shell $(NF_CONFIG) --flibs)
override INCS += $(NETCDF_FFLAGS)
override LIBS += $(NETCDF_LIBS) -pthread
