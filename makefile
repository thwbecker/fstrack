#
# top level makefile for fstrack, the actual makefiles are in src/
#
# make            build everything including the flow tracker fstrack,
#                 which needs GMT 6 (or 4 with GMT=4) and HC (see README.md)
# make tools      build only the anisotropy and splitting tools,
#                 which do not need GMT, netCDF or HC
# make really_all also build debugging versions and test programs
#
# binaries are placed in bin/$(ARCH)/
#

all: extlibs
	$(MAKE) -C src all

tools: extlibs
	$(MAKE) -C src dirs libs tools

really_all: extlibs
	$(MAKE) -C src/d-rex really_all
	$(MAKE) -C src really_all

# EISPACK and D-Rex libraries, needed by all of the above
extlibs:
	$(MAKE) -C src/eispack
	$(MAKE) -C src/d-rex

clean:
	-$(MAKE) -C src clean
	-$(MAKE) -C src/eispack clean
	-$(MAKE) -C src/d-rex clean

.PHONY: all tools really_all extlibs clean
