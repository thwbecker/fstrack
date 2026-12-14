# set architecture flag
ARCH=$(shell uname -m | awk '{print(tolower($$1))}')

BDIR = ../../bin/$(ARCH)/

INC = -I../

DFLAGS = -DPREM_MODEL_FILE=\"$(HC_HOME)/prem/prem.dat\"

all: dirs readprem premtable readprem_z premtable_z prem_compute_gp

dirs:
	mkdir -p $(BDIR)

clean:
	rm $(BDIR)/readprem $(BDIR)/premtable

SRCS = readprem.c ../prem_util.c

$(BDIR)/readprem: $(SRCS)
	$(CC) $(INC) $(CFLAGS) $(DFLAGS) $(SRCS) -o $(BDIR)/readprem -lm

$(BDIR)/prem_compute_gp: prem_compute_gp.c ../prem_util.c
	$(CC) $(INC) $(CFLAGS) $(DFLAGS) prem_compute_gp.c \
	../prem_util.c -o $(BDIR)/prem_compute_gp -lm

$(BDIR)/premtable: $(SRCS)
	$(CC) $(INC) $(CFLAGS) $(DFLAGS) $(SRCS) -DPRINT_TABLE -o $(BDIR)/premtable -lm

$(BDIR)/readprem_z: $(SRCS)
	$(CC) $(INC) $(CFLAGS) $(DFLAGS) $(SRCS) -DUSE_DEPTH -o $(BDIR)/readprem_z -lm

$(BDIR)/premtable_z: $(SRCS)
	$(CC) $(INC) $(CFLAGS) $(DFLAGS) $(SRCS) -DUSE_DEPTH -DPRINT_TABLE -o $(BDIR)/premtable_z -lm


#
# the rules above create the programs as files in $(BDIR); the
# program names can still be used as targets, e.g. "make readprem"
#
readprem: $(BDIR)/readprem
prem_compute_gp: $(BDIR)/prem_compute_gp
premtable: $(BDIR)/premtable
readprem_z: $(BDIR)/readprem_z
premtable_z: $(BDIR)/premtable_z
.PHONY: readprem prem_compute_gp premtable readprem_z premtable_z
