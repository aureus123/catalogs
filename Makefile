
# Makefile - Made in 2024 by Daniel E. Severin.

CC = g++

CCOPT = -Wall
CCFLAGS = -O2
CCLNFLAGS = -L wcstools-3.9.7/libwcs/ -lwcs

# GSC support: enabled only when the GSC catalog is present in the gsc folder.
# Otherwise the tools are compiled without GSC searches (see find_gsc.cpp).
ifneq ($(wildcard gsc/bin/regions.bin),)
GSC_FLAGS = -DWITH_GSC -DGSC_DIR=\"$(CURDIR)/gsc\"
endif

# .gsc_flags records the GSC_FLAGS used, so find_gsc.o is rebuilt when they change
$(shell echo '$(GSC_FLAGS)' | cmp -s - .gsc_flags || echo '$(GSC_FLAGS)' > .gsc_flags)

all: compare_ppm compare_agk compare_cpd compare_ppm_bd cross_north cross_south cross_gc compare_sd compare_cd gen_tycho2_north gen_tycho2_south gen_tycho2_south_alt mag_cd mag_bd transform cross_txt

transform: transform.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

transform.o: transform.cpp
	$(CC) $(CCFLAGS) -c $<

cross_txt: cross_txt.o read_cd.o read_ppm.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

cross_txt.o: cross_txt.cpp
	$(CC) $(CCFLAGS) -c $<

mag_cd: mag_cd.o read_cd.o read_ppm.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

mag_cd.o: mag_cd.cpp
	$(CC) $(CCFLAGS) -c $<

gen_tycho2_north: gen_tycho2.o read_bd.o read_ppm.o read_cpd.o read_sd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

gen_tycho2_south: gen_tycho2.o read_cd.o read_ppm.o read_cpd.o read_sd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

gen_tycho2_south_alt: gen_tycho2_alt.o read_cd.o read_ppm.o read_cpd.o read_sd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

gen_tycho2.o: gen_tycho2.cpp
	$(CC) $(CCFLAGS) -c $<

gen_tycho2_alt.o: gen_tycho2.cpp
	$(CC) $(CCFLAGS) -c $< -o $@ -D ALTERNATIVE

compare_agk: compare_agk.o read_cd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

compare_agk.o: compare_agk.cpp
	$(CC) $(CCFLAGS) -c $<

cross_north: cross_north.o read_bd.o read_ppm.o read_gc.o read_cpd.o trig.o misc.o find_gsc.o cross_utils.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

cross_north.o: cross_north.cpp
	$(CC) $(CCFLAGS) -c $<

cross_south: cross_south.o read_cd.o read_ppm.o read_gc.o read_cpd.o trig.o misc.o find_gsc.o cross_utils.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

cross_south.o: cross_south.cpp
	$(CC) $(CCFLAGS) -c $<

cross_utils.o: cross_utils.cpp
	$(CC) $(CCFLAGS) -c $<

cross_gc: cross_gc.o read_cd.o read_ppm.o read_gc.o read_cpd.o trig.o misc.o find_gsc.o cross_utils.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

cross_gc.o: cross_gc.cpp
	$(CC) $(CCFLAGS) -c $<

compare_cpd: compare_cpd.o read_cd.o read_cpd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

compare_cpd.o: compare_cpd.cpp
	$(CC) $(CCFLAGS) -c $<

compare_ppm: compare_ppm.o read_cd.o read_ppm.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

compare_ppm.o: compare_ppm.cpp
	$(CC) $(CCFLAGS) -c $<

compare_sd: compare_sd.o read_sd.o read_cd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

compare_sd.o: compare_sd.cpp
	$(CC) $(CCFLAGS) -c $<

compare_cd: compare_cd.o read_cd.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

compare_cd.o: compare_cd.cpp
	$(CC) $(CCFLAGS) -c $<

compare_ppm_bd: compare_ppm_bd.o read_bd.o read_ppm.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

compare_ppm_bd.o: compare_ppm_bd.cpp
	$(CC) $(CCFLAGS) -c $<

read_cd.o: read_cd.cpp
	$(CC) $(CCFLAGS) -c $<

read_sd.o: read_sd.cpp
	$(CC) $(CCFLAGS) -c $<

read_gc.o: read_gc.cpp
	$(CC) $(CCFLAGS) -c $<

mag_bd: mag_bd.o read_bd.o read_ppm.o trig.o misc.o
	$(CC) $(CCFLAGS) -o $@ $^ $(CCLNFLAGS)

mag_bd.o: mag_bd.cpp
	$(CC) $(CCFLAGS) -c $<

read_bd.o: read_bd.cpp
	$(CC) $(CCFLAGS) -c $<

read_ppm.o: read_ppm.cpp
	$(CC) $(CCFLAGS) -c $<

read_cpd.o: read_cpd.cpp
	$(CC) $(CCFLAGS) -c $<

trig.o: trig.cpp
	$(CC) $(CCFLAGS) -c $<

misc.o: misc.cpp
	$(CC) $(CCFLAGS) -c $<

find_gsc.o: find_gsc.cpp find_gsc.h .gsc_flags
	$(CC) $(CCFLAGS) $(GSC_FLAGS) -c $<
ifeq ($(GSC_FLAGS),)
	@echo "Note: GSC catalog not found in gsc/ - tools compiled without GSC searches"
endif

.PHONY: clean

clean:
	rm -f *.o .gsc_flags
	rm -f compare_ppm compare_agk compare_cpd compare_ppm_bd cross_north cross_south cross_gc compare_sd compare_cd find_coord find_coord2000 mag_cd mag_bd cross_txt
