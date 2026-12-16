## Process this file with automake to produce Makefile.in

TESTS = absdelay-op-init-1.cir absdelay-reinit-2.cir

TESTS_ENVIRONMENT = NGSPICE_OSDI_DIR=$(abs_top_builddir)/tests/osdi/.libs ngspice_vpath=$(srcdir) $(SHELL) $(top_srcdir)/tests/bin/check.sh $(top_builddir)/src/ngspice

EXTRA_DIST = \
	$(TESTS) \
	$(TESTS:.cir=.out)

MAINTAINERCLEANFILES = Makefile.in
