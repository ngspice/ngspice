## Process this file with automake to produce Makefile.in


TESTS = binning-1.cir binning-hsa.cir special-names-1.cir instance-defaults.cir bjt-qco-1.cir version-string-1.cir \
	bjt-selfheat-dc.cir bjt-selfheat-ac.cir bjt-selfheat-tran.cir bjt-selfheat-soa.cir

TESTS_ENVIRONMENT = ngspice_vpath=$(srcdir) $(SHELL) $(top_srcdir)/tests/bin/check.sh $(top_builddir)/src/ngspice

EXTRA_DIST = \
	$(TESTS) \
	$(TESTS:.cir=.out)

MAINTAINERCLEANFILES = Makefile.in
