bin_PROGRAMS = hyperplane-split
hyperplane_split_SOURCES = hyperplane-split.cpp HyperplaneSplit.cpp
noinst_HEADERS = HyperplaneSplit.h

# The liblatte headers include each other relative to code/latte.
AM_CPPFLAGS = -I$(top_srcdir)/code -I$(top_srcdir)/code/latte
AM_CXXFLAGS = $(NTL_CFLAGS) $(LIDIA_CFLAGS) $(TOPCOM_CXXFLAGS) $(CDDLIB_CFLAGS) $(FORTYTWO_CXXFLAGS) $(GMP_CFLAGS)
LIBS += $(NTL_LIBS) $(LIDIA_LIBS) $(TOPCOM_LIBS) $(CDDLIB_LIBS) $(FORTYTWO_LIBS) $(GMP_LIBS)
AM_LDFLAGS =
LDADD = ../latte/liblatte.la

# For Gnulib relocatable-prog
AM_CPPFLAGS += -DINSTALLDIR=\"$(bindir)\"
if RELOCATABLE_VIA_LD
AM_LDFLAGS += `$(RELOCATABLE_LDFLAGS) $(bindir)`
endif
LDADD += ../gnulib/libgnu.la
