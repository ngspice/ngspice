# Builds the libtool library libngparse.la in the current directory; called from
# ngspice's src/Makefile.am:
#
#   make -f .../ngparse.mk NGPARSE_DIR=<ng_parse directory> LIBTOOL=<libtool>
#        [CXX=..] [CXXFLAGS=..] [CPPFLAGS=..]
#
# For a stand-alone build with command line tool and tests see CMakeLists.txt.

CXX = g++
CXXFLAGS = -O2
LIBTOOL = libtool

SRC = $(NGPARSE_DIR)/parser/src_cpp_complete/src
OBJS = cards.lo expr.lo ngparse_ffi.lo params.lo preprocess.lo reader.lo \
	subckt.lo table.lo util.lo

libngparse.la: $(OBJS)
	$(LIBTOOL) --tag=CXX --mode=link $(CXX) $(CXXFLAGS) -o $@ $(OBJS)

%.lo: $(SRC)/%.cpp
	$(LIBTOOL) --tag=CXX --mode=compile $(CXX) $(CPPFLAGS) $(CXXFLAGS) \
	    -std=c++17 -I$(NGPARSE_DIR)/include -MMD -MP -MT $@ -MF $*.d \
	    -c $< -o $@

-include $(OBJS:.lo=.d)
