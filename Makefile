CXX ?= g++
CXXFLAGS ?= -O2 -std=c++14
GINAC_CFLAGS := $(shell pkg-config --cflags ginac cln 2>/dev/null)
GINAC_LIBS := $(shell pkg-config --libs ginac cln 2>/dev/null)
NORMALIZ_LIBS ?= -lnormaliz -leanticxx -lgmp

.PHONY: all clean test

all: polyexp

polyexp: polyexp.cpp
	$(CXX) $(CXXFLAGS) $(GINAC_CFLAGS) -o $@ $< $(GINAC_LIBS) $(NORMALIZ_LIBS)

test: polyexp
	sh tests/run.sh

clean:
	rm -f polyexp
