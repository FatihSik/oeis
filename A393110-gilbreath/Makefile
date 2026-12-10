# Build the Gilbreath verifier. Needs primesieve:  brew install primesieve
#   make       CPU-only build
#   make gpu   CPU + GPU build (macOS, Metal); enable with --gpu at run time
BREW    := $(shell brew --prefix 2>/dev/null)
PREFIX  ?= $(if $(BREW),$(BREW),/usr/local)
CXXFLAGS ?= -O3 -std=c++17 -Wall

gilbreath: gilbreath.cpp tri_cpu.hpp
	$(CXX) $(CXXFLAGS) -I$(PREFIX)/include gilbreath.cpp -L$(PREFIX)/lib -lprimesieve -o gilbreath

gpu: gilbreath.cpp tri_cpu.hpp gpu_backend.hpp gpu_backend.mm tri_sg.metal
	$(CXX) $(CXXFLAGS) -DGILBREATH_GPU -I$(PREFIX)/include -c gilbreath.cpp -o gilbreath.o
	$(CXX) $(CXXFLAGS) -fobjc-arc -c gpu_backend.mm -o gpu_backend.o
	$(CXX) gilbreath.o gpu_backend.o -L$(PREFIX)/lib -lprimesieve -framework Metal -framework Foundation -o gilbreath
	@echo "Built ./gilbreath with GPU support (use --gpu)."

test: gilbreath
	./gilbreath selftest

clean:
	rm -f gilbreath gilbreath.o gpu_backend.o

.PHONY: gpu test clean
