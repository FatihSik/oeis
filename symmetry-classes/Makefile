CXX ?= c++
CC ?= cc
all: sqtile nested hexrot placesym symtree_sap
sqtile nested hexrot placesym: %: %.cpp
	$(CXX) -O3 -std=c++17 -o $@ $<
symtree_sap: symtree_sap.c
	$(CC) -O3 -pthread -o $@ $<
