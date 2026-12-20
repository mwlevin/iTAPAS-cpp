CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -pthread -Wall -Wextra

ifeq ($(OS),Windows_NT)
  EXE := .exe
  LDFLAGS += -static
endif

itapas$(EXE): src/itapas.cpp
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS)

.PHONY: clean
clean:
	rm -f itapas itapas.exe
