# Factorization benchmark — reproducible build
CXX      ?= g++
CXXFLAGS ?= -std=c++20 -O2 -pipe -Wall -Wextra -Wno-unused-parameter
# -march=native: tune for host CPU (omit on portable builds)
CXXFLAGS += -march=native
LDFLAGS  ?=

TARGET   = factor_benchmark
SRC      = benchmark.cpp

.PHONY: all clean run info

all: $(TARGET)

$(TARGET): $(SRC) factor_common.hpp factor_pollard_brent.hpp factor_pollard_floyd.hpp factor_fermat.hpp factor_trial.hpp
	$(CXX) $(CXXFLAGS) $(SRC) -o $(TARGET) $(LDFLAGS)

run: $(TARGET)
	./$(TARGET)

info:
	@echo "CXX=$(CXX)"
	@$(CXX) --version | head -1
	@echo "CXXFLAGS=$(CXXFLAGS)"

clean:
	rm -f $(TARGET)
