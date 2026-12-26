CXX ?= c++
PYTHON ?= python3
CPPFLAGS += -Iinclude -Ivendor/json11 -Ibuild
CXXFLAGS ?= -O3
FLAGS = $(CPPFLAGS) $(CXXFLAGS) -std=c++20 -Wall -Wextra -Wpedantic -pthread -fPIC
CORE = build/pistons.o build/bem.o build/network.o build/horn.o build/horn3d.o
APP = $(CORE) build/radiation.o build/study.o build/project.o build/schema.o build/optimize.o build/polar.o build/crossover.o build/analysis.o build/space.o build/api.o build/json11.o
KERNELS = physics network bem horn horn3d
PYEXT = python/acusim/_native$(shell $(PYTHON) -c 'import sysconfig;print(sysconfig.get_config_var("EXT_SUFFIX"))')
PYINC = $(shell $(PYTHON) -c 'import sysconfig;print(sysconfig.get_path("include"))')
ifeq ($(shell uname),Darwin)
PYLINK = -undefined dynamic_lookup
endif

.PHONY: all python test check bench clean
all: build/acusim build/libacusim.a

build:
	mkdir -p $@
build/examples.inc: scripts/embed.py $(wildcard examples/*.json studies/workflows/*.json) studies/crossover/two_way.json | build
	$(PYTHON) $< $@
build/api.o: build/examples.inc
build/%.o: src/%.cpp | build
	$(CXX) $(FLAGS) -MMD -MP -c $< -o $@
build/json11.o: vendor/json11/json11.cpp | build
	$(CXX) $(FLAGS) -MMD -MP -c $< -o $@
build/libacusim.a: $(CORE)
	$(AR) rcs $@ $^
build/acusim: build/main.o $(APP)
	$(CXX) $(FLAGS) $^ $(LDFLAGS) -o $@
python: $(PYEXT)
build/bindings.o: CPPFLAGS += -I$(PYINC)
$(PYEXT): build/bindings.o $(APP)
	$(CXX) $(FLAGS) -shared $(PYLINK) $^ $(LDFLAGS) -o $@
build/test_%: tests/%.cpp build/libacusim.a include/acusim/physics.hpp
	$(CXX) $(FLAGS) $< build/libacusim.a $(LDFLAGS) -o $@
build/bench_%: bench/%.cpp build/libacusim.a include/acusim/physics.hpp
	$(CXX) $(FLAGS) $< build/libacusim.a $(LDFLAGS) -o $@
check: $(addprefix build/test_,$(KERNELS))
	@set -e; for t in $^; do ./$$t; done
test: all python check
	PYTHONPATH=python $(PYTHON) -m unittest discover -s tests -v
build/bench_search: bench/search.cpp $(APP)
	$(CXX) $(FLAGS) -Isrc $^ $(LDFLAGS) -o $@
bench: build/bench_search $(addprefix build/bench_,$(KERNELS))
	@set -e; for t in $^; do ./$$t; done
clean:
	rm -rf build python/acusim/_native*.so
-include $(wildcard build/*.d)
