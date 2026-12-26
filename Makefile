CUDA ?= /usr/local/cuda-13.2
OPTIX ?= $(CURDIR)/optix-dev/include
ARCH ?= sm_89
CXX ?= g++
CXXFLAGS = -std=c++17 -O3 -march=native -fopenmp -pthread -Iinclude -MMD -MP -Wall -Wno-misleading-indentation -Wno-unused-function
LIBS = -L$(CUDA)/lib64 -Wl,-rpath,$(CUDA)/lib64 -lcudart_static -ldl -lrt -pthread -fopenmp
PARTS = shell legs optics wings
SETS = comb hive meadow field blossom wildwood
OBJS = $(addprefix build/,$(addsuffix .o,main $(PARTS) $(SETS)))
.PHONY: all renderer checks wing-check cpu-check
all: honey
checks: build/hex build/cells
build/wing-test: tests/wing_test.cpp include/bee_wing.hpp | build
	$(CXX) $(CXXFLAGS) $< -o $@
build/film-wings-test: tests/film_wings_test.cpp build/wings.o | build
	$(CXX) $(CXXFLAGS) $^ -o $@
wing-check: build/wing-test build/film-wings-test
	./build/wing-test
	./build/film-wings-test
cpu-check: wing-check build/hex
	OMP_NUM_THREADS=3 ./build/hex
	OMP_NUM_THREADS=3 SCRATCH="$(CURDIR)/build/contact" bash checks/probe_contact.sh . land 42 45.4 60 build/landing.csv
	python3 checks/probe_motion.py build/landing.csv
	OMP_NUM_THREADS=3 SCRATCH="$(CURDIR)/build/contact" bash checks/probe_contact.sh . sip 50.7 54.5 60
build/hex: checks/hex_sections.cpp build/comb.o
	$(CXX) $(CXXFLAGS) $^ -o $@
build/cells: checks/comb_light.cpp build/comb.o build/librender.a
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LIBS)
smoke: build/smoke.o
	$(CXX) -o $@ $^ $(LIBS)
build/smoke.o: tests/smoke.cpp | build
	$(CXX) $(CXXFLAGS) -I$(CUDA)/include -I$(OPTIX) -c $< -o $@
renderer: build/librender.a
build:
	mkdir -p build
build/%.o: src/%.cpp | build
	$(CXX) $(CXXFLAGS) -c $< -o $@
build/librender.a: src/device.cu src/render.cpp include/render_params.h include/snow.hpp build_renderer.sh | build
	CUDA=$(CUDA) OPTIX=$(OPTIX) ARCH=$(ARCH) bash build_renderer.sh
honey: $(OBJS) build/librender.a
	$(CXX) -o $@ $^ $(LIBS)
-include $(OBJS:.o=.d)
