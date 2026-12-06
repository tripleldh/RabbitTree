CXX ?= g++
CXXFLAGS ?= -O3 -march=native
CORE = vendor/rabbittclust
SKETCH = vendor/rabbitsketch
CPPFLAGS += -I$(CORE) -I$(SKETCH)
ifeq ($(shell $(CXX) -dumpversion | cut -d. -f1),8)
LDLIBS += -lstdc++fs
endif
SOURCES = rabbittree.cpp $(CORE)/bindash_index.cpp $(CORE)/bindash_components.cpp \
          $(CORE)/bindash_mst.cpp $(CORE)/numa_locality.cpp $(SKETCH)/BinDash.cpp
OBJECTS = $(addprefix _build/cli/,$(SOURCES:.cpp=.o))

rabbittree: $(OBJECTS)
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -o $@ $^ $(LDLIBS) -lz

_build/cli/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fopenmp -MMD -MP -c $< -o $@

.PHONY: check
check: rabbittree _build/cli/test_native_tree.o
	$(CXX) $(CXXFLAGS) -fopenmp -o _build/cli/test_native_tree _build/cli/test_native_tree.o $(LDLIBS) -lz
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; _build/cli/test_native_tree "$$dir"

.PHONY: check-resolution
check-resolution: _build/cli/test_distance_resolution.o
	$(CXX) $(CXXFLAGS) -o _build/cli/test_distance_resolution $^ $(LDLIBS)
	@mkdir -p _build/tests/distance_resolution
	_build/cli/test_distance_resolution _build/tests/distance_resolution

-include $(OBJECTS:.o=.d)
-include _build/cli/test_native_tree.d
-include _build/cli/test_distance_resolution.d

# Optional native site refinement. The default Sketch executable is unchanged.
rabbittree-site-refine: _build/cli/dna_site_refine.o
	$(CXX) $(CXXFLAGS) -fopenmp -o $@ $^ $(LDLIBS)

.PHONY: check-sites
check-sites: _build/cli/test_dna_site_model.o _build/cli/test_dna_site_tree.o
	$(CXX) $(CXXFLAGS) -fopenmp -o _build/cli/test_dna_site_model _build/cli/test_dna_site_model.o $(LDLIBS)
	$(CXX) $(CXXFLAGS) -fopenmp -o _build/cli/test_dna_site_tree _build/cli/test_dna_site_tree.o $(LDLIBS)
	_build/cli/test_dna_site_model
	_build/cli/test_dna_site_tree

-include _build/cli/dna_site_refine.d
-include _build/cli/test_dna_site_model.d
-include _build/cli/test_dna_site_tree.d
