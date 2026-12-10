CXX ?= g++
CXXFLAGS ?= -O3 -march=native
CORE = vendor/rabbittclust
SKETCH = vendor/rabbitsketch
CPPFLAGS += -I$(CORE) -I$(SKETCH)
ifeq ($(shell $(CXX) -dumpversion | cut -d. -f1),8)
LDLIBS += -lstdc++fs
endif
BUILD = _build/cli

# The stages of the one route: Sketch groups, markers of the representatives,
# likelihood refinement. rabbittree.cpp runs them; rabbittree-ml-refine is the
# refinement stage on its own.
STAGES = sketch_stage.cpp marker_stage.cpp ml_refine.cpp $(CORE)/bindash_index.cpp $(CORE)/bindash_components.cpp \
         $(CORE)/bindash_mst.cpp $(CORE)/numa_locality.cpp $(SKETCH)/BinDash.cpp
STAGE_OBJECTS = $(addprefix $(BUILD)/,$(STAGES:.cpp=.o))
TESTS = test_native_tree test_marker_stage test_ml_engine test_ml_engine_plain

.PHONY: all
all: rabbittree rabbittree-ml-refine

rabbittree: $(BUILD)/rabbittree.o $(STAGE_OBJECTS)
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -pthread -o $@ $^ $(LDLIBS) -lz

rabbittree-ml-refine: $(BUILD)/ml_refine_main.o $(BUILD)/ml_refine.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -o $@ $^ $(LDLIBS)

$(BUILD)/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fopenmp -MMD -MP -c $< -o $@

# The likelihood kernels are written for 256-bit registers.
$(BUILD)/ml_refine.o $(BUILD)/test_ml_engine.o: CXXFLAGS += -mprefer-vector-width=256

# The same likelihood checks run again with the plain loops in place of the
# register kernels; both builds must print identical values.
$(BUILD)/test_ml_engine_plain.o: test_ml_engine.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -mprefer-vector-width=256 -DRABBIT_TREE_ML_PLAIN -std=c++17 -fopenmp -MMD -MP -c $< -o $@

$(BUILD)/test_native_tree $(BUILD)/test_marker_stage: $(BUILD)/%: $(BUILD)/%.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -pthread -o $@ $^ $(LDLIBS) -lz

$(BUILD)/test_ml_engine $(BUILD)/test_ml_engine_plain: $(BUILD)/%: $(BUILD)/%.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -o $@ $^ $(LDLIBS)

# Sketch store, flank distances, group subtrees and placement.
.PHONY: check-sketch
check-sketch: $(BUILD)/test_native_tree
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_native_tree "$$dir"

# Marker seeds, profile alignment, calls, codon phases, translation, grafting.
# HMMER=<bin directory> adds the comparison of the native search with nhmmer.
.PHONY: check-markers
check-markers: $(BUILD)/test_marker_stage
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_marker_stage "$$dir" markers/bac31 $(HMMER)

.PHONY: check-ml
check-ml: $(BUILD)/test_ml_engine $(BUILD)/test_ml_engine_plain
	@mkdir -p _build/tests/ml_engine _build/tests/ml_engine_plain
	$(BUILD)/test_ml_engine _build/tests/ml_engine
	$(BUILD)/test_ml_engine_plain _build/tests/ml_engine_plain
	cmp _build/tests/ml_engine/digest.txt _build/tests/ml_engine_plain/digest.txt

.PHONY: check
check: check-sketch check-markers check-ml

.PHONY: clean
clean:
	rm -rf _build rabbittree rabbittree-ml-refine

-include $(BUILD)/rabbittree.d $(BUILD)/ml_refine_main.d $(STAGE_OBJECTS:.o=.d) $(addprefix $(BUILD)/,$(addsuffix .d,$(TESTS)))
