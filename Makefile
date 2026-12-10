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

# An optional, statically linked HMMER 3.4 / Easel build. Only the search
# translation units depend on this configuration. Switching back to a plain
# build must relink the executable even if both sets of objects already exist.
HMMER_SRC ?= $(shell cat $(BUILD)/nhmmer.config 2>/dev/null)
HMMER_OBJECTS = $(BUILD)/nhmmer_search.o
ifneq ($(strip $(HMMER_SRC)),)
HMMER_LIBS = $(HMMER_SRC)/src/libhmmer.a $(HMMER_SRC)/easel/libeasel.a
HMMER_OBJECTS += $(BUILD)/vendor/hmmer34/fwdback.o $(BUILD)/vendor/hmmer34/optimal_accuracy.o
HMMER_OBJECTS += $(BUILD)/vendor/hmmer34/domain.o
$(BUILD)/vendor/hmmer34/domain.o: vendor/hmmer34/domain.c $(HMMER_SRC)/src/p7_domaindef.c
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) -O3 -msse2 -ffp-contract=off -pthread -MMD -MP -c $< -o $@
$(HMMER_OBJECTS): CPPFLAGS += -DRABBIT_TREE_HMMER34 -isystem $(HMMER_SRC)/src -isystem $(HMMER_SRC)/easel
$(HMMER_OBJECTS): override CXXFLAGS += -fno-fast-math -ffp-contract=off
$(BUILD)/vendor/hmmer34/fwdback.o $(BUILD)/vendor/hmmer34/optimal_accuracy.o: CXXFLAGS += -msse2 -Wno-write-strings
endif
.PHONY: force-hmmer-config
$(BUILD)/nhmmer.config: force-hmmer-config
	@mkdir -p $(@D)
	@echo "$(HMMER_SRC)" | cmp -s - $@ || echo "$(HMMER_SRC)" > $@

$(HMMER_OBJECTS): $(BUILD)/nhmmer.config

rabbittree: $(BUILD)/rabbittree.o $(STAGE_OBJECTS) $(HMMER_OBJECTS) $(HMMER_LIBS)
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -pthread -o $@ $^ $(LDLIBS) -lz -lm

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
.PHONY: check-markers
check-markers: $(BUILD)/test_marker_stage
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_marker_stage "$$dir" markers/bac31 $(HMMER)

# Reference executable and libraries are needed only for this integration test.
.PHONY: check-nhmmer
check-nhmmer: rabbittree $(BUILD)/test_nhmmer
	@test -n "$(HMMER_SRC)" && test -x "$(HMMER)/nhmmer" || { echo "Set HMMER_SRC and HMMER=<3.4 bin directory>"; exit 1; }
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_nhmmer "$$dir" markers/bac31 "$(HMMER)/nhmmer"
$(BUILD)/test_nhmmer: $(BUILD)/test_nhmmer.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -pthread -o $@ $^ $(LDLIBS)

ifneq ($(strip $(HMMER_SRC)),)
check: check-profile-dp
check-nhmmer: check-profile-dp
.PHONY: check-profile-dp
check-profile-dp: $(BUILD)/test_profile_dp
	$<
$(BUILD)/test_profile_dp.o: CPPFLAGS += -isystem $(HMMER_SRC)/src -isystem $(HMMER_SRC)/easel
$(BUILD)/test_profile_dp.o $(BUILD)/test_fwdback.o: $(BUILD)/nhmmer.config
$(BUILD)/test_fwdback.o: vendor/hmmer34/fwdback.cpp
	$(CXX) $(CXXFLAGS) -fno-fast-math -ffp-contract=off -std=c++17 -msse2 -Wno-write-strings -isystem $(HMMER_SRC)/src -isystem $(HMMER_SRC)/easel -MMD -MP \
	    -Dp7_Forward=rt_Forward -Dp7_Backward=rt_Backward -Dp7_ForwardParser=rt_ForwardParser -Dp7_BackwardParser=rt_BackwardParser -c $< -o $@
$(BUILD)/test_profile_dp: $(BUILD)/test_profile_dp.o $(BUILD)/test_fwdback.o $(BUILD)/vendor/hmmer34/optimal_accuracy.o $(HMMER_LIBS)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS) -lm -pthread
endif
ifneq ($(and $(HMMER_SRC),$(HMMER)),)
check: check-nhmmer
endif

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

-include $(BUILD)/rabbittree.d $(BUILD)/ml_refine_main.d $(STAGE_OBJECTS:.o=.d) $(HMMER_OBJECTS:.o=.d) $(BUILD)/test_nhmmer.d $(BUILD)/test_profile_dp.d $(BUILD)/test_fwdback.d $(addprefix $(BUILD)/,$(addsuffix .d,$(TESTS)))
