CXX ?= g++
CXXFLAGS ?= -O3 -march=native
CORE = vendor/rabbittclust
SKETCH = vendor/rabbitsketch
CPPFLAGS += -I. -I$(CORE) -I$(SKETCH)
ifeq ($(shell $(CXX) -dumpversion | cut -d. -f1),8)
LDLIBS += -lstdc++fs
endif
BUILD = _build/cli

STAGES = sketch_stage.cpp marker_stage.cpp ml_refine.cpp $(CORE)/bindash_index.cpp $(CORE)/bindash_components.cpp \
         $(CORE)/numa_locality.cpp $(SKETCH)/BinDash.cpp
STAGE_OBJECTS = $(addprefix $(BUILD)/,$(STAGES:.cpp=.o))
TESTS = test_native_tree test_marker_stage test_ml_engine test_ml_engine_plain

.PHONY: all
all: rabbittree

# Use the linked search engine in every build. Remember the dependency's
# location outside the build directory so a clean rebuild uses the same one.
ifndef HMMER_SRC
HMMER_SRC := $(or $(shell cat .hmmer-src 2>/dev/null),$(shell cat $(BUILD)/nhmmer.config 2>/dev/null),$(firstword $(wildcard hmmer-3.4 ../hmmer-3.4)))
endif
HMMER ?= $(HMMER_SRC)/src
ifneq ($(strip $(filter-out clean check-markers check-sketch check-ml,$(or $(MAKECMDGOALS),all))),)
ifneq ($(words $(wildcard $(HMMER_SRC)/src/libhmmer.a $(HMMER_SRC)/easel/libeasel.a $(HMMER_SRC)/src/p7_domaindef.c)),3)
$(error Set HMMER_SRC to a built HMMER 3.4 source tree. See README.md)
endif
endif
HMMER_OBJECTS = $(BUILD)/nhmmer_search.o
HMMER_LIBS = $(HMMER_SRC)/src/libhmmer.a $(HMMER_SRC)/easel/libeasel.a
HMMER_OBJECTS += $(BUILD)/vendor/hmmer34/fwdback.o $(BUILD)/vendor/hmmer34/optimal_accuracy.o
HMMER_OBJECTS += $(BUILD)/vendor/hmmer34/domain.o $(BUILD)/vendor/hmmer34/domain_samples.o
# In the long-target rescorer, bias is computed by a final Forward score.
# Use rolling rows for that score and omit the unused trace-ensemble null2.
$(BUILD)/vendor/hmmer34/domain_impl.inc: $(HMMER_SRC)/src/p7_domaindef.c vendor/hmmer34/domain.awk $(BUILD)/nhmmer.config Makefile
	@mkdir -p $(@D)
	@awk -f vendor/hmmer34/domain.awk "$<" > "$@.tmp" || \
	      { echo "Unexpected HMMER 3.4 domain rescorer" >&2; rm -f "$@.tmp"; exit 1; }
	@mv "$@.tmp" "$@"
$(BUILD)/vendor/hmmer34/domain.o: vendor/hmmer34/domain.c $(BUILD)/vendor/hmmer34/domain_impl.inc
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) -iquote $(@D) -O3 -msse2 -ffp-contract=off -pthread -MMD -MP -c $< -o $@
$(HMMER_OBJECTS): CPPFLAGS += -isystem $(HMMER_SRC)/src -isystem $(HMMER_SRC)/easel
$(HMMER_OBJECTS): override CXXFLAGS += -fno-fast-math -ffp-contract=off
$(BUILD)/vendor/hmmer34/fwdback.o $(BUILD)/vendor/hmmer34/optimal_accuracy.o: CXXFLAGS += -msse2 -Wno-write-strings
.PHONY: force-hmmer-config
$(BUILD)/nhmmer.config: force-hmmer-config
	@mkdir -p $(@D)
	@echo "$(abspath $(HMMER_SRC))" | cmp -s - $@ || echo "$(abspath $(HMMER_SRC))" > $@
	@cmp -s $@ .hmmer-src || cp $@ .hmmer-src

$(HMMER_OBJECTS): $(BUILD)/nhmmer.config

rabbittree: $(BUILD)/rabbittree.o $(STAGE_OBJECTS) $(HMMER_OBJECTS) $(HMMER_LIBS)
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -pthread -o $@ $^ $(LDLIBS) -lz -lm

vpath test_%.cpp tests
$(BUILD)/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fopenmp -MMD -MP -c $< -o $@

# The likelihood kernels are written for 256-bit registers.
# Keep vector stores intact on compilers that would split each into two
# 128-bit stores, including stores to the aligned per-site scratch.
ML_FLAGS = -mprefer-vector-width=256 -mno-avx256-split-unaligned-store
$(BUILD)/ml_refine.o $(BUILD)/test_ml_engine.o: CXXFLAGS += $(ML_FLAGS)

# The same likelihood checks run again with the plain loops in place of the
# register kernels; both builds must print identical values.
$(BUILD)/test_ml_engine_plain.o: tests/test_ml_engine.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ML_FLAGS) -DRABBIT_TREE_ML_PLAIN -std=c++17 -fopenmp -MMD -MP -c $< -o $@

$(BUILD)/test_native_tree $(BUILD)/test_marker_stage: $(BUILD)/%: $(BUILD)/%.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -pthread -o $@ $^ $(LDLIBS) -lz
$(BUILD)/test_native_tree: $(BUILD)/sketch_stage.o $(BUILD)/$(CORE)/bindash_components.o $(BUILD)/$(CORE)/bindash_index.o $(BUILD)/$(CORE)/numa_locality.o $(BUILD)/$(SKETCH)/BinDash.o

$(BUILD)/test_ml_engine $(BUILD)/test_ml_engine_plain: $(BUILD)/%: $(BUILD)/%.o $(BUILD)/$(CORE)/numa_locality.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -fopenmp -o $@ $^ $(LDLIBS)

# Sketch store, flank distances, group subtrees and placement.
.PHONY: check-sketch
check-sketch: $(BUILD)/test_native_tree
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_native_tree "$$dir"

# Marker seeds, profile alignment, calls, codon phases, translation, grafting.
.PHONY: check-markers
check-markers: $(BUILD)/test_marker_stage
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_marker_stage "$$dir" markers/bac31

# The reference executable is needed only for this integration test.
.PHONY: check-nhmmer
check-nhmmer: rabbittree $(BUILD)/test_nhmmer check-profile-dp
	@test -n "$(HMMER_SRC)" && test -x "$(HMMER)/nhmmer" || { echo "Set HMMER_SRC and HMMER=<3.4 bin directory>"; exit 1; }
	@dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; $(BUILD)/test_nhmmer "$$dir" markers/bac31 "$(HMMER)/nhmmer"
$(BUILD)/test_nhmmer: $(BUILD)/test_nhmmer.o
	$(CXX) $(LDFLAGS) $(CXXFLAGS) -pthread -o $@ $^ $(LDLIBS)

.PHONY: check-profile-dp
check-profile-dp: $(BUILD)/test_profile_dp
	$<
$(BUILD)/test_profile_dp.o: override CXXFLAGS += -fno-fast-math -ffp-contract=off
$(BUILD)/test_profile_dp.o: CPPFLAGS += -isystem $(HMMER_SRC)/src -isystem $(HMMER_SRC)/easel
$(BUILD)/test_profile_dp.o $(BUILD)/test_fwdback.o: $(BUILD)/nhmmer.config
$(BUILD)/test_fwdback.o: vendor/hmmer34/fwdback.cpp
	$(CXX) $(CXXFLAGS) -fno-fast-math -ffp-contract=off -std=c++17 -msse2 -Wno-write-strings -isystem $(HMMER_SRC)/src -isystem $(HMMER_SRC)/easel -MMD -MP \
	    -Dp7_Forward=rt_Forward -Dp7_Backward=rt_Backward -Dp7_ForwardParser=rt_ForwardParser -Dp7_BackwardParser=rt_BackwardParser -c $< -o $@
$(BUILD)/test_profile_dp: $(BUILD)/test_profile_dp.o $(BUILD)/test_fwdback.o $(BUILD)/vendor/hmmer34/optimal_accuracy.o $(BUILD)/vendor/hmmer34/domain_samples.o $(HMMER_LIBS)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS) -lm -pthread


.PHONY: check-ml
check-ml: $(BUILD)/test_ml_engine $(BUILD)/test_ml_engine_plain
	@mkdir -p _build/tests/ml_engine _build/tests/ml_engine_plain
	$(BUILD)/test_ml_engine _build/tests/ml_engine
	$(BUILD)/test_ml_engine_plain _build/tests/ml_engine_plain
	cmp _build/tests/ml_engine/digest.txt _build/tests/ml_engine_plain/digest.txt

.PHONY: check
check: check-sketch check-markers check-ml check-nhmmer

.PHONY: clean
clean:
	rm -rf _build rabbittree

-include $(BUILD)/rabbittree.d $(STAGE_OBJECTS:.o=.d) $(HMMER_OBJECTS:.o=.d) $(BUILD)/test_nhmmer.d $(BUILD)/test_profile_dp.d $(BUILD)/test_fwdback.d $(addprefix $(BUILD)/,$(addsuffix .d,$(TESTS)))
