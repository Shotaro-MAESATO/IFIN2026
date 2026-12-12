CXX ?= c++
ROOT_CONFIG ?= root-config
CPPFLAGS += $(shell $(ROOT_CONFIG) --cflags)
CXXFLAGS ?= -O2
LDLIBS += $(shell $(ROOT_CONFIG) --libs) -lRHTTP
ROOTCLING := $(shell $(ROOT_CONFIG) --bindir)/rootcling

BUILD := build
COMMON := $(BUILD)/follow.o $(BUILD)/analyzer.o $(BUILD)/event_builder.o $(BUILD)/silicon_analysis.o $(BUILD)/silicon_reconstruction.o $(BUILD)/scintillator_analysis.o $(BUILD)/reference_analysis.o $(BUILD)/event_vectors.o

.PHONY: all clean
all: analyzer

analyzer: $(BUILD)/main.o $(BUILD)/analyzer_startup.o $(COMMON) | event_vectors_rdict.pcm
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -o $@

$(BUILD)/%.o: %.cpp | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILD)/event_vectors.cpp: inc/event_vectors_linkdef.hpp | $(BUILD)
	$(ROOTCLING) -f $@ -c $(abspath $<)

event_vectors_rdict.pcm: $(BUILD)/event_vectors.cpp
	cp $(BUILD)/event_vectors_rdict.pcm $@

$(BUILD)/event_vectors.o: $(BUILD)/event_vectors.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILD):
	mkdir -p $@

clean:
	$(RM) $(BUILD)/*.o $(BUILD)/*.d $(BUILD)/event_vectors.cpp $(BUILD)/event_vectors_rdict.pcm event_vectors_rdict.pcm analyzer

-include $(wildcard $(BUILD)/*.d)
