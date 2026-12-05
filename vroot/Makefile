# Build with make. Install with make install PREFIX=$HOME/.local.
CXX ?= c++
ROOT_CONFIG ?= root-config
PREFIX ?= $(HOME)/.local
CPPFLAGS += $(shell $(ROOT_CONFIG) --cflags)
CXXFLAGS ?= -O2
LDLIBS += $(shell $(ROOT_CONFIG) --libs)

BUILD := build

.PHONY: all clean install
all: vroot

vroot: $(BUILD)/vroot.o
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -o $@

$(BUILD)/%.o: %.cpp | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILD):
	mkdir -p $@

install: vroot
	install -d "$(DESTDIR)$(PREFIX)/bin"
	install -m 755 vroot "$(DESTDIR)$(PREFIX)/bin/vroot"

clean:
	$(RM) $(BUILD)/*.o $(BUILD)/*.d vroot

-include $(wildcard $(BUILD)/*.d)
