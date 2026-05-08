H5CXX ?= h5c++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -fPIC -Iinclude
LDFLAGS ?=

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
PLUGIN_EXT := .so
SHARED_FLAGS := -dynamiclib
else
PLUGIN_EXT := .so
SHARED_FLAGS := -shared
endif

PLUGIN_NAME := vaspouth5plugin
PLUGIN_SO := $(PLUGIN_NAME)$(PLUGIN_EXT)
TEST_BIN := $(PLUGIN_NAME)_test

.PHONY: all clean test

all: $(PLUGIN_SO)

$(PLUGIN_SO): vaspouth5plugin.cpp
	$(H5CXX) $(CXXFLAGS) $(SHARED_FLAGS) $< -o $@ $(LDFLAGS)

$(TEST_BIN): vaspouth5plugin.cpp
	$(H5CXX) $(CXXFLAGS) -DTEST_PLUGIN $< -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN) vaspout.h5

clean:
	rm -f $(PLUGIN_SO) $(H5EASY_PLUGIN_SO) $(TEST_BIN) $(H5EASY_TEST_BIN) *.o