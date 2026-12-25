CXX	= g++-13
#CXXFLAGS  =  -std=c++20 -Wall -I./gemmi/include/ -O3 -Wl,-ld_classic
#CXXFLAGS  =  -std=c++20 -Wall -I./gemmi/include/ -O3
CXXFLAGS  =  -std=c++20 -Wall -I./gemmi/include/ -O0 -g
# If you want to complile on linux, consider removing -Wl,-ld_classic; it's for MacOS things.
LIBS    = -lm -lz
VPATH   = ./src/
SRC     = $(shell ls $(VPATH)/*.cpp)
HEADERS = $(shell ls $(VPATH)/*.hpp)
OBJS    = $(SRC:.cpp=.o)
TARGET  = pdp++

# No tags in this repo yet, so --always falls back to the short commit
# hash -- --dirty flags it if the working tree has uncommitted changes.
GIT_VERSION := $(shell git describe --tags --always --dirty 2>/dev/null || echo unknown)
BUILD_DATE  := $(shell date -u +%Y-%m-%dT%H:%M:%SZ)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJS) $(LIBS)

$(OBJS): $(HEADERS)

# Phony so it's regenerated on every build (keeping GIT_VERSION current
# even when only the commit, not any source file, changed between
# builds). src/DomainWriter.o explicitly depends on it since it's the one
# translation unit that actually uses it -- recompiling just that one
# file each build is cheap enough not to bother diffing file content to
# skip it.
.PHONY: version_header
version_header:
	@printf '#define PDP_GIT_VERSION "%s"\n#define PDP_BUILD_DATE "%s"\n' "$(GIT_VERSION)" "$(BUILD_DATE)" > $(VPATH)/Version.hpp

$(VPATH)/DomainWriter.o $(VPATH)/Main.o: version_header

clean:
	rm -f $(OBJS) $(TARGET) $(VPATH)/Version.hpp

test: $(TARGET)
	pytest
# pdp++-only smoke tests always run. The original-vs-pdp++ comparison
# tests skip themselves if no `pdp` binary is found (set PDP_ORIGINAL_BIN
# to point at a local build; its source is never part of this repo).
# Requires: pip install pytest gemmi
