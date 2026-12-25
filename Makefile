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

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJS) $(LIBS)

$(OBJS): $(HEADERS)

clean:
	rm -f $(OBJS) $(TARGET)

test: $(TARGET)
	pytest
# pdp++-only smoke tests always run. The original-vs-pdp++ comparison
# tests skip themselves if no `pdp` binary is found (set PDP_ORIGINAL_BIN
# to point at a local build; its source is never part of this repo).
# Requires: pip install pytest gemmi
