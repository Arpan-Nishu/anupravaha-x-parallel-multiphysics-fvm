CXX       := clang++
WARNFLAGS ?= -Wall -Wextra -Werror
CXXFLAGS  := -std=c++20 -O3 -fPIC $(WARNFLAGS) -pthread -Iinclude
IS_MAC   := $(wildcard /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk)
ifneq ($(IS_MAC),)
CXXFLAGS += -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk -mcpu=apple-m1
SHLIB    := lib/libanupravaha.dylib
SHFLAGS  := -dynamiclib
METAL_BIN := bin/metal_gpu_spmv
else
SHLIB    := lib/libanupravaha.so
SHFLAGS  := -shared
METAL_BIN :=
endif

CORE_SRCS := $(wildcard src/*.cpp)
LIB_SRCS  := $(filter-out src/main_benchmark_suite.cpp, $(CORE_SRCS))
LIB_OBJS  := $(patsubst src/%.cpp, build/%.o, $(LIB_SRCS))

.PHONY: all test_cpp benchmark shlib metal clean

all: bin/test_cpp_core bin/anupravaha_benchmark $(SHLIB) $(METAL_BIN)

build/%.o: src/%.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c $< -o $@

bin/test_cpp_core: tests/test_cpp_core.cpp $(LIB_OBJS)
	@mkdir -p bin results figures
	$(CXX) $(CXXFLAGS) tests/test_cpp_core.cpp $(LIB_OBJS) -o bin/test_cpp_core

bin/anupravaha_benchmark: src/main_benchmark_suite.cpp $(LIB_OBJS)
	@mkdir -p bin results figures
	$(CXX) $(CXXFLAGS) src/main_benchmark_suite.cpp $(LIB_OBJS) -o bin/anupravaha_benchmark

$(SHLIB): $(LIB_OBJS)
	@mkdir -p lib
	$(CXX) $(CXXFLAGS) $(SHFLAGS) $(LIB_OBJS) -o $(SHLIB)

bin/metal_gpu_spmv: hpc/metal_gpu_spmv.mm $(LIB_OBJS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -ObjC++ -framework Metal -framework Foundation hpc/metal_gpu_spmv.mm $(LIB_OBJS) -o bin/metal_gpu_spmv

shlib: $(SHLIB)

metal: $(METAL_BIN)
	./bin/metal_gpu_spmv

test_cpp: bin/test_cpp_core $(SHLIB) $(METAL_BIN)
	./bin/test_cpp_core
ifneq ($(METAL_BIN),)
	./bin/metal_gpu_spmv
endif

benchmark: bin/anupravaha_benchmark
	./bin/anupravaha_benchmark

clean:
	rm -rf build bin/test_cpp_core bin/anupravaha_benchmark bin/metal_gpu_spmv lib
