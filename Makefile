CXX      := clang++
CXXFLAGS := -std=c++20 -O3 -Wall -Wextra -Werror -pthread -Iinclude
ifneq ($(wildcard /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk),)
CXXFLAGS += -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk -mcpu=apple-m1
endif

CORE_SRCS := $(wildcard src/*.cpp)
LIB_SRCS  := $(filter-out src/main_benchmark_suite.cpp, $(CORE_SRCS))
LIB_OBJS  := $(patsubst src/%.cpp, build/%.o, $(LIB_SRCS))

.PHONY: all test_cpp benchmark clean

all: bin/test_cpp_core bin/anupravaha_benchmark

build/%.o: src/%.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c $< -o $@

bin/test_cpp_core: tests/test_cpp_core.cpp $(LIB_OBJS)
	@mkdir -p bin results figures
	$(CXX) $(CXXFLAGS) tests/test_cpp_core.cpp $(LIB_OBJS) -o bin/test_cpp_core

bin/anupravaha_benchmark: src/main_benchmark_suite.cpp $(LIB_OBJS)
	@mkdir -p bin results figures
	$(CXX) $(CXXFLAGS) src/main_benchmark_suite.cpp $(LIB_OBJS) -o bin/anupravaha_benchmark

test_cpp: bin/test_cpp_core
	./bin/test_cpp_core

benchmark: bin/anupravaha_benchmark
	./bin/anupravaha_benchmark

clean:
	rm -rf build bin/test_cpp_core bin/anupravaha_benchmark
