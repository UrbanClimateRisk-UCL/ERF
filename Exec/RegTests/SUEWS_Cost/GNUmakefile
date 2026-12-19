# Standalone measurement. No CUDA requirements for the default target.
CXX ?= c++
CXXFLAGS ?= -O2 -Wall -Wextra
CUDA_HOME ?= /usr/local/cuda
CPPFLAGS += -I$(SUEWS_ROOT)/include
LDLIBS += -L$(SUEWS_ROOT)/lib -Wl,-rpath,$(SUEWS_ROOT)/lib -lerf_suews

cost: cost.cpp
	$(CXX) -std=c++17 $(CPPFLAGS) $(CXXFLAGS) $< -o $@ $(LDLIBS)

dispatch: dispatch.cpp $(SUEWS_ROOT)/include/erf_suews.h
	$(CXX) -std=c++17 $(CPPFLAGS) $(CXXFLAGS) $< -o $@ $(LDLIBS)

cost_cuda: cost.cpp
	$(CXX) -std=c++17 $(CPPFLAGS) $(CXXFLAGS) -DMEASURE_TRANSFERS \
	  -I$(CUDA_HOME)/include $< -o $@ $(LDLIBS) -L$(CUDA_HOME)/lib64 \
	  -Wl,-rpath,$(CUDA_HOME)/lib64 -lcudart
