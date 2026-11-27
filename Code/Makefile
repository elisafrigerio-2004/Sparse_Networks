# 1. Compiler and flags 
CXX      := g++ -g
CXXFLAGS := -Wall -Wextra -O3 -std=c++20 -I common 
ARMALIBS= -larmadillo -llapack -lblas

# 2. Source & Object Files
SOURCES  := main.cpp graph.cpp common/timing.cpp
OBJECTS  := $(SOURCES:.cpp=.o) # Automatically transforms *.cpp into *.o
HEADERS  := graph.h functions.h common/timing.hpp 
TARGET   := main.exe

# Mark non-file targets as phony
.PHONY: all clean clean_output docs

# Default rule
all: $(TARGET)

# Linking Rule: uses $^ (all prerequisites) and $@ (target name)
$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(ARMALIBS)

# Pattern Rule for compilation: compiles each .cpp into a .o individually $< : first prerequisite
%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Clean Rule
clean:
	rm -f $(OBJECTS) $(TARGET)

clean_output: 
	rm *.txt 
	rm *.log

docs: 
	rm -r docs/
	doxygen config.doxygen
	cd docs/latex/ && make pdf &&  mv refman.pdf .. && latexmk -c && cd ../..
	rm -r docs/html


