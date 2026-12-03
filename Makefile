CXX = g++
CXXFLAGS = -std=c++20 -O3 -Wall -Wextra

TARGET = model
SRCS = model.cpp cell.cpp grid.cpp input.cpp erosion.cpp
HDRS = cell.hpp grid.hpp type.hpp input.hpp

all: $(TARGET)

$(TARGET): $(SRCS) $(HDRS)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $(TARGET)

# Compares the water flow with the exact solution from Bates 2010 (Test 1)
test: tests/test_bates.cpp cell.cpp grid.cpp $(HDRS)
	$(CXX) $(CXXFLAGS) tests/test_bates.cpp cell.cpp grid.cpp -o tests/test_bates
	./tests/test_bates

clean:
	rm -f $(TARGET) tests/test_bates

.PHONY: all clean test
