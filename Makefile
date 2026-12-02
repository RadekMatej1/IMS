CXX = g++
CXXFLAGS = -std=c++20 -O3 -Wall -Wextra

TARGET = model
SRCS = model.cpp cell.cpp grid.cpp input.cpp erosion.cpp
HDRS = cell.hpp grid.hpp type.hpp input.hpp

all: $(TARGET)

$(TARGET): $(SRCS) $(HDRS)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $(TARGET)

clean:
	rm -f $(TARGET)

.PHONY: all clean
