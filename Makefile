CXX = g++
CXXFLAGS = -std=c++20 -O3 -Wall -Wextra

TARGET = model
SRCS = model.cpp cell.cpp grid.cpp

all: $(TARGET)

$(TARGET): $(SRCS)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $(TARGET)

clean:
	rm -f $(TARGET)

.PHONY: all clean
