CXX = g++
CXXFLAGS = -std=c++20 -O3 -Wall -Wextra

TARGET = model
SRCS = model.cpp cell.cpp grid.cpp input.cpp erosion.cpp soil.cpp
HDRS = cell.hpp grid.hpp type.hpp input.hpp

all: $(TARGET)

$(TARGET): $(SRCS) $(HDRS)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $(TARGET)

# Compares the water flow with the exact solution from Bates 2010 (Test 1) and
# checks the soil loosened by rain
test: tests/test_bates.cpp tests/test_rain_erosion.cpp cell.cpp grid.cpp erosion.cpp soil.cpp $(HDRS)
	$(CXX) $(CXXFLAGS) tests/test_bates.cpp cell.cpp grid.cpp -o tests/test_bates
	./tests/test_bates
	$(CXX) $(CXXFLAGS) tests/test_rain_erosion.cpp cell.cpp grid.cpp erosion.cpp soil.cpp -o tests/test_rain_erosion
	./tests/test_rain_erosion

# Compares erosion with soil loss measured on real plots
validate: tests/validate_plots.cpp cell.cpp grid.cpp erosion.cpp soil.cpp $(HDRS)
	$(CXX) $(CXXFLAGS) tests/validate_plots.cpp cell.cpp grid.cpp erosion.cpp soil.cpp -o tests/validate_plots
	./tests/validate_plots

clean:
	rm -f $(TARGET) tests/test_bates tests/test_rain_erosion tests/validate_plots

.PHONY: all clean test validate
