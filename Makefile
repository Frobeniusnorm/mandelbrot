CXXC :=g++ 
FREETYPE = $(shell pkg-config --cflags freetype2)
CXXFLAGS := -O2 -march=native -g -std=c++2a -lGL -lGLEW -lglfw $(FREETYPE) -lfreetype -lassimp -fopenmp

CPP_SOURCES := $(wildcard src/*.cpp)
HPP_SOURCES := $(wildcard src/*.hpp)
CPP_OBJECTS := $(patsubst src/%.cpp,build/%.o,$(CPP_SOURCES))

.PHONY: build

mandelbrot: $(CPP_OBJECTS) | build
	$(CXXC) $(CXXFLAGS) -o $@ $(CPP_OBJECTS) 

build/%.o: src/%.cpp $(HPP_SOURCES) | build
	$(CXXC) -c -o $@ $< $(CXXFLAGS)

build:
	- mkdir build

clean:
	- rm build/*
	- rm mandelbrot
