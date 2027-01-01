CXX = /usr/bin/g++
FLAGS = -std=c++20 -O3 -march=native -fno-math-errno -ffp-contract=off -DNDEBUG -Ibuild -Isrc
IDE = vendor/EA4EigOneQuarter
EXTRA = -Ivendor/eigen/usr/include -I$(IDE)
all: build/hl build/ide
build/cec.inc: scripts/prepare.py
	python3 scripts/prepare.py
build/judge.o: src/judge.cpp src/api.hpp build/cec.inc
	$(CXX) $(FLAGS) -c $< -o $@
build/ide.o: src/ide.cpp src/api.hpp build/cec.inc
	$(CXX) $(FLAGS) $(EXTRA) -c $< -o $@
build/optimizer.o build/utils.o: build/%.o: build/cec.inc
	$(CXX) $(FLAGS) $(EXTRA) -c $(IDE)/$*.cpp -o $@
build/ide: build/judge.o build/ide.o build/optimizer.o build/utils.o
	$(CXX) $^ -o $@
build/hl: build/judge.o src/hl.cpp src/api.hpp $(wildcard src/*.hpp)
	$(CXX) $(FLAGS) -Wall -Wextra build/judge.o src/hl.cpp -o $@
build/diag.o: src/judge.cpp scripts/diagnostic.py build/cec.inc
	python3 scripts/diagnostic.py
	$(CXX) $(FLAGS) -c build/diag.cpp -o $@
build/diag: build/diag.o src/hl.cpp $(wildcard src/*.hpp)
	$(CXX) $(FLAGS) build/diag.o src/hl.cpp -o $@
