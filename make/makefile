
# Ostrich files
SRC_DIR   	:= ../src
INCLUDE_DIR 	:= ../include
SRC_FILES_CPP	:= $(wildcard $(SRC_DIR)/*.cpp)


all:
	-@ echo ""
	-@ echo "Must specify a target"
	-@ echo "   ICC : Compile with Intel compiler stack"
	-@ echo "   GCC : Compile with GCC compiler stack"
	-@ echo ""


ICC:	$(SRC_FILES_CPP) $(SRC_FILES_C)
	mpiicpx -std=c++20 -O3 -fp-model=precise -I$(INCLUDE_DIR) $(SRC_FILES_CPP) -o OstrichMPI
	rm -f *.o

GCC:	$(SRC_FILES_CPP) $(SRC_FILES_C)
	mpic++ -O3 -I$(INCLUDE_DIR) $(SRC_FILES_CPP) -std=c++20 -o OstrichMPI
	rm -f *.o

clean:
	rm -f *.o

