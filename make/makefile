
# Ostrich files
SRC_DIR   	:= ../src
INCLUDE_DIR 	:= ../include
SRC_FILES_CPP	:= $(wildcard $(SRC_DIR)/*.cpp)


# Report common coding mistakes, including unsafe printf-style format strings
WARN_FLAGS	:= -Wall -Wextra -Wformat -Wformat-security

# Detect stack buffer overflows at run time
HARDEN_CFLAGS	:= -fstack-protector-strong
# Check bounds in common C library calls (requires -O1 or higher).
# Undefine first because some Linux distributions already set a value.
# Note: Apple's system headers ignore this setting for C++, so it has no effect on macOS.
HARDEN_CFLAGS	+= -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=2
# Enable inexpensive bounds checks in the GNU C++ standard library
HARDEN_CFLAGS	+= -D_GLIBCXX_ASSERTIONS
# Generate code that can be loaded at a randomized address
HARDEN_CFLAGS	+= -fPIE

# These options are Linux-only; macOS builds are PIE by default
HARDEN_LDFLAGS	:=
ifeq ($(shell uname -s),Linux)
# Prevent large stack allocations from skipping the guard page
HARDEN_CFLAGS	+= -fstack-clash-protection
# Link as PIE, make relocations read-only, and disallow an executable stack
HARDEN_LDFLAGS	+= -pie -Wl,-z,relro,-z,now -Wl,-z,noexecstack
endif

all:
	-@ echo ""
	-@ echo "Must specify a target"
	-@ echo "   ICC : Compile with Intel compiler stack"
	-@ echo "   GCC : Compile with GCC compiler stack"
	-@ echo ""


ICC:	$(SRC_FILES_CPP) $(SRC_FILES_C)
	mpiicpx -std=c++20 -O3 -fp-model=precise $(WARN_FLAGS) $(HARDEN_CFLAGS) -I$(INCLUDE_DIR) $(SRC_FILES_CPP) $(HARDEN_LDFLAGS) -o OstrichMPI
	rm -f *.o

GCC:	$(SRC_FILES_CPP) $(SRC_FILES_C)
	mpic++ -std=c++20 -O3 $(WARN_FLAGS) $(HARDEN_CFLAGS) -I$(INCLUDE_DIR) $(SRC_FILES_CPP) $(HARDEN_LDFLAGS) -o OstrichMPI
	rm -f *.o

clean:
	rm -f *.o

