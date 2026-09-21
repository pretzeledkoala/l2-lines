HOMEBREW_PREFIX ?= $(shell brew --prefix 2>/dev/null)
GMP_PREFIX ?= $(shell brew --prefix gmp 2>/dev/null)
MPFR_PREFIX ?= $(shell brew --prefix mpfr 2>/dev/null)

CXX ?= clang++
CPPFLAGS ?= -I. -isystem $(HOMEBREW_PREFIX)/include -isystem $(GMP_PREFIX)/include -isystem $(MPFR_PREFIX)/include
CXXFLAGS ?= -O3 -DNDEBUG -std=c++20 -Wall -Wextra -Werror -fno-fast-math -fno-math-errno -fno-trapping-math
LDFLAGS ?= -L$(HOMEBREW_PREFIX)/lib -L$(GMP_PREFIX)/lib -L$(MPFR_PREFIX)/lib -Wl,-rpath,$(GMP_PREFIX)/lib -Wl,-rpath,$(MPFR_PREFIX)/lib
MPFRLIBS ?= -lmpfr -lgmpxx -lgmp

VERIFIER_BIN := verification/bin/proof_replay
VERIFIER_SOURCE := verifier/main.cpp
VERIFIER_HEADERS := $(wildcard verifier/*.hpp)

native-checker: $(VERIFIER_BIN)

verification/bin:
	mkdir -p "$@"

$(VERIFIER_BIN): $(VERIFIER_SOURCE) $(VERIFIER_HEADERS) | verification/bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(VERIFIER_SOURCE) $(LDFLAGS) $(MPFRLIBS) -llzma -o "$@"

verify: native-checker
	./verify_release.sh

clean:
	rm -f $(VERIFIER_BIN)

.PHONY: native-checker verify clean
