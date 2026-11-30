#   csrnatss: a standalone port of HOMER's csRNA-seq TSS caller
#   Copyright (C) 2026  Benjamin Jean-Marie Tremblay
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this program.  If not, see <https://www.gnu.org/licenses/>.

# zlib is linked dynamically (-lz). To use one outside the default search
# path, e.g. from a conda environment, pass its locations:
#   make CPPFLAGS=-I$$CONDA_PREFIX/include LDFLAGS="-L$$CONDA_PREFIX/lib -Wl,-rpath,$$CONDA_PREFIX/lib"
#
# Never add -ffast-math or -ffp-contract=off/fast here: matching HOMER's
# output to the last digit relies on the compiler's default floating point
# behaviour, which is what HOMER itself is built with.

.PHONY: release debug test clean install uninstall

CC      ?=cc
CFLAGS  +=-std=gnu99 -Isrc
LDLIBS  +=-lz -lm
PREFIX  ?=/usr/local
BINDIR  ?=bin
TESTDIR  =./tests

release: CFLAGS+=-DNDEBUG -O3
release: csrnatss

debug: CFLAGS+=-g3 -Og -Wall -Wextra -Wno-sign-compare \
	-fsanitize=address,undefined -fno-omit-frame-pointer -DDEBUG
debug: LDFLAGS+=-fsanitize=address,undefined
debug: csrnatss

objects := $(patsubst %.c,%.o,$(wildcard src/*.c))
headers := $(wildcard src/*.h)

src/%.o: src/%.c $(headers)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

csrnatss: $(objects)
	$(CC) $(CFLAGS) $(LDFLAGS) $(objects) -o $@ $(LDLIBS)

# run.sh compares `findpeaks` with HOMER's findPeaks, run_call.sh compares
# `call` with findcsRNATSS.pl. Both need HOMER on the PATH.
test: csrnatss
	bash $(TESTDIR)/run.sh
	bash $(TESTDIR)/run_call.sh

clean:
	-rm -f ./src/*.o ./csrnatss

install: csrnatss
	install -p ./csrnatss $(PREFIX)/$(BINDIR)

uninstall:
	-rm -f $(PREFIX)/$(BINDIR)/csrnatss
