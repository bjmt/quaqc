#   quaqc: QUick Atac-seq Quality Control
#   Copyright (C) 2024-2025  Benjamin Jean-Marie Tremblay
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

.PHONY: test install uninstall man release release-full debug profile clean mostlyclean

# User-adjustable variables
CC      ?=cc
CFLAGS  +=-std=gnu99
LDLIBS  +=-lm -lpthread
ZDIR    ?=./libs/zlib
HTSDIR  ?=./libs/htslib
BWDIR   ?=./libs/libBigWig
BW_ZLEVEL ?=3
DEFLDIR ?=./libs/libdeflate
PREFIX  ?=/usr/local
BINDIR  ?=bin
MANDIR  ?=share/man/man1
TESTDIR  =./test

debug: CFLAGS+=-g3 -Og -Wall -Wextra -Wdouble-promotion -Wno-sign-compare \
	-fsanitize=address,undefined -fno-omit-frame-pointer -DDEBUG
debug: quaqc

profile: CFLAGS+=-fprofile-instr-generate -fcoverage-mapping
profile: release

release: CFLAGS+=-DNDEBUG -O3 -flto
# release: LDFLAGS+=-dead_strip
release: quaqc

release-full: libz libdeflate libhts release

ZOPS=
ZLIB=

HTSOPS=
HTSLIB=
HTS_CPPFLAGS=
HTS_LDFLAGS=
DEFLATELIB=

ifneq ($(native),)
	CFLAGS+=-march=native
	HTSOPS+=CFLAGS=-march=native
endif

ifeq ($(with_lzma),)
	HTSOPS+=--disable-lzma
else
	LDLIBS+=-llzma
endif

ifeq ($(with_bz2),)
	HTSOPS+=--disable-bz2
else
	LDLIBS+=-lbz2
endif

ifeq ($(with_curl),)
	HTSOPS+=--disable-libcurl
else
	LDLIBS+=-lcurl
ifneq ($(shell uname -s),Darwin)
        LDLIBS+=-lssl -lcrypto
endif
endif

# libdeflate: bundled and static by default; no_deflate=1 to build without it,
# deflate_dyn=1 (or with_deflate=1) to use a system shared library instead.
ifneq ($(with_deflate),)
	deflate_dyn=1
endif
ifneq ($(no_deflate),)
	HTSOPS+=--without-libdeflate
else ifneq ($(deflate_dyn),)
	HTSOPS+=--with-libdeflate
	LDLIBS+=-ldeflate
else
	HTSOPS+=--with-libdeflate
	HTS_CPPFLAGS+=-I$(abspath $(DEFLDIR))
	HTS_LDFLAGS+=-L$(abspath $(DEFLDIR))
	DEFLATELIB=$(DEFLDIR)/libdeflate.a
endif

# libBigWig: bundled and compiled with quaqc by default; bw_dyn=1 to link a
# system-wide shared library instead.
ifeq ($(bw_dyn),)
	BW_INC=-I$(BWDIR)
	BWOBJ=$(patsubst %.c,%.o,$(wildcard $(BWDIR)/*.c))
else
	LDLIBS+=-lBigWig
endif

ifeq ($(z_dyn),)
	BW_ZINC=-I$(ZDIR)
	HTS_CPPFLAGS+=-I$(abspath $(ZDIR))
	HTS_LDFLAGS+=-L$(abspath $(ZDIR))
	ZLIB=$(ZDIR)/libz.a
else
	LDLIBS+=-lz
endif

ifeq ($(hts_dyn),)
	HTSLIB=$(HTSDIR)/libhts.a
else
	LDLIBS+=-lhts
	DEFLATELIB=
endif

# libBigWig uses libdeflate for its (zlib-format) blocks whenever quaqc links it.
ifneq ($(DEFLATELIB),)
	BW_DEFL=-DBW_LIBDEFLATE -I$(DEFLDIR)
else ifneq ($(deflate_dyn),)
	BW_DEFL=-DBW_LIBDEFLATE
endif

HTSOPS+=CPPFLAGS="$(HTS_CPPFLAGS)" LDFLAGS="$(HTS_LDFLAGS)"

libz/libz.a:
	(cd $(ZDIR) && ./configure --prefix=./ --static)
	$(MAKE) -C $(ZDIR)

libz: libz/libz.a

DEFLSRC := $(wildcard $(DEFLDIR)/lib/*.c $(DEFLDIR)/lib/*/cpu_features.c)

$(DEFLDIR)/lib/%.o: $(DEFLDIR)/lib/%.c
	$(CC) -O2 -I$(DEFLDIR) -c $< -o $@

$(DEFLDIR)/libdeflate.a: $(DEFLSRC:.c=.o)
	$(AR) rcs $@ $^

libdeflate: $(DEFLDIR)/libdeflate.a

libhts/libhts.a: $(DEFLATELIB)
	(cd $(HTSDIR) && ./configure $(HTSOPS))
	$(MAKE) -C $(HTSDIR) lib-static

libhts: libhts/libhts.a

clean/libz:
	-$(MAKE) -C $(ZDIR) clean

clean/libhts:
	$(MAKE) -C $(HTSDIR) clean

clean/libdeflate:
	-rm -f $(DEFLDIR)/lib/*.o $(DEFLDIR)/lib/*/*.o $(DEFLDIR)/libdeflate.a

clean/quaqc:
	-rm -f ./src/*.o ./src/*.d $(BWDIR)/*.o
	-rm -f ./quaqc

clean: clean/libz clean/libdeflate clean/libhts clean/quaqc

mostlyclean/quaqc:
	-rm -f ./src/*.o ./src/*.d $(BWDIR)/*.o

mostlyclean: clean/libz clean/libdeflate clean/libhts mostlyclean/quaqc

# -MMD -MP track header dependencies (kept out of CFLAGS so overrides keep them).
src/%.o: src/%.c
	$(CC) $(CFLAGS) $(BW_INC) -MMD -MP -c $< -o $@

# Bundled third-party code: local files only (no curl), and no warnings.
$(BWDIR)/%.o: $(BWDIR)/%.c
	$(CC) $(CFLAGS) $(BW_ZINC) $(BW_DEFL) -DNOCURL -DBW_ZLEVEL=$(BW_ZLEVEL) -w -c $< -o $@

objects := $(patsubst %.c,%.o,$(wildcard src/*.c))

-include $(objects:.o=.d)

# Bundled libraries are not prerequisites, so `make install` after a
# hts_dyn=1 build (as in Bioconda) does not try to relink against them.
quaqc: $(objects) $(BWOBJ)
	$(CC) $(CFLAGS) $(LDFLAGS) $(objects) $(BWOBJ) -o $@ $(HTSLIB) $(DEFLATELIB) $(ZLIB) $(LDLIBS)

test: quaqc
	(cd $(TESTDIR) && bash test.sh)

man: doc/quaqc.1.md
	pandoc --standalone --to man doc/quaqc.1.md -o doc/quaqc.1

# Installs the existing binary rather than rebuilding it, as the build options
# (e.g. hts_dyn=1 bw_dyn=1) are not repeated here.
install:
	@test -f ./quaqc || { echo "Build quaqc first, e.g. with 'make release-full'."; exit 1; }
	install -p ./quaqc $(PREFIX)/$(BINDIR)
	install -p ./doc/quaqc.1 $(PREFIX)/$(MANDIR)

uninstall:
	-rm -f $(PREFIX)/$(BINDIR)/quaqc
	-rm -f $(PREFIX)/$(MANDIR)/quaqc.1

