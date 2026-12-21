# Makefile -- RNAcola v4 C project
#
# Produces a single executable:
#   rnacola-c    unified entry point: check / clscore / community / go-annotate / local-annotate / run
#
# Stage 1 colocalization (clscore.c) is built in: at compile time
# src/clscore_stage1.c renames clscore.c's main() to clscore_main()
# and links it with this project. So no separate clscore executable is built,
# and run no longer fork/execs a subprocess.
#
# Build:
#   make            default -O3
#   make DEBUG=1    with debug symbols, no optimization
#   make clean
#
# NOTE: do not enable -ffast-math, or floating-point results will differ slightly from the Python version.
#
# go-annotate needs libcurl (to send DAVID SOAP requests). Uses the conda copy by default:
#   make CURL_PREFIX=/usr/local
# If curl.h cannot be found, go-annotate is compiled as an "unavailable" stub,
# while the other subcommands still work normally.

CC      ?= gcc
CFLAGS  ?= -O3 -std=c11 -Wall -Wextra -ffp-contract=off
LDFLAGS ?=
LIBS    ?= -lm

# ---- libcurl detection (for go-annotate) ----
# Prefer the prefix given by CURL_PREFIX; otherwise probe in the order conda -> system.
CURL_PREFIX ?= /mnt/dfc_data1/home/linyusen/miniconda

CURL_HDR := $(firstword $(wildcard \
              $(CURL_PREFIX)/include/curl/curl.h \
              /usr/include/curl/curl.h \
              /usr/local/include/curl/curl.h))

CURL_LIB := $(firstword $(wildcard \
              $(CURL_PREFIX)/lib/libcurl.so \
              $(CURL_PREFIX)/lib/libcurl.so.4 \
              $(CURL_PREFIX)/lib64/libcurl.so \
              /usr/lib/x86_64-linux-gnu/libcurl.so \
              /usr/lib/libcurl.so \
              /usr/local/lib/libcurl.so))

ifneq ($(CURL_HDR),)
  ifneq ($(CURL_LIB),)
    HAVE_CURL := 1
    CURL_DIR := $(patsubst %/include/curl/curl.h,%,$(CURL_HDR))
    CURL_CFLAGS := -I$(CURL_DIR)/include
    CURL_LDFLAGS := -L$(dir $(CURL_LIB)) -Wl,-rpath,$(dir $(CURL_LIB))
    CURL_LIBS := -lcurl
  endif
endif

ifeq ($(HAVE_CURL),1)
  CFLAGS  += $(CURL_CFLAGS) -DHAVE_CURL=1
  LDFLAGS += $(CURL_LDFLAGS)
  LIBS    += $(CURL_LIBS)
endif

ifeq ($(DEBUG),1)
  CFLAGS := -O0 -g -std=c11 -Wall -Wextra
endif

# Thread support
ifeq ($(OS),Windows_NT)
  LIBS +=
  EXE := .exe
else
  CFLAGS += -pthread
  LIBS   += -pthread
  EXE :=
endif

# Directories
SRC_DIR   := src
BUILD_DIR := build
BIN_DIR   := bin

# Location of clscore.c: prefer the copy in this directory (with --gene-col etc. extensions),
# otherwise fall back to the one in the repository root. src/clscore_stage1.c has #include "../clscore.c",
# so the file actually compiled is always ./clscore.c in this directory.
CLSCORE_SRC := $(firstword $(wildcard ./clscore.c ../clscore.c))

# Source files of the unified entry point (with Stage 1 built in)
MAIN_SRCS := $(SRC_DIR)/main.c \
             $(SRC_DIR)/common.c \
             $(SRC_DIR)/check.c \
             $(SRC_DIR)/community.c \
             $(SRC_DIR)/local.c \
             $(SRC_DIR)/leiden.c \
             $(SRC_DIR)/stats.c \
             $(SRC_DIR)/clscore_stage1.c

# go-annotate: compile the real implementation if libcurl is available, else a stub that only errors
ifeq ($(HAVE_CURL),1)
  MAIN_SRCS += $(SRC_DIR)/go.c
else
  MAIN_SRCS += $(SRC_DIR)/go_stub.c
endif

MAIN_OBJS := $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(MAIN_SRCS))

TARGETS := $(BIN_DIR)/rnacola-c$(EXE)

.PHONY: all clean dirs info test

all: dirs $(TARGETS)
	@echo ""
	@echo "Build complete:"
	@ls -1 $(BIN_DIR)/

dirs:
	@mkdir -p $(BUILD_DIR) $(BIN_DIR)

info:
	@echo "CC          = $(CC)"
	@echo "CFLAGS      = $(CFLAGS)"
	@echo "LDFLAGS     = $(LDFLAGS)"
	@echo "LIBS        = $(LIBS)"
	@echo "HAVE_CURL   = $(if $(HAVE_CURL),yes ($(CURL_HDR)),no -- go-annotate unavailable)"
	@echo "CLSCORE_SRC = $(CLSCORE_SRC)  (embedded)"
	@echo "TARGETS     = $(TARGETS)"

# ---- Unit tests (statistics layer) ----
# Output format allows item-by-item comparison with scipy / statsmodels on the Python side
test: dirs
	$(CC) $(CFLAGS) -I $(SRC_DIR) tests/test_stats.c $(SRC_DIR)/stats.c $(SRC_DIR)/common.c -o $(BUILD_DIR)/test_stats $(LDFLAGS) $(LIBS)
	@$(BUILD_DIR)/test_stats

# ---- Unified entry point ----

$(BIN_DIR)/rnacola-c$(EXE): $(MAIN_OBJS)
	$(CC) $(CFLAGS) $(MAIN_OBJS) -o $@ $(LDFLAGS) $(LIBS)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | dirs
	$(CC) $(CFLAGS) -c $< -o $@

# Header dependencies
$(BUILD_DIR)/main.o:      $(SRC_DIR)/common.h $(SRC_DIR)/check.h $(SRC_DIR)/community.h $(SRC_DIR)/local.h $(SRC_DIR)/go.h $(SRC_DIR)/clscore.h
$(BUILD_DIR)/check.o:     $(SRC_DIR)/check.h $(SRC_DIR)/common.h
$(BUILD_DIR)/community.o: $(SRC_DIR)/community.h $(SRC_DIR)/common.h $(SRC_DIR)/leiden.h
$(BUILD_DIR)/local.o:     $(SRC_DIR)/local.h $(SRC_DIR)/common.h $(SRC_DIR)/stats.h
$(BUILD_DIR)/leiden.o:    $(SRC_DIR)/leiden.h $(SRC_DIR)/common.h
$(BUILD_DIR)/stats.o:     $(SRC_DIR)/stats.h $(SRC_DIR)/common.h
$(BUILD_DIR)/common.o:    $(SRC_DIR)/common.h
$(BUILD_DIR)/go.o:        $(SRC_DIR)/go.h $(SRC_DIR)/common.h
$(BUILD_DIR)/go_stub.o:   $(SRC_DIR)/go.h
# clscore_stage1.c pulls in clscore.c via #include, so clscore.c changes require a rebuild
$(BUILD_DIR)/clscore_stage1.o: $(SRC_DIR)/clscore.h $(CLSCORE_SRC)

# ---- Stage 1 (built into rnacola-c, no separate binary anymore) ----

clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR)