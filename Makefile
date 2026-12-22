# Makefile -- RNAcola v6 C project
#
# Produces a single executable:
#   rnacola-c    clscore only: Stage 1 gene-pair colocalization
#
# v6 deliberately keeps the C side minimal. Community detection, GO
# enrichment, localization enrichment and plotting are Python-only, so there
# is no libcurl dependency and no Leiden / stats code here. The Python CLI
# (`rnacola clscore`) calls this binary automatically for the heavy inner loop.
#
# Stage 1 colocalization (clscore.c) is built in: at compile time
# src/clscore_stage1.c renames clscore.c's main() to clscore_main() and links
# it with this project. So no separate clscore executable is built, and there
# is no fork/exec subprocess.
#
# Build:
#   make            default -O3
#   make DEBUG=1    with debug symbols, no optimization
#   make clean
#
# NOTE: do not enable -ffast-math, or floating-point results will differ
# slightly from the Python version.

CC      ?= gcc
CFLAGS  ?= -O3 -std=c11 -Wall -Wextra -ffp-contract=off
LDFLAGS ?=
LIBS    ?= -lm

ifeq ($(DEBUG),1)
  CFLAGS := -O0 -g -std=c11 -Wall -Wextra
endif

# Thread support (clscore uses one thread per --n-workers)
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

# Location of clscore.c: it lives under src/ and is embedded by
# src/clscore_stage1.c via #include "clscore.c".
CLSCORE_SRC := $(SRC_DIR)/clscore.c

MAIN_SRCS := $(SRC_DIR)/main.c \
             $(SRC_DIR)/clscore_stage1.c

MAIN_OBJS := $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(MAIN_SRCS))

TARGETS := $(BIN_DIR)/rnacola-c$(EXE)

.PHONY: all clean dirs info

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
	@echo "CLSCORE_SRC = $(CLSCORE_SRC)  (embedded)"
	@echo "TARGETS     = $(TARGETS)"
	@echo "subcommands = clscore"

# ---- Unified entry point ----

$(BIN_DIR)/rnacola-c$(EXE): $(MAIN_OBJS)
	$(CC) $(CFLAGS) $(MAIN_OBJS) -o $@ $(LDFLAGS) $(LIBS)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | dirs
	$(CC) $(CFLAGS) -c $< -o $@

# Header dependencies
$(BUILD_DIR)/main.o: $(SRC_DIR)/clscore.h
# clscore_stage1.c pulls in clscore.c via #include, so clscore.c changes require a rebuild
$(BUILD_DIR)/clscore_stage1.o: $(SRC_DIR)/clscore.h $(CLSCORE_SRC)

clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR)
