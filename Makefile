# Portable serial build — needs GSL (brew install gsl / libgsl-dev)

CC      ?= gcc
CFLAGS  ?= -Wall -g -std=c99
LDFLAGS ?= -lm

# Prefer gsl-config; fall back to Homebrew prefix on macOS
GSL_CFLAGS := $(shell gsl-config --cflags 2>/dev/null)
GSL_LIBS   := $(shell gsl-config --libs 2>/dev/null)
ifeq ($(strip $(GSL_CFLAGS)$(GSL_LIBS)),)
  BREW_GSL := $(shell brew --prefix gsl 2>/dev/null)
  ifneq ($(BREW_GSL),)
    GSL_CFLAGS := -I$(BREW_GSL)/include
    GSL_LIBS   := -L$(BREW_GSL)/lib -lgsl -lgslcblas
  else
    GSL_LIBS := -lgsl -lgslcblas
  endif
endif

CFLAGS  += $(GSL_CFLAGS)
LDFLAGS += $(GSL_LIBS)

OBJECTS = main.o utils.o path.o pso.o
TARGET  = prog

.PHONY: all clean test

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

test: all
	./$(TARGET) sphere

clean:
	$(RM) $(OBJECTS) $(TARGET) *.dat *.out
