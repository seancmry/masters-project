# Portable MPI + OpenMP build — needs mpicc, OpenMP, GSL

MPICC      ?= mpicc
MPICCFLAGS ?= -Wall -g -std=c99
OMP        ?= -fopenmp
LDFLAGS    ?= -lm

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

MPICCFLAGS += $(GSL_CFLAGS) $(OMP)
LDFLAGS    += $(GSL_LIBS)

OBJECTS = main.o utils.o path.o pso_mpi.o
TARGET  = prog

# Optional: SCOREP=1 make  (cluster instrumentation; needs scorep on PATH)
SCOREP ?= 0
ifeq ($(SCOREP),1)
  WRAP := scorep
endif

.PHONY: all clean test

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(WRAP) $(MPICC) $(MPICCFLAGS) -o $@ $^ $(LDFLAGS)

%.o: %.c
	$(WRAP) $(MPICC) $(MPICCFLAGS) -c -o $@ $<

test: all
	mpirun -n 2 ./$(TARGET) sphere

clean:
	$(RM) $(OBJECTS) $(TARGET) *.dat *.out
