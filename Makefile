# Makefile -- 1D silicon PN junction simulator
#
#   make            build ./pnsim
#   make test       build and run the test suite
#   make run        run all simulations (CSV into results/)
#   make plot       make PNG plots from the CSV (needs numpy + matplotlib)
#   make everything build, test, run, plot
#   make clean      remove build products (keeps results/ and plots/)

CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Wshadow -Wconversion \
           -Wno-sign-conversion
LDLIBS  = -lm
PYTHON  ?= python3

BUILD   = build
SRC     = src
LIBSRC  = params.c scaling.c tridiag.c device.c poisson.c equilibrium.c \
          analysis.c output.c continuity.c gummel.c diode.c sweep.c \
          material.c study.c
LIBOBJ  = $(addprefix $(BUILD)/,$(LIBSRC:.c=.o))
HDRS    = $(wildcard $(SRC)/*.h)

.PHONY: all test run plot everything clean

all: pnsim

everything: test run plot

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/%.o: $(SRC)/%.c $(HDRS) | $(BUILD)
	$(CC) $(CFLAGS) -c $< -o $@

pnsim: $(LIBOBJ) $(BUILD)/main.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDLIBS)

$(BUILD)/test_stage1.o: tests/test_stage1.c tests/testlib.h $(HDRS) | $(BUILD)
	$(CC) $(CFLAGS) -I$(SRC) -c $< -o $@

$(BUILD)/test_stage1: $(LIBOBJ) $(BUILD)/test_stage1.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDLIBS)

$(BUILD)/test_stage2.o: tests/test_stage2.c tests/testlib.h $(HDRS) | $(BUILD)
	$(CC) $(CFLAGS) -I$(SRC) -c $< -o $@

$(BUILD)/test_stage2: $(LIBOBJ) $(BUILD)/test_stage2.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDLIBS)

$(BUILD)/test_stage3.o: tests/test_stage3.c tests/testlib.h $(HDRS) | $(BUILD)
	$(CC) $(CFLAGS) -I$(SRC) -c $< -o $@

$(BUILD)/test_stage3: $(LIBOBJ) $(BUILD)/test_stage3.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDLIBS)

test: $(BUILD)/test_stage1 $(BUILD)/test_stage2 $(BUILD)/test_stage3
	./$(BUILD)/test_stage1
	./$(BUILD)/test_stage2
	./$(BUILD)/test_stage3

run: pnsim
	./pnsim equilibrium --out results
	./pnsim refine      --out results
	./pnsim iv --srh 0  --out results
	./pnsim iv --srh 1  --out results
	./pnsim cv          --out results
	./pnsim bias --V 0.5  --srh 1 --out results
	./pnsim bias --V -2.0 --srh 1 --out results
	./pnsim ni           --out results
	./pnsim study-T      --out results
	./pnsim study-doping --out results
	./pnsim iv-T         --out results

plot:
	$(PYTHON) scripts/plot_results.py --results results --plots plots


clean:
	rm -rf $(BUILD) pnsim
