# Makefile for the C controller library
CC      ?= cc
CFLAGS  ?= -std=c99 -O2 -Wall -Wextra -Wpedantic
LDLIBS  := -lm

.PHONY: all run test clean

all: demo test_controllers

demo: demo.c controllers.c controllers.h
	$(CC) $(CFLAGS) -o $@ demo.c controllers.c $(LDLIBS)

test_controllers: test_controllers.c controllers.c controllers.h
	$(CC) $(CFLAGS) -o $@ test_controllers.c controllers.c $(LDLIBS)

run: demo
	./demo

test: test_controllers
	./test_controllers

clean:
	rm -f demo test_controllers
