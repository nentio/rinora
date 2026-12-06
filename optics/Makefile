# Zero-dependency build: the PoC is compiled with plain `rustc`, so it needs no
# Cargo manifest and cannot pull in external crates.

RUSTC ?= rustc
FLAGS := --edition 2024 -O
OUT   := ../target/optics
SRC   := src/main.rs $(wildcard src/*.rs)

.PHONY: build test lint run validate clean

build: $(OUT)/optics

$(OUT)/optics: $(SRC)
	@mkdir -p $(OUT)
	$(RUSTC) $(FLAGS) -o $@ src/main.rs

$(OUT)/optics-tests: $(SRC)
	@mkdir -p $(OUT)
	$(RUSTC) $(FLAGS) --test -o $@ src/main.rs

test: $(OUT)/optics-tests
	$(OUT)/optics-tests

lint:
	@mkdir -p $(OUT)
	clippy-driver --edition 2024 -D warnings -o $(OUT)/clippy src/main.rs
	clippy-driver --edition 2024 -D warnings --test -o $(OUT)/clippy-tests src/main.rs
	rustfmt --edition 2024 --check src/main.rs

run: build
	$(OUT)/optics simulate $(ARGS)

validate: build
	$(OUT)/optics validate

clean:
	rm -rf $(OUT)
