# the parts of -ffast-math that keep the results the same as those of photo.wasm:
# no reassociation, no reciprocals instead of division and no fused multiply-add
CFLAGS = -std=c99 -W -Wall -O3 -fno-math-errno -fno-trapping-math -fno-signed-zeros -ffinite-math-only -ffp-contract=off
# CFLAGS += -g -fsanitize=address
WASM_CC = clang
WASM_CFLAGS = --target=wasm32 -std=c99 -W -Wall -O3 -ffreestanding -nostdlib -mbulk-memory
WASM_LDFLAGS = -Wl,--no-entry -Wl,--max-memory=4294967296 -Wl,-z,stack-size=1048576

.PHONY: all test check wasm clean

all: encode decode

test: encode decode
	./encode input.pnm - | ./decode - output.pnm
	compare -verbose -metric PSNR input.pnm output.pnm /dev/null ; true

check: encode decode photo.wasm
	./decode rick.photo check.ppm
	./encode check.ppm check.photo
	./decode check.photo check.pnm
	node check.mjs check.ppm check.photo check.pnm 0 -1
	./encode check.ppm check.photo 65536
	./encode check.ppm check.cut 4096
	test $$(wc -c < check.cut) -eq 4096
	cmp -n 4096 check.photo check.cut
	./decode check.cut check.pnm
	node check.mjs check.ppm check.cut check.pnm 4096 -1
	./decode check.cut check.pnm 4800
	node check.mjs check.ppm check.cut check.pnm 4096 4800
	head -c 8 check.photo > check.cut
	! ./decode check.cut check.pnm
	! ./encode check.ppm check.cut 8
	rm -f check.photo check.pnm check.ppm check.cut
	@echo "all checks passed"

wasm: photo.wasm

photo.wasm: wasm.c *.h
	$(WASM_CC) $(WASM_CFLAGS) $(WASM_LDFLAGS) $< -o $@

%: %.c *.h
	$(CC) $(CFLAGS) $< -o $@

clean:
	rm -f encode decode photo.wasm check.photo check.pnm check.ppm check.cut
