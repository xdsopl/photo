CFLAGS = -std=c99 -W -Wall -O3 -ffast-math
# CFLAGS += -g -fsanitize=address

.PHONY: all test check clean

all: encode decode

test: encode decode
	./encode input.pnm - | ./decode - output.pnm
	compare -verbose -metric PSNR input.pnm output.pnm /dev/null ; true

check: encode decode
	./decode rick.photo check.ppm
	./encode check.ppm check.photo 65536
	./encode check.ppm check.cut 4096
	test $$(wc -c < check.cut) -eq 4096
	cmp -n 4096 check.photo check.cut
	./decode check.cut check.pnm
	./decode check.photo check.pnm 4800
	head -c 8 check.photo > check.cut
	! ./decode check.cut check.pnm
	! ./encode check.ppm check.cut 8
	rm -f check.photo check.pnm check.ppm check.cut
	@echo "all checks passed"

%: %.c *.h
	$(CC) $(CFLAGS) $< -o $@

clean:
	rm -f encode decode check.photo check.pnm check.ppm check.cut
