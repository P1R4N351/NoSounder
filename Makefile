# SPDX-License-Identifier: AGPL-3.0-or-later
CC      ?= cc
CFLAGS  := -std=c11 -O2 -Wall -Wextra -Werror -Iinclude
NS_CF   := -std=c11 -O2 -Wall -Wextra -Werror -Wconversion -Iinclude
ASAN_CF := -std=c11 -O1 -g -Wall -Wextra -Werror -fsanitize=address,undefined -fno-omit-frame-pointer -Iinclude
SRC_BASE := src/novsa_dsp.c src/novsa_sync.c
SRC_NS   := src/nosounder_phy.c src/nosounder_chan.c
SRC      := $(SRC_BASE) $(SRC_NS)
CLI      := tools/nosounder_verify.c
OBJS_BASE := $(SRC_BASE:.c=.o)
OBJS_NS   := $(SRC_NS:.c=.o)
OBJS      := $(OBJS_BASE) $(OBJS_NS)

.PHONY: all clean check

all: nosounder_verify nosounder_verify_asan

$(OBJS_BASE): %.o: %.c include/novsa.h
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJS_NS): %.o: %.c include/nosounder.h include/novsa.h
	$(CC) $(NS_CF) -c -o $@ $<

nosounder_verify: $(OBJS) $(CLI)
	$(CC) $(NS_CF) -o $@ $(CLI) $(OBJS) -lm

nosounder_verify_asan: $(SRC) $(CLI)
	$(CC) $(ASAN_CF) -o $@ $(CLI) $(SRC) -lm

check: all
	@python3 -c 'import re, sys; files=["src/nosounder_phy.c","src/nosounder_chan.c","tools/nosounder_verify.c"]; bad=0; wh=0; al=0; \
	exec("""\nfor f in files:\n s=open(f).read()\n wh += len(re.findall(r"\\bwhile\\s*\\(", s))\n if f.startswith("src/"): al += len(re.findall(r"\\b(malloc|calloc|realloc|free)\\s*\\(", s))\n depth=0; start=0; cur=""\n for i,ln in enumerate(s.splitlines(),1):\n  if depth==0 and re.match(r"^(?:static\\s+)?[A-Za-z_][\\w\\s\\*]*\\b([A-Za-z_]\\w*)\\s*\\(", ln) and not ln.strip().endswith(";"): cur=ln.strip(); start=i\n  depth += ln.count("{") - ln.count("}")\n  if depth==0 and cur and "}" in ln:\n   cnt = i - start + 1\n   if cnt > 60: print("  LONG", f, start, cnt, cur); bad+=1\n   cur=""\n"""); \
	print(f"P10_FN_LEN_CHECK bad={bad} while={wh} alloc={al}"); sys.exit(1 if (bad or wh or al) else 0)'
	@nm $(OBJS) | awk '$$2 ~ /^[bBdD]$$/ { print; n++ } END { print "STATIC_DATA_BSS_COUNT", n+0; exit (n>0) }'
	python3 tests/independent_sounder_ref.py --bin ./nosounder_verify
	python3 tests/independent_sounder_ref.py --bin ./nosounder_verify_asan

clean:
	rm -f $(OBJS) nosounder_verify nosounder_verify_asan

.PHONY: tx_test
tx_test:
	$(CC) -std=c11 -O1 -g -Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow -fsanitize=address,undefined -Iinclude src/softsim_gate.c src/nosounder_bidir.c tests/test_tx_variant.c -lm -o /tmp/NoSounder_tx_test
	/tmp/NoSounder_tx_test
	rm -f /tmp/NoSounder_tx_test
