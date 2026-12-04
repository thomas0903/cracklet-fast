## AVX2 version of the sweep, huge pages for the engine

Two changes to the engine of 06, one commit each. Where the compiler and the linker accept `target_clones` (x86-64 ELF), the sweep is built for baseline x86-64 and for x86-64-v3 (AVX2, FMA), and the loader picks one. On Linux the engine asks for transparent huge pages for its large arrays before it touches them.

Speed (production cases, 256x256, 16 cores, against the branch below): 1.26 to 1.37 times faster on one thread; on 16 threads 1.08 times on the rough surface and no measurable change on the other two.

What a user sees: `-DCRACKLET_HAVE_TARGET_CLONES=OFF` builds the baseline only (ThreadSanitizer builds need it). `CRACKLET_HUGE_PAGES=0`, read when the first engine is built, turns the hint off for machines with fragmented memory, where it costs set-up time.

Results: huge pages change no result. On an AVX2 machine with GCC 13, the AVX2 version changes the same 27 restart files by at most 3.2e-13; built without clones, the branch writes the bytes of 06. Under Intel SDE, an AVX2 and an AVX-512 CPU give the same bits.

How to check: build once with `-DCRACKLET_HAVE_TARGET_CLONES=OFF` and compare the test outputs with the default build (the fork used [`tools/compare_test_outputs.sh`](https://github.com/thomas0903/cracklet-fast/blob/main/tools/compare_test_outputs.sh)).

Size: library +78 -5 lines, tests none, in 2 commits.
Needs: 06.
