## Dumpers write their values in a few large writes

The values of a text dump are formatted into a 64 KB buffer and written in a few calls, reals with `std::to_chars` where the standard library has it for doubles; a stream whose state a program changed (locale, flags, width) gets every value inserted as before. A binary dump of contiguous values is one write. `endl` also flushes binary files, so a file holds complete dumps while the dumper is open.

Speed: One dump of a field of 65,536 values, on a 16-core machine: text 3.5 times faster (14 ms down to 3.9 ms), binary 3.6 to 4.4 times (1.1 to 1.4 ms down to 0.31 ms). No measurable change on the production cases, which dump rarely.

What a user sees: the same file bytes; binary files complete after each dump.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads.

How to check: `ctest -R DumperOutput`: text dumps equal what the stream writes, binary dumps the raw values, changed streams fall back, a binary file is complete after `endl`.

Size: library +144 -10 lines, tests +130 -1, in 1 commit.
Needs: 12 in the stack. Can be taken after 02.
