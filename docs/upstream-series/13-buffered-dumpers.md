## Dumpers write their values in a few large writes

A text dump inserted each value into the stream and a binary dump wrote each value with its own call. The values of a dump are now formatted into a 64 KB buffer (`std::to_chars`, which gives the characters of the stream in the classic locale) and written in a few calls; a contiguous binary dump is one write. A stream that a program changed (locale, flags, width) gets each value inserted as before. `endl` also flushes binary files, so every file holds complete dumps.

Why: output-heavy runs spent much of their time in the dumpers; the fork has no number for this piece on the slimmed code.

What a user sees: faster output, the same bytes.

Results: bitwise identical to the branch before at 1 and 4 threads, output files included.
Speed and memory: faster dumps; memory unchanged.

How to review: `writeValues` and `streamMatchesFormatValue` in `src/data_dumper.cc`.

How to check: `ctest -R DumperOutput`: text dumps of edge cases and random bit patterns equal what the stream writes, binary dumps the raw values, changed streams fall back.
Size: 4 files, 257 lines added, 11 removed; 145 added in the library.
Tests: two tests in `tests/unit/test_data_dumper.cc`.
Depends on: 12 in the stack; it needs only 01 and 02.
Brings on its own: faster output.
