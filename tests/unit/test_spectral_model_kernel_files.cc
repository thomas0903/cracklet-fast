// Names of the kernel files a model reads at initModel.
//
// A model reads three kernel files per side, named after the side's Poisson
// ratio: nu_.35_h11.dat for nu = 0.35, and nu_.35_h11b.dat on the bottom side
// of a model with two different materials. The name of the bottom side must
// not depend on that of the top side, also when the two ratios print a
// different number of digits (0.35 gives "35", 0.05 gives "5").
//
// The repository ships kernel files for nu = 0.33 and 0.35 only, both of two
// digits. The tests write the files of nu = 0.05 themselves: copies of those
// of 0.35 with the Poisson ratio of the header set to 0.05, which is all that
// initModel checks.
//
// Each test builds its model in a child process started afresh (death test
// style threadsafe: fork and exec), in a directory of its own that holds its
// kernel files. DataRegister is static, so a process can hold one model at a
// time.
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;

/* -------------------------------------------------------------------------- */
// Problems found by a check, written to std::cerr by runInChild
using Failures = std::vector<std::string>;

void expect(Failures &failures, bool condition, const std::string &what) {
  if (!condition)
    failures.push_back(what);
}

// Runs a check in the child process of a death test and exits with 0 if the
// check found no problem
void runInChild(Failures (*check)()) {
  Failures failures = check();
  for (const std::string &failure : failures)
    std::cerr << "FAILED: " << failure << std::endl;
  std::exit(failures.empty() ? 0 : 1);
}

/* -------------------------------------------------------------------------- */
const std::vector<std::string> kernel_names = {"h11", "h22", "k12"};

// Byte offset of the Poisson ratio in a kernel file: a record length (4
// bytes), the time cut (8), the number of samples (4), the sampling step (8)
// and cd/cs (8) come first (ConvolutionManager::KernelFunctor::loadKernelFromFile)
constexpr std::size_t nu_offset = 4 + 8 + 4 + 8 + 8;

// Copies the kernel files of nu = 0.35, shipped with the repository and found
// in the working directory of the tests, into dir under the name of the files
// of the given digits ("5" for nu = 0.05) and side, with nu set in the header.
// A source file that is missing or too short is a failure.
void writeKernelFiles(Failures &failures, const fs::path &dir, const std::string &digits,
                      Real nu, bool bottom) {
  for (const std::string &kernel : kernel_names) {
    const std::string source = "nu_.35_" + kernel + ".dat";
    std::ifstream in(source, std::ios::binary);
    std::vector<char> bytes((std::istreambuf_iterator<char>(in)),
                            std::istreambuf_iterator<char>());
    if (bytes.size() <= nu_offset + sizeof(Real)) {
      failures.push_back("kernel file " + source + " is missing or too short (" +
                         std::to_string(bytes.size()) + " bytes)");
      return;
    }
    std::memcpy(bytes.data() + nu_offset, &nu, sizeof(Real));
    const std::string name = "nu_." + digits + "_" + kernel + (bottom ? "b" : "") + ".dat";
    std::ofstream out(dir / name, std::ios::binary);
    out.write(bytes.data(), bytes.size());
  }
}

// Builds a 2D model with the Poisson ratios nu_top and nu_bot (printed with
// the digits top_digits and bot_digits in the file names) in a directory of
// its own and checks that initModel reads the kernel files of each side's
// ratio, in upstream's order.
Failures checkKernelFiles(Real nu_top, const std::string &top_digits, Real nu_bot,
                          const std::string &bot_digits, const std::string &dir) {
  Failures failures;
  fs::remove_all(dir);
  fs::create_directories(dir);
  writeKernelFiles(failures, dir, top_digits, nu_top, false);
  writeKernelFiles(failures, dir, bot_digits, nu_bot, true);
  if (!failures.empty())
    return failures;
  fs::current_path(dir);

  std::ostringstream printed;
  std::streambuf *stdout_buffer = std::cout.rdbuf(printed.rdbuf());
  SpectralModel model(32, 10, 1.0, nu_top, nu_bot, 71e9, 71e9, 3100, 3100, 5, 5,
                      "kernel file names", "./");
  model.initModel(0.2);
  std::cout.rdbuf(stdout_buffer);

  std::string expected;
  for (const std::string &kernel : kernel_names)
    expected += "Convolution kernel correctly loaded from nu_." + top_digits + "_" +
                kernel + ".dat\n";
  for (const std::string &kernel : kernel_names)
    expected += "Convolution kernel correctly loaded from nu_." + bot_digits + "_" +
                kernel + "b.dat\n";
  expect(failures, printed.str().find(expected) != std::string::npos,
         "expected the lines\n" + expected + "in the output\n" + printed.str());
  return failures;
}

// The bottom ratio prints fewer digits than the top one
Failures checkShorterBottomRatio() {
  return checkKernelFiles(0.35, "35", 0.05, "5", "kernel_files_shorter_bottom");
}

// The top ratio prints fewer digits than the bottom one
Failures checkShorterTopRatio() {
  return checkKernelFiles(0.05, "5", 0.35, "35", "kernel_files_shorter_top");
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(SpectralModelKernelFiles, BottomRatioWithFewerDigitsThanTop) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkShorterBottomRatio), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelKernelFiles, TopRatioWithFewerDigitsThanBottom) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkShorterTopRatio), ::testing::ExitedWithCode(0), "");
}
