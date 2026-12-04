// Names of the kernel files a bimaterial model reads at initModel.
//
// Each side reads three files named after its Poisson ratio: nu_.35_h11.dat
// for nu = 0.35 on top, nu_.5_h11b.dat for nu = 0.05 at the bottom. The name
// of the bottom side must not depend on that of the top side, also when the
// top ratio prints more digits.
//
// The repository ships the files of nu = 0.33 and 0.35 only. The test writes
// those of nu = 0.05: copies of the files of 0.35 with the Poisson ratio of
// the header set to 0.05, which is all that initModel checks. The model is
// built in a child process (death test style threadsafe: fork and exec), in a
// directory of its own that holds its kernel files.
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

const std::vector<std::string> kernel_names = {"h11", "h22", "k12"};
// Byte offset of the Poisson ratio in a kernel file: a record length (4
// bytes), the time cut (8), the number of samples (4), the sampling step (8)
// and cd/cs (8) come first (ConvolutionManager::KernelFunctor::loadKernelFromFile)
const std::size_t nu_offset = 4 + 8 + 4 + 8 + 8;

// Builds a model with nu = 0.35 on top and 0.05 at the bottom, and exits with
// 0 if initModel read the files of each side's ratio
void loadKernelsOfTwoRatios() {
  const std::string dir = "kernel_files_two_ratios";
  std::filesystem::create_directories(dir);
  const Real nu_bottom = 0.05;
  for (const std::string & kernel : kernel_names) {
    std::ifstream in("nu_.35_" + kernel + ".dat", std::ios::binary);
    std::vector<char> bytes{std::istreambuf_iterator<char>(in), {}};
    std::memcpy(bytes.data() + nu_offset, &nu_bottom, sizeof(Real));
    std::ofstream(dir + "/nu_.5_" + kernel + "b.dat", std::ios::binary).write(bytes.data(), bytes.size());
    std::filesystem::copy_file("nu_.35_" + kernel + ".dat", dir + "/nu_.35_" + kernel + ".dat",
                               std::filesystem::copy_options::overwrite_existing);
  }
  std::filesystem::current_path(dir);

  std::ostringstream printed;
  std::streambuf * stdout_buffer = std::cout.rdbuf(printed.rdbuf());
  SpectralModel model(32, 10, 1.0, 0.35, nu_bottom, 71e9, 71e9, 3100, 3100, 5, 5,
                      "kernel file names", "./");
  model.initModel(0.2);
  std::cout.rdbuf(stdout_buffer);

  std::string expected;
  for (const std::string & kernel : kernel_names)
    expected += "Convolution kernel correctly loaded from nu_.35_" + kernel + ".dat\n";
  for (const std::string & kernel : kernel_names)
    expected += "Convolution kernel correctly loaded from nu_.5_" + kernel + "b.dat\n";
  if (printed.str().find(expected) == std::string::npos)
    std::cerr << "expected\n" << expected << "in the output\n" << printed.str();
  std::exit(printed.str().find(expected) == std::string::npos ? 1 : 0);
}

} // namespace

TEST(SpectralModelKernelFiles, BottomRatioWithFewerDigitsThanTop) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(loadKernelsOfTwoRatios(), ::testing::ExitedWithCode(0), "");
}
