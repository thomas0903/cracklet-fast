/**
 * @file   test_restart_file_errors.cc
 *
 * @brief  DataRegister::restartData stops on a failed write or a short read
 *
 * restartData writes or reads the raw bytes of one field. A write that fails
 * (a full disk, which may only show when the file is closed) and a file
 * shorter than the field stop with an error that names the file. The bytes
 * written and the reading of a complete file are unchanged.
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "data_register.hh"
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>
/* -------------------------------------------------------------------------- */
namespace {

// Points DataRegister at a directory of its own for the duration of a test
class RestartFiles : public ::testing::Test {
protected:
  void SetUp() override {
    saved = {DataRegister::output_dir, DataRegister::restart_dir};
    std::filesystem::create_directories(dir);
    DataRegister::output_dir = dir;
    DataRegister::restart_dir = "";
  }
  void TearDown() override {
    DataRegister::output_dir = saved[0];
    DataRegister::restart_dir = saved[1];
  }
  const std::string dir = "restart_file_errors/";
  std::vector<std::string> saved;
  std::vector<Real> field = {-3., 0.25, 1e-300, 7.5, -0., 42.};
};
using RestartFilesDeathTest = RestartFiles;

} // namespace

/* -------------------------------------------------------------------------- */
TEST_F(RestartFiles, CompleteFilesAreWrittenAndReadAsBefore) {
  DataRegister::restartData(field, "field.cra", true);
  std::ifstream file(dir + "field.cra", std::ios::binary);
  const std::vector<char> bytes{std::istreambuf_iterator<char>(file), {}};
  ASSERT_EQ(bytes.size(), field.size() * sizeof(Real));
  EXPECT_EQ(std::memcmp(bytes.data(), field.data(), bytes.size()), 0);

  std::vector<Real> restarted(field.size(), 1.);
  DataRegister::restartData(restarted, "field.cra", false);
  EXPECT_EQ(std::memcmp(restarted.data(), field.data(), bytes.size()), 0);
}

TEST_F(RestartFilesDeathTest, ShortFileIsAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  // One byte short of the last value
  std::ofstream(dir + "short.cra", std::ios::binary)
      .write(reinterpret_cast<const char *>(field.data()), field.size() * sizeof(Real) - 1);
  std::vector<Real> restarted(field.size(), 0.);
  EXPECT_DEATH(DataRegister::restartData(restarted, "short.cra", false),
               "The restart file restart_file_errors/short.cra is shorter than this model expects");
}

TEST_F(RestartFilesDeathTest, FullDiskIsAnError) {
  // /dev/full accepts the file but fails every write with "no space left on device"
  if (!std::filesystem::exists("/dev/full"))
    GTEST_SKIP() << "no /dev/full on this system";
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  DataRegister::output_dir = "/dev/";
  EXPECT_DEATH(DataRegister::restartData(field, "full", true),
               "Writing the restart file /dev/full failed");
}
