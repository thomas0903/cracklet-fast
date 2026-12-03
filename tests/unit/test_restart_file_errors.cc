/**
 * @file   test_restart_file_errors.cc
 *
 * @brief  DataRegister::restartData stops on a failed write or a short read
 *
 * restartData writes or reads the raw bytes of one field. It used to check
 * neither: a full disk at pauseModel() left truncated files without a word,
 * and restarting from a short file left the rest of the field as it was. The
 * bytes written and the meaning of a complete file are unchanged, including
 * the 2D-to-3D path, which repeats the first nele_2d values of the file.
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

// Points DataRegister at a directory of its own for the duration of a test,
// and puts the previous directories back afterwards
class RestartFiles : public ::testing::Test {
protected:
  void SetUp() override {
    previous_output_dir = DataRegister::output_dir;
    previous_restart_dir = DataRegister::restart_dir;
    dir = std::string("restart_file_errors/")
      + ::testing::UnitTest::GetInstance()->current_test_info()->name() + "/";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    DataRegister::output_dir = dir;
    DataRegister::restart_dir = "";
  }
  void TearDown() override {
    DataRegister::output_dir = previous_output_dir;
    DataRegister::restart_dir = previous_restart_dir;
  }

  std::string dir;

private:
  std::string previous_output_dir;
  std::string previous_restart_dir;
};

std::vector<Real> ramp(UInt size) {
  std::vector<Real> values(size);
  for (UInt i = 0; i < size; ++i)
    values[i] = 0.25 * i - 3.;
  return values;
}

std::vector<char> fileBytes(const std::string & path) {
  std::ifstream file(path, std::ios::binary);
  return std::vector<char>(std::istreambuf_iterator<char>(file), {});
}

void writeBytes(const std::string & path, const void * data, std::size_t size) {
  std::ofstream file(path, std::ios::binary);
  file.write(static_cast<const char *>(data), size);
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST_F(RestartFiles, WrittenBytesAndCompleteFilesAreUnchanged) {
  std::vector<Real> field = ramp(48);
  DataRegister::restartData(field, "field.cra", true);
  std::vector<char> bytes = fileBytes(dir + "field.cra");
  ASSERT_EQ(bytes.size(), field.size() * sizeof(Real));
  EXPECT_EQ(std::memcmp(bytes.data(), field.data(), bytes.size()), 0);

  std::vector<Real> restarted(48, 0.);
  DataRegister::restartData(restarted, "field.cra", false);
  EXPECT_EQ(restarted, field);

  std::vector<UInt> ids = {0, 1, 2, 2, 1, 0};
  DataRegister::restartData(ids, "ids.cra", true);
  std::vector<UInt> restarted_ids(6, 7);
  DataRegister::restartData(restarted_ids, "ids.cra", false);
  EXPECT_EQ(restarted_ids, ids);
}

TEST_F(RestartFiles, From2dRepeatsTheFirstValuesOfTheFile) {
  // A 2D file of 3*8 values read into 4 rows of a 3D field
  std::vector<Real> field_2d = ramp(24);
  writeBytes(dir + "field_2d.cra", field_2d.data(), field_2d.size() * sizeof(Real));
  std::vector<Real> field_3d(4 * 24, 0.);
  DataRegister::restartData(field_3d, "field_2d.cra", false, 24);
  for (UInt i = 0; i < field_3d.size(); ++i)
    EXPECT_EQ(field_3d[i], field_2d[i % 24]) << "value " << i;

  // A file longer than what is read is still accepted, as before
  std::vector<Real> first_half(4 * 12, 0.);
  DataRegister::restartData(first_half, "field_2d.cra", false, 12);
  for (UInt i = 0; i < first_half.size(); ++i)
    EXPECT_EQ(first_half[i], field_2d[i % 12]) << "value " << i;
}

/* -------------------------------------------------------------------------- */
using RestartFilesDeathTest = RestartFiles;

TEST_F(RestartFilesDeathTest, TruncatedFileIsAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  std::vector<Real> field = ramp(48);
  // One byte short of the last value
  writeBytes(dir + "truncated.cra", field.data(), field.size() * sizeof(Real) - 1);
  std::vector<Real> restarted(48, 0.);
  EXPECT_DEATH(DataRegister::restartData(restarted, "truncated.cra", false),
               "The restart file restart_file_errors/TruncatedFileIsAnError/truncated.cra "
               "is shorter than this model expects");
}

TEST_F(RestartFilesDeathTest, TruncatedFileFrom2dIsAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  std::vector<Real> field_2d = ramp(24);
  writeBytes(dir + "truncated_2d.cra", field_2d.data(), 23 * sizeof(Real));
  std::vector<Real> field_3d(4 * 24, 0.);
  EXPECT_DEATH(DataRegister::restartData(field_3d, "truncated_2d.cra", false, 24),
               "truncated_2d.cra is shorter than this model expects");
}

TEST_F(RestartFilesDeathTest, FileThatCannotBeCreatedIsAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  DataRegister::restart_dir = "missing_directory/";
  std::vector<Real> field = ramp(48);
  EXPECT_DEATH(DataRegister::restartData(field, "field.cra", true),
               "Writing the restart file restart_file_errors/FileThatCannotBeCreatedIsAnError/"
               "missing_directory/field.cra failed");
}

TEST_F(RestartFilesDeathTest, FullDiskIsAnError) {
  // /dev/full accepts the file but fails every write with "no space left on device"
  if (!std::filesystem::exists("/dev/full"))
    GTEST_SKIP() << "no /dev/full on this system";
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  DataRegister::output_dir = "/dev/";
  std::vector<Real> field = ramp(48);
  EXPECT_DEATH(DataRegister::restartData(field, "full", true),
               "Writing the restart file /dev/full failed");
}
