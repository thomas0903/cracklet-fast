/**
 * @file   test_data_dumper.cc
 *
 * @brief  The values the dumpers write
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "data_dumper.hh"
#include "spectral_model.hh"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <utility>
#include <vector>
/* -------------------------------------------------------------------------- */
namespace {

// Registers fields in the static DataRegister for the duration of a test, and
// puts back what was there before
class FieldRegister : public DataRegister {
public:
  template <typename T> void add(DataFields field, T * data) {
    previous.emplace_back(field, datas[field]);
    registerData(field, data);
  }
  ~FieldRegister() override {
    for (auto & field : previous)
      datas[field.first] = field.second;
  }

private:
  std::vector<std::pair<DataFields, DataTypes>> previous;
};

} // namespace

/* -------------------------------------------------------------------------- */
// A points dumper writes every value of each field at its points, also on 49
// elements, where (1.0/49)*(3*49) truncates to 2 values per point.
TEST(PointsDumper, WritesEveryValueOfEachField) {
  std::filesystem::create_directories("data_dumper");
  const UInt n = 49, point = 30;
  CrackProfile velocities({n, 1}, 3 * n);
  for (UInt i = 0; i < 3 * n; ++i)
    velocities[i] = i;
  std::vector<Real> strength(n, 0.5);
  FieldRegister fields;
  fields.add(_top_velocities, &velocities);
  fields.add(_normal_strength, &strength);

  const std::string file = "data_dumper/points.cra";
  {
    PointsDumper dumper({_top_velocities, _normal_strength}, {point}, n);
    dumper.init(file, _text);
    dumper.dump();
    dumper.endl();
  }
  std::ifstream written(file);
  const std::vector<Real> values{std::istream_iterator<Real>(written), {}};
  EXPECT_EQ(values, (std::vector<Real>{3. * point, 3. * point + 1, 3. * point + 2, 0.5}));
}

/* -------------------------------------------------------------------------- */
void dumpToFileWithoutDumper() {
  const std::string dir = "data_dumper/unknown_file/";
  std::filesystem::create_directories(dir);
  const Real nu = 0.33, mu = 3e9, rho = 1200;
  SpectralModel model({32, 1}, 10, {1.0, 0.}, nu, 2 * mu * (1 + nu), std::sqrt(mu / rho), 100,
                      "Data dumper test", dir);
  model.initModel();
  DataDumper dumper(model);
  dumper.initDumper("known.cra", _top_velocities);
  dumper.dump("unknown.cra");
}

// A dump to a file name that has no dumper stops with a message
TEST(DataDumperDeathTest, DumpOfUnknownFileIsAnError) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_DEATH(dumpToFileWithoutDumper(), "No dumper writing to unknown.cra");
}
