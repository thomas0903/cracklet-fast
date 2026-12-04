/**
 * @file   test_data_dumper.cc
 *
 * @brief  The bytes the dumpers write, the points dumper, and a dump to a
 *         file without dumper
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "data_dumper.hh"
#include "spectral_model.hh"
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <locale>
#include <memory>
#include <random>
#include <sstream>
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

std::string readFile(const std::string & path) {
  std::ifstream file(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(file), {});
}

// The bytes a dumper of field writes for its values, with stride and start,
// in format, after the stream has been changed by prepare
template <typename T>
std::string dumpedBytes(DataFields field, std::vector<T> & values, UInt stride, UInt start,
                        OutputFormat format, void (*prepare)(std::ostream &) = nullptr) {
  std::filesystem::create_directories("data_dumper");
  const std::string file = "data_dumper/values.cra";
  FieldRegister fields;
  fields.add(field, &values);
  {
    Dumper dumper(field, 1.0 / stride, stride, start);
    dumper.init(file, format);
    if (prepare)
      prepare(dumper.getFile());
    dumper.dump();
  }
  return readFile(file);
}

// What inserting each value into a stream, set to std::scientific and
// precision 9, gives
template <typename T>
std::string streamedBytes(const std::vector<T> & values, UInt stride, UInt start,
                          void (*prepare)(std::ostream &) = nullptr) {
  std::ostringstream stream;
  if (prepare)
    prepare(stream);
  for (UInt i = 0; i < values.size() / stride; ++i)
    stream << std::scientific << std::setprecision(9) << values[i * stride + start] << " ";
  return stream.str();
}

Real fromBits(std::uint64_t bits) {
  Real value;
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

// Values that are easy to print wrongly, and random bit patterns
std::vector<Real> testReals() {
  using limits = std::numeric_limits<Real>;
  std::vector<Real> values = {
      0.0, -0.0, 1.0, -1.0, 0.1, 1e-9, 123456789.0, limits::infinity(), -limits::infinity(),
      limits::quiet_NaN(), -limits::quiet_NaN(), limits::min(), limits::denorm_min(),
      limits::max(), -limits::max(),
      // ties at the tenth significant digit, and rounding into the exponent
      1000000000.5, 1000000001.5, 9.9999999995, 0.99999999995, 9.9999999995e299};
  for (int e = -325; e <= 308; ++e) {
    values.push_back(std::pow(10.0, e));
    values.push_back(-std::nextafter(std::pow(10.0, e), 0.0));
  }
  // enough random bit patterns to fill the 64 KB buffer of a dump more than once
  std::mt19937_64 generator(20261201);
  for (UInt i = 0; i < 10000; ++i)
    values.push_back(fromBits(generator()));
  return values;
}

} // namespace

/* -------------------------------------------------------------------------- */
// Text dumps hold the characters that inserting each value into the stream
// gives, and binary dumps the raw values, also with a stride.
TEST(DumperOutput, TextAndBinaryDumpsHoldTheValuesOfTheStream) {
  std::vector<Real> reals = testReals();
  for (UInt stride : {1u, 2u}) {
    SCOPED_TRACE("stride " + std::to_string(stride));
    const UInt start = stride - 1;
    EXPECT_EQ(dumpedBytes(_maximum_normal_strength, reals, stride, start, _text),
              streamedBytes(reals, stride, start));
    std::string raw;
    for (UInt i = 0; i < reals.size() / stride; ++i)
      raw.append(reinterpret_cast<const char *>(&reals[i * stride + start]), sizeof(Real));
    EXPECT_EQ(dumpedBytes(_maximum_normal_strength, reals, stride, start, _binary), raw);
  }

  std::vector<UInt> ids = {0u, 1u, 9u, 10u, UINT_MAX, UINT_MAX - 1, 1000000000u, 65536u};
  std::mt19937 generator(7);
  for (UInt i = 0; i < 10000; ++i)
    ids.push_back(generator());
  EXPECT_EQ(dumpedBytes(_id_crack, ids, 1, 0, _text), streamedBytes(ids, 1, 0));
}

// A program that changes the stream of a dumper (locale, flags, width) gets
// the characters of the stream: the dumper then inserts each value as before.
TEST(DumperOutput, ChangedStreamsFallBackToStreamInsertion) {
  struct CommaNumpunct : std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
  };
  void (*changes[])(std::ostream &) = {
      [](std::ostream & s) { s.imbue(std::locale(std::locale::classic(), new CommaNumpunct)); },
      [](std::ostream & s) { s << std::uppercase; },
      [](std::ostream & s) { s << std::showpos; },
      [](std::ostream & s) { s << std::setw(30) << std::setfill('*'); }};
  std::vector<Real> reals = {0.0, -1.5, 1e-300, 123456.789, std::nan("")};
  for (auto change : changes)
    EXPECT_EQ(dumpedBytes(_maximum_normal_strength, reals, 1, 0, _text, change),
              streamedBytes(reals, 1, 0, change));
}

// After endl, a binary file holds every dump written so far, also while the
// dumper still has the file open
TEST(DumperOutput, BinaryDumpIsCompleteAfterEndl) {
  std::filesystem::create_directories("data_dumper");
  std::vector<Real> values = {1.5, -2.25, 1e-300, 4e300, -0.};
  FieldRegister fields;
  fields.add(_maximum_normal_strength, &values);
  Dumper dumper(_maximum_normal_strength, 1.0, 1, 0);
  dumper.init("data_dumper/open.cra", _binary);
  dumper.dump();
  dumper.endl();
  const std::string written = readFile("data_dumper/open.cra");
  ASSERT_EQ(written.size(), values.size() * sizeof(Real));
  EXPECT_EQ(std::memcmp(written.data(), values.data(), written.size()), 0);
}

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
