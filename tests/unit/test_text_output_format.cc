// Text dumpers format numbers into a buffer with cRacklet::text_output instead
// of inserting each value into the output stream. The output files must not
// change, so these tests check that formatValue writes exactly the characters
// that `stream << std::scientific << std::setprecision(9) << value` writes, for
// edge cases (signed zeros, infinities, NaN, subnormals, rounding ties, carries
// into the exponent) and for a large number of random values.
#include "data_dumper.hh"

#include <gtest/gtest.h>

#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <locale>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

/* -------------------------------------------------------------------------- */
// Reference: what a text dump wrote before formatValue existed
template <typename T> std::string formatWithStream(T value) {
  std::ostringstream stream;
  stream << std::scientific << std::setprecision(9) << value;
  return stream.str();
}

template <typename T> std::string formatWithBuffer(T value) {
  char buffer[cRacklet::text_output::max_value_chars];
  char *end = cRacklet::text_output::formatValue(buffer, value);
  return std::string(buffer, end);
}

Real fromBits(std::uint64_t bits) {
  Real value;
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

/* -------------------------------------------------------------------------- */
// Compare both formats on every value, report the first few differences
template <typename T> void expectSameAsStream(const std::vector<T> &values) {
  UInt nb_differences = 0;
  for (T value : values) {
    const std::string expected = formatWithStream(value);
    const std::string actual = formatWithBuffer(value);
    if (actual != expected) {
      if (nb_differences < 10) {
        ADD_FAILURE() << "stream wrote \"" << expected << "\", formatValue wrote \""
                      << actual << "\"";
      }
      ++nb_differences;
    }
  }
  EXPECT_EQ(nb_differences, 0u) << "out of " << values.size() << " values";
}

/* -------------------------------------------------------------------------- */
std::vector<Real> edgeCaseReals() {
  using limits = std::numeric_limits<Real>;
  std::vector<Real> values = {
      0.0, -0.0, 1.0, -1.0, 0.1, -0.1, 0.5, 2.0, 10.0, 1e-9, 123456789.0,
      limits::infinity(), -limits::infinity(), limits::quiet_NaN(),
      -limits::quiet_NaN(), limits::signaling_NaN(), -limits::signaling_NaN(),
      fromBits(0x7ff8000000000001ULL), fromBits(0xfff8dead0000beefULL),
      fromBits(0x7ff0000000000001ULL), fromBits(0x7fffffffffffffffULL),
      fromBits(0xffffffffffffffffULL), limits::min(), -limits::min(),
      limits::denorm_min(), -limits::denorm_min(), limits::max(), -limits::max(),
      limits::epsilon(), fromBits(0x000fffffffffffffULL), // largest subnormal
      fromBits(0x0000000000000002ULL), fromBits(0x0008000000000000ULL),
      // Exact ties at the tenth significant digit, round half to even
      1000000000.5, 1000000001.5, 1000000002.5, 12345678905.0, 12345678915.0,
      99999999995.0, 99999999985.0, 0.5000000000000000, 1.25e-10,
      // Rounding that carries into the exponent
      9.9999999995, 9.99999999949, 9.9999999996, 0.99999999995, 999999999.95,
      9.9999999995e299, 9.9999999995e-300};

  // Powers of two and of ten over the whole range, and their neighbours
  for (int e = -1074; e <= 1023; ++e) {
    const Real power = std::ldexp(1.0, e);
    values.push_back(power);
    values.push_back(-power);
    values.push_back(std::nextafter(power, 0.0));
    values.push_back(std::nextafter(power, limits::infinity()));
  }
  for (int e = -325; e <= 308; ++e) {
    const Real power = std::pow(10.0, e);
    values.push_back(power);
    values.push_back(-power);
    values.push_back(std::nextafter(power, 0.0));
    values.push_back(std::nextafter(power, limits::infinity()));
    // Close to a rounding boundary of the tenth digit
    const Real boundary = 1.0000000005 * power;
    values.push_back(boundary);
    values.push_back(std::nextafter(boundary, 0.0));
    values.push_back(std::nextafter(boundary, limits::infinity()));
  }
  return values;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(TextOutputFormat, RealEdgeCasesMatchStream) {
  expectSameAsStream(edgeCaseReals());
}

/* -------------------------------------------------------------------------- */
TEST(TextOutputFormat, RandomBitPatternsMatchStream) {
  // Uniform over all bit patterns: every exponent, subnormals, NaN payloads
  std::mt19937_64 generator(20261201);
  std::vector<Real> values(1000000);
  for (Real &value : values)
    value = fromBits(generator());
  expectSameAsStream(values);
}

/* -------------------------------------------------------------------------- */
TEST(TextOutputFormat, RandomFieldLikeValuesMatchStream) {
  // Magnitudes typical of simulation fields, and decimal values that sit
  // exactly between two 10-digit outputs before conversion to binary
  std::mt19937_64 generator(42);
  std::normal_distribution<Real> normal(0.0, 1.0);
  std::uniform_int_distribution<int> exponent(-20, 20);
  std::uniform_int_distribution<std::uint64_t> mantissa(1000000000ULL, 9999999999ULL);
  std::vector<Real> values;
  values.reserve(1500000);
  for (UInt i = 0; i < 500000; ++i) {
    values.push_back(normal(generator) * std::pow(10.0, exponent(generator)));
    const Real tie = (mantissa(generator) * 10 + 5) * std::pow(10.0, exponent(generator));
    values.push_back(tie);
    values.push_back(-std::nextafter(tie, 0.0));
  }
  expectSameAsStream(values);
}

/* -------------------------------------------------------------------------- */
TEST(TextOutputFormat, UnsignedIntegersMatchStream) {
  std::vector<UInt> values = {0u, 1u, 2u, 3u, 9u, 10u, UINT_MAX, UINT_MAX - 1};
  for (std::uint64_t power = 10; power <= UINT_MAX; power *= 10) {
    values.push_back((UInt)(power - 1));
    values.push_back((UInt)power);
    values.push_back((UInt)(power + 1));
  }
  std::mt19937 generator(7);
  for (UInt i = 0; i < 100000; ++i)
    values.push_back(generator());
  expectSameAsStream(values);
}

/* -------------------------------------------------------------------------- */
TEST(TextOutputFormat, MaxValueCharsIsEnough) {
  for (Real value : edgeCaseReals())
    EXPECT_LT(formatWithStream(value).size(), cRacklet::text_output::max_value_chars);
  EXPECT_LT(formatWithStream(UINT_MAX).size(), cRacklet::text_output::max_value_chars);
}

/* -------------------------------------------------------------------------- */
// Dumpers only use formatValue when the stream would print the same thing
namespace {
struct CommaDecimalPoint : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
};
} // namespace

TEST(TextOutputFormat, StreamCheckRejectsOtherFormats) {
  auto dumpStream = []() {
    std::ostringstream stream;
    stream << std::scientific << std::setprecision(9);
    return stream;
  };

  {
    std::ostringstream stream = dumpStream();
    EXPECT_TRUE(cRacklet::text_output::streamMatchesFormatValue(stream));
  }
  {
    std::ostringstream stream = dumpStream();
    stream << std::showpos;
    EXPECT_FALSE(cRacklet::text_output::streamMatchesFormatValue(stream));
  }
  {
    std::ostringstream stream = dumpStream();
    stream << std::uppercase;
    EXPECT_FALSE(cRacklet::text_output::streamMatchesFormatValue(stream));
  }
  {
    std::ostringstream stream = dumpStream();
    stream << std::setw(20);
    EXPECT_FALSE(cRacklet::text_output::streamMatchesFormatValue(stream));
  }
  {
    std::ostringstream stream = dumpStream();
    stream << std::setprecision(6);
    EXPECT_FALSE(cRacklet::text_output::streamMatchesFormatValue(stream));
  }
  {
    std::ostringstream stream = dumpStream();
    stream.imbue(std::locale(std::locale::classic(), new CommaDecimalPoint));
    EXPECT_FALSE(cRacklet::text_output::streamMatchesFormatValue(stream));
  }
}
