// Output files written by the dumpers of data_dumper.{hh,cc}.
//
// The dumpers format text into a buffer and write binary data in blocks, but
// every file must hold the same bytes as the files of upstream cRacklet
// (commit 64520a3), which inserted each value into the stream. The tests below
// build the expected bytes with that upstream code, copied into the upstream*
// functions of this file, and compare each output file byte for byte:
//  - text: `stream << std::scientific << std::setprecision(9) << value << " "`
//    for every value, and a newline after every dump;
//  - binary: sizeof(value) bytes per value, nothing between dumps;
//  - PointsDumper: point after point, and for each point field after field,
//    integer fields written as 8-byte doubles in binary;
//  - the Timer_ file gets the simulation time of every dump and the Info_ file
//    of a PointsDumper the number of points and their (x, z) indices.
//
// SpectralModel registers its parameters in the static DataRegister and stops
// with an error if a second model registers them again. Each test therefore
// runs in a child process (runInChild) that builds its own model, as
// test_linear_slip_weakening_nucleation.cc does. See ThreadsafeDeathTests
// below for how those children are started safely.
#include "data_dumper.hh"
#include "spectral_model.hh"

#include <gtest/gtest-spi.h>
#include <gtest/gtest.h>

#include <cfloat>
#include <climits>
#include <clocale>
#include <csignal>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include <unistd.h>

namespace {

/* -------------------------------------------------------------------------- */
// Model and output files
/* -------------------------------------------------------------------------- */
// Grid of the test model: 32 x 16 = 512 elements
const UInt nb_elem_x = 32;
const UInt nb_elem_z = 16;
const UInt nb_elements = nb_elem_x * nb_elem_z;

// Gives the tests access to the protected parts of DataRegister: registering
// fields that only an interface law would provide, and setting the time step
// that SpectralModel::getTime reads.
class TestRegister : public DataRegister {
public:
  template <typename T> void registerField(DataFields field, T *data) {
    registerData(field, data);
  }
  static void setTimeStep(UInt step) { it = step; }
};

// Empty output directory named after the running test, ending with '/'
std::string makeOutputDir() {
  const ::testing::TestInfo *info =
      ::testing::UnitTest::GetInstance()->current_test_info();
  std::string name = std::string(info->test_suite_name()) + "_" + info->name();
  for (char &c : name)
    if (c == '/')
      c = '_';
  const std::string dir = "dumper_output/" + name + "/";
  std::filesystem::remove_all(dir);
  std::filesystem::create_directories(dir);
  return dir;
}

// A small 3D model writing to output_dir (kernels nu_.33 are copied next to
// the test executable by tests/unit/CMakeLists.txt)
std::unique_ptr<SpectralModel> makeModel(const std::string &output_dir) {
  const Real mu = 3e9;
  const Real rho = 1200;
  const Real nu = 0.33;
  const Real E = 2 * mu * (1 + nu);
  const Real cs = std::sqrt(mu / rho);
  const UInt tcut = 100;
  auto model = std::make_unique<SpectralModel>(
      std::vector<UInt>{nb_elem_x, nb_elem_z}, 10, std::vector<Real>{1.0, 0.5},
      nu, E, cs, tcut, "Data dumper output test", output_dir);
  model->initModel();
  return model;
}

// Field registered by the model, made writable to put test values in it
CrackProfile &modelProfile(DataFields field) {
  const CrackProfile *profile = DataRegister::readData(field);
  return const_cast<CrackProfile &>(*profile);
}

// Child processes and OpenMP
//
// By default GoogleTest starts the child of a death test with fork(). fork()
// copies only the calling thread: once any earlier test in the same process
// has run an OpenMP parallel region (the kernel tests do), the child inherits
// a thread pool whose threads do not exist, and its first parallel region
// waits for them forever. libgomp does not support fork() after a parallel
// region. The "threadsafe" style starts the child by re-executing the test
// binary instead, so the child begins with no threads, no OpenMP or FFTW
// state and no locks held, whatever ran before in the parent.
//
// This environment selects that style for the whole unit_tests binary, after
// GoogleTest has parsed the command line. It protects every test that builds
// a SpectralModel in a child process (EXPECT_EXIT, EXPECT_DEATH), including
// those of other files. Such tests should also arm childWatchdog first.
class ThreadsafeDeathTests : public ::testing::Environment {
public:
  void SetUp() override { GTEST_FLAG_SET(death_test_style, "threadsafe"); }
};
const ::testing::Environment *const threadsafe_death_tests =
    ::testing::AddGlobalTestEnvironment(new ThreadsafeDeathTests);

// Seconds after which a child process is considered stuck. A test child
// takes well under a second, a few seconds under the sanitizers.
const unsigned child_time_limit = 120;

extern "C" void stopStuckChild(int) {
  const char message[] = "\nchild process stopped by its watchdog: it ran "
                         "longer than the time limit and is probably stuck\n";
  // write and _exit are safe in a signal handler
  ssize_t ignored = write(STDERR_FILENO, message, sizeof(message) - 1);
  (void)ignored;
  _exit(3);
}

// Ends the calling child process with a message on stderr if it runs longer
// than child_time_limit, so that a stuck child fails its test instead of
// hanging the whole run
void childWatchdog() {
  std::signal(SIGALRM, stopStuckChild);
  alarm(child_time_limit);
}

// Runs body in a child process, and fails if body recorded a failure there.
// GoogleTest reports nothing from the child itself, so the child collects its
// failures and prints them to stderr, which the parent shows when the child
// exits with an error.
template <class Body> void runInChild(Body body) {
  EXPECT_EXIT(
      {
        childWatchdog();
        ::testing::TestPartResultArray results;
        {
          ::testing::ScopedFakeTestPartResultReporter reporter(
              ::testing::ScopedFakeTestPartResultReporter::INTERCEPT_ALL_THREADS,
              &results);
          body();
        }
        int nb_failures = 0;
        for (int i = 0; i < results.size(); ++i) {
          if (results.GetTestPartResult(i).failed()) {
            ++nb_failures;
            std::cerr << results.GetTestPartResult(i) << std::endl;
          }
        }
        std::cout.flush();
        std::cerr.flush();
        std::fflush(nullptr);
        std::_Exit(nb_failures == 0 ? 0 : 1);
      },
      ::testing::ExitedWithCode(0), "");
}

std::string readFile(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  std::ostringstream content;
  if (file.peek() != std::ifstream::traits_type::eof())
    content << file.rdbuf();
  return content.str();
}

// Printable excerpt of bytes around position
std::string excerpt(const std::string &bytes, std::size_t position) {
  const std::size_t begin = position < 20 ? 0 : position - 20;
  std::string shown;
  for (std::size_t i = begin; i < std::min(bytes.size(), begin + 60); ++i) {
    const unsigned char c = bytes[i];
    if (c == '\n')
      shown += "\\n";
    else if (c >= 32 && c < 127)
      shown += (char)c;
    else {
      char hex[8];
      std::snprintf(hex, sizeof(hex), "\\x%02x", c);
      shown += hex;
    }
  }
  return shown;
}

// The file at path holds exactly the bytes expected
void expectFileBytes(const std::string &path, const std::string &expected) {
  ASSERT_TRUE(std::filesystem::exists(path)) << path << " was not written";
  const std::string actual = readFile(path);
  if (actual == expected)
    return;
  std::size_t position = 0;
  while (position < actual.size() && position < expected.size() &&
         actual[position] == expected[position])
    ++position;
  ADD_FAILURE() << path << ": " << actual.size() << " bytes written, "
                << expected.size() << " expected, first difference at byte "
                << position << "\n  written:  " << excerpt(actual, position)
                << "\n  expected: " << excerpt(expected, position);
}

/* -------------------------------------------------------------------------- */
// Field values
/* -------------------------------------------------------------------------- */
// Values that are easy to print wrongly: signed zeros, infinities, NaN,
// subnormals, extremes, three-digit exponents and values that round up into
// the next power of ten
std::vector<Real> awkwardValues() {
  const Real inf = std::numeric_limits<Real>::infinity();
  const Real nan = std::numeric_limits<Real>::quiet_NaN();
  return {0.0,
          -0.0,
          1.0,
          -1.0,
          inf,
          -inf,
          nan,
          -nan,
          std::numeric_limits<Real>::denorm_min(),
          -std::numeric_limits<Real>::denorm_min(),
          4.9406564584124654e-320,
          -2.2250738585072009e-308,
          DBL_MIN,
          DBL_MAX,
          -DBL_MAX,
          0.99999999996,
          9.9999999996e+09,
          -9.99999999951e-10,
          9.9999999996e+99,
          -9.99999999996e-100,
          1.0000000005,
          2.5e-5,
          0.1,
          123456789012.0,
          -6.02214076e+23,
          1e100,
          1e-100};
}

// n values starting with the awkward ones, followed by values drawn from seed:
// random bit patterns (NaN payloads included) and random magnitudes and signs
std::vector<Real> testValues(std::size_t n, unsigned seed) {
  std::vector<Real> values = awkwardValues();
  values.resize(std::min(n, values.size()));
  std::mt19937_64 generator(seed);
  std::uniform_real_distribution<Real> mantissa(-1.0, 1.0);
  std::uniform_int_distribution<int> exponent(-1074, 1023);
  while (values.size() < n) {
    if (values.size() % 3 == 0) {
      const std::uint64_t bits = generator();
      Real value;
      std::memcpy(&value, &bits, sizeof(value));
      values.push_back(value);
    } else {
      values.push_back(std::ldexp(mantissa(generator), exponent(generator)));
    }
  }
  return values;
}

// n values that all print with 16 characters followed by a space
// ("d.ddddddddde+00 "), to place dump ends exactly in the output buffer
std::vector<Real> sameWidthValues(std::size_t n, unsigned seed) {
  std::vector<Real> values(n);
  for (std::size_t i = 0; i < n; ++i)
    values[i] = 1.0 + (Real)((i * 7919 + seed) % 8000) * 1e-3;
  return values;
}

// n crack ids starting with large and edge values, followed by random ones
std::vector<UInt> testIds(std::size_t n, unsigned seed) {
  std::vector<UInt> ids = {0u, 1u, 9u, 10u, 4294967295u, 4294967294u,
                           1000000000u, 999999999u, 123456789u, 65536u};
  ids.resize(std::min(n, ids.size()));
  std::mt19937 generator(seed);
  while (ids.size() < n)
    ids.push_back((UInt)generator());
  return ids;
}

void fillProfile(CrackProfile &profile, unsigned seed) {
  const std::vector<Real> values = testValues(profile.size(), seed);
  for (UInt i = 0; i < profile.size(); ++i)
    profile[i] = values[i];
}

// Fills every field of the model and the registered extra fields with new values
struct PointFields {
  std::vector<Real> normal_strength;
  std::vector<Real> shear_strength;
  std::vector<UInt> id_crack;

  // Registers the fields that standard_fields_history needs and that only an
  // interface law would register, plus the crack ids
  void registerFields() {
    normal_strength.resize(nb_elements);
    shear_strength.resize(nb_elements);
    id_crack.resize(nb_elements);
    TestRegister registrar;
    registrar.registerField(_normal_strength, &normal_strength);
    registrar.registerField(_shear_strength, &shear_strength);
    registrar.registerField(_id_crack, &id_crack);
  }

  void fill(unsigned seed) {
    normal_strength = testValues(nb_elements, seed);
    shear_strength = testValues(nb_elements, seed + 1);
    id_crack = testIds(nb_elements, seed + 2);
    const std::vector<DataFields> profiles = {
        _top_displacements,         _bottom_displacements,
        _normal_displacement_jumps, _shear_displacement_jumps,
        _top_velocities,            _bottom_velocities,
        _normal_velocity_jumps,     _shear_velocity_jumps,
        _interface_tractions};
    for (UInt f = 0; f < profiles.size(); ++f)
      fillProfile(modelProfile(profiles[f]), seed + 10 + f);
  }
};

/* -------------------------------------------------------------------------- */
// Upstream output, copied from src/data_dumper* at commit 64520a3
/* -------------------------------------------------------------------------- */
// Calls action(data) with the field typed as upstream Dumper::dump() reads it
template <class Action> void withFieldData(DataFields field, Action action) {
  switch (field) {
  case _normal_strength:
  case _shear_strength:
  case _maximum_normal_strength:
  case _maximum_shear_strength:
  case _frictional_strength: {
    const std::vector<Real> *data = DataRegister::readData(field);
    action(*data);
    break;
  }
  case _id_crack: {
    const std::vector<UInt> *data = DataRegister::readData(field);
    action(*data);
    break;
  }
  default: {
    const CrackProfile *data = DataRegister::readData(field);
    action(*data);
    break;
  }
  }
}

// Ratio, stride and start of a Dumper, as given to DataDumper::initDumper
struct Selection {
  Real ratio;
  UInt stride;
  UInt start;
};

// The selection initVectorDumper hands to initDumper
Selection vectorSelection(UInt direction, Selection selection) {
  return {selection.ratio / 3.0, selection.stride * 3,
          selection.start + direction};
}

// Upstream Dumper::dump() followed by DataDumper's endl(), _text
template <class Data>
void upstreamTextDump(std::ostream &out, const Data &data, Selection s) {
  UInt size = (UInt)(s.ratio * data.size());
  if (size > 0) {
    ASSERT_LT((size - 1) * s.stride + s.start, data.size())
        << "the test selects values outside the field";
  }
  for (UInt i = 0; i < size; ++i) {
    out << std::scientific << std::setprecision(9) << data[i * s.stride + s.start]
        << " ";
  }
  out << std::endl;
}

// Upstream Dumper::dump(), _binary
template <class Data>
void upstreamBinaryDump(std::string &out, const Data &data, Selection s) {
  UInt size = (UInt)(s.ratio * data.size());
  if (size > 0) {
    ASSERT_LT((size - 1) * s.stride + s.start, data.size())
        << "the test selects values outside the field";
  }
  const std::size_t bed_size = sizeof(data[0]);
  for (UInt i = 0; i < size; ++i) {
    out.append((const char *)(&(data[i * s.stride + s.start])), bed_size);
  }
}

// Upstream text or binary dump of a registered field
void upstreamDump(std::ostringstream &text, std::string &binary,
                  OutputFormat format, DataFields field, Selection s) {
  withFieldData(field, [&](const auto &data) {
    if (format == _text)
      upstreamTextDump(text, data, s);
    else
      upstreamBinaryDump(binary, data, s);
  });
}

// Upstream PointsDumper::dump(): for each point, for each field, the values
// of the field at that point. ratio is 1/(number of elements).
void upstreamPointsDump(std::ostream &text, std::string &binary,
                        OutputFormat format,
                        const std::vector<DataFields> &fields,
                        const std::vector<UInt> &points, UInt total_nb_elem) {
  const Real ratio = 1.0 / (Real)(total_nb_elem);
  for (UInt p = 0; p < points.size(); ++p) {
    const UInt start = points[p];
    for (UInt f = 0; f < fields.size(); ++f) {
      withFieldData(fields[f], [&](const auto &data) {
        UInt size = (UInt)(ratio * data.size());
        for (UInt i = 0; i < size; ++i) {
          if (format == _text) {
            text << std::scientific << std::setprecision(9)
                 << data[start * size + i] << " ";
          } else {
            Real to_write = (Real)(data[start * size + i]);
            binary.append((const char *)(&to_write), sizeof(Real));
          }
        }
      });
    }
  }
  if (format == _text)
    text << std::endl;
}

// Upstream DataDumper::printTime
void upstreamTime(std::ostream &timer, SpectralModel &model) {
  timer << std::scientific << std::setprecision(9) << model.getTime()
        << std::endl;
}

// Upstream Info_ file of DataDumper::initPointsDumper
std::string upstreamPointsInfo(const std::vector<UInt> &points) {
  std::ostringstream file;
  file << points.size() << std::endl;
  for (UInt point : points) {
    UInt iz = point / nb_elem_x;
    UInt ix = point % nb_elem_x;
    file << ix << " " << iz << std::endl;
  }
  return file.str();
}

// Expected content of one output file: the data file and its Timer_ file
struct ExpectedFile {
  std::string name;
  OutputFormat format;
  std::ostringstream text;
  std::string binary;
  std::ostringstream timer;

  ExpectedFile(std::string file_name, OutputFormat file_format)
      : name(std::move(file_name)), format(file_format) {}
  std::string bytes() const { return format == _text ? text.str() : binary; }
  void check(const std::string &dir) const {
    expectFileBytes(dir + name, bytes());
    expectFileBytes(dir + "Timer_" + name, timer.str());
  }
};

const char *formatName(OutputFormat format) {
  return format == _text ? "text" : "binary";
}

/* -------------------------------------------------------------------------- */
// Field dumps: separators, newlines, ratio, stride and start, vector components
/* -------------------------------------------------------------------------- */
TEST(DataDumperOutput, FieldDumpsMatchUpstream) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    auto dumper = std::make_unique<DataDumper>(*model);

    // 10007 values (a prime) so that no stride divides the field and the
    // last stride is partial
    const UInt nb_values = 10007;
    std::vector<Real> strength = testValues(nb_values, 1);
    std::vector<UInt> ids = testIds(nb_values, 2);
    PointFields point_fields;
    point_fields.registerFields();
    point_fields.fill(3);
    // Replaces the model-sized crack ids of point_fields
    TestRegister registrar;
    registrar.registerField(_maximum_normal_strength, &strength);
    registrar.registerField(_id_crack, &ids);

    struct Case {
      DataFields field;
      Selection selection;
    };
    std::vector<Case> cases = {
        {_maximum_normal_strength, {1.0, 1, 0}},
        {_maximum_normal_strength, {0.5, 1, 0}},
        {_maximum_normal_strength, {0.5, 1, 17}},
        {_maximum_normal_strength, {0.5, 2, 0}},
        {_maximum_normal_strength, {1.0 / 3.0, 3, 2}},
        {_maximum_normal_strength, {0.1, 7, 5}},
        {_maximum_normal_strength, {1.0 / 7.0, 7, 6}},
        {_maximum_normal_strength, {0.25, 4, 3}},
        // fewer than one value: empty dumps
        {_maximum_normal_strength, {0.0, 1, 0}},
        {_maximum_normal_strength, {1e-5, 1, 0}},
        {_id_crack, {1.0, 1, 0}},
        {_id_crack, {0.3, 3, 1}},
        {_shear_velocity_jumps, {1.0, 1, 0}},
        {_interface_tractions, {1.0, 1, 0}},
        {_interface_tractions, {0.5, 2, 1}},
    };

    std::vector<std::unique_ptr<ExpectedFile>> expected;
    std::ostringstream summary;
    auto addSummary = [&](const std::string &name, DataFields field,
                          Selection s) {
      summary << "/* -------------------------------------------------------"
                 "------------------- */"
              << std::endl
              << "FIELD OUTPUT FILE OF " << datafields_name[field] << std::endl
              << name << " (dumping ratio: " << s.ratio
              << ", stride: " << s.stride << ", start: " << s.start << ")"
              << std::endl;
    };
    std::vector<std::pair<DataFields, Selection>> selections;
    for (OutputFormat format : {_text, _binary}) {
      for (UInt c = 0; c < cases.size(); ++c) {
        const std::string name = std::string("field_") + formatName(format) +
                                 "_" + std::to_string(c) + ".cra";
        const Selection s = cases[c].selection;
        dumper->initDumper(name, cases[c].field, s.ratio, s.stride, s.start,
                           format);
        addSummary(name, cases[c].field, s);
        expected.push_back(std::make_unique<ExpectedFile>(name, format));
        selections.push_back({cases[c].field, s});
      }
      // Each component of a vector field, with and without stride and start
      for (UInt direction = 0; direction < 3; ++direction) {
        for (Selection s : {Selection{1.0, 1, 0}, Selection{0.5, 2, 1},
                            Selection{0.25, 3, 0}}) {
          const std::string name = std::string("vector_") +
                                   formatName(format) + "_" +
                                   std::to_string(direction) + "_" +
                                   std::to_string(s.stride) + ".cra";
          dumper->initVectorDumper(name, _top_velocities, direction, s.ratio,
                                   s.stride, s.start, format);
          addSummary(name, _top_velocities, vectorSelection(direction, s));
          expected.push_back(std::make_unique<ExpectedFile>(name, format));
          selections.push_back(
              {_top_velocities, vectorSelection(direction, s)});
        }
      }
    }

    auto expectDump = [&](UInt e) {
      upstreamDump(expected[e]->text, expected[e]->binary, expected[e]->format,
                   selections[e].first, selections[e].second);
      upstreamTime(expected[e]->timer, *model);
    };

    // First dump file by file, the next ones with dumpAll, with new values
    // and a new time each time
    for (UInt e = 0; e < expected.size(); ++e) {
      dumper->dump(expected[e]->name);
      expectDump(e);
    }
    for (unsigned d = 1; d <= 2; ++d) {
      strength = testValues(nb_values, 10 * d + 1);
      ids = testIds(nb_values, 10 * d + 2);
      point_fields.fill(10 * d + 3);
      TestRegister::setTimeStep(d * 7);
      dumper->dumpAll();
      for (UInt e = 0; e < expected.size(); ++e)
        expectDump(e);
    }

    dumper.reset();
    for (const auto &file : expected)
      file->check(dir);

    // The summary is complete once the model is destroyed
    model.reset();
    const std::string summary_file = readFile(dir + "Simulation_Summary.cra");
    EXPECT_NE(summary_file.find(summary.str()), std::string::npos)
        << "Simulation_Summary.cra lacks the expected lines:\n"
        << summary.str();
  });
}

/* -------------------------------------------------------------------------- */
// The output buffer: dumps of many sizes, ending at and around the buffer size
/* -------------------------------------------------------------------------- */
TEST(DataDumperOutput, DumpsAcrossBufferBoundaries) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    auto dumper = std::make_unique<DataDumper>(*model);

    // The field of the stride-1 dumpers has n values, the field of the
    // stride-2 dumpers 2n values, so that both dump n values
    std::vector<Real> contiguous;
    std::vector<Real> strided;
    TestRegister registrar;
    registrar.registerField(_maximum_normal_strength, &contiguous);
    registrar.registerField(_maximum_shear_strength, &strided);

    struct Output {
      std::string name;
      DataFields field;
      Selection selection;
      OutputFormat format;
    };
    const std::vector<Output> outputs = {
        {"text_stride1.cra", _maximum_normal_strength, {1.0, 1, 0}, _text},
        {"text_stride2.cra", _maximum_shear_strength, {0.5, 2, 1}, _text},
        {"binary_stride1.cra", _maximum_normal_strength, {1.0, 1, 0}, _binary},
        {"binary_stride2.cra", _maximum_shear_strength, {0.5, 2, 1}, _binary},
    };
    std::vector<std::unique_ptr<ExpectedFile>> expected;
    for (const Output &output : outputs) {
      dumper->initDumper(output.name, output.field, output.selection.ratio,
                         output.selection.stride, output.selection.start,
                         output.format);
      expected.push_back(
          std::make_unique<ExpectedFile>(output.name, output.format));
    }

    // Text values of 16 characters plus a space: the 64 KiB buffer is written
    // out when fewer than 33 bytes are free, after 4094 values, and 4096
    // values fill it exactly. Binary values of 8 bytes: 8192 values fill the
    // buffer exactly. The sizes cover dumps ending just before, at and just
    // after these points, dumps spanning several buffers, and empty dumps.
    struct Step {
      std::size_t nb_values;
      bool same_width;
    };
    const std::vector<Step> steps = {
        {0, true},     {1, true},     {4093, true},  {4094, true},
        {4095, true},  {4096, true},  {4097, true},  {8188, true},
        {8189, true},  {8191, true},  {8192, true},  {8193, true},
        {0, true},     {12288, true}, {16384, true}, {24577, true},
        {3, false},    {4094, false}, {50000, false}, {16384, false},
        {0, false},    {1, false},
    };
    unsigned seed = 100;
    for (const Step &step : steps) {
      ++seed;
      if (step.same_width) {
        contiguous = sameWidthValues(step.nb_values, seed);
        strided = sameWidthValues(2 * step.nb_values, seed);
      } else {
        contiguous = testValues(step.nb_values, seed);
        strided = testValues(2 * step.nb_values, seed);
      }
      dumper->dumpAll();
      for (UInt o = 0; o < outputs.size(); ++o) {
        upstreamDump(expected[o]->text, expected[o]->binary, outputs[o].format,
                     outputs[o].field, outputs[o].selection);
        upstreamTime(expected[o]->timer, *model);
      }
    }

    dumper.reset();
    for (const auto &file : expected)
      file->check(dir);
  });
}

/* -------------------------------------------------------------------------- */
// PointsDumper
/* -------------------------------------------------------------------------- */
// Point after point and field after field, with vector, scalar and integer fields
TEST(DataDumperOutput, PointsDumpsMatchUpstream) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    auto dumper = std::make_unique<DataDumper>(*model);
    PointFields point_fields;
    point_fields.registerFields();
    point_fields.fill(1);

    const std::vector<DataFields> fields = {_top_velocities, _id_crack,
                                            _normal_strength,
                                            _shear_velocity_jumps};
    const std::vector<UInt> few_points = {0, 5, nb_elements - 1, 37, 5, 200};
    // Many points, as a points dumper writes them one after the other
    std::vector<UInt> many_points(3000);
    for (UInt p = 0; p < many_points.size(); ++p)
      many_points[p] = (p * 37) % nb_elements;

    struct Output {
      std::string name;
      std::vector<UInt> points;
      OutputFormat format;
    };
    const std::vector<Output> outputs = {
        {"points_text.cra", few_points, _text},
        {"points_binary.cra", few_points, _binary},
        {"many_points_text.cra", many_points, _text},
        {"many_points_binary.cra", many_points, _binary},
        {"no_points_text.cra", {}, _text},
        {"no_points_binary.cra", {}, _binary},
    };
    std::vector<std::unique_ptr<ExpectedFile>> expected;
    for (const Output &output : outputs) {
      dumper->initPointsDumper(output.name, fields, output.points,
                               output.format);
      expected.push_back(
          std::make_unique<ExpectedFile>(output.name, output.format));
    }

    for (unsigned d = 0; d < 3; ++d) {
      point_fields.fill(20 + d);
      TestRegister::setTimeStep(3 * d);
      dumper->dumpAll();
      for (UInt o = 0; o < outputs.size(); ++o) {
        upstreamPointsDump(expected[o]->text, expected[o]->binary,
                           outputs[o].format, fields, outputs[o].points,
                           nb_elements);
        upstreamTime(expected[o]->timer, *model);
      }
    }

    dumper.reset();
    for (UInt o = 0; o < outputs.size(); ++o) {
      expected[o]->check(dir);
      expectFileBytes(dir + "Info_" + outputs[o].name,
                      upstreamPointsInfo(outputs[o].points));
    }
  });
}

// The jump fields are empty until the first computation of the jumps, so a
// points dumper of the initial state writes no value for them, also when an
// empty field comes last
TEST(DataDumperOutput, PointsDumpsWithEmptyFields) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    auto dumper = std::make_unique<DataDumper>(*model);
    PointFields point_fields;
    point_fields.registerFields();
    point_fields.fill(1);
    ASSERT_EQ(modelProfile(_normal_displacement_jumps).size(), 0u);
    ASSERT_EQ(modelProfile(_shear_velocity_jumps).size(), 0u);

    struct Output {
      std::string name;
      std::vector<DataFields> fields;
      OutputFormat format;
    };
    const std::vector<DataFields> empty_last = {_top_displacements,
                                                _normal_displacement_jumps};
    const std::vector<DataFields> empty_around = {
        _normal_displacement_jumps, _top_velocities, _id_crack,
        _shear_velocity_jumps};
    const std::vector<Output> outputs = {
        {"empty_last_text.cra", empty_last, _text},
        {"empty_last_binary.cra", empty_last, _binary},
        {"empty_around_text.cra", empty_around, _text},
        {"empty_around_binary.cra", empty_around, _binary},
    };
    const std::vector<UInt> points = {0, 5, nb_elements - 1};
    std::vector<std::unique_ptr<ExpectedFile>> expected;
    for (const Output &output : outputs) {
      dumper->initPointsDumper(output.name, output.fields, points,
                               output.format);
      expected.push_back(
          std::make_unique<ExpectedFile>(output.name, output.format));
    }

    dumper->dumpAll();
    for (UInt o = 0; o < outputs.size(); ++o) {
      upstreamPointsDump(expected[o]->text, expected[o]->binary,
                         outputs[o].format, outputs[o].fields, points,
                         nb_elements);
      upstreamTime(expected[o]->timer, *model);
    }

    dumper.reset();
    for (UInt o = 0; o < outputs.size(); ++o)
      expected[o]->check(dir);
  });
}

// A points dumper writes all the values of each field at each point, on any
// number of elements n. Upstream computed the number of values per point as
// (UInt)((1.0/n)*field size), which is one less for some n (49, 98, 103, ...):
// a vector field lost a component and was read with the wrong stride, and a
// scalar field was left out. On the other grid sizes the files must hold
// upstream's bytes.
TEST(DataDumperOutput, PointsDumpsOnAnyGridSize) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    std::vector<UInt> grid_sizes;
    for (UInt n = 1; n <= 260; ++n)
      grid_sizes.push_back(n);
    for (UInt n : {1000u, 4095u, 4096u, 4097u, 10007u})
      grid_sizes.push_back(n);

    const std::vector<DataFields> fields = {_top_velocities, _id_crack,
                                            _normal_strength};
    const std::vector<UInt> values_per_point = {3, 1, 1};
    std::vector<UInt> upstream_wrong_below_200;

    for (UInt n : grid_sizes) {
      SCOPED_TRACE(std::to_string(n) + " elements");
      CrackProfile velocities({n, 1}, 3 * n);
      fillProfile(velocities, n);
      std::vector<UInt> ids = testIds(n, n + 1);
      std::vector<Real> strength = testValues(n, n + 2);
      TestRegister registrar;
      registrar.registerField(_top_velocities, &velocities);
      registrar.registerField(_id_crack, &ids);
      registrar.registerField(_normal_strength, &strength);
      const std::vector<UInt> points = {0, n / 2, n - 1};

      const Real upstream_ratio = 1.0 / (Real)(n);
      const bool upstream_right = (UInt)(upstream_ratio * (3 * n)) == 3 &&
                                  (UInt)(upstream_ratio * n) == 1;
      if (!upstream_right && n < 200)
        upstream_wrong_below_200.push_back(n);

      for (OutputFormat format : {_text, _binary}) {
        const std::string name =
            "points_" + std::to_string(n) + "_" + formatName(format) + ".cra";
        {
          PointsDumper dumper(fields, points, n);
          dumper.init(dir + name, format);
          dumper.dump();
          dumper.endl();
        }

        std::ostringstream text;
        std::string binary;
        for (UInt point : points) {
          for (UInt f = 0; f < fields.size(); ++f) {
            const UInt size = values_per_point[f];
            withFieldData(fields[f], [&](const auto &data) {
              for (UInt i = 0; i < size; ++i) {
                if (format == _text) {
                  text << std::scientific << std::setprecision(9)
                       << data[point * size + i] << " ";
                } else {
                  Real to_write = (Real)(data[point * size + i]);
                  binary.append((const char *)(&to_write), sizeof(Real));
                }
              }
            });
          }
        }
        if (format == _text)
          text << std::endl;
        const std::string expected = format == _text ? text.str() : binary;
        expectFileBytes(dir + name, expected);

        if (upstream_right) {
          std::ostringstream upstream_text;
          std::string upstream_binary;
          upstreamPointsDump(upstream_text, upstream_binary, format, fields,
                             points, n);
          EXPECT_EQ(expected,
                    format == _text ? upstream_text.str() : upstream_binary);
        }
      }
    }
    // the grid sizes on which upstream was wrong are among those tested
    EXPECT_EQ(upstream_wrong_below_200,
              (std::vector<UInt>{49, 98, 103, 107, 161, 187, 196, 197}));
  });
}

// The overloads of initPointsDumper without a list of fields dump
// standard_fields_history and ignore their format argument: upstream passes
// it on to no one and always writes text
TEST(DataDumperOutput, StandardPointsDumpersAlwaysWriteText) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    auto dumper = std::make_unique<DataDumper>(*model);
    PointFields point_fields;
    point_fields.registerFields();

    const std::vector<UInt> points = {3, 100, 511, 64};
    dumper->initPointsDumper("standard_text.cra", points, _text);
    dumper->initPointsDumper("standard_binary.cra", points, _binary);
    // start 40, end 200, 7 points: spacing 22, first point 40 + 11
    const UInt start = 40, end = 200, nb_obs_points = 7;
    dumper->initPointsDumper("spaced_binary.cra", start, end, nb_obs_points,
                             _binary);
    std::vector<UInt> spaced_points(nb_obs_points);
    UInt point_spacing = (end - start) / nb_obs_points;
    UInt pos = start + (UInt)(0.5 * point_spacing);
    for (UInt p = 0; p < nb_obs_points; ++p) {
      spaced_points[p] = pos;
      pos += point_spacing;
    }

    std::vector<std::unique_ptr<ExpectedFile>> expected;
    expected.push_back(std::make_unique<ExpectedFile>("standard_text.cra", _text));
    expected.push_back(std::make_unique<ExpectedFile>("standard_binary.cra", _text));
    expected.push_back(std::make_unique<ExpectedFile>("spaced_binary.cra", _text));
    const std::vector<std::vector<UInt>> expected_points = {points, points,
                                                            spaced_points};

    for (unsigned d = 0; d < 2; ++d) {
      point_fields.fill(30 + d);
      TestRegister::setTimeStep(d + 1);
      dumper->dumpAll();
      for (UInt o = 0; o < expected.size(); ++o) {
        upstreamPointsDump(expected[o]->text, expected[o]->binary, _text,
                           standard_fields_history, expected_points[o],
                           nb_elements);
        upstreamTime(expected[o]->timer, *model);
      }
    }

    dumper.reset();
    for (UInt o = 0; o < expected.size(); ++o) {
      expected[o]->check(dir);
      expectFileBytes(dir + "Info_" + expected[o]->name,
                      upstreamPointsInfo(expected_points[o]));
    }
  });
}

/* -------------------------------------------------------------------------- */
// Number formatting: a text dump writes for each value the characters that
// `stream << std::scientific << std::setprecision(9) << value` writes, for
// edge cases (signed zeros, infinities, NaN, subnormals, rounding ties,
// carries into the exponent) and for a large number of random values
/* -------------------------------------------------------------------------- */
Real fromBits(std::uint64_t bits) {
  Real value;
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

// Dumps values with a text Dumper and compares each value it wrote with the
// stream's characters, reporting the first few differences
template <typename T> void expectTextDumpMatchesStream(std::vector<T> values) {
  runInChild([&] {
    const std::string dir = makeOutputDir();
    const DataFields field =
        std::is_same<T, UInt>::value ? _id_crack : _maximum_normal_strength;
    TestRegister registrar;
    registrar.registerField(field, &values);
    {
      Dumper dumper(field, 1.0, 1, 0);
      dumper.init(dir + "values.cra", _text);
      dumper.dump();
    }
    const std::string written = readFile(dir + "values.cra");

    std::ostringstream stream;
    stream << std::scientific << std::setprecision(9);
    UInt nb_differences = 0;
    std::size_t position = 0;
    for (T value : values) {
      stream.str("");
      stream << value;
      const std::size_t space = std::min(written.find(' ', position), written.size());
      const std::string actual = written.substr(position, space - position);
      if (actual != stream.str()) {
        if (nb_differences < 10) {
          ADD_FAILURE() << "stream wrote \"" << stream.str()
                        << "\", the dumper wrote \"" << actual << "\"";
        }
        ++nb_differences;
      }
      position = space + 1;
    }
    EXPECT_EQ(nb_differences, 0u) << "out of " << values.size() << " values";
    EXPECT_EQ(position, written.size()) << "the dump has more values";
  });
}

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

TEST(TextOutputFormat, RealEdgeCasesMatchStream) {
  expectTextDumpMatchesStream(edgeCaseReals());
}

TEST(TextOutputFormat, RandomBitPatternsMatchStream) {
  // Uniform over all bit patterns: every exponent, subnormals, NaN payloads
  std::mt19937_64 generator(20261201);
  std::vector<Real> values(1000000);
  for (Real &value : values)
    value = fromBits(generator());
  expectTextDumpMatchesStream(values);
}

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
  expectTextDumpMatchesStream(values);
}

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
  expectTextDumpMatchesStream(values);
}

/* -------------------------------------------------------------------------- */
// Stream states other than the default: the dumpers must insert into the
// stream as upstream did
/* -------------------------------------------------------------------------- */
// Decimal comma and grouped thousands, as in many European locales
struct CommaNumpunct : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return '\''; }
  std::string do_grouping() const override { return "\3"; }
};

std::locale commaLocale() {
  return std::locale(std::locale::classic(), new CommaNumpunct);
}

// One change of stream state, applied to the output file and to the stream
// that builds the expected bytes
struct StreamChange {
  const char *description;
  void (*apply)(std::ostream &);
};

const std::vector<StreamChange> &streamChanges() {
  static const std::vector<StreamChange> changes = {
      {"default state", [](std::ostream &) {}},
      {"comma locale", [](std::ostream &s) { s.imbue(commaLocale()); }},
      {"back to the classic locale",
       [](std::ostream &s) { s.imbue(std::locale::classic()); }},
      {"uppercase", [](std::ostream &s) { s << std::uppercase; }},
      {"no uppercase", [](std::ostream &s) { s << std::nouppercase; }},
      {"showpos", [](std::ostream &s) { s << std::showpos; }},
      {"no showpos", [](std::ostream &s) { s << std::noshowpos; }},
      {"width and fill",
       [](std::ostream &s) { s << std::setw(30) << std::setfill('*'); }},
      {"left aligned width",
       [](std::ostream &s) { s << std::left << std::setw(25); }},
      {"right aligned", [](std::ostream &s) { s << std::right; }},
      {"precision 3", [](std::ostream &s) { s << std::setprecision(3); }},
      {"fixed", [](std::ostream &s) { s << std::fixed; }},
      {"showpoint", [](std::ostream &s) { s << std::showpoint; }},
      {"no showpoint", [](std::ostream &s) { s << std::noshowpoint; }},
      {"hexadecimal integers", [](std::ostream &s) { s << std::hex; }},
      {"decimal integers", [](std::ostream &s) { s << std::dec; }},
      {"comma locale again", [](std::ostream &s) { s.imbue(commaLocale()); }},
      {"classic locale again",
       [](std::ostream &s) { s.imbue(std::locale::classic()); }},
  };
  return changes;
}

// Dumper and PointsDumper on files whose stream state changes between dumps.
// A Dumper's file thus mixes dumps written through the buffer and dumps
// written by stream insertion.
TEST(DataDumperOutput, StreamStateChangesFallBackToStreamInsertion) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    PointFields point_fields;
    point_fields.registerFields();
    point_fields.fill(1);
    std::vector<Real> strength = testValues(9000, 2);
    std::vector<UInt> ids = testIds(9000, 3);
    TestRegister registrar;
    registrar.registerField(_maximum_normal_strength, &strength);
    registrar.registerField(_frictional_strength, &strength);
    registrar.registerField(_id_crack, &ids);

    // _id_crack points to the model-sized ids of point_fields while the
    // points dumper dumps, and to ids while the field dumper dumps
    struct Output {
      std::string name;
      std::unique_ptr<Dumper> dumper;
      std::ostringstream expected;
    };
    std::vector<Output> outputs(4);
    outputs[0].name = "reals.cra";
    outputs[0].dumper = std::make_unique<Dumper>(_maximum_normal_strength, 1.0, 1, 0);
    outputs[1].name = "strided_reals.cra";
    outputs[1].dumper = std::make_unique<Dumper>(_frictional_strength, 0.25, 3, 2);
    outputs[2].name = "ids.cra";
    outputs[2].dumper = std::make_unique<Dumper>(_id_crack, 1.0, 1, 0);
    const std::vector<DataFields> fields = {_top_velocities, _id_crack,
                                            _normal_strength};
    std::vector<UInt> points(1500);
    for (UInt p = 0; p < points.size(); ++p)
      points[p] = (p * 11) % nb_elements;
    outputs[3].name = "points.cra";
    outputs[3].dumper = std::make_unique<PointsDumper>(fields, points, nb_elements);
    for (Output &output : outputs)
      output.dumper->init(dir + output.name, _text);

    const Selection s_reals = {1.0, 1, 0};
    const Selection s_strided = {0.25, 3, 2};
    unsigned seed = 10;
    for (const StreamChange &change : streamChanges()) {
      SCOPED_TRACE(change.description);
      ++seed;
      strength = testValues(9000, seed);
      point_fields.fill(seed);
      std::string unused;

      for (Output &output : outputs) {
        change.apply(output.dumper->getFile());
        change.apply(output.expected);
      }
      outputs[0].dumper->dump();
      upstreamDump(outputs[0].expected, unused, _text, _maximum_normal_strength,
                   s_reals);
      outputs[1].dumper->dump();
      upstreamDump(outputs[1].expected, unused, _text, _frictional_strength,
                   s_strided);
      registrar.registerField(_id_crack, &ids);
      ids = testIds(9000, seed);
      outputs[2].dumper->dump();
      upstreamDump(outputs[2].expected, unused, _text, _id_crack, s_reals);
      registrar.registerField(_id_crack, &point_fields.id_crack);
      outputs[3].dumper->dump();
      upstreamPointsDump(outputs[3].expected, unused, _text, fields, points,
                         nb_elements);
      // upstreamTextDump and upstreamPointsDump end the line: DataDumper's endl
      for (UInt o = 0; o < outputs.size(); ++o)
        outputs[o].dumper->endl();
    }

    for (Output &output : outputs) {
      output.dumper.reset();
      expectFileBytes(dir + output.name, output.expected.str());
    }
  });
}

// A locale set globally before the dumpers open their files is imbued in
// every stream they open, the Timer_ files included
TEST(DataDumperOutput, GlobalCommaLocaleFallsBack) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    PointFields point_fields;
    point_fields.registerFields();
    std::vector<Real> strength;
    TestRegister registrar;
    registrar.registerField(_maximum_normal_strength, &strength);

    std::locale::global(commaLocale());
    auto dumper = std::make_unique<DataDumper>(*model);
    const std::vector<DataFields> fields = {_top_velocities, _id_crack,
                                            _normal_strength};
    const std::vector<UInt> points = {1, 2, 300, 2};
    dumper->initDumper("reals.cra", _maximum_normal_strength);
    dumper->initDumper("ids.cra", _id_crack, 0.5, 2, 1);
    dumper->initPointsDumper("points.cra", fields, points);
    dumper->initDumper("reals_binary.cra", _maximum_normal_strength, 1.0, 1, 0,
                       _binary);

    // Built after the global locale was set, as the dumpers' streams were
    ExpectedFile reals("reals.cra", _text), ids("ids.cra", _text),
        points_file("points.cra", _text),
        reals_binary("reals_binary.cra", _binary);
    for (unsigned d = 0; d < 3; ++d) {
      strength = testValues(6000, 40 + d);
      point_fields.fill(50 + d);
      TestRegister::setTimeStep(d * 1000 + 1);
      // The global locale may change after the files are opened: only the
      // locale of each stream counts
      if (d == 2)
        std::locale::global(std::locale::classic());
      dumper->dumpAll();
      std::string unused;
      std::ostringstream unused_text;
      upstreamDump(reals.text, unused, _text, _maximum_normal_strength,
                   {1.0, 1, 0});
      upstreamDump(ids.text, unused, _text, _id_crack, {0.5, 2, 1});
      upstreamPointsDump(points_file.text, unused, _text, fields, points,
                         nb_elements);
      upstreamDump(unused_text, reals_binary.binary, _binary,
                   _maximum_normal_strength, {1.0, 1, 0});
      for (ExpectedFile *file : {&reals, &ids, &points_file, &reals_binary})
        upstreamTime(file->timer, *model);
    }

    dumper.reset();
    for (ExpectedFile *file : {&reals, &ids, &points_file, &reals_binary})
      file->check(dir);
    // The test would show nothing if the expected text had no comma
    EXPECT_NE(reals.text.str().find(','), std::string::npos);
  });
}

// A locale with a decimal comma installed on this system, or "" if none
std::string findCommaLocaleName() {
  for (const char *name : {"de_DE.UTF-8", "de_DE.utf8", "de_DE", "fr_FR.UTF-8",
                           "fr_FR.utf8", "fr_FR", "nl_NL.UTF-8", "it_IT.UTF-8"}) {
    try {
      std::locale locale(name);
      if (std::use_facet<std::numpunct<char>>(locale).decimal_point() == ',')
        return name;
    } catch (const std::runtime_error &) {
    }
  }
  return "";
}

// Named locales also set the locale of the C library, whose decimal point
// snprintf uses. The dumpers' streams keep the classic locale when only the C
// locale changes, and get the named locale when it is set as the global C++
// locale before the files are opened.
void dumpUnderNamedLocale(const std::string &locale_name, bool global_cpp) {
  const std::string dir = makeOutputDir();
  auto model = makeModel(dir);
  PointFields point_fields;
  point_fields.registerFields();
  std::vector<Real> strength;
  TestRegister registrar;
  registrar.registerField(_maximum_normal_strength, &strength);

  if (global_cpp)
    std::locale::global(std::locale(locale_name));
  else
    ASSERT_NE(std::setlocale(LC_ALL, locale_name.c_str()), nullptr);

  auto dumper = std::make_unique<DataDumper>(*model);
  const std::vector<DataFields> fields = {_top_velocities, _id_crack};
  const std::vector<UInt> points = {7, 8, 9};
  dumper->initDumper("reals.cra", _maximum_normal_strength);
  dumper->initDumper("ids.cra", _id_crack);
  dumper->initPointsDumper("points.cra", fields, points);
  ExpectedFile reals("reals.cra", _text), ids("ids.cra", _text),
      points_file("points.cra", _text);
  for (unsigned d = 0; d < 2; ++d) {
    strength = testValues(5000, 60 + d);
    point_fields.fill(70 + d);
    TestRegister::setTimeStep(d + 5);
    dumper->dumpAll();
    std::string unused;
    upstreamDump(reals.text, unused, _text, _maximum_normal_strength,
                 {1.0, 1, 0});
    upstreamDump(ids.text, unused, _text, _id_crack, {1.0, 1, 0});
    upstreamPointsDump(points_file.text, unused, _text, fields, points,
                       nb_elements);
    for (ExpectedFile *file : {&reals, &ids, &points_file})
      upstreamTime(file->timer, *model);
  }
  dumper.reset();
  for (ExpectedFile *file : {&reals, &ids, &points_file})
    file->check(dir);
  const bool has_comma = reals.text.str().find(',') != std::string::npos;
  EXPECT_EQ(has_comma, global_cpp);
}

TEST(DataDumperOutput, NamedCommaLocaleInCLibrary) {
  const std::string name = findCommaLocaleName();
  if (name.empty())
    GTEST_SKIP() << "no locale with a decimal comma is installed";
  runInChild([&] { dumpUnderNamedLocale(name, false); });
}

TEST(DataDumperOutput, NamedCommaLocaleAsGlobalLocale) {
  const std::string name = findCommaLocaleName();
  if (name.empty())
    GTEST_SKIP() << "no locale with a decimal comma is installed";
  runInChild([&] { dumpUnderNamedLocale(name, true); });
}

/* -------------------------------------------------------------------------- */
// Flushing: when a dump call returns, its data is in the file on disk
/* -------------------------------------------------------------------------- */
TEST(DataDumperOutput, FilesAreCompleteAfterEachDump) {
  runInChild([] {
    const std::string dir = makeOutputDir();
    auto model = makeModel(dir);
    auto dumper = std::make_unique<DataDumper>(*model);
    PointFields point_fields;
    point_fields.registerFields();
    std::vector<Real> strength;
    TestRegister registrar;
    registrar.registerField(_maximum_normal_strength, &strength);

    // Sizes large enough to leave part of each dump in the output buffer
    const std::vector<DataFields> fields = {_top_velocities, _id_crack,
                                            _normal_strength};
    std::vector<UInt> points(2500);
    for (UInt p = 0; p < points.size(); ++p)
      points[p] = (p * 13) % nb_elements;

    struct Output {
      std::string name;
      OutputFormat format;
      bool is_points;
      Selection selection;
    };
    const std::vector<Output> outputs = {
        {"text.cra", _text, false, {1.0, 1, 0}},
        {"text_strided.cra", _text, false, {0.5, 2, 1}},
        {"binary.cra", _binary, false, {1.0, 1, 0}},
        {"binary_strided.cra", _binary, false, {0.5, 2, 1}},
        {"points_text.cra", _text, true, {}},
        {"points_binary.cra", _binary, true, {}},
    };
    std::vector<std::unique_ptr<ExpectedFile>> expected;
    for (const Output &output : outputs) {
      if (output.is_points)
        dumper->initPointsDumper(output.name, fields, points, output.format);
      else
        dumper->initDumper(output.name, _maximum_normal_strength,
                           output.selection.ratio, output.selection.stride,
                           output.selection.start, output.format);
      expected.push_back(
          std::make_unique<ExpectedFile>(output.name, output.format));
    }
    auto expectDump = [&](UInt o) {
      if (outputs[o].is_points)
        upstreamPointsDump(expected[o]->text, expected[o]->binary,
                           outputs[o].format, fields, points, nb_elements);
      else
        upstreamDump(expected[o]->text, expected[o]->binary, outputs[o].format,
                     _maximum_normal_strength, outputs[o].selection);
      upstreamTime(expected[o]->timer, *model);
    };

    for (unsigned d = 0; d < 3; ++d) {
      SCOPED_TRACE("dump " + std::to_string(d));
      strength = testValues(30001, 80 + d);
      point_fields.fill(90 + d);
      TestRegister::setTimeStep(d);
      if (d < 2) {
        // dump(filename): the file is complete right after the call, before
        // the other files are dumped
        for (UInt o = 0; o < outputs.size(); ++o) {
          dumper->dump(outputs[o].name);
          expectDump(o);
          expected[o]->check(dir);
        }
      } else {
        dumper->dumpAll();
        for (UInt o = 0; o < outputs.size(); ++o) {
          expectDump(o);
          expected[o]->check(dir);
        }
      }
    }
  });
}

/* -------------------------------------------------------------------------- */
// DataDumper::dump with a file name that no dumper writes to
/* -------------------------------------------------------------------------- */
TEST(DataDumperOutputDeathTest, DumpOfUnknownFileIsAnError) {
  EXPECT_DEATH(
      {
        childWatchdog();
        const std::string dir = makeOutputDir();
        auto model = makeModel(dir);
        DataDumper dumper(*model);
        dumper.initDumper("known.cra", _top_velocities);
        dumper.dump("unknown.cra");
      },
      "No dumper writing to unknown.cra");
}

} // namespace
