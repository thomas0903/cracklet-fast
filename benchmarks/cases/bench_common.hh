/**
 * @file   bench_common.hh
 *
 * @brief  Helpers shared by the benchmark cases: command line, phase timing,
 *         final field dumps and the observable time series.
 *
 * Only the public cRacklet API of upstream commit 64520a3 is used, so the
 * cases build against upstream and against the optimised fork alike.
 *
 * Command line of every case:
 *   --nx N --nz N --steps N   grid size and number of time steps
 *   --out DIR                 directory for cRacklet's own files (summary,
 *                             restart files) and for the dumps below
 *   --dump                    write the final fields and the observables
 *   --log-every N             observable interval in steps (default steps/100)
 *   --st-dumps                only cases that support it: also write the binary
 *                             space-time dumps of the upstream program
 *
 * At exit a case prints one line "[bench] setup_s=... solve_s=... dump_s=..."
 * that benchmarks/run.py records next to the wall time it measures itself.
 */
/* -------------------------------------------------------------------------- */
#ifndef BENCH_COMMON_HH
#define BENCH_COMMON_HH
/* -------------------------------------------------------------------------- */
#include "data_register.hh"
#include "crack_profile.hh"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <utility>
#include <vector>
/* -------------------------------------------------------------------------- */

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "Field dumps are written in native byte order and must be little endian"
#endif

namespace bench {

/* -------------------------------------------------------------------------- */
struct Options {
  std::string name;   // case name, written to the dump metadata
  UInt nx = 0;
  UInt nz = 1;        // 1 for 2D cases
  UInt steps = 0;
  std::string out = "./";
  bool dump = false;
  UInt log_every = 0;
  bool has_st_dumps = false; // set in the defaults of cases that support --st-dumps
  bool st_dumps = false;

  bool is3d() const { return nz > 1; }
  UInt index(UInt ix, UInt iz = 0) const { return ix + iz * nx; }
};

[[noreturn]] inline void usage(const Options &defaults, int status) {
  std::ostream &os = status == 0 ? std::cout : std::cerr;
  os << "usage: bench_" << defaults.name << " [--nx N]"
     << (defaults.is3d() ? " [--nz N]" : "")
     << " [--steps N] [--out DIR] [--dump] [--log-every N]"
     << (defaults.has_st_dumps ? " [--st-dumps]" : "") << "\n"
     << "defaults: --nx " << defaults.nx;
  if (defaults.is3d())
    os << " --nz " << defaults.nz;
  os << " --steps " << defaults.steps << " --out ./\n";
  std::exit(status);
}

inline void makeDirectories(const std::string &path) {
  for (std::size_t pos = 1; pos != std::string::npos;) {
    pos = path.find('/', pos + 1);
    mkdir(path.substr(0, pos).c_str(), 0777);
  }
}

/// Parse the command line. `defaults` carries the case name and default sizes.
inline Options parseOptions(int argc, char *argv[], Options defaults) {
  Options opt = defaults;
  auto number = [&](int &i) -> UInt {
    if (i + 1 >= argc)
      usage(defaults, 2);
    char *end = nullptr;
    long value = std::strtol(argv[++i], &end, 10);
    if (*end != '\0' || value < 0)
      usage(defaults, 2);
    return static_cast<UInt>(value);
  };
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "--nx")
      opt.nx = number(i);
    else if (arg == "--nz" && defaults.is3d())
      opt.nz = number(i);
    else if (arg == "--steps")
      opt.steps = number(i);
    else if (arg == "--log-every")
      opt.log_every = number(i);
    else if (arg == "--out" && i + 1 < argc)
      opt.out = argv[++i];
    else if (arg == "--dump")
      opt.dump = true;
    else if (arg == "--st-dumps" && defaults.has_st_dumps)
      opt.st_dumps = true;
    else if (arg == "--help" || arg == "-h")
      usage(defaults, 0);
    else
      usage(defaults, 2);
  }
  if (opt.nx < 2 || opt.nz < 1 || opt.steps < 1 || (defaults.is3d() && opt.nz < 2))
    usage(defaults, 2);
  if (opt.out.empty() || opt.out.back() != '/')
    opt.out += '/'; // cRacklet appends file names to the output directory
  makeDirectories(opt.out);
  if (opt.log_every == 0)
    opt.log_every = std::max<UInt>(1, opt.steps / 100);
  return opt;
}

/* -------------------------------------------------------------------------- */
/// Wall-clock time of consecutive program phases, printed as one line.
class Phases {
  using Clock = std::chrono::steady_clock;

public:
  void end(const std::string &phase) {
    Clock::time_point now = Clock::now();
    times.emplace_back(phase, std::chrono::duration<double>(now - last).count());
    last = now;
  }

  void report() const {
    std::cout << "[bench]";
    for (const auto &t : times)
      std::cout << ' ' << t.first << "_s=" << std::setprecision(9) << t.second;
    std::cout << std::endl;
  }

private:
  Clock::time_point last = Clock::now();
  std::vector<std::pair<std::string, double>> times;
};

/* -------------------------------------------------------------------------- */
/// Call fn with the registered field as a std::vector of Real or UInt.
template <class Fn> void visitField(DataFields field, Fn &&fn) {
  DataTypes data = DataRegister::readData(field);
  if (data.crack_prof)
    fn(static_cast<const CrackProfile *>(data.crack_prof)->getValues());
  else if (data.vec_double)
    fn(static_cast<const std::vector<Real> &>(*data.vec_double));
  else if (data.vec_uint)
    fn(static_cast<const std::vector<UInt> &>(*data.vec_uint));
  else {
    std::cerr << "bench: field " << datafields_name[field] << " is not registered" << std::endl;
    std::exit(1);
  }
}

inline Real fieldValue(DataFields field, UInt i) {
  Real value = 0;
  visitField(field, [&](const auto &v) { value = v.at(i); });
  return value;
}

inline Real fieldMax(DataFields field) {
  Real value = 0;
  visitField(field, [&](const auto &v) { value = *std::max_element(v.begin(), v.end()); });
  return value;
}

inline Real fieldMin(DataFields field) {
  Real value = 0;
  visitField(field, [&](const auto &v) { value = *std::min_element(v.begin(), v.end()); });
  return value;
}

inline Real fieldMean(DataFields field) {
  Real sum = 0;
  std::size_t n = 0;
  visitField(field, [&](const auto &v) {
    for (auto x : v)
      sum += x;
    n = v.size();
  });
  return sum / n;
}

/* -------------------------------------------------------------------------- */
/// Final fields as raw little-endian float64 files with a JSON sidecar.
/// Element (ix, iz), component c is stored at ((iz * nx) + ix) * ncomp + c.
class FieldWriter {
public:
  explicit FieldWriter(const Options &opt) : opt(opt), dir(opt.out + "fields/") {
    makeDirectories(dir);
  }

  void write(DataFields field, const std::string &name) {
    std::vector<double> values;
    visitField(field, [&](const auto &v) { values.assign(v.begin(), v.end()); });
    std::size_t n_elements = std::size_t(opt.nx) * opt.nz;
    if (values.size() % n_elements != 0) {
      std::cerr << "bench: field " << name << " has " << values.size()
                << " values, not a multiple of " << n_elements << std::endl;
      std::exit(1);
    }
    std::ofstream raw(dir + name + ".f64", std::ios::binary);
    raw.write(reinterpret_cast<const char *>(values.data()),
              values.size() * sizeof(double));
    std::ofstream meta(dir + name + ".json");
    meta << "{\"name\": \"" << name << "\", \"description\": \""
         << datafields_name[field] << "\", \"dtype\": \"<f8\", \"shape\": ["
         << opt.nz << ", " << opt.nx << ", " << values.size() / n_elements
         << "], \"dims\": [\"z\", \"x\", \"component\"]}\n";
  }

  void write(const std::vector<std::pair<DataFields, std::string>> &fields) {
    for (const auto &f : fields)
      write(f.first, f.second);
  }

private:
  const Options &opt;
  std::string dir;
};

/* -------------------------------------------------------------------------- */
/// Scalar observables written every opt.log_every steps to observables.txt,
/// one row per record, 17 significant digits. Does nothing without --dump.
class ObservableLog {
public:
  explicit ObservableLog(const Options &opt) : opt(opt) {}

  void column(const std::string &name, std::function<Real()> value) {
    columns.emplace_back(name, std::move(value));
  }

  /// Call after `step` steps have completed (step counts from 1).
  void record(UInt step) {
    if (!opt.dump || (step % opt.log_every != 0 && step != opt.steps))
      return;
    if (!file.is_open())
      open();
    file << step;
    for (auto &c : columns)
      file << ' ' << c.second();
    file << '\n';
  }

private:
  void open() {
    file.open(opt.out + "observables.txt");
    file << std::setprecision(17) << "# step";
    for (auto &c : columns)
      file << ' ' << c.first;
    file << '\n';
    std::ofstream meta(opt.out + "case.json");
    meta << "{\"case\": \"" << opt.name << "\", \"nx\": " << opt.nx
         << ", \"nz\": " << opt.nz << ", \"steps\": " << opt.steps
         << ", \"log_every\": " << opt.log_every << "}\n";
  }

  const Options &opt;
  std::vector<std::pair<std::string, std::function<Real()>>> columns;
  std::ofstream file;
};

/* -------------------------------------------------------------------------- */
/// Element indices of the left half of the interface (x < nx/2), all z.
inline std::vector<UInt> leftHalf(const Options &opt) {
  std::vector<UInt> points;
  for (UInt ix = 0; ix < opt.nx / 2; ++ix)
    for (UInt iz = 0; iz < opt.nz; ++iz)
      points.push_back(opt.index(ix, iz));
  return points;
}

/// The fields written by every cohesive case.
inline std::vector<std::pair<DataFields, std::string>> cohesiveFields() {
  return {{_top_displacements, "top_displacements"},
          {_bottom_displacements, "bottom_displacements"},
          {_top_velocities, "top_velocities"},
          {_bottom_velocities, "bottom_velocities"},
          {_interface_tractions, "interface_tractions"},
          {_normal_strength, "normal_strength"},
          {_shear_strength, "shear_strength"},
          {_id_crack, "id_crack"}};
}

} // namespace bench

#endif /* BENCH_COMMON_HH */
