/* Checks of whole models, each run in a child process started afresh
 * (death test style threadsafe: fork and exec). DataRegister is static, so a
 * process can hold one model at a time, and the OpenMP runtime of GCC does
 * not survive a plain fork once the parent has run a parallel region. A check
 * returns the problems it found; the child prints them and exits with 0 if
 * there are none. The checks compare the bytes of every registered field. */
#ifndef MODEL_TEST_CHILDREN_HH
#define MODEL_TEST_CHILDREN_HH

#include "data_register.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace model_tests {

// Problems found by a check, written to std::cerr by runInChild
using Failures = std::vector<std::string>;

inline void expect(Failures & failures, bool condition, const std::string & what) {
  if (!condition)
    failures.push_back(what);
}

inline void runInChild(Failures (*check)()) {
  Failures failures = check();
  for (const std::string & failure : failures)
    std::cerr << "FAILED: " << failure << std::endl;
  std::exit(failures.empty() ? 0 : 1);
}

// The bytes of every field registered in the DataRegister, by field
using Snapshot = std::map<DataFields, std::vector<unsigned char>>;

struct FieldReader : public DataRegister {
  static Snapshot take() {
    Snapshot snapshot;
    for (auto & entry : datas) {
      const DataTypes & data = entry.second;
      const unsigned char * bytes = nullptr;
      std::size_t size = 0;
      if (data.vec_double) {
        bytes = reinterpret_cast<const unsigned char *>(data.vec_double->data());
        size = data.vec_double->size() * sizeof(Real);
      } else if (data.vec_uint) {
        bytes = reinterpret_cast<const unsigned char *>(data.vec_uint->data());
        size = data.vec_uint->size() * sizeof(UInt);
      } else if (data.crack_prof && data.crack_prof->size() > 0) {
        bytes = reinterpret_cast<const unsigned char *>(&(*data.crack_prof)[0]);
        size = data.crack_prof->size() * sizeof(Real);
      }
      snapshot[entry.first].assign(bytes, bytes + size);
    }
    return snapshot;
  }
};

// The first field that differs, or "" if none does
inline std::string firstDifference(const Snapshot & a, const Snapshot & b) {
  if (a.size() != b.size())
    return "different sets of registered fields";
  for (auto & entry : a) {
    auto other = b.find(entry.first);
    if (other == b.end() || other->second != entry.second)
      return "field " + std::to_string(entry.first) + " differs";
  }
  return "";
}

// Sets the number of threads of the next parallel regions and returns the
// number a parallel region really gets (OMP_THREAD_LIMIT may make it smaller)
inline int setThreads(int nb_threads) {
#if defined(_OPENMP)
  omp_set_dynamic(0);
  omp_set_num_threads(nb_threads);
  int team_size = 0;
#pragma omp parallel
  {
#pragma omp single
    team_size = omp_get_num_threads();
  }
  return team_size;
#else
  (void)nb_threads;
  return 1;
#endif
}

} // namespace model_tests

// A gtest expectation that the check passes in a child process
#define EXPECT_CHECK_PASSES(check)                                                                 \
  do {                                                                                             \
    GTEST_FLAG_SET(death_test_style, "threadsafe");                                                \
    EXPECT_EXIT(model_tests::runInChild(check), ::testing::ExitedWithCode(0), "");                 \
  } while (0)

#endif
