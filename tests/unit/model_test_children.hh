/* Checks of whole models, each run in a child process started afresh
 * (death test style threadsafe: fork and exec). DataRegister is static, so a
 * process can hold one model at a time, and the OpenMP runtime of GCC does
 * not survive a plain fork once the parent has run a parallel region. A check
 * returns the problems it found; the child prints them and exits with 0 if
 * there are none. */
#ifndef MODEL_TEST_CHILDREN_HH
#define MODEL_TEST_CHILDREN_HH

#include <gtest/gtest.h>

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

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

} // namespace model_tests

// A gtest expectation that the check passes in a child process
#define EXPECT_CHECK_PASSES(check)                                                                 \
  do {                                                                                             \
    GTEST_FLAG_SET(death_test_style, "threadsafe");                                                \
    EXPECT_EXIT(model_tests::runInChild(check), ::testing::ExitedWithCode(0), "");                 \
  } while (0)

#endif
