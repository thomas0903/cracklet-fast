/**
 * @file   test_tip_position.cc
 *
 * @brief  DataRegister::getCrackTipPosition and getCohesiveTipPosition
 *
 * Both functions walk along a row of the crack index from x_start while the
 * points are broken (2) or cohesive (1), up to x_end. They used to read the
 * index before testing x_end, so a row broken up to x_end = nx read one point
 * past the row: the first point of the next row, or past the end of the array
 * on the last row (always in 2D). The address sanitizer reports that read.
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "data_register.hh"
#include <random>
#include <vector>
/* -------------------------------------------------------------------------- */
namespace {

const UInt broken = 2;
const UInt cohesive = 1;
const UInt intact = 0;

// Registers a crack index of nx x nz points in the static DataRegister for the
// duration of a test, and puts back what was there before
class CrackIndexRegister : public DataRegister {
public:
  CrackIndexRegister(UInt nx, UInt nz, const std::vector<UInt> & ids)
    : previous_n_ele(n_ele), previous_ids(datas[_id_crack]), ids(ids) {
    n_ele = {nx, nz};
    registerData(_id_crack, &this->ids);
  }
  ~CrackIndexRegister() override {
    n_ele = previous_n_ele;
    datas[_id_crack] = previous_ids;
  }

private:
  std::vector<UInt> previous_n_ele;
  DataTypes previous_ids;
  // Exactly nx*nz elements, so that a read past the last row leaves the allocation
  std::vector<UInt> ids;
};

// The loops with the bound tested first: the positions the functions must return
UInt expectedTip(const std::vector<UInt> & ids, UInt nx, UInt state,
                 UInt x_start, UInt x_end, UInt z) {
  UInt x = x_start;
  while (x < x_end && ids[x + z * nx] == state)
    ++x;
  return x;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(TipPosition, WholeRowBroken2D) {
  const UInt nx = 8;
  CrackIndexRegister reg(nx, 1, std::vector<UInt>(nx, broken));
  EXPECT_EQ(DataRegister::getCrackTipPosition(0, nx), nx);
  EXPECT_EQ(DataRegister::getCrackTipPosition(5, nx), nx);
}

TEST(TipPosition, WholeRowCohesive2D) {
  const UInt nx = 8;
  CrackIndexRegister reg(nx, 1, std::vector<UInt>(nx, cohesive));
  EXPECT_EQ(DataRegister::getCohesiveTipPosition(0, nx), nx);
  EXPECT_EQ(DataRegister::getCohesiveTipPosition(5, nx), nx);
}

TEST(TipPosition, WholeRowsBroken3D) {
  // Row 1 broken, row 3 (the last) broken then cohesive at the end, the others intact
  const UInt nx = 8, nz = 4;
  std::vector<UInt> ids(nx * nz, intact);
  for (UInt x = 0; x < nx; ++x) {
    ids[x + 1 * nx] = broken;
    ids[x + 3 * nx] = (x < 5) ? broken : cohesive;
  }
  CrackIndexRegister reg(nx, nz, ids);
  EXPECT_EQ(DataRegister::getCrackTipPosition(0, nx, 1), nx);
  EXPECT_EQ(DataRegister::getCrackTipPosition(0, nx, 3), 5u);
  EXPECT_EQ(DataRegister::getCohesiveTipPosition(5, nx, 3), nx);
  EXPECT_EQ(DataRegister::getCrackTipPosition(0, nx, 0), 0u);
  EXPECT_EQ(DataRegister::getCrackTipPosition(0, nx, 2), 0u);
}

TEST(TipPosition, SamePositionsInsideTheRow) {
  // Random rows of the three states, every start and end inside the row
  const UInt nx = 16, nz = 3;
  std::mt19937 generator(7);
  std::uniform_int_distribution<UInt> state(0, 2);
  for (UInt trial = 0; trial < 20; ++trial) {
    std::vector<UInt> ids(nx * nz);
    for (UInt & id : ids)
      id = state(generator);
    CrackIndexRegister reg(nx, nz, ids);
    for (UInt z = 0; z < nz; ++z)
      for (UInt x_end = 0; x_end <= nx; ++x_end)
        for (UInt x_start = 0; x_start <= x_end; ++x_start) {
          EXPECT_EQ(DataRegister::getCrackTipPosition(x_start, x_end, z),
                    expectedTip(ids, nx, broken, x_start, x_end, z));
          EXPECT_EQ(DataRegister::getCohesiveTipPosition(x_start, x_end, z),
                    expectedTip(ids, nx, cohesive, x_start, x_end, z));
        }
  }
}
