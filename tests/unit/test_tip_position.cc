/**
 * @file   test_tip_position.cc
 *
 * @brief  DataRegister::getCrackTipPosition and getCohesiveTipPosition stop at
 *         the end of the row
 *
 * Both functions walk along a row of the crack index from x_start while the
 * points are broken (2) or cohesive (1), up to x_end. A row broken up to
 * x_end = nx must not be read past its end: past it lies the first point of
 * the next row, or the end of the array on the last row (every row in 2D).
 * The address sanitizer reports such a read.
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "data_register.hh"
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

} // namespace

/* -------------------------------------------------------------------------- */
TEST(TipPosition, WholeRowsUpToTheEnd) {
  // Row 1 broken, row 3 (the last) broken then cohesive up to its end, the others intact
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
}

TEST(TipPosition, WholeRowIn2D) {
  const UInt nx = 8;
  CrackIndexRegister reg(nx, 1, std::vector<UInt>(nx, broken));
  EXPECT_EQ(DataRegister::getCrackTipPosition(0, nx), nx);
  EXPECT_EQ(DataRegister::getCohesiveTipPosition(0, nx), 0u);
}
