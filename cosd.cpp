//
// File: cosd.cpp
//
// MATLAB Coder version            : 5.5
// C/C++ source code generated on  : 21-May-2025 14:28:31
//

// Include Files
#include "cosd.h"
#include "rt_nonfinite.h"
#include <cfloat>
#include <cmath>

// Function Declarations
static double rt_remd_snf(double u0, double u1);

// Function Definitions
//
// Arguments    : double u0
//                double u1
// Return Type  : double
//
static double rt_remd_snf(double u0, double u1)
{
  double y;
  if (std::isnan(u0) || std::isnan(u1) || std::isinf(u0)) {
    y = rtNaN;
  } else if (std::isinf(u1)) {
    y = u0;
  } else if ((u1 != 0.0) && (u1 != std::trunc(u1))) {
    double q;
    q = std::abs(u0 / u1);
    if (!(std::abs(q - std::floor(q + 0.5)) > DBL_EPSILON * q)) {
      y = 0.0 * u0;
    } else {
      y = std::fmod(u0, u1);
    }
  } else {
    y = std::fmod(u0, u1);
  }
  return y;
}

//
// Arguments    : double *x
// Return Type  : void
//
namespace coder {
void b_cosd(double *x)
{
  if (std::isinf(*x) || std::isnan(*x)) {
    *x = rtNaN;
  } else {
    double absx;
    signed char n;
    *x = rt_remd_snf(*x, 360.0);
    absx = std::abs(*x);
    if (absx > 180.0) {
      if (*x > 0.0) {
        *x -= 360.0;
      } else {
        *x += 360.0;
      }
      absx = std::abs(*x);
    }
    if (absx <= 45.0) {
      *x *= 0.017453292519943295;
      n = 0;
    } else if (absx <= 135.0) {
      if (*x > 0.0) {
        *x = 0.017453292519943295 * (*x - 90.0);
        n = 1;
      } else {
        *x = 0.017453292519943295 * (*x + 90.0);
        n = -1;
      }
    } else if (*x > 0.0) {
      *x = 0.017453292519943295 * (*x - 180.0);
      n = 2;
    } else {
      *x = 0.017453292519943295 * (*x + 180.0);
      n = -2;
    }
    if (n == 0) {
      *x = std::cos(*x);
    } else if (n == 1) {
      *x = -std::sin(*x);
    } else if (n == -1) {
      *x = std::sin(*x);
    } else {
      *x = -std::cos(*x);
    }
  }
}

} // namespace coder

//
// File trailer for cosd.cpp
//
// [EOF]
//
