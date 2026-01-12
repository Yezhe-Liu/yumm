#include "rainpl.h"
#include "cosd.h"
#include "ref.h"
#include "rt_nonfinite.h"
#include <cmath>

static double rt_powd_snf(double u0, double u1);

static double rt_powd_snf(double u0, double u1)
{
  double y;
  if (std::isnan(u0) || std::isnan(u1)) {
    y = rtNaN;
  } else {
    double d;
    double d1;
    d = std::abs(u0);
    d1 = std::abs(u1);
    if (std::isinf(u1)) {
      if (d == 1.0) {
        y = 1.0;
      } else if (d > 1.0) {
        if (u1 > 0.0) {
          y = rtInf;
        } else {
          y = 0.0;
        }
      } else if (u1 > 0.0) {
        y = 0.0;
      } else {
        y = rtInf;
      }
    } else if (d1 == 0.0) {
      y = 1.0;
    } else if (d1 == 1.0) {
      if (u1 > 0.0) {
        y = u0;
      } else {
        y = 1.0 / u0;
      }
    } else if (u1 == 2.0) {
      y = u0 * u0;
    } else if ((u1 == 0.5) && (u0 >= 0.0)) {
      y = std::sqrt(u0);
    } else if ((u0 < 0.0) && (u1 > std::floor(u1))) {
      y = rtNaN;
    } else {
      y = std::pow(u0, u1);
    }
  }
  return y;
}

double rainpl(double R, double f, double rr, double el_in, double tau_in,
               double pct)
{
  static const double dv[5]{1.82442, 0.77564, 0.63773, -0.9623, -3.2998};
  static const double dv1[5]{-0.55187, 0.19822, 0.13164, 1.47828, 3.4399};
  static const double dv2[5]{-0.14318, 0.29591, 0.32177, -5.3761, 16.1721};
  static const double dv3[5]{2.3384, 0.95545, 1.1452, 0.791669, 0.791459};
  static const double dv4[5]{-0.76284, 0.54039, 0.26809, 0.116226, 0.116479};
  static const double dv5[5]{-0.07771, 0.56727, -0.20238, -48.2991, 48.5833};
  coder::captured_var fGHz;
  double c[5];
  double L;
  double a_tmp;
  double b_k;
  double c_idx_0;
  double d;
  double denom;
  double kH;
  double kV;
  double k_tmp;
  a_tmp = std::log10(f / 1.0E+9);
  k_tmp = (a_tmp - -0.10008) / 1.13098;
  c_idx_0 = -5.3398 * std::exp(-(k_tmp * k_tmp));
  k_tmp = (a_tmp - 1.2697) / 0.454;
  d = -0.35351 * std::exp(-(k_tmp * k_tmp));
  k_tmp = (a_tmp - 0.86036) / 0.15354;
  denom = -0.23789 * std::exp(-(k_tmp * k_tmp));
  k_tmp = (a_tmp - 0.64552) / 0.16817;
  kH = rt_powd_snf(
      10.0, ((((c_idx_0 + d) + denom) + -0.94158 * std::exp(-(k_tmp * k_tmp))) +
             -0.18961 * a_tmp) +
                0.71147);
  k_tmp = (a_tmp - 0.56934) / 0.81061;
  c_idx_0 = -3.80595 * std::exp(-(k_tmp * k_tmp));
  k_tmp = (a_tmp - -0.22911) / 0.51059;
  d = -3.44965 * std::exp(-(k_tmp * k_tmp));
  k_tmp = (a_tmp - 0.73042) / 0.11899;
  denom = -0.39902 * std::exp(-(k_tmp * k_tmp));
  k_tmp = (a_tmp - 1.07319) / 0.27195;
  kV = rt_powd_snf(
      10.0, ((((c_idx_0 + d) + denom) + 0.50167 * std::exp(-(k_tmp * k_tmp))) +
             -0.16398 * a_tmp) +
                0.63297);
  for (int k{0}; k < 5; k++) {
    k_tmp = (a_tmp - dv[k]) / dv1[k];
    c[k] = dv2[k] * std::exp(-(k_tmp * k_tmp));
  }
  denom = (((c[0] + c[1]) + c[2]) + c[3]) + c[4];
  for (int k{0}; k < 5; k++) {
    k_tmp = (a_tmp - dv3[k]) / dv4[k];
    c[k] = dv5[k] * std::exp(-(k_tmp * k_tmp));
  }
  k_tmp = 2.0 * tau_in;
  coder::b_cosd(&k_tmp);
  d = el_in;
  coder::b_cosd(&d);
  k_tmp *= d * d;
  b_k = ((kH + kV) + (kH - kV) * k_tmp) / 2.0;
  d = kH * ((denom + 0.67849 * a_tmp) - 1.95537);
  c_idx_0 =
      kV * ((((((c[0] + c[1]) + c[2]) + c[3]) + c[4]) + -0.053739 * a_tmp) +
            0.83433);
  c_idx_0 = ((d + c_idx_0) + (d - c_idx_0) * k_tmp) / (2.0 * b_k);
  d = R / 1000.0;
  fGHz.contents = f / 1.0E+9;
  denom = 0.477 * rt_powd_snf(d, 0.633) * rt_powd_snf(rr, 0.073 * c_idx_0) *
              rt_powd_snf(fGHz.contents, 0.123) -
          10.579 * (1.0 - std::exp(-0.024 * d));
  kV = 1.0 / denom;
  if (denom < 0.4) {
    kV = 2.5;
  }
  L = kV * d * (b_k * rt_powd_snf(rr, c_idx_0));
  if (pct != 0.01) {
    int trueCount;
    trueCount = 0;
    if (fGHz.contents >= 10.0) {
      trueCount = 1;
    }
    k_tmp = 0.0;
    for (int k{0}; k < trueCount; k++) {
      c_idx_0 = rt_powd_snf(fGHz.contents / 10.0, 0.8);
    }
    for (int k{0}; k < trueCount; k++) {
      c_idx_0 = std::log10(c_idx_0);
    }
    for (int k{0}; k < trueCount; k++) {
      k_tmp = 0.4 * c_idx_0 + 0.12;
    }
    trueCount = 0;
    if (fGHz.contents < 10.0) {
      trueCount = 1;
    }
    for (int k{0}; k < trueCount; k++) {
      k_tmp = 0.12;
    }
    L *= rt_powd_snf(0.07, k_tmp) * rt_powd_snf(0.12, 1.0 - k_tmp) *
         rt_powd_snf(
             pct, -((0.855 * k_tmp + 0.546 * (1.0 - k_tmp)) +
                    (0.139 * k_tmp + 0.043 * (1.0 - k_tmp)) * std::log10(pct)));
  }
  return L;
}
