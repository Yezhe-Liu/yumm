
#include "fogpl.h"

double fogpl(double R, double f, double T, double den)
{
  double a_tmp;
  double b_epsilon2p_tmp;
  double epsilon0;
  double epsilon1;
  double epsilon2p_tmp;
  double fGHz;
  double fpGHz;
  double fsGHz;
  double theta;
  fGHz = f / 1.0E+9;
  theta = 300.0 / (T + 273.15);
  epsilon0 = 103.3 * (theta - 1.0) + 77.66;
  epsilon1 = 0.0671 * epsilon0;
  fpGHz =
      (20.2 - 146.0 * (theta - 1.0)) + 316.0 * ((theta - 1.0) * (theta - 1.0));
  fsGHz = 39.8 * fpGHz;
  theta = fGHz / fpGHz;
  a_tmp = fGHz / fsGHz;
  epsilon2p_tmp = epsilon0 - epsilon1;
  b_epsilon2p_tmp = theta * theta + 1.0;
  theta = a_tmp * a_tmp + 1.0;
  epsilon0 = fGHz * epsilon2p_tmp / (fpGHz * b_epsilon2p_tmp) +
             fGHz * (epsilon1 - 3.52) / (fsGHz * theta);
  theta =
      (((epsilon2p_tmp / b_epsilon2p_tmp + (epsilon1 - 3.52) / theta) + 3.52) +
       2.0) /
      epsilon0;
  return R / 1000.0 * (0.819 * fGHz / (epsilon0 * (theta * theta + 1.0)) * den);
}
