#pragma once

#include "shim.hpp"
#include "numtracer/sun/sun_data.hpp"
#ifndef NT_TRACE_COMPLEX
#define NT_TRACE_COMPLEX DiFfRG::complex<double>
#endif
#include "ZAqbq1_num_kernels.hh"
#include "numtrace_verdict_zaqbq1_num.hh"

namespace DiFfRG
{
  class ZAqbq1_num_kernel
  {
    public:
    #if NT_ZAQBQ1_NUM_VERDICT == 2   // Pure: the Complex -> Re projection is exact
    // clang-format off
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
    // clang-format on
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      const double cosl1p1 = cos1;
      const double cosl1p2 = 0.5 * (-cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2);
      const double cosl1p3 = 0.5 * (-cos1 - sqrt(3. - 3. * powr<2>(cos1)) * cos2);
      [[maybe_unused]] const auto ntglk0 = RF(powr<2>(k), powr<2>(l1));
      [[maybe_unused]] const auto ntglk1 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk2 = RF(powr<2>(k), powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk3 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk4 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p));
      double fenv[(DiFfRG::zaqbq1_num::nenv) > 0 ? (DiFfRG::zaqbq1_num::nenv) : 1];
      const double dr_0 = Mq(l1);
      const double dr_1 = -powr<-1>(l1) * ntglk0 * Zq(k) - Zq(l1);
      const double dr_2 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const double dr_3 = -ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const double dr_4 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_5 = -ntglk2 * powr<-1>(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_6 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_7 = -ntglk3 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_8 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_9 = -ntglk4 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      DiFfRG::zaqbq1_num::fill(fenv, l1, cos1, cos2, p, dr_0, dr_1, dr_2, dr_3, dr_4, dr_5, dr_6, dr_7, dr_8, dr_9);
      const auto _interp1 = ntRe(DiFfRG::zaqbq1_num::tr4(fenv));
      const auto _interp2 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp3 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp4 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp5 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp6 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp7 = ZA(l1);
      const auto _interp8 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      const auto _interp9 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp10 = ZA3(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp11 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp12 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (2. * cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp13 = Mq(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp14 = Zq(k);
      const auto _interp15 = Zq(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp16 = ntRe(DiFfRG::zaqbq1_num::tr5(fenv));
      const auto _interp17 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp18 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp19 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp20 = Zq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp21 = ntRe(DiFfRG::zaqbq1_num::tr3(fenv));
      const auto _interp22 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) + cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp23 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) + 0.6666666666666666 * (-cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp24 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp25 = Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(_interp3 * _interp4 + _interp7 * powr<2>(l1));
      const auto _den3 = powr<-1>(_interp3 * _interp8 + _interp9 * (powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _den4 = powr<-1>(powr<2>(_interp19) + powr<2>(_interp14 * ntglk4 + _interp20 * sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _den5 = powr<-1>(powr<2>(_interp24) + powr<2>(_interp14 * ntglk2 + _interp25 * sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _den6 = powr<-1>(powr<2>(_interp13) + powr<2>(_interp14) * powr<2>(ntglk3) + 2. * _interp14 * _interp15 * ntglk3 * sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)) + powr<2>(_interp15) * (powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _cse1 = -_interp3;
      const auto _cse2 = _cse1 + _interp6;
      const auto _cse3 = 50. * _cse2 * _den1 * powr<6>(k);
      const auto _cse4 = _cse3 + _interp5;
      const auto _cse5 = _cse4 * _interp4;
      const auto _cse6 = _interp2 * _interp3;
      const auto _cse7 = _cse5 + _cse6;
      return 0.02083333333333333 * fma(-1., _cse7 * _den2 * _den3 * _den6 * _interp1 * _interp10 * _interp11 * _interp12, fma(_cse7, _den2 * _den4 * _den6 * _interp11 * _interp16 * _interp17 * _interp18, fma(-1., _cse7 * _den2 * _den3 * _den5 * _interp10 * _interp21 * _interp22 * _interp23, 0.)));
    }
    #elif NT_ZAQBQ1_NUM_VERDICT == 1   // RePart: real value via complex trace(s), re/im split
    // clang-format off
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
    // clang-format on
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      const double cosl1p1 = cos1;
      const double cosl1p2 = 0.5 * (-cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2);
      const double cosl1p3 = 0.5 * (-cos1 - sqrt(3. - 3. * powr<2>(cos1)) * cos2);
      [[maybe_unused]] const auto ntglk0 = RF(powr<2>(k), powr<2>(l1));
      [[maybe_unused]] const auto ntglk1 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk2 = RF(powr<2>(k), powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk3 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk4 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p));
      double fenv[(DiFfRG::zaqbq1_num::nenv) > 0 ? (DiFfRG::zaqbq1_num::nenv) : 1];
      const double dr_0 = Mq(l1);
      const double dr_1 = -powr<-1>(l1) * ntglk0 * Zq(k) - Zq(l1);
      const double dr_2 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const double dr_3 = -ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const double dr_4 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_5 = -ntglk2 * powr<-1>(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_6 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_7 = -ntglk3 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_8 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_9 = -ntglk4 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      DiFfRG::zaqbq1_num::fill(fenv, l1, cos1, cos2, p, dr_0, dr_1, dr_2, dr_3, dr_4, dr_5, dr_6, dr_7, dr_8, dr_9);
      const auto _interp1 = ntIm(DiFfRG::zaqbq1_num::tr0(fenv));
      const auto _interp2 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p));
      const auto _interp3 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp4 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp5 = RB(powr<2>(k), powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p));
      const auto _interp6 = ZA(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp7 = ZA3(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp8 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp9 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp10 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp11 = Zq(k);
      const auto _interp12 = dtZq(k);
      const auto _interp13 = Zq(1.02 * k);
      const auto _interp14 = Mq(l1);
      const auto _interp15 = Zq(l1);
      const auto _interp16 = ntIm(DiFfRG::zaqbq1_num::tr1(fenv));
      const auto _interp17 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp18 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (2. * cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp19 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp20 = Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp21 = ntIm(DiFfRG::zaqbq1_num::tr2(fenv));
      const auto _interp22 = RB(powr<2>(k), powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p));
      const auto _interp23 = ZA(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp24 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) + cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp25 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) + 0.6666666666666666 * (-cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp26 = ntRe(DiFfRG::zaqbq1_num::tr4(fenv));
      const auto _interp27 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp28 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp29 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp30 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp31 = ZA(l1);
      const auto _interp32 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      const auto _interp33 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp34 = ZA3(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp35 = Mq(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp36 = Zq(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp37 = ntRe(DiFfRG::zaqbq1_num::tr5(fenv));
      const auto _interp38 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp39 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp40 = Zq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp41 = ntRe(DiFfRG::zaqbq1_num::tr3(fenv));
      const auto _interp42 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp43 = Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(_interp28 * _interp3 + _interp31 * powr<2>(l1));
      const auto _den3 = powr<-1>(_interp3 * _interp32 + _interp33 * (powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _den4 = powr<-1>(_interp2 * _interp3 + _interp4 * (powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den5 = powr<-1>(_interp22 * _interp3 + _interp23 * (powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den6 = powr<-2>(powr<2>(_interp14) + powr<2>(_interp15 * l1 + _interp11 * ntglk0));
      const auto _den7 = powr<-1>(_interp3 * _interp5 + _interp6 * (powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _den8 = powr<-1>(powr<2>(_interp19) + powr<2>(_interp11 * ntglk1 + _interp20 * sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p))));
      const auto _den9 = powr<-1>(powr<2>(_interp39) + powr<2>(_interp11 * ntglk4 + _interp40 * sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _den10 = powr<-1>(powr<2>(_interp42) + powr<2>(_interp11 * ntglk2 + _interp43 * sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _den11 = powr<-1>(powr<2>(_interp35) + powr<2>(_interp11) * powr<2>(ntglk3) + 2. * _interp11 * _interp36 * ntglk3 * sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)) + powr<2>(_interp36) * (powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _cse1 = powr<-1>(l1);
      const auto _cse2 = -_cse1 * _interp10 * _interp11;
      const auto _cse3 = -_interp11;
      const auto _cse4 = _cse3 + _interp13;
      const auto _cse5 = 50. * _cse4;
      const auto _cse6 = _cse5 + _interp12;
      const auto _cse7 = -_cse1 * _cse6 * ntglk0;
      const auto _cse8 = _cse2 + _cse7;
      const auto _cse9 = -_interp3;
      const auto _cse10 = _cse9 + _interp30;
      return fma(0.02083333333333333, _cse8 * _den5 * _den6 * _den8 * _interp17 * _interp21 * _interp24 * _interp25, fma(-0.02083333333333333, _cse8 * _den6 * _den7 * _den8 * _interp16 * _interp17 * _interp18 * _interp9, fma(0.02083333333333333, _cse8 * _den4 * _den6 * _den7 * _interp1 * _interp7 * _interp8 * _interp9, fma(-0.02083333333333333, _den10 * _den2 * _den3 * _interp24 * _interp25 * _interp34 * _interp41 * (_interp27 * _interp3 + _interp28 * (_interp29 + 50. * _cse10 * _den1 * powr<6>(k))), fma(-0.02083333333333333, _den11 * _den2 * _den3 * _interp18 * _interp26 * _interp34 * _interp9 * (_interp27 * _interp3 + _interp28 * (_interp29 + 50. * _cse10 * _den1 * powr<6>(k))), fma(0.02083333333333333, _den11 * _den2 * _den9 * _interp37 * _interp38 * _interp8 * _interp9 * (_interp27 * _interp3 + _interp28 * (_interp29 + 50. * _cse10 * _den1 * powr<6>(k))), 0.))))));
    }
    #else                              // the imaginary part survives: genuinely complex
    // clang-format off
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
    // clang-format on
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      const double cosl1p1 = cos1;
      const double cosl1p2 = 0.5 * (-cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2);
      const double cosl1p3 = 0.5 * (-cos1 - sqrt(3. - 3. * powr<2>(cos1)) * cos2);
      [[maybe_unused]] const auto ntglk0 = RF(powr<2>(k), powr<2>(l1));
      [[maybe_unused]] const auto ntglk1 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk2 = RF(powr<2>(k), powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk3 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p));
      [[maybe_unused]] const auto ntglk4 = RF(powr<2>(k), powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p));
      double fenv[(DiFfRG::zaqbq1_num::nenv) > 0 ? (DiFfRG::zaqbq1_num::nenv) : 1];
      const double dr_0 = Mq(l1);
      const double dr_1 = -powr<-1>(l1) * ntglk0 * Zq(k) - Zq(l1);
      const double dr_2 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const double dr_3 = -ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const double dr_4 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_5 = -ntglk2 * powr<-1>(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_6 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_7 = -ntglk3 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_8 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const double dr_9 = -ntglk4 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      DiFfRG::zaqbq1_num::fill(fenv, l1, cos1, cos2, p, dr_0, dr_1, dr_2, dr_3, dr_4, dr_5, dr_6, dr_7, dr_8, dr_9);
      const auto _interp1 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p));
      const auto _interp2 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp3 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp4 = RB(powr<2>(k), powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p));
      const auto _interp5 = ZA(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp6 = ZA3(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp7 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp8 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp9 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp10 = Zq(k);
      const auto _interp11 = dtZq(k);
      const auto _interp12 = Zq(1.02 * k);
      const auto _interp13 = Mq(l1);
      const auto _interp14 = Zq(l1);
      const auto _interp15 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp16 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (2. * cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp17 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp18 = Zq(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp19 = RB(powr<2>(k), powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p));
      const auto _interp20 = ZA(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp21 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) + cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp22 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) + 0.6666666666666666 * (-cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp23 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp24 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp25 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp26 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp27 = ZA(l1);
      const auto _interp28 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      const auto _interp29 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp30 = ZA3(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp31 = Mq(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp32 = Zq(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp33 = ZAqbq1(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp34 = Mq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp35 = Zq(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp36 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp37 = Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(_interp2 * _interp24 + _interp27 * powr<2>(l1));
      const auto _den3 = powr<-1>(_interp2 * _interp28 + _interp29 * (powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _den4 = powr<-1>(_interp1 * _interp2 + _interp3 * (powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den5 = powr<-1>(_interp19 * _interp2 + _interp20 * (powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _den6 = powr<-2>(powr<2>(_interp13) + powr<2>(_interp14 * l1 + _interp10 * ntglk0));
      const auto _den7 = powr<-1>(_interp2 * _interp4 + _interp5 * (powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _den8 = powr<-1>(powr<2>(_interp17) + powr<2>(_interp10 * ntglk1 + _interp18 * sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p))));
      const auto _den9 = powr<-1>(powr<2>(_interp34) + powr<2>(_interp10 * ntglk4 + _interp35 * sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _den10 = powr<-1>(powr<2>(_interp36) + powr<2>(_interp10 * ntglk2 + _interp37 * sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _den11 = powr<-1>(powr<2>(_interp31) + powr<2>(_interp10) * powr<2>(ntglk3) + 2. * _interp10 * _interp32 * ntglk3 * sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)) + powr<2>(_interp32) * (powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)));
      const auto _cse1 = powr<-1>(l1);
      const auto _cse2 = -_cse1 * _interp10 * _interp9;
      const auto _cse3 = -_interp10;
      const auto _cse4 = _cse3 + _interp12;
      const auto _cse5 = 50. * _cse4;
      const auto _cse6 = _cse5 + _interp11;
      const auto _cse7 = -_cse1 * _cse6 * ntglk0;
      const auto _cse8 = _cse2 + _cse7;
      const auto _cse9 = -_interp2;
      const auto _cse10 = _cse9 + _interp26;
      const auto _cse11 = 50. * _cse10 * _den1 * powr<6>(k);
      const auto _cse12 = _cse11 + _interp25;
      const auto _cse13 = _cse12 * _interp24;
      const auto _cse14 = _interp2 * _interp23;
      const auto _cse15 = _cse13 + _cse14;
      return 0.02083333333333333 * fma(complex<double>(0.,-1.), _cse8 * _den5 * _den6 * _den8 * DiFfRG::zaqbq1_num::tr2(fenv) * _interp15 * _interp21 * _interp22, fma(-1., _cse15 * _den10 * _den2 * _den3 * DiFfRG::zaqbq1_num::tr3(fenv) * _interp21 * _interp22 * _interp30, fma(complex<double>(0.,1.), _cse8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq1_num::tr1(fenv) * _interp15 * _interp16 * _interp8, fma(-1., _cse15 * _den11 * _den2 * _den3 * DiFfRG::zaqbq1_num::tr4(fenv) * _interp16 * _interp30 * _interp8, fma(_cse15, _den11 * _den2 * _den9 * DiFfRG::zaqbq1_num::tr5(fenv) * _interp33 * _interp7 * _interp8, fma(complex<double>(0.,-1.), _cse8 * _den4 * _den6 * _den7 * DiFfRG::zaqbq1_num::tr0(fenv) * _interp6 * _interp7 * _interp8, 0.))))));
    }
    #endif

    // clang-format off
    static inline auto constant(const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
    // clang-format on
    {
      return 0.;
    }
    private:
    static inline double ntRe(double x) { return x; }
    static inline double ntIm(double) { return 0.0; }
    template <class T> static inline auto ntRe(const T &z) -> decltype(z.real()) { return z.real(); }
    template <class T> static inline auto ntRe(const T &z) -> decltype(real(z)) requires (!requires { z.real(); }) { return real(z); }
    template <class T> static inline auto ntIm(const T &z) -> decltype(z.imag()) { return z.imag(); }
    template <class T> static inline auto ntIm(const T &z) -> decltype(imag(z)) requires (!requires { z.imag(); }) { return imag(z); }
  };
}
using DiFfRG::ZAqbq1_num_kernel;