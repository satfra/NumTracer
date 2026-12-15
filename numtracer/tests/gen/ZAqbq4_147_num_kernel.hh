#pragma once

#include "shim.hpp"
#include "numtracer/sun/sun_data.hpp"
#ifndef NT_TRACE_COMPLEX
#define NT_TRACE_COMPLEX DiFfRG::complex<double>
#endif
#include "ZAqbq4_147_num_kernels.hh"
#include "numtrace_verdict_zaqbq4_147_num.hh"

namespace DiFfRG
{
  class ZAqbq4_147_num_kernel
  {
    public:
    #if NT_ZAQBQ4_147_NUM_VERDICT == 2   // Pure: the Complex -> Re projection is exact
    // clang-format off
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq7, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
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
      double fenv[(DiFfRG::zaqbq4_147_num::nenv) > 0 ? (DiFfRG::zaqbq4_147_num::nenv) : 1];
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
      DiFfRG::zaqbq4_147_num::fill(fenv, l1, cos1, cos2, p, dr_0, dr_1, dr_2, dr_3, dr_4, dr_5, dr_6, dr_7, dr_8, dr_9);
      const auto _interp3 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp5 = RB(powr<2>(k), fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp6 = ZA(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp8 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp9 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp10 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp11 = Zq(k);
      const auto _interp12 = dtZq(k);
      const auto _interp13 = Zq(1.02 * k);
      const auto _interp14 = Mq(l1);
      const auto _interp15 = Zq(l1);
      const auto _interp17 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp18 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp20 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp22 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp25 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp26 = ZAqbq1(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp27 = Mq(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp28 = Zq(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp30 = RB(powr<2>(k), fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp31 = ZA(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp32 = ZAqbq1(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp33 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp35 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp37 = ZAqbq4(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp39 = ZAqbq4(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp42 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp45 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp53 = ZAqbq7(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp57 = ZAqbq7(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp63 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp69 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp70 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp71 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp72 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp73 = ZA(l1);
      const auto _interp77 = Mq(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp78 = Zq(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp83 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp84 = Mq(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp85 = Zq(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp88 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(fma(_interp3, _interp70, fma(_interp73, powr<2>(l1), 0.)));
      const auto _den5 = powr<-1>(fma(_interp3, _interp30, fma(_interp31, powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p), 0.)));
      const auto _den6 = powr<-2>(fma(powr<2>(l1), powr<-2>(l1) * powr<2>(_interp15 * l1 + _interp11 * ntglk0), powr<2>(_interp14)));
      const auto _den7 = powr<-1>(fma(_interp3, _interp5, fma(_interp6, powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p), 0.)));
      const auto _den8 = powr<-1>(fma(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p), powr<2>(_interp28 + _interp11 * ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)))), powr<2>(_interp27)));
      const auto _den9 = powr<-1>(fma(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p), powr<2>(_interp85 + _interp11 * ntglk4 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)))), powr<2>(_interp84)));
      const auto _den11 = powr<-1>(fma(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p), powr<2>(_interp78 + _interp11 * ntglk3 * powr<-1>(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)))), powr<2>(_interp77)));
      const auto _interp68 = ntRe(DiFfRG::zaqbq4_147_num::tr74(fenv));
      const auto _interp74 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p));
      const auto _interp75 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp76 = ZA3(0.816496580927726 * sqrt(powr<2>(l1) - cosl1p1 * l1 * p + powr<2>(p)));
      const auto _interp79 = ntRe(DiFfRG::zaqbq4_147_num::tr73(fenv));
      const auto _interp80 = ntRe(DiFfRG::zaqbq4_147_num::tr79(fenv));
      const auto _interp81 = ntRe(DiFfRG::zaqbq4_147_num::tr77(fenv));
      const auto _interp82 = ntRe(DiFfRG::zaqbq4_147_num::tr82(fenv));
      const auto _interp86 = ntRe(DiFfRG::zaqbq4_147_num::tr85(fenv));
      const auto _interp89 = ntRe(DiFfRG::zaqbq4_147_num::tr88(fenv));
      const auto _interp100 = ntRe(DiFfRG::zaqbq4_147_num::tr64(fenv));
      const auto _interp101 = Mq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp102 = Zq(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp103 = ntRe(DiFfRG::zaqbq4_147_num::tr65(fenv));
      const auto _interp104 = ntRe(DiFfRG::zaqbq4_147_num::tr68(fenv));
      const auto _interp105 = ntRe(DiFfRG::zaqbq4_147_num::tr70(fenv));
      const auto _den10 = powr<-1>(powr<2>(_interp101) + powr<2>(_interp11 * ntglk2 + _interp102 * sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p))));
      const auto _interp29 = ntRe(DiFfRG::zaqbq4_147_num::tr36(fenv));
      const auto _interp87 = ntRe(DiFfRG::zaqbq4_147_num::tr83(fenv));
      const auto _interp90 = ntRe(DiFfRG::zaqbq4_147_num::tr91(fenv));
      const auto _interp91 = ntRe(DiFfRG::zaqbq4_147_num::tr90(fenv));
      const auto _interp92 = ntRe(DiFfRG::zaqbq4_147_num::tr100(fenv));
      const auto _interp93 = ntRe(DiFfRG::zaqbq4_147_num::tr101(fenv));
      const auto _interp94 = ntRe(DiFfRG::zaqbq4_147_num::tr104(fenv));
      const auto _interp95 = ntRe(DiFfRG::zaqbq4_147_num::tr94(fenv));
      const auto _interp96 = ZAqbq7(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp97 = ntRe(DiFfRG::zaqbq4_147_num::tr95(fenv));
      const auto _interp98 = ntRe(DiFfRG::zaqbq4_147_num::tr98(fenv));
      const auto _interp99 = ntRe(DiFfRG::zaqbq4_147_num::tr106(fenv));
      const auto _interp34 = ntRe(DiFfRG::zaqbq4_147_num::tr14(fenv));
      const auto _interp36 = ntRe(DiFfRG::zaqbq4_147_num::tr39(fenv));
      const auto _interp40 = ntRe(DiFfRG::zaqbq4_147_num::tr15(fenv));
      const auto _interp41 = ntRe(DiFfRG::zaqbq4_147_num::tr41(fenv));
      const auto _interp43 = ntRe(DiFfRG::zaqbq4_147_num::tr42(fenv));
      const auto _interp46 = ntRe(DiFfRG::zaqbq4_147_num::tr44(fenv));
      const auto _interp47 = ntRe(DiFfRG::zaqbq4_147_num::tr20(fenv));
      const auto _interp48 = ntRe(DiFfRG::zaqbq4_147_num::tr47(fenv));
      const auto _interp49 = ntRe(DiFfRG::zaqbq4_147_num::tr27(fenv));
      const auto _interp50 = ntRe(DiFfRG::zaqbq4_147_num::tr30(fenv));
      const auto _interp51 = ntRe(DiFfRG::zaqbq4_147_num::tr31(fenv));
      const auto _interp52 = ntRe(DiFfRG::zaqbq4_147_num::tr48(fenv));
      const auto _interp54 = ntRe(DiFfRG::zaqbq4_147_num::tr51(fenv));
      const auto _interp55 = ntRe(DiFfRG::zaqbq4_147_num::tr52(fenv));
      const auto _interp58 = ntRe(DiFfRG::zaqbq4_147_num::tr24(fenv));
      const auto _interp60 = ntRe(DiFfRG::zaqbq4_147_num::tr33(fenv));
      const auto _interp61 = ntRe(DiFfRG::zaqbq4_147_num::tr35(fenv));
      const auto _interp62 = ntRe(DiFfRG::zaqbq4_147_num::tr54(fenv));
      const auto _interp64 = ntRe(DiFfRG::zaqbq4_147_num::tr57(fenv));
      const auto _interp65 = ntRe(DiFfRG::zaqbq4_147_num::tr58(fenv));
      const auto _interp66 = ntRe(DiFfRG::zaqbq4_147_num::tr60(fenv));
      const auto _interp67 = ntRe(DiFfRG::zaqbq4_147_num::tr62(fenv));
      const auto _interp1 = ntRe(DiFfRG::zaqbq4_147_num::tr0(fenv));
      const auto _interp2 = RB(powr<2>(k), powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p));
      const auto _interp4 = ZA(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
      const auto _interp7 = ZA3(sqrt(0.6666666666666666 * powr<2>(l1) - 0.6666666666666666 * (cosl1p1 + 2. * cosl1p2) * l1 * p + powr<2>(p)));
      const auto _interp16 = ntRe(DiFfRG::zaqbq4_147_num::tr3(fenv));
      const auto _interp19 = ntRe(DiFfRG::zaqbq4_147_num::tr4(fenv));
      const auto _interp21 = ntRe(DiFfRG::zaqbq4_147_num::tr6(fenv));
      const auto _interp23 = ntRe(DiFfRG::zaqbq4_147_num::tr8(fenv));
      const auto _interp24 = ntRe(DiFfRG::zaqbq4_147_num::tr9(fenv));
      const auto _interp38 = ntRe(DiFfRG::zaqbq4_147_num::tr12(fenv));
      const auto _interp44 = ntRe(DiFfRG::zaqbq4_147_num::tr17(fenv));
      const auto _interp56 = ntRe(DiFfRG::zaqbq4_147_num::tr21(fenv));
      const auto _interp59 = ntRe(DiFfRG::zaqbq4_147_num::tr25(fenv));
      // clang-format off
      using _T = decltype(_den1 + _den10 + _den11 + _den2 + _den5 + _den6 + _den7 + _den8 + _den9 + _interp1 + _interp10 + _interp100 + _interp101 + _interp102 + _interp103 + _interp104 + _interp105 + _interp11 + _interp12 + _interp13 + _interp14 + _interp15 + _interp16 + _interp17 + _interp18 + _interp19 + _interp2 + _interp20 + _interp21 + _interp22 + _interp23 + _interp24 + _interp25 + _interp26 + _interp27 + _interp28 + _interp29 + _interp3 + _interp30 + _interp31 + _interp32 + _interp33 + _interp34 + _interp35 + _interp36 + _interp37 + _interp38 + _interp39 + _interp4 + _interp40 + _interp41 + _interp42 + _interp43 + _interp44 + _interp45 + _interp46 + _interp47 + _interp48 + _interp49 + _interp5 + _interp50 + _interp51 + _interp52 + _interp53 + _interp54 + _interp55 + _interp56 + _interp57 + _interp58 + _interp59 + _interp6 + _interp60 + _interp61 + _interp62 + _interp63 + _interp64 + _interp65 + _interp66 + _interp67 + _interp68 + _interp69 + _interp7 + _interp70 + _interp71 + _interp72 + _interp73 + _interp74 + _interp75 + _interp76 + _interp77 + _interp78 + _interp79 + _interp8 + _interp80 + _interp81 + _interp82 + _interp83 + _interp84 + _interp85 + _interp86 + _interp87 + _interp88 + _interp89 + _interp9 + _interp90 + _interp91 + _interp92 + _interp93 + _interp94 + _interp95 + _interp96 + _interp97 + _interp98 + _interp99 + cosl1p1 + cosl1p2 + k + l1 + ntglk0 + p);
      // clang-format on
      _T _acc{};
      { // subkernel 1
        const auto _den3 = powr<-1>(_interp3 * _interp74 + _interp75 * (powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)));
        // clang-format off
        _acc += fma(0.02083333333333333, _den10 * _den2 * _den3 * _interp100 * _interp33 * _interp37 * _interp76 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den10 * _den2 * _den3 * _interp103 * _interp32 * _interp42 * _interp76 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den10 * _den2 * _den3 * _interp104 * _interp42 * _interp53 * _interp76 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den10 * _den2 * _den3 * _interp105 * _interp37 * _interp63 * _interp76 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den11 * _den2 * _den3 * _interp18 * _interp26 * _interp68 * _interp76 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den3 * _interp22 * _interp39 * _interp76 * _interp80 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den3 * _interp18 * _interp57 * _interp76 * _interp81 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den9 * _interp18 * _interp8 * _interp83 * _interp86 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den9 * _interp17 * _interp18 * _interp88 * _interp89 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den3 * _interp39 * _interp76 * _interp79 * _interp9 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den11 * _den2 * _den9 * _interp17 * _interp82 * _interp83 * _interp9 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))) * powr<-2>(p), 0.)))))))))));
        // clang-format on
      }
      { // subkernel 2
        const auto _cse1_k2 = powr<-1>(l1);
        const auto _cse2_k2 = powr<-2>(p);
        // clang-format off
        _acc += fma(-0.02083333333333333, _cse2_k2 * _den11 * _den2 * _den9 * _interp8 * _interp87 * _interp88 * _interp9 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.01041666666666667, _cse2_k2 * _den11 * _den2 * _den9 * _interp18 * _interp20 * _interp83 * _interp90 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.01041666666666667, _cse2_k2 * _den11 * _den2 * _den9 * _interp20 * _interp88 * _interp9 * _interp91 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(0.01041666666666667, _cse2_k2 * _den11 * _den2 * _den9 * _interp17 * _interp22 * _interp83 * _interp92 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.01041666666666667, _cse2_k2 * _den11 * _den2 * _den9 * _interp22 * _interp8 * _interp88 * _interp93 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.005208333333333332, _cse2_k2 * _den11 * _den2 * _den9 * _interp20 * _interp22 * _interp88 * _interp94 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(0.01041666666666667, _cse2_k2 * _den11 * _den2 * _den9 * _interp17 * _interp9 * _interp95 * _interp96 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.01041666666666667, _cse2_k2 * _den11 * _den2 * _den9 * _interp18 * _interp8 * _interp96 * _interp97 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.005208333333333332, _cse2_k2 * _den11 * _den2 * _den9 * _interp18 * _interp20 * _interp96 * _interp98 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(0.005208333333333332, _cse2_k2 * _den11 * _den2 * _den9 * _interp17 * _interp22 * _interp96 * _interp99 * (_interp3 * _interp69 + _interp70 * (_interp71 + 50. * _den1 * (-_interp3 + _interp72) * powr<6>(k))), fma(-0.02083333333333333, _cse2_k2 * _den5 * _den6 * _den8 * _interp25 * _interp29 * _interp32 * _interp33 * (-_cse1_k2 * _interp10 * _interp11 - _cse1_k2 * (_interp12 + 50. * (-_interp11 + _interp13)) * ntglk0), 0.)))))))))));
        // clang-format on
      }
      { // subkernel 3
        const auto _cse1_k3 = powr<-1>(l1);
        const auto _cse2_k3 = powr<-2>(p);
        const auto _cse3_k3 = -_interp11;
        // clang-format off
        _acc += fma(0.02083333333333333, _cse2_k3 * _den6 * _den7 * _den8 * _interp18 * _interp26 * _interp34 * _interp35 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(-0.02083333333333333, _cse2_k3 * _den5 * _den6 * _den8 * _interp33 * _interp35 * _interp36 * _interp37 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(-0.02083333333333333, _cse2_k3 * _den6 * _den7 * _den8 * _interp18 * _interp25 * _interp39 * _interp40 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(-0.02083333333333333, _cse2_k3 * _den5 * _den6 * _den8 * _interp32 * _interp35 * _interp41 * _interp42 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(0.02083333333333333, _cse2_k3 * _den5 * _den6 * _den8 * _interp25 * _interp37 * _interp42 * _interp43 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(-0.01041666666666667, _cse2_k3 * _den5 * _den6 * _den8 * _interp32 * _interp33 * _interp45 * _interp46 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(-0.01041666666666667, _cse2_k3 * _den6 * _den7 * _den8 * _interp18 * _interp39 * _interp45 * _interp47 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(0.01041666666666667, _cse2_k3 * _den5 * _den6 * _den8 * _interp37 * _interp42 * _interp45 * _interp48 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(0.01041666666666667, _cse2_k3 * _den6 * _den7 * _den8 * _interp22 * _interp25 * _interp26 * _interp49 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(0.01041666666666667, _cse2_k3 * _den6 * _den7 * _den8 * _interp22 * _interp35 * _interp39 * _interp50 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), fma(0.005208333333333332, _cse2_k3 * _den6 * _den7 * _den8 * _interp22 * _interp26 * _interp45 * _interp51 * (-_cse1_k3 * _interp10 * _interp11 - _cse1_k3 * (_interp12 + 50. * (_cse3_k3 + _interp13)) * ntglk0), 0.)))))))))));
        // clang-format on
      }
      { // subkernel 4
        const auto _cse1_k4 = powr<-1>(l1);
        const auto _cse2_k4 = powr<-2>(p);
        const auto _cse3_k4 = -_interp11;
        // clang-format off
        _acc += fma(-0.01041666666666667, _cse2_k4 * _den5 * _den6 * _den8 * _interp25 * _interp33 * _interp52 * _interp53 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.01041666666666667, _cse2_k4 * _den5 * _den6 * _den8 * _interp35 * _interp42 * _interp53 * _interp54 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.005208333333333332, _cse2_k4 * _den5 * _den6 * _den8 * _interp33 * _interp45 * _interp53 * _interp55 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(0.01041666666666667, _cse2_k4 * _den6 * _den7 * _den8 * _interp18 * _interp35 * _interp57 * _interp58 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(0.005208333333333332, _cse2_k4 * _den6 * _den7 * _den8 * _interp22 * _interp25 * _interp57 * _interp60 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(0.002604166666666666, _cse2_k4 * _den6 * _den7 * _den8 * _interp22 * _interp45 * _interp57 * _interp61 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.01041666666666667, _cse2_k4 * _den5 * _den6 * _den8 * _interp25 * _interp32 * _interp62 * _interp63 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.01041666666666667, _cse2_k4 * _den5 * _den6 * _den8 * _interp35 * _interp37 * _interp63 * _interp64 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.005208333333333332, _cse2_k4 * _den5 * _den6 * _den8 * _interp32 * _interp45 * _interp63 * _interp65 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.005208333333333332, _cse2_k4 * _den5 * _den6 * _den8 * _interp25 * _interp53 * _interp63 * _interp66 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), fma(-0.002604166666666666, _cse2_k4 * _den5 * _den6 * _den8 * _interp45 * _interp53 * _interp63 * _interp67 * (-_cse1_k4 * _interp10 * _interp11 - _cse1_k4 * (_interp12 + 50. * (_cse3_k4 + _interp13)) * ntglk0), 0.)))))))))));
        // clang-format on
      }
      { // subkernel 5
        const auto _den4 = powr<-1>(_interp2 * _interp3 + _interp4 * (powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)));
        // clang-format off
        _acc += fma(0.02083333333333333, _den4 * _den6 * _den7 * _interp16 * _interp17 * _interp18 * _interp7 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den4 * _den6 * _den7 * _interp20 * _interp22 * _interp23 * _interp7 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den4 * _den6 * _den7 * _interp21 * _interp22 * _interp7 * _interp8 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den6 * _den7 * _den8 * _interp24 * _interp25 * _interp26 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den6 * _den7 * _den8 * _interp35 * _interp38 * _interp39 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp26 * _interp44 * _interp45 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp25 * _interp56 * _interp57 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.005208333333333332, _den6 * _den7 * _den8 * _interp45 * _interp57 * _interp59 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den4 * _den6 * _den7 * _interp19 * _interp20 * _interp7 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den4 * _den6 * _den7 * _interp1 * _interp7 * _interp8 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), 0.))))))))));
        // clang-format on
      }
      return _acc;
    }
    #elif NT_ZAQBQ4_147_NUM_VERDICT == 1   // RePart: real value via complex trace(s), re/im split
    // clang-format off
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq7, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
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
      double fenv[(DiFfRG::zaqbq4_147_num::nenv) > 0 ? (DiFfRG::zaqbq4_147_num::nenv) : 1];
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
      DiFfRG::zaqbq4_147_num::fill(fenv, l1, cos1, cos2, p, dr_0, dr_1, dr_2, dr_3, dr_4, dr_5, dr_6, dr_7, dr_8, dr_9);
      const auto _interp2 = RB(powr<2>(k), fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp3 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp4 = ZA(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp5 = RB(powr<2>(k), fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp6 = ZA(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp7 = ZA3(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp8 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp9 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp10 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp11 = Zq(k);
      const auto _interp12 = dtZq(k);
      const auto _interp13 = Zq(1.02 * k);
      const auto _interp14 = Mq(l1);
      const auto _interp15 = Zq(l1);
      const auto _interp17 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp19 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp22 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp25 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp29 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp30 = ZAqbq1(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp31 = Mq(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp32 = Zq(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp34 = RB(powr<2>(k), fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp35 = ZA(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp36 = ZAqbq1(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp37 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp39 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp44 = ZAqbq4(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp47 = ZAqbq4(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp52 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp57 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp72 = ZAqbq7(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp79 = ZAqbq7(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp89 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp99 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp100 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp101 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp102 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp103 = ZA(l1);
      const auto _interp104 = RB(powr<2>(k), fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp105 = ZA(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp106 = ZA3(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp107 = Mq(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp108 = Zq(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp118 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp119 = Mq(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp120 = Zq(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp125 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp140 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp150 = Mq(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp151 = Zq(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(fma(_interp100, _interp3, fma(_interp103, powr<2>(l1), 0.)));
      const auto _den3 = powr<-1>(fma(_interp104, _interp3, fma(_interp105, powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p), 0.)));
      const auto _den4 = powr<-1>(fma(_interp2, _interp3, fma(_interp4, powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p), 0.)));
      const auto _den5 = powr<-1>(fma(_interp3, _interp34, fma(_interp35, powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p), 0.)));
      const auto _den6 = powr<-2>(fma(powr<2>(l1), powr<-2>(l1) * powr<2>(_interp15 * l1 + _interp11 * ntglk0), powr<2>(_interp14)));
      const auto _den7 = powr<-1>(fma(_interp3, _interp5, fma(_interp6, powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p), 0.)));
      const auto _den8 = powr<-1>(fma(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p), powr<2>(_interp32 + _interp11 * ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)))), powr<2>(_interp31)));
      const auto _den9 = powr<-1>(fma(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p), powr<2>(_interp120 + _interp11 * ntglk4 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)))), powr<2>(_interp119)));
      const auto _den10 = powr<-1>(fma(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p), powr<2>(_interp151 + _interp11 * ntglk2 * powr<-1>(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)))), powr<2>(_interp150)));
      const auto _den11 = powr<-1>(fma(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p), powr<2>(_interp108 + _interp11 * ntglk3 * powr<-1>(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)))), powr<2>(_interp107)));
      const auto _interp109 = ntRe(DiFfRG::zaqbq4_147_num::tr74(fenv));
      const auto _interp112 = ntIm(DiFfRG::zaqbq4_147_num::tr78(fenv));
      const auto _interp123 = ntIm(DiFfRG::zaqbq4_147_num::tr86(fenv));
      const auto _interp128 = ntRe(DiFfRG::zaqbq4_147_num::tr88(fenv));
      const auto _interp130 = ntRe(DiFfRG::zaqbq4_147_num::tr91(fenv));
      const auto _interp132 = ntIm(DiFfRG::zaqbq4_147_num::tr92(fenv));
      const auto _interp134 = ntRe(DiFfRG::zaqbq4_147_num::tr100(fenv));
      const auto _interp136 = ntIm(DiFfRG::zaqbq4_147_num::tr102(fenv));
      const auto _interp137 = ntIm(DiFfRG::zaqbq4_147_num::tr103(fenv));
      const auto _interp138 = ntRe(DiFfRG::zaqbq4_147_num::tr104(fenv));
      const auto _interp143 = ntIm(DiFfRG::zaqbq4_147_num::tr96(fenv));
      const auto _interp145 = ntRe(DiFfRG::zaqbq4_147_num::tr98(fenv));
      const auto _interp147 = ntRe(DiFfRG::zaqbq4_147_num::tr106(fenv));
      const auto _interp148 = ntIm(DiFfRG::zaqbq4_147_num::tr107(fenv));
      const auto _interp111 = ntIm(DiFfRG::zaqbq4_147_num::tr75(fenv));
      const auto _interp113 = ntRe(DiFfRG::zaqbq4_147_num::tr79(fenv));
      const auto _interp115 = ntRe(DiFfRG::zaqbq4_147_num::tr77(fenv));
      const auto _interp116 = ntIm(DiFfRG::zaqbq4_147_num::tr80(fenv));
      const auto _interp122 = ntRe(DiFfRG::zaqbq4_147_num::tr85(fenv));
      const auto _interp127 = ntIm(DiFfRG::zaqbq4_147_num::tr87(fenv));
      const auto _interp133 = ntIm(DiFfRG::zaqbq4_147_num::tr99(fenv));
      const auto _interp142 = ntRe(DiFfRG::zaqbq4_147_num::tr95(fenv));
      const auto _interp149 = ntIm(DiFfRG::zaqbq4_147_num::tr63(fenv));
      const auto _interp152 = ntRe(DiFfRG::zaqbq4_147_num::tr64(fenv));
      const auto _interp153 = ntRe(DiFfRG::zaqbq4_147_num::tr65(fenv));
      const auto _interp154 = ntIm(DiFfRG::zaqbq4_147_num::tr66(fenv));
      const auto _interp155 = ntIm(DiFfRG::zaqbq4_147_num::tr67(fenv));
      const auto _interp156 = ntRe(DiFfRG::zaqbq4_147_num::tr68(fenv));
      const auto _interp110 = ntRe(DiFfRG::zaqbq4_147_num::tr73(fenv));
      const auto _interp114 = ntIm(DiFfRG::zaqbq4_147_num::tr76(fenv));
      const auto _interp117 = ntIm(DiFfRG::zaqbq4_147_num::tr81(fenv));
      const auto _interp121 = ntRe(DiFfRG::zaqbq4_147_num::tr82(fenv));
      const auto _interp126 = ntIm(DiFfRG::zaqbq4_147_num::tr84(fenv));
      const auto _interp129 = ntIm(DiFfRG::zaqbq4_147_num::tr89(fenv));
      const auto _interp131 = ntRe(DiFfRG::zaqbq4_147_num::tr90(fenv));
      const auto _interp135 = ntRe(DiFfRG::zaqbq4_147_num::tr101(fenv));
      const auto _interp141 = ntRe(DiFfRG::zaqbq4_147_num::tr94(fenv));
      const auto _interp144 = ntIm(DiFfRG::zaqbq4_147_num::tr97(fenv));
      const auto _interp146 = ntIm(DiFfRG::zaqbq4_147_num::tr105(fenv));
      const auto _interp157 = ntIm(DiFfRG::zaqbq4_147_num::tr69(fenv));
      const auto _interp158 = ntRe(DiFfRG::zaqbq4_147_num::tr70(fenv));
      const auto _interp159 = ntIm(DiFfRG::zaqbq4_147_num::tr71(fenv));
      const auto _interp33 = ntRe(DiFfRG::zaqbq4_147_num::tr36(fenv));
      const auto _interp40 = ntIm(DiFfRG::zaqbq4_147_num::tr37(fenv));
      const auto _interp41 = ntIm(DiFfRG::zaqbq4_147_num::tr13(fenv));
      const auto _interp42 = ntRe(DiFfRG::zaqbq4_147_num::tr14(fenv));
      const auto _interp43 = ntIm(DiFfRG::zaqbq4_147_num::tr38(fenv));
      const auto _interp45 = ntRe(DiFfRG::zaqbq4_147_num::tr39(fenv));
      const auto _interp49 = ntRe(DiFfRG::zaqbq4_147_num::tr15(fenv));
      const auto _interp50 = ntIm(DiFfRG::zaqbq4_147_num::tr16(fenv));
      const auto _interp51 = ntIm(DiFfRG::zaqbq4_147_num::tr40(fenv));
      const auto _interp53 = ntRe(DiFfRG::zaqbq4_147_num::tr41(fenv));
      const auto _interp54 = ntRe(DiFfRG::zaqbq4_147_num::tr42(fenv));
      const auto _interp98 = ntIm(DiFfRG::zaqbq4_147_num::tr72(fenv));
      const auto _interp124 = ntRe(DiFfRG::zaqbq4_147_num::tr83(fenv));
      const auto _interp139 = ntIm(DiFfRG::zaqbq4_147_num::tr93(fenv));
      const auto _interp20 = ntRe(DiFfRG::zaqbq4_147_num::tr3(fenv));
      const auto _interp23 = ntIm(DiFfRG::zaqbq4_147_num::tr5(fenv));
      const auto _interp55 = ntIm(DiFfRG::zaqbq4_147_num::tr43(fenv));
      const auto _interp58 = ntRe(DiFfRG::zaqbq4_147_num::tr44(fenv));
      const auto _interp59 = ntIm(DiFfRG::zaqbq4_147_num::tr19(fenv));
      const auto _interp60 = ntIm(DiFfRG::zaqbq4_147_num::tr45(fenv));
      const auto _interp62 = ntRe(DiFfRG::zaqbq4_147_num::tr20(fenv));
      const auto _interp63 = ntIm(DiFfRG::zaqbq4_147_num::tr46(fenv));
      const auto _interp64 = ntRe(DiFfRG::zaqbq4_147_num::tr47(fenv));
      const auto _interp65 = ntRe(DiFfRG::zaqbq4_147_num::tr27(fenv));
      const auto _interp66 = ntIm(DiFfRG::zaqbq4_147_num::tr28(fenv));
      const auto _interp67 = ntIm(DiFfRG::zaqbq4_147_num::tr29(fenv));
      const auto _interp68 = ntRe(DiFfRG::zaqbq4_147_num::tr30(fenv));
      const auto _interp69 = ntRe(DiFfRG::zaqbq4_147_num::tr31(fenv));
      const auto _interp18 = ntIm(DiFfRG::zaqbq4_147_num::tr2(fenv));
      const auto _interp24 = ntRe(DiFfRG::zaqbq4_147_num::tr6(fenv));
      const auto _interp26 = ntIm(DiFfRG::zaqbq4_147_num::tr7(fenv));
      const auto _interp27 = ntRe(DiFfRG::zaqbq4_147_num::tr8(fenv));
      const auto _interp70 = ntIm(DiFfRG::zaqbq4_147_num::tr32(fenv));
      const auto _interp71 = ntRe(DiFfRG::zaqbq4_147_num::tr48(fenv));
      const auto _interp73 = ntIm(DiFfRG::zaqbq4_147_num::tr49(fenv));
      const auto _interp74 = ntIm(DiFfRG::zaqbq4_147_num::tr50(fenv));
      const auto _interp75 = ntRe(DiFfRG::zaqbq4_147_num::tr51(fenv));
      const auto _interp76 = ntRe(DiFfRG::zaqbq4_147_num::tr52(fenv));
      const auto _interp77 = ntIm(DiFfRG::zaqbq4_147_num::tr53(fenv));
      const auto _interp81 = ntIm(DiFfRG::zaqbq4_147_num::tr23(fenv));
      const auto _interp82 = ntRe(DiFfRG::zaqbq4_147_num::tr24(fenv));
      const auto _interp84 = ntIm(DiFfRG::zaqbq4_147_num::tr26(fenv));
      const auto _interp1 = ntRe(DiFfRG::zaqbq4_147_num::tr0(fenv));
      const auto _interp16 = ntIm(DiFfRG::zaqbq4_147_num::tr1(fenv));
      const auto _interp21 = ntRe(DiFfRG::zaqbq4_147_num::tr4(fenv));
      const auto _interp28 = ntRe(DiFfRG::zaqbq4_147_num::tr9(fenv));
      const auto _interp38 = ntIm(DiFfRG::zaqbq4_147_num::tr10(fenv));
      const auto _interp46 = ntIm(DiFfRG::zaqbq4_147_num::tr11(fenv));
      const auto _interp48 = ntRe(DiFfRG::zaqbq4_147_num::tr12(fenv));
      const auto _interp56 = ntRe(DiFfRG::zaqbq4_147_num::tr17(fenv));
      const auto _interp61 = ntIm(DiFfRG::zaqbq4_147_num::tr18(fenv));
      const auto _interp78 = ntRe(DiFfRG::zaqbq4_147_num::tr21(fenv));
      const auto _interp85 = ntRe(DiFfRG::zaqbq4_147_num::tr33(fenv));
      const auto _interp86 = ntIm(DiFfRG::zaqbq4_147_num::tr34(fenv));
      const auto _interp87 = ntRe(DiFfRG::zaqbq4_147_num::tr35(fenv));
      const auto _interp88 = ntRe(DiFfRG::zaqbq4_147_num::tr54(fenv));
      const auto _interp80 = ntIm(DiFfRG::zaqbq4_147_num::tr22(fenv));
      const auto _interp83 = ntRe(DiFfRG::zaqbq4_147_num::tr25(fenv));
      const auto _interp90 = ntIm(DiFfRG::zaqbq4_147_num::tr55(fenv));
      const auto _interp91 = ntIm(DiFfRG::zaqbq4_147_num::tr56(fenv));
      const auto _interp92 = ntRe(DiFfRG::zaqbq4_147_num::tr57(fenv));
      const auto _interp93 = ntRe(DiFfRG::zaqbq4_147_num::tr58(fenv));
      const auto _interp94 = ntIm(DiFfRG::zaqbq4_147_num::tr59(fenv));
      const auto _interp95 = ntRe(DiFfRG::zaqbq4_147_num::tr60(fenv));
      const auto _interp96 = ntIm(DiFfRG::zaqbq4_147_num::tr61(fenv));
      const auto _interp97 = ntRe(DiFfRG::zaqbq4_147_num::tr62(fenv));
      // clang-format off
      using _T = decltype(_den1 + _den10 + _den11 + _den2 + _den3 + _den4 + _den5 + _den6 + _den7 + _den8 + _den9 + _interp1 + _interp10 + _interp100 + _interp101 + _interp102 + _interp103 + _interp104 + _interp105 + _interp106 + _interp107 + _interp108 + _interp109 + _interp11 + _interp110 + _interp111 + _interp112 + _interp113 + _interp114 + _interp115 + _interp116 + _interp117 + _interp118 + _interp119 + _interp12 + _interp120 + _interp121 + _interp122 + _interp123 + _interp124 + _interp125 + _interp126 + _interp127 + _interp128 + _interp129 + _interp13 + _interp130 + _interp131 + _interp132 + _interp133 + _interp134 + _interp135 + _interp136 + _interp137 + _interp138 + _interp139 + _interp14 + _interp140 + _interp141 + _interp142 + _interp143 + _interp144 + _interp145 + _interp146 + _interp147 + _interp148 + _interp149 + _interp15 + _interp150 + _interp151 + _interp152 + _interp153 + _interp154 + _interp155 + _interp156 + _interp157 + _interp158 + _interp159 + _interp16 + _interp17 + _interp18 + _interp19 + _interp2 + _interp20 + _interp21 + _interp22 + _interp23 + _interp24 + _interp25 + _interp26 + _interp27 + _interp28 + _interp29 + _interp3 + _interp30 + _interp31 + _interp32 + _interp33 + _interp34 + _interp35 + _interp36 + _interp37 + _interp38 + _interp39 + _interp4 + _interp40 + _interp41 + _interp42 + _interp43 + _interp44 + _interp45 + _interp46 + _interp47 + _interp48 + _interp49 + _interp5 + _interp50 + _interp51 + _interp52 + _interp53 + _interp54 + _interp55 + _interp56 + _interp57 + _interp58 + _interp59 + _interp6 + _interp60 + _interp61 + _interp62 + _interp63 + _interp64 + _interp65 + _interp66 + _interp67 + _interp68 + _interp69 + _interp7 + _interp70 + _interp71 + _interp72 + _interp73 + _interp74 + _interp75 + _interp76 + _interp77 + _interp78 + _interp79 + _interp8 + _interp80 + _interp81 + _interp82 + _interp83 + _interp84 + _interp85 + _interp86 + _interp87 + _interp88 + _interp89 + _interp9 + _interp90 + _interp91 + _interp92 + _interp93 + _interp94 + _interp95 + _interp96 + _interp97 + _interp98 + _interp99 + k + l1 + ntglk0 + p);
      // clang-format on
      _T _acc{};
      { // subkernel 1
      // clang-format off
      _acc += fma(0.02083333333333333, _den11 * _den2 * _den9 * _interp118 * _interp123 * _interp17 * _interp19 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den9 * _interp125 * _interp128 * _interp17 * _interp19 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp140 * _interp143 * _interp17 * _interp19 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den9 * _interp118 * _interp130 * _interp19 * _interp22 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den9 * _interp125 * _interp132 * _interp19 * _interp22 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.005208333333333332, _den11 * _den2 * _den9 * _interp140 * _interp145 * _interp19 * _interp22 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp118 * _interp134 * _interp17 * _interp25 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp125 * _interp136 * _interp17 * _interp25 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.005208333333333332, _den11 * _den2 * _den9 * _interp140 * _interp147 * _interp17 * _interp25 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.005208333333333332, _den11 * _den2 * _den9 * _interp118 * _interp137 * _interp22 * _interp25 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.005208333333333332, _den11 * _den2 * _den9 * _interp125 * _interp138 * _interp22 * _interp25 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.002604166666666666, _den11 * _den2 * _den9 * _interp140 * _interp148 * _interp22 * _interp25 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den11 * _den2 * _den3 * _interp106 * _interp109 * _interp19 * _interp30 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den3 * _interp106 * _interp112 * _interp25 * _interp30 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 2
      // clang-format off
      _acc += fma(-0.02083333333333333, _den10 * _den2 * _den3 * _interp106 * _interp149 * _interp36 * _interp37 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den10 * _den2 * _den3 * _interp106 * _interp152 * _interp37 * _interp44 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den3 * _interp106 * _interp111 * _interp19 * _interp47 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den3 * _interp106 * _interp113 * _interp25 * _interp47 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den10 * _den2 * _den3 * _interp106 * _interp153 * _interp36 * _interp52 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den10 * _den2 * _den3 * _interp106 * _interp154 * _interp44 * _interp52 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den10 * _den2 * _den3 * _interp106 * _interp155 * _interp37 * _interp72 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den10 * _den2 * _den3 * _interp106 * _interp156 * _interp52 * _interp72 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den3 * _interp106 * _interp115 * _interp19 * _interp79 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.005208333333333332, _den11 * _den2 * _den3 * _interp106 * _interp116 * _interp25 * _interp79 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den9 * _interp118 * _interp122 * _interp19 * _interp8 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den9 * _interp125 * _interp127 * _interp19 * _interp8 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den9 * _interp140 * _interp142 * _interp19 * _interp8 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp118 * _interp133 * _interp25 * _interp8 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 3
      // clang-format off
      _acc += fma(-0.01041666666666667, _den11 * _den2 * _den9 * _interp125 * _interp135 * _interp25 * _interp8 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.005208333333333332, _den11 * _den2 * _den9 * _interp140 * _interp146 * _interp25 * _interp8 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den10 * _den2 * _den3 * _interp106 * _interp157 * _interp36 * _interp89 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den10 * _den2 * _den3 * _interp106 * _interp158 * _interp44 * _interp89 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.005208333333333332, _den10 * _den2 * _den3 * _interp106 * _interp159 * _interp72 * _interp89 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den11 * _den2 * _den9 * _interp118 * _interp121 * _interp17 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den11 * _den2 * _den9 * _interp125 * _interp126 * _interp17 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp140 * _interp141 * _interp17 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp118 * _interp129 * _interp22 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den9 * _interp125 * _interp131 * _interp22 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.005208333333333332, _den11 * _den2 * _den9 * _interp140 * _interp144 * _interp22 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den3 * _interp106 * _interp110 * _interp47 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.01041666666666667, _den11 * _den2 * _den3 * _interp106 * _interp114 * _interp79 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.02083333333333333, _den11 * _den2 * _den9 * _interp117 * _interp118 * _interp8 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 4
      // clang-format off
      _acc += fma(-0.02083333333333333, _den11 * _den2 * _den9 * _interp124 * _interp125 * _interp8 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(0.01041666666666667, _den11 * _den2 * _den9 * _interp139 * _interp140 * _interp8 * _interp9 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den11 * _den2 * _den3 * _interp106 * _interp30 * _interp9 * _interp98 * (_interp3 * _interp99 + _interp100 * (_interp101 + 50. * _den1 * (_interp102 - _interp3) * powr<6>(k))) * powr<-2>(p), fma(-0.02083333333333333, _den5 * _den6 * _den8 * _interp29 * _interp33 * _interp36 * _interp37 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den5 * _den6 * _den8 * _interp36 * _interp37 * _interp39 * _interp40 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den6 * _den7 * _den8 * _interp19 * _interp29 * _interp30 * _interp41 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den6 * _den7 * _den8 * _interp19 * _interp30 * _interp39 * _interp42 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den5 * _den6 * _den8 * _interp29 * _interp37 * _interp43 * _interp44 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den5 * _den6 * _den8 * _interp37 * _interp39 * _interp44 * _interp45 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den6 * _den7 * _den8 * _interp19 * _interp29 * _interp47 * _interp49 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den6 * _den7 * _den8 * _interp19 * _interp39 * _interp47 * _interp50 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den5 * _den6 * _den8 * _interp29 * _interp36 * _interp51 * _interp52 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den5 * _den6 * _den8 * _interp36 * _interp39 * _interp52 * _interp53 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den5 * _den6 * _den8 * _interp29 * _interp44 * _interp52 * _interp54 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 5
      // clang-format off
      _acc += fma(0.02083333333333333, _den5 * _den6 * _den8 * _interp39 * _interp44 * _interp52 * _interp55 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp36 * _interp37 * _interp57 * _interp58 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den6 * _den7 * _den8 * _interp19 * _interp30 * _interp57 * _interp59 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den5 * _den6 * _den8 * _interp37 * _interp44 * _interp57 * _interp60 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den6 * _den7 * _den8 * _interp19 * _interp47 * _interp57 * _interp62 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den5 * _den6 * _den8 * _interp36 * _interp52 * _interp57 * _interp63 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den5 * _den6 * _den8 * _interp44 * _interp52 * _interp57 * _interp64 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp25 * _interp29 * _interp30 * _interp65 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp25 * _interp30 * _interp39 * _interp66 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den6 * _den7 * _den8 * _interp25 * _interp29 * _interp47 * _interp67 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp25 * _interp39 * _interp47 * _interp68 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.005208333333333332, _den6 * _den7 * _den8 * _interp25 * _interp30 * _interp57 * _interp69 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den4 * _den6 * _den7 * _interp17 * _interp19 * _interp20 * _interp7 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den4 * _den6 * _den7 * _interp19 * _interp22 * _interp23 * _interp7 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 6
      // clang-format off
      _acc += fma(0.01041666666666667, _den4 * _den6 * _den7 * _interp17 * _interp25 * _interp26 * _interp7 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den4 * _den6 * _den7 * _interp22 * _interp25 * _interp27 * _interp7 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den6 * _den7 * _den8 * _interp25 * _interp47 * _interp57 * _interp70 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp29 * _interp37 * _interp71 * _interp72 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp37 * _interp39 * _interp72 * _interp73 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den5 * _den6 * _den8 * _interp29 * _interp52 * _interp72 * _interp74 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp39 * _interp52 * _interp72 * _interp75 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den5 * _den6 * _den8 * _interp37 * _interp57 * _interp72 * _interp76 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.005208333333333332, _den5 * _den6 * _den8 * _interp52 * _interp57 * _interp72 * _interp77 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den4 * _den6 * _den7 * _interp18 * _interp19 * _interp7 * _interp8 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den4 * _den6 * _den7 * _interp24 * _interp25 * _interp7 * _interp8 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den6 * _den7 * _den8 * _interp19 * _interp29 * _interp79 * _interp81 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp19 * _interp39 * _interp79 * _interp82 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den6 * _den7 * _den8 * _interp19 * _interp57 * _interp79 * _interp84 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 7
      // clang-format off
      _acc += fma(0.005208333333333332, _den6 * _den7 * _den8 * _interp25 * _interp29 * _interp79 * _interp85 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.005208333333333332, _den6 * _den7 * _den8 * _interp25 * _interp39 * _interp79 * _interp86 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.002604166666666666, _den6 * _den7 * _den8 * _interp25 * _interp57 * _interp79 * _interp87 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp29 * _interp36 * _interp88 * _interp89 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den6 * _den7 * _den8 * _interp28 * _interp29 * _interp30 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den6 * _den7 * _den8 * _interp30 * _interp38 * _interp39 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den6 * _den7 * _den8 * _interp29 * _interp46 * _interp47 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den6 * _den7 * _den8 * _interp39 * _interp47 * _interp48 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp30 * _interp56 * _interp57 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den6 * _den7 * _den8 * _interp47 * _interp57 * _interp61 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.02083333333333333, _den4 * _den6 * _den7 * _interp16 * _interp17 * _interp7 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den4 * _den6 * _den7 * _interp21 * _interp22 * _interp7 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp29 * _interp78 * _interp79 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.02083333333333333, _den4 * _den6 * _den7 * _interp1 * _interp7 * _interp8 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), 0.))))))))))))));
      // clang-format on
      }
      { // subkernel 8
      // clang-format off
      _acc += fma(0.01041666666666667, _den6 * _den7 * _den8 * _interp39 * _interp79 * _interp80 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.005208333333333332, _den6 * _den7 * _den8 * _interp57 * _interp79 * _interp83 * _interp9 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp36 * _interp39 * _interp89 * _interp90 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.01041666666666667, _den5 * _den6 * _den8 * _interp29 * _interp44 * _interp89 * _interp91 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.01041666666666667, _den5 * _den6 * _den8 * _interp39 * _interp44 * _interp89 * _interp92 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den5 * _den6 * _den8 * _interp36 * _interp57 * _interp89 * _interp93 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(0.005208333333333332, _den5 * _den6 * _den8 * _interp44 * _interp57 * _interp89 * _interp94 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den5 * _den6 * _den8 * _interp29 * _interp72 * _interp89 * _interp95 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.005208333333333332, _den5 * _den6 * _den8 * _interp39 * _interp72 * _interp89 * _interp96 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), fma(-0.002604166666666666, _den5 * _den6 * _den8 * _interp57 * _interp72 * _interp89 * _interp97 * (-_interp10 * _interp11 * powr<-1>(l1) - (_interp12 + 50. * (-_interp11 + _interp13)) * powr<-1>(l1) * ntglk0) * powr<-2>(p), 0.))))))))));
      // clang-format on
      }
      return _acc;
    }
    #else                              // the imaginary part survives: genuinely complex
    // clang-format off
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq7, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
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
      double fenv[(DiFfRG::zaqbq4_147_num::nenv) > 0 ? (DiFfRG::zaqbq4_147_num::nenv) : 1];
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
      DiFfRG::zaqbq4_147_num::fill(fenv, l1, cos1, cos2, p, dr_0, dr_1, dr_2, dr_3, dr_4, dr_5, dr_6, dr_7, dr_8, dr_9);
      const auto _interp1 = RB(powr<2>(k), fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp2 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp3 = ZA(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp4 = RB(powr<2>(k), fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp5 = ZA(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp6 = ZA3(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp7 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp8 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp9 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp10 = Zq(k);
      const auto _interp11 = dtZq(k);
      const auto _interp12 = Zq(1.02 * k);
      const auto _interp13 = Mq(l1);
      const auto _interp14 = Zq(l1);
      const auto _interp15 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp16 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp17 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp18 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp19 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp20 = ZAqbq1(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp21 = Mq(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp22 = Zq(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp23 = RB(powr<2>(k), fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp24 = ZA(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp25 = ZAqbq1(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp26 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp27 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp28 = ZAqbq4(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp29 = ZAqbq4(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp30 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp31 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp32 = ZAqbq7(0.816496580927726 * sqrt(fma(cosl1p2, l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp33 = ZAqbq7(0.816496580927726 * sqrt(fma(-2., cosl1p1 * l1 * p, fma(-1., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp34 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(cosl1p2, l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp35 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp36 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp37 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp38 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp39 = ZA(l1);
      const auto _interp40 = RB(powr<2>(k), fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p)));
      const auto _interp41 = ZA(sqrt(fma(-2., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp42 = ZA3(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp43 = Mq(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp44 = Zq(sqrt(fma(-2., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p)))));
      const auto _interp45 = ZAqbq1(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp46 = Mq(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp47 = Zq(sqrt(fma(-2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp48 = ZAqbq4(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp49 = ZAqbq7(0.816496580927726 * sqrt(fma(-1., cosl1p1 * l1 * p, fma(-2., cosl1p2 * l1 * p, fma(1.5, powr<2>(p), powr<2>(l1))))));
      const auto _interp50 = Mq(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _interp51 = Zq(sqrt(fma(2., cosl1p2 * l1 * p, powr<2>(l1) + powr<2>(p))));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(fma(_interp2, _interp36, fma(_interp39, powr<2>(l1), 0.)));
      const auto _den3 = powr<-1>(fma(_interp2, _interp40, fma(_interp41, powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p), 0.)));
      const auto _den4 = powr<-1>(fma(_interp1, _interp2, fma(_interp3, powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p), 0.)));
      const auto _den5 = powr<-1>(fma(_interp2, _interp23, fma(_interp24, powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p), 0.)));
      const auto _den6 = powr<-2>(fma(powr<2>(l1), powr<-2>(l1) * powr<2>(_interp14 * l1 + _interp10 * ntglk0), powr<2>(_interp13)));
      const auto _den7 = powr<-1>(fma(_interp2, _interp4, fma(_interp5, powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p), 0.)));
      const auto _den8 = powr<-1>(fma(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p), powr<2>(_interp22 + _interp10 * ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p1 * l1 * p + powr<2>(p)))), powr<2>(_interp21)));
      const auto _den9 = powr<-1>(fma(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p), powr<2>(_interp47 + _interp10 * ntglk4 * powr<-1>(sqrt(powr<2>(l1) - 2. * cosl1p2 * l1 * p + powr<2>(p)))), powr<2>(_interp46)));
      const auto _den10 = powr<-1>(fma(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p), powr<2>(_interp51 + _interp10 * ntglk2 * powr<-1>(sqrt(powr<2>(l1) + 2. * cosl1p2 * l1 * p + powr<2>(p)))), powr<2>(_interp50)));
      const auto _den11 = powr<-1>(fma(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p), powr<2>(_interp44 + _interp10 * ntglk3 * powr<-1>(sqrt(powr<2>(l1) - 2. * (cosl1p1 + cosl1p2) * l1 * p + powr<2>(p)))), powr<2>(_interp43)));
      // clang-format off
      using _T = decltype(complex<double>(0.,-0.005208333333333332) + _den1 + _den10 + _den11 + _den2 + _den3 + _den4 + _den5 + _den6 + _den7 + _den8 + _den9 + DiFfRG::zaqbq4_147_num::tr0(fenv) + DiFfRG::zaqbq4_147_num::tr100(fenv) + DiFfRG::zaqbq4_147_num::tr101(fenv) + DiFfRG::zaqbq4_147_num::tr102(fenv) + DiFfRG::zaqbq4_147_num::tr103(fenv) + DiFfRG::zaqbq4_147_num::tr104(fenv) + DiFfRG::zaqbq4_147_num::tr105(fenv) + DiFfRG::zaqbq4_147_num::tr106(fenv) + DiFfRG::zaqbq4_147_num::tr107(fenv) + DiFfRG::zaqbq4_147_num::tr10(fenv) + DiFfRG::zaqbq4_147_num::tr11(fenv) + DiFfRG::zaqbq4_147_num::tr12(fenv) + DiFfRG::zaqbq4_147_num::tr13(fenv) + DiFfRG::zaqbq4_147_num::tr14(fenv) + DiFfRG::zaqbq4_147_num::tr15(fenv) + DiFfRG::zaqbq4_147_num::tr16(fenv) + DiFfRG::zaqbq4_147_num::tr17(fenv) + DiFfRG::zaqbq4_147_num::tr18(fenv) + DiFfRG::zaqbq4_147_num::tr19(fenv) + DiFfRG::zaqbq4_147_num::tr1(fenv) + DiFfRG::zaqbq4_147_num::tr20(fenv) + DiFfRG::zaqbq4_147_num::tr21(fenv) + DiFfRG::zaqbq4_147_num::tr22(fenv) + DiFfRG::zaqbq4_147_num::tr23(fenv) + DiFfRG::zaqbq4_147_num::tr24(fenv) + DiFfRG::zaqbq4_147_num::tr25(fenv) + DiFfRG::zaqbq4_147_num::tr26(fenv) + DiFfRG::zaqbq4_147_num::tr27(fenv) + DiFfRG::zaqbq4_147_num::tr28(fenv) + DiFfRG::zaqbq4_147_num::tr29(fenv) + DiFfRG::zaqbq4_147_num::tr2(fenv) + DiFfRG::zaqbq4_147_num::tr30(fenv) + DiFfRG::zaqbq4_147_num::tr31(fenv) + DiFfRG::zaqbq4_147_num::tr32(fenv) + DiFfRG::zaqbq4_147_num::tr33(fenv) + DiFfRG::zaqbq4_147_num::tr34(fenv) + DiFfRG::zaqbq4_147_num::tr35(fenv) + DiFfRG::zaqbq4_147_num::tr36(fenv) + DiFfRG::zaqbq4_147_num::tr37(fenv) + DiFfRG::zaqbq4_147_num::tr38(fenv) + DiFfRG::zaqbq4_147_num::tr39(fenv) + DiFfRG::zaqbq4_147_num::tr3(fenv) + DiFfRG::zaqbq4_147_num::tr40(fenv) + DiFfRG::zaqbq4_147_num::tr41(fenv) + DiFfRG::zaqbq4_147_num::tr42(fenv) + DiFfRG::zaqbq4_147_num::tr43(fenv) + DiFfRG::zaqbq4_147_num::tr44(fenv) + DiFfRG::zaqbq4_147_num::tr45(fenv) + DiFfRG::zaqbq4_147_num::tr46(fenv) + DiFfRG::zaqbq4_147_num::tr47(fenv) + DiFfRG::zaqbq4_147_num::tr48(fenv) + DiFfRG::zaqbq4_147_num::tr49(fenv) + DiFfRG::zaqbq4_147_num::tr4(fenv) + DiFfRG::zaqbq4_147_num::tr50(fenv) + DiFfRG::zaqbq4_147_num::tr51(fenv) + DiFfRG::zaqbq4_147_num::tr52(fenv) + DiFfRG::zaqbq4_147_num::tr53(fenv) + DiFfRG::zaqbq4_147_num::tr54(fenv) + DiFfRG::zaqbq4_147_num::tr55(fenv) + DiFfRG::zaqbq4_147_num::tr56(fenv) + DiFfRG::zaqbq4_147_num::tr57(fenv) + DiFfRG::zaqbq4_147_num::tr58(fenv) + DiFfRG::zaqbq4_147_num::tr59(fenv) + DiFfRG::zaqbq4_147_num::tr5(fenv) + DiFfRG::zaqbq4_147_num::tr60(fenv) + DiFfRG::zaqbq4_147_num::tr61(fenv) + DiFfRG::zaqbq4_147_num::tr62(fenv) + DiFfRG::zaqbq4_147_num::tr63(fenv) + DiFfRG::zaqbq4_147_num::tr64(fenv) + DiFfRG::zaqbq4_147_num::tr65(fenv) + DiFfRG::zaqbq4_147_num::tr66(fenv) + DiFfRG::zaqbq4_147_num::tr67(fenv) + DiFfRG::zaqbq4_147_num::tr68(fenv) + DiFfRG::zaqbq4_147_num::tr69(fenv) + DiFfRG::zaqbq4_147_num::tr6(fenv) + DiFfRG::zaqbq4_147_num::tr70(fenv) + DiFfRG::zaqbq4_147_num::tr71(fenv) + DiFfRG::zaqbq4_147_num::tr72(fenv) + DiFfRG::zaqbq4_147_num::tr73(fenv) + DiFfRG::zaqbq4_147_num::tr74(fenv) + DiFfRG::zaqbq4_147_num::tr75(fenv) + DiFfRG::zaqbq4_147_num::tr76(fenv) + DiFfRG::zaqbq4_147_num::tr77(fenv) + DiFfRG::zaqbq4_147_num::tr78(fenv) + DiFfRG::zaqbq4_147_num::tr79(fenv) + DiFfRG::zaqbq4_147_num::tr7(fenv) + DiFfRG::zaqbq4_147_num::tr80(fenv) + DiFfRG::zaqbq4_147_num::tr81(fenv) + DiFfRG::zaqbq4_147_num::tr82(fenv) + DiFfRG::zaqbq4_147_num::tr83(fenv) + DiFfRG::zaqbq4_147_num::tr84(fenv) + DiFfRG::zaqbq4_147_num::tr85(fenv) + DiFfRG::zaqbq4_147_num::tr86(fenv) + DiFfRG::zaqbq4_147_num::tr87(fenv) + DiFfRG::zaqbq4_147_num::tr88(fenv) + DiFfRG::zaqbq4_147_num::tr89(fenv) + DiFfRG::zaqbq4_147_num::tr8(fenv) + DiFfRG::zaqbq4_147_num::tr90(fenv) + DiFfRG::zaqbq4_147_num::tr91(fenv) + DiFfRG::zaqbq4_147_num::tr92(fenv) + DiFfRG::zaqbq4_147_num::tr93(fenv) + DiFfRG::zaqbq4_147_num::tr94(fenv) + DiFfRG::zaqbq4_147_num::tr95(fenv) + DiFfRG::zaqbq4_147_num::tr96(fenv) + DiFfRG::zaqbq4_147_num::tr97(fenv) + DiFfRG::zaqbq4_147_num::tr98(fenv) + DiFfRG::zaqbq4_147_num::tr99(fenv) + DiFfRG::zaqbq4_147_num::tr9(fenv) + _interp1 + _interp10 + _interp11 + _interp12 + _interp13 + _interp14 + _interp15 + _interp16 + _interp17 + _interp18 + _interp19 + _interp2 + _interp20 + _interp21 + _interp22 + _interp23 + _interp24 + _interp25 + _interp26 + _interp27 + _interp28 + _interp29 + _interp3 + _interp30 + _interp31 + _interp32 + _interp33 + _interp34 + _interp35 + _interp36 + _interp37 + _interp38 + _interp39 + _interp4 + _interp40 + _interp41 + _interp42 + _interp43 + _interp44 + _interp45 + _interp46 + _interp47 + _interp48 + _interp49 + _interp5 + _interp50 + _interp51 + _interp6 + _interp7 + _interp8 + _interp9 + k + l1 + ntglk0 + p);
      // clang-format on
      _T _acc{};
      { // subkernel 1
        const auto _cse1_k1 = powr<-2>(p);
        const auto _cse2_k1 = -_interp2;
        // clang-format off
        _acc += fma(0.02083333333333333, _cse1_k1 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr74(fenv) * _interp16 * _interp20 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.01041666666666667), _cse1_k1 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr78(fenv) * _interp18 * _interp20 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.02083333333333333), _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr63(fenv) * _interp25 * _interp26 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(0.02083333333333333, _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr64(fenv) * _interp26 * _interp28 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.02083333333333333), _cse1_k1 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr75(fenv) * _interp16 * _interp29 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(-0.01041666666666667, _cse1_k1 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr79(fenv) * _interp18 * _interp29 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(-0.02083333333333333, _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr65(fenv) * _interp25 * _interp30 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.02083333333333333), _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr66(fenv) * _interp28 * _interp30 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.01041666666666667), _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr67(fenv) * _interp26 * _interp32 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(-0.01041666666666667, _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr68(fenv) * _interp30 * _interp32 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(0.01041666666666667, _cse1_k1 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr77(fenv) * _interp16 * _interp33 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.005208333333333332), _cse1_k1 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr80(fenv) * _interp18 * _interp33 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.01041666666666667), _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr69(fenv) * _interp25 * _interp34 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), fma(0.01041666666666667, _cse1_k1 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr70(fenv) * _interp28 * _interp34 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k1 + _interp38) * powr<6>(k))), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 2
        const auto _cse1_k2 = powr<-2>(p);
        const auto _cse2_k2 = -_interp2;
        // clang-format off
        _acc += fma(complex<double>(0.,0.005208333333333332), _cse1_k2 * _den10 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr71(fenv) * _interp32 * _interp34 * _interp42 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.02083333333333333), _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr86(fenv) * _interp15 * _interp16 * _interp45 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(-0.01041666666666667, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr91(fenv) * _interp16 * _interp17 * _interp45 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(0.01041666666666667, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr100(fenv) * _interp15 * _interp18 * _interp45 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.005208333333333332), _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr103(fenv) * _interp17 * _interp18 * _interp45 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(-0.02083333333333333, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr88(fenv) * _interp15 * _interp16 * _interp48 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.01041666666666667), _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr92(fenv) * _interp16 * _interp17 * _interp48 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.01041666666666667), _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr102(fenv) * _interp15 * _interp18 * _interp48 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(-0.005208333333333332, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr104(fenv) * _interp17 * _interp18 * _interp48 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.01041666666666667), _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr96(fenv) * _interp15 * _interp16 * _interp49 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(-0.005208333333333332, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr98(fenv) * _interp16 * _interp17 * _interp49 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(0.005208333333333332, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr106(fenv) * _interp15 * _interp18 * _interp49 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.002604166666666666), _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr107(fenv) * _interp17 * _interp18 * _interp49 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), fma(-0.02083333333333333, _cse1_k2 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr85(fenv) * _interp16 * _interp45 * _interp7 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k2 + _interp38) * powr<6>(k))), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 3
        const auto _cse1_k3 = powr<-2>(p);
        const auto _cse2_k3 = -_interp2;
        // clang-format off
        _acc += fma(complex<double>(0.,-0.01041666666666667), _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr99(fenv) * _interp18 * _interp45 * _interp7 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.02083333333333333), _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr87(fenv) * _interp16 * _interp48 * _interp7 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(-0.01041666666666667, _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr101(fenv) * _interp18 * _interp48 * _interp7 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(-0.01041666666666667, _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr95(fenv) * _interp16 * _interp49 * _interp7 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.005208333333333332), _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr105(fenv) * _interp18 * _interp49 * _interp7 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.02083333333333333), _cse1_k3 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr72(fenv) * _interp20 * _interp42 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(-0.02083333333333333, _cse1_k3 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr73(fenv) * _interp29 * _interp42 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.01041666666666667), _cse1_k3 * _den11 * _den2 * _den3 * DiFfRG::zaqbq4_147_num::tr76(fenv) * _interp33 * _interp42 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(0.02083333333333333, _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr82(fenv) * _interp15 * _interp45 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.01041666666666667), _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr89(fenv) * _interp17 * _interp45 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.02083333333333333), _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr84(fenv) * _interp15 * _interp48 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(-0.01041666666666667, _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr90(fenv) * _interp17 * _interp48 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(0.01041666666666667, _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr94(fenv) * _interp15 * _interp49 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.005208333333333332), _cse1_k3 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr97(fenv) * _interp17 * _interp49 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (_cse2_k3 + _interp38) * powr<6>(k))), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 4
        const auto _cse1_k4 = powr<-1>(l1);
        const auto _cse2_k4 = powr<-2>(p);
        // clang-format off
        _acc += fma(complex<double>(0.,-0.02083333333333333), _cse2_k4 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr81(fenv) * _interp45 * _interp7 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (-_interp2 + _interp38) * powr<6>(k))), fma(-0.02083333333333333, _cse2_k4 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr83(fenv) * _interp48 * _interp7 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (-_interp2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,-0.01041666666666667), _cse2_k4 * _den11 * _den2 * _den9 * DiFfRG::zaqbq4_147_num::tr93(fenv) * _interp49 * _interp7 * _interp8 * (_interp2 * _interp35 + _interp36 * (_interp37 + 50. * _den1 * (-_interp2 + _interp38) * powr<6>(k))), fma(complex<double>(0.,0.02083333333333333), _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr13(fenv) * _interp16 * _interp19 * _interp20 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.01041666666666667, _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr27(fenv) * _interp18 * _interp19 * _interp20 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.02083333333333333, _cse2_k4 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr36(fenv) * _interp19 * _interp25 * _interp26 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.02083333333333333, _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr14(fenv) * _interp16 * _interp20 * _interp27 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr28(fenv) * _interp18 * _interp20 * _interp27 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.02083333333333333), _cse2_k4 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr37(fenv) * _interp25 * _interp26 * _interp27 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.02083333333333333), _cse2_k4 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr38(fenv) * _interp19 * _interp26 * _interp28 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.02083333333333333, _cse2_k4 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr39(fenv) * _interp26 * _interp27 * _interp28 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.02083333333333333, _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr15(fenv) * _interp16 * _interp19 * _interp29 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.01041666666666667), _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr29(fenv) * _interp18 * _interp19 * _interp29 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.02083333333333333), _cse2_k4 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr16(fenv) * _interp16 * _interp27 * _interp29 * (-_cse1_k4 * _interp10 * _interp9 - _cse1_k4 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 5
        const auto _cse1_k5 = powr<-1>(l1);
        const auto _cse2_k5 = powr<-2>(p);
        // clang-format off
        _acc += fma(0.01041666666666667, _cse2_k5 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr30(fenv) * _interp18 * _interp27 * _interp29 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.02083333333333333), _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr40(fenv) * _interp19 * _interp25 * _interp30 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.02083333333333333, _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr41(fenv) * _interp25 * _interp27 * _interp30 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.02083333333333333, _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr42(fenv) * _interp19 * _interp28 * _interp30 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.02083333333333333), _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr43(fenv) * _interp27 * _interp28 * _interp30 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.01041666666666667), _cse2_k5 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr19(fenv) * _interp16 * _interp20 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.005208333333333332, _cse2_k5 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr31(fenv) * _interp18 * _interp20 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr44(fenv) * _interp25 * _interp26 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr45(fenv) * _interp26 * _interp28 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k5 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr20(fenv) * _interp16 * _interp29 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.005208333333333332), _cse2_k5 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr32(fenv) * _interp18 * _interp29 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr46(fenv) * _interp25 * _interp30 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.01041666666666667, _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr47(fenv) * _interp28 * _interp30 * _interp31 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k5 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr48(fenv) * _interp19 * _interp26 * _interp32 * (-_cse1_k5 * _interp10 * _interp9 - _cse1_k5 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 6
        const auto _cse1_k6 = powr<-1>(l1);
        const auto _cse2_k6 = powr<-2>(p);
        // clang-format off
        _acc += fma(complex<double>(0.,0.01041666666666667), _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr49(fenv) * _interp26 * _interp27 * _interp32 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr50(fenv) * _interp19 * _interp30 * _interp32 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr51(fenv) * _interp27 * _interp30 * _interp32 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.005208333333333332, _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr52(fenv) * _interp26 * _interp31 * _interp32 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.005208333333333332), _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr53(fenv) * _interp30 * _interp31 * _interp32 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.01041666666666667), _cse2_k6 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr23(fenv) * _interp16 * _interp19 * _interp33 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.005208333333333332, _cse2_k6 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr33(fenv) * _interp18 * _interp19 * _interp33 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.01041666666666667, _cse2_k6 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr24(fenv) * _interp16 * _interp27 * _interp33 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.005208333333333332), _cse2_k6 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr34(fenv) * _interp18 * _interp27 * _interp33 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.005208333333333332), _cse2_k6 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr26(fenv) * _interp16 * _interp31 * _interp33 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.002604166666666666, _cse2_k6 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr35(fenv) * _interp18 * _interp31 * _interp33 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr54(fenv) * _interp19 * _interp25 * _interp34 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.01041666666666667), _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr55(fenv) * _interp25 * _interp27 * _interp34 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k6 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr56(fenv) * _interp19 * _interp28 * _interp34 * (-_cse1_k6 * _interp10 * _interp9 - _cse1_k6 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 7
        const auto _cse1_k7 = powr<-1>(l1);
        const auto _cse2_k7 = powr<-2>(p);
        // clang-format off
        _acc += fma(-0.01041666666666667, _cse2_k7 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr57(fenv) * _interp27 * _interp28 * _interp34 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.005208333333333332, _cse2_k7 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr58(fenv) * _interp25 * _interp31 * _interp34 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.005208333333333332), _cse2_k7 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr59(fenv) * _interp28 * _interp31 * _interp34 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.005208333333333332, _cse2_k7 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr60(fenv) * _interp19 * _interp32 * _interp34 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.005208333333333332), _cse2_k7 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr61(fenv) * _interp27 * _interp32 * _interp34 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.002604166666666666, _cse2_k7 * _den5 * _den6 * _den8 * DiFfRG::zaqbq4_147_num::tr62(fenv) * _interp31 * _interp32 * _interp34 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.02083333333333333, _cse2_k7 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr3(fenv) * _interp15 * _interp16 * _interp6 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k7 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr5(fenv) * _interp16 * _interp17 * _interp6 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k7 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr7(fenv) * _interp15 * _interp18 * _interp6 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.005208333333333332, _cse2_k7 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr8(fenv) * _interp17 * _interp18 * _interp6 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.02083333333333333), _cse2_k7 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr2(fenv) * _interp16 * _interp6 * _interp7 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k7 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr6(fenv) * _interp18 * _interp6 * _interp7 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.02083333333333333, _cse2_k7 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr9(fenv) * _interp19 * _interp20 * _interp8 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.02083333333333333), _cse2_k7 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr10(fenv) * _interp20 * _interp27 * _interp8 * (-_cse1_k7 * _interp10 * _interp9 - _cse1_k7 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), 0.))))))))))))));
        // clang-format on
      }
      { // subkernel 8
        const auto _cse1_k8 = powr<-1>(l1);
        const auto _cse2_k8 = powr<-2>(p);
        // clang-format off
        _acc += fma(complex<double>(0.,0.02083333333333333), _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr11(fenv) * _interp19 * _interp29 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.02083333333333333, _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr12(fenv) * _interp27 * _interp29 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.01041666666666667, _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr17(fenv) * _interp20 * _interp31 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,0.01041666666666667), _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr18(fenv) * _interp29 * _interp31 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.01041666666666667, _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr21(fenv) * _interp19 * _interp33 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.01041666666666667), _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr22(fenv) * _interp27 * _interp33 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(0.005208333333333332, _cse2_k8 * _den6 * _den7 * _den8 * DiFfRG::zaqbq4_147_num::tr25(fenv) * _interp31 * _interp33 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(complex<double>(0.,-0.02083333333333333), _cse2_k8 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr1(fenv) * _interp15 * _interp6 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.01041666666666667, _cse2_k8 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr4(fenv) * _interp17 * _interp6 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), fma(-0.02083333333333333, _cse2_k8 * _den4 * _den6 * _den7 * DiFfRG::zaqbq4_147_num::tr0(fenv) * _interp6 * _interp7 * _interp8 * (-_cse1_k8 * _interp10 * _interp9 - _cse1_k8 * (_interp11 + 50. * (-_interp10 + _interp12)) * ntglk0), 0.))))))))));
        // clang-format on
      }
      return _acc;
    }
    #endif

    // clang-format off
    static inline auto constant(const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAcbc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq4, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq7, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zc, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq)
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
using DiFfRG::ZAqbq4_147_num_kernel;