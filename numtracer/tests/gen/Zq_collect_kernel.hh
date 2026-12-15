#pragma once

#include "shim.hpp"
#include "numtracer/sun/sun_data.hpp"
#ifndef NT_TRACE_COMPLEX
#define NT_TRACE_COMPLEX DiFfRG::complex<double>
#endif
#include "Zq_collect_kernels.hh"
#include "numtrace_verdict_zq_collect.hh"

namespace DiFfRG
{
  class Zq_collect_kernel
  {
    public:
    #if NT_ZQ_COLLECT_VERDICT == 2   // Pure: the Complex -> Re projection is exact
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      [[maybe_unused]] const auto ntglk0 = RF(powr<2>(k), powr<2>(l1));
      [[maybe_unused]] const auto ntglk1 = RF(powr<2>(k), powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      double fenv[(DiFfRG::zq_collect::nenv) > 0 ? (DiFfRG::zq_collect::nenv) : 1];
      const double dr_0 = Mq(l1);
      const double dr_1 = -powr<-1>(sqrt(powr<2>(l1))) * ntglk0 * Zq(k) - Zq(l1);
      const double dr_2 = Mq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const double dr_3 = -ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      DiFfRG::zq_collect::fill(fenv, l1, cos1, p, dr_0, dr_1, dr_2, dr_3);
      const auto _interp1 = ntRe(DiFfRG::zq_collect::tr0(fenv));
      const auto _interp2 = RB(powr<2>(k), powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      const auto _interp3 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp4 = ZA(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cos1 * l1 * p + powr<2>(p)));
      const auto _interp6 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp7 = Zq(k);
      const auto _interp8 = dtZq(k);
      const auto _interp9 = Zq(1.02 * k);
      const auto _interp10 = Mq(l1);
      const auto _interp11 = Zq(l1);
      const auto _den1 = powr<-1>(_interp2 * _interp3 + _interp4 * (powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _den2 = powr<-2>(powr<2>(_interp10) + powr<2>(_interp11 * l1 + _interp7 * ntglk0));
      const auto _cse1 = powr<-1>(l1);
      return -0.0833333333333333 * _den1 * _den2 * _interp1 * powr<2>(_interp5) * powr<-2>(p) * fma(-1., _cse1 * _interp6 * _interp7, fma(-1., _cse1 * (_interp8 + 50. * (-_interp7 + _interp9)) * ntglk0, 0.));
    }
    #elif NT_ZQ_COLLECT_VERDICT == 1   // RePart: real value via complex trace(s), re/im split
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      [[maybe_unused]] const auto ntglk0 = RF(powr<2>(k), powr<2>(l1));
      [[maybe_unused]] const auto ntglk1 = RF(powr<2>(k), powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      double fenv[(DiFfRG::zq_collect::nenv) > 0 ? (DiFfRG::zq_collect::nenv) : 1];
      const double dr_0 = Mq(l1);
      const double dr_1 = -powr<-1>(sqrt(powr<2>(l1))) * ntglk0 * Zq(k) - Zq(l1);
      const double dr_2 = Mq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const double dr_3 = -ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      DiFfRG::zq_collect::fill(fenv, l1, cos1, p, dr_0, dr_1, dr_2, dr_3);
      const auto _interp1 = ntRe(DiFfRG::zq_collect::tr0(fenv));
      const auto _interp2 = RB(powr<2>(k), powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      const auto _interp3 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp4 = ZA(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cos1 * l1 * p + powr<2>(p)));
      const auto _interp6 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp7 = Zq(k);
      const auto _interp8 = dtZq(k);
      const auto _interp9 = Zq(1.02 * k);
      const auto _interp10 = Mq(l1);
      const auto _interp11 = Zq(l1);
      const auto _interp12 = ntIm(DiFfRG::zq_collect::tr1(fenv));
      const auto _interp13 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp14 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp15 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp16 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp17 = ZA(l1);
      const auto _interp18 = Mq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp19 = Zq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(_interp14 * _interp3 + _interp17 * powr<2>(l1));
      const auto _den3 = powr<-1>(_interp2 * _interp3 + _interp4 * (powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _den4 = powr<-2>(powr<2>(_interp10) + powr<2>(_interp11 * l1 + _interp7 * ntglk0));
      const auto _den5 = powr<-1>(powr<2>(_interp18) + powr<2>(_interp7 * ntglk1 + _interp19 * sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p))));
      const auto _cse1 = powr<-1>(l1);
      const auto _cse2 = powr<-2>(p);
      return fma(-0.0833333333333333, _cse2 * _den2 * _den5 * _interp12 * powr<2>(_interp5) * (_interp13 * _interp3 + _interp14 * (_interp15 + 50. * _den1 * (_interp16 - _interp3) * powr<6>(k))), fma(-0.0833333333333333, _cse2 * _den3 * _den4 * _interp1 * powr<2>(_interp5) * (-_cse1 * _interp6 * _interp7 - _cse1 * (_interp8 + 50. * (-_interp7 + _interp9)) * ntglk0), 0.));
    }
    #else                              // the imaginary part survives: genuinely complex
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      [[maybe_unused]] const auto ntglk0 = RF(powr<2>(k), powr<2>(l1));
      [[maybe_unused]] const auto ntglk1 = RF(powr<2>(k), powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      double fenv[(DiFfRG::zq_collect::nenv) > 0 ? (DiFfRG::zq_collect::nenv) : 1];
      const double dr_0 = Mq(l1);
      const double dr_1 = -powr<-1>(sqrt(powr<2>(l1))) * ntglk0 * Zq(k) - Zq(l1);
      const double dr_2 = Mq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const double dr_3 = -ntglk1 * powr<-1>(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p))) * Zq(k) - Zq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      DiFfRG::zq_collect::fill(fenv, l1, cos1, p, dr_0, dr_1, dr_2, dr_3);
      const auto _interp1 = RB(powr<2>(k), powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      const auto _interp2 = ZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp3 = ZA(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp4 = ZAqbq1(0.816496580927726 * sqrt(powr<2>(l1) - cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = RFdot(powr<2>(k), powr<2>(l1));
      const auto _interp6 = Zq(k);
      const auto _interp7 = dtZq(k);
      const auto _interp8 = Zq(1.02 * k);
      const auto _interp9 = Mq(l1);
      const auto _interp10 = Zq(l1);
      const auto _interp11 = RBdot(powr<2>(k), powr<2>(l1));
      const auto _interp12 = RB(powr<2>(k), powr<2>(l1));
      const auto _interp13 = dtZA(pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp14 = ZA(1.02 * pow(1. + powr<6>(k),0.16666666666666666667));
      const auto _interp15 = ZA(l1);
      const auto _interp16 = Mq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp17 = Zq(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(1. + powr<6>(k));
      const auto _den2 = powr<-2>(_interp12 * _interp2 + _interp15 * powr<2>(l1));
      const auto _den3 = powr<-1>(_interp1 * _interp2 + _interp3 * (powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _den4 = powr<-2>(powr<2>(_interp9) + powr<2>(_interp10 * l1 + _interp6 * ntglk0));
      const auto _den5 = powr<-1>(powr<2>(_interp16) + powr<2>(_interp6 * ntglk1 + _interp17 * sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p))));
      const auto _cse1 = powr<-1>(l1);
      const auto _cse2 = powr<-2>(p);
      return fma(complex<double>(0.,0.0833333333333333), _cse2 * _den2 * _den5 * DiFfRG::zq_collect::tr1(fenv) * powr<2>(_interp4) * (_interp11 * _interp2 + _interp12 * (_interp13 + 50. * _den1 * (_interp14 - _interp2) * powr<6>(k))), fma(-0.0833333333333333, _cse2 * _den3 * _den4 * DiFfRG::zq_collect::tr0(fenv) * powr<2>(_interp4) * (-_cse1 * _interp5 * _interp6 - _cse1 * (_interp7 + 50. * (-_interp6 + _interp8)) * ntglk0), 0.));
    }
    #endif

    static inline auto constant(const double& p, const double& k, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Zq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Mq, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& ZAqbq1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZA, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& dtZq)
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
using DiFfRG::Zq_collect_kernel;