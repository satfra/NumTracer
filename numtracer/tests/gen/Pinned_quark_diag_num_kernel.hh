#pragma once

#include "shim.hpp"
#include "numtracer/sun/sun_data.hpp"
#ifndef NT_TRACE_COMPLEX
#define NT_TRACE_COMPLEX DiFfRG::complex<double>
#endif
#include "Pinned_quark_diag_num_kernels.hh"
#include "numtrace_verdict_pinned_quark_diag_num.hh"

namespace DiFfRG
{
  class Pinned_quark_diag_num_kernel
  {
    public:
    #if NT_PINNED_QUARK_DIAG_NUM_VERDICT == 2   // Pure: the Complex -> Re projection is exact
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Gp, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdP)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_quark_diag_num::nenv) > 0 ? (DiFfRG::pinned_quark_diag_num::nenv) : 1];
      DiFfRG::pinned_quark_diag_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = Gp(sqrt(powr<2>(l1)));
      const auto _interp2 = M1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = M2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp4 = M3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = ntRe(DiFfRG::pinned_quark_diag_num::tr0(fenv));
      const auto _interp6 = RdP(sqrt(powr<2>(l1)));
      const auto _interp7 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp8 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp9 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp10 = ntRe(DiFfRG::pinned_quark_diag_num::tr1(fenv));
      return fma(-0.0833333333333333, powr<2>(_interp1) * (1.333333333333333 * _interp2 + 1.333333333333333 * _interp3 + 1.333333333333333 * _interp4) * _interp5 * _interp6, fma(-0.0833333333333333, powr<2>(_interp1) * _interp10 * _interp6 * (1.333333333333333 * _interp7 + 1.333333333333333 * _interp8 + 1.333333333333333 * _interp9), 0.));
    }
    #elif NT_PINNED_QUARK_DIAG_NUM_VERDICT == 1   // RePart: real value via complex trace(s), re/im split
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Gp, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdP)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_quark_diag_num::nenv) > 0 ? (DiFfRG::pinned_quark_diag_num::nenv) : 1];
      DiFfRG::pinned_quark_diag_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = Gp(sqrt(powr<2>(l1)));
      const auto _interp2 = M1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = M2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp4 = M3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = ntRe(DiFfRG::pinned_quark_diag_num::tr0(fenv));
      const auto _interp6 = RdP(sqrt(powr<2>(l1)));
      const auto _interp7 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp8 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp9 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp10 = ntRe(DiFfRG::pinned_quark_diag_num::tr1(fenv));
      return fma(-0.0833333333333333, powr<2>(_interp1) * (1.333333333333333 * _interp2 + 1.333333333333333 * _interp3 + 1.333333333333333 * _interp4) * _interp5 * _interp6, fma(-0.0833333333333333, powr<2>(_interp1) * _interp10 * _interp6 * (1.333333333333333 * _interp7 + 1.333333333333333 * _interp8 + 1.333333333333333 * _interp9), 0.));
    }
    #else                              // the imaginary part survives: genuinely complex
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Gp, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdP)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_quark_diag_num::nenv) > 0 ? (DiFfRG::pinned_quark_diag_num::nenv) : 1];
      DiFfRG::pinned_quark_diag_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp2 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp4 = Gp(sqrt(powr<2>(l1)));
      const auto _interp5 = RdP(sqrt(powr<2>(l1)));
      const auto _interp6 = M1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp7 = M2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp8 = M3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      return fma(-0.0833333333333333, DiFfRG::pinned_quark_diag_num::tr1(fenv) * (1.333333333333333 * _interp1 + 1.333333333333333 * _interp2 + 1.333333333333333 * _interp3) * powr<2>(_interp4) * _interp5, fma(-0.0833333333333333, DiFfRG::pinned_quark_diag_num::tr0(fenv) * powr<2>(_interp4) * _interp5 * (1.333333333333333 * _interp6 + 1.333333333333333 * _interp7 + 1.333333333333333 * _interp8), 0.));
    }
    #endif

    static inline auto constant(const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& Gp, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdP)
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
using DiFfRG::Pinned_quark_diag_num_kernel;