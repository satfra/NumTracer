#pragma once

#include "shim.hpp"
#include "numtracer/sun/sun_data.hpp"
#ifndef NT_TRACE_COMPLEX
#define NT_TRACE_COMPLEX DiFfRG::complex<double>
#endif
#include "Pinned_phi_diag_num_kernels.hh"
#include "numtrace_verdict_pinned_phi_diag_num.hh"

namespace DiFfRG
{
  class Pinned_phi_diag_num_kernel
  {
    public:
    #if NT_PINNED_PHI_DIAG_NUM_VERDICT == 2   // Pure: the Complex -> Re projection is exact
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdQ)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_phi_diag_num::nenv) > 0 ? (DiFfRG::pinned_phi_diag_num::nenv) : 1];
      DiFfRG::pinned_phi_diag_num::fill(fenv, l1, cos1, p);
      return 0.;
    }
    #elif NT_PINNED_PHI_DIAG_NUM_VERDICT == 1   // RePart: real value via complex trace(s), re/im split
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdQ)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_phi_diag_num::nenv) > 0 ? (DiFfRG::pinned_phi_diag_num::nenv) : 1];
      DiFfRG::pinned_phi_diag_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = M(sqrt(powr<2>(l1)));
      const auto _interp2 = M(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = ntIm(DiFfRG::pinned_phi_diag_num::tr0(fenv));
      const auto _interp4 = RdQ(sqrt(powr<2>(l1)));
      const auto _interp5 = G1(sqrt(powr<2>(l1)));
      const auto _interp6 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp7 = G2(sqrt(powr<2>(l1)));
      const auto _interp8 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp9 = G3(sqrt(powr<2>(l1)));
      const auto _interp10 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp11 = ntIm(DiFfRG::pinned_phi_diag_num::tr10(fenv));
      const auto _interp12 = ntIm(DiFfRG::pinned_phi_diag_num::tr11(fenv));
      const auto _interp13 = ntIm(DiFfRG::pinned_phi_diag_num::tr1(fenv));
      const auto _interp14 = ntIm(DiFfRG::pinned_phi_diag_num::tr2(fenv));
      const auto _interp15 = ntIm(DiFfRG::pinned_phi_diag_num::tr3(fenv));
      const auto _interp16 = ntIm(DiFfRG::pinned_phi_diag_num::tr4(fenv));
      const auto _interp17 = ntIm(DiFfRG::pinned_phi_diag_num::tr5(fenv));
      const auto _interp18 = ntIm(DiFfRG::pinned_phi_diag_num::tr6(fenv));
      const auto _interp19 = ntIm(DiFfRG::pinned_phi_diag_num::tr7(fenv));
      const auto _interp20 = ntIm(DiFfRG::pinned_phi_diag_num::tr8(fenv));
      const auto _interp21 = ntIm(DiFfRG::pinned_phi_diag_num::tr9(fenv));
      const auto _cse1 = 1.333333333333333 * _interp1 * _interp2 * _interp5;
      const auto _cse2 = 1.333333333333333 * _interp1 * _interp2 * _interp7;
      const auto _cse3 = 1.333333333333333 * _interp1 * _interp2 * _interp9;
      const auto _cse4 = _cse1 + _cse2 + _cse3;
      const auto _cse5 = 1.333333333333333 * _interp2 * powr<2>(_interp5);
      const auto _cse6 = 1.333333333333333 * _interp2 * powr<2>(_interp7);
      const auto _cse7 = 1.333333333333333 * _interp2 * powr<2>(_interp9);
      const auto _cse8 = _cse5 + _cse6 + _cse7;
      const auto _cse9 = 1.333333333333333 * powr<2>(_interp1) * _interp10;
      const auto _cse10 = 1.333333333333333 * powr<2>(_interp1) * _interp6;
      const auto _cse11 = 1.333333333333333 * powr<2>(_interp1) * _interp8;
      // clang-format off
      return fma(0.125, _cse4 * _interp13 * _interp4, fma(0.125, _cse8 * _interp14 * _interp4, fma(0.125, (_cse10 + _cse11 + _cse9) * _interp15 * _interp4, fma(-0.125, _cse4 * _interp19 * _interp4, fma(-0.5, powr<2>(_interp1) * _interp18 * _interp2 * _interp4, fma(-0.125, _cse8 * _interp20 * _interp4, fma(-0.125, (_cse10 + _cse11 + _cse9) * _interp21 * _interp4, fma(0.5, powr<2>(_interp1) * _interp2 * _interp3 * _interp4, fma(-0.125, _interp11 * _interp4 * (0.5 * _interp1 * _interp10 * _interp5 + 0.3333333333333333 * _interp1 * _interp5 * _interp6 + 0.5 * _interp1 * _interp10 * _interp7 + 0.5 * _interp1 * _interp6 * _interp7 + 0.5 * _interp1 * _interp5 * _interp8 + 0.3333333333333333 * _interp1 * _interp7 * _interp8 + 0.3333333333333333 * _interp1 * _interp10 * _interp9 + 0.5 * _interp1 * _interp6 * _interp9 + 0.5 * _interp1 * _interp8 * _interp9), fma(0.125, _interp16 * _interp4 * (0.5 * _interp1 * _interp10 * _interp5 + 0.3333333333333333 * _interp1 * _interp5 * _interp6 + 0.5 * _interp1 * _interp10 * _interp7 + 0.5 * _interp1 * _interp6 * _interp7 + 0.5 * _interp1 * _interp5 * _interp8 + 0.3333333333333333 * _interp1 * _interp7 * _interp8 + 0.3333333333333333 * _interp1 * _interp10 * _interp9 + 0.5 * _interp1 * _interp6 * _interp9 + 0.5 * _interp1 * _interp8 * _interp9), fma(-0.125, _interp12 * _interp4 * (0.5 * _interp10 * powr<2>(_interp5) + 0.3333333333333333 * powr<2>(_interp5) * _interp6 + 0.5 * _interp10 * powr<2>(_interp7) + 0.5 * _interp6 * powr<2>(_interp7) + 0.5 * powr<2>(_interp5) * _interp8 + 0.3333333333333333 * powr<2>(_interp7) * _interp8 + 0.3333333333333333 * _interp10 * powr<2>(_interp9) + 0.5 * _interp6 * powr<2>(_interp9) + 0.5 * _interp8 * powr<2>(_interp9)), fma(0.125, _interp17 * _interp4 * (0.5 * _interp10 * powr<2>(_interp5) + 0.3333333333333333 * powr<2>(_interp5) * _interp6 + 0.5 * _interp10 * powr<2>(_interp7) + 0.5 * _interp6 * powr<2>(_interp7) + 0.5 * powr<2>(_interp5) * _interp8 + 0.3333333333333333 * powr<2>(_interp7) * _interp8 + 0.3333333333333333 * _interp10 * powr<2>(_interp9) + 0.5 * _interp6 * powr<2>(_interp9) + 0.5 * _interp8 * powr<2>(_interp9)), 0.))))))))))));
      // clang-format on
    }
    #else                              // the imaginary part survives: genuinely complex
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdQ)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_phi_diag_num::nenv) > 0 ? (DiFfRG::pinned_phi_diag_num::nenv) : 1];
      DiFfRG::pinned_phi_diag_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = G1(sqrt(powr<2>(l1)));
      const auto _interp2 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = G2(sqrt(powr<2>(l1)));
      const auto _interp4 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = G3(sqrt(powr<2>(l1)));
      const auto _interp6 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp7 = RdQ(sqrt(powr<2>(l1)));
      const auto _interp8 = M(sqrt(powr<2>(l1)));
      const auto _interp9 = M(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _cse1 = 1.333333333333333 * _interp1 * _interp8 * _interp9;
      const auto _cse2 = 1.333333333333333 * _interp3 * _interp8 * _interp9;
      const auto _cse3 = 1.333333333333333 * _interp5 * _interp8 * _interp9;
      const auto _cse4 = _cse1 + _cse2 + _cse3;
      const auto _cse5 = 1.333333333333333 * powr<2>(_interp1) * _interp9;
      const auto _cse6 = 1.333333333333333 * powr<2>(_interp3) * _interp9;
      const auto _cse7 = 1.333333333333333 * powr<2>(_interp5) * _interp9;
      const auto _cse8 = _cse5 + _cse6 + _cse7;
      const auto _cse9 = 1.333333333333333 * _interp2 * powr<2>(_interp8);
      const auto _cse10 = 1.333333333333333 * _interp4 * powr<2>(_interp8);
      const auto _cse11 = 1.333333333333333 * _interp6 * powr<2>(_interp8);
      const auto _cse12 = _cse10 + _cse11 + _cse9;
      const auto _cse13 = 0.3333333333333333 * _interp1 * _interp2 * _interp8;
      const auto _cse14 = 0.5 * _interp2 * _interp3 * _interp8;
      const auto _cse15 = 0.5 * _interp1 * _interp4 * _interp8;
      const auto _cse16 = 0.3333333333333333 * _interp3 * _interp4 * _interp8;
      const auto _cse17 = 0.5 * _interp2 * _interp5 * _interp8;
      const auto _cse18 = 0.5 * _interp4 * _interp5 * _interp8;
      const auto _cse19 = 0.5 * _interp1 * _interp6 * _interp8;
      const auto _cse20 = 0.5 * _interp3 * _interp6 * _interp8;
      const auto _cse21 = 0.3333333333333333 * _interp5 * _interp6 * _interp8;
      const auto _cse22 = _cse13 + _cse14 + _cse15 + _cse16 + _cse17 + _cse18 + _cse19 + _cse20 + _cse21;
      const auto _cse23 = 0.3333333333333333 * powr<2>(_interp1) * _interp2;
      // clang-format off
      return fma(complex<double>(0.,0.125), _cse22 * DiFfRG::pinned_phi_diag_num::tr10(fenv) * _interp7, fma(complex<double>(0.,-0.125), _cse4 * DiFfRG::pinned_phi_diag_num::tr1(fenv) * _interp7, fma(complex<double>(0.,-0.125), _cse8 * DiFfRG::pinned_phi_diag_num::tr2(fenv) * _interp7, fma(complex<double>(0.,-0.125), _cse12 * DiFfRG::pinned_phi_diag_num::tr3(fenv) * _interp7, fma(complex<double>(0.,-0.125), _cse22 * DiFfRG::pinned_phi_diag_num::tr4(fenv) * _interp7, fma(complex<double>(0.,0.125), _cse4 * DiFfRG::pinned_phi_diag_num::tr7(fenv) * _interp7, fma(complex<double>(0.,0.125), _cse8 * DiFfRG::pinned_phi_diag_num::tr8(fenv) * _interp7, fma(complex<double>(0.,0.125), _cse12 * DiFfRG::pinned_phi_diag_num::tr9(fenv) * _interp7, fma(complex<double>(0.,0.125), DiFfRG::pinned_phi_diag_num::tr11(fenv) * (_cse23 + 0.5 * _interp2 * powr<2>(_interp3) + 0.5 * powr<2>(_interp1) * _interp4 + 0.3333333333333333 * powr<2>(_interp3) * _interp4 + 0.5 * _interp2 * powr<2>(_interp5) + 0.5 * _interp4 * powr<2>(_interp5) + 0.5 * powr<2>(_interp1) * _interp6 + 0.5 * powr<2>(_interp3) * _interp6 + 0.3333333333333333 * powr<2>(_interp5) * _interp6) * _interp7, fma(complex<double>(0.,-0.125), DiFfRG::pinned_phi_diag_num::tr5(fenv) * (_cse23 + 0.5 * _interp2 * powr<2>(_interp3) + 0.5 * powr<2>(_interp1) * _interp4 + 0.3333333333333333 * powr<2>(_interp3) * _interp4 + 0.5 * _interp2 * powr<2>(_interp5) + 0.5 * _interp4 * powr<2>(_interp5) + 0.5 * powr<2>(_interp1) * _interp6 + 0.5 * powr<2>(_interp3) * _interp6 + 0.3333333333333333 * powr<2>(_interp5) * _interp6) * _interp7, fma(complex<double>(0.,-0.5), DiFfRG::pinned_phi_diag_num::tr0(fenv) * _interp7 * powr<2>(_interp8) * _interp9, fma(complex<double>(0.,0.5), DiFfRG::pinned_phi_diag_num::tr6(fenv) * _interp7 * powr<2>(_interp8) * _interp9, 0.))))))))))));
      // clang-format on
    }
    #endif

    static inline auto constant(const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdQ)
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
using DiFfRG::Pinned_phi_diag_num_kernel;