#pragma once

#include "shim.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Pinned_phi_num_kernels.hh"

namespace DiFfRG
{
  class Pinned_phi_num_kernel
  {
    public:
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdQ)
    {
      using namespace DiFfRG;
      using namespace DiFfRG::compute;
      using namespace numtracer;
      double fenv[(DiFfRG::pinned_phi_num::nenv) > 0 ? (DiFfRG::pinned_phi_num::nenv) : 1];
      DiFfRG::pinned_phi_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = G1(sqrt(powr<2>(l1)));
      const auto _interp2 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = G2(sqrt(powr<2>(l1)));
      const auto _interp4 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = G3(sqrt(powr<2>(l1)));
      const auto _interp6 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp7 = RdQ(sqrt(powr<2>(l1)));
      const auto _interp8 = M(sqrt(powr<2>(l1)));
      const auto _interp9 = M(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _cse1 = 1.333333333333333 * _interp2;
      const auto _cse2 = 1.333333333333333 * _interp4;
      const auto _cse3 = 1.333333333333333 * _interp6;
      const auto _cse4 = _cse1 + _cse2 + _cse3;
      const auto _cse5 = 0.3333333333333333 * powr<2>(_interp1) * _interp2;
      const auto _cse6 = 0.5 * _interp2 * powr<2>(_interp3);
      const auto _cse7 = 0.5 * powr<2>(_interp1) * _interp4;
      const auto _cse8 = 0.3333333333333333 * powr<2>(_interp3) * _interp4;
      const auto _cse9 = 0.5 * _interp2 * powr<2>(_interp5);
      const auto _cse10 = 0.5 * _interp4 * powr<2>(_interp5);
      const auto _cse11 = 0.5 * powr<2>(_interp1) * _interp6;
      const auto _cse12 = 0.5 * powr<2>(_interp3) * _interp6;
      const auto _cse13 = 0.3333333333333333 * powr<2>(_interp5) * _interp6;
      const auto _cse14 = _cse10 + _cse11 + _cse12 + _cse13 + _cse5 + _cse6 + _cse7 + _cse8 + _cse9;
      return fma(0.125, _cse14 * DiFfRG::pinned_phi_num::tr2(fenv) * _interp7, fma(-0.125, _cse14 * DiFfRG::pinned_phi_num::tr4(fenv) * _interp7, fma(-0.125, _cse4 * DiFfRG::pinned_phi_num::tr1(fenv) * _interp7 * powr<2>(_interp8), fma(0.125, _cse4 * DiFfRG::pinned_phi_num::tr3(fenv) * _interp7 * powr<2>(_interp8), fma(0.125, DiFfRG::pinned_phi_num::tr0(fenv) * (1.333333333333333 * _interp1 + 1.333333333333333 * _interp3 + 1.333333333333333 * _interp5) * _interp7 * _interp8 * _interp9, 0.)))));
    }

    static inline auto constant(const double& p, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G1, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G2, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& G3, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& M, const SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>& RdQ)
    {
      return 0.;
    }
  };
}
using DiFfRG::Pinned_phi_num_kernel;